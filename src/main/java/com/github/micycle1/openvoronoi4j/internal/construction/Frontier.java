package com.github.micycle1.openvoronoi4j.internal.construction;

import static com.github.micycle1.openvoronoi4j.Edge.Role.*;
import static com.github.micycle1.openvoronoi4j.internal.numeric.Intervals.mid;
import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;
import org.locationtech.jts.geom.Envelope;
import com.github.micycle1.openvoronoi4j.*;
import com.github.micycle1.openvoronoi4j.internal.discovery.*;
import com.github.micycle1.openvoronoi4j.internal.numeric.Exact;
import com.github.micycle1.openvoronoi4j.internal.numeric.Roots;

/**
 * Analytic frontier in translated, scaled coordinates. Intersections with
 * competing features partition a bisector into intervals of constant nearest
 * contact.
 */
public final class Frontier {
	/** Distance for matching independently computed endpoints in normalized space. */
	public static final double EVENT_TOLERANCE = 256 * Math.ulp(1d);

	public record Label(Feature feature, Cell.Side side) {
	}

	public record Piece(Curve curve, Edge.Role role, Label left, Label right, Vec start, Vec end) {
		Piece(Curve c, Edge.Role role, Label left, Label right) {
			this(c, role, left, right, Double.isFinite(c.min()) ? c.at(c.min()) : null, Double.isFinite(c.max()) ? c.at(c.max()) : null);
		}
	}

	private static final Vec ZERO = new Vec(0, 0), X = new Vec(1, 0), Y = new Vec(0, 1);
	private final Map<Vec, Feature.Point> points = new LinkedHashMap<>();
	private final List<Wall> walls = new ArrayList<>();
	private final Map<Vec, Key.Point> pointOf = new HashMap<>();
	private final Map<SegmentSite, Wall> wallOf = new HashMap<>();
	// Clipping and branch tracing run sequentially within this construction.
	private final Cuts cuts = new Cuts();
	private List<Piece> pieces = new ArrayList<>();
	private final Vec offset;
	private final double scale;
	private final Envelope box;
	private final Envelope finalClip;
	private final boolean pointDual;
	private CandidateGraph graph;
	private final List<Edge> source;
	private final double radius;
	// Exhaustive point branches independently construct the same sorted
	// triple. Intern its center so assembly never snaps a short point edge.
	private final Map<Vec, Vec> centers = new HashMap<>();
	private final Map<Vec, Integer> order = new HashMap<>();
	private final Deque<Wall> pending = new ArrayDeque<>();
	private final Map<Vec, List<Wall>> fans = new HashMap<>();

	public Frontier(List<Site> sites, Envelope clip, ConstructionStrategy strategy, double radius, List<Edge> source) {
		this.source = source;
		this.radius = radius;
		var extent = clip == null ? new Envelope() : new Envelope(clip);
		for (Site s : sites) {
			extent.expandToInclude(s.bounds());
		}
		// Only translate an axis if every subtraction is exact. A rounded
		// difference can change an orientation even without merging any sites.
		double ox = extent.getMinX() + extent.getWidth() / 2, oy = extent.getMinY() + extent.getHeight() / 2;
		if (clip != null) {
			ox = exactOffset(ox, clip.getMinX(), clip.getMaxX());
			oy = exactOffset(oy, clip.getMinY(), clip.getMaxY());
		}
		for (Site site : sites) {
			Envelope e = site.bounds();
			ox = exactOffset(ox, e.getMinX(), e.getMaxX());
			oy = exactOffset(oy, e.getMinY(), e.getMaxY());
		}
		offset = new Vec(ox, oy);
		double size = Math.max(extent.getWidth(), extent.getHeight());
		scale = size == 0 ? 1 : Math.scalb(1.0, Math.getExponent(size));
		Envelope rectangle = clip == null ? null
				: new Envelope(local(new Vec(clip.getMinX(), clip.getMinY())).coordinate(), local(new Vec(clip.getMaxX(), clip.getMaxY())).coordinate());
		pointDual = source == null && strategy == ConstructionStrategy.INCREMENTAL;
		boolean clipAfterConstruction = pointDual || source == null && sites.stream().allMatch(PointSite.class::isInstance);
		box = clipAfterConstruction ? null : rectangle;
		finalClip = clipAfterConstruction ? rectangle : null;
		Map<Vec, List<Site>> owners = new LinkedHashMap<>();
		for (Site s : sites) {
			if (s instanceof PointSite p) {
				owners.computeIfAbsent(p.point(), k -> new ArrayList<>()).add(s);
			}
			if (s instanceof SegmentSite l) {
				owners.computeIfAbsent(l.a(), k -> new ArrayList<>()).add(s);
				owners.computeIfAbsent(l.b(), k -> new ArrayList<>()).add(s);
				walls.add(new Wall(local(l.a()), local(l.b()), l, walls.size()));
				wallOf.put(l, walls.get(walls.size() - 1));
			}
		}
		owners.forEach((p, o) -> {
			Vec position = local(p);
			if (!mul(position, scale).equals(sub(p, offset))) {
				throw new VoronoiConstructionException("Normalization lost input precision");
			}
			pointOf.put(p, new Key.Point(position));
			points.put(position, new Feature.Point(p, o));
		});
		if (points.size() != owners.size()) {
			throw new VoronoiConstructionException("Normalization collapsed distinct input coordinates");
		}
		if (source == null && (!pointDual || !walls.isEmpty())) {
			for (Vec p : points.keySet()) {
				order.put(p, order.size());
			}
		}
		if (pointDual) {
			pending.addAll(walls);
			walls.clear();
		} else if (source == null) {
			graph = CandidateGraph.exhaustive(points.keySet(), walls);
		}
	}

	private static double exactOffset(double offset, double min, double max) {
		return exactDifference(min, offset) && exactDifference(max, offset) ? offset : 0;
	}

	// TwoDiff residual, including the low bits lost from the offset.
	private static boolean exactDifference(double x, double offset) {
		double d = x - offset, recovered = x - d;
		return (x - (d + recovered)) + (recovered - offset) == 0;
	}

	public boolean hasNextWall() {
		return !pending.isEmpty();
	}

	List<Wall> fan(Vec endpoint) {
		return fans.getOrDefault(endpoint, List.of());
	}

	// All sites were normalized together. Only active walls participate in distance
	// tests.
	public record Edit(Set<Edge> removed, List<Piece> added) {
	}

	public Edit nextPatch(GraphView topology) {
		Wall inserted = pending.removeFirst();
		var patch = new SegmentPatch(this, topology, inserted);
		walls.add(inserted);
		for (Vec endpoint : List.of(inserted.a(), inserted.b())) {
			fans.computeIfAbsent(endpoint, k -> new ArrayList<>()).add(inserted);
		}
		graph = patch;
		pieces = patch.additions;
		trace(patch.points, patch.walls, inserted);
		return new Edit(patch.removed, pieces);
	}

	public boolean needsClip() {
		return finalClip != null;
	}

	// Keep untouched curves and their topology. Only new pieces can contribute
	// cuts to the perimeter, since retained curves lie strictly inside.
	public Edit clipToRectangle(Map<Edge, Piece> geometry) {
		if (hasNextWall() || finalClip == null) {
			throw new IllegalStateException("Not ready to clip");
		}
		pieces = new ArrayList<>();
		Set<Edge> removed = new LinkedHashSet<>();
		for (var entry : geometry.entrySet()) {
			Piece p = entry.getValue();
			if (interior(p, finalClip)) {
				continue;
			}
			removed.add(entry.getKey());
			clip(p, finalClip);
		}
		boundary(finalClip);
		return new Edit(removed, pieces);
	}

	private static boolean inside(Vec p, Envelope bounds) {
		return p != null && p.x() > bounds.getMinX() && p.x() < bounds.getMaxX() && p.y() > bounds.getMinY() && p.y() < bounds.getMaxY();
	}

	private static boolean interior(Piece piece, Envelope bounds) {
		if (!inside(piece.start, bounds) || !inside(piece.end, bounds)) {
			return false;
		}
		Curve c = piece.curve;
		if (c instanceof Curve.Line) {
			return true;
		}
		// Endpoints alone do not bound a parabola. Include both coordinate extrema.
		Vec q = c.quadratic();
		double x = -c.axis().x() / (2 * q.x()), y = -c.axis().y() / (2 * q.y());
		return (!(x > c.min() && x < c.max()) || inside(c.at(x), bounds)) && (!(y > c.min() && y < c.max()) || inside(c.at(y), bounds));
	}

	// Candidate discovery is independent of the exterior certificate's window.
	// Expanding the window must never replay the insertions.
	public int certify(Collection<Piece> edges, int limit) {
		if (box != null) {
			return 0; // Exhaustive reconstruction already clipped the diagram.
		}
		double extent = new Exterior().verify(points, walls, edges);
		int expansions = 0;
		for (double window = radius; window <= extent; window *= 4) {
			if (expansions == limit) {
				throw new VoronoiConstructionException("Cannot certify exterior after " + limit + " expansions");
			}
			expansions++;
		}
		return expansions;
	}

	public Vec local(Vec p) {
		return mul(sub(p, offset), 1 / scale);
	}

	public Vec world(Vec p) {
		return add(offset, mul(p, scale));
	}

	public Curve world(Curve c) {
		return c instanceof Curve.Line ? new Curve.Line(world(c.origin()), c.axis(), c.min() * scale, c.max() * scale)
				: new Curve.Parabola(world(c.origin()), c.axis(), mul(c.quadratic(), 1 / scale), c.min() * scale, c.max() * scale);
	}

	public Key key(Feature feature) {
		return feature instanceof Feature.Point p ? pointOf.get(p.position()) : wallOf.get(((Feature.Segment) feature).site());
	}

	public List<Feature> features() {
		List<Feature> result = new ArrayList<>(points.values());
		for (Wall w : walls) {
			result.add(new Feature.Segment(w.site()));
		}
		return List.copyOf(result);
	}

	Label label(Vec p) {
		double best = Double.POSITIVE_INFINITY;
		Label result = null;
		for (var e : points.entrySet()) {
			double d = p.distance(e.getKey());
			if (d < best) {
				best = d;
				result = new Label(e.getValue(), Cell.Side.POINT);
			}
		}
		for (Wall w : walls) {
			if (w.interior(p)) {
				double h = w.height(p);
				if (Math.abs(h) <= best) {
					best = Math.abs(h);
					result = new Label(new Feature.Segment(w.site()), h > 0 ? Cell.Side.LEFT : Cell.Side.RIGHT);
				}
			}
		}
		return result;
	}

	private Label incident(HalfEdge h) {
		Cell cell = h.cell().orElseThrow();
		Feature feature = cell.feature();
		if (feature instanceof Feature.Point p) {
			feature = points.get(pointOf.get(p.position()).position());
		}
		return new Label(feature, cell.side());
	}

	// Clip the published curves independently of incremental construction.
	private void clip(Edge edge, Map<Vertex, Vec> endpoints) {
		Curve c = edge.curve();
		Vec o = local(c.origin()), u = c.axis(), q = mul(c.quadratic(), scale);
		double min = c.min() / scale, max = c.max() / scale;
		Curve normalized = c instanceof Curve.Line ? new Curve.Line(o, u, min, max) : new Curve.Parabola(o, u, q, min, max);
		Label left = incident(edge.forward()), right = incident(edge.reverse());
		if (endpoints == null) {
			clip(new Piece(normalized, edge.role(), left, right), box);
		} else {
			// Preserve shared point events through direct clipping, independently
			// of the rounding of each incident curve's parameterization.
			Vec start = edge.forward().source().map(v -> endpoints.computeIfAbsent(v, k -> local(k.point()))).orElse(null);
			Vec end = edge.reverse().source().map(v -> endpoints.computeIfAbsent(v, k -> local(k.point()))).orElse(null);
			clip(new Piece(normalized, edge.role(), left, right, start, end), box);
		}
	}

	private void clip(Piece piece, Envelope bounds) {
		Curve c = piece.curve;
		Vec o = c.origin(), u = c.axis(), q = c.quadratic();
		double min = c.min(), max = c.max();
		cuts.clear();
		cuts.add(min);
		cuts.add(max);
		for (double x : new double[] { bounds.getMinX(), bounds.getMaxX() }) {
			new Poly(o.x() - x, u.x(), q.x()).roots(cuts);
		}
		for (double y : new double[] { bounds.getMinY(), bounds.getMaxY() }) {
			new Poly(o.y() - y, u.y(), q.y()).roots(cuts);
		}
		cuts.sort();
		double start = min;
		for (int i = 0; i < cuts.size(); i++) {
			double end = cuts.get(i);
			if (end <= start || end > max) {
				continue;
			}
			if (inside(c.at(mid(start, end)), bounds)) {
				Curve part = c instanceof Curve.Line ? new Curve.Line(o, u, start, end) : new Curve.Parabola(o, u, q, start, end);
				pieces.add(new Piece(part, piece.role, piece.left, piece.right, start == min ? piece.start : c.at(start), end == max ? piece.end : c.at(end)));
			}
			start = end;
		}
	}

	/** Dual events have shared endpoint objects. Rectangle contacts do not. */
	public boolean sharedPointEvents() {
		return walls.isEmpty();
	}

	public boolean isPointEvent(Vec p) {
		return source == null || inside(p, box);
	}

	private void dualEdge(Vec a, Vec b, Vec start, Vec end) {
		Vec origin = mul(add(a, b), .5), axis = normal(unit(sub(b, a)));
		double lo = start == null ? Double.NEGATIVE_INFINITY : dot(sub(start, origin), axis);
		double hi = end == null ? Double.POSITIVE_INFINITY : dot(sub(end, origin), axis);
		if (lo >= hi) {
			// A short span can disappear when projected far from the midpoint.
			origin = start;
			lo = 0;
			hi = start.distance(end);
			if (hi == 0) {
				throw new VoronoiConstructionException("Distinct dual vertices round to the same coordinate");
			}
		}
		Label left = new Label(points.get(a), Cell.Side.POINT), right = new Label(points.get(b), Cell.Side.POINT);
		pieces.add(new Piece(new Curve.Line(origin, axis, lo, hi), BISECTOR, left, right, start, end));
	}

	public List<Piece> construct() {
		if (source != null) {
			Map<Vertex, Vec> endpoints = sharedPointEvents() ? new IdentityHashMap<>() : null;
			source.forEach(edge -> clip(edge, endpoints));
			boundary(box);
			return pieces;
		}
		if (pointDual) {
			new PointDual(List.copyOf(points.keySet())).emit(this::dualEdge);
			return pieces;
		}
		trace(points.keySet(), walls, null);
		if (box != null) {
			boundary(box);
		}
		return pieces;
	}

	private void trace(Collection<Vec> pts, Collection<Wall> lines, Wall inserted) {
		for (Vec p : pts) {
			for (Key neighbor : graph.of(new Key.Point(p))) {
				if (!(neighbor instanceof Key.Point point) || order.get(point.position()) >= order.get(p)) {
					continue;
				}
				Vec b = point.position();
				new Branch(mul(add(p, b), .5), normal(unit(sub(b, p))), ZERO, p, b, null, null, BISECTOR).trace();
			}
		}
		for (Wall w : lines) {
			for (Key neighbor : graph.of(w)) {
				if (!(neighbor instanceof Key.Point point)) {
					continue;
				}
				Vec p = point.position();
				double h = w.height(p);
				if (p.equals(w.a()) || p.equals(w.b())) {
					new Branch(p, w.n(), ZERO, p, null, w, null, FEATURE_TRANSITION).trace();
				} else if (h != 0) {
					new Branch(sub(p, mul(w.n(), h / 2)), w.u(), mul(w.n(), .5 / h), p, null, w, null, BISECTOR).trace();
				}
			}
			for (Key neighbor : graph.of(w)) {
				if (!(neighbor instanceof Wall v) || v.order() >= w.order()) {
					continue;
				}
				for (int sign : new int[] { 1, -1 }) {
					Vec n = sub(w.n(), mul(v.n(), sign));
					if (norm(n) == 0) {
						continue;
					}
					// The exact common endpoint lies on both angular bisectors.
					// Computing it by projection can leave a fictitious interval at the hub.
					Vec origin = v.owns(w.a()) ? w.a() : v.owns(w.b()) ? w.b() : add(w.a(), mul(n, sign * v.height(w.a()) / dot(n, n)));
					new Branch(origin, normal(unit(n)), ZERO, null, null, w, v, BISECTOR).trace();
				}
			}
			if (inserted == null || w == inserted) {
				new Branch(w.a(), w.u(), ZERO, null, null, w, null, GENERATOR).trace();
			}
		}
	}

	// Polynomial coefficients in ascending order.
	private record Poly(double c, double b, double a) {
		Poly minus(Poly p) {
			return new Poly(c - p.c, b - p.b, a - p.a);
		}

		Poly plus(Poly p) {
			return new Poly(c + p.c, b + p.b, a + p.a);
		}

		Poly squareLinear() {
			return new Poly(c * c, 2 * c * b, b * b);
		}

		void roots(Cuts cuts) {
			Roots.solve(a, b, c, cuts);
		}
	}

	private final class Branch {
		final Vec o, u, q, focus, second;
		final Wall wall, other;
		final Edge.Role role;
		final Collection<Vec> contacts;
		final Collection<Wall> competitors;

		Branch(Vec o, Vec u, Vec q, Vec focus, Vec second, Wall wall, Wall other, Edge.Role role) {
			this.o = o;
			this.u = u;
			this.q = q;
			this.focus = focus;
			this.second = second;
			this.wall = wall;
			this.other = other;
			this.role = role;
			if (role == GENERATOR) {
				contacts = List.of();
				competitors = List.of();
			} else {
				Key a = focus != null ? new Key.Point(focus) : wall;
				Key b = second != null ? new Key.Point(second) : other != null ? other : wall;
				var cutsBy = graph.competitors(a, b);
				contacts = cutsBy.points();
				competitors = cutsBy.walls();
			}
		}

		Vec at(double t) {
			return evaluate(o, u, q, t);
		}

		Poly projection(Vec p, Vec n) {
			return new Poly(dot(sub(o, p), n), dot(u, n), dot(q, n));
		}

		Poly distance2(Vec p) {
			return projection(p, X).squareLinear().plus(projection(p, Y).squareLinear());
		}

		void events() {
			if (box != null) {
				for (double x : new double[] { box.getMinX(), box.getMaxX() }) {
					projection(new Vec(x, 0), X).roots(cuts);
				}
				for (double y : new double[] { box.getMinY(), box.getMaxY() }) {
					projection(new Vec(0, y), Y).roots(cuts);
				}
			}
			if (role == GENERATOR) {
				cuts.add(0d);
				cuts.add(wall.length());
				return;
			}
			Poly radius = wall == null ? null : projection(wall.a(), wall.n());
			for (Vec p : contacts) {
				if (p.equals(focus) || p.equals(second) || (wall != null && wall.owns(p)) || (other != null && other.owns(p))) {
					continue;
				}
				if (focus != null) {
					// A contact on the line through both foci never meets their bisector.
					// The rounded axis would otherwise give a spurious root near 1e16.
					if (second != null && Delaunay.orient(focus.x(), focus.y(), second.x(), second.y(), p.x(), p.y()) == 0) {
						continue;
					}
					// Squared point distances cancel to an affine equation in x and y.
					projection(mul(add(p, focus), .5), sub(p, focus)).roots(cuts);
				} else {
					distance2(p).minus(radius.squareLinear()).roots(cuts);
				}
			}
			for (Wall w : competitors) {
				// A separator projects to its defining endpoint for its entire length.
				// A rounded dot product can otherwise invent a cut near infinity.
				if (role == FEATURE_TRANSITION && w == wall) {
					continue;
				}
				// A wall exactly parallel to the foci is perpendicular to their bisector.
				// Its projection status is then constant and its distance is affine in t.
				boolean perpendicular = second != null && parallel(focus, second, w.a(), w.b());
				if (!perpendicular) {
					projection(w.a(), w.u()).roots(cuts);
					projection(w.b(), w.u()).roots(cuts);
				}
				if (w == wall || w == other || w.owns(focus) || w.owns(second)) {
					continue;
				}
				Poly h = projection(w.a(), w.n());
				if (radius != null) {
					h.minus(radius).roots(cuts);
					h.plus(radius).roots(cuts);
				} else {
					Poly g = distance2(focus).minus(h.squareLinear());
					(perpendicular ? new Poly(g.c, g.b, 0) : g).roots(cuts);
				}
			}
			if (role == FEATURE_TRANSITION) {
				cuts.add(0d);
			}
		}

		boolean active(double t, Vec p) {
			if (box != null && !(p.x() > box.getMinX() && p.x() < box.getMaxX() && p.y() > box.getMinY() && p.y() < box.getMaxY())) {
				return false;
			}
			if (role == GENERATOR) {
				return t > 0 && t < wall.length();
			}
			if (role != FEATURE_TRANSITION && wall != null && !wall.interior(p)) {
				return false;
			}
			if (other != null && !other.interior(p)) {
				return false;
			}
			double r = wall != null ? Math.abs(wall.height(p)) : p.distance(focus);
			for (Vec v : contacts) {
				if (v.equals(focus) || v.equals(second) || (wall != null && wall.owns(v)) || (other != null && other.owns(v))) {
					continue;
				}
				if (second != null || role == FEATURE_TRANSITION) {
					// Far along a point bisector or separator both distances can round to |t|.
					// Cancel their common quadratic term before comparing.
					Vec d = sub(v, focus);
					if (dot(sub(p, mul(add(v, focus), .5)), d) > 0) {
						return false;
					}
				} else if (v.distance(p) < r) {
					return false;
				}
			}
			for (Wall w : competitors) {
				if (w != wall && w != other && w.interior(p)) {
					if ((w.a().equals(focus) || w.b().equals(focus) || w.a().equals(second) || w.b().equals(second))
							&& Math.min(w.along(p), w.length() - w.along(p)) > 128 * Math.ulp(Math.max(1, norm(p)))) {
						return false;
					}
					if (Math.abs(w.height(p)) < r) {
						return false;
					}
				}
			}
			return true;
		}

		boolean touchesBox(double t) {
			if (box == null || !Double.isFinite(t)) {
				return false;
			}
			Vec p = at(t);
			return p.x() == box.getMinX() || p.x() == box.getMaxX() || p.y() == box.getMinY() || p.y() == box.getMaxY();
		}

		// A point bisector is the intersection of affine half-lines. Use the original
		// triple for the vertex so nearly parallel bisectors share one construction.
		Vec center(Vec p) {
			Vec[] triple = { focus, second, p };
			Arrays.sort(triple, Comparator.comparingDouble(Vec::x).thenComparingDouble(Vec::y));
			Vec center = new Vec(org.locationtech.jts.geom.Triangle.circumcentreDD(triple[0].coordinate(), triple[1].coordinate(), triple[2].coordinate()));
			return centers.computeIfAbsent(center, k -> k);
		}

		void pointLine() {
			double lo = Double.NEGATIVE_INFINITY, hi = Double.POSITIVE_INFINITY;
			Vec low = null, high = null;
			for (Vec p : contacts) {
				if (p.equals(focus) || p.equals(second)) {
					continue;
				}
				int sign = Delaunay.orient(focus.x(), focus.y(), second.x(), second.y(), p.x(), p.y());
				if (sign == 0) {
					if (dot(sub(p, focus), sub(p, second)) < 0) {
						return;
					}
					continue;
				}
				Vec d = sub(p, focus);
				// For nearly collinear triples the rounded projection can vanish or
				// disagree with the orientation, reversing the half-line constraint.
				double projection = dot(u, d);
				double t = Math.abs(projection) <= 8 * Math.ulp(Math.max(Math.abs(d.x()), Math.abs(d.y()))) ? dot(sub(center(p), o), u)
						: dot(sub(mul(add(p, focus), .5), o), d) / projection;
				if (sign > 0 && t < hi) {
					hi = t;
					high = p;
				}
				if (sign < 0 && t > lo) {
					lo = t;
					low = p;
				}
				if (lo >= hi) {
					return;
				}
			}
			if (low != null) {
				low = center(low);
				lo = dot(sub(low, o), u);
			}
			if (high != null) {
				high = center(high);
				hi = dot(sub(high, o), u);
			}
			if (lo >= hi) {
				return;
			}
			Label l = new Label(points.get(focus), Cell.Side.POINT);
			Label r = new Label(points.get(second), Cell.Side.POINT);
			pieces.add(new Piece(new Curve.Line(o, u, lo, hi), role, l, r, low, high));
		}

		void trace() {
			if (walls.isEmpty() && box == null) {
				pointLine();
				return;
			}
			cuts.clear();
			events();
			cuts.add(Double.NEGATIVE_INFINITY);
			cuts.add(Double.POSITIVE_INFINITY);
			cuts.sort();
			double start = Double.NaN, prev = cuts.get(0);
			Label left = null, right = null;
			for (int i = 1; i < cuts.size(); i++) {
				double end = cuts.get(i);
				if (end == prev || (Double.isFinite(prev) && Double.isFinite(end) && end - prev <= 32 * Math.ulp(Math.max(1, Math.abs(prev))))) {
					continue;
				}
				double t = mid(prev, end);
				Vec p = at(t);
				boolean keep = active(t, p);
				Label l = null, r = null;
				if (keep) {
					if (role == GENERATOR) {
						l = new Label(new Feature.Segment(wall.site()), Cell.Side.LEFT);
						r = new Label(l.feature, Cell.Side.RIGHT);
					} else if (role == BISECTOR) {
						Vec normal = normal(unit(add(u, mul(q, 2 * t))));
						Vec a = focus != null ? focus : sub(p, mul(wall.n(), wall.height(p)));
						Wall partner = other == null ? wall : other;
						Vec b = second != null ? second : sub(p, mul(partner.n(), partner.height(p)));
						Label first = focus != null ? new Label(points.get(focus), Cell.Side.POINT) : side(wall, p);
						Label last = second != null ? new Label(points.get(second), Cell.Side.POINT) : side(partner, p);
						boolean direct = dot(sub(a, b), normal) > 0;
						l = direct ? first : last;
						r = direct ? last : first;
					} else {
						Label endpoint = new Label(points.get(focus), Cell.Side.POINT);
						Vec inside = focus.equals(wall.a()) ? wall.u() : mul(wall.u(), -1);
						for (Wall w : competitors) {
							if (w != wall && w.owns(focus)) {
								Vec into = w.a().equals(focus) ? w.u() : mul(w.u(), -1);
								if (dot(inside, into) < 0 && org.locationtech.jts.algorithm.Orientation.index(wall.a().coordinate(), wall.b().coordinate(),
										(w.a().equals(focus) ? w.b() : w.a()).coordinate()) == 0) {
									endpoint = side(w, p);
								}
							}
						}
						l = focus.equals(wall.b()) ? side(wall, p) : endpoint;
						r = focus.equals(wall.b()) ? endpoint : side(wall, p);
					}
				}
				if (left != null && (!keep || touchesBox(prev) || !left.equals(l) || !right.equals(r))) {
					emit(start, prev, left, right);
					left = null;
				}
				if (keep && left == null) {
					start = prev;
					left = l;
					right = r;
				}
				prev = end;
			}
			if (left != null) {
				emit(start, prev, left, right);
			}
		}

		Label side(Wall w, Vec p) {
			return new Label(new Feature.Segment(w.site()), w.height(p) > 0 ? Cell.Side.LEFT : Cell.Side.RIGHT);
		}

		void emit(double a, double b, Label l, Label r) {
			if (role == FEATURE_TRANSITION && l.feature instanceof Feature.Segment s && r.feature instanceof Feature.Segment v
					&& wall.order() > Math.min(wallOf.get(s.site()).order(), wallOf.get(v.site()).order())) {
				return;
			}
			if (box != null && (!Double.isFinite(a) || !Double.isFinite(b))) {
				throw new VoronoiConstructionException("Unclipped branch");
			}
			Vec start = canonical(a, l, r), end = canonical(b, l, r);
			double a2 = start == null ? a : parameter(o, u, q, start);
			double b2 = end == null ? b : parameter(o, u, q, end);
			if (a2 < b2) {
				a = a2;
				b = b2;
			}
			Curve c = q.equals(ZERO) ? new Curve.Line(o, u, a, b) : new Curve.Parabola(o, u, q, a, b);
			pieces.add(new Piece(c, role, l, r, start, end));
		}

		/**
		 * The endpoint at parameter t, placed canonically when it is a three-feature
		 * vertex.
		 */
		Vec canonical(double t, Label l, Label r) {
			if (!Double.isFinite(t)) {
				return null;
			}
			Vec p = at(t);
			if (role == GENERATOR || touchesBox(t)) {
				return p;
			}
			if (graph instanceof SegmentPatch patch) {
				Vec crossing = patch.shared(l, r, p);
				if (crossing != null) {
					return crossing;
				}
			}
			var first = generator(l);
			var second = generator(r);
			double radius = Math.abs(first.distance(p)), size = Math.max(1, norm(p));
			if (radius <= 1e-9 * size) {
				// A vertex with zero clearance is an input point. Use it exactly.
				Vec nearest = p;
				double gap = 1e-9 * size;
				for (var g : List.of(first, second)) {
					for (Vec v : g.wall() == null ? List.of(g.point()) : List.of(g.wall().a(), g.wall().b())) {
						if (v.distance(p) <= gap) {
							gap = v.distance(p);
							nearest = v;
						}
					}
				}
				return nearest;
			}
			Refine.Generator third = null;
			double best = Double.POSITIVE_INFINITY;
			for (Vec v : contacts) {
				if (v.equals(first.point()) || v.equals(second.point())) {
					continue;
				}
				double gap = Math.abs(v.distance(p) - radius);
				if (gap < best) {
					best = gap;
					third = Refine.Generator.point(v);
				}
			}
			double slack = 1e-9 * size;
			for (Wall w : competitors) {
				double along = w.along(p);
				if (along < -slack || along > w.length() + slack) {
					continue;
				}
				int sign = w.height(p) > 0 ? 1 : -1;
				if ((w == first.wall() && sign == first.sign()) || (w == second.wall() && sign == second.sign())) {
					continue;
				}
				double gap = Math.abs(Math.abs(w.height(p)) - radius);
				if (gap < best) {
					best = gap;
					third = Refine.Generator.line(w, sign);
				}
			}
			if (third == null || best > 1e-6 * size) {
				return p;
			}
			return refine(List.of(first, second, third), p);
		}
	}

	static double parameter(Vec o, Vec u, Vec q, Vec point) {
		double t = dot(sub(point, o), u);
		if (q.equals(ZERO)) {
			return t;
		}
		// Projection loses low bits on steep parabolas. Correct along the
		// tangent so evaluating the published curve recovers the shared vertex.
		Vec tangent = add(u, mul(q, 2 * t));
		return t + dot(sub(point, evaluate(o, u, q, t)), tangent) / dot(tangent, tangent);
	}

	Refine.Generator generator(Label label) {
		if (label.feature() instanceof Feature.Point fp) {
			return Refine.Generator.point(pointOf.get(fp.position()).position());
		}
		Wall w = wallOf.get(((Feature.Segment) label.feature()).site());
		return Refine.Generator.line(w, label.side() == Cell.Side.LEFT ? 1 : -1);
	}

	static Vec refine(List<Refine.Generator> triple, Vec p) {
		double conditioning = Refine.conditioning(triple, p);
		if (conditioning > 1e-2) {
			return p;
		}
		Vec x = Refine.solve(triple, p, conditioning);
		return x != null && x.distance(p) <= 1e-6 * Math.max(1, norm(p)) ? x : p;
	}

	/** Whether a1 - a0 and b1 - b0 are exactly parallel. */
	static boolean parallel(Vec a0, Vec a1, Vec b0, Vec b1) {
		// Equal coordinates decide axis-aligned cases exactly, including zero vectors.
		if (b0.y() == b1.y()) {
			return b0.x() == b1.x() || a0.y() == a1.y();
		}
		if (b0.x() == b1.x()) {
			return a0.x() == a1.x();
		}
		if (a0.x() == a1.x() || a0.y() == a1.y()) {
			return a0.x() == a1.x() && a0.y() == a1.y();
		}
		double x = (a1.x() - a0.x()) * (b1.y() - b0.y());
		double y = (a1.y() - a0.y()) * (b1.x() - b0.x());
		// Each product has two rounded differences and one multiplication.
		// For normal products the error is below 4 ulps each (subnormal
		// differences are exact). Allow for the final subtraction as well.
		if (Double.isFinite(x) && Double.isFinite(y) && Math.min(Math.abs(x), Math.abs(y)) >= Double.MIN_NORMAL
				&& Math.abs(x - y) > 16 * Math.ulp(Math.max(Math.abs(x), Math.abs(y)))) {
			return false;
		}
		return Exact.signum(new Exact.Poly() {
			@Override
			public <V> V eval(Exact.Arith<V> m) {
				return m.cross(m.sub(m.of(a1.x()), m.of(a0.x())), m.sub(m.of(a1.y()), m.of(a0.y())), m.sub(m.of(b1.x()), m.of(b0.x())),
						m.sub(m.of(b1.y()), m.of(b0.y())));
			}
		}) == 0;
	}

	private void boundary(Envelope box) {
		Vec a = new Vec(box.getMinX(), box.getMinY()), b = new Vec(box.getMaxX(), box.getMinY());
		Vec c = new Vec(box.getMaxX(), box.getMaxY()), d = new Vec(box.getMinX(), box.getMaxY());
		List<Vec> endpoints = new ArrayList<>();
		for (Piece edge : pieces) {
			Curve v = edge.curve;
			endpoints.add(v.at(v.min()));
			endpoints.add(v.at(v.max()));
		}
		for (Vec[] pair : List.of(new Vec[] { a, b }, new Vec[] { b, c }, new Vec[] { c, d }, new Vec[] { d, a })) {
			Vec p = pair[0], u = unit(sub(pair[1], p));
			double len = p.distance(pair[1]);
			List<Double> ts = new ArrayList<>(List.of(0d, len));
			for (Vec e : endpoints) {
				if (Math.abs(cross(sub(e, p), u)) <= 256 * Math.ulp(1.0)) {
					ts.add(Math.max(0, Math.min(len, dot(sub(e, p), u))));
				}
			}
			ts.sort(Double::compare);
			double start = 0;
			for (double t : ts) {
				if (t - start > 256 * Math.ulp(1.0)) {
					if (len - t <= 256 * Math.ulp(1.0)) {
						t = len;
					}
					Curve span = new Curve.Line(p, u, start, t);
					Vec probe = add(add(p, mul(u, mid(start, t))), mul(normal(u), Math.min(1e-8, (t - start) / 32)));
					pieces.add(new Piece(span, CLIP_BOUNDARY, label(probe), null));
					start = t;
				}
			}
		}
	}
}
