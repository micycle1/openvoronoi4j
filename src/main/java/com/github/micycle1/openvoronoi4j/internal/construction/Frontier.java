package com.github.micycle1.openvoronoi4j.internal.construction;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Intervals.mid;
import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;
import static com.github.micycle1.openvoronoi4j.topology.Edge.Role.*;

import java.util.*;

import org.locationtech.jts.geom.Envelope;

import com.github.micycle1.openvoronoi4j.ConstructionStrategy;
import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.discovery.*;
import com.github.micycle1.openvoronoi4j.internal.numeric.Directions;
import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;
import com.github.micycle1.openvoronoi4j.internal.numeric.Exact;
import com.github.micycle1.openvoronoi4j.internal.numeric.Roots;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.PointSite;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;
import com.github.micycle1.openvoronoi4j.topology.Vertex;

/**
 * Analytic frontier in translated, scaled coordinates. Intersections with
 * competing features partition a bisector into intervals of constant nearest
 * contact.
 */
public final class Frontier {
	public record Label(Feature feature, Cell.Side side) {
		@Override
		public boolean equals(Object o) {
			return this == o || o instanceof Label l && side == l.side && feature.equals(l.feature);
		}

		@Override
		public int hashCode() {
			return 31 * feature.hashCode() + side.ordinal();
		}
	}

	public record Piece(Curve curve, Edge.Role role, Label left, Label right, Vec start, Vec end) {
	}

	private static final Vec ZERO = new Vec(0, 0), X = new Vec(1, 0), Y = new Vec(0, 1);
	// Directions closer than this can be parallel up to rounding.
	private static final double PARALLEL = 0x1p-40;
	private final Map<Vec, Feature.Point> points = new LinkedHashMap<>();
	private final List<Wall> walls = new ArrayList<>();
	private final Map<Vec, Key.Point> pointOf = new HashMap<>();
	private final Map<SegmentSite, Wall> wallOf = new HashMap<>();
	// Clipping and branch tracing run sequentially within this construction.
	private final Cuts cuts = new Cuts();
	// Competitors of the current branch other than its own generators.
	private final List<Vec> rivals = new ArrayList<>();
	private final List<Wall> rivalWalls = new ArrayList<>();
	private List<Piece> pieces = new ArrayList<>();
	private final Vec offset;
	private final double scale;
	private final Envelope box;
	private final Envelope finalClip;
	private final boolean pointDual;
	private CandidateGraph graph;
	// Shared by lines parallel up to rounding. Null if parallel means exactly so.
	private final Directions directions;
	private boolean contract;
	private final List<Edge> source;
	private final double radius;
	// Exhaustive point branches independently construct the same sorted
	// triple. Intern its center so assembly never snaps a short point edge.
	private final Map<Vec, Vec> centers = new HashMap<>();
	private final Map<Vec, Integer> order = new HashMap<>();
	private final Deque<Wall> pending = new ArrayDeque<>();
	private final Map<Vec, List<Wall>> fans = new HashMap<>();

	public Frontier(List<Site> sites, Envelope clip, ConstructionStrategy strategy, double radius, List<Edge> source) {
		this(sites, clip, strategy, radius, source, false);
	}

	/**
	 * @param rounded whether to treat lines parallel up to the rounding of the
	 *                input as parallel
	 */
	public Frontier(List<Site> sites, Envelope clip, ConstructionStrategy strategy, double radius, List<Edge> source, boolean rounded) {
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
		box = pointDual ? null : rectangle;
		finalClip = pointDual ? rectangle : null;
		directions = rounded ? new Directions(offset, scale) : null;
		if (rounded) {
			// Long segments fix a direction best. Shorter ones adopt it.
			sites.stream().filter(SegmentSite.class::isInstance).map(SegmentSite.class::cast).sorted(Comparator.comparingDouble(SegmentSite::length).reversed())
					.forEach(l -> directions.of(local(l.a()), local(l.b())));
		}
		Map<Vec, List<Site>> owners = new LinkedHashMap<>();
		for (Site s : sites) {
			if (s instanceof PointSite p) {
				owners.computeIfAbsent(p.point(), k -> new ArrayList<>()).add(s);
			}
			if (s instanceof SegmentSite l) {
				owners.computeIfAbsent(l.a(), k -> new ArrayList<>()).add(s);
				owners.computeIfAbsent(l.b(), k -> new ArrayList<>()).add(s);
				walls.add(new Wall(local(l.a()), local(l.b()), direction(local(l.a()), local(l.b())), l, walls.size()));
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

	/**
	 * Merge vertices joined by an edge at rounding level from here on. A build that
	 * fails without this can restart with it.
	 */
	public void contractNegligible() {
		contract = true;
	}

	public boolean contractsNegligible() {
		return contract;
	}

	public boolean hasNextWall() {
		return !pending.isEmpty();
	}

	boolean isSite(Vec p) {
		return points.containsKey(p);
	}

	private Vec direction(Vec a, Vec b) {
		return directions == null ? unit(sub(b, a)) : directions.of(a, b);
	}

	boolean parallel(Vec a, Vec b, Wall w) {
		return directions == null ? parallel(a, b, w.a(), w.b()) : Directions.parallel(directions.of(a, b), w.u());
	}

	/** Height of a point above a wall, exactly zero if collinear. */
	double offset(Wall w, Vec p) {
		double h = w.height(p);
		return Math.abs(h) <= 0x1p-30 * w.a().distance(p) && parallel(w.a(), p, w) ? 0 : h;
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
		var events = new Events(this);
		for (Edge edge : patch.removed) {
			events.remove(topology.geometry(edge));
		}
		events.join(topology, patch.removed, pieces);
		return new Edit(patch.removed, pieces);
	}

	/** Whether construct() already returned a clipped diagram. */
	public boolean clipped() {
		return box != null;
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
		double extent = new Exterior(directions).verify(points, walls, edges);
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
		Vec closest = null;
		for (var e : points.entrySet()) {
			double d = p.distance(e.getKey());
			if (closest == null
					|| (Math.abs(d - best) <= 4 * Math.ulp(best) ? dot(sub(p, mul(add(e.getKey(), closest), .5)), sub(e.getKey(), closest)) > 0 : d < best)) {
				closest = e.getKey();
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
		Vec start = edge.forward().source().map(v -> endpoints.computeIfAbsent(v, k -> local(k.point()))).orElse(null);
		Vec end = edge.reverse().source().map(v -> endpoints.computeIfAbsent(v, k -> local(k.point()))).orElse(null);
		clip(new Piece(normalized, edge.role(), left, right, start, end), box);
	}

	private void clip(Piece piece, Envelope bounds) {
		Curve c = piece.curve;
		Vec o = c.origin(), u = c.axis(), q = c.quadratic();
		double min = c.min(), max = c.max();
		cuts.clear();
		cuts.add(max);
		Map<Double, Vec> contacts = new HashMap<>();
		for (double x : new double[] { bounds.getMinX(), bounds.getMaxX() }) {
			Roots.solve(q.x(), u.x(), o.x() - x, t -> {
				if (Double.isFinite(t) && t > min && t < max) {
					cuts.add(t);
					contacts.put(t, new Vec(x, c.at(t).y()));
				}
			});
		}
		for (double y : new double[] { bounds.getMinY(), bounds.getMaxY() }) {
			Roots.solve(q.y(), u.y(), o.y() - y, t -> {
				if (Double.isFinite(t) && t > min && t < max) {
					cuts.add(t);
					contacts.put(t, new Vec(contacts.containsKey(t) ? contacts.get(t).x() : c.at(t).x(), y));
				}
			});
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
				Vec a = start == min ? piece.start : contacts.get(start);
				Vec b = end == max ? piece.end : contacts.get(end);
				pieces.add(new Piece(part, piece.role, piece.left, piece.right, a, b));
			}
			start = end;
		}
	}

	public boolean pointSeed() {
		return walls.isEmpty();
	}

	private void dualEdge(Vec a, Vec b, Vec start, Vec end) {
		Vec origin = mul(add(a, b), .5), axis = normal(direction(a, b));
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
			Map<Vertex, Vec> endpoints = new IdentityHashMap<>();
			source.forEach(edge -> clip(edge, endpoints));
			boundary(box);
			return pieces;
		}
		if (pointDual) {
			new PointDual(List.copyOf(points.keySet()), directions).emit(this::dualEdge);
			return pieces;
		}
		trace(points.keySet(), walls, null);
		if (!walls.isEmpty()) {
			new Events(this).join(null, Set.of(), pieces);
		}
		if (box != null) {
			List<Piece> plane = pieces;
			pieces = new ArrayList<>();
			for (Piece p : plane) {
				clip(p, box);
			}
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
				new Branch(mul(add(p, b), .5), normal(direction(p, b)), ZERO, p, b, null, null, BISECTOR).trace();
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
					// For unit normals the sum is exactly perpendicular to the difference.
					// When the walls are nearly parallel the difference cancels, and its
					// rotated direction is off by about ulp/|n|, which a far vertex
					// magnifies again by 1/|n|. The sum is well conditioned there. Keep
					// the difference otherwise: hub vertices traced along different
					// branches are paired by coordinate rank and must round alike. A
					// difference at rounding level means walls collinear up to rounding
					// (opposite fan spokes from cos/sin); their wedge is a sliver, which
					// stays inactive under the old direction, as for exactly collinear
					// walls, which are skipped above.
					Vec axis = normal(unit(n));
					if (norm(n) < .0625 && norm(n) > PARALLEL) {
						Vec m = add(w.n(), mul(v.n(), sign));
						axis = mul(unit(m), Math.signum(dot(m, axis)));
					}
					new Branch(origin, axis, ZERO, null, null, w, v, BISECTOR).trace();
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

		/** Whether ab is perpendicular to an axis up to rounding. */
		boolean level(Vec axis, Vec a, Vec b) {
			return directions != null && Math.abs(dot(axis, sub(b, a))) <= 0x1p-30 * a.distance(b) && dot(axis, direction(a, b)) == 0;
		}

		Poly distance2(Vec p) {
			return projection(p, X).squareLinear().plus(projection(p, Y).squareLinear());
		}

		void events() {
			rivals.clear();
			rivalWalls.clear();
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
				rivals.add(p);
				if (focus != null) {
					// Squared point distances cancel to an affine equation in x and y.
					Vec d = sub(p, focus);
					Poly g = projection(mul(add(p, focus), .5), d);
					// A contact level with the curve gives a coefficient of zero, for
					// instance on the line through both foci. Its rounded value would
					// otherwise give a spurious root near 1e16.
					boolean linear = level(u, focus, p) || second != null && parallel(focus, p, focus, second), quadratic = wall != null && level(wall.n(), focus, p);
					new Poly(g.c, linear ? 0 : g.b, quadratic ? 0 : g.a).roots(cuts);
				} else {
					distance2(p).minus(radius.squareLinear()).roots(cuts);
				}
			}
			for (Wall w : competitors) {
				if (w != wall && w != other) {
					rivalWalls.add(w);
				}
				// A separator projects to its defining endpoint for its entire length.
				// A rounded dot product can otherwise invent a cut near infinity.
				if (role == FEATURE_TRANSITION && w == wall) {
					continue;
				}
				// A wall exactly parallel to the foci is perpendicular to their bisector.
				// Its projection status is then constant and its distance is affine in t.
				boolean perpendicular = second != null && parallel(focus, second, w);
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
					(perpendicular ? new Poly(g.c, -2 * dot(u, w.n()) * offset(w, focus), 0) : g).roots(cuts);
				}
			}
			if (role == FEATURE_TRANSITION) {
				cuts.add(0d);
			}
		}

		boolean active(double t, Vec p) {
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
			// The rival that wins one interval often wins the next. Try it first.
			for (int i = 0; i < rivals.size(); i++) {
				Vec v = rivals.get(i);
				boolean wins;
				if (focus != null) {
					// Nearby foci can have identical rounded distances even on a parabola.
					// Cancel their common quadratic term before comparing.
					Vec d = sub(v, focus);
					wins = dot(sub(p, mul(add(v, focus), .5)), d) > 0;
				} else {
					wins = closer(v, p, r);
				}
				if (wins) {
					Collections.swap(rivals, 0, i);
					return false;
				}
			}
			for (int i = 0; i < rivalWalls.size(); i++) {
				Wall w = rivalWalls.get(i);
				if (role == FEATURE_TRANSITION && w.owns(focus) && parallel(w.a(), w.b(), wall)) {
					continue; // both end exactly here
				}
				if (w.interior(p)) {
					if ((w.a().equals(focus) || w.b().equals(focus) || w.a().equals(second) || w.b().equals(second))
							&& Math.min(w.along(p), w.length() - w.along(p)) > 128 * Math.ulp(Math.max(1, norm(p)))) {
						return false;
					}
					if (nearer(w, p, r)) {
						return false;
					}
				}
			}
			return true;
		}

		// Far outside the input, the heights of nearly parallel walls differ by less
		// than the rounding of their normals, which would cut a ray short. Compare
		// such ties exactly. Spokes of one hub have no gap between them to preserve.
		boolean nearer(Wall w, Vec p, double r) {
			double h = Math.abs(w.height(p));
			if (wall == null || Math.abs(cross(wall.u(), w.u())) > PARALLEL || w.owns(wall.a()) || w.owns(wall.b())
					|| Math.abs(h - r) > 64 * Math.ulp(Math.max(1, norm(p)))) {
				return h < r;
			}
			Feature second = other != null ? new Feature.Segment(other.site()) : points.get(focus);
			return Distances.closerThanBoth(world(p), w.site(), new Feature.Segment(wall.site()), second);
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
			if (walls.isEmpty()) {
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
								if (dot(inside, into) < 0 && parallel(w.a(), w.b(), wall)) {
									endpoint = side(w, p);
								}
							}
						}
						l = focus.equals(wall.b()) ? side(wall, p) : endpoint;
						r = focus.equals(wall.b()) ? endpoint : side(wall, p);
					}
				}
				if (left != null && (!keep || !left.equals(l) || !right.equals(r))) {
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
			Curve c = q.equals(ZERO) ? new Curve.Line(o, u, a, b) : new Curve.Parabola(o, u, q, a, b);
			pieces.add(new Piece(c, role, l, r, endpoint(a), endpoint(b)));
		}

		Vec endpoint(double t) {
			if (!Double.isFinite(t)) {
				return null;
			}
			if (role == GENERATOR) {
				return t == 0 ? wall.a() : wall.b();
			}
			return role == FEATURE_TRANSITION && t == 0 ? focus : at(t);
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
		Map<Vec, Vec> contacts = new LinkedHashMap<>();
		for (Piece edge : pieces) {
			contacts.put(edge.start, edge.start);
			contacts.put(edge.end, edge.end);
		}
		for (Vec corner : List.of(a, b, c, d)) {
			contacts.putIfAbsent(corner, corner);
		}
		for (Vec[] pair : List.of(new Vec[] { a, b }, new Vec[] { b, c }, new Vec[] { c, d }, new Vec[] { d, a })) {
			Vec p = pair[0], u = unit(sub(pair[1], p));
			List<Vec> side = new ArrayList<>();
			for (Vec e : contacts.values()) {
				if (cross(sub(e, p), u) == 0 && box.contains(e.x(), e.y())) {
					side.add(e);
				}
			}
			side.sort(Comparator.comparingDouble(e -> dot(e, u)));
			for (int i = 1; i < side.size(); i++) {
				Vec start = side.get(i - 1), end = side.get(i);
				double len = start.distance(end);
				double lo = dot(sub(start, p), u), hi = dot(sub(end, p), u);
				Curve span = lo < hi ? new Curve.Line(p, u, lo, hi) : new Curve.Line(start, u, 0, len);
				Vec probe = add(add(start, mul(u, len / 2)), mul(normal(u), Math.min(1e-8, len / 32)));
				pieces.add(new Piece(span, CLIP_BOUNDARY, label(probe), null, start, end));
			}
		}
	}
}
