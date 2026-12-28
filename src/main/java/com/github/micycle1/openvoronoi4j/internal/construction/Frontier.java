package com.github.micycle1.openvoronoi4j.internal.construction;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;
import static com.github.micycle1.openvoronoi4j.topology.Edge.Role.*;

import java.util.*;

import org.locationtech.jts.geom.Envelope;

import com.github.micycle1.openvoronoi4j.ConstructionStrategy;
import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.discovery.*;
import com.github.micycle1.openvoronoi4j.internal.numeric.Exact;
import com.github.micycle1.openvoronoi4j.internal.construction.Domain.Polynomial;
import com.github.micycle1.openvoronoi4j.internal.construction.Domain.Span;
import com.github.micycle1.openvoronoi4j.internal.construction.Locus.XY;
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

	public record Piece(Curve curve, Edge.Role role, Label left, Label right, Vec start, Vec end, Locus.Section section) {
		public Piece(Curve curve, Edge.Role role, Label left, Label right, Vec start, Vec end) {
			this(curve, role, left, right, start, end, null);
		}
	}

	/** Diagnostic counts for sign comparisons escalated to interval and exact arithmetic. */
	public static long[] escalations() {
		return new long[] { Scalar.FILTERED.sum(), Scalar.EXACT.sum() };
	}

	private final Map<Wall, Locus.Line> lines = new HashMap<>();
	private final Map<Vec, Locus.XY> positions = new IdentityHashMap<>();

	Locus.Line line(Wall w) {
		return lines.computeIfAbsent(w, Locus.Line::of);
	}

	Label labelOf(Vec point) {
		return new Label(points.get(point), Cell.Side.POINT);
	}

	Vec event(Locus.XY xy) {
		Vec v = xy.vec();
		positions.put(v, xy);
		return v;
	}

	void discard(Vec point) {
		positions.remove(point);
	}

	Locus.XY position(Vec point) {
		return positions.computeIfAbsent(point, Locus.XY::of);
	}

	private Vec centre(Vec a, Vec b, Vec c) {
		var x = Locus.XY.of(a);
		var u = Locus.XY.of(b).sub(x);
		var v = Locus.XY.of(c).sub(x);
		var den = Scalar.TWO.mul(u.normal().dot(v));
		return event(x.add(u.normal().mul(v.norm2()).sub(v.normal().mul(u.norm2())).div(den)));
	}

	private final Map<Vec, Feature.Point> points = new LinkedHashMap<>();
	private final List<Wall> walls = new ArrayList<>();
	private final Map<Vec, Key.Point> pointOf = new HashMap<>();
	private final Map<SegmentSite, Wall> wallOf = new HashMap<>();
	private List<Piece> pieces = new ArrayList<>();
	private final Vec offset;
	private final double scale;
	private final Envelope box;
	private final Envelope finalClip;
	private final boolean pointDual;
	private CandidateGraph graph;
	private final List<Edge> source;
	private final double radius;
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
		box = pointDual ? null : rectangle;
		finalClip = pointDual ? rectangle : null;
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

	boolean isSite(Vec p) {
		return points.containsKey(p);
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
		var events = new Events(this, Math.abs(inserted.u().x()) >= Math.abs(inserted.u().y()));
		for (Edge edge : patch.removed) {
			events.remove(topology.geometry(edge));
		}
		events.join(pieces);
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
		double x = -c.tangent(0).x() / (2 * q.x()), y = -c.tangent(0).y() / (2 * q.y());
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
				: new Curve.Parabola(world(c.origin()), c.axis(), mul(c.quadratic(), 1 / scale), c.min() * scale, c.max() * scale, ((Curve.Parabola) c).shift() * scale);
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

	private Label label(XY p) {
		Scalar best = null;
		Label result = null;
		for (var entry : points.entrySet()) {
			Scalar d = p.sub(XY.of(entry.getKey())).norm2();
			if (best == null || d.compareTo(best) < 0) {
				best = d;
				result = new Label(entry.getValue(), Cell.Side.POINT);
			}
		}
		for (Wall w : walls) {
			var line = line(w);
			XY v = p.sub(line.a());
			if (v.dot(line.d()).sign() <= 0 || p.sub(line.b()).dot(line.d()).sign() >= 0) continue;
			Scalar h = v.dot(line.d().normal()), d = h.sq().div(line.d().norm2());
			if (d.compareTo(best) < 0) {
				best = d;
				result = line.side(h.sign());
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
		Curve normalized = c instanceof Curve.Line ? new Curve.Line(o, u, min, max) : new Curve.Parabola(o, u, q, min, max, ((Curve.Parabola) c).shift() / scale);
		Label left = incident(edge.forward()), right = incident(edge.reverse());
		Vec start = edge.forward().source().map(v -> endpoints.computeIfAbsent(v, k -> local(k.point()))).orElse(null);
		Vec end = edge.reverse().source().map(v -> endpoints.computeIfAbsent(v, k -> local(k.point()))).orElse(null);
		// The public line can lose the low bit of its midpoint. Recover the
		// perpendicular bisector from its sites before intersecting the box.
		if (left.feature instanceof Feature.Point a && right.feature instanceof Feature.Point b) {
			var locus = Locus.points(this, local(a.position()), local(b.position()));
			Scalar lo = start == null ? null : locus.parameter(position(start));
			Scalar hi = end == null ? null : locus.parameter(position(end));
			if (lo == null || hi == null || lo.compareTo(hi) < 0) {
				var section = new Locus.Section(locus, new Span(lo, hi));
				clip(new Piece(normalized, edge.role(), left, right, start, end, section), box);
				return;
			}
		}
		clip(new Piece(normalized, edge.role(), left, right, start, end), box);
	}

	private boolean touches(Vec endpoint, boolean x, double value) {
		if (endpoint == null) return false;
		XY p = position(endpoint);
		return (x ? p.x() : p.y()).compareTo(Scalar.of(value)) == 0;
	}

	// An endpoint lying on a side is a root of its inequality, but the rounded
	// curve can cross just beside it and add a second contact. Divide by the
	// known factors, which are positive inside the span.
	private static Polynomial deflate(Polynomial p, Scalar lo, Scalar hi) {
		if (lo != null && hi != null) {
			return new Polynomial(p.a().neg(), Scalar.ZERO, Scalar.ZERO);
		}
		var quotient = new Polynomial(p.b().add(p.a().mul(lo != null ? lo : hi)), p.a(), Scalar.ZERO);
		return lo != null ? quotient : quotient.neg();
	}

	private void clip(Piece piece, Envelope bounds) {
		Curve c = piece.curve;
		var section = piece.section;
		Span span = section == null ? new Span(Double.isFinite(c.min()) ? Scalar.of(c.min()) : null,
				Double.isFinite(c.max()) ? Scalar.of(c.max()) : null) : section.span();
		Domain domain = new Domain(span);
		// Each rectangle side supplies a strict quadratic inequality. Keep the
		// parameter object of each new bound so tangencies share one vertex.
		Map<Scalar, Vec> contacts = new IdentityHashMap<>();
		for (int i = 0; i < 4; i++) {
			boolean x = i < 2, lower = (i & 1) == 0;
			double value = x ? lower ? bounds.getMinX() : bounds.getMaxX() : lower ? bounds.getMinY() : bounds.getMaxY();
			Polynomial p;
			if (section != null) {
				XY base = XY.of(x ? new Vec(value, 0) : new Vec(0, value));
				p = section.locus().project(base, XY.of(x ? new Vec(1, 0) : new Vec(0, 1)));
			} else {
				Vec u = c.tangent(0), q = c.quadratic();
				p = new Polynomial(Scalar.of(x ? c.origin().x() : c.origin().y()).sub(Scalar.of(value)),
						Scalar.of(x ? u.x() : u.y()), Scalar.of(x ? q.x() : q.y()));
			}
			p = lower ? p : p.neg();
			boolean start = touches(piece.start, x, value), end = touches(piece.end, x, value);
			domain.positive(start || end ? deflate(p, start ? span.lo() : null, end ? span.hi() : null) : p, true, !(start || end));
			if (domain.empty()) return;
			for (Span part : domain.spans()) {
				for (Scalar t : new Scalar[] {part.lo(), part.hi()}) {
					if (t == null || t == span.lo() || t == span.hi() || contacts.containsKey(t)) continue;
					XY pt = section == null ? XY.of(c.origin()).add(XY.of(c.tangent(0)).add(XY.of(c.quadratic()).mul(t)).mul(t))
							: section.locus().at(t);
					Scalar side = Scalar.of(value);
					contacts.put(t, event(x ? new XY(side, pt.y()) : new XY(pt.x(), side)));
				}
			}
		}
		for (Span part : domain.spans()) {
			Vec a = part.lo() == span.lo() ? piece.start : contacts.get(part.lo());
			Vec b = part.hi() == span.hi() ? piece.end : contacts.get(part.hi());
			Curve curve;
			if (section != null) {
				curve = section.locus().curve(part, a);
			} else {
				double lo = part.lo().rounded(), hi = part.hi().rounded();
				double shift = c instanceof Curve.Parabola p ? p.shift() : 0;
				Vec origin = c.origin();
				if (!(lo < hi)) {
					origin = a;
					shift += lo;
					lo = 0;
					hi = part.hi().sub(part.lo()).rounded();
				}
				curve = c instanceof Curve.Line ? new Curve.Line(origin, c.axis(), lo, hi)
						: new Curve.Parabola(origin, c.axis(), c.quadratic(), lo, hi, shift);
			}
			pieces.add(new Piece(curve, piece.role, piece.left, piece.right, a, b, section == null ? null : section.clipped(part)));
		}
	}

	// Compare incident germs in the same circular order as atan2. If
	// tangents coincide, signed curvature orders the outgoing branches.
	public static int compareDirections(Piece a, boolean forwardA, Piece b, boolean forwardB) {
		XY u = tangent(a, forwardA), v = tangent(b, forwardB);
		int halfU = half(u), halfV = half(v);
		if (halfU != halfV) return Integer.compare(halfU, halfV);
		int cross = Scalar.crossSign(u.x(), u.y(), v.x(), v.y());
		if (cross != 0) return -cross;
		return curvature(a, u).compareTo(curvature(b, v));
	}

	private static int half(XY d) {
		int sign = d.y().sign();
		if (sign != 0) return sign < 0 ? 0 : 1;
		return d.x().sign() > 0 ? 1 : 2;
	}

	private static XY tangent(Piece p, boolean forward) {
		if (p.section != null) return p.section.tangent(forward);
		if (p.role == GENERATOR) {
			var site = ((Feature.Segment) p.left.feature).site();
			XY d = XY.of(site.b()).sub(XY.of(site.a()));
			return forward ? d : d.mul(Scalar.ONE.neg());
		}
		Curve c = p.curve;
		return XY.of(forward ? c.tangent(c.min()) : mul(c.tangent(c.max()), -1));
	}

	private static Scalar curvature(Piece p, XY d) {
		if (p.curve instanceof Curve.Line) return Scalar.ZERO;
		XY q = p.section == null ? XY.of(p.curve.quadratic()) : p.section.locus().quadratic();
		Scalar norm2 = d.norm2();
		return d.normal().dot(q).div(norm2.mul(norm2.sqrt()));
	}

	private void dualEdge(Vec a, Vec b, Vec start, Vec end) {
		var locus = Locus.points(this, a, b);
		var span = new Domain.Span(start == null ? null : locus.parameterOnLine(position(start)),
				end == null ? null : locus.parameterOnLine(position(end)));
		pieces.add(new Piece(locus.curve(span, start), BISECTOR, labelOf(a), labelOf(b), start, end, new Locus.Section(locus, span)));
	}

	public List<Piece> construct() {
		if (source != null) {
			Map<Vertex, Vec> endpoints = new IdentityHashMap<>();
			source.forEach(edge -> clip(edge, endpoints));
			boundary(box);
			return pieces;
		}
		if (pointDual) {
			var dual = new PointDual(List.copyOf(points.keySet()), this::centre);
			dual.emit(this::dualEdge);
			return pieces;
		}
		trace(points.keySet(), walls, null);
		new Events(this).join(pieces);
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
			Key.Point key = new Key.Point(p);
			for (Key neighbor : graph.of(key)) {
				if (neighbor instanceof Key.Point point && order.get(point.position()) < order.get(p)) {
					Locus.points(this, p, point.position()).trace(graph.competitors(key, point), pieces);
				}
			}
		}
		for (Wall w : lines) {
			for (Key neighbor : graph.of(w)) {
				if (neighbor instanceof Key.Point point) {
					var locus = Locus.pointWall(this, point.position(), line(w));
					if (locus != null) locus.trace(graph.competitors(point, w), pieces);
				} else if (neighbor instanceof Wall v && v.order() < w.order()) {
					for (int sign : new int[] {1, -1}) {
						var locus = Locus.walls(this, line(w), line(v), sign);
						if (locus != null) locus.trace(graph.competitors(w, v), pieces);
					}
				}
			}
			if (inserted == null || w == inserted) {
				pieces.add(new Piece(new Curve.Line(w.a(), w.u(), 0, w.length()), GENERATOR, line(w).side(1), line(w).side(-1), w.a(), w.b()));
			}
		}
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

	// An interior edge ending at the perimeter requires its left-hand
	// cell to continue along the counterclockwise perimeter. At multiway
	// contacts cancel the interior continuations first.
	private static void contact(Map<Vec, Map<Label, Integer>> contacts, Vec p, Label in, Label out) {
		var balance = contacts.computeIfAbsent(p, k -> new LinkedHashMap<>());
		balance.merge(in, 1, Integer::sum);
		balance.merge(out, -1, Integer::sum);
	}

	private record Border(Vec start, Vec end, Vec direction, Scalar length, Label change) {}

	private void boundary(Envelope box) {
		Vec a = new Vec(box.getMinX(), box.getMinY()), b = new Vec(box.getMaxX(), box.getMinY());
		Vec c = new Vec(box.getMaxX(), box.getMaxY()), d = new Vec(box.getMinX(), box.getMaxY());
		Map<Vec, Map<Label, Integer>> contacts = new IdentityHashMap<>();
		for (Piece edge : pieces) {
			contact(contacts, edge.start, edge.right, edge.left);
			contact(contacts, edge.end, edge.left, edge.right);
		}
		List<Border> border = new ArrayList<>();
		Label owner = null;
		for (Vec[] pair : List.of(new Vec[] { a, b }, new Vec[] { b, c }, new Vec[] { c, d }, new Vec[] { d, a })) {
			Vec u = unit(sub(pair[1], pair[0]));
			XY axis = XY.of(u), normal = axis.normal();
			Scalar height = position(pair[0]).dot(normal);
			var side = new TreeMap<Scalar, Vec>();
			for (Vec e : contacts.keySet()) {
				XY point = position(e);
				if (point.dot(normal).compareTo(height) == 0) {
					side.put(point.dot(axis), e);
				}
			}
			for (Vec corner : pair) side.putIfAbsent(position(corner).dot(axis), corner);
			var previous = side.firstEntry();
			for (var next : side.tailMap(previous.getKey(), false).entrySet()) {
				Vec start = previous.getValue();
				Label change = null;
				for (var entry : contacts.getOrDefault(start, Map.of()).entrySet()) {
					if (entry.getValue() > 0) change = entry.getKey();
				}
				if (change != null) owner = change;
				border.add(new Border(start, next.getValue(), u, next.getKey().sub(previous.getKey()), change));
				previous = next;
			}
		}
		// With no change anywhere on the perimeter, a single cell owns
		// it. Otherwise the last change carries around to the first side.
		if (owner == null) owner = label(XY.of(a).add(XY.of(c)).div(Scalar.TWO));
		for (Border part : border) {
			if (part.change != null) owner = part.change;
			var curve = new Curve.Line(part.start, part.direction, 0, part.length.rounded());
			pieces.add(new Piece(curve, CLIP_BOUNDARY, owner, null, part.start, part.end));
		}
	}
}
