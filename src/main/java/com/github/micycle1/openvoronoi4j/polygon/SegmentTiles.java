package com.github.micycle1.openvoronoi4j.polygon;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import org.locationtech.jts.geom.*;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.SiteId;
import com.github.micycle1.openvoronoi4j.topology.*;

/**
 * Merges the cells of a clipped diagram into one region per segment. Each
 * corner cell is halved by the ray bisecting it, which leaves the corner
 * opposite the bisector of the two segments. The cell is star-shaped around the
 * corner, so the ray leaves it once.
 *
 * <p>
 * Works on a refined copy of the half-edges, where the end of a ray also splits
 * the edge for the cell across it. Regions then share all their vertices.
 */
final class SegmentTiles {
	/** Relative distance below which a ray passes through an existing vertex. */
	private static final double SNAP = 1e-12;

	/** Directed piece of an edge or ray, with its owner on the left. */
	private static final class Arc {
		final Coordinate start;
		final List<Coordinate> interior;
		Arc twin, next;
		SiteId owner;

		Arc(Coordinate start, List<Coordinate> interior) {
			this.start = start;
			this.interior = interior;
		}

		void pair(Arc other) {
			twin = other;
			other.twin = this;
		}
	}

	/** New vertex inside an edge, with the arc leaving it in each direction. */
	private static final class Split {
		final double t;
		Arc forward, reverse;

		Split(double t) {
			this.t = t;
		}
	}

	/** Bisecting ray of a corner cell and the segments on either side of it. */
	private record Corner(Vec position, Vec ray, SiteId left, SiteId right) {
		double side(Vec p) {
			return cross(ray, sub(p, position));
		}
	}

	/** Start of a boundary walk, at a split or else at the source of an edge. */
	private record Cut(HalfEdge edge, Split split) {
	}

	/** Boundary walks to the right of the ray begin at right, others at left. */
	private record Halves(Corner corner, Cut right, Cut left) {
	}

	private final Map<Feature, Corner> corners = new HashMap<>();
	private final Map<Edge, List<Split>> splits = new HashMap<>();
	private final Map<HalfEdge, Arc> first = new HashMap<>();
	private final List<Arc> arcs = new ArrayList<>();
	private final double tolerance;

	/** Geometry per segment ID, without the segments that own no area. */
	static Map<SiteId, Geometry> build(PolygonDiagram polygon, GeometryFactory factory, double tolerance) {
		return new SegmentTiles(polygon, tolerance).merge(factory);
	}

	private SegmentTiles(PolygonDiagram polygon, double tolerance) {
		this.tolerance = tolerance;
		// A clip can remove the corner itself, so find the rays on the whole plane.
		for (Cell cell : polygon.unclipped().diagram().cells()) {
			if (cell.isPointCell()) {
				corners.put(cell.feature(), corner(cell));
			}
		}
		var halves = new HashMap<Cell, Halves>();
		var whole = new HashMap<Cell, SiteId>();
		for (Cell cell : polygon.diagram().cells()) {
			if (cell.feature() instanceof Feature.Segment s) {
				whole.put(cell, s.site().id());
			} else {
				divide(cell, corners.get(cell.feature()), halves, whole);
			}
		}
		polygon.diagram().edges().forEach(this::refine);
		for (Cell cell : polygon.diagram().cells()) {
			var ring = link(cell);
			if (halves.containsKey(cell)) {
				separate(ring, halves.get(cell));
			} else {
				ring.forEach(a -> a.owner = whole.get(cell));
			}
		}
	}

	// The neighbours identify the two segments. Where rings touch at a vertex
	// the corner has further owners, which do not border this cell.
	private static Corner corner(Cell cell) {
		var b = ((Feature.Point) cell.feature()).position();
		for (HalfEdge in : cell.halfEdges()) {
			HalfEdge out = in.next().orElse(null);
			if (out != null && in.edge().role() == Edge.Role.FEATURE_TRANSITION && out.edge().role() == Edge.Role.FEATURE_TRANSITION) {
				SegmentSite left = segment(in), right = segment(out);
				Vec u = away(left, b), v = away(right, b);
				// Both sums point along the bisector. The first cancels at a
				// straight corner and the second at a spike.
				Vec inner = mul(add(u, v), -1), outer = add(mul(normal(u), -1), normal(v));
				return new Corner(b, unit(norm(inner) > norm(outer) ? inner : outer), left.id(), right.id());
			}
		}
		throw new VoronoiConstructionException("No segments beside corner " + b);
	}

	private static SegmentSite segment(HalfEdge h) {
		return ((Feature.Segment) h.oppositeCell().orElseThrow().feature()).site();
	}

	private static Vec away(SegmentSite s, Vec end) {
		return unit(s.a().equals(end) ? sub(s.b(), s.a()) : sub(s.a(), s.b()));
	}

	private void divide(Cell cell, Corner corner, Map<Cell, Halves> halves, Map<Cell, SiteId> whole) {
		var ring = cell.halfEdges();
		int n = ring.size();
		var side = new int[n];
		double extreme = 0;
		for (int i = 0; i < n; i++) {
			Vec p = ring.get(i).source().orElseThrow().point();
			double d = corner.side(p);
			side[i] = Math.abs(d) <= SNAP * p.distance(corner.position()) ? 0 : (int) Math.signum(d);
			if (Math.abs(d) > Math.abs(extreme)) {
				extreme = d;
			}
		}
		int changes = 0, toRight = 0, toLeft = 0;
		for (int i = 0; i < n; i++) {
			int j = i + 1;
			while (side[j % n] == 0 && j < i + n) {
				j++;
			}
			if (side[i] * side[j % n] < 0) {
				changes++;
				if (side[i] > 0) {
					toRight = i;
				} else {
					toLeft = i;
				}
			}
		}
		// A clip can leave only one side. Slivers can also be too thin to divide.
		if (changes != 2) {
			whole.put(cell, extreme < 0 ? corner.right() : corner.left());
			return;
		}
		halves.put(cell, new Halves(corner, cut(ring, side, toRight, corner), cut(ring, side, toLeft, corner)));
	}

	private Cut cut(List<HalfEdge> ring, int[] side, int i, Corner corner) {
		int j = (i + 1) % ring.size();
		if (side[j] == 0) {
			return new Cut(ring.get(j), null);
		}
		HalfEdge h = ring.get(i);
		Curve c = h.edge().curve();
		double lo = c.min(), hi = c.max();
		boolean positive = side[h.isForward() ? i : j] > 0;
		for (double t = lo + (hi - lo) / 2; t > lo && t < hi && hi - lo > SNAP * SNAP * (c.max() - c.min()); t = lo + (hi - lo) / 2) {
			if (corner.side(c.at(t)) > 0 == positive) {
				lo = t;
			} else {
				hi = t;
			}
		}
		var existing = splits.computeIfAbsent(h.edge(), k -> new ArrayList<>());
		// The rays of two facing corners often meet, for example by symmetry.
		for (Split s : existing) {
			if (Math.abs(s.t - lo) <= SNAP * (c.max() - c.min())) {
				return new Cut(h, s);
			}
		}
		var split = new Split(lo);
		existing.add(split);
		return new Cut(h, split);
	}

	private void refine(Edge edge) {
		var inner = splits.getOrDefault(edge, List.of()).stream().sorted(Comparator.comparingDouble(s -> s.t)).toList();
		Curve c = edge.curve();
		Coordinate start = position(edge.forward());
		Arc previous = null;
		for (int i = 0; i <= inner.size(); i++) {
			Split from = i == 0 ? null : inner.get(i - 1), to = i == inner.size() ? null : inner.get(i);
			Coordinate end = to == null ? position(edge.reverse()) : c.at(to.t).coordinate();
			var samples = part(c, from == null ? c.min() : from.t, to == null ? c.max() : to.t).sample(tolerance);
			var interior = samples.subList(1, samples.size() - 1).stream().map(Vec::coordinate).toList();
			var reversed = new ArrayList<>(interior);
			Collections.reverse(reversed);
			var forward = new Arc(start, interior);
			var reverse = new Arc(end, reversed);
			forward.pair(reverse);
			arcs.add(forward);
			arcs.add(reverse);
			if (from == null) {
				first.put(edge.forward(), forward);
			} else {
				from.forward = forward;
				previous.next = forward;
				reverse.next = previous.twin;
			}
			if (to == null) {
				first.put(edge.reverse(), reverse);
			} else {
				to.reverse = reverse;
			}
			previous = forward;
			start = end;
		}
	}

	private static Coordinate position(HalfEdge h) {
		return h.source().orElseThrow().position();
	}

	private static Curve part(Curve c, double min, double max) {
		return c instanceof Curve.Parabola p ? new Curve.Parabola(p.origin(), p.axis(), p.quadratic(), min, max, p.shift())
				: new Curve.Line(c.origin(), c.axis(), min, max);
	}

	// Arcs around the cell in order. Links between arcs of one edge exist already.
	private List<Arc> link(Cell cell) {
		var result = new ArrayList<Arc>();
		for (HalfEdge h : cell.halfEdges()) {
			Arc a = first.get(h);
			while (true) {
				result.add(a);
				if (a.next == null) {
					break;
				}
				a = a.next;
			}
			a.next = first.get(h.next().orElseThrow());
		}
		return result;
	}

	// Insert both directions of the ray between its two ends on the ring.
	private void separate(List<Arc> ring, Halves halves) {
		int right = ring.indexOf(arc(halves.right())), left = ring.indexOf(arc(halves.left())), n = ring.size();
		Arc a = ring.get(right), b = ring.get(left);
		var closeRight = new Arc(b.start, List.of());
		var closeLeft = new Arc(a.start, List.of());
		closeRight.pair(closeLeft);
		closeRight.next = a;
		closeLeft.next = b;
		ring.get((left + n - 1) % n).next = closeRight;
		ring.get((right + n - 1) % n).next = closeLeft;
		closeRight.owner = halves.corner().right();
		closeLeft.owner = halves.corner().left();
		arcs.add(closeRight);
		arcs.add(closeLeft);
		for (int i = right; i != left; i = (i + 1) % n) {
			ring.get(i).owner = halves.corner().right();
		}
		for (int i = left; i != right; i = (i + 1) % n) {
			ring.get(i).owner = halves.corner().left();
		}
	}

	private Arc arc(Cut cut) {
		return cut.split() == null ? first.get(cut.edge()) : cut.edge().isForward() ? cut.split().forward : cut.split().reverse;
	}

	private Map<SiteId, Geometry> merge(GeometryFactory factory) {
		var pieces = new HashMap<SiteId, List<Polygon>>();
		var seen = new HashSet<Arc>();
		for (Arc origin : arcs) {
			if (origin.owner == null || origin.twin.owner == origin.owner || seen.contains(origin)) {
				continue;
			}
			var ring = new CoordinateList();
			Arc a = origin;
			do {
				if (!seen.add(a)) {
					throw new VoronoiConstructionException("Overlapping segment region walks");
				}
				ring.add(a.start, false);
				a.interior.forEach(p -> ring.add(p, false));
				a = a.next;
				// Cross seams at the same vertex, keeping the region on the left.
				while (a.twin.owner == a.owner) {
					a = a.twin.next;
				}
			} while (a != origin);
			ring.closeRing();
			// A closed ring needs three distinct positions to enclose any area.
			if (ring.size() > 3) {
				pieces.computeIfAbsent(origin.owner, k -> new ArrayList<>()).add(factory.createPolygon(ring.toCoordinateArray()));
			}
		}
		var result = new HashMap<SiteId, Geometry>();
		pieces.forEach((id, list) -> result.put(id, list.size() == 1 ? list.get(0) : factory.createMultiPolygon(list.toArray(Polygon[]::new))));
		return result;
	}
}
