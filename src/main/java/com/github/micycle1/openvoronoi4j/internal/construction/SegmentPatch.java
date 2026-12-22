package com.github.micycle1.openvoronoi4j.internal.construction;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Intervals.mid;
import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Piece;
import com.github.micycle1.openvoronoi4j.internal.discovery.CandidateGraph;
import com.github.micycle1.openvoronoi4j.internal.discovery.Key;
import com.github.micycle1.openvoronoi4j.internal.discovery.Wall;
import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;
import com.github.micycle1.openvoronoi4j.internal.numeric.Roots;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;

/**
 * Clip old bisectors during the conflict walk. Trace new branches and
 * reconsider transitions and adjacent parabolas at shared endpoints.
 */
public final class SegmentPatch implements CandidateGraph {
	final Set<Edge> removed = new LinkedHashSet<>();
	final List<Piece> additions = new ArrayList<>();
	private final Wall inserted;
	final Set<Vec> points = new LinkedHashSet<>();
	final Set<Wall> walls = new LinkedHashSet<>();
	private final Map<Key, Set<Key>> pairs = new LinkedHashMap<>();
	private final Map<Key, Competitors> neighbors = new HashMap<>();

	SegmentPatch(Frontier frame, GraphView topology, Wall s) {
		inserted = s;
		var reached = discover(frame, topology, s);
		for (Key key : reached) {
			pair(s, key);
			Set<Vec> contacts = new LinkedHashSet<>();
			Set<Wall> lines = new LinkedHashSet<>();
			lines.add(s);
			if (key instanceof Wall w) {
				lines.add(w);
			} else if (key instanceof Key.Point p) {
				// A point whose cell has no area is still the tip of its walls.
				lines.addAll(frame.fan(p.position()));
			}
			// An unchanged neighbor can still terminate a new branch.
			for (HalfEdge h : topology.incident(key)) {
				Edge e = h.edge();
				if (e.role() == Edge.Role.GENERATOR) {
					continue;
				}
				Key other = frame.key(h.twin().cell().orElseThrow().feature());
				if (other instanceof Key.Point v) {
					contacts.add(v.position());
				}
				if (other instanceof Wall w) {
					lines.add(w);
				}
				if (e.role() != Edge.Role.FEATURE_TRANSITION || !reached.contains(other) || !retrace(topology.geometry(e), s) || !removed.add(e)) {
					continue;
				}
				if (key instanceof Wall u && other instanceof Wall v) {
					// A collinear continuation is emitted by the earlier wall's endpoint branch.
					Vec endpoint = v.owns(u.a()) ? u.a() : u.b();
					pair(u.order() < v.order() ? u : v, new Key.Point(endpoint));
				} else {
					pair(key, other);
				}
			}
			for (Wall w : lines) {
				contacts.add(w.a());
				contacts.add(w.b());
			}
			neighbors.put(key, new Competitors(List.copyOf(contacts), List.copyOf(lines)));
		}
		for (Key key : pairs.keySet()) {
			if (key instanceof Key.Point v) {
				points.add(v.position());
			}
			if (key instanceof Wall w) {
				walls.add(w);
			}
		}
	}

	private void pair(Key a, Key b) {
		pairs.computeIfAbsent(a, k -> new LinkedHashSet<>()).add(b);
		pairs.computeIfAbsent(b, k -> new LinkedHashSet<>()).add(a);
	}

	@Override
	public Collection<Key> of(Key key) {
		return pairs.get(key);
	}

	/**
	 * The previous neighbors of either feature, and the inserted segment. They are
	 * enough because they bound the previous cell: past the edge shared with a
	 * neighbor, that neighbor stays at least as close as the feature itself.
	 */
	@Override
	public Competitors competitors(Key a, Key b) {
		if (a.equals(inserted) || b.equals(inserted)) {
			return neighbors.get(a.equals(inserted) ? b : a);
		}
		Competitors left = neighbors.get(a), right = neighbors.get(b);
		Set<Vec> contacts = new LinkedHashSet<>(left.points());
		Set<Wall> lines = new LinkedHashSet<>(left.walls());
		contacts.addAll(right.points());
		lines.addAll(right.walls());
		return new Competitors(contacts, lines);
	}

	/**
	 * The open segment is strictly won. Just inside either endpoint the old winner
	 * is that point or one of its incident walls. Seed the entire fan, including
	 * zero-angle ties. No point-location index is needed.
	 */
	private Set<Key> discover(Frontier frame, GraphView topology, Wall wall) {
		Set<Key> reached = new LinkedHashSet<>();
		for (Vec endpoint : List.of(wall.a(), wall.b())) {
			reached.add(new Key.Point(endpoint));
			reached.addAll(frame.fan(endpoint));
		}
		var queue = new ArrayDeque<Cell>();
		for (Key key : reached) {
			for (HalfEdge h : topology.incident(key)) {
				queue.add(h.cell().orElseThrow());
			}
		}
		Set<Cell> visited = new HashSet<>();
		Cuts ts = new Cuts();
		Set<Edge> tested = new HashSet<>();
		while (!queue.isEmpty()) {
			Cell cell = queue.remove();
			if (!visited.add(cell)) {
				continue;
			}
			reached.add(frame.key(cell.feature()));
			for (HalfEdge h : cell.halfEdges()) {
				Edge edge = h.edge();
				if (!tested.add(edge)) {
					continue;
				}
				Piece piece = topology.geometry(edge);
				boolean retrace = retrace(piece, wall);
				if (conflictIntervals(frame, piece, wall, ts, retrace ? null : this) > 0) {
					if (retrace && edge.role() == Edge.Role.BISECTOR) {
						pair(frame.key(piece.left().feature()), frame.key(piece.right().feature()));
					}
					if (!retrace || edge.role() == Edge.Role.BISECTOR) {
						removed.add(edge);
					}
					queue.add(h.twin().cell().orElseThrow());
				}
			}
		}
		return reached;
	}

	// Shared endpoints can relabel a transition. When the focus of a
	// parabola becomes the tip of an adjacent spoke, recompute its domain
	// with both projection constraints together (simultaneous end cuts).
	private static boolean retrace(Piece e, Wall inserted) {
		if (e.role() == Edge.Role.FEATURE_TRANSITION) {
			return inserted.owns(e.curve().origin());
		}
		if (!(e.curve() instanceof Curve.Parabola)) {
			return false;
		}
		Feature left = e.left().feature(), right = e.right().feature();
		Vec focus = (left instanceof Feature.Point p ? p : (Feature.Point) right).position();
		var old = (left instanceof Feature.Segment s ? s : (Feature.Segment) right).site();
		var site = inserted.site();
		return focus.equals(site.a()) && (old.a().equals(site.b()) || old.b().equals(site.b()))
				|| focus.equals(site.b()) && (old.a().equals(site.a()) || old.b().equals(site.a()));
	}

	private static void cuts(Curve c, Vec base, Vec normal, Cuts ts) {
		Roots.solve(dot(c.quadratic(), normal), dot(c.axis(), normal), dot(sub(c.origin(), base), normal), ts);
	}

	public static int conflictIntervals(Frontier frame, Piece e, Wall s) {
		return conflictIntervals(frame, e, s, new Cuts(), null);
	}

	private static int conflictIntervals(Frontier frame, Piece e, Wall s, Cuts ts, SegmentPatch patch) {
		if (e.role() == Edge.Role.GENERATOR || e.role() == Edge.Role.CLIP_BOUNDARY) {
			return 0;
		}
		Curve c = e.curve();
		ts.clear();
		Key first = frame.key(e.left().feature()), second = frame.key(e.right().feature());
		Wall oldWall = first instanceof Wall u ? u : second instanceof Wall v ? v : null;
		Vec focus = oldWall == null ? ((Key.Point) first).position() : null;
		boolean fixedProjection = focus != null && frame.parallel(focus, ((Key.Point) second).position(), s);
		if (!fixedProjection) {
			cuts(c, s.a(), s.u(), ts);
			cuts(c, s.b(), s.u(), ts);
		}
		// A defining endpoint loses strictly throughout the projection strip.
		// Squared-distance roots here would just approximate a double root.
		boolean endpoint = first instanceof Key.Point x && s.owns(x.position()) || second instanceof Key.Point y && s.owns(y.position());
		if (!endpoint && oldWall != null) {
			// |new height| = |old height| gives two quadratics, even on a parabola.
			// Anchor both heights at the common endpoint to preserve the zero root.
			var w = s.owns(oldWall.b()) ? oldWall.reversed() : oldWall;
			if (s.b().equals(w.a())) {
				s = s.reversed();
			}
			for (int sign : new int[] { -1, 1 }) {
				Vec normal = add(s.n(), mul(w.n(), sign));
				Roots.solve(dot(c.quadratic(), normal), dot(c.axis(), normal), s.height(c.origin()) + sign * w.height(c.origin()), ts);
			}
		} else if (!endpoint) {
			// Point-point bisector is linear. Compare squared distances.
			Vec delta = sub(c.origin(), focus);
			double a = dot(s.n(), c.axis()), b = s.height(c.origin());
			// Parallel to the foci, both quadratic terms and those of the origin cancel.
			Roots.solve(fixedProjection ? 0 : a * a - dot(c.axis(), c.axis()), fixedProjection ? 2 * a * frame.offset(s, focus) : 2 * (a * b - dot(c.axis(), delta)),
					b * b - dot(delta, delta), ts);
		}
		ts.add(c.max());
		ts.sort();
		int intervals = 0;
		double lo = c.min(), start = lo;
		// Stream maximal surviving spans into the edit. Until the first loss
		// there is nothing to allocate, even if many cuts subdivide the edge.
		for (int i = 0; i < ts.size(); i++) {
			double hi = ts.get(i);
			if (hi > c.max()) {
				break;
			}
			if (hi > lo) {
				double t = mid(lo, hi);
				Vec p = c.at(t);
				double r = oldWall == null ? p.distance(focus) : Math.abs(oldWall.height(p));
				double gap = Math.abs(s.height(p)) - r;
				double along = s.along(fixedProjection ? c.origin() : p);
				double guard = 64 * Math.ulp(Math.max(1, norm(p)));
				boolean lost = false;
				if (endpoint && along > guard && along < s.length() - guard) {
					lost = true;
				} else if (along >= -guard && along <= s.length() + guard) {
					if (Math.abs(gap) <= guard || along <= guard || along >= s.length() - guard) {
						// A shared endpoint can round into the open projection strip.
						lost = Distances.closerThanBoth(frame.world(p), s.site(), e.left().feature(), e.right().feature());
					} else {
						lost = gap < 0;
					}
				}
				if (lost) {
					if (patch != null && start < lo) {
						patch.retain(frame, e, start, lo);
					}
					intervals++;
					start = hi;
				}
				lo = hi;
			}
		}
		if (patch != null && intervals > 0 && start < c.max()) {
			patch.retain(frame, e, start, c.max());
		}
		return intervals;
	}

	private void retain(Frontier frame, Piece e, double lo, double hi) {
		Curve c = e.curve();
		Vec start = lo == c.min() ? e.start() : crossing(frame, e, lo);
		Vec end = hi == c.max() ? e.end() : crossing(frame, e, hi);
		double a = lo == c.min() ? lo : Frontier.parameter(c.origin(), c.axis(), c.quadratic(), start);
		double b = hi == c.max() ? hi : Frontier.parameter(c.origin(), c.axis(), c.quadratic(), end);
		if (a < b && a >= c.min() && b <= c.max()) {
			lo = a;
			hi = b;
		}
		Curve span = c instanceof Curve.Line ? new Curve.Line(c.origin(), c.axis(), lo, hi) : new Curve.Parabola(c.origin(), c.axis(), c.quadratic(), lo, hi);
		additions.add(new Piece(span, e.role(), e.left(), e.right(), start, end));
	}

	private Vec crossing(Frontier frame, Piece e, double t) {
		Vec p = e.curve().at(t);
		var line = Refine.Generator.line(inserted, inserted.height(p) > 0 ? 1 : -1);
		var left = frame.generator(e.left());
		var right = frame.generator(e.right());
		if (e.role() == Edge.Role.FEATURE_TRANSITION && left.wall() != null && right.wall() != null) {
			// The collinear walls give identical constraints. Use their common
			// endpoint to constrain the crossing to the transition normal.
			right = Refine.Generator.point(e.curve().origin());
		}
		return Frontier.refine(List.of(left, right, line), p);
	}
}
