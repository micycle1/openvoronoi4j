package com.github.micycle1.openvoronoi4j.internal.construction;

import java.util.*;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Piece;
import com.github.micycle1.openvoronoi4j.internal.discovery.CandidateGraph;
import com.github.micycle1.openvoronoi4j.internal.discovery.Key;
import com.github.micycle1.openvoronoi4j.internal.discovery.Wall;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;

/**
 * Clip old bisectors during the conflict walk. Trace new branches and
 * reconsider transitions at shared endpoints.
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
				Key other = topology.key(h.twin());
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
		Set<Edge> tested = new HashSet<>();
		while (!queue.isEmpty()) {
			Cell cell = queue.remove();
			if (!visited.add(cell)) {
				continue;
			}
			reached.add(topology.key(cell.halfEdges().get(0)));
			for (HalfEdge h : cell.halfEdges()) {
				Edge edge = h.edge();
				if (!tested.add(edge)) {
					continue;
				}
				Piece piece = topology.geometry(edge);
				boolean retrace = retrace(piece, wall);
				if (conflictIntervals(frame, piece, wall, retrace ? null : this) > 0) {
					if (!retrace) {
						removed.add(edge);
					}
					queue.add(h.twin().cell().orElseThrow());
				}
			}
		}
		return reached;
	}

	// A transition may change its endpoint label at a shared tip. Bisectors
	// already have exact projection limits. Clip each surviving span locally:
	// retracing a whole pair would duplicate its other, untouched spans.
	private static boolean retrace(Piece e, Wall inserted) {
		return e.role() == Edge.Role.FEATURE_TRANSITION && inserted.owns(e.curve().origin());
	}

	public static int conflictIntervals(Frontier frame, Piece e, Wall s) {
		return conflictIntervals(frame, e, s, null);
	}

	private static int conflictIntervals(Frontier frame, Piece e, Wall s, SegmentPatch patch) {
		if (e.section() == null) return 0;
		var locus = e.section().locus();
		var span = e.section().span();
		if (locus.misses(s, span)) return 0;
		var losses = locus.conflicts(frame.line(s), span);
		if (!losses.isEmpty() && patch != null) {
			Domain keep = new Domain(span);
			for (var lost : losses) keep.remove(lost);
			for (var part : keep.spans()) locus.emit(part, e.left(), e.right(), patch.additions, e);
		}
		return losses.size();
	}
}
