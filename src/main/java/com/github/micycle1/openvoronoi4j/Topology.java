package com.github.micycle1.openvoronoi4j;

import static com.github.micycle1.openvoronoi4j.internal.construction.Frontier.*;
import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.internal.construction.GraphView;
import com.github.micycle1.openvoronoi4j.internal.discovery.Key;

/**
 * Owned exclusively by a build. Its vertices, edges and cells become the
 * published graph.
 */
final class Topology implements GraphView {
	private final Map<Edge, Piece> geometry = new LinkedHashMap<>();
	final Set<Edge> edges = Collections.unmodifiableSet(geometry.keySet());
	final Set<Vertex> vertices = new LinkedHashSet<>();
	final Set<Cell> cells = new LinkedHashSet<>();
	private final Map<HalfEdge, Label> labels = new HashMap<>();
	private final Map<Key, Set<HalfEdge>> byFeature = new HashMap<>();
	private final Frontier frame;
	private int nextCell;
	// Dual endpoints are shared by identity, even when nearer than TOL.
	private Map<Vec, Vertex> events;
	private boolean seeding;

	// Normalized coordinates. Unlike an insertion-only KD tree, buckets can
	// forget retired vertices so a later cut cannot snap to a deleted event.
	private static final double TOL = Frontier.EVENT_TOLERANCE;
	private final Map<Vec, List<Vertex>> buckets = new HashMap<>();
	private final Map<Vertex, Vec> positions = new HashMap<>();

	Topology(Frontier frame) {
		this.frame = frame;
		seeding = frame.sharedPointEvents();
		events = seeding ? new IdentityHashMap<>() : null;
		replace(Set.of(), frame.construct());
		seeding = false;
		if (frame.hasNextWall() || !frame.needsClip()) {
			events = null;
		}
	}

	@Override
	public Piece geometry(Edge edge) {
		return geometry.get(edge);
	}

	@Override
	public Collection<HalfEdge> incident(Key feature) {
		return Collections.unmodifiableSet(byFeature.getOrDefault(feature, Set.of()));
	}

	void insertNext() {
		Edit edit = frame.nextPatch(this);
		replace(edit.removed(), edit.added());
	}

	int finish(int expansionLimit) {
		while (frame.hasNextWall()) {
			insertNext();
		}
		if (!frame.needsClip()) {
			return frame.certify(Collections.unmodifiableCollection(geometry.values()), expansionLimit);
		}
		Edit edit = frame.clipToRectangle(Collections.unmodifiableMap(geometry));
		// The single-site plane is represented by one cell with no edges to detach.
		if (edges.isEmpty()) {
			cells.clear();
		}
		replace(edit.removed(), edit.added());
		return 0;
	}

	private void replace(Set<Edge> removed, List<Piece> additions) {
		Set<Vertex> stars = new LinkedHashSet<>();
		Set<Key> changed = new LinkedHashSet<>();
		for (Edge e : removed) {
			geometry.remove(e);
			detach(e.forward(), stars, changed);
			detach(e.reverse(), stars, changed);
		}
		// Remove stale bucket entries before resolving any new endpoints.
		stars.removeIf(v -> {
			if (!v.isolated()) {
				return false;
			}
			retire(v);
			return true;
		});
		for (Piece p : additions) {
			Vertex a = vertex(p.start(), stars), b = vertex(p.end(), stars);
			if (a != null && a == b) {
				continue;
			}
			var e = new Edge(frame.world(p.curve()), p.role(), a, b);
			geometry.put(e, p);
			attach(e.forward(), p.left(), changed);
			attach(e.reverse(), p.right(), changed);
		}
		for (Vertex v : stars) {
			if (v.isolated()) {
				retire(v);
				continue;
			}
			for (int i = 0; i < v.degree(); i++) {
				HalfEdge h = v.outgoing(i);
				h.twin().unlinkNext();
				Label label = labels.get(h);
				if (label != null) {
					changed.add(frame.key(label.feature()));
				}
			}
			connect(v);
		}
		for (Key key : changed) {
			repairCells(byFeature.getOrDefault(key, Set.of()));
		}
		if (edges.isEmpty() && frame.features().size() == 1) {
			cell(new Label(frame.features().get(0), Cell.Side.POINT), List.of());
		}
		if (cells.isEmpty()) {
			throw new VoronoiConstructionException("No positive-area cells");
		}
	}

	private void detach(HalfEdge h, Set<Vertex> stars, Set<Key> changed) {
		Label label = labels.remove(h);
		if (label != null) {
			Key key = frame.key(label.feature());
			changed.add(key);
			byFeature.get(key).remove(h);
			cells.remove(h.cell().orElseThrow());
			h.assign(null);
		}
		h.unlinkNext();
		h.source().ifPresent(v -> {
			v.remove(h);
			stars.add(v);
		});
	}

	private void attach(HalfEdge h, Label label, Set<Key> changed) {
		if (label == null) {
			return;
		}
		labels.put(h, label);
		Key key = frame.key(label.feature());
		changed.add(key);
		byFeature.computeIfAbsent(key, k -> new LinkedHashSet<>()).add(h);
	}

	private void repairCells(Collection<HalfEdge> boundary) {
		// One feature can have several closed cycles. Group open chains by
		// side, as in the middle strip of three collinear points.
		Map<Label, List<HalfEdge>> open = new LinkedHashMap<>();
		Set<HalfEdge> seen = new HashSet<>();
		for (HalfEdge h : boundary) {
			h.cell().ifPresent(cells::remove);
			if (h.source().isEmpty()) {
				open.computeIfAbsent(labels.get(h), k -> new ArrayList<>()).addAll(walk(h, seen));
			}
		}
		open.forEach(this::cell);
		for (HalfEdge h : boundary) {
			if (!seen.contains(h)) {
				cell(labels.get(h), walk(h, seen));
			}
		}
	}

	private static Vec bucket(Vec p) {
		return new Vec(Math.floor(p.x() / TOL), Math.floor(p.y() / TOL));
	}

	private Vertex vertex(Vec p, Set<Vertex> stars) {
		if (p == null) {
			return null;
		}
		if (events != null) {
			Vertex shared = events.get(p);
			if (shared != null && vertices.contains(shared)) {
				stars.add(shared);
				return shared;
			}
			if (shared != null || seeding && frame.isPointEvent(p)) {
				Vertex v = register(p, bucket(p));
				events.put(p, v);
				stars.add(v);
				return v;
			}
		}
		Vec bin = bucket(p);
		// Incident pieces often share an exact endpoint. Only a miss needs
		// the tolerance search across neighboring buckets.
		var exact = buckets.get(bin);
		if (exact != null) {
			for (Vertex v : exact) {
				if (positions.get(v).equals(p)) {
					stars.add(v);
					return v;
				}
			}
		}
		Vertex nearest = null;
		double best = TOL;
		for (int i = -1; i <= 1; i++) {
			for (int j = -1; j <= 1; j++) {
				List<Vertex> candidates = buckets.get(new Vec(bin.x() + i, bin.y() + j));
				if (candidates == null) {
					continue;
				}
				for (Vertex v : candidates) {
					double distance = positions.get(v).distance(p);
					if (distance <= best) {
						best = distance;
						nearest = v;
					}
				}
			}
		}
		if (nearest == null) {
			nearest = register(p, bin);
		}
		stars.add(nearest);
		return nearest;
	}

	private Vertex register(Vec p, Vec bin) {
		var v = new Vertex(frame.world(p));
		vertices.add(v);
		positions.put(v, p);
		buckets.computeIfAbsent(bin, k -> new ArrayList<>()).add(v);
		return v;
	}

	private void retire(Vertex v) {
		vertices.remove(v);
		Vec key = bucket(positions.remove(v));
		var bin = buckets.get(key);
		bin.remove(v);
		if (bin.isEmpty()) {
			buckets.remove(key);
		}
	}

	private void connect(Vertex v) {
		v.sort();
		for (int i = 0; i < v.degree(); i++) {
			HalfEdge h = v.outgoing(i);
			HalfEdge in = h.twin(), next = null;
			// A convex point cell has one outgoing edge at this event.
			// The clockwise predecessor avoids a quadratic scan on large fans.
			if (seeding) {
				HalfEdge previous = v.outgoing(i == 0 ? v.degree() - 1 : i - 1);
				if (previous != h && Objects.equals(labels.get(in), labels.get(previous))) {
					in.link(previous);
					continue;
				}
			}
			double best = Double.POSITIVE_INFINITY;
			for (int j = 0; j < v.degree(); j++) {
				HalfEdge candidate = v.outgoing(j);
				if (candidate == h || !Objects.equals(labels.get(in), labels.get(candidate))) {
					continue;
				}
				Vec a = direction(h), b = direction(candidate);
				double turn = Math.atan2(cross(b, a), dot(a, b));
				if (turn < 0) {
					turn += 2 * Math.PI;
				}
				if (turn < best) {
					best = turn;
					next = candidate;
				}
			}
			if (next == null) {
				throw new VoronoiConstructionException("Open boundary at " + v.point() + " for " + labels.get(in) + " incident "
						+ v.outgoing().stream().map(e -> e.edge().role() + ":" + labels.get(e)).toList());
			}
			in.link(next);
		}
	}

	private Vec direction(HalfEdge h) {
		Curve c = h.edge().curve();
		return h == h.edge().forward() ? c.tangent(c.min()) : mul(c.tangent(c.max()), -1);
	}

	private List<HalfEdge> walk(HalfEdge first, Set<HalfEdge> seen) {
		List<HalfEdge> path = new ArrayList<>();
		HalfEdge h = first;
		while (h != null && seen.add(h)) {
			path.add(h);
			h = h.next().orElse(null);
		}
		if (h != null && h != first) {
			throw new VoronoiConstructionException("Boundary orbits overlap");
		}
		return path;
	}

	private void cell(Label label, List<HalfEdge> path) {
		var c = new Cell(nextCell++, label.feature(), label.side(), path);
		cells.add(c);
		path.forEach(h -> h.assign(c));
	}
}
