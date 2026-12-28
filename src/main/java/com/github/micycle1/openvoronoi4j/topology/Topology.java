package com.github.micycle1.openvoronoi4j.topology;

import static com.github.micycle1.openvoronoi4j.internal.construction.Frontier.*;

import java.util.*;

import com.github.micycle1.openvoronoi4j.internal.discovery.DiscoveryFailure;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.internal.construction.GraphView;
import com.github.micycle1.openvoronoi4j.internal.discovery.Key;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;

/**
 * Owned exclusively by a build. Its vertices, edges and cells become the
 * published graph.
 */
final class Topology implements GraphView {
	private final Map<Edge, Piece> geometry = new LinkedHashMap<>();
	final Set<Edge> edges = Collections.unmodifiableSet(geometry.keySet());
	final Set<Vertex> vertices = new LinkedHashSet<>();
	final Set<Cell> cells = new LinkedHashSet<>();
	private final Map<Key, Set<HalfEdge>> byFeature = new HashMap<>();
	private final Frontier frame;
	private int nextCell;
	private final Map<Vec, Vertex> events = new IdentityHashMap<>();

	Topology(Frontier frame) {
		this.frame = frame;
		replace(Set.of(), frame.construct());
	}

	@Override
	public Piece geometry(Edge edge) {
		return edge.piece;
	}

	@Override
	public Key key(HalfEdge edge) {
		return edge.key;
	}

	/** Drops construction data from the elements before they are published. */
	void release() {
		for (Edge e : edges) {
			e.piece = null;
			for (HalfEdge h : List.of(e.forward(), e.reverse())) {
				h.label = null;
				h.key = null;
			}
		}
		vertices.forEach(v -> v.event = null);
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
		if (!frame.clipped()) {
			requireCells();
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

	// The cell of a point without walls always has positive area on the whole
	// plane. Rounding must not remove it silently.
	private void requireCells() {
		if (edges.isEmpty()) {
			return;
		}
		for (Feature feature : frame.features()) {
			if (feature instanceof Feature.Point p && p.owners().stream().noneMatch(SegmentSite.class::isInstance) && incident(frame.key(p)).isEmpty()) {
				throw new DiscoveryFailure("No cell for point " + p.position());
			}
		}
	}

	private void replace(Set<Edge> removed, List<Piece> additions) {
		Set<Vertex> stars = new LinkedHashSet<>();
		Set<Key> changed = new LinkedHashSet<>();
		for (Edge e : removed) {
			geometry.remove(e);
			detach(e.forward(), stars, changed);
			detach(e.reverse(), stars, changed);
		}
		// Retire isolated vertices before attaching the replacement pieces.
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
			e.piece = p;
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
				if (h.key != null) {
					changed.add(h.key);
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
			throw new DiscoveryFailure("No positive-area cells");
		}
	}

	private void detach(HalfEdge h, Set<Vertex> stars, Set<Key> changed) {
		if (h.key != null) {
			changed.add(h.key);
			byFeature.get(h.key).remove(h);
			h.label = null;
			h.key = null;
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
		Key key = frame.key(label.feature());
		h.label = label;
		h.key = key;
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
				open.computeIfAbsent(h.label, k -> new ArrayList<>()).addAll(walk(h, seen));
			}
		}
		open.forEach(this::cell);
		for (HalfEdge h : boundary) {
			if (!seen.contains(h)) {
				cell(h.label, walk(h, seen));
			}
		}
	}

	private Vertex vertex(Vec p, Set<Vertex> stars) {
		if (p == null) {
			return null;
		}
		Vertex v = events.computeIfAbsent(p, event -> {
			var created = new Vertex(frame.world(event));
			vertices.add(created);
			created.event = event;
			return created;
		});
		stars.add(v);
		return v;
	}

	private void retire(Vertex v) {
		vertices.remove(v);
		events.remove(v.event);
		v.event = null;
	}

	private void connect(Vertex v) {
		v.sort((a, b) -> Frontier.compareDirections(a.edge().piece, a == a.edge().forward(),
				b.edge().piece, b == b.edge().forward()));
		// A face on the left of an incoming half-edge continues along the
		// first matching outgoing half-edge clockwise from its twin.
		for (int i = 0; i < v.degree(); i++) {
			HalfEdge in = v.outgoing(i).twin();
			Label label = in.label;
			int j = i;
			do {
				j = j == 0 ? v.degree() - 1 : j - 1;
			} while (j != i && !Objects.equals(label, v.outgoing(j).label));
			if (j == i) {
				throw new DiscoveryFailure("Open boundary at " + v.point() + " for " + label + " incident "
						+ v.outgoing().stream().map(e -> e.edge().role() + ":" + e.label).toList());
			}
			in.link(v.outgoing(j));
		}
	}

	private List<HalfEdge> walk(HalfEdge first, Set<HalfEdge> seen) {
		List<HalfEdge> path = new ArrayList<>();
		HalfEdge h = first;
		while (h != null && seen.add(h)) {
			path.add(h);
			h = h.next().orElse(null);
		}
		if (h != null && h != first) {
			throw new DiscoveryFailure("Boundary orbits overlap");
		}
		return path;
	}

	private void cell(Label label, List<HalfEdge> path) {
		var c = new Cell(nextCell++, label.feature(), label.side(), path);
		cells.add(c);
		path.forEach(h -> h.assign(c));
	}
}
