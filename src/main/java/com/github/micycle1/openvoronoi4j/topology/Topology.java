package com.github.micycle1.openvoronoi4j.topology;

import static com.github.micycle1.openvoronoi4j.internal.construction.Frontier.*;
import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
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
	private final Map<HalfEdge, Label> labels = new HashMap<>();
	private final Map<Key, Set<HalfEdge>> byFeature = new HashMap<>();
	private final Frontier frame;
	private int nextCell;
	private final Map<Vec, Vertex> events = new IdentityHashMap<>();
	private final Map<Vertex, Vec> positions = new HashMap<>();
	private boolean seeding;

	Topology(Frontier frame) {
		this.frame = frame;
		seeding = frame.pointSeed();
		replace(Set.of(), frame.construct());
		seeding = false;
	}

	@Override
	public Piece geometry(Edge edge) {
		return geometry.get(edge);
	}

	@Override
	public Collection<HalfEdge> incident(Key feature) {
		return Collections.unmodifiableSet(byFeature.getOrDefault(feature, Set.of()));
	}

	@Override
	public Collection<Edge> star(Vec vertex) {
		Vertex v = events.get(vertex);
		var edges = new ArrayList<Edge>(v.degree());
		for (int i = 0; i < v.degree(); i++) {
			edges.add(v.outgoing(i).edge());
		}
		return edges;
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
				throw new VoronoiConstructionException("No cell for point " + p.position());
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

	private Vertex vertex(Vec p, Set<Vertex> stars) {
		if (p == null) {
			return null;
		}
		Vertex v = events.computeIfAbsent(p, event -> {
			var created = new Vertex(frame.world(event));
			vertices.add(created);
			positions.put(created, event);
			return created;
		});
		stars.add(v);
		return v;
	}

	private void retire(Vertex v) {
		vertices.remove(v);
		events.remove(positions.remove(v));
	}

	private void connect(Vertex v) {
		v.sort();
		Label[] outgoing = new Label[v.degree()];
		for (int i = 0; i < outgoing.length; i++) {
			outgoing[i] = labels.get(v.outgoing(i));
		}
		for (int i = 0; i < outgoing.length; i++) {
			HalfEdge h = v.outgoing(i);
			HalfEdge in = h.twin(), next = null;
			Label label = labels.get(in);
			// A convex point cell has one outgoing edge at this event.
			// The clockwise predecessor avoids a quadratic scan on large fans.
			if (seeding) {
				int previous = i == 0 ? outgoing.length - 1 : i - 1;
				if (previous != i && Objects.equals(label, outgoing[previous])) {
					in.link(v.outgoing(previous));
					continue;
				}
			}
			// Usually only one edge continues the cell. Angles just break ties.
			double best = Double.NaN;
			for (int j = 0; j < outgoing.length; j++) {
				if (j == i || !Objects.equals(label, outgoing[j])) {
					continue;
				}
				HalfEdge candidate = v.outgoing(j);
				if (next == null) {
					next = candidate;
					continue;
				}
				if (Double.isNaN(best)) {
					best = turn(h, next);
				}
				double turn = turn(h, candidate);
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

	private static double turn(HalfEdge h, HalfEdge candidate) {
		Vec a = direction(h), b = direction(candidate);
		double turn = Math.atan2(cross(b, a), dot(a, b));
		return turn < 0 ? turn + 2 * Math.PI : turn;
	}

	private static Vec direction(HalfEdge h) {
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
