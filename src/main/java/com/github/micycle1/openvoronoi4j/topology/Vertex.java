package com.github.micycle1.openvoronoi4j.topology;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import org.locationtech.jts.geom.Coordinate;

import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.Site;

/** Finite junction of incident half-edges, including clip corners. */
public final class Vertex {
	private final Vec point;
	private final List<HalfEdge> outgoing = new ArrayList<>();

	Vertex(Vec point) {
		this.point = point;
	}

	void add(HalfEdge edge) {
		outgoing.add(edge);
	}

	/** Immutable vertex coordinates. */
	public Vec point() {
		return point;
	}

	/** Distinct features meeting at this vertex. */
	public List<Feature> incidentFeatures() {
		return cells().stream().map(Cell::feature).distinct().toList();
	}

	/** Distance to the nearest input site. */
	public double clearance() {
		// Any incident cell supplies the radius. Avoid collecting the
		// entire star every time a branch visits a high-degree junction.
		for (HalfEdge h : outgoing) {
			var cell = h.cell();
			if (cell.isPresent()) {
				return cell.get().owners().get(0).distance(point);
			}
		}
		throw new IllegalStateException("Vertex has no incident cells");
	}

	/** Fresh JTS coordinate for this vertex. */
	public Coordinate position() {
		return point.coordinate();
	}

	void remove(HalfEdge edge) {
		outgoing.remove(edge);
	}

	boolean isolated() {
		return outgoing.isEmpty();
	}

	void sort() {
		if (outgoing.size() < 2) {
			return;
		}
		// Evaluate each angle once rather than in every comparison.
		var spokes = new Spoke[outgoing.size()];
		for (int i = 0; i < spokes.length; i++) {
			HalfEdge h = outgoing.get(i);
			Curve c = h.edge().curve();
			Vec d = h == h.edge().forward() ? c.tangent(c.min()) : mul(c.tangent(c.max()), -1);
			spokes[i] = new Spoke(h, Math.atan2(d.y(), d.x()));
		}
		Arrays.sort(spokes, Comparator.comparingDouble(Spoke::angle));
		for (int i = 0; i < spokes.length; i++) {
			outgoing.set(i, spokes[i].edge);
		}
	}

	private record Spoke(HalfEdge edge, double angle) {
	}

	/**
	 * Number of geometric edges meeting here, including clip and generator edges.
	 */
	public int degree() {
		return outgoing.size();
	}

	HalfEdge outgoing(int index) {
		return outgoing.get(index);
	}

	/** Half-edges starting here, ordered by outgoing tangent angle. */
	public List<HalfEdge> outgoing() {
		return List.copyOf(outgoing);
	}

	/** All edges in outgoing tangent order. */
	public List<Edge> incidentEdges() {
		return outgoing.stream().map(HalfEdge::edge).toList();
	}

	/** Only boundaries between competing features, in outgoing tangent order. */
	public List<Edge> incidentBisectors() {
		return incidentEdges().stream().filter(Edge::isBisector).toList();
	}

	/** Input sites owning incident cells, counting a shared site once. */
	public List<Site> incidentSites() {
		return cells().stream().flatMap(c -> c.owners().stream()).distinct().toList();
	}

	/**
	 * Distinct closest positions on the incident features. Shared endpoints count
	 * once.
	 */
	public List<Vec> contacts() {
		// A segment and its endpoint feature meet on an endpoint normal.
		// Use the endpoint exactly even when the rounded vertex projects
		// a fraction of an ulp into the segment.
		Map<Site, Vec> contacts = new LinkedHashMap<>();
		for (Feature feature : incidentFeatures()) {
			if (feature instanceof Feature.Point p) {
				p.owners().forEach(s -> contacts.put(s, p.position()));
			} else if (feature instanceof Feature.Segment segment) {
				contacts.computeIfAbsent(segment.site(), s -> s.closest(point));
			}
		}
		return contacts.values().stream().distinct().toList();
	}

	/** Distinct cells meeting at this vertex. */
	public List<Cell> cells() {
		return outgoing.stream().flatMap(e -> e.cell().stream()).distinct().toList();
	}
}
