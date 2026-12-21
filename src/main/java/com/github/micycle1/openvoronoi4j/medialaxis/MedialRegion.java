package com.github.micycle1.openvoronoi4j.medialaxis;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LinearRing;
import org.locationtech.jts.geom.Polygon;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.geometry.PathSampler;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.topology.*;

/**
 * Connected group of interior feature cells separated only by feature
 * transitions or by pruned branches. At the inside corner of an L the two wall
 * cells and the corner's point cell form a single region. Its outline follows
 * the original walls and medial branches. A branch with the same region on both
 * sides stays in the graph but forms no tile boundary.
 *
 * <p>
 * A region can surround a hole. Use {@link #boundaries()} for all rings or
 * {@link #toPolygon(GeometryFactory, double)} for JTS export.
 */
public final class MedialRegion {
	private final List<Cell> cells;
	private final List<List<HalfEdge>> boundaries;

	static List<MedialRegion> extract(PolygonDiagram polygon, List<Edge> retained) {
		Set<Edge> barriers = new HashSet<>(retained);
		var result = new ArrayList<MedialRegion>();
		var seen = new HashSet<Cell>();
		for (Cell seed : polygon.interiorCells()) {
			if (!seen.add(seed)) {
				continue;
			}
			var members = new ArrayList<Cell>();
			var outline = new LinkedHashSet<HalfEdge>();
			members.add(seed);
			for (int i = 0; i < members.size(); i++) {
				for (HalfEdge h : members.get(i).halfEdges()) {
					if (h.edge().role() != Edge.Role.GENERATOR && !barriers.contains(h.edge())) {
						Cell other = h.oppositeCell().orElseThrow();
						if (seen.add(other)) {
							members.add(other);
						}
					} else {
						outline.add(h);
					}
				}
			}
			// With a single indentation in a hole, both sides of a spur
			// can reach one another around the hole via transitions.
			// A polygon ring cannot walk down the spur and back.
			var group = new HashSet<>(members);
			outline.removeIf(h -> group.contains(h.oppositeCell().orElseThrow()));
			result.add(new MedialRegion(members, group, outline));
		}
		return List.copyOf(result);
	}

	private MedialRegion(List<Cell> members, Set<Cell> group, Set<HalfEdge> outline) {
		cells = List.copyOf(members);
		var rings = new ArrayList<List<HalfEdge>>();
		while (!outline.isEmpty()) {
			HalfEdge first = outline.iterator().next();
			HalfEdge h = first;
			var ring = new ArrayList<HalfEdge>();
			do {
				if (!outline.remove(h)) {
					throw new VoronoiConstructionException("Overlapping medial region walks");
				}
				ring.add(h);
				h = h.next().orElseThrow();
				// Cross any internal seam at the same vertex, retaining the
				// region on the left. No coordinate matching is needed.
				while (group.contains(h.oppositeCell().orElseThrow())) {
					h = h.twin().next().orElseThrow();
				}
			} while (h != first);
			rings.add(List.copyOf(ring));
		}
		// After pruning a complete outer ring can contain only generators
		// while an inner ring consists entirely of retained bisectors.
		if (rings.size() > 1) {
			for (int i = 0; i < rings.size(); i++) {
				if (isShell(rings.get(i))) {
					Collections.swap(rings, 0, i);
					break;
				}
			}
		}
		boundaries = List.copyOf(rings);
	}

	// Signed area with the region on the left. Integrating cross(p, p')
	// for p = origin + axis*t + q*t^2 adds -cross(axis,q)*dt^3/3 to
	// the chord's contribution. Translate and scale to avoid large products.
	private static boolean isShell(List<HalfEdge> ring) {
		Vec origin = ring.get(0).source().orElseThrow().point();
		double scale = ring.stream().mapToDouble(h -> origin.distance(h.source().orElseThrow().point())).max().orElseThrow();
		double area = 0;
		for (HalfEdge h : ring) {
			Vec a = sub(h.source().orElseThrow().point(), origin);
			Vec b = sub(h.target().orElseThrow().point(), origin);
			area += (a.x() / scale) * (b.y() / scale) - (a.y() / scale) * (b.x() / scale);
			var c = h.edge().curve();
			double dt = c.max() - c.min();
			double width = dt / scale;
			double correction = cross(c.axis(), c.quadratic()) * dt * width * width / 3;
			area += h.isForward() ? -correction : correction;
		}
		return area > 0;
	}

	/** Original feature cells whose interiors make up this region. */
	public List<Cell> cells() {
		return cells;
	}

	/**
	 * Distinct input sites owning these cells, including shared endpoint owners.
	 */
	public List<Site> sites() {
		return cells.stream().flatMap(c -> c.owners().stream()).distinct().toList();
	}

	/** Outer ring in traversal order, with the region on the left. */
	public List<HalfEdge> boundary() {
		return boundaries.get(0);
	}

	/**
	 * Closed walks, shell first, then holes. Follow list order across a dissolved
	 * seam. The original half-edge next links still trace cells.
	 */
	public List<List<HalfEdge>> boundaries() {
		return boundaries;
	}

	/**
	 * Exports the shell and any holes with a positive finite chord tolerance in
	 * input units.
	 */
	public Polygon toPolygon(GeometryFactory factory, double tolerance) {
		var shell = factory.createLinearRing(PathSampler.coordinates(boundary(), tolerance));
		var holes = new LinearRing[boundaries.size() - 1];
		for (int i = 0; i < holes.length; i++) {
			holes[i] = factory.createLinearRing(PathSampler.coordinates(boundaries.get(i + 1), tolerance));
		}
		return factory.createPolygon(shell, holes);
	}
}
