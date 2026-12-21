package com.github.micycle1.openvoronoi4j;

import java.util.*;
import org.locationtech.jts.geom.*;

public final class Cell {
	public enum Side {
		LEFT, RIGHT, POINT
	}

	private final CellId id;
	private final Feature feature;
	private final Side side;
	private final List<HalfEdge> edges;

	Cell(int index, Feature feature, Side side, List<HalfEdge> edges) {
		this.id = new CellId(index);
		this.feature = feature;
		this.side = side;
		this.edges = List.copyOf(edges);
	}

	public CellId id() {
		return id;
	}

	public Feature feature() {
		return feature;
	}

	public Side side() {
		return side;
	}

	public List<Site> owners() {
		return feature.owners();
	}

	public List<HalfEdge> halfEdges() {
		return edges;
	}

	public List<Cell> neighbors() {
		return edges.stream().flatMap(e -> e.twin().cell().stream()).distinct().toList();
	}

	public boolean isUnbounded() {
		return edges.isEmpty() || edges.stream().anyMatch(h -> h.edge().isUnbounded());
	}

	/**
	 * The cell as a polygon, with each curved edge sampled so no chord strays more
	 * than {@code tolerance} from it. Vertices are taken exactly from the diagram,
	 * so neighbouring cells share their boundary points.
	 *
	 * @throws IllegalStateException if the cell is unbounded; clip the diagram
	 *                               first
	 */
	public Polygon toPolygon(GeometryFactory factory, double tolerance) {
		if (isUnbounded()) {
			throw new IllegalStateException("Cell " + id + " is unbounded; clip the diagram before converting cells to polygons");
		}
		var ring = new ArrayList<Coordinate>();
		for (HalfEdge h : edges) {
			List<Vec> points = h.edge().curve().sample(tolerance);
			boolean forward = h == h.edge().forward();
			// Interior samples only; the endpoints come from the shared vertices.
			ring.add(h.source().orElseThrow().position());
			for (int i = 1; i < points.size() - 1; i++) {
				ring.add(points.get(forward ? i : points.size() - 1 - i).coordinate());
			}
		}
		ring.add(new Coordinate(ring.get(0)));
		return factory.createPolygon(ring.toArray(Coordinate[]::new));
	}
}
