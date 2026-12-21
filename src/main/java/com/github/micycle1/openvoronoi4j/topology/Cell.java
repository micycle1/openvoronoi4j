package com.github.micycle1.openvoronoi4j.topology;

import java.util.*;

import org.locationtech.jts.geom.*;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.Site;

/**
 * A region where the same part of a point or segment is closest.
 * For example, a single horizontal segment from (0, 0) to (10, 0)
 * divides the plane into four cells:
 * <ul>
 * <li>Two endpoint cells, one to the left of x = 0 and one to the right of x = 10.
 * Both have side {@link Side#POINT}.</li>
 * <li>Two cells between those vertical lines, one above the segment
 * ({@link Side#LEFT}) and one below ({@link Side#RIGHT}).</li>
 * </ul>
 * The nearest point in either of the middle cells lies along the segment.
 * Reversing the segment swaps the left and right labels.
 *
 * <p>Use {@link #owners()} to find the inputs that own this region.
 * For example, two walls meeting at a corner can share the same endpoint
 * cell. Use {@link #neighbors()} to find cells across its edges.
 */
public final class Cell {
	/** Left or right relative to segment direction, or POINT for a point feature. */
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

	/** Identifies this cell within its diagram. */
	public CellId id() {
		return id;
	}

	/** Closest geometric feature in this region. */
	public Feature feature() {
		return feature;
	}

	/** For a segment, gives the side seen while walking from its start to its end. Point features always give {@link Side#POINT}. */
	public Side side() {
		return side;
	}

	/** Input sites sharing this feature. */
	public List<Site> owners() {
		return feature.owners();
	}

	/**
	 * Returns the directed edges around this cell. Follow
	 * {@link HalfEdge#twin()} to cross an edge into the adjoining cell:
	 * <pre>{@code
	 * for (HalfEdge h : cell.halfEdges()) {
	 *     h.twin().cell().ifPresent(neighbor -> System.out.println(neighbor.id()));
	 * }
	 * }</pre>
	 * A boundary along the clip rectangle has no neighboring cell.
	 * An unbounded cell can have several open chains.
	 */
	public List<HalfEdge> halfEdges() {
		return edges;
	}

	/** Geometric edges in the same order as {@link #halfEdges()}. */
	public List<Edge> edges() {
		return edges.stream().map(HalfEdge::edge).toList();
	}

	/**
	 * Groups the directed edges into continuous walks. A cell covering the
	 * entire plane has no boundaries. Each open walk starts at infinity.
	 */
	public List<Boundary> boundaries() {
		var result = new ArrayList<Boundary>();
		int start = 0;
		for (int i = 0; i < edges.size(); i++) {
			if (i + 1 == edges.size() || edges.get(i).next().orElse(null) != edges.get(i + 1)) {
				result.add(new Boundary(edges.subList(start, i + 1)));
				start = i + 1;
			}
		}
		return List.copyOf(result);
	}

	/** True when the nearest feature is a point, including a segment endpoint. */
	public boolean isPointCell() {
		return feature instanceof Feature.Point;
	}

	/** True when the nearest feature is the interior of a segment. */
	public boolean isSegmentCell() {
		return feature instanceof Feature.Segment;
	}

	/** Distinct cells sharing an edge with this cell. */
	public List<Cell> neighbors() {
		return edges.stream().flatMap(e -> e.twin().cell().stream()).distinct().toList();
	}

	/** Whether the cell extends to infinity, including a cell covering the whole plane. */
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
