package com.github.micycle1.openvoronoi4j.polygon;

import java.util.*;

import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.operation.valid.IsValidOp;

import com.github.micycle1.openvoronoi4j.BuildOptions;
import com.github.micycle1.openvoronoi4j.VoronoiBuilder;
import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.medialaxis.MedialAxis;
import com.github.micycle1.openvoronoi4j.site.SiteId;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;

/**
 * Voronoi diagram of a polygon boundary with its interior regions identified. A
 * point inside a hole belongs to the exterior. Queries on {@link #diagram()}
 * still see the entire plane and measure distance to the nearest boundary.
 *
 * <pre>{@code
 * var domain = PolygonDiagram.of(polygon);
 * for (Edge edge : domain.interiorBisectors()) {
 * 	System.out.println(edge.clearance().maximum());
 * }
 * }</pre>
 *
 * <p>
 * Shells run counterclockwise and holes clockwise. The polygon lies to the left
 * of each directed segment. A reflex corner can own an interior point cell, so
 * testing the side label alone would miss part of the polygon. This class
 * follows cell adjacency from left-side cells without crossing the input
 * segments. It never samples curves or changes the diagram.
 */
public final class PolygonDiagram {
	private final VoronoiDiagram diagram;
	private final Map<SiteId, BoundarySegment> sources;
	private final Set<Cell> inside;
	private final List<Cell> interiorCells;
	private final List<Cell> exteriorCells;
	private final List<Edge> interiorBisectors;
	private final List<Edge> interiorTransitions;

	/**
	 * Builds from a valid JTS polygon or multipolygon. Empty input gives an empty
	 * diagram. Repeated consecutive coordinates are ignored.
	 *
	 * @throws IllegalArgumentException for other geometry types, invalid polygons,
	 *                                  or rings that meet in the interior of an
	 *                                  unsplit segment
	 */
	public static PolygonDiagram of(Geometry geometry) {
		return of(geometry, BuildOptions.DEFAULT);
	}

	/**
	 * Builds with the given strategy and checks. As for {@link #of(Geometry)}, all
	 * coordinates are copied and the input geometry is left unchanged.
	 */
	public static PolygonDiagram of(Geometry geometry, BuildOptions options) {
		if (!(geometry instanceof Polygon || geometry instanceof MultiPolygon)) {
			throw new IllegalArgumentException("Expected a Polygon or MultiPolygon");
		}
		var error = new IsValidOp(geometry).getValidationError();
		if (error != null) {
			throw new IllegalArgumentException("Invalid polygon: " + error);
		}
		var builder = VoronoiDiagram.builder().options(options);
		Map<SiteId, BoundarySegment> sources = new LinkedHashMap<>();
		for (int i = 0; i < geometry.getNumGeometries(); i++) {
			Polygon polygon = (Polygon) geometry.getGeometryN(i);
			if (!polygon.isEmpty()) {
				addRing(builder, sources, polygon.getExteriorRing(), i, 0);
				for (int j = 0; j < polygon.getNumInteriorRing(); j++) {
					addRing(builder, sources, polygon.getInteriorRingN(j), i, j + 1);
				}
			}
		}
		return new PolygonDiagram(builder.build(), sources);
	}

	private static void addRing(VoronoiBuilder builder, Map<SiteId, BoundarySegment> sources, LinearRing ring, int polygon, int number) {
		Coordinate[] points = ring.getCoordinates();
		boolean reverse = Orientation.isCCW(points) != (number == 0);
		var indices = new ArrayList<Integer>();
		for (int i = 0; i + 1 < points.length; i++) {
			if (!points[i].equals2D(points[i + 1])) {
				indices.add(i);
			}
		}
		if (reverse) {
			Collections.reverse(indices);
		}
		int previous = indices.get(indices.size() - 1);
		for (int i : indices) {
			Coordinate a = points[reverse ? i + 1 : i];
			Coordinate b = points[reverse ? i : i + 1];
			Coordinate before = points[reverse ? previous + 1 : previous];
			var corner = switch (Orientation.index(before, a, b)) {
				case Orientation.COUNTERCLOCKWISE -> BoundarySegment.Corner.CONVEX;
				case Orientation.CLOCKWISE -> BoundarySegment.Corner.REFLEX;
				default -> BoundarySegment.Corner.STRAIGHT;
			};
			SiteId id = builder.addSegment(a, b);
			sources.put(id, new BoundarySegment(id, polygon, number, i, reverse, corner));
			previous = i;
		}
	}

	private PolygonDiagram(VoronoiDiagram diagram, Map<SiteId, BoundarySegment> sources) {
		this.diagram = diagram;
		this.sources = Collections.unmodifiableMap(sources);
		var queue = new ArrayDeque<Cell>();
		var visited = new HashSet<Cell>();
		for (Cell cell : diagram.cells()) {
			if (cell.side() == Cell.Side.LEFT) {
				visited.add(cell);
				queue.add(cell);
			}
		}
		while (!queue.isEmpty()) {
			Cell cell = queue.remove();
			if (cell.isUnbounded() || cell.side() == Cell.Side.RIGHT) {
				throw new VoronoiConstructionException("Interior walk crossed polygon boundary at " + cell.id());
			}
			for (HalfEdge h : cell.halfEdges()) {
				if (h.edge().role() != Edge.Role.GENERATOR) {
					Cell neighbor = h.oppositeCell().orElseThrow();
					if (visited.add(neighbor)) {
						queue.add(neighbor);
					}
				}
			}
		}
		inside = Set.copyOf(visited);
		interiorCells = diagram.cells().stream().filter(inside::contains).toList();
		exteriorCells = diagram.cells().stream().filter(c -> !inside.contains(c)).toList();
		interiorBisectors = interiorEdges(Edge.Role.BISECTOR);
		interiorTransitions = interiorEdges(Edge.Role.FEATURE_TRANSITION);
	}

	// Both roles connect cells on the same side of the polygon boundary.
	private List<Edge> interiorEdges(Edge.Role role) {
		return diagram.edges().stream().filter(e -> e.role() == role && inside.contains(e.leftCell().orElseThrow())).toList();
	}

	/**
	 * Extracts the unpruned medial axis from this diagram. The result groups
	 * {@link #interiorBisectors()} into directed paths and provides a coverage
	 * without the seams between point and segment cells. Keep the result for
	 * repeated queries. Each call constructs a new graph.
	 */
	public MedialAxis medialAxis() {
		return MedialAxis.of(this);
	}

	/** Full unbounded diagram of all shell and hole segments. */
	public VoronoiDiagram diagram() {
		return diagram;
	}

	/** Original segment indices and corner types, in diagram insertion order. */
	public List<BoundarySegment> segments() {
		return List.copyOf(sources.values());
	}

	/**
	 * Looks up the original component, ring and segment for an input site.
	 * 
	 * @throws IllegalArgumentException if the ID belongs to another diagram
	 */
	public BoundarySegment source(SiteId id) {
		var source = sources.get(id);
		if (source == null) {
			throw new IllegalArgumentException("Unknown polygon segment");
		}
		return source;
	}

	/** True for cells of this diagram inside the polygon, excluding holes. */
	public boolean isInterior(Cell cell) {
		return inside.contains(cell);
	}

	/**
	 * All interior feature cells. At a reflex corner, the region closest to the
	 * corner has its own cell. Its boundary includes the transitions to the two
	 * adjoining segment cells.
	 *
	 * <p>
	 * To draw only the Voronoi bisectors over a solid fill, fill the input polygon
	 * once and stroke {@link #interiorBisectors()}. For per-cell colours, fill
	 * these cells without stroking their outlines.
	 */
	public List<Cell> interiorCells() {
		return interiorCells;
	}

	/** All remaining regions, including the insides of holes. */
	public List<Cell> exteriorCells() {
		return exteriorCells;
	}

	/**
	 * Each interior bisector once, excluding the polygon outline and
	 * {@link #interiorTransitions()}. Use these edges for drawing the boundaries
	 * between competing features inside the polygon.
	 */
	public List<Edge> interiorBisectors() {
		return interiorBisectors;
	}

	/**
	 * Each interior {@link Edge.Role#FEATURE_TRANSITION} edge once. Along such an
	 * edge the closest position on a segment coincides with its endpoint. Crossing
	 * the edge changes which part of the segment is closest. These edges close the
	 * feature cells but are excluded from {@link #interiorBisectors()}.
	 *
	 * @return an immutable list in diagram edge order, empty for a strictly convex
	 *         polygon
	 */
	public List<Edge> interiorTransitions() {
		return interiorTransitions;
	}
}
