package com.github.micycle1.openvoronoi4j.polygon;

import java.util.*;

import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.operation.valid.IsValidOp;

import com.github.micycle1.openvoronoi4j.BuildOptions;
import com.github.micycle1.openvoronoi4j.VoronoiBuilder;
import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.internal.geometry.PathSampler;
import com.github.micycle1.openvoronoi4j.medialaxis.MedialAxis;
import com.github.micycle1.openvoronoi4j.site.Feature;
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
 *
 * <p>
 * Outer exterior cells extend to infinity. Use {@link #clipTo(Envelope)} before
 * converting them to JTS polygons with
 * {@link #toCoverage(GeometryFactory, double)}.
 */
public final class PolygonDiagram {
	private final VoronoiDiagram diagram;
	private final PolygonDiagram unclipped;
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
		var diagram = builder.build();
		return new PolygonDiagram(diagram, sources, walkInterior(diagram), null);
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

	private static Set<Cell> walkInterior(VoronoiDiagram diagram) {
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
		return visited;
	}

	private PolygonDiagram(VoronoiDiagram diagram, Map<SiteId, BoundarySegment> sources, Set<Cell> inside, PolygonDiagram unclipped) {
		this.diagram = diagram;
		this.unclipped = unclipped == null ? this : unclipped;
		this.sources = Collections.unmodifiableMap(sources);
		this.inside = Set.copyOf(inside);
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
	 * Bounds the cells by a rectangle, keeping site IDs and the division into
	 * interior and exterior. If the rectangle contains the polygon, only exterior
	 * cells change. Otherwise the interior cells are cut too, and those entirely
	 * outside the rectangle are dropped.
	 *
	 * <pre>{@code
	 * var view = polygon.getEnvelopeInternal();
	 * view.expandBy(10);
	 * var clipped = PolygonDiagram.of(polygon).clipTo(view);
	 * List<Polygon> tiles = clipped.exteriorCoverage(factory, 0.01);
	 * }</pre>
	 *
	 * <p>
	 * Replaces any previous clip, so a second call can enlarge the domain. This
	 * diagram stays unchanged. Cells and edges of the result are new objects.
	 *
	 * @throws IllegalArgumentException if the rectangle is empty, has zero area or
	 *                                  its width and height do not have a finite
	 *                                  sum
	 * @see VoronoiDiagram#clipTo(Envelope)
	 */
	public PolygonDiagram clipTo(Envelope envelope) {
		var clipped = unclipped.diagram.clipTo(envelope);
		// The rectangle can cut the walk in walkInterior into separate pieces. At
		// most one gap between the segments at a corner exceeds a half turn, so a
		// point feature never owns cells on both sides of the boundary.
		var corners = new HashSet<Feature>();
		for (Cell cell : unclipped.interiorCells) {
			if (cell.isPointCell()) {
				corners.add(cell.feature());
			}
		}
		var kept = new HashSet<Cell>();
		for (Cell cell : clipped.cells()) {
			if (cell.side() == Cell.Side.LEFT || corners.contains(cell.feature())) {
				kept.add(cell);
			}
		}
		return new PolygonDiagram(clipped, sources, kept, unclipped);
	}

	/**
	 * The diagram of the whole plane that {@link #clipTo(Envelope)} started from,
	 * or this diagram if it has no clip.
	 */
	public PolygonDiagram unclipped() {
		return unclipped;
	}

	/**
	 * Extracts the unpruned medial axis from this diagram. The result groups
	 * {@link #interiorBisectors()} into directed paths and provides a coverage
	 * without the seams between point and segment cells. Keep the result for
	 * repeated queries. Each call constructs a new graph.
	 *
	 * <p>
	 * A clip has no effect. The axis always covers the whole polygon, using the
	 * edges and cells of {@link #unclipped()}.
	 */
	public MedialAxis medialAxis() {
		return MedialAxis.of(this);
	}

	/**
	 * Diagram of all shell and hole segments. Covers the whole plane unless clipped
	 * by {@link #clipTo(Envelope)}.
	 */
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

	/**
	 * All remaining regions, including the insides of holes. The outer ones are
	 * unbounded until {@link #clipTo(Envelope)} is called.
	 */
	public List<Cell> exteriorCells() {
		return exteriorCells;
	}

	/**
	 * All cells as JTS polygons, interior and exterior, in diagram cell order.
	 * Neighbouring polygons use identical samples along shared edges. To combine
	 * them use a GeometryCollection, since a MultiPolygon with shared edges is
	 * invalid.
	 *
	 * <p>
	 * Rounding or a coarse tolerance can flatten a tiny cell to a point or a line.
	 * Such cells are left out, so positions in this list need not match
	 * {@link VoronoiDiagram#cells()}.
	 *
	 * @param tolerance positive finite chord error in input units
	 * @throws IllegalStateException if this diagram is not clipped and not empty.
	 *                               Call this method on the diagram returned by
	 *                               {@link #clipTo(Envelope)}.
	 */
	public List<Polygon> toCoverage(GeometryFactory factory, double tolerance) {
		return coverage(diagram.cells(), factory, tolerance);
	}

	/**
	 * The {@link #interiorCells()} as JTS polygons. As for
	 * {@link #toCoverage(GeometryFactory, double)}, but needs no clip.
	 */
	public List<Polygon> interiorCoverage(GeometryFactory factory, double tolerance) {
		return coverage(interiorCells, factory, tolerance);
	}

	/**
	 * The {@link #exteriorCells()} as JTS polygons, including the insides of holes.
	 * As for {@link #toCoverage(GeometryFactory, double)}, the diagram must be
	 * clipped.
	 *
	 * @throws IllegalStateException if this diagram is not clipped and not empty
	 */
	public List<Polygon> exteriorCoverage(GeometryFactory factory, double tolerance) {
		return coverage(exteriorCells, factory, tolerance);
	}

	/**
	 * One region per input segment: the area closer to that segment than to any
	 * other.
	 *
	 * <p>
	 * The Voronoi diagram of a polygon's segments has two types of cell:
	 * <ul>
	 * <li>A segment cell is the area closest to one side of a segment.</li>
	 * <li>A corner cell is the area closest to a corner, where two segments meet.
	 * Both segments are equally close here.</li>
	 * </ul>
	 * {@link #toCoverage(GeometryFactory, double)} returns both types. This method
	 * splits each corner cell in half, starting from the corner, and merges each
	 * half into the segment cell next to it. It then merges the two cells of each
	 * segment, one inside the polygon and one outside, into one region.
	 *
	 * <p>
	 * For example, {@code toCoverage} gives 12 cells for a square: one inside and
	 * one outside each segment, and one outside each corner. This method gives 4
	 * regions, one per segment.
	 *
	 * <p>
	 * Use it to split a wide stroke into one piece per segment, for example to
	 * texture each piece in the direction of its segment:
	 *
	 * <pre>{@code
	 * var stroke = polygon.buffer(5).difference(polygon.buffer(-5));
	 * clipped.segmentCoverage(factory, 0.01).forEach((segment, region) -> {
	 * 	System.out.println(segment.segmentIndex() + ": " + region.intersection(stroke));
	 * });
	 * }</pre>
	 *
	 * <p>
	 * Neighbouring regions use identical samples along shared edges. If the clip
	 * contains the whole input, each region is a single {@link Polygon}. Otherwise
	 * the clip can cut one into a {@link MultiPolygon}. Segments without a visible
	 * region are left out.
	 *
	 * @param tolerance positive finite chord error in input units
	 * @return an unmodifiable map in the order of {@link #segments()}
	 * @throws IllegalStateException if this diagram is not clipped and not empty
	 */
	public Map<BoundarySegment, Geometry> segmentCoverage(GeometryFactory factory, double tolerance) {
		PathSampler.validate(tolerance);
		requireBounded(diagram.cells());
		var regions = SegmentTiles.build(this, factory, tolerance);
		var result = new LinkedHashMap<BoundarySegment, Geometry>();
		sources.forEach((id, segment) -> {
			if (regions.containsKey(id)) {
				result.put(segment, regions.get(id));
			}
		});
		return Collections.unmodifiableMap(result);
	}

	private static void requireBounded(List<Cell> cells) {
		if (cells.stream().anyMatch(Cell::isUnbounded)) {
			throw new IllegalStateException("Exterior cells are unbounded; use the diagram returned by clipTo");
		}
	}

	private static List<Polygon> coverage(List<Cell> cells, GeometryFactory factory, double tolerance) {
		PathSampler.validate(tolerance);
		requireBounded(cells);
		// A closed ring needs three distinct positions to enclose any area.
		return cells.stream().map(c -> PathSampler.coordinates(c.halfEdges(), tolerance)).filter(ring -> ring.length > 3).map(factory::createPolygon)
				.toList();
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
