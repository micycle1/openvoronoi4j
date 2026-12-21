package com.github.micycle1.openvoronoi4j;

import java.util.*;

import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.algorithm.RobustLineIntersector;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.index.strtree.STRtree;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.site.PointSite;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.site.SiteId;
import com.github.micycle1.openvoronoi4j.topology.Cell;

/**
 * Builds a Voronoi diagram from points and straight line segments. Add the
 * sites in any order, then call {@link #build()} to compute the diagram. A
 * segment includes both endpoints. You can add it in one call.
 *
 * <p>
 * For example, find where a point and a horizontal segment are equally close:
 * 
 * <pre>{@code
 * var builder = VoronoiDiagram.builder();
 * SiteId point = builder.addPoint(5, 4);
 * SiteId wall = builder.addSegment(0, 0, 10, 0);
 * VoronoiDiagram diagram = builder.build();
 *
 * // (5, 2) is two units from each site.
 * List<NearestSite> ties = diagram.nearestTies(5, 2);
 * List<Cell> wallCells = diagram.cellsOf(wall);
 * }</pre>
 *
 * <p>
 * Coordinates are planar. Use the same units for all inputs. JTS inputs supply
 * only X and Y. To draw the diagram or export cells as polygons, use
 * {@link #clipTo(Envelope)} to give unbounded regions a finite boundary.
 *
 * <h2>Where segments meet</h2> Segments can share endpoints. Split them
 * wherever they cross or another site touches their interior. For example, if a
 * branch ends at (5, 0) on the wall above, add the wall as two segments, (0, 0)
 * to (5, 0) and (5, 0) to (10, 0). Give both the same tag to retrieve their
 * cells together with {@link VoronoiDiagram#cellsTagged(Object)}. Overlapping
 * segments are rejected, even when their directions differ.
 *
 * <p>
 * Calling {@code build()} keeps the sites and settings. You can add more sites
 * or change the clip and build again. Earlier diagrams stay unchanged. Start a
 * new builder for an unrelated set of sites.
 */
public final class VoronoiBuilder {
	/** Starts an empty diagram on the whole plane. */
	public VoronoiBuilder() {
	}

	VoronoiBuilder(List<Site> existing, Envelope clip, BuildOptions options) {
		sites.addAll(existing);
		for (Site site : existing) {
			if (site instanceof PointSite p) {
				points.put(p.point(), p.id());
			}
		}
		this.clip = clip == null ? null : new Envelope(clip);
		this.options = options;
	}

	private final List<Site> sites = new ArrayList<>();
	private final Map<Vec, SiteId> points = new HashMap<>();
	private Envelope clip;
	private BuildOptions options = BuildOptions.DEFAULT;

	/**
	 * Sets the construction algorithm, retry limits and validation checks. For
	 * example,
	 * {@code builder.options(BuildOptions.DEFAULT.withValidation(ValidationLevel.FULL))}
	 * checks the result against every input site at sampled positions.
	 *
	 * @return this builder
	 */
	public VoronoiBuilder options(BuildOptions options) {
		this.options = Objects.requireNonNull(options);
		return this;
	}

	/**
	 * Adds a point at (x, y). Repeating the same coordinates returns the same ID. A
	 * point at a segment endpoint shares that endpoint's cells with the segment.
	 *
	 * @return the ID to pass to {@link VoronoiDiagram#cellsOf(SiteId)}
	 * @throws IllegalArgumentException if either ordinate is nonfinite or the point
	 *                                  already has a non-null tag
	 */
	public SiteId addPoint(double x, double y) {
		return addPoint(x, y, null);
	}

	/**
	 * Adds a point and associates it with a group. For example, pass
	 * {@code "shops"} to each shop and use {@code diagram.cellsTagged("shops")} to
	 * retrieve all their cells. The builder keeps the tag by reference.
	 *
	 * @param tag optional key with stable equality and hash code
	 * @return the existing ID if the position and tag already match, otherwise a
	 *         new ID
	 * @throws IllegalArgumentException if either coordinate is nonfinite or the
	 *                                  same position already has a different tag
	 */
	public SiteId addPoint(double x, double y, Object tag) {
		var id = points.computeIfAbsent(new Vec(x, y), p -> {
			var created = new SiteId(sites.size(), tag);
			sites.add(new PointSite(created, p));
			return created;
		});
		Object previousTag = sites.get(id.index()).tag().orElse(null);
		if (!Objects.equals(previousTag, tag)) {
			throw new IllegalArgumentException("Point (" + x + ", " + y + ") already added with tag " + previousTag);
		}
		return id;
	}

	/**
	 * Adds a point using the current X and Y values of {@code p}. See
	 * {@link #addPoint(double, double)}.
	 */
	public SiteId addPoint(Coordinate p) {
		return addPoint(p.x, p.y);
	}

	/**
	 * Adds a point using the current X and Y values of {@code p}. See
	 * {@link #addPoint(double, double, Object)}.
	 */
	public SiteId addPoint(Coordinate p, Object tag) {
		return addPoint(p.x, p.y, tag);
	}

	/**
	 * Adds the segment from (ax, ay) to (bx, by), including both endpoints.
	 * Direction determines which cells are {@link Cell.Side#LEFT} and
	 * {@link Cell.Side#RIGHT}. For a horizontal segment running east, the left side
	 * is north.
	 *
	 * @return the ID for the entire segment, including its endpoint regions
	 * @throws IllegalArgumentException if the endpoints coincide or any coordinate
	 *                                  is nonfinite
	 */
	public SiteId addSegment(double ax, double ay, double bx, double by) {
		return addSegment(ax, ay, bx, by, null);
	}

	/**
	 * Adds a segment as in {@link #addSegment(double, double, double, double)} and
	 * assigns a tag. Use the same tag for several segments to retrieve their cells
	 * together with {@link VoronoiDiagram#cellsTagged(Object)}.
	 *
	 * @param tag grouping key, or {@code null} to leave the segment untagged
	 * @return a new ID for this individual segment
	 */
	public SiteId addSegment(double ax, double ay, double bx, double by, Object tag) {
		var id = new SiteId(sites.size(), tag);
		sites.add(new SegmentSite(id, new Vec(ax, ay), new Vec(bx, by)));
		return id;
	}

	/**
	 * Adds the segment from {@code a} to {@code b}. See
	 * {@link #addSegment(double, double, double, double)}.
	 */
	public SiteId addSegment(Coordinate a, Coordinate b) {
		return addSegment(a.x, a.y, b.x, b.y);
	}

	/**
	 * Adds the segment from {@code a} to {@code b} with the given grouping key. See
	 * {@link #addSegment(double, double, double, double, Object)}.
	 */
	public SiteId addSegment(Coordinate a, Coordinate b, Object tag) {
		return addSegment(a.x, a.y, b.x, b.y, tag);
	}

	/**
	 * Adds a segment directed from {@code s.p0} to {@code s.p1}. Later changes to
	 * {@code s} have no effect.
	 */
	public SiteId addSegment(LineSegment s) {
		return addSegment(s.p0, s.p1);
	}

	/**
	 * Adds a segment directed from {@code s.p0} to {@code s.p1} and groups its
	 * cells under {@code tag}.
	 */
	public SiteId addSegment(LineSegment s, Object tag) {
		return addSegment(s.p0, s.p1, tag);
	}

	/** Adds consecutive segments in input order, skipping repeated vertices. */
	public VoronoiBuilder addLineString(LineString line) {
		return addLineString(line, null);
	}

	/**
	 * Adds one segment site per consecutive pair of distinct XY positions. A line
	 * through A, B, B, C produces AB and BC. It only forms a closed loop if the
	 * input already returns to A.
	 *
	 * @param tag optional key shared by all segments in this line
	 * @return this builder
	 */
	public VoronoiBuilder addLineString(LineString line, Object tag) {
		for (int i = 1; i < line.getNumPoints(); i++) {
			Coordinate a = line.getCoordinateN(i - 1), b = line.getCoordinateN(i);
			// Repeated vertices would make zero-length segments.
			if (!a.equals2D(b)) {
				addSegment(a, b, tag);
			}
		}
		return this;
	}

	/**
	 * Uses the polygon's shell and holes as segment sites. A query inside the
	 * polygon measures distance to the nearest boundary. Cells can also extend
	 * outside the shell and into holes.
	 *
	 * @see #addBoundary(Polygon, Object)
	 */
	public VoronoiBuilder addBoundary(Polygon polygon) {
		return addBoundary(polygon, null);
	}

	/**
	 * Adds the shell and hole segments of the polygon, all with the same tag (may
	 * be null). Rings are reoriented so the shell runs counter-clockwise and holes
	 * clockwise: the polygon's interior is then always on the
	 * {@link Cell.Side#LEFT} of its segments. Tags group by {@code equals}; JTS
	 * geometries compare by shape, so pass a distinct key per polygon if two can be
	 * identical.
	 */
	public VoronoiBuilder addBoundary(Polygon polygon, Object tag) {
		addLineString(oriented(polygon.getExteriorRing(), true), tag);
		for (int i = 0; i < polygon.getNumInteriorRing(); i++) {
			addLineString(oriented(polygon.getInteriorRingN(i), false), tag);
		}
		return this;
	}

	private static LineString oriented(LinearRing ring, boolean counterClockwise) {
		// Rings without area have no orientation to fix.
		if (ring.getNumPoints() < 4 || Orientation.isCCWArea(ring.getCoordinates()) == counterClockwise) {
			return ring;
		}
		return ring.reverse();
	}

	/**
	 * Adds point sites and boundary or line segments recursively, skipping empty
	 * parts.
	 */
	public VoronoiBuilder addGeometry(Geometry geometry) {
		return addGeometry(geometry, null);
	}

	/**
	 * Adds every part of the geometry, all with the same tag (may be null): points
	 * as point sites, lines and rings as segments, and polygons by their shell and
	 * hole segments. Collections and multi-geometries are walked recursively; empty
	 * parts are skipped. The parts must not cross or overlap, as for the other add
	 * methods.
	 */
	public VoronoiBuilder addGeometry(Geometry geometry, Object tag) {
		if (geometry.isEmpty()) {
			return this;
		}
		if (geometry instanceof Point p) {
			addPoint(p.getCoordinate(), tag);
		} else if (geometry instanceof LineString line) {
			addLineString(line, tag);
		} else if (geometry instanceof Polygon polygon) {
			addBoundary(polygon, tag);
		} else if (geometry instanceof GeometryCollection collection) {
			for (int i = 0; i < collection.getNumGeometries(); i++) {
				addGeometry(collection.getGeometryN(i), tag);
			}
		} else {
			throw new IllegalArgumentException("Unsupported geometry type " + geometry.getGeometryType());
		}
		return this;
	}

	/**
	 * Bounds the cells by a rectangle. For example,
	 * {@code clipTo(new Envelope(0, 100, 0, 50))} gives a 100 by 50 domain with its
	 * lower left corner at the origin. Sites outside the rectangle still compete
	 * for space inside it.
	 *
	 * <p>
	 * The builder copies the envelope. Calling this method again replaces the
	 * previous rectangle. Use {@link #clearClip()} for the whole plane.
	 *
	 * @return this builder
	 * @throws IllegalArgumentException if the rectangle is empty, has zero area or
	 *                                  its width and height do not have a finite
	 *                                  sum
	 */
	public VoronoiBuilder clipTo(Envelope e) {
		validateClip(e);
		clip = new Envelope(e);
		return this;
	}

	/**
	 * Removes any clip rectangle for subsequent builds, keeping the sites and
	 * options.
	 */
	public VoronoiBuilder clearClip() {
		clip = null;
		return this;
	}

	static void validateClip(Envelope e) {
		if (!(e.getWidth() > 0 && e.getHeight() > 0 && Double.isFinite(e.getWidth() + e.getHeight()))) {
			throw new IllegalArgumentException("Expected a finite rectangle with positive area");
		}
	}

	/**
	 * Checks the sites for intersections, then computes their Voronoi diagram. The
	 * default domain is the entire plane. With no sites, the result has no cells,
	 * edges or vertices.
	 *
	 * @return a new diagram containing every site added so far
	 * @throws IllegalArgumentException     for overlapping segments, crossings or
	 *                                      sites in the interior of an unsplit
	 *                                      segment
	 * @throws VoronoiConstructionException if construction or validation fails
	 */
	public VoronoiDiagram build() {
		STRtree index = new STRtree();
		for (Site s : sites) {
			index.insert(s.bounds(), s);
		}
		index.build();
		for (Site s : sites) {
			if (s instanceof SegmentSite a) {
				validateSegment(a, index);
			}
		}
		return new VoronoiDiagram(List.copyOf(sites), index, clip, options, null);
	}

	private static void validateSegment(SegmentSite a, STRtree index) {
		var li = new RobustLineIntersector();
		for (Object item : index.query(a.bounds())) {
			if (item instanceof PointSite p) {
				if (p.point().equals(a.a()) || p.point().equals(a.b())) {
					continue;
				}
				li.computeIntersection(p.position(), a.start(), a.end());
			} else {
				SegmentSite b = (SegmentSite) item;
				if (b.id().index() >= a.id().index()) {
					continue;
				}
				li.computeIntersection(a.start(), a.end(), b.start(), b.end());
				if (li.getIntersectionNum() == 1 && !li.isInteriorIntersection()) {
					continue;
				}
			}
			if (li.hasIntersection()) {
				throw new IllegalArgumentException("Unsplit intersection or overlap between " + a.id() + " and " + ((Site) item).id());
			}
		}
	}
}
