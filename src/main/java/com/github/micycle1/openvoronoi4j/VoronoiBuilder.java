package com.github.micycle1.openvoronoi4j;

import java.util.*;
import org.locationtech.jts.algorithm.Orientation;
import org.locationtech.jts.algorithm.RobustLineIntersector;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.index.strtree.STRtree;

public final class VoronoiBuilder {
	private final List<Site> sites = new ArrayList<>();
	private final Map<Vec, SiteId> points = new HashMap<>();
	private Envelope clip;
	private BuildOptions options = BuildOptions.DEFAULT;

	public VoronoiBuilder options(BuildOptions options) {
		this.options = Objects.requireNonNull(options);
		return this;
	}

	public SiteId addPoint(double x, double y) {
		return addPoint(x, y, null);
	}

	/**
	 * Adds a point site with a grouping tag (may be null). Points at the same
	 * position are merged, so adding one twice with unequal tags is rejected.
	 */
	public SiteId addPoint(double x, double y, Object tag) {
		var id = points.computeIfAbsent(new Vec(x, y), p -> {
			var created = new SiteId(sites.size(), tag);
			sites.add(new PointSite(created, p));
			return created;
		});
		if (!Objects.equals(id.tag, tag)) {
			throw new IllegalArgumentException("Point (" + x + ", " + y + ") already added with tag " + id.tag);
		}
		return id;
	}

	public SiteId addPoint(Coordinate p) {
		return addPoint(p.x, p.y);
	}

	public SiteId addPoint(Coordinate p, Object tag) {
		return addPoint(p.x, p.y, tag);
	}

	public SiteId addSegment(double ax, double ay, double bx, double by) {
		return addSegment(ax, ay, bx, by, null);
	}

	/** Adds a segment site with a grouping tag (may be null). */
	public SiteId addSegment(double ax, double ay, double bx, double by, Object tag) {
		var id = new SiteId(sites.size(), tag);
		sites.add(new SegmentSite(id, new Vec(ax, ay), new Vec(bx, by)));
		return id;
	}

	public SiteId addSegment(Coordinate a, Coordinate b) {
		return addSegment(a.x, a.y, b.x, b.y);
	}

	public SiteId addSegment(Coordinate a, Coordinate b, Object tag) {
		return addSegment(a.x, a.y, b.x, b.y, tag);
	}

	public SiteId addSegment(LineSegment s) {
		return addSegment(s.p0, s.p1);
	}

	public SiteId addSegment(LineSegment s, Object tag) {
		return addSegment(s.p0, s.p1, tag);
	}

	public VoronoiBuilder addLineString(LineString line) {
		return addLineString(line, null);
	}

	/** Adds each segment of the line, all with the same tag (may be null). */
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

	public VoronoiBuilder addGeometry(Geometry geometry) {
		return addGeometry(geometry, null);
	}

	/**
	 * Adds every part of the geometry, all with the same tag (may be null): points
	 * as point sites, lines and rings as segments, and polygons by their shell and
	 * hole segments. Collections and multi-geometries are walked recursively;
	 * empty parts are skipped. The parts must not cross or overlap, as for the
	 * other add methods.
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

	public VoronoiBuilder clipTo(Envelope e) {
		if (!(e.getWidth() > 0 && e.getHeight() > 0 && Double.isFinite(e.getWidth() + e.getHeight()))) {
			throw new IllegalArgumentException("Expected a finite rectangle with positive area");
		}
		clip = new Envelope(e);
		return this;
	}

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

	static void validateSegment(SegmentSite a, STRtree index) {
		var li = new RobustLineIntersector();
		for (Object item : index.query(a.bounds())) {
			if (item instanceof PointSite p) {
				if (p.point().equals(a.a()) || p.point().equals(a.b())) {
					continue;
				}
				li.computeIntersection(p.position(), a.start(), a.end());
			} else {
				SegmentSite b = (SegmentSite) item;
				if (b.id().order >= a.id().order) {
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
