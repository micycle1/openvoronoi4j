package com.github.micycle1.openvoronoi4j;

import java.util.*;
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
			addSegment(line.getCoordinateN(i - 1), line.getCoordinateN(i), tag);
		}
		return this;
	}

	public VoronoiBuilder addBoundary(Polygon polygon) {
		return addBoundary(polygon, null);
	}

	/**
	 * Adds the shell and hole segments of the polygon, all with the same tag (may
	 * be null). Tags group by {@code equals}; JTS geometries compare by shape, so
	 * pass a distinct key per polygon if two can be identical.
	 */
	public VoronoiBuilder addBoundary(Polygon polygon, Object tag) {
		addLineString(polygon.getExteriorRing(), tag);
		for (int i = 0; i < polygon.getNumInteriorRing(); i++) {
			addLineString(polygon.getInteriorRingN(i), tag);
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
