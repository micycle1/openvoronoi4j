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
        return points.computeIfAbsent(new Vec(x, y), p -> {
            var id = new SiteId(sites.size());
            sites.add(new PointSite(id, p));
            return id;
        });
    }
    public SiteId addPoint(Coordinate p) { return addPoint(p.x, p.y); }
    public SiteId addSegment(double ax, double ay, double bx, double by) {
        var id = new SiteId(sites.size());
        sites.add(new SegmentSite(id, new Vec(ax, ay), new Vec(bx, by)));
        return id;
    }
    public SiteId addSegment(Coordinate a, Coordinate b) { return addSegment(a.x, a.y, b.x, b.y); }
    public SiteId addSegment(LineSegment s) { return addSegment(s.p0, s.p1); }
    public VoronoiBuilder addLineString(LineString line) {
        for (int i = 1; i < line.getNumPoints(); i++)
            addSegment(line.getCoordinateN(i - 1), line.getCoordinateN(i));
        return this;
    }
    public VoronoiBuilder addBoundary(Polygon polygon) {
        addLineString(polygon.getExteriorRing());
        for (int i = 0; i < polygon.getNumInteriorRing(); i++) addLineString(polygon.getInteriorRingN(i));
        return this;
    }
    public VoronoiBuilder clipTo(Envelope e) {
        if (!(e.getWidth() > 0 && e.getHeight() > 0 && Double.isFinite(e.getWidth() + e.getHeight())))
            throw new IllegalArgumentException("Expected a finite rectangle with positive area");
        clip = new Envelope(e);
        return this;
    }
    public VoronoiDiagram build() {
        STRtree index = new STRtree();
        for (Site s : sites) index.insert(s.bounds(), s);
        index.build();
        for (Site s : sites)
            if (s instanceof SegmentSite a) validateSegment(a, index);
        return new VoronoiDiagram(List.copyOf(sites), index, clip, options, null);
    }

    static void validateSegment(SegmentSite a, STRtree index) {
        var li = new RobustLineIntersector();
        for (Object item : index.query(a.bounds())) {
            if (item instanceof PointSite p) {
                if (p.point().equals(a.a()) || p.point().equals(a.b())) continue;
                li.computeIntersection(p.position(), a.start(), a.end());
            } else {
                SegmentSite b = (SegmentSite) item;
                if (b.id().order >= a.id().order) continue;
                li.computeIntersection(a.start(), a.end(), b.start(), b.end());
                if (li.getIntersectionNum() == 1 && !li.isInteriorIntersection()) continue;
            }
            if (li.hasIntersection())
                throw new IllegalArgumentException("Unsplit intersection or overlap between " + a.id()
                        + " and " + ((Site) item).id());
        }
    }
}
