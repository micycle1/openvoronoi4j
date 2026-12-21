package com.github.micycle1.openvoronoi4j;

import org.locationtech.jts.geom.*;

public sealed interface Site permits PointSite, SegmentSite {
    SiteId id();
    Vec closest(Vec p);
    Envelope bounds();
    default double distance(Vec p) { return p.distance(closest(p)); }
    default double distanceSquared(double x, double y) {
        double d = distance(new Vec(x, y));
        return d * d;
    }
}
