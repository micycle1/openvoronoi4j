package com.github.micycle1.openvoronoi4j.internal.discovery;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import com.github.micycle1.openvoronoi4j.SegmentSite;
import com.github.micycle1.openvoronoi4j.Vec;

/** Normalized segment. Input order breaks ties at collinear continuations. */
public record Wall(Vec a, Vec b, Vec u, Vec n, double length, SegmentSite site, int order) implements Key {
    public Wall(Vec a, Vec b, SegmentSite site, int order) {
        this(a, b, unit(sub(b, a)), a.distance(b), site, order);
    }
    private Wall(Vec a, Vec b, Vec u, double length, SegmentSite site, int order) {
        this(a, b, u, normal(u), length, site, order);
    }
    public Wall reversed() { return new Wall(b, a, site, order); }
    public double along(Vec p) { return dot(sub(p, a), u); }
    public double height(Vec p) { return dot(sub(p, a), n); }
    public boolean owns(Vec p) { return a.equals(p) || b.equals(p); }
    public boolean interior(Vec p) {
        double t = along(p);
        return t > 0 && t < length;
    }
    double distance(Vec p) {
        return interior(p) ? Math.abs(height(p)) : Math.min(a.distance(p), b.distance(p));
    }
}
