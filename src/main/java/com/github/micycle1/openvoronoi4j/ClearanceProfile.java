package com.github.micycle1.openvoronoi4j;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

/** Distance to the nearest generator as a function of the geometric parameter. */
public final class ClearanceProfile {
    private final Edge edge;
    ClearanceProfile(Edge edge) { this.edge = edge; }
    public double at(double t) {
        if (t < edge.curve().min() || t > edge.curve().max() || !Double.isFinite(t))
            throw new IllegalArgumentException("Outside the curve interval");
        return edge.clearance(t);
    }
    public double minimum() {
        if (edge.role() == Edge.Role.GENERATOR) return 0;
        Curve c = edge.curve();
        double t = 0;
        if (c instanceof Curve.Line) {
            if (edge.firstFeature() instanceof Feature.Point p)
                t = dot(sub(p.position(), c.origin()), c.axis());
            else {
                SegmentSite l = ((Feature.Segment) edge.firstFeature()).site();
                Vec d = sub(l.b(), l.a());
                if (cross(d, c.axis()) != 0) t = cross(d, sub(l.a(), c.origin())) / cross(d, c.axis());
            }
        }
        return at(Math.min(c.max(), Math.max(c.min(), t)));
    }
    public double maximum() {
        Curve c = edge.curve();
        if (c.isUnbounded()) return Double.POSITIVE_INFINITY;
        return Math.max(at(c.min()), at(c.max()));
    }
}
