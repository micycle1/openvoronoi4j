package com.github.micycle1.openvoronoi4j;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;
import org.locationtech.jts.geom.*;

/** Geometry is independent of clearance. Parameter t is signed distance along the local axis. */
public sealed interface Curve permits Curve.Line, Curve.Parabola {
    Vec origin();
    Vec axis();
    double min();
    double max();
    default Vec quadratic() { return new Vec(0, 0); }
    default Vec at(double t) { return add(origin(), mul(add(axis(), mul(quadratic(), t)), t)); }
    default Vec tangent(double t) { return add(axis(), mul(quadratic(), 2 * t)); }
    default boolean isUnbounded() { return !Double.isFinite(min()) || !Double.isFinite(max()); }
    default double length() {
        if (isUnbounded()) return Double.POSITIVE_INFINITY;
        double k = 2 * norm(quadratic());
        return k == 0 ? max() - min() : primitive(max(), k) - primitive(min(), k);
    }
    private static double primitive(double t, double k) {
        double x = Math.abs(k * t), r = Math.hypot(1, x);
        double asinh = Math.log1p(x + x * (x / (1 + r)));
        return .5 * (t * r + Math.copySign(asinh / k, t));
    }
    default List<Vec> sample(int count) {
        if (isUnbounded() || count < 2)
            throw new IllegalArgumentException("Need finite interval and at least two samples");
        var result = new ArrayList<Vec>(count);
        for (int i = 0; i < count; i++)
            result.add(at(i == count - 1 ? max() : min() + (max() - min()) * i / (count - 1)));
        return List.copyOf(result);
    }
    default List<Vec> sample(double tolerance) {
        if (!(tolerance > 0 && Double.isFinite(tolerance)))
            throw new IllegalArgumentException("Invalid tolerance");
        // Maximum chord error of a quadratic on an interval of width h is |q| h²/4.
        double steps = Math.ceil((max() - min()) * Math.sqrt(norm(quadratic()) / tolerance) * .5);
        if (steps >= Integer.MAX_VALUE - 1) throw new IllegalArgumentException("Sampling budget exceeded");
        return sample(Math.max(2, (int) steps + 1));
    }
    default LineString toLineString(GeometryFactory factory, double tolerance) {
        return factory.createLineString(
                sample(tolerance).stream().map(Vec::coordinate).toArray(Coordinate[] ::new));
    }
    record Line(Vec origin, Vec axis, double min, double max) implements Curve {}
    record Parabola(Vec origin, Vec axis, Vec quadratic, double min, double max) implements Curve {
        public Vec focus() { return add(origin, mul(unit(quadratic), .25 / norm(quadratic))); }
        public Line directrix() {
            return new Line(sub(origin, sub(focus(), origin)), axis, Double.NEGATIVE_INFINITY,
                    Double.POSITIVE_INFINITY);
        }
    }
}
