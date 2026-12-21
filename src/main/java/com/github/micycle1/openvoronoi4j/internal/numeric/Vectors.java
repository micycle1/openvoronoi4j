package com.github.micycle1.openvoronoi4j.internal.numeric;

import com.github.micycle1.openvoronoi4j.Vec;

/** Vector arithmetic for all geometry in the library. */
public final class Vectors {
    private Vectors() {}

    public static Vec add(Vec a, Vec b) { return new Vec(a.x() + b.x(), a.y() + b.y()); }
    public static Vec sub(Vec a, Vec b) { return new Vec(a.x() - b.x(), a.y() - b.y()); }
    public static Vec mul(Vec a, double s) { return new Vec(a.x() * s, a.y() * s); }
    public static Vec normal(Vec a) { return new Vec(-a.y(), a.x()); }
    public static double dot(Vec a, Vec b) { return a.x() * b.x() + a.y() * b.y(); }
    public static double cross(Vec a, Vec b) { return a.x() * b.y() - a.y() * b.x(); }
    public static double norm(Vec a) { return Math.hypot(a.x(), a.y()); }
    public static Vec unit(Vec a) {
        double n = norm(a);
        return new Vec(a.x() / n, a.y() / n);
    }
}
