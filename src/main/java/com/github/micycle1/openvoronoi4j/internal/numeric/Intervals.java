package com.github.micycle1.openvoronoi4j.internal.numeric;

public final class Intervals {
    private Intervals() {}

    /** Finite sample inside a nonempty parameter interval, including rays and full lines. */
    public static double mid(double a, double b) {
        if (!Double.isFinite(a)) return !Double.isFinite(b) ? 0 : b - Math.max(1, Math.abs(b));
        return !Double.isFinite(b) ? a + Math.max(1, Math.abs(a)) : a * .5 + b * .5;
    }
}
