package com.github.micycle1.openvoronoi4j.internal.numeric;

import java.util.function.DoubleConsumer;

public final class Roots {
    private Roots() {}

    /** Real roots of a t^2 + b t + c. Whether the discriminant is zero or negative is decided exactly. */
    public static void solve(double a, double b, double c, DoubleConsumer out) {
        if (a == 0) {
            if (b != 0) out.accept(-c / b);
            return;
        }
        double ac = 4 * a * c;
        double disc = Math.fma(b, b, -ac);
        if (Math.abs(disc) <= 8 * Math.ulp(Math.max(b * b, Math.abs(ac)))) {
            Exact.Poly d = new Exact.Poly() {
                public <V> V eval(Exact.Arith<V> m) {
                    return m.sub(m.sq(m.of(b)), m.mul(m.of(4), m.mul(m.of(a), m.of(c))));
                }
            };
            int sign = Exact.signum(d);
            // In Quadruple b^2 and 4ac are exact, so the difference is correctly rounded.
            disc = sign <= 0 ? sign : Exact.QUAD.toDouble(d.eval(Exact.QUAD));
            if (disc == 0 && sign > 0) disc = Double.MIN_VALUE;
        }
        if (disc < 0) return;
        if (disc == 0) {
            out.accept(-b / (2 * a));
            return;
        }
        double q = -.5 * (b + Math.copySign(Math.sqrt(disc), b));
        out.accept(q / a);
        out.accept(c / q);
    }
}
