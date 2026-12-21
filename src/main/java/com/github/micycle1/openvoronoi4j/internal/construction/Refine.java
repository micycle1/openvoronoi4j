package com.github.micycle1.openvoronoi4j.internal.construction;

import java.util.*;
import com.github.micycle1.openvoronoi4j.*;
import com.github.micycle1.openvoronoi4j.internal.discovery.Wall;
import com.github.micycle1.openvoronoi4j.internal.numeric.Exact;

/**
 * Canonical vertex positions. A vertex equidistant to three features is the root of a
 * small polynomial system that depends only on the exact input coordinates. Newton
 * iteration in extended precision (DD, Quadruple or BigDecimal, by conditioning) from any
 * nearby estimate converges to the same root, so branches that compute a shared vertex
 * independently round to the same double.
 * Ill-conditioned vertices, for instance circumcentres of nearly collinear triples,
 * otherwise differ by more than any fixed merging tolerance.
 */
public final class Refine {
    /** A generator in local coordinates: a point, or an oriented supporting line of a wall. */
    record Generator(Vec point, Wall wall, int sign) {
        static Generator point(Vec p) { return new Generator(p, null, 0); }
        static Generator line(Wall w, int sign) { return new Generator(null, w, sign); }
        double distance(Vec p) { return wall == null ? p.distance(point) : sign * wall.height(p); }
    }

    private Refine() {}

    public static long[] solves() {
        return Arrays.stream(SOLVED).mapToLong(java.util.concurrent.atomic.LongAdder::sum).toArray();
    }

    /**
     * A point that is an endpoint of a line generator in the same system makes the pair
     * tangent along the endpoint normal, so that point contributes the normal line instead.
     * Returns null when a point closes two line generators, which this system cannot express.
     */
    private static Wall[] normals(List<Generator> generators) {
        Wall[] normalOf = new Wall[3];
        for (int i = 0; i < 3; i++) {
            Generator g = generators.get(i);
            if (g.wall != null) continue;
            for (Generator h : generators)
                if (h.wall != null && h.wall.owns(g.point)) {
                    if (normalOf[i] != null) return null;
                    normalOf[i] = h.wall;
                }
        }
        return normalOf;
    }

    /**
     * Absolute determinant of the Jacobian with unit rows, evaluated in double precision.
     * Near 1 the vertex is well conditioned. Near 0 its position is very sensitive to
     * rounding, for instance the far circumcentre of a nearly collinear triple.
     */
    static double conditioning(List<Generator> generators, Vec p) {
        Wall[] normalOf = normals(generators);
        if (normalOf == null) return 0;
        double r = Math.abs(generators.get(0).distance(p));
        double[][] rows = new double[3][];
        for (int i = 0; i < 3; i++) {
            Generator g = generators.get(i);
            double[] row;
            if (normalOf[i] != null) {
                Vec u = normalOf[i].u();
                row = new double[] {u.x(), u.y(), 0};
            } else if (g.wall == null) {
                row = new double[] {p.x() - g.point.x(), p.y() - g.point.y(), -r};
            } else {
                Vec u = g.wall.u();
                row = new double[] {-g.sign * u.y(), g.sign * u.x(), -1};
            }
            double norm = Math.sqrt(row[0] * row[0] + row[1] * row[1] + row[2] * row[2]);
            if (!(norm > 0)) return 0;
            for (int k = 0; k < 3; k++) row[k] /= norm;
            rows[i] = row;
        }
        double[] a = rows[0], b = rows[1], c = rows[2];
        return Math.abs(a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]));
    }

    /**
     * Solve for the point equidistant to three generators near the estimate.
     * Returns null when the system is singular or Newton does not converge.
     */
    static Vec solve(List<Generator> generators, Vec estimate) {
        return solve(generators, estimate, conditioning(generators, estimate));
    }

    /** Arithmetic for Newton iterations, in increasing precision. */
    private static final Exact.Arith<?>[] STAGES = {Exact.DOUBLE_DOUBLE, Exact.QUAD, Exact.BIG_ROUNDED};

    /** Number of solves that converged in each stage: DD, Quadruple, BigDecimal. */
    private static final java.util.concurrent.atomic.LongAdder[] SOLVED = {
        new java.util.concurrent.atomic.LongAdder(), new java.util.concurrent.atomic.LongAdder(),
        new java.util.concurrent.atomic.LongAdder()};

    /**
     * Rounding noise in the solution is about the stage's unit divided by the conditioning.
     * Each stage starts only where that noise stays near 2^-84 relative, so the rounded double is
     * the same from every estimate. A stage that does not converge hands over to the next.
     */
    static Vec solve(List<Generator> generators, Vec estimate, double conditioning) {
        if (generators.size() != 3) return null;
        Wall[] normalOf = normals(generators);
        if (normalOf == null) return null;
        int first = conditioning >= 0x1p-20 ? 0 : conditioning >= 0x1p-45 ? 1 : 2;
        for (int stage = first; stage < STAGES.length; stage++) {
            double tolerance = stage < 2 ? 0x1p-80 : 1e-34;
            Vec x = newton(STAGES[stage], generators, normalOf, estimate, tolerance);
            if (x != null) {
                SOLVED[stage].increment();
                return x;
            }
        }
        return null;
    }

    private static <V> Vec newton(Exact.Arith<V> m, List<Generator> generators, Wall[] normalOf, Vec estimate,
            double relativeTolerance) {
        V zero = m.of(0);
        @SuppressWarnings("unchecked")
        V[] lengths = (V[]) new Object[3];
        for (int i = 0; i < 3; i++) {
            Wall w = generators.get(i).wall;
            if (w != null) lengths[i] = m.sqrt(m.add(m.sq(diff(m, w.b().x(), w.a().x())), m.sq(diff(m, w.b().y(), w.a().y()))));
        }
        V x = m.of(estimate.x()), y = m.of(estimate.y());
        V r = m.of(Math.abs(generators.get(0).distance(estimate)));
        double scale = Math.max(1, Math.max(Math.abs(estimate.x()), Math.abs(estimate.y())));
        V tolerance = m.of(scale * relativeTolerance);
        @SuppressWarnings("unchecked")
        V[][] jacobian = (V[][]) new Object[3][];
        @SuppressWarnings("unchecked")
        V[] value = (V[]) new Object[3];
        for (int iteration = 0; iteration < 12; iteration++) {
            for (int i = 0; i < 3; i++) {
                Generator g = generators.get(i);
                if (normalOf[i] != null) {
                    Wall w = normalOf[i];
                    V ux = diff(m, w.b().x(), w.a().x()), uy = diff(m, w.b().y(), w.a().y());
                    V dx = m.sub(x, m.of(g.point.x())), dy = m.sub(y, m.of(g.point.y()));
                    value[i] = m.add(m.mul(dx, ux), m.mul(dy, uy));
                    jacobian[i] = list(ux, uy, zero);
                } else if (g.wall == null) {
                    V dx = m.sub(x, m.of(g.point.x())), dy = m.sub(y, m.of(g.point.y()));
                    value[i] = m.sub(m.add(m.sq(dx), m.sq(dy)), m.sq(r));
                    V two = m.of(2);
                    jacobian[i] = list(m.mul(two, dx), m.mul(two, dy), m.neg(m.mul(two, r)));
                } else {
                    Wall w = g.wall;
                    V ux = diff(m, w.b().x(), w.a().x()), uy = diff(m, w.b().y(), w.a().y());
                    V dx = m.sub(x, m.of(w.a().x())), dy = m.sub(y, m.of(w.a().y()));
                    V s = m.of(g.sign);
                    // sign * cross(b - a, X - a) = r * |b - a|
                    value[i] = m.sub(m.mul(s, m.cross(ux, uy, dx, dy)), m.mul(r, lengths[i]));
                    jacobian[i] = list(m.neg(m.mul(s, uy)), m.mul(s, ux), m.neg(lengths[i]));
                }
            }
            V det = det(m, jacobian[0], jacobian[1], jacobian[2]);
            if (m.signum(det) == 0) return null;
            // Cramer's rule for J * delta = -F.
            @SuppressWarnings("unchecked")
            V[] delta = (V[]) new Object[3];
            for (int k = 0; k < 3; k++) {
                @SuppressWarnings("unchecked")
                V[][] rows = (V[][]) new Object[3][3];
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++) rows[i][j] = j == k ? m.neg(value[i]) : jacobian[i][j];
                delta[k] = m.div(det(m, rows[0], rows[1], rows[2]), det);
            }
            x = m.add(x, delta[0]);
            y = m.add(y, delta[1]);
            r = m.add(r, delta[2]);
            boolean converged = true;
            for (V d : delta) converged &= m.signum(m.sub(m.abs(d), tolerance)) <= 0;
            if (converged) {
                if (m.signum(r) < 0) return null;
                double px = m.toDouble(x), py = m.toDouble(y);
                return Double.isFinite(px) && Double.isFinite(py) ? new Vec(px, py) : null;
            }
        }
        return null;
    }

    @SafeVarargs
    private static <V> V[] list(V... values) { return values; }

    private static <V> V diff(Exact.Arith<V> m, double a, double b) { return m.sub(m.of(a), m.of(b)); }

    private static <V> V det(Exact.Arith<V> m, V[] a, V[] b, V[] c) {
        V m0 = m.cross(b[1], b[2], c[1], c[2]);
        V m1 = m.cross(b[0], b[2], c[0], c[2]);
        V m2 = m.cross(b[0], b[1], c[0], c[1]);
        return m.add(m.sub(m.mul(a[0], m0), m.mul(a[1], m1)), m.mul(a[2], m2));
    }
}
