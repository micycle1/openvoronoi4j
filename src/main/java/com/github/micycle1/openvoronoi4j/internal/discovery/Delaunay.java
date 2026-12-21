package com.github.micycle1.openvoronoi4j.internal.discovery;

import java.util.*;
import com.github.micycle1.openvoronoi4j.Vec;
import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.internal.numeric.Exact;

/**
 * Delaunay triangulation of distinct points with exact predicates.
 *
 * <p>Points are inserted in Hilbert order by Bowyer-Watson: the triangles whose open
 * circumdisk contains the new point form a star-shaped cavity, which is replaced by a fan.
 * The convex hull is closed by ghost triangles that share a vertex at infinity. A ghost
 * triangle's circumdisk is the open half-plane outside its hull edge plus the open edge
 * itself, so points outside the hull need no special case. Cocircular and collinear inputs
 * are decided exactly by {@link #orient} and {@link #incircle}, so the result is a valid
 * Delaunay triangulation for every input.
 */
final class Delaunay {
    private static final int GHOST = -1;
    private final double[] x, y;
    private int[] vertex = new int[96], neighbor = new int[96];
    private int[] stamp = new int[32];
    private int triangles, last, insertion;
    private final ArrayDeque<Integer> free = new ArrayDeque<>();
    private final int[] firstOf, secondOf;
    private final List<int[]> collinear = new ArrayList<>();
    private long random = 0x9E3779B97F4A7C15L;

    Delaunay(List<Vec> points) {
        int count = points.size();
        x = new double[count];
        y = new double[count];
        for (int i = 0; i < count; i++) {
            x[i] = points.get(i).x();
            y[i] = points.get(i).y();
        }
        firstOf = new int[count + 1];
        secondOf = new int[count + 1];
        if (count < 2) return;
        int[] order = hilbertOrder();
        int a = order[0], b = order[1], c = -1;
        for (int i = 2; i < count && c < 0; i++)
            if (orient(a, b, order[i]) != 0) c = order[i];
        if (c < 0) {
            // All collinear: lexicographic order is the order along the line.
            Integer[] sorted = new Integer[count];
            for (int i = 0; i < count; i++) sorted[i] = i;
            Arrays.sort(sorted, Comparator.<Integer>comparingDouble(i -> x[i]).thenComparingDouble(i -> y[i]));
            for (int i = 1; i < count; i++) collinear.add(new int[] {sorted[i - 1], sorted[i]});
            return;
        }
        start(a, b, c);
        for (int p : order)
            if (p != a && p != b && p != c) insert(p);
    }

    /** Each undirected Delaunay edge between two input indices, once. */
    void edges(java.util.function.BiConsumer<Integer, Integer> out) {
        for (int[] e : collinear) out.accept(e[0], e[1]);
        for (int t = 0; t < triangles; t++) {
            if (stamp[t] < 0 || ghost(t) >= 0) continue;
            for (int i = 0; i < 3; i++) {
                int a = vertex[3 * t + (i + 1) % 3], b = vertex[3 * t + (i + 2) % 3];
                if (a < b || ghost(neighbor[3 * t + i]) >= 0) out.accept(a, b);
            }
        }
    }

    private int[] hilbertOrder() {
        double minX = Double.POSITIVE_INFINITY, minY = minX, maxX = -minX, maxY = -minX;
        for (int i = 0; i < x.length; i++) {
            minX = Math.min(minX, x[i]);
            maxX = Math.max(maxX, x[i]);
            minY = Math.min(minY, y[i]);
            maxY = Math.max(maxY, y[i]);
        }
        double size = Math.max(maxX - minX, maxY - minY);
        // A 2^15 grid keeps the curve index below 2^30, under the packed point index.
        double scale = size > 0 ? 32767 / size : 0;
        long[] keys = new long[x.length];
        for (int i = 0; i < x.length; i++)
            keys[i] = hilbert((int) ((x[i] - minX) * scale), (int) ((y[i] - minY) * scale)) << 32 | i;
        Arrays.sort(keys);
        int[] order = new int[x.length];
        for (int i = 0; i < order.length; i++) order[i] = (int) keys[i];
        return order;
    }

    private static long hilbert(int px, int py) {
        long d = 0;
        for (int s = 1 << 14; s > 0; s >>= 1) {
            int rx = (px & s) > 0 ? 1 : 0, ry = (py & s) > 0 ? 1 : 0;
            d += (long) s * s * ((3 * rx) ^ ry);
            if (ry == 0) {
                if (rx == 1) {
                    px = s - 1 - px;
                    py = s - 1 - py;
                }
                int t = px;
                px = py;
                py = t;
            }
        }
        return d;
    }

    private int allocate(int a, int b, int c) {
        int t;
        if (!free.isEmpty()) {
            t = free.pop();
        } else {
            t = triangles++;
            if (3 * triangles > vertex.length) {
                vertex = Arrays.copyOf(vertex, vertex.length * 2);
                neighbor = Arrays.copyOf(neighbor, neighbor.length * 2);
            }
            if (triangles > stamp.length) stamp = Arrays.copyOf(stamp, stamp.length * 2);
        }
        vertex[3 * t] = a;
        vertex[3 * t + 1] = b;
        vertex[3 * t + 2] = c;
        stamp[t] = 0;
        return t;
    }

    /** Index within the triangle of the ghost vertex, or -1. */
    private int ghost(int t) {
        for (int i = 0; i < 3; i++)
            if (vertex[3 * t + i] == GHOST) return i;
        return -1;
    }

    private void start(int a, int b, int c) {
        if (orient(a, b, c) < 0) {
            int s = b;
            b = c;
            c = s;
        }
        int real = allocate(a, b, c);
        int[] fan = new int[3];
        for (int k = 0; k < 3; k++) {
            int p = vertex[3 * real + (k + 1) % 3], q = vertex[3 * real + (k + 2) % 3];
            fan[k] = allocate(q, p, GHOST);
            neighbor[3 * real + k] = fan[k];
            neighbor[3 * fan[k] + 2] = real;
        }
        link(fan, GHOST);
        last = real;
    }

    /**
     * Connect a closed fan of triangles (u, w, center) to each other: the triangle opposite u
     * starts at w, and the one opposite w ends at u.
     */
    private void link(int[] fan, int center) {
        for (int t : fan) {
            firstOf[vertex[3 * t] + 1] = t;
            secondOf[vertex[3 * t + 1] + 1] = t;
        }
        for (int t : fan) {
            neighbor[3 * t] = firstOf[vertex[3 * t + 1] + 1];
            neighbor[3 * t + 1] = secondOf[vertex[3 * t] + 1];
        }
    }

    private void insert(int p) {
        int t = locate(p);
        insertion++;
        List<Integer> cavity = new ArrayList<>();
        List<int[]> boundary = new ArrayList<>();
        ArrayDeque<Integer> stack = new ArrayDeque<>();
        stamp[t] = insertion;
        stack.push(t);
        while (!stack.isEmpty()) {
            int c = stack.pop();
            cavity.add(c);
            for (int i = 0; i < 3; i++) {
                int k = neighbor[3 * c + i];
                if (stamp[k] == insertion) continue;
                if (conflict(k, p)) {
                    stamp[k] = insertion;
                    stack.push(k);
                } else {
                    boundary.add(new int[] {vertex[3 * c + (i + 1) % 3], vertex[3 * c + (i + 2) % 3], k});
                }
            }
        }
        for (int c : cavity) {
            stamp[c] = -1;
            free.push(c);
        }
        int[] fan = new int[boundary.size()];
        for (int i = 0; i < fan.length; i++) {
            int[] e = boundary.get(i);
            int a = e[0], b = e[1], outside = e[2];
            int n = allocate(a, b, p);
            fan[i] = n;
            neighbor[3 * n + 2] = outside;
            for (int j = 0; j < 3; j++)
                if (vertex[3 * outside + (j + 1) % 3] == b && vertex[3 * outside + (j + 2) % 3] == a)
                    neighbor[3 * outside + j] = n;
        }
        link(fan, p);
        last = fan[0];
    }

    /** A triangle whose circumdisk contains p, found by a randomized visibility walk. */
    private int locate(int p) {
        int t = last;
        for (int steps = 0; steps < 4 * triangles + 16; steps++) {
            int g = ghost(t);
            if (g >= 0) {
                if (conflict(t, p)) return t;
                t = neighbor[3 * t + g];
                continue;
            }
            random ^= random << 13;
            random ^= random >>> 7;
            random ^= random << 17;
            int r = (int) Long.remainderUnsigned(random, 3);
            boolean moved = false;
            for (int k = 0; k < 3 && !moved; k++) {
                int i = (r + k) % 3;
                if (orient(vertex[3 * t + (i + 1) % 3], vertex[3 * t + (i + 2) % 3], p) < 0) {
                    t = neighbor[3 * t + i];
                    moved = true;
                }
            }
            if (!moved) return t;
        }
        for (int s = 0; s < triangles; s++)
            if (stamp[s] >= 0 && conflict(s, p)) return s;
        throw new VoronoiConstructionException("Delaunay location failed");
    }

    private boolean conflict(int t, int p) {
        int g = ghost(t);
        if (g < 0) return incircle(vertex[3 * t], vertex[3 * t + 1], vertex[3 * t + 2], p) > 0;
        int a = vertex[3 * t + (g + 1) % 3], b = vertex[3 * t + (g + 2) % 3];
        int side = orient(a, b, p);
        if (side != 0) return side > 0;
        // On the hull line: inside the open edge only.
        return x[a] != x[b] ? Math.min(x[a], x[b]) < x[p] && x[p] < Math.max(x[a], x[b])
                           : Math.min(y[a], y[b]) < y[p] && y[p] < Math.max(y[a], y[b]);
    }

    private int orient(int a, int b, int c) { return orient(x[a], y[a], x[b], y[b], x[c], y[c]); }

    private int incircle(int a, int b, int c, int d) {
        return incircle(x[a], y[a], x[b], y[b], x[c], y[c], x[d], y[d]);
    }

    /** Sign of the orientation of a, b, c: positive when counterclockwise. */
    static int orient(double ax, double ay, double bx, double by, double cx, double cy) {
        double left = (ax - cx) * (by - cy), right = (ay - cy) * (bx - cx), det = left - right;
        // Shewchuk's ccwerrboundA.
        double bound = 3.3306690738754716e-16 * (Math.abs(left) + Math.abs(right));
        if (det > bound || -det > bound) return det > 0 ? 1 : -1;
        return Exact.signum(new Exact.Poly() {
            public <V> V eval(Exact.Arith<V> m) {
                return m.cross(m.sub(m.of(ax), m.of(cx)), m.sub(m.of(ay), m.of(cy)),
                        m.sub(m.of(bx), m.of(cx)), m.sub(m.of(by), m.of(cy)));
            }
        });
    }

    /** Positive when d lies inside the circle through counterclockwise a, b, c. */
    static int incircle(double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
        double adx = ax - dx, ady = ay - dy, bdx = bx - dx, bdy = by - dy, cdx = cx - dx, cdy = cy - dy;
        double bc = bdx * cdy, cb = cdx * bdy, alift = adx * adx + ady * ady;
        double ca = cdx * ady, ac = adx * cdy, blift = bdx * bdx + bdy * bdy;
        double ab = adx * bdy, ba = bdx * ady, clift = cdx * cdx + cdy * cdy;
        double det = alift * (bc - cb) + blift * (ca - ac) + clift * (ab - ba);
        double permanent = (Math.abs(bc) + Math.abs(cb)) * alift + (Math.abs(ca) + Math.abs(ac)) * blift
                + (Math.abs(ab) + Math.abs(ba)) * clift;
        // Shewchuk's iccerrboundA.
        double bound = 1.1102230246251577e-15 * permanent;
        if (det > bound || -det > bound) return det > 0 ? 1 : -1;
        return Exact.signum(new Exact.Poly() {
            public <V> V eval(Exact.Arith<V> m) {
                V ax1 = m.sub(m.of(ax), m.of(dx)), ay1 = m.sub(m.of(ay), m.of(dy));
                V bx1 = m.sub(m.of(bx), m.of(dx)), by1 = m.sub(m.of(by), m.of(dy));
                V cx1 = m.sub(m.of(cx), m.of(dx)), cy1 = m.sub(m.of(cy), m.of(dy));
                V a = m.mul(m.add(m.sq(ax1), m.sq(ay1)), m.cross(bx1, by1, cx1, cy1));
                V b = m.mul(m.add(m.sq(bx1), m.sq(by1)), m.cross(cx1, cy1, ax1, ay1));
                V c = m.mul(m.add(m.sq(cx1), m.sq(cy1)), m.cross(ax1, ay1, bx1, by1));
                return m.add(m.add(a, b), c);
            }
        });
    }
}
