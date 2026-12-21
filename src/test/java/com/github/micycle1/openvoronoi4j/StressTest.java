package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import java.util.function.UnaryOperator;
import org.junit.jupiter.api.Test;
import org.locationtech.jts.algorithm.RobustLineIntersector;
import org.locationtech.jts.geom.*;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;

/**
 * Seeded mixed inputs on a dyadic grid, so that dihedral transforms, power-of-two scaling and
 * integer translation are exact in floating point and must not change the combinatorics.
 * The number of seeds can be raised with -Dstress.seeds=N.
 */
class StressTest {
    /** Overrides the per-sweep default number of seeds when set. */
    static final Integer SEEDS = Integer.getInteger("stress.seeds");
    /** Seconds spent shrinking each failing input before it is written to target/stress. */
    static final int MINIMIZE_SECONDS = Integer.getInteger("stress.minimize", 120);
    static final Envelope BOX = new Envelope(-2, 2, -2, 2);

    /** Input as plain coordinates: points {x, y} and segments {ax, ay, bx, by}. */
    record Input(List<double[]> points, List<double[]> segments) {
        VoronoiBuilder builder() {
            var b = VoronoiDiagram.builder();
            for (double[] p : points) b.addPoint(p[0], p[1]);
            for (double[] s : segments) b.addSegment(s[0], s[1], s[2], s[3]);
            return b;
        }
        Input map(UnaryOperator<double[]> f) {
            return new Input(points.stream().map(f).toList(), segments.stream().map(s -> {
                double[] a = f.apply(new double[] {s[0], s[1]}), b = f.apply(new double[] {s[2], s[3]});
                return new double[] {a[0], a[1], b[0], b[1]};
            }).toList());
        }
        @Override
        public String toString() {
            var sb = new StringBuilder();
            for (double[] p : points) sb.append(String.format("b.addPoint(%s, %s);%n", p[0], p[1]));
            for (double[] s : segments)
                sb.append(String.format("b.addSegment(%s, %s, %s, %s);%n", s[0], s[1], s[2], s[3]));
            return sb.toString();
        }
    }

    static double grid(Random r) { return Math.floor(r.nextDouble(-1, 1) * 256) / 256; }

    static Input random(long seed, int segmentCount, int pointCount) {
        var r = new Random(seed);
        var li = new RobustLineIntersector();
        List<double[]> segs = new ArrayList<>(), pts = new ArrayList<>();
        int tries = 0;
        while (segs.size() < segmentCount && tries++ < 50 * segmentCount) {
            double[] s;
            if (!segs.isEmpty() && r.nextInt(3) == 0) {
                // Continue a chain from an existing endpoint to exercise shared endpoints.
                double[] o = segs.get(r.nextInt(segs.size()));
                double x = r.nextBoolean() ? o[0] : o[2], y = x == o[0] ? o[1] : o[3];
                s = new double[] {x, y, x + grid(r) / 2, y + grid(r) / 2};
            } else {
                double x = grid(r), y = grid(r);
                s = new double[] {x, y, x + grid(r) / 2, y + grid(r) / 2};
            }
            if (s[0] == s[2] && s[1] == s[3]) continue;
            boolean ok = true;
            var a0 = new Coordinate(s[0], s[1]);
            var a1 = new Coordinate(s[2], s[3]);
            for (double[] t : segs) {
                var b0 = new Coordinate(t[0], t[1]);
                var b1 = new Coordinate(t[2], t[3]);
                li.computeIntersection(a0, a1, b0, b1);
                if (!li.hasIntersection()) continue;
                boolean shared = a0.equals2D(b0) || a0.equals2D(b1) || a1.equals2D(b0) || a1.equals2D(b1);
                if (shared && li.getIntersectionNum() == 1 && !li.isInteriorIntersection()) continue;
                ok = false;
                break;
            }
            if (ok) segs.add(s);
        }
        while (pts.size() < pointCount) {
            double[] p = {grid(r), grid(r)};
            var c = new Coordinate(p[0], p[1]);
            boolean ok = true;
            for (double[] t : segs) {
                li.computeIntersection(c, new Coordinate(t[0], t[1]), new Coordinate(t[2], t[3]));
                if (li.hasIntersection()) ok = false;
            }
            if (ok) pts.add(p);
        }
        return new Input(pts, segs);
    }

    /** Hubs with three to seven spokes on the dyadic grid, plus loose points. */
    static Input stars(long seed, int hubs, int pointCount) {
        var r = new Random(seed);
        var li = new RobustLineIntersector();
        List<double[]> segs = new ArrayList<>(), pts = new ArrayList<>();
        for (int h = 0, tries = 0; h < hubs && tries < 100 * hubs; tries++) {
            double x = grid(r), y = grid(r);
            int spokes = 3 + r.nextInt(5);
            List<double[]> star = new ArrayList<>();
            for (int i = 0; i < spokes; i++) {
                double[] s = {x, y, x + grid(r) / 4, y + grid(r) / 4};
                if (s[2] == x && s[3] == y) continue;
                star.add(s);
            }
            boolean ok = star.size() >= 3;
            for (int i = 0; ok && i < star.size(); i++) {
                var a0 = new Coordinate(star.get(i)[0], star.get(i)[1]);
                var a1 = new Coordinate(star.get(i)[2], star.get(i)[3]);
                List<double[]> others = new ArrayList<>(segs);
                others.addAll(star.subList(0, i));
                for (double[] t : others) {
                    li.computeIntersection(a0, a1, new Coordinate(t[0], t[1]), new Coordinate(t[2], t[3]));
                    if (!li.hasIntersection()) continue;
                    boolean hub = t[0] == x && t[1] == y;
                    if (!(hub && li.getIntersectionNum() == 1 && !li.isInteriorIntersection())) ok = false;
                }
            }
            if (ok) {
                segs.addAll(star);
                h++;
            }
        }
        while (pts.size() < pointCount) {
            double[] p = {grid(r), grid(r)};
            var c = new Coordinate(p[0], p[1]);
            boolean ok = true;
            for (double[] t : segs) {
                li.computeIntersection(c, new Coordinate(t[0], t[1]), new Coordinate(t[2], t[3]));
                if (li.hasIntersection()) ok = false;
            }
            if (ok) pts.add(p);
        }
        return new Input(pts, segs);
    }

    static String shape(VoronoiDiagram d) {
        return d.cells().size() + "c/" + d.edges().size() + "e/" + d.vertices().size() + "v";
    }

    static void check(VoronoiDiagram d, Envelope box, Random r) {
        d.validate(ValidationLevel.FULL).throwIfInvalid();
        for (int i = 0; i < 40; i++) {
            Vec p = new Vec(r.nextDouble(box.getMinX(), box.getMaxX()), r.nextDouble(box.getMinY(), box.getMaxY()));
            var cells = d.locate(p.x(), p.y()).cells();
            assertFalse(cells.isEmpty(), "located nothing at " + p);
            double expected = d.distance(p.x(), p.y());
            for (Cell c : cells)
                for (Site s : c.owners())
                    assertEquals(expected, s.distance(p), 1e-9 * Math.max(1, expected), "owner at " + p);
        }
    }

    /** Owner sets of the cells located at a point, ignoring cell identity. */
    static Set<Integer> owners(VoronoiDiagram d, double x, double y) {
        var out = new TreeSet<Integer>();
        for (Cell c : d.locate(x, y).cells())
            for (Site s : c.owners()) out.add(s.id().order);
        return out;
    }

    static List<String> runCase(long seed, Input in) {
        var failures = new ArrayList<String>();
        var r = new Random(seed * 31 + 7);
        VoronoiDiagram bounded = null, unbounded = null;
        try {
            bounded = in.builder().clipTo(BOX).build();
            check(bounded, BOX, r);
        } catch (Throwable t) {
            failures.add("bounded: " + t);
        }
        // Differential check against the exhaustive analytic path, which uses no engine
        // adjacency at all. Small inputs only, since it is quadratic or worse.
        if (bounded != null && bounded.sites().size() <= 40) {
            try {
                var exhaustive = new Topology(new Frontier(bounded.sites(), BOX, CandidateStrategy.EXHAUSTIVE, 2, null));
                String shape = exhaustive.cells.size() + "c/" + exhaustive.edges.size() + "e/"
                        + exhaustive.vertices.size() + "v";
                if (!shape.equals(shape(bounded)))
                    failures.add("exhaustive " + shape + " != auto " + shape(bounded));
            } catch (Throwable t) {
                failures.add("exhaustive: " + t);
            }
        }
        try {
            unbounded = in.builder().build();
            unbounded.validate(ValidationLevel.FULL).throwIfInvalid();
            var clipped = unbounded.clipTo(BOX);
            check(clipped, BOX, r);
            if (bounded != null) {
                if (!shape(bounded).equals(shape(clipped)))
                    failures.add("bounded " + shape(bounded) + " != clipped " + shape(clipped));
                for (int i = 0; i < 40; i++) {
                    double x = r.nextDouble(-2, 2), y = r.nextDouble(-2, 2);
                    if (!owners(bounded, x, y).equals(owners(clipped, x, y))) {
                        failures.add("owners differ at " + x + "," + y);
                        break;
                    }
                }
            }
        } catch (Throwable t) {
            failures.add("unbounded: " + t);
        }
        if (bounded == null) return failures;
        String reference = shape(bounded);
        double[] shifts = {0, 1024, -3e6};
        for (int k = 0; k < 8; k++) {
            int rot = k & 3;
            boolean flip = (k & 4) != 0;
            double scale = (k & 1) == 0 ? 1 : 0.125 * (1 << (k & 6));
            double shift = shifts[k % 3];
            UnaryOperator<double[]> f = p -> {
                double x = flip ? -p[0] : p[0], y = p[1];
                for (int i = 0; i < rot; i++) {
                    double t = x;
                    x = -y;
                    y = t;
                }
                return new double[] {x * scale + shift, y * scale + shift};
            };
            double lo = -2 * scale + shift, hi = 2 * scale + shift;
            var box = new Envelope(lo, hi, lo, hi);
            try {
                var d = in.map(f).builder().clipTo(box).build();
                d.validate(ValidationLevel.FULL).throwIfInvalid();
                if (!shape(d).equals(reference))
                    failures.add("transform " + k + " " + shape(d) + " != " + reference);
            } catch (Throwable t) {
                failures.add("transform " + k + ": " + t);
            }
        }
        return failures;
    }

    /** Kind of a failure message: the text before its first colon or space. */
    static String kind(String failure) {
        return failure.split("[: ]", 2)[0];
    }

    /**
     * Greedy delta debugging: drop chunks of sites while a failure of the same kind
     * persists. The result is not guaranteed minimal when the time budget runs out.
     */
    static Input minimize(long seed, Input in, String kind) {
        long deadline = System.nanoTime() + MINIMIZE_SECONDS * 1_000_000_000L;
        List<double[]> pts = new ArrayList<>(in.points()), segs = new ArrayList<>(in.segments());
        for (int chunk = Math.max(1, (pts.size() + segs.size()) / 2); chunk >= 1; chunk /= 2) {
            boolean progress = true;
            while (progress && System.nanoTime() < deadline) {
                progress = false;
                for (List<double[]> list : List.of(segs, pts))
                    for (int i = 0; i + chunk <= list.size() && System.nanoTime() < deadline;) {
                        var removed = new ArrayList<>(list.subList(i, i + chunk));
                        list.subList(i, i + chunk).clear();
                        var candidate = new Input(List.copyOf(pts), List.copyOf(segs));
                        if (runCase(seed, candidate).stream().anyMatch(f -> kind(f).equals(kind))) {
                            progress = true;
                        } else {
                            list.addAll(i, removed);
                            i += chunk;
                        }
                    }
            }
        }
        return new Input(pts, segs);
    }

    void sweep(int segments, int points, int seeds) throws java.io.IOException {
        sweep(segments + "-" + points, seed -> random(seed, segments, points), seeds);
    }

    void sweep(String name, java.util.function.LongFunction<Input> generator, int seeds) throws java.io.IOException {
        var report = new StringBuilder();
        var summary = new StringBuilder();
        var dir = java.nio.file.Path.of("target", "stress");
        java.nio.file.Files.createDirectories(dir);
        for (long seed = 0; seed < (SEEDS != null ? SEEDS : seeds); seed++) {
            var in = generator.apply(seed);
            long start = System.nanoTime();
            var failures = runCase(seed, in);
            summary.append(String.format("%s seed %d: %d ms%n", name, seed,
                    (System.nanoTime() - start) / 1_000_000));
            for (String f : failures) summary.append("  ").append(f.length() > 300 ? f.substring(0, 300) : f).append('\n');
            if (!failures.isEmpty()) {
                report.append("seed ").append(seed).append(' ').append(failures).append('\n').append(in);
                var small = minimize(seed, in, kind(failures.get(0)));
                var file = dir.resolve("min-" + name + "-" + seed + ".txt");
                java.nio.file.Files.writeString(file, "// " + runCase(seed, small) + "\n" + small);
                summary.append("  minimized to ").append(file).append('\n');
            }
        }
        java.nio.file.Files.writeString(dir.resolve(name + ".txt"), summary + "\n" + report);
        assertEquals("", report.toString());
    }

    @Test
    void smallMixed() throws Exception { sweep(6, 6, 40); }
    @Test
    void mediumMixed() throws Exception { sweep(20, 20, 12); }
    @Test
    void largerMixed() throws Exception { sweep(60, 40, 3); }
    @Test
    void junctions() throws Exception { sweep("stars", seed -> stars(seed, 4, 10), 15); }
}
