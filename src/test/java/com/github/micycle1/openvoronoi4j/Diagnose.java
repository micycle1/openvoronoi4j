package com.github.micycle1.openvoronoi4j;

import java.io.BufferedReader;
import java.nio.file.*;
import java.util.*;
import com.github.micycle1.openvoronoi4j.internal.construction.Refine;
import com.github.micycle1.openvoronoi4j.internal.numeric.Exact;

/**
 * Command-line diagnostics for robustness work. Not a test. Run with the test classpath:
 * <pre>
 * java -ea -cp target/classes;target/test-classes;DEPS com.github.micycle1.openvoronoi4j.Diagnose COMMAND ...
 *   case FILE...                      build a stored input bounded and unbounded, report fallbacks
 *   sweep SEGMENTS POINTS FROM TO     run StressTest.runCase on seeds FROM..TO-1, save failures
 *   fallback SEGMENTS POINTS SEEDS    time builds and report which use the exhaustive path
 *   stars HUBS POINTS FROM TO         like sweep, on hubs of 3..7 segments sharing an endpoint
 *   fan                               fans of 3..8 segments at one point
 *   gen SEGMENTS POINTS SEED          print a StressTest input as builder calls
 *   bench                             time the 1000-site mixed input used by Baseline
 * </pre>
 * DEPS is the dependency classpath, for instance from mvn dependency:build-classpath.
 */
public final class Diagnose {
    public static void main(String[] args) throws Exception {
        switch (args[0]) {
            case "case" -> {
                for (String file : Arrays.copyOfRange(args, 1, args.length)) inspect(file);
            }
            case "sweep" -> sweep(Integer.parseInt(args[1]), Integer.parseInt(args[2]), Integer.parseInt(args[3]),
                    Integer.parseInt(args[4]));
            case "fallback" -> fallback(Integer.parseInt(args[1]), Integer.parseInt(args[2]), Integer.parseInt(args[3]));
            case "fan" -> fan();
            case "stars" -> stars(Integer.parseInt(args[1]), Integer.parseInt(args[2]), Integer.parseInt(args[3]),
                    Integer.parseInt(args[4]));
            case "gen" -> System.out.print(StressTest.random(Long.parseLong(args[3]), Integer.parseInt(args[1]),
                    Integer.parseInt(args[2])));
            case "bench" -> bench();
            default -> throw new IllegalArgumentException("Unknown command " + args[0]);
        }
        System.out.println(stages());
    }

    /** How often each precision stage decided a sign or finished a Newton solve. */
    static String stages() {
        var signs = java.util.Arrays.stream(Exact.decisions()).mapToObj(Long::toString).toList();
        var solves = java.util.Arrays.stream(Refine.solves()).mapToObj(Long::toString).toList();
        return "signs double/DD/quad/big = " + String.join("/", signs) + ", solves DD/quad/big = " + String.join("/", solves);
    }

    static StressTest.Input load(String file) throws Exception {
        try (BufferedReader reader = Files.newBufferedReader(Path.of(file))) {
            return RegressionTest.parse(reader);
        }
    }

    static String describe(VoronoiDiagram d) {
        return StressTest.shape(d) + " expansions=" + d.windowExpansions() + " "
                + d.fallbackReason().map(r -> "FALLBACK " + r).orElseGet(() -> d.candidateStrategy().map(Enum::name).orElse("none"));
    }

    static void inspect(String file) throws Exception {
        System.out.println("== " + file);
        var in = load(file);
        for (boolean bounded : new boolean[] {true, false}) {
            try {
                var b = in.builder();
                if (bounded) b.clipTo(StressTest.BOX);
                var d = b.build();
                var report = d.validate(ValidationLevel.FULL);
                System.out.println((bounded ? "bounded   " : "unbounded ") + describe(d)
                        + (report.isValid() ? "" : " INVALID " + report.issues().get(0)));
            } catch (RuntimeException e) {
                System.out.println((bounded ? "bounded   " : "unbounded ") + "FAILED " + e);
            }
        }
    }

    static void sweep(int segments, int points, int from, int to) throws Exception {
        int failed = 0;
        Files.createDirectories(Path.of("target", "stress"));
        for (long seed = from; seed < to; seed++) {
            var in = StressTest.random(seed, segments, points);
            var failures = StressTest.runCase(seed, in);
            if (failures.isEmpty()) continue;
            failed++;
            System.out.println("seed " + seed + " " + failures);
            Files.writeString(Path.of("target", "stress", "sweep-" + segments + "-" + points + "-" + seed + ".txt"),
                    "// " + failures + "\n" + in);
        }
        System.out.println(segments + "/" + points + " seeds " + from + ".." + to + ": " + failed + " failing");
    }

    static void stars(int hubs, int points, int from, int to) throws Exception {
        int failed = 0, fallbacks = 0;
        for (long seed = from; seed < to; seed++) {
            var in = StressTest.stars(seed, hubs, points);
            if (in.builder().clipTo(StressTest.BOX).build().fallbackReason().isPresent()) fallbacks++;
            var failures = StressTest.runCase(seed, in);
            if (failures.isEmpty()) continue;
            failed++;
            System.out.println("seed " + seed + " " + failures);
            Files.writeString(Path.of("target", "stress", "stars-" + hubs + "-" + points + "-" + seed + ".txt"),
                    "// " + failures + "\n" + in);
        }
        System.out.println("stars " + hubs + "/" + points + " seeds " + from + ".." + to + ": " + failed + " failing, "
                + fallbacks + " exhaustive fallbacks");
    }

    static void fallback(int segments, int points, int seeds) {
        for (long seed = 0; seed < seeds; seed++) {
            var in = StressTest.random(seed, segments, points);
            for (boolean bounded : new boolean[] {true, false}) {
                long start = System.nanoTime();
                String result;
                try {
                    var b = in.builder();
                    if (bounded) b.clipTo(StressTest.BOX);
                    result = describe(b.build());
                } catch (RuntimeException e) {
                    result = "FAILED " + e;
                }
                System.out.printf("seed %d %s %d ms %s%n", seed, bounded ? "bounded" : "unbounded",
                        (System.nanoTime() - start) / 1_000_000, result);
            }
        }
    }

    static void fan() {
        for (int k = 3; k <= 8; k++) {
            var b = VoronoiDiagram.builder();
            for (int i = 0; i < k; i++) {
                double a = i * 2 * Math.PI / k + .1;
                b.addSegment(0, 0, Math.cos(a), Math.sin(a));
            }
            System.out.println("fan " + k + ": " + describe(b.clipTo(StressTest.BOX).build()));
        }
    }

    static void bench() {
        double[] xy = new Random(42).doubles(2000L, -.45, .45).toArray();
        for (int round = 0; round < 8; round++) {
            long start = System.nanoTime();
            var builder = VoronoiDiagram.builder();
            for (int i = 0; i < xy.length; i += 2) {
                if (i % 4 == 0)
                    builder.addPoint(xy[i], xy[i + 1]);
                else
                    builder.addSegment(xy[i], xy[i + 1], xy[i] + .0001, xy[i + 1]);
            }
            var d = builder.clipTo(new org.locationtech.jts.geom.Envelope(-.5, .5, -.5, .5)).build();
            System.out.println("mixed 1000: " + (System.nanoTime() - start) / 1_000_000 + " ms " + describe(d));
        }
    }

    private Diagnose() {}
}
