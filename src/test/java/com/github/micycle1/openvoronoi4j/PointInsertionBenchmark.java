package com.github.micycle1.openvoronoi4j;

import java.util.*;
import org.locationtech.jts.geom.Envelope;

/** Run against each revision's main classes in a separate JVM. */
public final class PointInsertionBenchmark {
	private static final double[] XY = new Random(42).doubles(2000, -.45, .45).toArray();
	private static final BuildOptions STRICT = BuildOptions.DEFAULT.withMaxFallbackSites(0);
	private static volatile VoronoiDiagram result;

	private static VoronoiDiagram build(boolean mixed, boolean bounded) {
		var builder = VoronoiDiagram.builder().options(STRICT);
		for (int i = 0; i < XY.length; i += 2) {
			if (mixed && i % 4 == 2) {
				builder.addSegment(XY[i], XY[i + 1], XY[i] + .0001, XY[i + 1]);
			} else {
				builder.addPoint(XY[i], XY[i + 1]);
			}
		}
		if (bounded) {
			builder.clipTo(new Envelope(-.5, .5, -.5, .5));
		}
		return builder.build();
	}

	public static void main(String[] args) {
		for (boolean mixed : List.of(false, true)) {
			for (boolean bounded : List.of(false, true)) {
				long start = System.nanoTime();
				do {
					result = build(mixed, bounded);
				} while (System.nanoTime() - start < 1_500_000_000L);
				List<Long> samples = new ArrayList<>();
				start = System.nanoTime();
				do {
					long before = System.nanoTime();
					result = build(mixed, bounded);
					samples.add(System.nanoTime() - before);
				} while (System.nanoTime() - start < 2_500_000_000L);
				Collections.sort(samples);
				System.out.printf(Locale.ROOT, "%s %s: %.2f ms median (%d builds, %d edges)%n", mixed ? "mixed" : "points", bounded ? "bounded" : "unbounded",
						samples.get(samples.size() / 2) / 1e6, samples.size(), result.edges().size());
			}
		}
	}
}
