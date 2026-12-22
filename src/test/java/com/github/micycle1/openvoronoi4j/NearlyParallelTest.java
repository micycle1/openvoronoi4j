package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;

import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Envelope;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;

/**
 * Rotation leaves parallel, perpendicular and collinear segments so only up to
 * rounding.
 */
class NearlyParallelTest {
	private static final BuildOptions STRICT = BuildOptions.DEFAULT.withMaxFallbackSites(0).withValidation(ValidationLevel.FULL);

	private static void check(VoronoiBuilder builder, String name) {
		var diagram = assertDoesNotThrow(builder::build, name);
		var extent = new Envelope();
		diagram.sites().forEach(s -> extent.expandToInclude(s.bounds()));
		extent.expandBy(extent.getWidth() + extent.getHeight());
		var random = new Random(1);
		for (int i = 0; i < 50; i++) {
			double x = extent.getMinX() + random.nextDouble() * extent.getWidth(), y = extent.getMinY() + random.nextDouble() * extent.getHeight();
			double distance = diagram.distance(x, y);
			for (Cell cell : diagram.locate(x, y).cells()) {
				assertEquals(distance, cell.owners().get(0).distance(new Vec(x, y)), 1e-9 * extent.getWidth(), name);
			}
		}
	}

	private static void check(List<double[]> segments, double angle, double shift, String name) {
		check(segments, angle, shift, STRICT, name);
	}

	private static void check(List<double[]> segments, double angle, double shift, BuildOptions options, String name) {
		double c = Math.cos(angle), s = Math.sin(angle);
		var builder = VoronoiDiagram.builder().options(options);
		for (double[] g : segments) {
			builder.addSegment(shift + c * g[0] - s * g[1], shift + s * g[0] + c * g[1], shift + c * g[2] - s * g[3], shift + s * g[2] + c * g[3]);
		}
		check(builder, name);
	}

	@Test
	void pairsOfSegments() {
		double[][][] layouts = { { { 0, 0, 1, 0 }, { 1, 0, 2, 0 } }, // split line
				{ { 0, 0, 1, 0 }, { 1, 0, 2, 0 }, { 2, 0, 3, 0 } }, // split twice
				{ { 0, 0, 1, 0 }, { 2, 0, 3, 0 } }, // gap in a line
				{ { 0, 0, 1, 0 }, { 1, 0, 2, 0 }, { 1, 0, 1, 1 } }, // tee
				{ { 0, 1, 1, 1 }, { 2, 0, 2, 1 } }, // level with a perpendicular wall
				{ { 0, 0, 1, 0 }, { 0, 1, 1, 1 } } }; // parallel
		for (double[][] layout : layouts) {
			for (int seed = 0; seed < 60; seed++) {
				double angle = 6.28 * new Random(seed).nextDouble();
				for (double shift : new double[] { 0, 100.37 }) {
					check(List.of(layout), angle, shift, "angle " + angle);
				}
			}
		}
	}

	// The reference strategy needs the same tolerance.
	@Test
	void exhaustiveBuilds() {
		double[][][] layouts = { { { 0, 0, 1, 0 }, { 1, 0, 2, 0 } }, // split line
				{ { 0, 0, 1, 0 }, { 1, 0, 2, 0 }, { 1, 0, 1, 1 } }, // tee
				{ { 0, 1, 1, 1 }, { 2, 0, 2, 1 } }, // level with a perpendicular wall
				{ { 0, 0, 1, 0 }, { 1, 0, 1, 1 }, { 1, 1, 0, 1 }, { 0, 1, 0, 0 } } }; // square
		for (double[][] layout : layouts) {
			for (int seed = 0; seed < 40; seed++) {
				double angle = 6.28 * new Random(seed).nextDouble();
				for (double shift : new double[] { 0, 100.37 }) {
					check(List.of(layout), angle, shift, STRICT.withStrategy(ConstructionStrategy.EXHAUSTIVE), "angle " + angle);
				}
			}
		}
	}

	@Test
	void rotatedGrids() {
		for (int seed = 0; seed < 150; seed++) {
			var random = new Random(17L * seed);
			double angle = 6 * random.nextDouble(), shift = random.nextInt(3) * 333.3, density = .2 + .7 * random.nextDouble();
			int n = 1 + random.nextInt(5);
			var segments = new ArrayList<double[]>();
			for (int i = 0; i <= n; i++) {
				for (int j = 0; j <= n; j++) {
					if (i < n && random.nextDouble() < density) {
						segments.add(new double[] { i, j, i + 1, j });
					}
					if (j < n && random.nextDouble() < density) {
						segments.add(new double[] { i, j, i, j + 1 });
					}
				}
			}
			if (!segments.isEmpty()) {
				Collections.shuffle(segments, random);
				check(segments, angle, shift, "seed " + seed);
			}
		}
	}

	// Lines at any angle in many pieces, with loose points along them.
	@Test
	void splitLines() {
		for (int seed = 0; seed < 100; seed++) {
			var random = new Random(97L * seed);
			var builder = VoronoiDiagram.builder().options(STRICT);
			for (int line = 0; line < 4; line++) {
				double angle = 6.28 * random.nextDouble(), x = 250 * line + 20 * random.nextDouble(), y = 40 * (line % 2) + 20 * random.nextDouble(), t = 0;
				double px = x, py = y;
				for (int piece = random.nextInt(6); piece >= 0; piece--) {
					t += .5 + 5 * random.nextDouble();
					double qx = x + Math.cos(angle) * t, qy = y + Math.sin(angle) * t;
					if (random.nextInt(5) > 0) {
						builder.addSegment(px, py, qx, qy);
					} else {
						builder.addPoint(qx, qy);
					}
					px = qx;
					py = qy;
				}
			}
			check(builder, "seed " + seed);
		}
	}

	// Coarse coordinates make many sides nearly parallel without being so.
	@Test
	void circlesFarFromOrigin() {
		for (int seed = 0; seed < 40; seed++) {
			var random = new Random(seed);
			double x = 1e6 * random.nextDouble(), y = 1e6 * random.nextDouble();
			var builder = VoronoiDiagram.builder().options(STRICT.withValidation(ValidationLevel.TOPOLOGY));
			for (double[] circle : new double[][] { { x, y, 50 }, { x + 120, y + 10, 40 } }) {
				for (int i = 0; i < 32; i++) {
					double a = Math.PI * i / 16, b = Math.PI * ((i + 1) % 32) / 16;
					builder.addSegment(circle[0] + circle[2] * Math.cos(a), circle[1] + circle[2] * Math.sin(a), circle[0] + circle[2] * Math.cos(b),
							circle[1] + circle[2] * Math.sin(b));
				}
			}
			check(builder, "seed " + seed);
		}
	}
}
