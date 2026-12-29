package com.github.micycle1.openvoronoi4j.internal.construction;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.math.BigDecimal;
import java.util.List;
import java.util.Random;

import org.junit.jupiter.api.Test;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;
import com.github.micycle1.openvoronoi4j.internal.numeric.VoronoiPredicates;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.SiteId;

class GeneratedPredicateTest {
	private static Scalar curvature(double k, double n) {
		var norm = Scalar.of(n);
		return Scalar.of(k).div(norm.mul(norm.sqrt()));
	}

	@Test
	void curvatureMatchesConstructionArithmetic() {
		for (double k : new double[] { -3, -1, 0, 1, 3 }) {
			for (double n : new double[] { 0x1p-90, 1, 2, 3, 0x1p90 }) {
				// Doubling the tangent speed multiplies the numerator by eight.
				for (double b : new double[] { Math.nextDown(8 * k), 8 * k, Math.nextUp(8 * k), -k }) {
					if (k == 0 && b != 0) continue; // Outside the expansion guard.
					assertEquals(curvature(k, n).compareTo(curvature(b, 4 * n)), VoronoiPredicates.compareCurvature(k, n, b, 4 * n));
				}
			}
		}
	}

	private static BigDecimal diff(double x, double y) {
		return new BigDecimal(x).subtract(new BigDecimal(y));
	}

	private record Distance(BigDecimal numerator, BigDecimal denominator, Vec endpoint) {
		static Distance point(Vec p, Vec q) {
			return new Distance(diff(p.x(), q.x()).pow(2).add(diff(p.y(), q.y()).pow(2)), BigDecimal.ONE, q);
		}

		static Distance segment(Vec p, SegmentSite line) {
			var a = line.a();
			var b = line.b();
			var x = diff(b.x(), a.x());
			var y = diff(b.y(), a.y());
			var length = x.pow(2).add(y.pow(2));
			var dot = diff(p.x(), a.x()).multiply(x).add(diff(p.y(), a.y()).multiply(y));
			if (dot.signum() <= 0) return point(p, a);
			if (dot.compareTo(length) >= 0) return point(p, b);
			// Pythagoras gives an independent check on the determinant formula.
			return new Distance(point(p, a).numerator.multiply(length).subtract(dot.pow(2)), length, null);
		}

		int compare(Distance other) {
			return numerator.multiply(other.denominator).compareTo(other.numerator.multiply(denominator));
		}
	}

	private static Vec random(Random rng, double scale) {
		return new Vec(scale * (rng.nextDouble() - .5), scale * (rng.nextDouble() - .5));
	}

	@Test
	void projectionsAndDistanceComparisonsMatchExactDyadics() {
		var rng = new Random(5479);
		for (double scale : new double[] { 0x1p-550, 0x1p-80, 1, 0x1p90, 0x1p550 }) {
			for (int i = 0; i < 150; i++) {
				Vec p = random(rng, scale), a = random(rng, scale), b = random(rng, scale);
				var first = new SegmentSite(new SiteId(0), a, b);
				Vec c = switch (i % 3) {
					case 0 -> a;
					case 1 -> new Vec(Math.nextUp(a.x()), a.y());
					default -> random(rng, scale);
				};
				var second = new SegmentSite(new SiteId(1), c, i % 3 == 2 ? random(rng, scale) : b);
				var d = Distance.segment(p, first);
				assertEquals(d.endpoint, Distances.endpoint(first, p));
				assertEquals(d.compare(Distance.segment(p, second)), Distances.compareExact(p, first, new Feature.Segment(second)));
				assertEquals(d.compare(Distance.point(p, c)), Distances.compareExact(p, first, new Feature.Point(c, List.of())));
			}
		}
	}
}
