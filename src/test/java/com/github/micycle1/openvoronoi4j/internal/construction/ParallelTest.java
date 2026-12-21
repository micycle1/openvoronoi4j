package com.github.micycle1.openvoronoi4j.internal.construction;

import static org.junit.jupiter.api.Assertions.*;

import java.math.BigDecimal;
import java.util.Random;

import org.junit.jupiter.api.Test;

import com.github.micycle1.openvoronoi4j.geometry.Vec;

class ParallelTest {
	private static BigDecimal diff(double a, double b) {
		return new BigDecimal(a).subtract(new BigDecimal(b));
	}

	private static void check(Vec a, Vec b, Vec c, Vec d) {
		var x = diff(b.x(), a.x()).multiply(diff(d.y(), c.y()));
		var y = diff(b.y(), a.y()).multiply(diff(d.x(), c.x()));
		assertEquals(x.compareTo(y) == 0, Frontier.parallel(a, b, c, d));
	}

	@Test
	void exactAxesAndNearlyParallelDirections() {
		Vec o = new Vec(0, 0);
		for (double s : new double[] { Double.MIN_VALUE, 0x1p-600, 1, 0x1p600 }) {
			Vec h = new Vec(s, 0), v = new Vec(0, s), d = new Vec(s, s);
			for (Vec a : new Vec[] { o, h, v, d }) {
				for (Vec b : new Vec[] { o, h, v, d }) {
					check(o, a, b, o);
				}
			}
			check(o, d, o, new Vec(s, Math.nextUp(s)));
		}
		var random = new Random(734);
		for (int i = 0; i < 500; i++) {
			Vec a = new Vec(random.nextDouble(), random.nextDouble());
			Vec b = new Vec(random.nextDouble(), random.nextDouble());
			check(a, b, o, new Vec(b.x() - a.x(), b.y() - a.y()));
			check(a, b, o, new Vec(random.nextDouble(), random.nextDouble()));
		}
	}
}
