package com.github.micycle1.openvoronoi4j.internal.numeric;

import static org.junit.jupiter.api.Assertions.*;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import org.junit.jupiter.api.Test;

class ExactTest {
	@Test
	void intermediateUnderflowCannotCertifySign() {
		assertEquals(1, Exact.signum(new Exact.Poly() {
			@Override
			public <V> V eval(Exact.Arith<V> m) {
				V x = m.of(0x1p-600), y = m.of(0x1p600);
				return m.sub(m.mul(m.mul(m.sq(x), y), y), m.of(.5));
			}
		}));
	}

	@Test
	void extremeQuadraticScales() {
		for (double s : new double[] { 0x1p-600, 0x1p600 }) {
			var roots = new ArrayList<Double>();
			Roots.solve(s, -3 * s, 2 * s, roots::add);
			roots.sort(Double::compare);
			assertEquals(List.of(1d, 2d), roots);
		}
	}

	/**
	 * Sign and the stage that decided it: 0 double, 1 DD, 2 Quadruple, 3
	 * BigDecimal.
	 */
	private static int[] decide(Exact.Poly p) {
		long[] before = new long[4];
		for (int i = 0; i < 4; i++) {
			before[i] = Exact.DECIDED[i].sum();
		}
		int sign = Exact.signum(p);
		for (int i = 0; i < 4; i++) {
			if (Exact.DECIDED[i].sum() != before[i]) {
				return new int[] { sign, i };
			}
		}
		throw new AssertionError("No stage counted");
	}

	private static Exact.Poly cross(double ax, double ay, double bx, double by, double cx, double cy, double dx, double dy) {
		return new Exact.Poly() {
			@Override
			public <V> V eval(Exact.Arith<V> m) {
				return m.cross(m.sub(m.of(bx), m.of(ax)), m.sub(m.of(by), m.of(ay)), m.sub(m.of(dx), m.of(cx)), m.sub(m.of(dy), m.of(cy)));
			}
		};
	}

	@Test
	void eachStageDecidesItsCase() {
		// Grid input: every operation fits a double, so even the zero is certified at
		// once.
		assertArrayEquals(new int[] { 0, 0 }, decide(cross(0, 0, .25, .75, 1, 1, 1.5, 2.5)));
		// Clear sign: the double filter suffices.
		assertArrayEquals(new int[] { 1, 0 }, decide(cross(0, 0, 1, 0, 0, 0, .1, .7)));
		// Relative size 2^-51: beyond the double filter, inside DD.
		double e = 1 + 0x1p-52;
		assertArrayEquals(new int[] { 1, 1 }, decide(cross(0, 0, e, 1, 0, 0, 1, e)));
		// Exactly parallel non-dyadic directions: products need 106 bits, which
		// Quadruple holds exactly.
		assertArrayEquals(new int[] { 0, 2 }, decide(cross(0, 0, .1, .7, 0, 0, .2, 1.4)));
		// Exponent spread of 400 bits and a cancellation to 2^-200: only exact
		// arithmetic sees it.
		Exact.Poly spread = new Exact.Poly() {
			@Override
			public <V> V eval(Exact.Arith<V> m) {
				return m.sub(m.sub(m.of(0x1p200), m.of(0x1p-200)), m.of(0x1p200));
			}
		};
		assertArrayEquals(new int[] { -1, 3 }, decide(spread));
	}

	@Test
	void randomNearDegenerateSignsMatchBigDecimal() {
		var random = new Random(7);
		int[] stages = new int[4];
		for (int i = 0; i < 20000; i++) {
			double ax = random.nextDouble(), ay = random.nextDouble();
			double ux = random.nextDouble() - .5, uy = random.nextDouble() - .5;
			double t = random.nextInt(4) == 0 ? random.nextInt(9) - 4 : random.nextDouble() * 8 - 4;
			double scale = Math.scalb(1.0, random.nextInt(80) - 40);
			// b - a and d - c nearly or exactly parallel, at varied scales and offsets.
			double bx = ax + ux * scale, by = ay + uy * scale;
			double cx = random.nextDouble() * 4, cy = random.nextDouble() * 4;
			double dx = cx + t * ux * scale, dy = cy + t * uy * scale;
			switch (random.nextInt(4)) {
				case 0 -> dx = Math.nextUp(dx);
				case 1 -> dy = Math.nextDown(dy);
				case 2 -> {
					dx = random.nextDouble();
					dy = random.nextDouble();
				}
				default -> {
				}
			}
			var p = cross(ax, ay, bx, by, cx, cy, dx, dy);
			int[] got = decide(p);
			stages[got[1]]++;
			String input = List.of(ax, ay, bx, by, cx, cy, dx, dy).toString();
			assertEquals(p.eval(Exact.BIG).signum(), got[0], () -> "case " + input);
		}
		// Every stage should see work, or the test is not exercising the cascade.
		for (int s : stages) {
			assertTrue(s > 0, () -> "stages " + java.util.Arrays.toString(stages));
		}
	}

	@Test
	void discriminantIsExact() {
		// b = 2a exactly with non-dyadic a and c = a: b^2 - 4ac is exactly zero, one
		// double root.
		var roots = new ArrayList<Double>();
		Roots.solve(.1, .2, .1, roots::add);
		assertEquals(List.of(-1.0), roots);
		// Shift c by one ulp either way: two roots or none.
		roots.clear();
		Roots.solve(.1, .2, Math.nextDown(.1), roots::add);
		assertEquals(2, roots.size());
		roots.clear();
		Roots.solve(.1, .2, Math.nextUp(.1), roots::add);
		assertEquals(List.of(), roots);
	}

	@Test
	void stagesAgreeOnArithmetic() {
		var random = new Random(3);
		for (int i = 0; i < 1000; i++) {
			double a = random.nextGaussian(), b = random.nextGaussian(), c = random.nextGaussian();
			Exact.Poly p = new Exact.Poly() {
				@Override
				public <V> V eval(Exact.Arith<V> m) {
					return m.div(m.add(m.sq(m.of(a)), m.mul(m.of(b), m.of(c))), m.sqrt(m.add(m.sq(m.of(c)), m.of(1))));
				}
			};
			double exact = p.eval(Exact.BIG).doubleValue();
			assertEquals(exact, Exact.QUAD.toDouble(p.eval(Exact.QUAD)), Math.ulp(exact));
			assertEquals(exact, p.eval(Exact.DOUBLE_DOUBLE).doubleValue(), Math.ulp(exact));
			assertEquals(exact, p.eval(Exact.BIG_ROUNDED).doubleValue(), Math.ulp(exact));
		}
	}
}
