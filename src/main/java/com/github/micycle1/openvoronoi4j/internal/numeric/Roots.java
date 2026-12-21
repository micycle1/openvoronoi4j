package com.github.micycle1.openvoronoi4j.internal.numeric;

import java.math.BigDecimal;
import java.math.MathContext;
import java.util.function.DoubleConsumer;

public final class Roots {
	private Roots() {
	}

	/**
	 * Real roots of a t^2 + b t + c. Whether the discriminant is zero or negative
	 * is decided exactly.
	 */
	public static void solve(double a, double b, double c, DoubleConsumer out) {
		if (a == 0) {
			if (b != 0) {
				out.accept(-c / b);
			}
			return;
		}
		double ac = 4 * a * c;
		double disc = Math.fma(b, b, -ac);
		if (!Double.isFinite(disc) || Math.abs(disc) < Double.MIN_NORMAL
				|| Math.abs(disc) <= 8 * Math.ulp(Math.max(b * b, Math.abs(ac)))) {
			solveWide(new BigDecimal(a), new BigDecimal(b), new BigDecimal(c), out);
			return;
		}
		if (disc < 0) {
			return;
		}
		double q = -.5 * (b + Math.copySign(Math.sqrt(disc), b));
		out.accept(q / a);
		out.accept(c / q);
	}

	// Keep the discriminant exact and both divisions in wide arithmetic.
	private static void solveWide(BigDecimal a, BigDecimal b, BigDecimal c, DoubleConsumer out) {
		var mc = MathContext.DECIMAL128;
		var disc = b.multiply(b).subtract(a.multiply(c).multiply(BigDecimal.valueOf(4)));
		if (disc.signum() < 0) {
			return;
		}
		if (disc.signum() == 0) {
			out.accept(b.negate().divide(a.add(a), mc).doubleValue());
			return;
		}
		var root = disc.sqrt(mc);
		var q = b.add(b.signum() < 0 ? root.negate() : root).multiply(BigDecimal.valueOf(-.5));
		out.accept(q.divide(a, mc).doubleValue());
		out.accept(c.divide(q, mc).doubleValue());
	}
}
