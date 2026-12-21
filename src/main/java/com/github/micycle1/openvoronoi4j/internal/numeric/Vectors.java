package com.github.micycle1.openvoronoi4j.internal.numeric;

import com.github.micycle1.openvoronoi4j.geometry.Vec;

/** Vector arithmetic for all geometry in the library. */
public final class Vectors {
	// Far wider than the few ulps by which squares and hypot can disagree.
	private static final double MARGIN = 1e-12;
	// Below this, squares lose relative precision to underflow.
	private static final double MIN_FILTERED = 0x1p-450;

	private Vectors() {
	}

	/** Horner evaluation in the same order as o + (u + q*t)*t. */
	public static Vec evaluate(Vec o, Vec u, Vec q, double t) {
		return new Vec(o.x() + (u.x() + q.x() * t) * t, o.y() + (u.y() + q.y() * t) * t);
	}

	public static Vec add(Vec a, Vec b) {
		return new Vec(a.x() + b.x(), a.y() + b.y());
	}

	public static Vec sub(Vec a, Vec b) {
		return new Vec(a.x() - b.x(), a.y() - b.y());
	}

	public static Vec mul(Vec a, double s) {
		return new Vec(a.x() * s, a.y() * s);
	}

	public static Vec normal(Vec a) {
		return new Vec(-a.y(), a.x());
	}

	public static double dot(Vec a, Vec b) {
		return a.x() * b.x() + a.y() * b.y();
	}

	public static double cross(Vec a, Vec b) {
		return a.x() * b.y() - a.y() * b.x();
	}

	public static double norm(Vec a) {
		return Math.hypot(a.x(), a.y());
	}

	/** Same result as {@code a.distance(b) < r}, usually without the hypot. */
	public static boolean closer(Vec a, Vec b, double r) {
		double dx = a.x() - b.x(), dy = a.y() - b.y();
		double d2 = dx * dx + dy * dy, r2 = r * r;
		if (r > MIN_FILTERED) {
			if (d2 < r2 * (1 - MARGIN)) {
				return true;
			}
			if (d2 > r2 * (1 + MARGIN)) {
				return false;
			}
		}
		return Math.hypot(dx, dy) < r;
	}

	/** Same result as {@code a.distance(b) > r}, usually without the hypot. */
	public static boolean farther(Vec a, Vec b, double r) {
		double dx = a.x() - b.x(), dy = a.y() - b.y();
		double d2 = dx * dx + dy * dy, r2 = r * r;
		if (r > MIN_FILTERED) {
			if (d2 > r2 * (1 + MARGIN)) {
				return true;
			}
			if (d2 < r2 * (1 - MARGIN)) {
				return false;
			}
		}
		return Math.hypot(dx, dy) > r;
	}

	public static Vec unit(Vec a) {
		double n = norm(a);
		return new Vec(a.x() / n, a.y() / n);
	}
}
