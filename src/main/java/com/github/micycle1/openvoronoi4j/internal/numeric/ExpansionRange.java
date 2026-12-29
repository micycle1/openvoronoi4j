package com.github.micycle1.openvoronoi4j.internal.numeric;

import com.github.micycle1.openvoronoi4j.geometry.Vec;

/**
 * Conservative domain for the expansion predicates used here (degree at most
 * six). Each coordinate is a multiple of 2^-148, so even a six-factor product
 * has no bits below 2^-888. Differences are at most 2^97, leaving ample room
 * for sums, products and filter bounds. Check original inputs before rounding.
 */
public final class ExpansionRange {
	private ExpansionRange() {
	}

	private static boolean contains(double x) {
		return x == 0 || Math.abs(x) >= 0x1p-96 && Math.abs(x) <= 0x1p96;
	}

	public static boolean contains(double x, double y) {
		return contains(x) && contains(y);
	}

	static boolean contains(Vec p) {
		return contains(p.x(), p.y());
	}
}
