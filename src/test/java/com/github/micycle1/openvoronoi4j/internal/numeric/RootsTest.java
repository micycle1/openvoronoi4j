package com.github.micycle1.openvoronoi4j.internal.numeric;

import static org.junit.jupiter.api.Assertions.assertEquals;

import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;

class RootsTest {
	@Test
	void extremeQuadraticScales() {
		for (double s : new double[] { 0x1p-600, 0x1p600 }) {
			var roots = new ArrayList<Double>();
			Roots.solve(s, -3 * s, 2 * s, roots::add);
			roots.sort(Double::compare);
			assertEquals(List.of(1d, 2d), roots);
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
}
