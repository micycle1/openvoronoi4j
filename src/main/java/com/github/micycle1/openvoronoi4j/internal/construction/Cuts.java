package com.github.micycle1.openvoronoi4j.internal.construction;

import java.util.Arrays;
import java.util.function.DoubleConsumer;

/**
 * Reusable parameter buffer for one curve at a time. Roots must be finite, but
 * explicitly supplied interval endpoints may be infinite.
 */
final class Cuts implements DoubleConsumer {
	private double[] values = new double[16];
	private int size;

	void clear() {
		size = 0;
	}

	@Override
	public void accept(double root) {
		if (Double.isFinite(root)) {
			add(root);
		}
	}

	void add(double t) {
		if (size == values.length) {
			values = Arrays.copyOf(values, size * 2);
		}
		values[size++] = t;
	}

	void sort() {
		Arrays.sort(values, 0, size);
	}

	int size() {
		return size;
	}

	double get(int i) {
		return values[i];
	}
}
