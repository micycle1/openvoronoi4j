package com.github.micycle1.openvoronoi4j.geometry;

import org.locationtech.jts.geom.Coordinate;

/**
 * Finite immutable XY coordinate or vector. Both signs of zero are represented
 * by positive zero.
 */
public record Vec(double x, double y) {
	public Vec {
		if (!Double.isFinite(x) || !Double.isFinite(y)) {
			throw new IllegalArgumentException("Nonfinite coordinate");
		}
		if (x == 0) {
			x = 0;
		}
		if (y == 0) {
			y = 0;
		}
	}

	public Vec(Coordinate c) {
		this(c.x, c.y);
	}

	public Coordinate coordinate() {
		return new Coordinate(x, y);
	}

	public double distance(Vec p) {
		return Math.hypot(x - p.x, y - p.y);
	}
}
