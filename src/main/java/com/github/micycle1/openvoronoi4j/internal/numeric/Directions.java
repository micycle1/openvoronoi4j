package com.github.micycle1.openvoronoi4j.internal.numeric;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.Arrays;
import java.util.TreeMap;

import com.github.micycle1.openvoronoi4j.geometry.Vec;

/**
 * Unit directions between sites. Those parallel up to the rounding of the input
 * coordinates share one value, as do perpendicular ones up to a quarter turn.
 * Dot and cross products are then exactly zero, so the lines of a rotated grid
 * never meet at a remote point.
 */
public final class Directions {
	// Rounding moves each endpoint by up to about one unit in each axis.
	private static final double UNITS = 4;
	// Never share visibly different directions, however short the span.
	private static final double LIMIT = 0x1p-32;
	// Lines that meet within this many spans of each other are not parallel.
	private static final double REMOTE = 0x1p20;
	// Bounds the error of a computed angle.
	private static final double ANGLE = 0x1p-49;

	private record Entry(Vec u, double tolerance) {
	}

	private final TreeMap<Double, Entry> byAngle = new TreeMap<>();
	private final Vec offset;
	private final double scale;

	/** Positions given here were an input coordinate minus offset, over scale. */
	public Directions(Vec offset, double scale) {
		this.offset = offset;
		this.scale = scale;
	}

	/** Direction from a to b. The first of several parallel ones is kept. */
	public Vec of(Vec a, Vec b) {
		double length = a.distance(b);
		double tolerance = Math.max(ANGLE, Math.min(Math.min(LIMIT, length / REMOTE), UNITS * Math.max(rounding(a), rounding(b)) / length));
		Vec u = unit(sub(b, a));
		int turns = 0;
		while (!(u.x() > 0 && u.y() >= 0)) {
			u = back(u);
			turns++;
		}
		double angle = Math.atan2(u.y(), u.x());
		Vec shared = find(angle, tolerance);
		if (shared == null) {
			byAngle.put(angle, new Entry(u, tolerance));
			shared = u;
		}
		for (; turns > 0; turns--) {
			shared = normal(shared);
		}
		return shared;
	}

	private static Vec back(Vec v) {
		return new Vec(v.y(), -v.x());
	}

	// Spacing of the input coordinates around p. A quarter turn may swap axes,
	// so allow for the larger offset.
	private double rounding(Vec p) {
		double far = Math.max(Math.abs(offset.x()), Math.abs(offset.y())) + Math.max(Math.abs(p.x()), Math.abs(p.y())) * scale;
		return Math.ulp(far) / scale;
	}

	private Vec find(double angle, double tolerance) {
		Vec best = null;
		double gap = Double.POSITIVE_INFINITY;
		// The ends of the quadrant are neighbors, a quarter turn apart.
		for (int wrap = -1; wrap <= 1; wrap++) {
			double target = angle - wrap * (Math.PI / 2);
			for (var e : Arrays.asList(byAngle.floorEntry(target), byAngle.ceilingEntry(target))) {
				if (e == null || Math.abs(e.getKey() - target) >= gap || Math.abs(e.getKey() - target) > tolerance + e.getValue().tolerance) {
					continue;
				}
				gap = Math.abs(e.getKey() - target);
				Vec u = e.getValue().u;
				best = wrap == 0 ? u : wrap > 0 ? normal(u) : back(u);
			}
		}
		return best;
	}

	/** Whether two directions given out here are the same or opposite. */
	public static boolean parallel(Vec u, Vec v) {
		return cross(u, v) == 0;
	}
}
