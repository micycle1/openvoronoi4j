package com.github.micycle1.openvoronoi4j;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

/**
 * Describes how far a point on an edge lies from the closest input site.
 * For example, the bisector of (0, 0) and (4, 0) is the line x = 2.
 * Its minimum clearance is 2 at (2, 0). Moving up or down the line
 * increases the clearance without limit unless the diagram is clipped.
 *
 * <p>Use {@link Edge#clearance()} to get the profile. Both
 * {@link #minimum()} and {@link #maximum()} return distances in input units.
 */
public final class ClearanceProfile {
	private final Edge edge;

	ClearanceProfile(Edge edge) {
		this.edge = edge;
	}

	/** Evaluates the distance at a finite parameter in the edge interval. */
	public double at(double t) {
		return edge.clearance(t);
	}

	/** Minimum distance over this edge. */
	public double minimum() {
		if (edge.role() == Edge.Role.GENERATOR) {
			return 0;
		}
		Curve c = edge.curve();
		double t = 0;
		if (c instanceof Curve.Line) {
			if (edge.firstFeature() instanceof Feature.Point p) {
				t = dot(sub(p.position(), c.origin()), c.axis());
			} else {
				SegmentSite l = ((Feature.Segment) edge.firstFeature()).site();
				Vec d = sub(l.b(), l.a());
				if (cross(d, c.axis()) != 0) {
					t = cross(d, sub(l.a(), c.origin())) / cross(d, c.axis());
				}
			}
		}
		return at(Math.min(c.max(), Math.max(c.min(), t)));
	}

	/** Maximum distance, or positive infinity on an unbounded edge. */
	public double maximum() {
		Curve c = edge.curve();
		if (c.isUnbounded()) {
			return Double.POSITIVE_INFINITY;
		}
		return Math.max(at(c.min()), at(c.max()));
	}
}
