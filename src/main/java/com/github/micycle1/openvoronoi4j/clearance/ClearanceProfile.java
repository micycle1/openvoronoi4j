package com.github.micycle1.openvoronoi4j.clearance;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.topology.Edge;

/**
 * Describes how far a point on an edge lies from the closest input site. For
 * example, the bisector of (0, 0) and (4, 0) is the line x = 2. Its minimum
 * clearance is 2 at (2, 0). Moving up or down the line increases the clearance
 * without limit unless the diagram is clipped.
 *
 * <p>
 * Use {@link Edge#clearance()} to get the profile. Both {@link #minimum()} and
 * {@link #maximum()} return distances in input units.
 */
public final class ClearanceProfile {
	// On an analytic edge clearance has one of three forms:
	// hypot(t - center, height), height + k*t^2, or |slope*t + intercept|.
	private enum Form {
		POINT, PARABOLA, LINE
	}

	private final Edge edge;
	private final Curve curve;
	private final Form form;
	private final double center, height, coefficient;

	/**
	 * Obtain a profile for a published edge, normally via {@link Edge#clearance()}.
	 */
	public ClearanceProfile(Edge edge) {
		this.edge = edge;
		curve = edge.curve();
		if (curve instanceof Curve.Parabola p) {
			form = Form.PARABOLA;
			coefficient = norm(curve.quadratic());
			height = 0.25 / coefficient;
			center = -p.shift();
		} else if (edge.role() == Edge.Role.FEATURE_TRANSITION) {
			// The local origin is the endpoint, regardless of which cell is on the left.
			form = Form.POINT;
			center = height = 0;
			coefficient = 1;
		} else if (edge.firstFeature() instanceof Feature.Point point) {
			form = Form.POINT;
			Vec delta = sub(point.position(), curve.origin());
			center = dot(delta, curve.axis());
			height = Math.abs(cross(delta, curve.axis()));
			coefficient = 1;
		} else {
			form = Form.LINE;
			SegmentSite segment = ((Feature.Segment) edge.firstFeature()).site();
			Vec direction = unit(sub(segment.b(), segment.a()));
			boolean generator = edge.role() == Edge.Role.GENERATOR;
			height = generator ? 0 : cross(direction, sub(curve.origin(), segment.a()));
			coefficient = generator || parallelWalls(edge, segment) ? 0 : cross(direction, curve.axis());
			center = coefficient == 0 ? 0 : -height / coefficient;
		}
	}

	// The published bisector axis can differ from a parallel wall by a rounding
	// unit.
	private static boolean parallelWalls(Edge edge, SegmentSite first) {
		return edge.isBisector() && edge.secondFeature().orElseThrow() instanceof Feature.Segment other && Distances.parallel(first, other.site());
	}

	/**
	 * Evaluates the distance at a curve parameter, in input units.
	 * 
	 * @throws IllegalArgumentException for a nonfinite or out-of-range parameter
	 */
	public double at(double t) {
		if (!Double.isFinite(t) || t < curve.min() || t > curve.max()) {
			throw new IllegalArgumentException("Outside the curve interval");
		}
		// Re-evaluating a rounded parameter can move a junction by a few ulps.
		// At a finite end, all varying profiles must agree on the vertex event.
		if (!isConstant() && (t == curve.min() || t == curve.max())) {
			return (t == curve.min() ? edge.start() : edge.end()).orElseThrow().clearance();
		}
		return switch (form) {
			case POINT -> Math.hypot(t - center, height);
			case PARABOLA -> Math.fma(coefficient * (t - center), t - center, height);
			case LINE -> Math.abs(Math.fma(coefficient, t, height));
		};
	}

	/**
	 * True for a generator or an edge at a fixed distance from a parallel segment.
	 */
	public boolean isConstant() {
		return coefficient == 0;
	}

	/**
	 * True if clearance never reverses direction on this edge. Includes constant
	 * profiles.
	 */
	public boolean isMonotonic() {
		return isConstant() || center <= curve.min() || center >= curve.max();
	}

	/**
	 * Smallest clearance, accounting for a possible minimum between the endpoints.
	 */
	public double minimum() {
		return at(Math.min(curve.max(), Math.max(curve.min(), center)));
	}

	/**
	 * Largest clearance, or positive infinity if the distance grows without bound.
	 */
	public double maximum() {
		if (isConstant()) {
			return minimum();
		}
		return curve.isUnbounded() ? Double.POSITIVE_INFINITY : Math.max(at(curve.min()), at(curve.max()));
	}

	/**
	 * Isolated extrema in parameter order. Includes finite endpoints and any
	 * interior minimum. Constant profiles have no isolated extrema.
	 */
	public List<ClearanceExtremum> extrema() {
		if (isConstant()) {
			return List.of();
		}
		var result = new ArrayList<ClearanceExtremum>(3);
		if (Double.isFinite(curve.min())) {
			result.add(extremum(curve.min(), center <= curve.min()));
		}
		if (!isMonotonic()) {
			result.add(extremum(center, true));
		}
		if (Double.isFinite(curve.max())) {
			result.add(extremum(curve.max(), center >= curve.max()));
		}
		return List.copyOf(result);
	}

	private ClearanceExtremum extremum(double t, boolean minimum) {
		return new ClearanceExtremum(t, at(t), minimum ? ClearanceExtremum.Kind.MINIMUM : ClearanceExtremum.Kind.MAXIMUM);
	}

	/**
	 * Finds every position at the requested distance from the sites. For two points
	 * four units apart, their full bisector has no hits below radius 2, one at 2
	 * and two above 2. Between parallel walls four units apart, radius 2 gives a
	 * whole interval instead.
	 *
	 * <pre>{@code
	 * if (edge.clearance().intersect(3) instanceof ClearanceIntersection.Points hits) {
	 * 	for (double t : hits.parameters()) {
	 * 		Vec position = edge.pointAt(t);
	 * 	}
	 * }
	 * }</pre>
	 * 
	 * @throws IllegalArgumentException if radius is negative or nonfinite
	 */
	public ClearanceIntersection intersect(double radius) {
		if (!(radius >= 0 && Double.isFinite(radius))) {
			throw new IllegalArgumentException("Expected a finite nonnegative radius");
		}
		double lo = curve.min(), hi = curve.max();
		if (radius < minimum() || radius > maximum()) {
			return new ClearanceIntersection.None();
		}
		if (isConstant()) {
			return new ClearanceIntersection.Interval(lo, hi);
		}
		var hits = new ArrayList<Double>(2);
		// Solve each monotone portion separately. Preserve the exact bounds
		// when the requested distance was read from an endpoint.
		if (lo < center) {
			solve(lo, Math.min(hi, center), radius, -1, hits);
		}
		if (hi > center) {
			solve(Math.max(lo, center), hi, radius, 1, hits);
		}
		return hits.isEmpty() ? new ClearanceIntersection.None() : new ClearanceIntersection.Points(hits);
	}

	private void solve(double lo, double hi, double radius, int sign, List<Double> hits) {
		double left = Double.isFinite(lo) ? at(lo) : Double.POSITIVE_INFINITY;
		double right = Double.isFinite(hi) ? at(hi) : Double.POSITIVE_INFINITY;
		if (radius < Math.min(left, right) || radius > Math.max(left, right)) {
			return;
		}
		double t;
		if (radius == left) {
			t = lo;
		} else if (radius == right) {
			t = hi;
		} else {
			t = switch (form) {
				case POINT -> center + sign * Math.sqrt(radius - height) * Math.sqrt(radius) * Math.sqrt(1 + height / radius);
				case PARABOLA -> center + sign * Math.sqrt(radius - height) / Math.sqrt(coefficient);
				case LINE -> (sign * Math.copySign(radius, coefficient) - height) / coefficient;
			};
			t = Math.max(lo, Math.min(hi, t));
		}
		if (Double.isFinite(t) && (hits.isEmpty() || t != hits.get(0))) {
			hits.add(t == 0 ? 0.0 : t);
		}
	}
}
