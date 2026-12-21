package com.github.micycle1.openvoronoi4j.geometry;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import org.locationtech.jts.geom.*;

import com.github.micycle1.openvoronoi4j.topology.Edge;

/**
 * The shape of a Voronoi edge, either a straight {@link Line} or a
 * {@link Parabola}. To get the endpoints of a bounded edge, evaluate
 * {@code curve.at(curve.min())} and {@code curve.at(curve.max())}. The bounds
 * can be infinite for a ray or a full line. Clip the diagram before sampling
 * those edges.
 *
 * <p>
 * The parameter measures signed distance along the local axis. On a parabola,
 * equally spaced parameters generally give unequal distances along the arc. Use
 * {@link #length()} for arc length and {@link Edge#clearance(double)} for the
 * distance to the nearest site.
 */
public sealed interface Curve permits Curve.Line, Curve.Parabola {
	/** Reference position at parameter zero, possibly outside the interval. */
	Vec origin();

	/** Unit direction of increasing parameter at zero. */
	Vec axis();

	/** Lower bound, possibly negative infinity. */
	double min();

	/** Upper bound, possibly positive infinity. */
	double max();

	/** Coefficient of the squared parameter, zero for a line. */
	default Vec quadratic() {
		return Line.ZERO;
	}

	/**
	 * Evaluates origin + axis * t + quadratic * t² without clamping to the edge.
	 */
	default Vec at(double t) {
		return evaluate(origin(), axis(), quadratic(), t);
	}

	/** Derivative with respect to t, generally non-unit on parabolas. */
	default Vec tangent(double t) {
		Vec u = axis(), q = quadratic();
		double s = 2 * t;
		return new Vec(u.x() + q.x() * s, u.y() + q.y() * s);
	}

	/** Whether either parameter bound is infinite. */
	default boolean isUnbounded() {
		return !Double.isFinite(min()) || !Double.isFinite(max());
	}

	/** Arc length over the interval, positive infinity for unbounded curves. */
	default double length() {
		if (isUnbounded()) {
			return Double.POSITIVE_INFINITY;
		}
		double k = 2 * norm(quadratic());
		return k == 0 ? max() - min() : primitive(max(), k) - primitive(min(), k);
	}

	private static double primitive(double t, double k) {
		double x = Math.abs(k * t), r = Math.hypot(1, x);
		double asinh = Math.log1p(x + x * (x / (1 + r)));
		return .5 * (t * r + Math.copySign(asinh / k, t));
	}

	/**
	 * Samples a bounded interval uniformly in parameter, including both endpoints.
	 * Requires at least two points.
	 */
	default List<Vec> sample(int count) {
		if (isUnbounded() || count < 2) {
			throw new IllegalArgumentException("Need finite interval and at least two samples");
		}
		var result = new ArrayList<Vec>(count);
		for (int i = 0; i < count; i++) {
			result.add(at(i == count - 1 ? max() : min() + (max() - min()) * i / (count - 1)));
		}
		return List.copyOf(result);
	}

	/**
	 * Approximates a bounded curve by straight segments with at most the given
	 * chord error in input units. For example, with coordinates in metres,
	 * {@code sample(0.01)} allows one centimetre of error. The overload
	 * {@code sample(10)} instead asks for exactly ten points.
	 *
	 * @throws IllegalArgumentException for an unbounded curve, a nonpositive or
	 *                                  nonfinite tolerance, or too many required
	 *                                  samples
	 */
	default List<Vec> sample(double tolerance) {
		if (!(tolerance > 0 && Double.isFinite(tolerance))) {
			throw new IllegalArgumentException("Invalid tolerance");
		}
		// Maximum chord error of a quadratic on an interval of width h is |q| h²/4.
		double steps = Math.ceil((max() - min()) * Math.sqrt(norm(quadratic()) / tolerance) * .5);
		if (steps >= Integer.MAX_VALUE - 1) {
			throw new IllegalArgumentException("Sampling budget exceeded");
		}
		return sample(Math.max(2, (int) steps + 1));
	}

	/** Approximates a bounded curve using {@link #sample(double)}. */
	default LineString toLineString(GeometryFactory factory, double tolerance) {
		return factory.createLineString(sample(tolerance).stream().map(Vec::coordinate).toArray(Coordinate[]::new));
	}

	/**
	 * A finite segment, ray or infinite straight line according to its parameter
	 * bounds.
	 */
	record Line(Vec origin, Vec axis, double min, double max) implements Curve {
		private static final Vec ZERO = new Vec(0, 0);
	}

	/**
	 * A parabolic arc with vertex at the origin and quadratic coefficient
	 * perpendicular to the axis.
	 */
	record Parabola(Vec origin, Vec axis, Vec quadratic, double min, double max) implements Curve {
		public Vec focus() {
			return add(origin, mul(unit(quadratic), .25 / norm(quadratic)));
		}

		public Line directrix() {
			return new Line(sub(origin, sub(focus(), origin)), axis, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY);
		}
	}
}
