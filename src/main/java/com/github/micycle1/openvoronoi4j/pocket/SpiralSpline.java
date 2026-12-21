package com.github.micycle1.openvoronoi4j.pocket;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.function.Predicate;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.numeric.Vectors;
import com.github.micycle1.openvoronoi4j.pocket.SpiralBuilder.TreePosition;

/**
 * A cubic spline implementation of the approximation suggested by Held and de
 * Lorenzo (EuroCG 2017). Each bend contributes a displacement towards the
 * inside of its turn. The supports and fitting procedure here are specific to
 * this implementation. The spline is sampled because the public tool path
 * consists of segments.
 */
final class SpiralSpline {

	private static double length(Vec v) {
		return Math.sqrt(v.x() * v.x() + v.y() * v.y());
	}

	private static Vec subtract(Vec a, Vec b) {
		return new Vec(a.x() - b.x(), a.y() - b.y());
	}

	private final double epsilon;
	private static final int MAX_ATTEMPTS = 14;
	private static final int MAX_EXTRA_SAMPLES = 2_000_000;
	private final List<TreePosition> path;
	private final double[] arc;
	private final double[] width;
	// Change of unit tangent at each corner and unused step-over to its inner
	// neighbour.
	private final double[] turnX, turnY;
	private final double[] turnLength;
	private final double[] slack;
	// Path index of the matching corner one lap inward.
	private final int[] inner;
	private final double step;
	private final double tolerance;

	SpiralSpline(List<TreePosition> path, double step, double strength, double tolerance) {
		this.path = path;
		this.step = step;
		this.tolerance = tolerance;
		int n = path.size();
		arc = new double[n];
		width = new double[n];
		turnX = new double[n];
		turnY = new double[n];
		turnLength = new double[n];
		slack = new double[n];
		inner = new int[n];
		Vec previous = null;
		double magnitude = SpiralBuilder.magnitude(path.get(0).point);
		for (int i = 1; i < n; i++) {
			TreePosition a = path.get(i - 1);
			TreePosition b = path.get(i);
			magnitude = Math.max(magnitude, SpiralBuilder.magnitude(b.point));
			slack[i] = slack(b);
			inner[i] = b.inner.index;
			Vec delta = subtract(b.point, a.point);
			double d = length(delta);
			arc[i] = arc[i - 1] + d;
			Vec tangent = new Vec(delta.x() / d, delta.y() / d);
			if (previous != null) {
				Vec turn = subtract(tangent, previous);
				turnX[i - 1] = turn.x();
				turnY[i - 1] = turn.y();
				turnLength[i - 1] = length(turn);
				// Full strength rounds an isolated hairpin by at most half a step.
				width[i - 1] = Math.min(1.5 * step * strength, 2 * a.clearance);
			}
			previous = tangent;
		}
		epsilon = Math.max(step * 1e-10, SpiralBuilder.resolution(magnitude));
	}

	List<Vec> fit(List<TreePosition> boundary, Predicate<List<Vec>> crosses, List<Vec> raw) {
		for (TreePosition contact : boundary) {
			int i = contact.inner.index;
			width[i] = Math.min(width[i], 2 * slack(contact));
		}
		for (int attempt = 0; attempt < MAX_ATTEMPTS; attempt++) {
			// A bend's maximum displacement in isolation is w/3. Allow the
			// supports to differ by twice the available slack, leaving room
			// for overlapping bends. The segment test below checks the result.
			for (int i = path.size() - 1; i > 0; i--) {
				width[inner[i]] = Math.min(width[inner[i]], width[i] + 2 * slack[i]);
			}
			for (int i = 1; i < path.size(); i++) {
				width[i] = Math.min(width[i], width[inner[i]] + 2 * slack[i]);
			}
			taper();
			Samples samples = sample();
			if (!withinStep(samples, boundary, attempt)) {
				continue;
			}
			if (!crosses.test(samples.points)) {
				return samples.points;
			}
			// A fold within a lap can still occur in a narrow neck.
			for (int i = 1; i + 1 < width.length; i++) {
				width[i] *= 0.5;
			}
		}
		return raw;
	}

	private double slack(TreePosition p) {
		return Math.max(0, step - p.point.distance(p.inner.point));
	}

	// Limit how quickly the support of neighbouring bends can change.
	// A zero width pins a point and excludes all other bends from it.
	private void taper() {
		for (int i = 1; i < width.length; i++) {
			width[i] = Math.min(width[i], width[i - 1] + 0.5 * (arc[i] - arc[i - 1]));
		}
		for (int i = width.length - 2; i >= 0; i--) {
			width[i] = Math.min(width[i], width[i + 1] + 0.5 * (arc[i + 1] - arc[i]));
		}
	}

	/**
	 * In arc-length coordinates the raw polyline is a sum of linear ramps, weighted
	 * by changes of unit tangent. Replace each ramp max(0,t) by
	 *
	 * <pre>
	 * max(0,t) + max(0,w-|t|)^3 / (6 w^2).
	 * </pre>
	 *
	 * This is the second integral of a triangular B-spline of support [-w,w]. The
	 * derivative jump at zero cancels and the second derivative is continuous,
	 * including at both joins. Overlapping bends add linearly.
	 */
	private Samples sample() {
		Samples result = new Samples();
		result.add(path.get(0).point, 0);
		for (int i = 1; i < path.size(); i++) {
			subdivide(result, i, 0, 1);
			result.index[i] = result.points.size() - 1;
		}
		return result;
	}

	// Within a raw edge each scalar bend contribution is convex, even
	// across the end of its support. Its chord gap is concave, nonnegative
	// and zero at both ends, hence bounded by twice its midpoint gap.
	// Sum the bounds before applying the turn directions so opposite bends
	// cannot cancel at the midpoint and hide an S-shaped deviation.
	private void subdivide(Samples out, int i, double lo, double hi) {
		Vec a = path.get(i - 1).point;
		Vec b = path.get(i).point;
		Vec raw = hi == 1 ? b : interpolate(a, b, hi);
		double x = raw.x(), y = raw.y();
		double length = arc[i] - arc[i - 1];
		double span = (hi - lo) * length;
		double error = 0;
		// The bound only grows, so stop as soon as the interval must be split.
		for (int dir = -1; dir <= 1 && error <= tolerance; dir += 2) {
			int near = dir < 0 ? i - 1 : i;
			double offset = (dir < 0 ? lo : 1 - hi) * length;
			// Tapering orders the support endpoints on either side.
			for (int k = near; k > 0 && k < width.length - 1 && error <= tolerance; k += dir) {
				double w = width[k];
				double remaining = w - (Math.abs(arc[near] - arc[k]) + offset);
				if (remaining <= 0) {
					break;
				}
				double first = displacement(remaining, w);
				double last = displacement(remaining - span, w);
				double mid = displacement(remaining - span * 0.5, w);
				double gap = Math.max(0, first + last - 2 * mid);
				error += gap * turnLength[k];
				double scale = dir < 0 ? last : first;
				x += scale * turnX[k];
				y += scale * turnY[k];
			}
		}
		if (error <= tolerance) {
			out.add(new Vec(x, y), i - 1 + hi);
			return;
		}
		double mid = (lo + hi) * 0.5;
		if (i - 1 + mid == i - 1 + lo || i - 1 + mid == i - 1 + hi) {
			throw new IllegalArgumentException("Spline tolerance below parameter resolution");
		}
		subdivide(out, i, lo, mid);
		subdivide(out, i, mid, hi);
	}

	private static double displacement(double remaining, double width) {
		double f = Math.max(0, remaining) / width;
		return remaining * f * f / 6;
	}

	private final class Samples {
		final List<Vec> points = new ArrayList<>(path.size());
		final int[] index = new int[path.size()];
		double[] parameter = new double[path.size()];

		void add(Vec p, double t) {
			if (points.size() >= path.size() + MAX_EXTRA_SAMPLES) {
				throw new IllegalArgumentException("Too many spline samples. Increase the tolerance.");
			}
			if (points.size() == parameter.length) {
				parameter = Arrays.copyOf(parameter, parameter.length * 2);
			}
			parameter[points.size()] = t;
			points.add(p);
		}
	}

	/**
	 * Walk the two matched polylines at the same fractional progress on each pair
	 * of raw edges. Between sample events both positions are affine, so the
	 * distance is convex and its maximum occurs at an event. This checks whole
	 * segments, including when a branch splits and one side stands still.
	 */
	private boolean withinStep(Samples samples, List<TreePosition> boundary, int attempt) {
		boolean valid = true;
		for (int i = 1; i < path.size(); i++) {
			int a = path.get(i - 1).inner.index;
			int b = path.get(i).inner.index;
			if (!withinStep(samples.points, samples.parameter, samples.index[i - 1], samples.index[i], samples, a, b)) {
				restrict(i - 1, i, attempt);
				restrict(a, b, attempt);
				valid = false;
			}
		}
		// The last turn must also cover the fixed, discretized boundary.
		for (int i = 1; i < boundary.size(); i++) {
			TreePosition p = boundary.get(i - 1);
			TreePosition q = boundary.get(i);
			int a = p.inner.index;
			int b = q.inner.index;
			if (!withinStep(List.of(p.point, q.point), null, 0, 1, samples, a, b)) {
				restrict(a, b, attempt);
				valid = false;
			}
		}
		return valid;
	}

	private boolean withinStep(List<Vec> outer, double[] parameters, int start, int end, Samples samples, int a, int b) {
		assert b >= a : "Lap correspondence must preserve traversal order";
		int inner = samples.index[a], last = samples.index[b];
		int i = start, j = inner;
		double u = 0, v = 0;
		if (Vectors.farther(outer.get(i), samples.points.get(j), step + epsilon)) {
			return false;
		}
		// Merge the two sets of sample events. The fixed boundary and a
		// stationary inner corner both have only the final event at 1.
		while (i < end) {
			double nextU = i + 1 == end ? 1 : parameters[i + 1] - parameters[start];
			double nextV = j + 1 >= last ? 1 : (samples.parameter[j + 1] - a) / (b - a);
			double t = Math.min(nextU, nextV);
			Vec p = t == nextU ? outer.get(i + 1) : interpolate(outer.get(i), outer.get(i + 1), (t - u) / (nextU - u));
			Vec q = j == last ? samples.points.get(j)
					: t == nextV ? samples.points.get(j + 1) : interpolate(samples.points.get(j), samples.points.get(j + 1), (t - v) / (nextV - v));
			if (Vectors.farther(p, q, step + epsilon)) {
				return false;
			}
			if (t == nextU) {
				i++;
				u = t;
			}
			if (t == nextV) {
				j++;
				v = t;
			}
		}
		return true;
	}

	private static Vec interpolate(Vec a, Vec b, double u) {
		return new Vec(a.x() + (b.x() - a.x()) * u, a.y() + (b.y() - a.y()) * u);
	}

	private void restrict(int a, int b, int attempt) {
		for (int i = a; i <= b; i++) {
			width[i] = attempt >= MAX_ATTEMPTS - 4 ? 0 : width[i] * 0.8;
		}
	}
}
