package com.github.micycle1.openvoronoi4j.pocket;

import java.util.List;
import java.util.Objects;

import org.locationtech.jts.geom.*;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;

/**
 * An outward spiral for each simple tool-centre region. Supply the permitted
 * centre region after any cutter-radius allowance. Use {@link #toGeometry} for
 * drawing, or read the ordered points of each component separately.
 *
 * <pre>{@code
 * var path = SpiralToolPath.of(domain, 0.5);
 * var lines = path.toGeometry(factory);
 * }</pre>
 *
 * <p>
 * The linearized Held and de Lorenzo construction starts halfway along a
 * diameter of the sampled medial tree. An impulse propagates along the tree and
 * its clearance lines to reach the boundary simultaneously. A second
 * propagation joins successive turns. Optional cubic smoothing rounds bends and
 * falls back to the original polyline if fitting fails. The result consists of
 * straight segments, with no feed or lift commands.
 *
 * @param components separate paths in medial component order
 */
public record SpiralToolPath(List<Component> components) {
	public SpiralToolPath {
		components = List.copyOf(components);
	}

	/**
	 * Uses the default settings of {@link Options#of}.
	 * 
	 * @param domain   simple polygon or disjoint simple polygons
	 * @param stepOver positive finite target spacing between turns in input units
	 * @see #of(PolygonDiagram, Options)
	 */
	public static SpiralToolPath of(PolygonDiagram domain, double stepOver) {
		return of(domain, Options.of(stepOver));
	}

	/**
	 * Computes a separate spiral for each component of the full medial axis. Empty
	 * input gives an empty result.
	 * 
	 * @param domain  permitted tool-centre region
	 * @param options turn spacing, smoothing and output controls
	 * @throws IllegalArgumentException for islands, cycles or excessive lap counts
	 * @throws IllegalStateException    if the sampled path crosses itself or the
	 *                                  boundary. Try a smaller step-over to resolve
	 *                                  narrow features.
	 */
	public static SpiralToolPath of(PolygonDiagram domain, Options options) {
		Objects.requireNonNull(options);
		if (domain.segments().stream().anyMatch(s -> s.isHole())) {
			throw new IllegalArgumentException("Spirals require polygons without holes");
		}
		return new SpiralToolPath(domain.medialAxis().components().stream().map(c -> new SpiralBuilder(domain, options, c).build()).toList());
	}

	/** One open line per component, with no links between separate pockets. */
	public MultiLineString toGeometry(GeometryFactory factory) {
		return factory.createMultiLineString(components.stream()
				.map(c -> factory.createLineString(c.points().stream().map(Vec::coordinate).toArray(Coordinate[]::new))).toArray(LineString[]::new));
	}

	/**
	 * Spiral settings. Start from {@link #of} and change only what you need.
	 *
	 * <pre>{@code
	 * var options = SpiralToolPath.Options.of(0.5).withSmoothing(1).withMaxLaps(500);
	 * }</pre>
	 *
	 * @param stepOver           positive finite target turn spacing in input units
	 * @param smoothing          strength from 0 (raw polyline) to 1 (full
	 *                           smoothing)
	 * @param samplingLength     positive target interval for sampling the medial
	 *                           axis and its contacts. Reduce this to resolve
	 *                           detail without changing the turn spacing.
	 * @param maxLaps            positive limit per component. Smaller step-overs
	 *                           require more laps.
	 * @param retainConstruction keep raw laps and wavefronts for inspection, at
	 *                           additional memory cost
	 * @param tolerance          positive maximum chord error in input units when
	 *                           sampling the smoothed spline. Larger values add
	 *                           fewer points. Raw lap vertices remain sampling
	 *                           locations. Ignored with smoothing off.
	 */
	public record Options(double stepOver, double smoothing, double samplingLength, int maxLaps, boolean retainConstruction, double tolerance) {
		/**
		 * Half-strength smoothing, sampling at the step-over, a 2000 lap limit, no
		 * construction geometry and a spline tolerance of 1% of the step-over.
		 */
		public static Options of(double stepOver) {
			return new Options(stepOver, 0.5, stepOver, 2000, false, Math.max(Double.MIN_VALUE, stepOver * 0.01));
		}

		/** Return the same settings with a different smoothing strength in [0,1]. */
		public Options withSmoothing(double smoothing) {
			return new Options(stepOver, smoothing, samplingLength, maxLaps, retainConstruction, tolerance);
		}

		/**
		 * Return the same settings with a different sampling interval in input units.
		 */
		public Options withSamplingLength(double samplingLength) {
			return new Options(stepOver, smoothing, samplingLength, maxLaps, retainConstruction, tolerance);
		}

		/** Return the same settings with a different lap limit per component. */
		public Options withMaxLaps(int maxLaps) {
			return new Options(stepOver, smoothing, samplingLength, maxLaps, retainConstruction, tolerance);
		}

		/**
		 * Return the same settings, choosing whether to keep raw laps and wavefronts.
		 */
		public Options withRetainConstruction(boolean retainConstruction) {
			return new Options(stepOver, smoothing, samplingLength, maxLaps, retainConstruction, tolerance);
		}

		/**
		 * Return the same settings with a different spline chord error in input units.
		 */
		public Options withTolerance(double tolerance) {
			return new Options(stepOver, smoothing, samplingLength, maxLaps, retainConstruction, tolerance);
		}

		public Options {
			AxisWalk.checkStep(stepOver);
			if (!(tolerance > 0 && Double.isFinite(tolerance))) {
				throw new IllegalArgumentException("Spline tolerance must be positive and finite");
			}
			if (!(samplingLength > 0 && Double.isFinite(samplingLength))) {
				throw new IllegalArgumentException("Sampling length must be positive and finite");
			}
			if (!(smoothing >= 0 && smoothing <= 1) || maxLaps < 1) {
				throw new IllegalArgumentException("Expected smoothing in [0,1] and a positive lap limit");
			}
		}
	}

	/**
	 * @param points     final polyline from the balanced tree centre to the outline
	 * @param rawPoints  polyline before rounding
	 * @param lapCount   number of turns, available even with construction storage
	 *                   off
	 * @param laps       unsmoothed turns with shared endpoints, empty unless
	 *                   requested
	 * @param wavefronts equal-time contours from the initial singleton to the
	 *                   closed boundary, empty unless requested
	 */
	public record Component(List<Vec> points, List<Vec> rawPoints, int lapCount, List<List<Vec>> laps, List<List<Vec>> wavefronts) {
		public Component {
			points = List.copyOf(points);
			rawPoints = List.copyOf(rawPoints);
			laps = laps.stream().map(List::copyOf).toList();
			wavefronts = wavefronts.stream().map(List::copyOf).toList();
		}
	}
}
