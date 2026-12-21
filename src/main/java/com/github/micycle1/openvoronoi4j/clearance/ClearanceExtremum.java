package com.github.micycle1.openvoronoi4j.clearance;

/**
 * An isolated local minimum or maximum on an edge, including one-sided
 * extrema at finite endpoints. The parameter is measured along the curve
 * axis and the clearance is a distance in input units.
 */
public record ClearanceExtremum(double parameter, double clearance, Kind kind) {
	/** Whether nearby positions have greater or smaller clearance. */
	public enum Kind {
		/** A closest approach to the input. */
		MINIMUM,
		/** A farthest point relative to nearby positions on this edge. */
		MAXIMUM
	}
}
