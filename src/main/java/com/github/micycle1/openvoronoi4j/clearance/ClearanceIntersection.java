package com.github.micycle1.openvoronoi4j.clearance;

import java.util.List;

import com.github.micycle1.openvoronoi4j.topology.Edge;

/**
 * Where an edge has a requested clearance. The numbers are curve parameters.
 * Pass an isolated parameter to {@link Edge#pointAt(double)} for its position.
 * A constant-clearance edge can match along its entire length.
 */
public sealed interface ClearanceIntersection {
	/** No part of this edge has the requested clearance. */
	record None() implements ClearanceIntersection {
	}

	/**
	 * One or two distinct hits in increasing parameter order. A tangent or an
	 * endpoint hit appears once.
	 */
	record Points(List<Double> parameters) implements ClearanceIntersection {
		public Points {
			parameters = List.copyOf(parameters);
			if (parameters.isEmpty() || parameters.size() > 2 || parameters.stream().anyMatch(t -> !Double.isFinite(t))
					|| parameters.size() == 2 && parameters.get(0) >= parameters.get(1)) {
				throw new IllegalArgumentException("Expected one or two increasing finite parameters");
			}
		}
	}

	/**
	 * Every finite parameter from min through max matches, including finite bounds.
	 */
	record Interval(double min, double max) implements ClearanceIntersection {
		public Interval {
			if (!(min < max)) {
				throw new IllegalArgumentException("Expected increasing interval bounds");
			}
		}
	}
}
