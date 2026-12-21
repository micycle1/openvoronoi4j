package com.github.micycle1.openvoronoi4j.validation;

/** Cumulative checks for construction and explicit validation. */
public enum ValidationLevel {
	/** Skip checks. */
	NONE,
	/** Check connectivity and half-edge incidence. */
	TOPOLOGY,
	/** Also check distances and feature consistency at sample points. */
	GEOMETRY,
	/** Also compare samples with every input site. Expensive on large diagrams. */
	FULL
}
