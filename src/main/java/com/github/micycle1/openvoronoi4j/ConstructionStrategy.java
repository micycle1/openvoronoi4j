package com.github.micycle1.openvoronoi4j;

/**
 * Algorithm used to construct a diagram. Recovery is controlled by
 * {@link BuildOptions#maxFallbackSites()}.
 */
public enum ConstructionStrategy {
	/**
	 * Build the point diagram, insert segments in place and clip once at the end.
	 */
	INCREMENTAL,
	/**
	 * Compare all pairs against all competitors. Intended for small reference
	 * builds.
	 */
	EXHAUSTIVE
}
