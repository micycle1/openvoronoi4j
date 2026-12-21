package com.github.micycle1.openvoronoi4j.medialaxis.pruning;

/**
 * Controls when a branch made terminal by an earlier removal becomes eligible.
 */
public enum PruningMode {
	/** Test only the original terminal paths. Newly exposed paths remain. */
	SINGLE_PASS,
	/**
	 * Continue towards the component's protected centre or cycles, carrying child
	 * significance forward.
	 */
	HIERARCHICAL
}
