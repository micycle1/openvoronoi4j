package com.github.micycle1.openvoronoi4j;

import java.util.Objects;

/**
 * Construction settings. Incremental builds may retry exhaustively on failure
 * when the input has at most {@code maxFallbackSites} sites. Set it to zero to
 * propagate the original failure without retrying.
 */
public record BuildOptions(int maxWindowExpansions, int maxFallbackSites, ValidationLevel validation, ConstructionStrategy strategy) {
	public BuildOptions(int maxWindowExpansions, int maxFallbackSites, ValidationLevel validation) {
		this(maxWindowExpansions, maxFallbackSites, validation, ConstructionStrategy.INCREMENTAL);
	}

	public BuildOptions withStrategy(ConstructionStrategy strategy) {
		return new BuildOptions(maxWindowExpansions, maxFallbackSites, validation, strategy);
	}

	public BuildOptions withMaxFallbackSites(int limit) {
		return new BuildOptions(maxWindowExpansions, limit, validation, strategy);
	}

	// A factor of four per step covers the full finite exponent range.
	public static final BuildOptions DEFAULT = new BuildOptions(512, 256, ValidationLevel.NONE);

	public BuildOptions {
		Objects.requireNonNull(validation);
		Objects.requireNonNull(strategy);
		if (maxWindowExpansions < 0 || maxFallbackSites < 0) {
			throw new IllegalArgumentException("Negative build budget");
		}
	}
}
