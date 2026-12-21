package com.github.micycle1.openvoronoi4j;

import java.util.Objects;

import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;

/**
 * Construction settings. Incremental builds may retry exhaustively on failure
 * when the input has at most {@code maxFallbackSites} sites. Set it to zero to
 * propagate the original failure without retrying.
 */
public record BuildOptions(int maxWindowExpansions, int maxFallbackSites, ValidationLevel validation, ConstructionStrategy strategy) {
	public BuildOptions(int maxWindowExpansions, int maxFallbackSites, ValidationLevel validation) {
		this(maxWindowExpansions, maxFallbackSites, validation, ConstructionStrategy.INCREMENTAL);
	}

	/** Copies these settings with a different construction algorithm. */
	public BuildOptions withStrategy(ConstructionStrategy strategy) {
		return new BuildOptions(maxWindowExpansions, maxFallbackSites, validation, strategy);
	}

	/** Copies these settings with a different exhaustive retry limit. */
	public BuildOptions withMaxFallbackSites(int limit) {
		return new BuildOptions(maxWindowExpansions, limit, validation, strategy);
	}

	/** Copies these settings with a different post-build validation level. */
	public BuildOptions withValidation(ValidationLevel level) {
		return new BuildOptions(maxWindowExpansions, maxFallbackSites, level, strategy);
	}

	/**
	 * Copies these settings with a different limit on construction window growth.
	 */
	public BuildOptions withMaxWindowExpansions(int limit) {
		return new BuildOptions(limit, maxFallbackSites, validation, strategy);
	}

	/**
	 * Default incremental build with 512 expansions, fallback up to 256 sites and
	 * no validation.
	 */
	public static final BuildOptions DEFAULT = new BuildOptions(512, 256, ValidationLevel.NONE);

	public BuildOptions {
		Objects.requireNonNull(validation);
		Objects.requireNonNull(strategy);
		if (maxWindowExpansions < 0 || maxFallbackSites < 0) {
			throw new IllegalArgumentException("Negative build budget");
		}
	}
}
