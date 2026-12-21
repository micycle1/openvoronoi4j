package com.github.micycle1.openvoronoi4j;

import java.util.Objects;

/** Resource bounds for analytic recovery and optional post-construction checks. */
public record BuildOptions(int maxWindowExpansions, int maxFallbackSites, ValidationLevel validation,
                           CandidateStrategy candidates) {
    public BuildOptions(int maxWindowExpansions, int maxFallbackSites, ValidationLevel validation) {
        this(maxWindowExpansions, maxFallbackSites, validation, CandidateStrategy.AUTO);
    }

    public BuildOptions withCandidates(CandidateStrategy strategy) {
        return new BuildOptions(maxWindowExpansions, maxFallbackSites, validation, strategy);
    }

    public static final BuildOptions DEFAULT = new BuildOptions(24, 256, ValidationLevel.NONE);
    public BuildOptions {
        Objects.requireNonNull(validation);
        Objects.requireNonNull(candidates);
        if (maxWindowExpansions < 0 || maxFallbackSites < 0)
            throw new IllegalArgumentException("Negative build budget");
    }
}
