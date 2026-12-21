package com.github.micycle1.openvoronoi4j;

import java.util.Optional;

/**
 * Describes how the diagram was actually built. For example, if an incremental
 * build succeeds only on retry, strategy is EXHAUSTIVE and fallbackReason
 * describes the first failure.
 *
 * @param strategy         algorithm used, empty for empty input or clipping
 *                         existing curves
 * @param windowExpansions number of times construction enlarged its working
 *                         area
 * @param fallbackReason   original failure when an exhaustive retry was needed
 */
public record BuildDiagnostics(Optional<ConstructionStrategy> strategy, int windowExpansions, Optional<String> fallbackReason) {
}
