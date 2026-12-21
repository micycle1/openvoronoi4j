package com.github.micycle1.openvoronoi4j.medialaxis.pruning;

/**
 * Decides whether to remove an eligible terminal path. Returning true removes
 * the path up to its attachment. The engine protects cycles, connectivity and
 * one largest disk per component before invoking this predicate.
 *
 * <pre>{@code
 * var result = axis.prune(m -> m.length() < 5 && m.maximumRadius() < 2);
 * }</pre>
 *
 * <p>
 * Use a deterministic predicate independent of evaluation order. The engine can
 * visit symmetric tips in either order.
 */
@FunctionalInterface
public interface PruningStrategy {
	/** Returns true to discard this terminal path, false to keep it. */
	boolean shouldPrune(BranchMetrics metrics);
}
