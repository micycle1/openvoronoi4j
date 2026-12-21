package com.github.micycle1.openvoronoi4j.internal.discovery;

import java.util.*;
import com.github.micycle1.openvoronoi4j.ConstructionStrategy;
import com.github.micycle1.openvoronoi4j.Vec;

/**
 * Symmetric candidate adjacency in normalized coordinates. Include every pair
 * sharing an envelope edge, including endpoint transitions. Extra pairs are
 * filtered by Frontier. Encounter order must be deterministic. The reference
 * graph may include self.
 */
public interface CandidateGraph {
	Collection<Key> of(Key feature);

	/** Features whose distance functions can cut the equality locus of a and b. */
	record Competitors(Collection<Vec> points, Collection<Wall> walls) {
	}

	Competitors competitors(Key a, Key b);

	static CandidateGraph discover(ConstructionStrategy strategy, Collection<Vec> points, List<Wall> walls) {
		return switch (strategy) {
			case INCREMENTAL -> new PointCandidates(List.copyOf(points));
			case EXHAUSTIVE -> new ExhaustiveCandidates(points, walls);
		};
	}
}
