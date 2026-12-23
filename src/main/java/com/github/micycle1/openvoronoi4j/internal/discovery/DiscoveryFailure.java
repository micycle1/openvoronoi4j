package com.github.micycle1.openvoronoi4j.internal.discovery;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;

/**
 * The selected candidates did not produce a closed, complete diagram.
 * Only this failure can justify trying the all-pairs candidate graph.
 */
public final class DiscoveryFailure extends VoronoiConstructionException {
	private static final long serialVersionUID = 1L;

	public DiscoveryFailure(String message) {
		super(message);
	}
}
