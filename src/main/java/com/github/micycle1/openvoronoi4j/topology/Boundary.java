package com.github.micycle1.openvoronoi4j.topology;

import java.util.List;

/**
 * One continuous walk around a cell with the cell on the left.
 * For three collinear points, the middle cell is an infinite strip. Its
 * two boundary lines form two separate open walks. After clipping to
 * a rectangle each visible cell has a closed walk.
 *
 * @see Cell#boundaries()
 */
public final class Boundary {
	private final List<HalfEdge> path;

	Boundary(List<HalfEdge> path) {
		this.path = List.copyOf(path);
	}

	/** Edges in traversal order. A cycle lists its first edge only once. */
	public List<HalfEdge> halfEdges() {
		return path;
	}

	/** True if following the last edge leads back to the first. */
	public boolean isClosed() {
		return path.get(path.size() - 1).next().orElse(null) == path.get(0);
	}

	/** True when every edge has two finite endpoints. */
	public boolean isBounded() {
		return path.stream().allMatch(h -> h.edge().isBounded());
	}
}
