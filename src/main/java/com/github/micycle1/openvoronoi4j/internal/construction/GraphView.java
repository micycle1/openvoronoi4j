package com.github.micycle1.openvoronoi4j.internal.construction;

import java.util.Collection;

import com.github.micycle1.openvoronoi4j.internal.discovery.Key;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;

/**
 * Read access during a conflict walk. Only the graph owner applies the
 * resulting edit.
 */
public interface GraphView {
	Collection<HalfEdge> incident(Key feature);

	Frontier.Piece geometry(Edge edge);

	/** Feature on the left of the half-edge. */
	Key key(HalfEdge edge);
}
