package com.github.micycle1.openvoronoi4j.internal.construction;

import java.util.Collection;
import com.github.micycle1.openvoronoi4j.Edge;
import com.github.micycle1.openvoronoi4j.HalfEdge;
import com.github.micycle1.openvoronoi4j.internal.discovery.Key;

/**
 * Read access during a conflict walk. Only the graph owner applies the
 * resulting edit.
 */
public interface GraphView {
	Collection<HalfEdge> incident(Key feature);

	Frontier.Piece geometry(Edge edge);
}
