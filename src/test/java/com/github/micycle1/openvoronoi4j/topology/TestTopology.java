package com.github.micycle1.openvoronoi4j.topology;

import java.util.*;

import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.internal.discovery.Key;

/** White-box access to intermediate graphs for insertion tests only. */
public final class TestTopology {
	private final Topology graph;
	public final Set<Edge> edges;
	public final Set<Cell> cells;
	public final Set<Vertex> vertices;

	public TestTopology(Frontier frame) {
		graph = new Topology(frame);
		edges = graph.edges;
		cells = graph.cells;
		vertices = graph.vertices;
	}

	public void insertNext() {
		graph.insertNext();
	}

	public int finish(int limit) {
		return graph.finish(limit);
	}

	public Frontier.Piece geometry(Edge e) {
		return graph.geometry(e);
	}

	public Collection<HalfEdge> incident(Key key) {
		return graph.incident(key);
	}
}
