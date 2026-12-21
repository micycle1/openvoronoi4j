package com.github.micycle1.openvoronoi4j;

import java.util.*;

/** One direction of an edge, with its incident cell on the left when present. */
public final class HalfEdge {
	private final Edge edge;
	private final Vertex source;
	private HalfEdge next, previous;
	private Cell cell;

	HalfEdge(Edge edge, Vertex source) {
		this.edge = edge;
		this.source = source;
		if (source != null) {
			source.add(this);
		}
	}

	void link(HalfEdge successor) {
		if (next != null || successor.previous != null) {
			throw new VoronoiConstructionException("Duplicate successor");
		}
		next = successor;
		successor.previous = this;
	}

	void unlinkNext() {
		if (next != null) {
			next.previous = null;
		}
		next = null;
	}

	void assign(Cell owner) {
		cell = owner;
	}

	/** Underlying undirected edge. */
	public Edge edge() {
		return edge;
	}

	/** Starting vertex, absent at infinity. */
	public Optional<Vertex> source() {
		return Optional.ofNullable(source);
	}

	/** Ending vertex, absent at infinity. */
	public Optional<Vertex> target() {
		return twin().source();
	}

	/** Left cell, absent on the exterior of a clip boundary. */
	public Optional<Cell> cell() {
		return Optional.ofNullable(cell);
	}

	/** Successor along the boundary, absent at infinity. */
	public Optional<HalfEdge> next() {
		return Optional.ofNullable(next);
	}

	/** Predecessor along the boundary, absent at infinity. */
	public Optional<HalfEdge> previous() {
		return Optional.ofNullable(previous);
	}

	/** Opposite traversal of the same edge. */
	public HalfEdge twin() {
		return edge.forward() == this ? edge.reverse() : edge.forward();
	}
}
