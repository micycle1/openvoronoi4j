package com.github.micycle1.openvoronoi4j.topology;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.internal.discovery.DiscoveryFailure;
import com.github.micycle1.openvoronoi4j.internal.discovery.Key;
import com.github.micycle1.openvoronoi4j.geometry.Vec;

/**
 * One direction of an edge, with its incident cell on the left when present.
 */
public final class HalfEdge {
	private final Edge edge;
	private final Vertex source;
	private HalfEdge next, previous;
	private Cell cell;
	// Owned by Topology during construction, null once published.
	Frontier.Label label;
	Key key;

	HalfEdge(Edge edge, Vertex source) {
		this.edge = edge;
		this.source = source;
		if (source != null) {
			source.add(this);
		}
	}

	void link(HalfEdge successor) {
		if (next != null || successor.previous != null) {
			throw new DiscoveryFailure("Duplicate successor");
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

	/** Cell across this edge, empty when crossing out of the clipping rectangle. */
	public Optional<Cell> oppositeCell() {
		return twin().cell();
	}

	/** True when this traversal follows increasing curve parameter. */
	public boolean isForward() {
		return this == edge.forward();
	}

	/** Unit direction of departure, empty if the source lies at infinity. */
	public Optional<Vec> tangentAtStart() {
		return source().map(v -> tangent(isForward() ? edge.curve().min() : edge.curve().max()));
	}

	/** Unit direction of arrival, empty if the target lies at infinity. */
	public Optional<Vec> tangentAtEnd() {
		return target().map(v -> tangent(isForward() ? edge.curve().max() : edge.curve().min()));
	}

	private Vec tangent(double parameter) {
		Vec t = unit(edge.curve().tangent(parameter));
		return isForward() ? t : mul(t, -1);
	}

	/** Opposite traversal of the same edge. */
	public HalfEdge twin() {
		return edge.forward() == this ? edge.reverse() : edge.forward();
	}
}
