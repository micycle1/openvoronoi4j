package com.github.micycle1.openvoronoi4j;

import java.util.*;

/** One analytic edge shared by two opposite half-edges. A clip boundary has only one incident cell. */
public final class Edge {
	/** Geometric purpose of an edge in the subdivision. */
	public enum Role {
		/** Equal-distance boundary between competing features. */
		BISECTOR,
		/** Boundary between a segment interior and its endpoint region. */
		FEATURE_TRANSITION,
		/** Input segment separating its left and right cells. */
		GENERATOR,
		/** Portion of the clipping rectangle. */
		CLIP_BOUNDARY
	}

	private final Curve curve;
	private final Role role;
	private final HalfEdge forward, reverse;

	Edge(Curve curve, Role role, Vertex a, Vertex b) {
		this.curve = curve;
		this.role = role;
		forward = new HalfEdge(this, a);
		reverse = new HalfEdge(this, b);
	}

	/** Analytic geometry with its parameter interval. */
	public Curve curve() {
		return curve;
	}

	/** The purpose of this boundary. */
	public Role role() {
		return role;
	}

	/** Traversal in increasing curve parameter order. */
	public HalfEdge forward() {
		return forward;
	}

	/** Traversal in decreasing curve parameter order. */
	public HalfEdge reverse() {
		return reverse;
	}

	/** True for a ray or infinite line. */
	public boolean isUnbounded() {
		return curve.isUnbounded();
	}

	/** Incident cells in forward then reverse order, omitting the exterior. */
	public List<Cell> cells() {
		return java.util.stream.Stream.of(forward, reverse).flatMap(h -> h.cell().stream()).toList();
	}

	/** Feature of the forward cell. */
	public Feature firstFeature() {
		return forward.cell().orElseThrow().feature();
	}

	/** Feature of the reverse cell, empty along the clip boundary. */
	public Optional<Feature> secondFeature() {
		return reverse.cell().map(Cell::feature);
	}

	/** Distance profile over the curve interval. */
	public ClearanceProfile clearance() {
		return new ClearanceProfile(this);
	}

	/** Distance to the nearest site at a finite parameter in the curve interval. Rejects other values. */
	public double clearance(double parameter) {
		if (!Double.isFinite(parameter) || parameter < curve.min() || parameter > curve.max()) {
			throw new IllegalArgumentException("Outside the curve interval");
		}
		return firstFeature().owners().get(0).distance(curve.at(parameter));
	}
}
