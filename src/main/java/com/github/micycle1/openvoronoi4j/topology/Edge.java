package com.github.micycle1.openvoronoi4j.topology;

import java.util.*;

import com.github.micycle1.openvoronoi4j.clearance.ClearanceProfile;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.site.Feature;

/**
 * One analytic edge shared by two opposite half-edges. A clip boundary has only
 * one incident cell.
 */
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
	// Owned by Topology during construction, null once published.
	Frontier.Piece piece;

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

	/** Vertex at the lower parameter bound, empty at negative infinity. */
	public Optional<Vertex> start() {
		return forward.source();
	}

	/** Vertex at the upper parameter bound, empty at positive infinity. */
	public Optional<Vertex> end() {
		return forward.target();
	}

	/** Cell to the left when walking in increasing parameter order. */
	public Optional<Cell> leftCell() {
		return forward.cell();
	}

	/** Cell to the right, absent along the clip boundary. */
	public Optional<Cell> rightCell() {
		return reverse.cell();
	}

	/** True for boundaries between competing features. */
	public boolean isBisector() {
		return role == Role.BISECTOR;
	}

	/** True when the edge has two finite endpoints. */
	public boolean isBounded() {
		return !isUnbounded();
	}

	/** Arc length in input units, or positive infinity for a ray or line. */
	public double length() {
		return curve.length();
	}

	/**
	 * Evaluates the edge at a curve parameter. At finite bounds this returns the
	 * shared vertex position so adjacent edges meet exactly.
	 * 
	 * @throws IllegalArgumentException if the parameter is nonfinite or outside the
	 *                                  edge
	 */
	public Vec pointAt(double parameter) {
		checkParameter(parameter);
		if (parameter == curve.min()) {
			return start().orElseThrow().point();
		}
		if (parameter == curve.max()) {
			return end().orElseThrow().point();
		}
		return curve.at(parameter);
	}

	/**
	 * Closest positions on the incident features at a curve parameter. At a vertex
	 * this includes all its contacts, even those on other edges.
	 */
	public List<Vec> contacts(double parameter) {
		Vec point = pointAt(parameter);
		if (parameter == curve.min()) {
			return start().orElseThrow().contacts();
		}
		if (parameter == curve.max()) {
			return end().orElseThrow().contacts();
		}
		if (role == Role.FEATURE_TRANSITION) {
			Feature endpoint = firstFeature() instanceof Feature.Point ? firstFeature() : secondFeature().orElseThrow();
			return List.of(endpoint.contact(point));
		}
		return cells().stream().map(c -> c.feature().contact(point)).distinct().toList();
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

	/**
	 * Distance to the nearest site at a finite parameter in the curve interval.
	 * Rejects other values.
	 */
	public double clearance(double parameter) {
		return clearance().at(parameter);
	}

	private void checkParameter(double parameter) {
		if (!Double.isFinite(parameter) || parameter < curve.min() || parameter > curve.max()) {
			throw new IllegalArgumentException("Outside the curve interval");
		}
	}
}
