package com.github.micycle1.openvoronoi4j.medialaxis.pruning;

import java.util.List;

import com.github.micycle1.openvoronoi4j.topology.HalfEdge;
import com.github.micycle1.openvoronoi4j.topology.Vertex;

/**
 * Measurements of a candidate path, oriented from its free tip towards the
 * remaining graph. At the first pass the tip is an original leaf. Later it can
 * be a junction whose outward branches have all been removed.
 *
 * @param path                original analytic pieces in traversal order from
 *                            tip to attachment
 * @param length              arc length of this path alone in input units
 * @param minimumRadius       smallest clearance on this path, including
 *                            interior minima
 * @param maximumRadius       largest clearance on this path
 * @param maximumContactAngle largest opening angle between the two contacts of
 *                            any piece, in radians
 * @param accumulatedLength   length plus the longest previously removed path to
 *                            this tip
 * @param erosionThickness    local erosion plus the largest inherited erosion
 *                            at this tip
 */
public record BranchMetrics(List<HalfEdge> path, double length, double minimumRadius, double maximumRadius, double maximumContactAngle,
		double accumulatedLength, double erosionThickness) {
	public BranchMetrics {
		path = List.copyOf(path);
		if (path.isEmpty()) {
			throw new IllegalArgumentException("A pruning candidate needs at least one edge");
		}
	}

	/**
	 * Free end of this path, which can have positive clearance after earlier
	 * removals.
	 */
	public Vertex tip() {
		return path.get(0).source().orElseThrow();
	}

	/** End that remains attached to the graph if this path is removed. */
	public Vertex attachment() {
		return path.get(path.size() - 1).target().orElseThrow();
	}

	/** Radius at the free end, usually zero on the original axis. */
	public double tipRadius() {
		return tip().clearance();
	}

	/** Radius at the end towards the remaining graph. */
	public double attachmentRadius() {
		return attachment().clearance();
	}

	/**
	 * Arc length plus tip radius minus attachment radius, excluding inherited
	 * erosion.
	 */
	public double localErosionThickness() {
		return Math.max(0, length + (tipRadius() - attachmentRadius()));
	}

	/**
	 * Accumulated length divided by this path's maximum radius, or infinity for
	 * zero radius.
	 */
	public double relativeLength() {
		return maximumRadius > 0 ? accumulatedLength / maximumRadius : Double.POSITIVE_INFINITY;
	}

	/**
	 * Accumulated erosion divided by the attachment radius, or infinity for zero
	 * radius.
	 */
	public double relativeErosionThickness() {
		double radius = attachmentRadius();
		return radius > 0 ? erosionThickness / radius : Double.POSITIVE_INFINITY;
	}
}
