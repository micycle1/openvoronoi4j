package com.github.micycle1.openvoronoi4j.internal.geometry;

import java.util.List;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.CoordinateList;

import com.github.micycle1.openvoronoi4j.topology.HalfEdge;

/**
 * Samples a finite directed walk with identical coordinates on either side of a
 * shared edge.
 */
public final class PathSampler {
	private PathSampler() {
	}

	public static void validate(double tolerance) {
		if (!(tolerance > 0 && Double.isFinite(tolerance))) {
			throw new IllegalArgumentException("Expected a positive finite chord tolerance");
		}
	}

	public static Coordinate[] coordinates(List<HalfEdge> path, double tolerance) {
		validate(tolerance);
		var result = new CoordinateList();
		for (HalfEdge h : path) {
			result.add(h.source().orElseThrow().position(), false);
			// Sample in canonical order even for the opposite traversal. Only
			// interior samples come from the curve, junctions use shared vertices.
			var points = h.edge().curve().sample(tolerance);
			for (int i = 1; i < points.size() - 1; i++) {
				result.add(points.get(h.isForward() ? i : points.size() - 1 - i).coordinate(), false);
			}
		}
		result.add(path.get(path.size() - 1).target().orElseThrow().position(), false);
		return result.toCoordinateArray();
	}
}
