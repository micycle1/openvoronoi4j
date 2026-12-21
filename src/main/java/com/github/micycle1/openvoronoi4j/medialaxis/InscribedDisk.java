package com.github.micycle1.openvoronoi4j.medialaxis;

import java.util.List;
import java.util.Objects;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.topology.Vertex;

/**
 * A disk centred on the medial axis. A shared boundary vertex counts as one
 * contact even when several input segments meet there. A leaf at a convex
 * corner represents the limiting disk of radius zero.
 *
 * @param center   position in input coordinates
 * @param radius   distance to the polygon boundary in input units
 * @param contacts distinct closest positions on the boundary
 */
public record InscribedDisk(Vec center, double radius, List<Vec> contacts) {
	public InscribedDisk {
		Objects.requireNonNull(center);
		if (!(radius >= 0 && Double.isFinite(radius))) {
			throw new IllegalArgumentException("Expected a finite nonnegative radius");
		}
		contacts = List.copyOf(contacts);
	}

	static InscribedDisk at(Vertex vertex) {
		return new InscribedDisk(vertex.point(), vertex.clearance(), vertex.contacts());
	}
}
