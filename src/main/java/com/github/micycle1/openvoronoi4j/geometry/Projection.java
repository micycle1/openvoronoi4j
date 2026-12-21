package com.github.micycle1.openvoronoi4j.geometry;

import org.locationtech.jts.geom.Coordinate;

/**
 * Closest position on one input site. For example, projecting (3, 4) onto the
 * segment (0, 0) to (10, 0) gives (3, 0), distance 4, parameter 0.3 and type
 * {@link ContactType#INTERIOR}.
 *
 * @param point     closest XY position
 * @param distance  Euclidean distance from the query in input units
 * @param parameter fraction along the directed segment from 0 to 1, or 0 for a
 *                  point site
 * @param type      location of the contact on the original input
 */
public record Projection(Vec point, double distance, double parameter, ContactType type) {
	/** A fresh JTS copy of the contact position. */
	public Coordinate coordinate() {
		return point.coordinate();
	}
}
