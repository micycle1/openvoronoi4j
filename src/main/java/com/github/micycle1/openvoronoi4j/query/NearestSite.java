package com.github.micycle1.openvoronoi4j.query;

import org.locationtech.jts.geom.Coordinate;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.site.Site;

/** An input site, its closest point and the Euclidean distance to the query. */
public record NearestSite(Site site, Vec contact, double distance) {
	/** Copies the nearest position into a mutable JTS coordinate. */
	public Coordinate closestPoint() {
		return contact.coordinate();
	}
}
