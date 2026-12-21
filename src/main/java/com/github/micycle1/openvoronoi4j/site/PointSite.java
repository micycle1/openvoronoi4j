package com.github.micycle1.openvoronoi4j.site;

import org.locationtech.jts.geom.*;

import com.github.micycle1.openvoronoi4j.geometry.ContactType;
import com.github.micycle1.openvoronoi4j.geometry.Projection;
import com.github.micycle1.openvoronoi4j.geometry.Vec;

/**
 * A point added to the diagram. Segment endpoints are represented by
 * {@link Feature.Point}.
 */
public record PointSite(SiteId id, Vec point) implements Site {
	public Coordinate position() {
		return point.coordinate();
	}

	@Override
	public Projection project(Vec query) {
		return new Projection(point, point.distance(query), 0, ContactType.POINT);
	}

	@Override
	public Vec closest(Vec p) {
		return point;
	}

	@Override
	public Envelope bounds() {
		return new Envelope(position());
	}
}
