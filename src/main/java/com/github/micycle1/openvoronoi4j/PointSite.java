package com.github.micycle1.openvoronoi4j;

import org.locationtech.jts.geom.*;

public record PointSite(SiteId id, Vec point) implements Site {
	public Coordinate position() {
		return point.coordinate();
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
