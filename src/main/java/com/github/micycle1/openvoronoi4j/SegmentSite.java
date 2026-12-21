package com.github.micycle1.openvoronoi4j;

import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;

import org.locationtech.jts.geom.*;

/** A finite directed segment from a to b, including both endpoints. */
public record SegmentSite(SiteId id, Vec a, Vec b) implements Site {
	public SegmentSite {
		if (a.equals(b)) {
			throw new IllegalArgumentException("Zero length segment " + id);
		}
	}

	public Coordinate start() {
		return a.coordinate();
	}

	public Coordinate end() {
		return b.coordinate();
	}

	public double length() {
		return a.distance(b);
	}

	public LineSegment asLineSegment() {
		return new LineSegment(start(), end());
	}

	@Override
	public Envelope bounds() {
		return new Envelope(start(), end());
	}

	@Override
	public Vec closest(Vec p) {
		return Distances.project(this, p).contact();
	}

	@Override
	public double distance(Vec p) {
		return Distances.project(this, p).distance();
	}
}
