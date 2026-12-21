package com.github.micycle1.openvoronoi4j.site;

import org.locationtech.jts.geom.*;

import com.github.micycle1.openvoronoi4j.geometry.Projection;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;

/** A finite directed segment from a to b, including both endpoints. */
public record SegmentSite(SiteId id, Vec a, Vec b) implements Site {
	public SegmentSite {
		if (a.equals(b)) {
			throw new IllegalArgumentException("Zero length segment " + id);
		}
	}

	/** Consistent with equality, which includes the identity. */
	@Override
	public int hashCode() {
		return id.hashCode();
	}

	/** A fresh copy of the first endpoint in JTS coordinates. */
	public Coordinate start() {
		return a.coordinate();
	}

	/** A fresh copy of the last endpoint in JTS coordinates. */
	public Coordinate end() {
		return b.coordinate();
	}

	/** Distance between the two endpoints in input units. */
	public double length() {
		return a.distance(b);
	}

	/**
	 * A JTS copy in the input direction. Changes to the copy leave the site
	 * unchanged.
	 */
	public LineSegment asLineSegment() {
		return new LineSegment(start(), end());
	}

	@Override
	public Envelope bounds() {
		return new Envelope(start(), end());
	}

	@Override
	public Projection project(Vec query) {
		return Distances.projection(this, query);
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
