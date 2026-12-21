package com.github.micycle1.openvoronoi4j;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import org.locationtech.jts.geom.*;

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
		Vec u = unit(sub(b, a));
		double t = dot(sub(p, a), u);
		if (t <= 0) {
			return a;
		}
		if (t >= length()) {
			return b;
		}
		return add(a, mul(u, t));
	}
}
