package com.github.micycle1.openvoronoi4j;

import java.util.Optional;
import org.locationtech.jts.geom.*;

/**
 * A point or segment supplied to the builder. For example, a polyline
 * through three distinct vertices A, B and C gives two segment sites,
 * AB and BC. The shared vertex B becomes a {@link Feature.Point}
 * owned by both segments.
 *
 * <p>Use {@link #closest(Vec)} to project a query onto this particular
 * site. To search all sites, use {@link VoronoiDiagram#nearestSite(double, double)}.
 */
public sealed interface Site permits PointSite, SegmentSite {
	SiteId id();

	/**
	 * The tag given when the site was added, if any. Tags group sites, for example
	 * all segments of one polygon; see {@link VoronoiDiagram#cellsTagged(Object)}.
	 */
	default Optional<Object> tag() {
		return Optional.ofNullable(id().tag);
	}

	Vec closest(Vec p);

	Envelope bounds();

	default double distance(Vec p) {
		return p.distance(closest(p));
	}

	default double distanceSquared(double x, double y) {
		double d = distance(new Vec(x, y));
		return d * d;
	}
}
