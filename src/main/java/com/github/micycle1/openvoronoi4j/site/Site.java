package com.github.micycle1.openvoronoi4j.site;

import java.util.Optional;

import org.locationtech.jts.geom.*;

import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.geometry.Projection;
import com.github.micycle1.openvoronoi4j.geometry.Vec;

/**
 * A point or segment supplied to the builder. For example, a polyline through
 * three distinct vertices A, B and C gives two segment sites, AB and BC. The
 * shared vertex B becomes a {@link Feature.Point} owned by both segments.
 *
 * <p>
 * Use {@link #closest(Vec)} to project a query onto this particular site. To
 * search all sites, use {@link VoronoiDiagram#nearestSite(double, double)}.
 */
public sealed interface Site permits PointSite, SegmentSite {
	/** Key for finding this site and its cells in the diagram. */
	SiteId id();

	/**
	 * The tag given when the site was added, if any. Tags group sites, for example
	 * all segments of one polygon; see {@link VoronoiDiagram#cellsTagged(Object)}.
	 */
	default Optional<Object> tag() {
		return Optional.ofNullable(id().tag);
	}

	/** Closest position on this site to the supplied point. */
	Vec closest(Vec p);

	/** Finds the contact, distance and position along this particular site. */
	Projection project(Vec query);

	/** Projects the XY coordinates of a JTS point, ignoring Z and M. */
	default Projection project(Coordinate query) {
		return project(new Vec(query));
	}

	/** Projects (x, y) onto this site, clamping to the endpoints of a segment. */
	default Projection project(double x, double y) {
		return project(new Vec(x, y));
	}

	/**
	 * Smallest axis-aligned rectangle containing the site, returned as a fresh JTS
	 * envelope.
	 */
	Envelope bounds();

	/** Euclidean distance to the closest position on this site. */
	default double distance(Vec p) {
		return p.distance(closest(p));
	}

	/** Squared distance to this site, in squared input units. */
	default double distanceSquared(double x, double y) {
		double d = distance(new Vec(x, y));
		return d * d;
	}
}
