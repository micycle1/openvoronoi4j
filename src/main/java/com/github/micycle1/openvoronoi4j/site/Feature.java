package com.github.micycle1.openvoronoi4j.site;

import java.util.List;

import com.github.micycle1.openvoronoi4j.geometry.Vec;

/**
 * Identifies the part of an input that is closest within a cell. For a segment
 * AB, a query can be closest to A, to B or to a point strictly between them.
 * These three cases give two {@link Point} features and one {@link Segment}
 * feature.
 *
 * <p>
 * If another segment BC starts at B, both segments own the point feature at B.
 * Use {@link #owners()} to recover both inputs.
 */
public sealed interface Feature permits Feature.Point, Feature.Segment {
	/**
	 * Closest point on this feature for a query in its cell or on the boundary. A
	 * point feature always returns its own position, including shared endpoints.
	 */
	default Vec contact(Vec query) {
		return this instanceof Point p ? p.position() : ((Segment) this).site().closest(query);
	}

	/** Sites that share this feature. */
	List<Site> owners();

	/** An explicit point, a segment endpoint or both. */
	record Point(Vec position, List<Site> owners) implements Feature {
		public Point {
			owners = List.copyOf(owners);
		}

		/** Distinct point features have distinct positions, so skip the owners. */
		@Override
		public int hashCode() {
			return position.hashCode();
		}
	}

	/** Interior of one directed segment. */
	record Segment(SegmentSite site) implements Feature {
		@Override
		public List<Site> owners() {
			return List.of(site);
		}

		@Override
		public int hashCode() {
			return site.hashCode();
		}
	}
}
