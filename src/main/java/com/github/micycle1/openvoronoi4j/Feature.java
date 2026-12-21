package com.github.micycle1.openvoronoi4j;

import java.util.List;

/**
 * Identifies the part of an input that is closest within a cell.
 * For a segment AB, a query can be closest to A, to B or to a point
 * strictly between them. These three cases give two {@link Point}
 * features and one {@link Segment} feature.
 *
 * <p>If another segment BC starts at B, both segments own the point
 * feature at B. Use {@link #owners()} to recover both inputs.
 */
public sealed interface Feature permits Feature.Point, Feature.Segment {
	/** Sites that share this feature. */
	List<Site> owners();

	/** An explicit point, a segment endpoint or both. */
	record Point(Vec position, List<Site> owners) implements Feature {
		public Point {
			owners = List.copyOf(owners);
		}
	}

	/** Interior of one directed segment. */
	record Segment(SegmentSite site) implements Feature {
		@Override
		public List<Site> owners() {
			return List.of(site);
		}
	}
}
