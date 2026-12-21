package com.github.micycle1.openvoronoi4j.polygon;

import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.site.SiteId;

/**
 * Links a directed diagram segment to the original JTS coordinates. For
 * example, ring 1 and segment 3 identify the fourth segment of the first hole.
 * Its original endpoints are coordinates 3 and 4.
 *
 * @param siteId       ID for {@link VoronoiDiagram#site(SiteId)}
 * @param polygonIndex zero-based input component, including empty components in
 *                     the numbering
 * @param ringIndex    zero for the shell, one plus the zero-based hole index
 *                     otherwise
 * @param segmentIndex zero-based position in the original coordinate sequence
 * @param reversed     true if the diagram runs from coordinate i + 1 to i
 * @param startCorner  interior angle at the start of the directed diagram
 *                     segment
 */
public record BoundarySegment(SiteId siteId, int polygonIndex, int ringIndex, int segmentIndex, boolean reversed, Corner startCorner) {
	/** Interior angle measured on the polygon side, including at hole vertices. */
	public enum Corner {
		/** Less than 180 degrees. */
		CONVEX,
		/** Exactly 180 degrees. */
		STRAIGHT,
		/** Greater than 180 degrees. */
		REFLEX
	}

	/** True if the source segment belongs to a hole. */
	public boolean isHole() {
		return ringIndex > 0;
	}
}
