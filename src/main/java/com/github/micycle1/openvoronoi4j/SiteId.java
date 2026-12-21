package com.github.micycle1.openvoronoi4j;

/**
 * Identifies one input point or segment. Keep the ID returned by the
 * builder to find its cells with {@link VoronoiDiagram#cellsOf(SiteId)}.
 *
 * <p>The ID works in later builds from the same builder and in clipped
 * copies of the diagram. Adding the same coordinates to a different
 * builder gives a different ID.
 */
public final class SiteId {
	final int order;
	final Object tag;

	SiteId(int order) {
		this(order, null);
	}

	SiteId(int order, Object tag) {
		this.order = order;
		this.tag = tag;
	}

	@Override
	public String toString() {
		return "site-" + order;
	}
}
