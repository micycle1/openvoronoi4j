package com.github.micycle1.openvoronoi4j.site;

import com.github.micycle1.openvoronoi4j.VoronoiDiagram;

/**
 * Identifies one input point or segment. Keep the ID returned by the builder to
 * find its cells with {@link VoronoiDiagram#cellsOf(SiteId)}.
 *
 * <p>
 * The ID works in later builds from the same builder and in clipped copies of
 * the diagram. Adding the same coordinates to a different builder gives a
 * different ID.
 */
public final class SiteId {
	private final int order;
	final Object tag;

	/**
	 * Creates a standalone identity for an untagged site. Diagram lookups use
	 * identity, even for equal indices.
	 */
	public SiteId(int order) {
		this(order, null);
	}

	/**
	 * Creates a standalone identity with a grouping key. Use builder-assigned IDs
	 * for diagram lookups.
	 */
	public SiteId(int order, Object tag) {
		if (order < 0) {
			throw new IllegalArgumentException("Negative site index");
		}
		this.order = order;
		this.tag = tag;
	}

	/** Zero-based insertion index in the builder that issued this ID. */
	public int index() {
		return order;
	}

	@Override
	public String toString() {
		return "site-" + order;
	}
}
