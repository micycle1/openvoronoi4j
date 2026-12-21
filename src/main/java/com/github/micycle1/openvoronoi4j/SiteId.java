package com.github.micycle1.openvoronoi4j;

/** Identity belongs to a builder and its snapshots. */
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
