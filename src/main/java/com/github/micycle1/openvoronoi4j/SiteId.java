package com.github.micycle1.openvoronoi4j;

/** Identity belongs to a builder and its snapshots. */
public final class SiteId {
	final int order;

	SiteId(int order) {
		this.order = order;
	}

	@Override
	public String toString() {
		return "site-" + order;
	}
}
