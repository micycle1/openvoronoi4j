package com.github.micycle1.openvoronoi4j;

/** Identifies one cell in one diagram. Use {@link SiteId} to track an input across builds. */
public final class CellId {
	private final int number;

	CellId(int number) {
		this.number = number;
	}

	@Override
	public String toString() {
		return "cell-" + number;
	}
}
