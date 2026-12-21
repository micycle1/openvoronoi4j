package com.github.micycle1.openvoronoi4j;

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
