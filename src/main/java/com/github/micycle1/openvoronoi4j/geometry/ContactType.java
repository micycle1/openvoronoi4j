package com.github.micycle1.openvoronoi4j.geometry;

/** Which part of an input site realizes the shortest distance to a query. */
public enum ContactType {
	/** An explicit point site. */
	POINT,
	/**
	 * First endpoint of a directed segment, including a perpendicular hit at the
	 * start.
	 */
	START,
	/** Strictly between the endpoints. */
	INTERIOR,
	/**
	 * Last endpoint of a directed segment, including a perpendicular hit at the
	 * end.
	 */
	END
}
