package com.github.micycle1.openvoronoi4j;

/** Failure to construct or validate a diagram. */
public class VoronoiConstructionException extends RuntimeException {
	public VoronoiConstructionException(String message, Throwable cause) {
		super(message, cause);
	}

	public VoronoiConstructionException(String message) {
		super(message);
	}
}
