package com.github.micycle1.openvoronoi4j.internal.discovery;

import com.github.micycle1.openvoronoi4j.geometry.Vec;

/**
 * Contact in normalized coordinates. All owners at one endpoint share a key.
 */
public sealed interface Key permits Key.Point, Wall {
	record Point(Vec position) implements Key {
	}
}
