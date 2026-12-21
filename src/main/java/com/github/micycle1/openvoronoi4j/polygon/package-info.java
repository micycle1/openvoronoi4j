/**
 * Voronoi diagrams of JTS polygons and multipolygons, including holes.
 * {@link PolygonDiagram} identifies interior cells and bisectors.
 * {@link BoundarySegment} maps each diagram site back to the original
 * ring and coordinate pair.
 * Use {@link PolygonDiagram#medialAxis()} to extract branches or export a
 * coverage with the feature transitions dissolved.
 */
package com.github.micycle1.openvoronoi4j.polygon;
