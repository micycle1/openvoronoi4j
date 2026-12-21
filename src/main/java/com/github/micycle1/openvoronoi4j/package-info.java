/**
 * Computes Voronoi diagrams of points and finite line segments in the plane. A
 * diagram tells you which input is closest at any position and where the
 * closest input changes.
 *
 * <h2>Where to start</h2>
 * <ul>
 * <li>{@link VoronoiBuilder} shows how to add points, segments and JTS
 * geometries, including how to split segments at a junction.</li>
 * <li>{@link VoronoiDiagram} shows how to find the closest sites, locate a
 * point on a boundary and draw the bisectors.</li>
 * <li>{@link com.github.micycle1.openvoronoi4j.topology.Cell} explains why one
 * segment produces several regions. Use
 * {@link com.github.micycle1.openvoronoi4j.topology.Cell#toPolygon(org.locationtech.jts.geom.GeometryFactory, double)}
 * to export a bounded region as a JTS polygon.</li>
 * <li>{@link com.github.micycle1.openvoronoi4j.medialaxis.MedialAxis} shows how
 * to find a largest inscribed disk, trace analytic branches and export the
 * regions between them.</li>
 * </ul>
 *
 * <h2>Choosing a boundary representation</h2> Use
 * {@link VoronoiDiagram#bisectors()} to draw each dividing line or parabola
 * once. To trace the outline of a particular cell, follow its
 * {@link com.github.micycle1.openvoronoi4j.topology.Cell#halfEdges()}. Each
 * {@link com.github.micycle1.openvoronoi4j.topology.HalfEdge} gives a direction
 * of travel along an {@link com.github.micycle1.openvoronoi4j.topology.Edge}.
 * Its {@link com.github.micycle1.openvoronoi4j.geometry.Curve} describes the
 * shape to evaluate or sample.
 *
 * <p>
 * For polygon interiors, holes and source ring indices, start with
 * {@link com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram}. Classes
 * under {@code internal} may change independently.
 */
package com.github.micycle1.openvoronoi4j;
