package com.github.micycle1.openvoronoi4j.medialaxis;

import java.util.*;

import org.locationtech.jts.geom.*;

import com.github.micycle1.openvoronoi4j.internal.geometry.PathSampler;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.topology.Edge;

/**
 * Unpruned medial axis of a polygon or multipolygon, including the
 * zero-radius tips at convex corners. Extracts the graph from an existing
 * polygon diagram without rebuilding it or sampling its curves.
 *
 * <pre>{@code
 * var axis = PolygonDiagram.of(polygon).medialAxis();
 * axis.largestDisk().ifPresent(disk -> System.out.println(disk.radius()));
 * var lines = axis.toGeometry(polygon.getFactory(), 0.01);
 * var tiles = axis.toCoverage(polygon.getFactory(), 0.01);
 * }</pre>
 *
 * <p>Use {@link #edges()} to inspect individual bisectors, {@link #branches()}
 * for continuous paths through degree-two vertices and {@link #regions()}
 * to fill the areas between paths. A rectangle with unequal sides has five
 * branches and four regions. A square has four branches and one central
 * junction of degree four.
 */
public final class MedialAxis {
	private final List<Edge> edges;
	private final List<MedialNode> nodes;
	private final List<MedialBranch> branches;
	private final List<MedialComponent> components;
	private final List<MedialRegion> regions;

	/** Equivalent to {@link PolygonDiagram#medialAxis()}. Empty input gives an empty graph. */
	public static MedialAxis of(PolygonDiagram polygon) {
		return new MedialAxis(polygon);
	}

	private MedialAxis(PolygonDiagram polygon) {
		edges = polygon.interiorBisectors();
		var graph = new MedialAxisBuilder(edges);
		nodes = List.copyOf(graph.nodes);
		branches = List.copyOf(graph.branches);
		components = List.copyOf(graph.components);
		regions = MedialRegion.extract(polygon);
	}

	/** Original interior bisectors, each once. Excludes input segments and feature transitions. */
	public List<Edge> edges() {
		return edges;
	}

	/** Branch endpoints. A component with only degree-two vertices has one anchor node. */
	public List<MedialNode> nodes() {
		return nodes;
	}

	/** Maximal paths partitioning the original edges. */
	public List<MedialBranch> branches() {
		return branches;
	}

	/** Connected parts of the graph. Holes give rise to cycles within a component. */
	public List<MedialComponent> components() {
		return components;
	}

	/** Regions bounded by the medial axis and the polygon boundary, without feature transitions. */
	public List<MedialRegion> regions() {
		return regions;
	}

	/** Terminal nodes of degree one. */
	public List<MedialNode> leaves() {
		return nodes.stream().filter(MedialNode::isLeaf).toList();
	}

	/** Nodes where three or more branch ends meet. */
	public List<MedialNode> junctions() {
		return nodes.stream().filter(MedialNode::isJunction).toList();
	}

	/** Sum of analytic branch lengths in input units. */
	public double length() {
		return branches.stream().mapToDouble(MedialBranch::length).sum();
	}

	/**
	 * A largest disk over all components, empty for an empty polygon.
	 * When several centres give the same radius, the first maximizing
	 * vertex in branch traversal order wins.
	 */
	public Optional<InscribedDisk> largestDisk() {
		return largest(branches);
	}

	static Optional<InscribedDisk> largest(List<MedialBranch> branches) {
		return branches.stream().max(Comparator.comparingDouble(MedialBranch::maximumRadius))
				.map(MedialBranch::largestDisk);
	}

	/**
	 * One line string per branch in branch order. Curved pieces are
	 * sampled with a positive finite chord error tolerance in input units.
	 */
	public MultiLineString toGeometry(GeometryFactory factory, double tolerance) {
		PathSampler.validate(tolerance);
		return factory.createMultiLineString(branches.stream().map(b -> b.toLineString(factory, tolerance))
				.toArray(LineString[]::new));
	}

	/**
	 * One JTS polygon per region in region order. Adjacent polygons use
	 * identical samples along shared edges. Supply the same positive finite
	 * tolerance to {@link #toGeometry(GeometryFactory, double)} to align the
	 * linework with the tiles.
	 */
	public List<Polygon> toCoverage(GeometryFactory factory, double tolerance) {
		PathSampler.validate(tolerance);
		return regions.stream().map(r -> r.toPolygon(factory, tolerance)).toList();
	}
}
