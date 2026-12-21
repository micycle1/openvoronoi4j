package com.github.micycle1.openvoronoi4j.medialaxis;

import java.util.*;

import org.locationtech.jts.geom.*;

import com.github.micycle1.openvoronoi4j.internal.geometry.PathSampler;
import com.github.micycle1.openvoronoi4j.medialaxis.pruning.Pruning;
import com.github.micycle1.openvoronoi4j.medialaxis.pruning.PruningMode;
import com.github.micycle1.openvoronoi4j.medialaxis.pruning.PruningStrategy;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.Vertex;

/**
 * Medial axis of a polygon or multipolygon. The initial graph includes the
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
 * <p>
 * Use {@link #edges()} to inspect individual bisectors, {@link #branches()} for
 * continuous paths through degree-two vertices and {@link #regions()} to fill
 * the areas between paths. A rectangle with unequal sides has five branches and
 * four regions. A square has four branches and one central junction of degree
 * four.
 */
public final class MedialAxis {
	private final PolygonDiagram polygon;
	private final List<Edge> edges;
	private final List<MedialNode> nodes;
	private final List<MedialBranch> branches;
	private final List<MedialComponent> components;
	private final List<MedialRegion> regions;

	/**
	 * Equivalent to {@link PolygonDiagram#medialAxis()}. Empty input gives an empty
	 * graph.
	 */
	public static MedialAxis of(PolygonDiagram polygon) {
		return new MedialAxis(polygon, polygon.interiorBisectors(), List.of());
	}

	private MedialAxis(PolygonDiagram polygon, List<Edge> edges, List<Vertex> peaks) {
		this.polygon = polygon;
		this.edges = edges;
		var graph = new MedialAxisBuilder(edges, peaks);
		nodes = List.copyOf(graph.nodes);
		branches = List.copyOf(graph.branches);
		components = List.copyOf(graph.components);
		regions = MedialRegion.extract(polygon, edges);
	}

	/**
	 * Simplifies the current axis hierarchically. For example,
	 * {@code axis.prune(Pruning.erosionThickness(0.5))} removes tips with less than
	 * half a unit of accumulated erosion.
	 *
	 * @see Pruning
	 * @see #prune(PruningStrategy, PruningMode)
	 */
	public MedialAxis prune(PruningStrategy strategy) {
		return prune(strategy, PruningMode.HIERARCHICAL);
	}

	/**
	 * Removes eligible terminal paths and rebuilds branches and regions from the
	 * surviving analytic edges. This axis and its diagram stay unchanged. The same
	 * instance may be returned if nothing was removed.
	 *
	 * <p>
	 * Cycles and paths connecting them are protected. One largest disk per
	 * component is protected, even when its centre lies inside a branch. In that
	 * case the two sides can be considered separately. A tree may shrink to a
	 * single isolated node. It still has a largest disk and coverage but
	 * contributes no line to the exported geometry.
	 *
	 * <p>
	 * Each call begins with the current graph and fresh metrics. Compare thresholds
	 * by pruning the same original axis each time.
	 *
	 * @param strategy predicate returning true to remove a terminal path
	 * @param mode     whether to continue into newly exposed paths
	 */
	public MedialAxis prune(PruningStrategy strategy, PruningMode mode) {
		var retained = new AxisPruner(strategy, mode).retain(this);
		return retained.size() == edges.size() ? this : new MedialAxis(polygon, retained, components.stream().map(MedialComponent::peak).toList());
	}

	/**
	 * Retained interior bisectors, each once. Excludes input segments and feature
	 * transitions.
	 */
	public List<Edge> edges() {
		return edges;
	}

	/** Branch endpoints, isolated disk centres and one anchor per pure cycle. */
	public List<MedialNode> nodes() {
		return nodes;
	}

	/** Maximal paths partitioning the original edges. */
	public List<MedialBranch> branches() {
		return branches;
	}

	/**
	 * Connected parts of the graph. Holes give rise to cycles within a component.
	 */
	public List<MedialComponent> components() {
		return components;
	}

	/**
	 * Tiles separated by retained branches. Pruning merges the regions on either
	 * side of a discarded branch.
	 */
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
	 * A largest disk over all components, empty for an empty polygon. Ties favour
	 * the first component. Pruning preserves its chosen centre.
	 */
	public Optional<InscribedDisk> largestDisk() {
		return components.stream().max(Comparator.comparingDouble(c -> c.peak().clearance())).map(MedialComponent::largestDisk);
	}

	/**
	 * One line string per branch in branch order. Curved pieces are sampled with a
	 * positive finite chord error tolerance in input units.
	 */
	public MultiLineString toGeometry(GeometryFactory factory, double tolerance) {
		PathSampler.validate(tolerance);
		return factory.createMultiLineString(branches.stream().map(b -> b.toLineString(factory, tolerance)).toArray(LineString[]::new));
	}

	/**
	 * One JTS polygon per region in region order. Pruned edges no longer separate
	 * tiles. Even fully collapsed trees retain the original polygon area in the
	 * coverage. Adjacent polygons use identical samples along shared edges. Supply
	 * the same positive finite tolerance to
	 * {@link #toGeometry(GeometryFactory, double)} to align the linework with the
	 * tiles.
	 */
	public List<Polygon> toCoverage(GeometryFactory factory, double tolerance) {
		PathSampler.validate(tolerance);
		return regions.stream().map(r -> r.toPolygon(factory, tolerance)).toList();
	}
}
