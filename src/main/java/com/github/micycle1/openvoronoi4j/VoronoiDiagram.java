package com.github.micycle1.openvoronoi4j;

import java.util.*;

import org.locationtech.jts.geom.*;
import org.locationtech.jts.index.strtree.STRtree;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.query.*;
import com.github.micycle1.openvoronoi4j.internal.validation.Validator;
import com.github.micycle1.openvoronoi4j.medialaxis.MedialAxis;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.query.Location;
import com.github.micycle1.openvoronoi4j.query.NearestSite;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.site.SiteId;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.DiagramConstruction;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.Vertex;
import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;
import com.github.micycle1.openvoronoi4j.validation.ValidationReport;

/**
 * The Voronoi diagram of a set of points and line segments. Each region records
 * which part of an input site is closest. Create a diagram with
 * {@link #builder()}.
 *
 * <h2>Find the nearest site or the region containing a point</h2> Use
 * {@link #nearestSite(double, double)} for the closest input and the point on
 * it that realizes the distance. Use {@link #locate(double, double)} to tell
 * whether the query lies inside a cell, on an edge or at a vertex. For example,
 * a point on the bisector of two sites has two nearest sites and lies on a
 * boundary shared by their cells.
 *
 * <pre>{@code
 * var builder = VoronoiDiagram.builder();
 * builder.addPoint(0, 0);
 * builder.addPoint(4, 0);
 * var diagram = builder.build();
 *
 * double distance = diagram.distance(2, 0); // 2.0
 * int ties = diagram.nearestTies(2, 0).size(); // 2
 * Location location = diagram.locate(2, 0); // EdgeLocation
 * List<Cell> adjacent = location.cells(); // both cells
 * }</pre>
 *
 * <h2>Draw the boundaries</h2> The two points above have one bisector, the
 * infinite line x = 2. Clip the diagram to the area you want to draw before
 * converting its curves to JTS line strings.
 *
 * <pre>{@code
 * var view = diagram.clipTo(new Envelope(-1, 5, -2, 2));
 * var factory = new GeometryFactory();
 * for (Edge edge : view.bisectors()) {
 * 	LineString line = edge.curve().toLineString(factory, 0.01);
 * 	System.out.println(line);
 * }
 * }</pre>
 *
 * <p>
 * Use {@link #edges()} to include the frame and all other cell boundaries. Use
 * {@link #cellsOf(SiteId)} to follow one input through the diagram. A segment
 * can own cells on both sides and at both endpoints.
 */
public final class VoronoiDiagram {
	private final List<Site> sites;
	private final STRtree index;
	private final NearestSiteIndex nearest;
	private final SiteIndex ownership;
	// Built by the first call to locate. Many diagrams never need it.
	private volatile PointLocator locator;
	private final BuildOptions options;
	private final BuildDiagnostics diagnostics;

	/**
	 * Inspect which algorithm completed this build and whether it needed a retry.
	 */
	public BuildDiagnostics diagnostics() {
		return diagnostics;
	}

	/**
	 * Actual strategy after recovery. Empty for empty inputs and clipping existing
	 * curves.
	 */
	public Optional<ConstructionStrategy> constructionStrategy() {
		return diagnostics.strategy();
	}

	/** Number of construction window expansions used by this build. */
	public int windowExpansions() {
		return diagnostics.windowExpansions();
	}

	/** Original failure description if construction retried exhaustively. */
	public Optional<String> fallbackReason() {
		return diagnostics.fallbackReason();
	}

	private final Envelope clip;
	private final List<Edge> edges;
	private final List<Vertex> vertices;
	private final List<Cell> cells;
	private final List<Feature> features;

	/** Creates an empty builder for the entire plane. */
	public static VoronoiBuilder builder() {
		return new VoronoiBuilder();
	}

	VoronoiDiagram(List<Site> sites, STRtree index, Envelope clip, BuildOptions options, List<Edge> source) {
		this.options = options;
		this.clip = clip == null ? null : new Envelope(clip);
		this.sites = sites;
		this.index = index;
		nearest = new NearestSiteIndex(sites, index);
		var result = DiagramConstruction.build(sites, this.clip, options, source);
		edges = result.edges();
		vertices = result.vertices();
		cells = result.cells();
		features = result.features();
		diagnostics = result.diagnostics();
		ownership = new SiteIndex(cells);
		if (options.validation() != ValidationLevel.NONE) {
			validate(options.validation()).throwIfInvalid();
		}
	}

	/**
	 * Insert one segment between two existing point features (including segment
	 * endpoints). Existing site IDs remain valid. The last site of the result is
	 * the new segment. Replays the sites in a fresh incremental build. For multiple
	 * segments, queue them on a builder with ConstructionStrategy.INCREMENTAL and
	 * build once.
	 */
	public VoronoiDiagram withSegment(double ax, double ay, double bx, double by) {
		return withSegment(ax, ay, bx, by, null);
	}

	/** As {@link #withSegment(double, double, double, double)}, with a tag. */
	public VoronoiDiagram withSegment(double ax, double ay, double bx, double by, Object tag) {
		Vec a = new Vec(ax, ay), b = new Vec(bx, by);
		boolean start = false, end = false;
		for (Feature f : features) {
			if (f instanceof Feature.Point p) {
				start |= p.position().equals(a);
				end |= p.position().equals(b);
			}
		}
		if (!start || !end) {
			throw new IllegalArgumentException("Both endpoints must already be point features");
		}
		var builder = toBuilder().options(options.withStrategy(ConstructionStrategy.INCREMENTAL));
		builder.addSegment(ax, ay, bx, by, tag);
		return builder.build();
	}

	/**
	 * Starts a new builder with this diagram's inputs, site IDs, clip and settings.
	 * Add more sites and call {@link VoronoiBuilder#build()} to recompute the
	 * diagram. The original diagram stays unchanged.
	 */
	public VoronoiBuilder toBuilder() {
		return new VoronoiBuilder(sites, clip, options);
	}

	/**
	 * Returns a defensive copy of the clip rectangle, or empty for the whole plane.
	 */
	public Optional<Envelope> clipEnvelope() {
		return Optional.ofNullable(clip).map(Envelope::new);
	}

	/**
	 * Creates a diagram bounded by the supplied rectangle, preserving site IDs.
	 * Replaces any previous clip, so a second call can enlarge the domain.
	 * Nearest-site queries still consider all original sites everywhere.
	 *
	 * <p>
	 * Normally cuts the existing curves. If rounding makes that ambiguous, the
	 * diagram is rebuilt from its sites, and {@link #constructionStrategy()} is then
	 * present.
	 */
	public VoronoiDiagram clipTo(Envelope envelope) {
		VoronoiBuilder.validateClip(envelope);
		return new VoronoiDiagram(sites(), index, envelope, options, clip == null ? edges : null);
	}

	/**
	 * Checks this diagram and returns any issues found. Call
	 * {@link ValidationReport#throwIfInvalid()} to fail on errors.
	 */
	public ValidationReport validate(ValidationLevel level) {
		return new Validator(this, level).run();
	}

	/** Original sites in insertion order, including sites outside the clip. */
	public List<Site> sites() {
		return sites;
	}

	/** Returns true if this diagram includes the input identified by {@code id}. */
	public boolean containsSite(SiteId id) {
		return id != null && id.index() < sites().size() && sites().get(id.index()).id() == id;
	}

	/**
	 * Looks up a site. An unknown identity causes an
	 * {@link IllegalArgumentException}.
	 */
	public Site site(SiteId id) {
		if (!containsSite(id)) {
			throw new IllegalArgumentException("Unknown site");
		}
		return sites().get(id.index());
	}

	/**
	 * Finds the cells belonging to an input point or segment. Save the ID returned
	 * by the builder when adding the site. A segment's result includes both sides
	 * and any endpoint cells, so two connected segments can have a cell in common.
	 *
	 * @return an empty list if the site's regions lie entirely outside the clip
	 * @throws IllegalArgumentException if this diagram does not contain the ID
	 */
	public List<Cell> cellsOf(SiteId id) {
		site(id);
		return ownership.ownedBy(id);
	}

	/**
	 * Visible cells for this feature, including both sides of a segment when
	 * present.
	 */
	public List<Cell> cellsOf(Feature f) {
		return cells.stream().filter(c -> c.feature().equals(f)).toList();
	}

	/**
	 * Cells owned by any site with this tag, each once. An endpoint cell shared by
	 * sites with different tags appears under every one of those tags.
	 */
	public List<Cell> cellsTagged(Object tag) {
		return ownership.tagged(tag);
	}

	/** Cells grouped by tag, in first-seen order. Untagged cells are left out. */
	public Map<Object, List<Cell>> cellsByTag() {
		return ownership.groups();
	}

	/** All cells in the current domain. A site can own zero or more cells. */
	public List<Cell> cells() {
		return cells;
	}

	/** Point and segment features used by the construction. */
	public List<Feature> features() {
		return features;
	}

	/**
	 * All undirected edges once, including generators, transitions and clip
	 * boundaries.
	 */
	public List<Edge> edges() {
		return edges;
	}

	/**
	 * Returns each boundary between competing features once. Use this to draw the
	 * Voronoi skeleton without drawing the input segments, the lines separating a
	 * segment from its own endpoint regions, or the sides of the clipping
	 * rectangle.
	 */
	public List<Edge> bisectors() {
		return edges.stream().filter(e -> e.role() == Edge.Role.BISECTOR).toList();
	}

	/**
	 * Extracts the unpruned medial axis of every area enclosed by input segments.
	 * All sites act as walls, including open lines and isolated points, and neither
	 * side of a line is joined to the other through it. Space that reaches infinity
	 * is left out, so the axis is empty if nothing is enclosed. To get the axis of
	 * the space around an open network, add a frame:
	 *
	 * <pre>{@code
	 * var frame = network.getEnvelopeInternal();
	 * frame.expandBy(10);
	 * var axis = VoronoiDiagram.builder()
	 * 		.addGeometry(network)
	 * 		.addGeometry(network.getFactory().toGeometry(frame))
	 * 		.build()
	 * 		.medialAxis()
	 * 		.prune(Pruning.erosionThickness(1));
	 * }</pre>
	 *
	 * <p>
	 * Holes count as enclosed areas. Use {@link PolygonDiagram#medialAxis()} for
	 * the interior of a polygon with holes. Keep the result for repeated queries.
	 * Each call constructs a new graph.
	 *
	 * @throws IllegalArgumentException if this diagram is clipped
	 */
	public MedialAxis medialAxis() {
		return MedialAxis.of(this);
	}

	/** Finite vertices, including vertices on the clip boundary. */
	public List<Vertex> vertices() {
		return vertices;
	}

	/**
	 * Finds the closest input sites in increasing order of distance. A segment
	 * counts once, even when the closest point is an endpoint. Ties are resolved in
	 * insertion order. If a tie straddles the cutoff, the result still contains at
	 * most {@code k} sites.
	 *
	 * @return up to {@code k} matches, or an empty list for zero or no sites
	 * @throws IllegalArgumentException if {@code k} is negative
	 * @see #nearestTies(double, double)
	 */
	public List<NearestSite> nearestSites(double x, double y, int k) {
		return nearest.find(new Vec(x, y), k, false);
	}

	/**
	 * All sites tied for the shortest distance in insertion order, or an empty list
	 * for empty input.
	 */
	public List<NearestSite> nearestTies(double x, double y) {
		return nearest.find(new Vec(x, y), 1, true);
	}

	/**
	 * Finds the closest input site, even if the query lies outside the clip. If
	 * several sites are equally close, the first one added wins. Use
	 * {@link #nearestTies(double, double)} to get them all.
	 *
	 * @return the site, the closest point on it and the distance to that point
	 * @throws NoSuchElementException if the diagram has no sites
	 */
	public NearestSite nearestSite(double x, double y) {
		return nearestSites(x, y, 1).stream().findFirst().orElseThrow(() -> new NoSuchElementException("Empty diagram"));
	}

	/** Distance to the nearest input site, or positive infinity for empty input. */
	public double distance(double x, double y) {
		return sites().isEmpty() ? Double.POSITIVE_INFINITY : nearestSite(x, y).distance();
	}

	/**
	 * Finds the cell, edge or vertex containing (x, y). For example,
	 * {@code locate(x, y).cells()} gives all cells meeting there, including both
	 * sides of an input segment when the query lies on its interior.
	 *
	 * @return {@link Location.OutsideDomain} outside the clip,
	 *         {@link Location.Empty} inside a domain with no sites, or the matching
	 *         vertex, edge or cell
	 * @see #nearestSite(double, double)
	 */
	public Location locate(double x, double y) {
		return locator().locate(x, y);
	}

	private PointLocator locator() {
		var result = locator;
		if (result == null) {
			synchronized (this) {
				result = locator;
				if (result == null) {
					locator = result = new PointLocator(this);
				}
			}
		}
		return result;
	}

	/**
	 * As {@link #nearestSites(double, double, int)}, using the supplied position.
	 */
	public List<NearestSite> nearestSites(Vec p, int k) {
		return nearestSites(p.x(), p.y(), k);
	}

	/**
	 * As {@link #nearestSites(double, double, int)}, using the XY ordinates of a
	 * JTS coordinate.
	 */
	public List<NearestSite> nearestSites(Coordinate p, int k) {
		return nearestSites(p.x, p.y, k);
	}

	/** As {@link #nearestTies(double, double)}, using the supplied position. */
	public List<NearestSite> nearestTies(Vec p) {
		return nearestTies(p.x(), p.y());
	}

	/**
	 * As {@link #nearestTies(double, double)}, using the XY ordinates of a JTS
	 * coordinate.
	 */
	public List<NearestSite> nearestTies(Coordinate p) {
		return nearestTies(p.x, p.y);
	}

	/** As {@link #nearestSite(double, double)}, using the supplied position. */
	public NearestSite nearestSite(Vec p) {
		return nearestSite(p.x(), p.y());
	}

	/**
	 * As {@link #nearestSite(double, double)}, using the XY ordinates of a JTS
	 * coordinate.
	 */
	public NearestSite nearestSite(Coordinate p) {
		return nearestSite(p.x, p.y);
	}

	/** As {@link #distance(double, double)}, using the supplied position. */
	public double distance(Vec p) {
		return distance(p.x(), p.y());
	}

	/**
	 * As {@link #distance(double, double)}, using the XY ordinates of a JTS
	 * coordinate.
	 */
	public double distance(Coordinate p) {
		return distance(p.x, p.y);
	}

	/** As {@link #locate(double, double)}, using the supplied position. */
	public Location locate(Vec p) {
		return locate(p.x(), p.y());
	}

	/**
	 * As {@link #locate(double, double)}, using the XY ordinates of a JTS
	 * coordinate.
	 */
	public Location locate(Coordinate p) {
		return locate(p.x, p.y);
	}
}
