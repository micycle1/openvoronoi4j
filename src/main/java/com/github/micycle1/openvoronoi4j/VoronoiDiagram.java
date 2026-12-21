package com.github.micycle1.openvoronoi4j;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;
import com.github.micycle1.openvoronoi4j.internal.discovery.Delaunay;
import java.util.*;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.index.strtree.STRtree;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.internal.validation.Validator;

/**
 * The Voronoi diagram of a set of points and line segments. Each region
 * records which part of an input site is closest. Create a diagram with
 * {@link #builder()}.
 *
 * <h2>Find the nearest site or the region containing a point</h2>
 * Use {@link #nearestSite(double, double)} for the closest input and the
 * point on it that realizes the distance. Use {@link #locate(double, double)}
 * to tell whether the query lies inside a cell, on an edge or at a vertex.
 * For example, a point on the bisector of two sites has two nearest sites
 * and lies on a boundary shared by their cells.
 *
 * <pre>{@code
 * var builder = VoronoiDiagram.builder();
 * builder.addPoint(0, 0);
 * builder.addPoint(4, 0);
 * var diagram = builder.build();
 *
 * double distance = diagram.distance(2, 0);         // 2.0
 * int ties = diagram.nearestTies(2, 0).size();      // 2
 * Location location = diagram.locate(2, 0);         // EdgeLocation
 * List<Cell> adjacent = location.cells();           // both cells
 * }</pre>
 *
 * <h2>Draw the boundaries</h2>
 * The two points above have one bisector, the infinite line x = 2.
 * Clip the diagram to the area you want to draw before converting
 * its curves to JTS line strings.
 *
 * <pre>{@code
 * var view = diagram.clipTo(new Envelope(-1, 5, -2, 2));
 * var factory = new GeometryFactory();
 * for (Edge edge : view.bisectors()) {
 *     LineString line = edge.curve().toLineString(factory, 0.01);
 *     System.out.println(line);
 * }
 * }</pre>
 *
 * <p>Use {@link #edges()} to include the frame and all other cell boundaries.
 * Use {@link #cellsOf(SiteId)} to follow one input through the diagram.
 * A segment can own cells on both sides and at both endpoints.
 */
public final class VoronoiDiagram {
	private final Queries queries;
	private final BuildOptions options;
	private final Map<SiteId, List<Cell>> byOwner = new HashMap<>();
	private final Map<Object, List<Cell>> byTag = new LinkedHashMap<>();
	private final String fallback;
	private final ConstructionStrategy constructionStrategy;

	/**
	 * Actual strategy after recovery. Empty for empty inputs and clipping existing
	 * curves.
	 */
	public Optional<ConstructionStrategy> constructionStrategy() {
		return Optional.ofNullable(constructionStrategy);
	}

	private final int expansions;

	/** Number of construction window expansions used by this build. */
	public int windowExpansions() {
		return expansions;
	}

	/** Original failure description if construction retried exhaustively. */
	public Optional<String> fallbackReason() {
		return Optional.ofNullable(fallback);
	}

	private final Envelope clip;
	private final List<Edge> edges;
	private final List<Vertex> vertices;
	private final List<Cell> cells;
	private final List<Feature> features;
	private final STRtree spatial = new STRtree();
	private final List<Edge> infinite = new ArrayList<>();

	/** Creates an empty builder for the entire plane. */
	public static VoronoiBuilder builder() {
		return new VoronoiBuilder();
	}

	VoronoiDiagram(List<Site> sites, STRtree index, Envelope clip, BuildOptions options, List<Edge> source) {
		this.options = options;
		this.clip = clip == null ? null : new Envelope(clip);
		queries = new Queries(sites, index);
		if (sites.isEmpty()) {
			expansions = 0;
			fallback = null;
			constructionStrategy = null;
			edges = List.of();
			vertices = List.of();
			cells = List.of();
			features = List.of();
			return;
		}
		Frontier frontier;
		Topology graph;
		String reason = null;
		ConstructionStrategy strategy = options.strategy();
		int count;
		// Reference radius for the expansion budget and diagnostic count.
		double radius = clip == null ? Math.max(2, Math.min(256, sites.size() / 4.0)) : 2;
		while (true) {
			try {
				frontier = new Frontier(sites, clip, strategy, radius, source);
				graph = new Topology(frontier);
				count = source == null ? graph.finish(options.maxWindowExpansions()) : 0;
				break;
			} catch (AssertionError | RuntimeException failure) {
				if (source != null || strategy == ConstructionStrategy.EXHAUSTIVE || options.maxFallbackSites() == 0) {
					throw failure;
				}
				if (sites.size() > options.maxFallbackSites()) {
					throw new VoronoiConstructionException("Exhaustive rebuild exceeds fallback budget", failure);
				}
				reason = failure.toString();
				strategy = ConstructionStrategy.EXHAUSTIVE;
			}
		}
		expansions = count;
		fallback = reason;
		constructionStrategy = source == null ? strategy : null;
		edges = List.copyOf(graph.edges);
		vertices = List.copyOf(graph.vertices);
		features = frontier.features();
		cells = List.copyOf(graph.cells);
		for (Cell cell : cells) {
			for (Site s : cell.owners()) {
				byOwner.computeIfAbsent(s.id(), k -> new ArrayList<>()).add(cell);
			}
		}
		byOwner.replaceAll((key, value) -> List.copyOf(value));
		for (Cell cell : cells) {
			cell.owners().stream().map(s -> s.id().tag).filter(Objects::nonNull).distinct()
					.forEach(tag -> byTag.computeIfAbsent(tag, k -> new ArrayList<>()).add(cell));
		}
		byTag.replaceAll((key, value) -> List.copyOf(value));
		for (Vertex v : vertices) {
			spatial.insert(new Envelope(v.position()), v);
		}
		for (Edge e : edges) {
			Curve c = e.curve();
			if (c.isUnbounded()) {
				infinite.add(e);
				continue;
			}
			var env = new Envelope(c.at(c.min()).coordinate(), c.at(c.max()).coordinate());
			for (double t : new double[] { -c.axis().x() / (2 * c.quadratic().x()), -c.axis().y() / (2 * c.quadratic().y()) }) {
				if (t > c.min() && t < c.max()) {
					env.expandToInclude(c.at(t).coordinate());
				}
			}
			spatial.insert(env, e);
		}
		spatial.build();
		if (options.validation() != ValidationLevel.NONE) {
			validate(options.validation()).throwIfInvalid();
		}
	}

	/**
	 * Insert one segment between two existing point features (including segment
	 * endpoints). The original diagram stays unchanged and existing site IDs remain valid. The last
	 * site of the result is the new segment. Replays the sites in a fresh
	 * incremental build. For multiple segments, queue them on a builder with
	 * ConstructionStrategy.INCREMENTAL and build once.
	 */
	public VoronoiDiagram withSegment(double ax, double ay, double bx, double by) {
		return withSegment(ax, ay, bx, by, null);
	}

	/** As {@link #withSegment(double, double, double, double)}, with a tag. */
	public VoronoiDiagram withSegment(double ax, double ay, double bx, double by, Object tag) {
		Vec a = new Vec(ax, ay), b = new Vec(bx, by);
		var segment = new SegmentSite(new SiteId(sites().size(), tag), a, b);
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
		VoronoiBuilder.validateSegment(segment, queries.index);
		var updated = new ArrayList<>(sites());
		updated.add(segment);
		var index = new STRtree();
		for (Site s : updated) {
			index.insert(s.bounds(), s);
		}
		index.build();
		return new VoronoiDiagram(List.copyOf(updated), index, clip, options.withStrategy(ConstructionStrategy.INCREMENTAL), null);
	}

	/** Returns a defensive copy of the clip rectangle, or empty for the whole plane. */
	public Optional<Envelope> clipEnvelope() {
		return Optional.ofNullable(clip).map(Envelope::new);
	}

	/**
	 * Creates a diagram bounded by the supplied rectangle, preserving site IDs.
	 * Replaces any previous clip, so a second call can enlarge the domain.
	 * Nearest-site queries still consider all original sites everywhere.
	 */
	public VoronoiDiagram clipTo(Envelope envelope) {
		VoronoiBuilder.validateClip(envelope);
		return new VoronoiDiagram(sites(), queries.index, envelope, options, clip == null ? edges : null);
	}

	/** Checks this diagram and returns any issues found. Call {@link ValidationReport#throwIfInvalid()} to fail on errors. */
	public ValidationReport validate(ValidationLevel level) {
		return new Validator(this, level).run();
	}

	/** Original sites in insertion order, including sites outside the clip. */
	public List<Site> sites() {
		return queries.sites;
	}

	/** Returns true if this diagram includes the input identified by {@code id}. */
	public boolean containsSite(SiteId id) {
		return id != null && id.order < sites().size() && sites().get(id.order).id() == id;
	}

	/** Looks up a site. An unknown identity causes an {@link IllegalArgumentException}. */
	public Site site(SiteId id) {
		if (!containsSite(id)) {
			throw new IllegalArgumentException("Unknown site");
		}
		return sites().get(id.order);
	}

	/**
	 * Finds the cells belonging to an input point or segment. Save the ID
	 * returned by the builder when adding the site. A segment's result
	 * includes both sides and any endpoint cells, so two connected segments
	 * can have a cell in common.
	 *
	 * @return an empty list if the site's regions lie entirely outside the clip
	 * @throws IllegalArgumentException if this diagram does not contain the ID
	 */
	public List<Cell> cellsOf(SiteId id) {
		site(id);
		return byOwner.getOrDefault(id, List.of());
	}

	/** Visible cells for this feature, including both sides of a segment when present. */
	public List<Cell> cellsOf(Feature f) {
		return cells.stream().filter(c -> c.feature().equals(f)).toList();
	}

	/**
	 * Cells owned by any site with this tag, each once. An endpoint cell shared
	 * by sites with different tags appears under every one of those tags.
	 */
	public List<Cell> cellsTagged(Object tag) {
		return byTag.getOrDefault(Objects.requireNonNull(tag), List.of());
	}

	/** Cells grouped by tag, in first-seen order. Untagged cells are left out. */
	public Map<Object, List<Cell>> cellsByTag() {
		return Collections.unmodifiableMap(byTag);
	}

	/** All cells in the current domain. A site can own zero or more cells. */
	public List<Cell> cells() {
		return cells;
	}

	/** Point and segment features used by the construction. */
	public List<Feature> features() {
		return features;
	}

	/** All undirected edges once, including generators, transitions and clip boundaries. */
	public List<Edge> edges() {
		return edges;
	}

	/**
	 * Returns each boundary between competing features once. Use this
	 * to draw the Voronoi skeleton without drawing the input segments,
	 * the lines separating a segment from its own endpoint regions,
	 * or the sides of the clipping rectangle.
	 */
	public List<Edge> bisectors() {
		return edges.stream().filter(e -> e.role() == Edge.Role.BISECTOR).toList();
	}

	/** Finite vertices, including vertices on the clip boundary. */
	public List<Vertex> vertices() {
		return vertices;
	}

	/**
	 * Finds the closest input sites in increasing order of distance.
	 * A segment counts once, even when the closest point is an endpoint.
	 * Ties are resolved in insertion order. If a tie straddles the cutoff,
	 * the result still contains at most {@code k} sites.
	 *
	 * @return up to {@code k} matches, or an empty list for zero or no sites
	 * @throws IllegalArgumentException if {@code k} is negative
	 * @see #nearestTies(double, double)
	 */
	public List<NearestSite> nearestSites(double x, double y, int k) {
		return queries.find(new Vec(x, y), k, false);
	}

	/** All sites tied for the shortest distance in insertion order, or an empty list for empty input. */
	public List<NearestSite> nearestTies(double x, double y) {
		return queries.find(new Vec(x, y), 1, true);
	}

	/**
	 * Finds the closest input site, even if the query lies outside the clip.
	 * If several sites are equally close, the first one added wins.
	 * Use {@link #nearestTies(double, double)} to get them all.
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
	 * {@code locate(x, y).cells()} gives all cells meeting there, including
	 * both sides of an input segment when the query lies on its interior.
	 *
	 * @return {@link Location.OutsideDomain} outside the clip, {@link Location.Empty}
	 *         inside a domain with no sites, or the matching vertex, edge or cell
	 * @see #nearestSite(double, double)
	 */
	public Location locate(double x, double y) {
		Vec p = new Vec(x, y);
		if (clip != null && !clip.contains(x, y)) {
			return new Location.OutsideDomain();
		}
		if (sites().isEmpty()) {
			return new Location.Empty();
		}
		var window = new Envelope(p.coordinate());
		List<Edge> candidates = new ArrayList<>(infinite);
		for (Object o : spatial.query(window)) {
			if (o instanceof Vertex v && v.point().equals(p)) {
				return new Location.VertexLocation(v);
			}
			if (o instanceof Edge e) {
				candidates.add(e);
			}
		}
		for (Edge e : candidates) {
			Curve c = e.curve();
			double t = dot(sub(p, c.origin()), c.axis());
			if (t >= c.min() && t <= c.max() && onEdge(e, p)) {
				return new Location.EdgeLocation(e);
			}
		}
		Site s = nearestSite(x, y).site();
		Vec endpoint = s instanceof SegmentSite line ? Distances.endpoint(line, p) : s.closest(p);
		for (Cell c : cellsOf(s.id())) {
			if (c.feature() instanceof Feature.Point v && !v.position().equals(endpoint)) {
				continue;
			}
			if (c.feature() instanceof Feature.Segment seg) {
				SegmentSite l = seg.site();
				if (endpoint != null) {
					continue;
				}
				if ((orientation(l, p) > 0) != (c.side() == Cell.Side.LEFT)) {
					continue;
				}
			}
			if (c.isUnbounded() || contains(c, p)) {
				return new Location.CellLocation(c);
			}
		}
		throw new VoronoiConstructionException("No cell contains " + p);
	}

	private static int orientation(SegmentSite line, Vec p) {
		return Delaunay.orient(line.a().x(), line.a().y(), line.b().x(), line.b().y(), p.x(), p.y());
	}

	// The two angular bisectors of intersecting lines have different side labels.
	private static boolean onSide(HalfEdge h, Vec p) {
		Cell cell = h.cell().orElseThrow();
		return !(cell.feature() instanceof Feature.Segment s) || (orientation(s.site(), p) > 0) == (cell.side() == Cell.Side.LEFT);
	}

	private static boolean onEdge(Edge e, Vec p) {
		return switch (e.role()) {
			case BISECTOR -> onSide(e.forward(), p) && onSide(e.reverse(), p)
					&& Distances.equidistant(p, e.firstFeature(), e.secondFeature().orElseThrow());
			case GENERATOR -> orientation(((Feature.Segment) e.firstFeature()).site(), p) == 0;
			case FEATURE_TRANSITION -> {
				var segment = e.firstFeature() instanceof Feature.Segment s ? s : (Feature.Segment) e.secondFeature().orElseThrow();
				yield Distances.onEndpointNormal(segment.site(), p, e.curve().origin());
			}
			case CLIP_BOUNDARY -> e.curve().axis().x() == 0 ? p.x() == e.curve().origin().x() : p.y() == e.curve().origin().y();
		};
	}

	// Horizontal ray parity on y-monotone intervals. The half-open convention
	// counts a shared vertex once and a tangent zero or two times.
	private static boolean contains(Cell cell, Vec p) {
		int count = 0;
		for (HalfEdge h : cell.halfEdges()) {
			Curve c = h.edge().curve();
			double split = -c.axis().y() / (2 * c.quadratic().y());
			double lo = c.min();
			for (double hi : new double[] { split, c.max() }) {
				if (!(hi > lo && hi <= c.max())) {
					continue;
				}
				double a = lo, b = hi;
				lo = hi;
				boolean above = c.at(a).y() > p.y();
				if (above == (c.at(b).y() > p.y())) {
					continue;
				}
				for (int i = 0; i < 64; i++) {
					double t = a * .5 + b * .5;
					if ((c.at(t).y() > p.y()) == above) {
						a = t;
					} else {
						b = t;
					}
				}
				if (c.at(a * .5 + b * .5).x() > p.x()) {
					count++;
				}
			}
		}
		return count % 2 == 1;
	}
}
