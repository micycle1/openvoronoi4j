package com.github.micycle1.openvoronoi4j;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.index.strtree.STRtree;
import com.github.micycle1.openvoronoi4j.internal.construction.Exterior;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.internal.validation.Validator;

public final class VoronoiDiagram {
    private final Queries queries;
    private final BuildOptions options;
    private final Map<SiteId, List<Cell>> byOwner = new HashMap<>();
    private final String fallback;
    private final CandidateStrategy discovery;
    /** Actual strategy after recovery. Empty for empty inputs and clipping existing curves. */
    public Optional<CandidateStrategy> candidateStrategy() { return Optional.ofNullable(discovery); }
    private final int expansions;
    public int windowExpansions() { return expansions; }
    public Optional<String> fallbackReason() { return Optional.ofNullable(fallback); }
    private final Envelope clip;
    private final List<Edge> edges;
    private final List<Vertex> vertices;
    private final List<Cell> cells;
    private final List<Feature> features;
    private final STRtree spatial = new STRtree();
    private final List<Edge> infinite = new ArrayList<>();

    public static VoronoiBuilder builder() { return new VoronoiBuilder(); }
    VoronoiDiagram(List<Site> sites, STRtree index, Envelope clip, BuildOptions options, List<Edge> source) {
        this.options = options;
        this.clip = clip == null ? null : new Envelope(clip);
        queries = new Queries(sites, index);
        if (sites.isEmpty()) {
            expansions = 0;
            fallback = null;
            discovery = null;
            edges = List.of();
            vertices = List.of();
            cells = List.of();
            features = List.of();
            return;
        }
        Frontier frontier;
        Topology graph;
        String reason = null;
        CandidateStrategy strategy = options.candidates();
        boolean mixed = sites.stream().anyMatch(SegmentSite.class::isInstance);
        if (strategy == CandidateStrategy.AUTO)
            strategy = mixed ? CandidateStrategy.NATIVE : CandidateStrategy.DELAUNAY;
        if (source == null && strategy == CandidateStrategy.DELAUNAY && mixed)
            throw new IllegalArgumentException("DELAUNAY requires point sites only");
        int count = 0;
        // Larger inputs have more chances for nearly collinear hull events.
        // This only seeds the search. The exterior check still decides when to stop.
        double radius = clip == null ? Math.max(2, Math.min(256, sites.size() / 4.0)) : 2;
        while (true) {
            try {
                frontier = new Frontier(sites, clip, strategy, radius, source);
                graph = new Topology(frontier);
                if (source == null && strategy == CandidateStrategy.NATIVE)
                    count = graph.finishNative(options.maxWindowExpansions());
                break;
            } catch (Exterior.Expand insufficient) {
                if (count >= options.maxWindowExpansions())
                    throw new VoronoiConstructionException(
                            "Cannot certify exterior after " + count + " expansions");
                count++;
                radius *= 4;
            } catch (AssertionError | RuntimeException failure) {
                if (source != null || options.candidates() == CandidateStrategy.NATIVE
                        || strategy == CandidateStrategy.EXHAUSTIVE)
                    throw failure;
                if (sites.size() > options.maxFallbackSites())
                    throw new VoronoiConstructionException(
                            "Exhaustive rebuild exceeds fallback budget", failure);
                reason = failure.toString();
                strategy = CandidateStrategy.EXHAUSTIVE;
            }
        }
        expansions = count;
        fallback = reason;
        discovery = source == null ? strategy : null;
        edges = List.copyOf(graph.edges);
        vertices = List.copyOf(graph.vertices);
        features = frontier.features();
        cells = List.copyOf(graph.cells);
        for (Cell cell : cells)
            for (Site s : cell.owners()) byOwner.computeIfAbsent(s.id(), k -> new ArrayList<>()).add(cell);
        byOwner.replaceAll((key, value) -> List.copyOf(value));
        for (Vertex v : vertices) spatial.insert(new Envelope(v.position()), v);
        for (Edge e : edges) {
            Curve c = e.curve();
            if (c.isUnbounded()) {
                infinite.add(e);
                continue;
            }
            var env = new Envelope(c.at(c.min()).coordinate(), c.at(c.max()).coordinate());
            for (double t : new double[] {
                         -c.axis().x() / (2 * c.quadratic().x()), -c.axis().y() / (2 * c.quadratic().y())})
                if (t > c.min() && t < c.max()) env.expandToInclude(c.at(t).coordinate());
            spatial.insert(env, e);
        }
        spatial.build();
        if (options.validation() != ValidationLevel.NONE) validate(options.validation()).throwIfInvalid();
    }
    /**
     * Insert one segment between two existing point features (including segment endpoints).
     * The source snapshot and existing site IDs are preserved. The last site of the result
     * is the new segment. Replays the sites in a fresh native build. For multiple
     * segments, queue them on a builder with CandidateStrategy.NATIVE and build once.
     */
    public VoronoiDiagram withSegment(double ax, double ay, double bx, double by) {
        Vec a = new Vec(ax, ay), b = new Vec(bx, by);
        var segment = new SegmentSite(new SiteId(sites().size()), a, b);
        boolean start = false, end = false;
        for (Feature f : features)
            if (f instanceof Feature.Point p) {
                start |= p.position().equals(a);
                end |= p.position().equals(b);
            }
        if (!start || !end) throw new IllegalArgumentException("Both endpoints must already be point features");
        VoronoiBuilder.validateSegment(segment, queries.index);
        var updated = new ArrayList<>(sites());
        updated.add(segment);
        var index = new STRtree();
        for (Site s : updated) index.insert(s.bounds(), s);
        index.build();
        return new VoronoiDiagram(List.copyOf(updated), index, clip,
                options.withCandidates(CandidateStrategy.NATIVE), null);
    }

    public VoronoiDiagram clipTo(Envelope envelope) {
        new VoronoiBuilder().clipTo(envelope);
        return new VoronoiDiagram(sites(), queries.index, envelope, options, clip == null ? edges : null);
    }
    public ValidationReport validate(ValidationLevel level) { return new Validator(this, level).run(); }
    public List<Site> sites() { return queries.sites; }
    public boolean containsSite(SiteId id) {
        return id != null && id.order < sites().size() && sites().get(id.order).id() == id;
    }
    public Site site(SiteId id) {
        if (!containsSite(id)) throw new IllegalArgumentException("Unknown site");
        return sites().get(id.order);
    }
    public List<Cell> cellsOf(SiteId id) {
        site(id);
        return byOwner.getOrDefault(id, List.of());
    }
    public List<Cell> cellsOf(Feature f) {
        return cells.stream().filter(c -> c.feature().equals(f)).toList();
    }
    public List<Cell> cells() { return cells; }
    public List<Feature> features() { return features; }
    public List<Edge> edges() { return edges; }
    public List<Edge> bisectors() {
        return edges.stream().filter(e -> e.role() == Edge.Role.BISECTOR).toList();
    }
    public List<Vertex> vertices() { return vertices; }
    public List<NearestSite> nearestSites(double x, double y, int k) {
        return queries.find(new Vec(x, y), k, false);
    }
    public List<NearestSite> nearestTies(double x, double y) { return queries.find(new Vec(x, y), 1, true); }
    public NearestSite nearestSite(double x, double y) {
        return nearestSites(x, y, 1).stream().findFirst().orElseThrow(
                () -> new NoSuchElementException("Empty diagram"));
    }
    public double distance(double x, double y) {
        return sites().isEmpty() ? Double.POSITIVE_INFINITY : nearestSite(x, y).distance();
    }
    public Location locate(double x, double y) {
        Vec p = new Vec(x, y);
        if (clip != null && !clip.contains(x, y)) return new Location.OutsideDomain();
        if (sites().isEmpty()) return new Location.Empty();
        var window = new Envelope(p.coordinate());
        double eps = 8 * Math.ulp(Math.max(Math.abs(x), Math.abs(y)));
        window.expandBy(eps);
        List<Edge> candidates = new ArrayList<>(infinite);
        for (Object o : spatial.query(window)) {
            if (o instanceof Vertex v && v.point().distance(p) <= eps) return new Location.VertexLocation(v);
            if (o instanceof Edge e) candidates.add(e);
        }
        for (Edge e : candidates) {
            Curve c = e.curve();
            double t = dot(sub(p, c.origin()), c.axis());
            if (t >= c.min() - eps && t <= c.max() + eps && c.at(t).distance(p) <= eps)
                return new Location.EdgeLocation(e);
        }
        Site s = nearestSite(x, y).site();
        Vec foot = s.closest(p);
        for (Cell c : cellsOf(s.id())) {
            if (c.feature() instanceof Feature.Point v && !v.position().equals(foot)) continue;
            if (c.feature() instanceof Feature.Segment seg) {
                SegmentSite l = seg.site();
                if (foot.equals(l.a()) || foot.equals(l.b())) continue;
                if ((cross(sub(l.b(), l.a()), sub(p, l.a())) > 0) != (c.side() == Cell.Side.LEFT)) continue;
            }
            if (c.isUnbounded() || contains(c, p)) return new Location.CellLocation(c);
        }
        throw new VoronoiConstructionException("No cell contains " + p);
    }
    // Horizontal ray parity on y-monotone intervals. The half-open convention
    // counts a shared vertex once and a tangent zero or two times.
    private static boolean contains(Cell cell, Vec p) {
        int count = 0;
        for (HalfEdge h : cell.halfEdges()) {
            Curve c = h.edge().curve();
            double split = -c.axis().y() / (2 * c.quadratic().y());
            double lo = c.min();
            for (double hi : new double[] {split, c.max()}) {
                if (!(hi > lo && hi <= c.max())) continue;
                double a = lo, b = hi;
                lo = hi;
                boolean above = c.at(a).y() > p.y();
                if (above == (c.at(b).y() > p.y())) continue;
                for (int i = 0; i < 64; i++) {
                    double t = a * .5 + b * .5;
                    if ((c.at(t).y() > p.y()) == above)
                        a = t;
                    else
                        b = t;
                }
                if (c.at(a * .5 + b * .5).x() > p.x()) count++;
            }
        }
        return count % 2 == 1;
    }
}
