package com.github.micycle1.openvoronoi4j.internal.construction;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Intervals.mid;
import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;
import com.github.micycle1.openvoronoi4j.*;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Piece;
import com.github.micycle1.openvoronoi4j.internal.discovery.CandidateGraph;
import com.github.micycle1.openvoronoi4j.internal.discovery.Key;
import com.github.micycle1.openvoronoi4j.internal.discovery.Wall;
import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;
import com.github.micycle1.openvoronoi4j.internal.numeric.Roots;

/** Equality loci to retire and retrace for one insertion. Never contains a second subdivision. */
public final class SegmentPatch implements CandidateGraph {
    final Set<Edge> removed = new LinkedHashSet<>();
    final Set<Vec> points = new LinkedHashSet<>();
    final Set<Wall> walls = new LinkedHashSet<>();
    private final Map<Key, Set<Key>> pairs = new LinkedHashMap<>();
    private final Competitors blockers;

    SegmentPatch(Frontier frame, GraphView topology, Wall s) {
        var reached = discover(frame, topology, s);
        Set<Vec> contacts = new LinkedHashSet<>();
        Set<Wall> lines = new LinkedHashSet<>();
        lines.add(s);
        for (Key key : reached) {
            pair(s, key);
            // An unchanged neighbor can still terminate a retraced branch.
            for (HalfEdge h : topology.incident(key)) {
                Edge e = h.edge();
                if (e.role() == Edge.Role.GENERATOR) continue;
                Key other = frame.key(h.twin().cell().orElseThrow().feature());
                if (other instanceof Key.Point v) contacts.add(v.position());
                if (other instanceof Wall w) lines.add(w);
                if (!reached.contains(other) || !removed.add(e)) continue;
                if (e.role() == Edge.Role.FEATURE_TRANSITION && key instanceof Wall u && other instanceof Wall v) {
                    // A collinear continuation is emitted by the earlier wall's endpoint branch.
                    Vec endpoint = v.owns(u.a()) ? u.a() : u.b();
                    pair(u.order() < v.order() ? u : v, new Key.Point(endpoint));
                } else pair(key, other);
            }
        }
        for (Key key : pairs.keySet()) {
            if (key instanceof Key.Point v) points.add(v.position());
            if (key instanceof Wall w) walls.add(w);
        }
        contacts.addAll(points);
        lines.addAll(walls);
        for (Wall w : lines) {
            contacts.add(w.a());
            contacts.add(w.b());
        }
        blockers = new Competitors(contacts, lines);
    }

    private void pair(Key a, Key b) {
        pairs.computeIfAbsent(a, k -> new LinkedHashSet<>()).add(b);
        pairs.computeIfAbsent(b, k -> new LinkedHashSet<>()).add(a);
    }
    @Override public Collection<Key> of(Key key) { return pairs.get(key); }
    @Override public Competitors competitors(Key a, Key b) { return blockers; }

    /** The open segment is strictly won. Just inside either endpoint the old
     * winner is that point or one of its incident walls. Seed the entire fan,
     * including zero-angle ties. No point-location index is needed. */
    private static Set<Key> discover(Frontier frame, GraphView topology, Wall wall) {
        Set<Key> reached = new LinkedHashSet<>();
        for (Vec endpoint : List.of(wall.a(), wall.b())) {
            reached.add(new Key.Point(endpoint));
            reached.addAll(frame.fan(endpoint));
        }
        var queue = new ArrayDeque<Cell>();
        for (Key key : reached)
            for (HalfEdge h : topology.incident(key)) queue.add(h.cell().orElseThrow());
        Set<Cell> visited = new HashSet<>();
        Set<Edge> tested = new HashSet<>();
        while (!queue.isEmpty()) {
            Cell cell = queue.remove();
            if (!visited.add(cell)) continue;
            reached.add(frame.key(cell.feature()));
            for (HalfEdge h : cell.halfEdges())
                if (tested.add(h.edge()) && conflictIntervals(frame, topology.geometry(h.edge()), wall) > 0)
                    queue.add(h.twin().cell().orElseThrow());
        }
        return reached;
    }

    private static void cuts(Curve c, Vec base, Vec normal, List<Double> ts) {
        Roots.solve(dot(c.quadratic(), normal), dot(c.axis(), normal),
                dot(sub(c.origin(), base), normal), ts::add);
    }

    public static int conflictIntervals(Frontier frame, Piece e, Wall s) {
        if (e.role() == Edge.Role.GENERATOR || e.role() == Edge.Role.CLIP_BOUNDARY) return 0;
        Curve c = e.curve();
        List<Double> ts = new ArrayList<>();
        Key first = frame.key(e.left().feature()), second = frame.key(e.right().feature());
        Wall oldWall = first instanceof Wall u ? u : second instanceof Wall v ? v : null;
        Vec focus = oldWall == null ? ((Key.Point) first).position() : null;
        boolean fixedProjection = focus != null
                && Frontier.parallel(focus, ((Key.Point) second).position(), s.a(), s.b());
        if (!fixedProjection) {
            cuts(c, s.a(), s.u(), ts);
            cuts(c, s.b(), s.u(), ts);
        }
        if (oldWall != null) {
            // |new height| = |old height| gives two quadratics, even on a parabola.
            // Anchor both heights at the common endpoint to preserve the zero root.
            var w = s.owns(oldWall.b()) ? oldWall.reversed() : oldWall;
            if (s.b().equals(w.a())) s = s.reversed();
            for (int sign : new int[]{-1, 1}) {
                Vec normal = add(s.n(), mul(w.n(), sign));
                Roots.solve(dot(c.quadratic(), normal), dot(c.axis(), normal),
                        s.height(c.origin()) + sign * w.height(c.origin()), ts::add);
            }
        } else {
            // Point-point bisector is linear. Compare squared distances.
            Vec delta = sub(c.origin(), focus);
            double a = dot(s.n(), c.axis()), b = s.height(c.origin());
            Roots.solve(fixedProjection ? 0 : a * a - dot(c.axis(), c.axis()), 2 * (a * b - dot(c.axis(), delta)),
                    b * b - dot(delta, delta), ts::add);
        }
        ts.removeIf(t -> !(t > c.min() && t < c.max()));
        ts.add(c.max());
        ts.sort(Double::compare);
        int intervals = 0;
        double lo = c.min();
        for (double hi : ts) {
            if (hi > lo) {
                double t = mid(lo, hi);
                Vec p = c.at(t);
                double r = oldWall == null ? p.distance(focus) : Math.abs(oldWall.height(p));
                double gap = Math.abs(s.height(p)) - r;
                double along = s.along(fixedProjection ? c.origin() : p);
                double guard = 64 * Math.ulp(Math.max(1, norm(p)));
                lo = hi;
                if (along < -guard || along > s.length() + guard) continue;
                if (Math.abs(gap) <= guard || along <= guard || along >= s.length() - guard) {
                    // In particular, a shared endpoint can round into the open projection
                    // strip. Check finite-segment distances against both incident owners.
                    Vec q = frame.world(p);
                    if (Distances.compareExact(q, s.site(), e.left().feature()) < 0
                            && Distances.compareExact(q, s.site(), e.right().feature()) < 0)
                        intervals++;
                } else if (gap < 0) intervals++;
            }
        }
        return intervals;
    }
}
