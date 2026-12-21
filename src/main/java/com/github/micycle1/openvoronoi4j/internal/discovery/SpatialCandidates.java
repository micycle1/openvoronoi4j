package com.github.micycle1.openvoronoi4j.internal.discovery;

import java.util.*;
import org.locationtech.jts.geom.Envelope;
import com.github.micycle1.openvoronoi4j.Vec;

/** Subdivision only selects pairs. No tile boundaries enter the analytic geometry. */
final class SpatialCandidates extends SparseCandidates {
    private static final int LEAF_SIZE = 8;
    private final Envelope domain;
    private final Set<Key> exterior = new LinkedHashSet<>();
    private final boolean unbounded;

    SpatialCandidates(Collection<Vec> points, List<Wall> walls, Envelope clip) {
        super(points, walls);
        unbounded = clip == null;
        domain = unbounded ? new Envelope() : new Envelope(clip);
        List<Bound> all = new ArrayList<>();
        for (Vec p : points) {
            domain.expandToInclude(p.x(), p.y());
            all.add(new Bound(new Key.Point(p), p, p));
        }
        for (Wall w : walls) all.add(new Bound(w, w.a(), w.b()));
        // Limit the number of leaves even if no feature can be pruned.
        visit(domain, all, 32 - Integer.numberOfLeadingZeros(all.size()) + 3);
        // A closest feature outside the domain stays closest along the path to its
        // nearest point, by the triangle inequality. It must survive a boundary tile.
        // Pair all such features to cover the entire exterior, including remote vertices.
        if (unbounded) connectAll(new ArrayList<>(exterior));
    }

    private record Bound(Key key, Vec a, Vec b) {
        // The feature is contained in its box. Round every operation outwards.
        double lower(Envelope tile) {
            double dx = gap(tile.getMinX(), tile.getMaxX(), a.x(), b.x());
            double dy = gap(tile.getMinY(), tile.getMaxY(), a.y(), b.y());
            return Math.nextDown(Math.nextDown(dx * dx) + Math.nextDown(dy * dy));
        }
        private static double gap(double lo, double hi, double a, double b) {
            return Math.max(0, Math.nextDown(Math.max(lo - Math.max(a, b), Math.min(a, b) - hi)));
        }
        // Either endpoint witnesses an upper bound on squared distance throughout the tile.
        double upper(Envelope tile) {
            return a == b ? far(tile, a) : Math.min(far(tile, a), far(tile, b));
        }
        private static double far(Envelope tile, Vec p) {
            double dx = Math.nextUp(Math.max(tile.getMaxX() - p.x(), p.x() - tile.getMinX()));
            double dy = Math.nextUp(Math.max(tile.getMaxY() - p.y(), p.y() - tile.getMinY()));
            return Math.nextUp(Math.nextUp(dx * dx) + Math.nextUp(dy * dy));
        }
    }

    private void visit(Envelope tile, List<Bound> input, int depth) {
        double upper = Double.POSITIVE_INFINITY;
        for (Bound b : input) upper = Math.min(upper, b.upper(tile));
        List<Bound> live = new ArrayList<>();
        for (Bound b : input)
            if (b.lower(tile) <= upper) live.add(b);

        double x = tile.getMinX(), X = tile.getMaxX(), y = tile.getMinY(), Y = tile.getMaxY();
        if (depth > 0 && live.size() > LEAF_SIZE) {
            boolean horizontal = tile.getWidth() >= tile.getHeight();
            double lo = horizontal ? x : y, hi = horizontal ? X : Y;
            double mid = (lo + hi) / 2;
            if (lo < mid && mid < hi) {
                visit(horizontal ? new Envelope(x, mid, y, Y) : new Envelope(x, X, y, mid), live, depth - 1);
                visit(horizontal ? new Envelope(mid, X, y, Y) : new Envelope(x, X, mid, Y), live, depth - 1);
                return;
            }
        }
        var keys = live.stream().map(Bound::key).toList();
        connectAll(keys);
        if (unbounded && (x == domain.getMinX() || X == domain.getMaxX()
                || y == domain.getMinY() || Y == domain.getMaxY()))
            exterior.addAll(keys);
    }

    private void connectAll(List<Key> keys) {
        for (int i = 0; i < keys.size(); i++)
            for (int j = 0; j < i; j++) connect(keys.get(i), keys.get(j));
    }
}
