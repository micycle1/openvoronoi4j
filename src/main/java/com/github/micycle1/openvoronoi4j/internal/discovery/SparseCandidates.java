package com.github.micycle1.openvoronoi4j.internal.discovery;

import java.util.*;
import com.github.micycle1.openvoronoi4j.Vec;

abstract class SparseCandidates implements CandidateGraph {
    private final Map<Key, Set<Key>> neighbors = new HashMap<>();

    SparseCandidates(Collection<Vec> points, List<Wall> walls) {
        for (Vec p : points) neighbors.put(new Key.Point(p), new LinkedHashSet<>());
        for (Wall w : walls) neighbors.put(w, new LinkedHashSet<>());
    }

    @Override
    public Competitors competitors(Key a, Key b) {
        // Either incident cell can terminate a branch. Include both sides of
        // endpoint transitions and the endpoint contacts of all adjacent walls.
        Set<Vec> points = new LinkedHashSet<>();
        Set<Wall> walls = new LinkedHashSet<>();
        for (Key feature : List.of(a, b)) {
            for (Key neighbor : of(feature)) {
                if (neighbor instanceof Key.Point p) points.add(p.position());
                if (neighbor instanceof Wall w && walls.add(w)) {
                    points.add(w.a());
                    points.add(w.b());
                }
            }
        }
        return new Competitors(points, walls);
    }

    final void connect(Key a, Key b) {
        if (a.equals(b)) return;
        neighbors.get(a).add(b);
        neighbors.get(b).add(a);
    }

    @Override
    public final Set<Key> of(Key feature) { return neighbors.get(feature); }
}
