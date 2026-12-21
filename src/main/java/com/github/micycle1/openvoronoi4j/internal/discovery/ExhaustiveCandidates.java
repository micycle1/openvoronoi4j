package com.github.micycle1.openvoronoi4j.internal.discovery;

import java.util.*;
import com.github.micycle1.openvoronoi4j.Vec;

/** Share the same linear storage across every pair and branch. */
final class ExhaustiveCandidates implements CandidateGraph {
    private final List<Key> all;
    private final Competitors competitors;

    ExhaustiveCandidates(Collection<Vec> points, List<Wall> walls) {
        all = new ArrayList<>(points.size() + walls.size());
        for (Vec p : points) all.add(new Key.Point(p));
        all.addAll(walls);
        competitors = new Competitors(points, walls);
    }

    @Override
    public Collection<Key> of(Key feature) { return all; }

    @Override
    public Competitors competitors(Key a, Key b) { return competitors; }
}
