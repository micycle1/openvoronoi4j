package com.github.micycle1.openvoronoi4j.internal.discovery;

import java.util.*;
import com.github.micycle1.openvoronoi4j.Vec;

final class PointCandidates extends SparseCandidates {
    PointCandidates(List<Vec> points) {
        super(points, List.of());
        var keys = points.stream().map(Key.Point::new).toList();
        new Delaunay(points).edges((a, b) -> connect(keys.get(a), keys.get(b)));
    }
}
