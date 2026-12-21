package com.github.micycle1.openvoronoi4j.internal.discovery;

import java.util.*;
import com.github.micycle1.openvoronoi4j.Vec;

/** Delaunay adjacency for the point seed, including every segment endpoint. */
final class PointCandidates implements CandidateGraph {
	private final Map<Key, Set<Key>> neighbors = new HashMap<>();

	PointCandidates(List<Vec> points) {
		var keys = points.stream().map(Key.Point::new).toList();
		for (var key : keys) {
			neighbors.put(key, new LinkedHashSet<>());
		}
		new Delaunay(points).edges((a, b) -> {
			neighbors.get(keys.get(a)).add(keys.get(b));
			neighbors.get(keys.get(b)).add(keys.get(a));
		});
	}

	@Override
	public Set<Key> of(Key feature) {
		return neighbors.get(feature);
	}

	@Override
	public Competitors competitors(Key a, Key b) {
		Set<Vec> points = new LinkedHashSet<>();
		for (Key feature : List.of(a, b)) {
			for (Key neighbor : of(feature)) {
				points.add(((Key.Point) neighbor).position());
			}
		}
		return new Competitors(points, List.of());
	}
}
