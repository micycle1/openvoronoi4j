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
		// Each adjacency is already unique. Preserve their ordered union without
		// allocating another hash table and an entry per contact for every edge.
		Set<Key> first = of(a), second = of(b);
		var points = new ArrayList<Vec>(first.size() + second.size());
		for (Key neighbor : first) {
			points.add(((Key.Point) neighbor).position());
		}
		for (Key neighbor : second) {
			if (!first.contains(neighbor)) {
				points.add(((Key.Point) neighbor).position());
			}
		}
		return new Competitors(points, List.of());
	}
}
