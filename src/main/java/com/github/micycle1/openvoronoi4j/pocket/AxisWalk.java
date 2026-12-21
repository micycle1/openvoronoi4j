package com.github.micycle1.openvoronoi4j.pocket;

import java.util.*;

import com.github.micycle1.openvoronoi4j.medialaxis.MedialComponent;
import com.github.micycle1.openvoronoi4j.topology.*;

/**
 * Direct each retained piece once, starting at the peak even inside a
 * contracted branch.
 */
final class AxisWalk {
	private AxisWalk() {
	}

	static List<HalfEdge> fromPeak(MedialComponent component) {
		var center = component.largestDisk().center();
		Map<Vertex, List<HalfEdge>> outgoing = new IdentityHashMap<>();
		Vertex root = null;
		for (var branch : component.branches()) {
			for (HalfEdge h : branch.path()) {
				for (HalfEdge direction : List.of(h, h.twin())) {
					Vertex v = direction.source().orElseThrow();
					if (v.point().equals(center)) {
						root = v;
					}
					// Touching rings may share a diagram vertex but their tips are separate.
					if (outgoing.containsKey(v) || v.clearance() > 0) {
						outgoing.computeIfAbsent(v, k -> new ArrayList<>()).add(direction);
					}
				}
			}
		}
		if (root == null) {
			return List.of();
		}
		var stack = new ArrayDeque<>(outgoing.get(root));
		var seen = new HashSet<Edge>();
		var order = new ArrayList<HalfEdge>();
		outgoing.remove(root);
		while (!stack.isEmpty()) {
			HalfEdge h = stack.pop();
			if (seen.add(h.edge())) {
				order.add(h);
				var next = outgoing.remove(h.target().orElseThrow());
				if (next != null) {
					next.forEach(stack::push);
				}
			}
		}
		return order;
	}

	static double parameter(HalfEdge h, double fraction) {
		var curve = h.edge().curve();
		double start = h.isForward() ? curve.min() : curve.max();
		double end = h.isForward() ? curve.max() : curve.min();
		return fraction == 1 ? end : start + fraction * (end - start);
	}

	static void checkStep(double step) {
		if (!(step > 0 && Double.isFinite(step))) {
			throw new IllegalArgumentException("Step-over must be positive and finite");
		}
	}
}
