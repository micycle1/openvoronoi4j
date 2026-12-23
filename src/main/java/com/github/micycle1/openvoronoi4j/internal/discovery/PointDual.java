package com.github.micycle1.openvoronoi4j.internal.discovery;

import java.util.*;

import org.locationtech.jts.geom.Triangle;

import com.github.micycle1.openvoronoi4j.geometry.Vec;

/**
 * Dual of the real triangles, with one shared endpoint object per empty circle.
 */
public final class PointDual {
	@FunctionalInterface
	public interface Sink {
		/** The higher input index is on the left. A null endpoint denotes infinity. */
		void add(Vec left, Vec right, Vec start, Vec end);
	}

	private final Delaunay mesh;
	private final List<Vec> points;
	private final int[] parent;
	private final Vec[] centers;

	public PointDual(List<Vec> points) {
		this(points, (a, b, c) -> new Vec(Triangle.circumcentreDD(a.coordinate(), b.coordinate(), c.coordinate())));
	}

	@FunctionalInterface
	public interface Centre {
		Vec of(Vec a, Vec b, Vec c);
	}

	public PointDual(List<Vec> points, Centre centre) {
		this.points = points;
		mesh = new Delaunay(points);
		parent = new int[mesh.triangleCapacity()];
		Arrays.fill(parent, -1);
		centers = new Vec[parent.length];
		mesh.edges((a, b, left, right) -> {
			if (right >= 0 && mesh.cocircular(left, right)) {
				merge(left, right);
			}
		});
		// Choose the three lexicographically first distinct sites of each
		// event, independently of insertion order and triangulation diagonals.
		Vec[] sites = new Vec[3 * parent.length];
		for (int t = 0; t < parent.length; t++) {
			if (mesh.real(t)) {
				int offset = 3 * root(t);
				for (int i = 0; i < 3; i++) {
					include(sites, offset, points.get(mesh.site(t, i)));
				}
			}
		}
		for (int t = 0; t < parent.length; t++) {
			int i = 3 * t;
			if (sites[i] != null) {
				centers[t] = centre.of(sites[i], sites[i + 1], sites[i + 2]);
			}
		}
	}

	private static void include(Vec[] sites, int offset, Vec point) {
		for (int i = offset; i < offset + 3; i++) {
			Vec old = sites[i];
			if (old == point) {
				return;
			}
			if (old == null) {
				sites[i] = point;
				return;
			}
			if (point.x() < old.x() || point.x() == old.x() && point.y() < old.y()) {
				sites[i] = point;
				point = old;
			}
		}
	}

	// Negative entries store component sizes.
	private int root(int t) {
		if (parent[t] < 0) {
			return t;
		}
		return parent[t] = root(parent[t]);
	}

	private void merge(int a, int b) {
		int x = root(a), y = root(b);
		if (x == y) {
			return;
		}
		if (parent[x] > parent[y]) {
			int swap = x;
			x = y;
			y = swap;
		}
		parent[x] += parent[y];
		parent[y] = x;
	}

	public void emit(Sink sink) {
		mesh.edges((a, b, left, right) -> {
			// The left normal of a->b runs from the right triangle to
			// the left one. Reverse both pairs to preserve Frontier ordering.
			Vec start = right < 0 ? null : centers[root(right)];
			Vec end = left < 0 ? null : centers[root(left)];
			if (start != null && start == end) {
				return; // diagonal internal to one event
			}
			if (a > b) {
				sink.add(points.get(a), points.get(b), start, end);
			} else {
				sink.add(points.get(b), points.get(a), end, start);
			}
		});
	}
}
