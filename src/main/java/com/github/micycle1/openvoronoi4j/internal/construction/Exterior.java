package com.github.micycle1.openvoronoi4j.internal.construction;

import static com.github.micycle1.openvoronoi4j.internal.construction.Frontier.*;
import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.discovery.Delaunay;
import com.github.micycle1.openvoronoi4j.internal.discovery.Wall;
import com.github.micycle1.openvoronoi4j.internal.numeric.Directions;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.topology.Cell;

/**
 * Beyond the last finite event a ray must be the outward normal through a hull
 * gap midpoint or an exposed segment endpoint. Check both incident labels on
 * every such transition, including collinear vertices along hull sides.
 */
final class Exterior {
	private record Crossing(Label before, Label after) {
	}

	private record Ray(Vec through, Vec direction) {
	}

	private final Map<Crossing, Ray> expected = new HashMap<>();

	private final Directions directions;

	Exterior(Directions directions) {
		this.directions = directions;
	}

	private int turn(Vec a, Vec b, Vec c) {
		if (directions != null && Directions.parallel(directions.of(a, b), directions.of(b, c))) {
			return 0;
		}
		return Delaunay.orient(a.x(), a.y(), b.x(), b.y(), c.x(), c.y());
	}

	private void append(List<Vec> chain, Vec p) {
		int n = chain.size();
		while (n > 1 && turn(chain.get(n - 2), chain.get(n - 1), p) < 0) {
			chain.remove(--n);
		}
		chain.add(p);
	}

	private static Label outside(Wall w, Vec from) {
		return new Label(new Feature.Segment(w.site()), w.a().equals(from) ? Cell.Side.RIGHT : Cell.Side.LEFT);
	}

	private void predict(Map<Vec, Feature.Point> points, List<Wall> walls) {
		var sorted = new ArrayList<>(points.keySet());
		sorted.sort(Comparator.comparingDouble(Vec::x).thenComparingDouble(Vec::y));
		List<Vec> hull = new ArrayList<>(), upper = new ArrayList<>();
		for (Vec p : sorted) {
			append(hull, p);
		}
		Collections.reverse(sorted);
		for (Vec p : sorted) {
			append(upper, p);
		}
		hull.remove(hull.size() - 1);
		upper.remove(upper.size() - 1);
		hull.addAll(upper);
		Map<Set<Vec>, Wall> segments = new HashMap<>();
		for (Wall w : walls) {
			segments.put(Set.of(w.a(), w.b()), w);
		}
		int n = hull.size();
		for (int i = 0; i < n; i++) {
			Vec a = hull.get(i), b = hull.get((i + 1) % n);
			Vec prev = hull.get((i + n - 1) % n), next = hull.get((i + 2) % n);
			Vec direction = normal(directions == null ? unit(sub(a, b)) : directions.of(b, a));
			Label first = new Label(points.get(a), Cell.Side.POINT), last = new Label(points.get(b), Cell.Side.POINT);
			Wall w = segments.get(Set.of(a, b));
			if (w == null) {
				expected.put(new Crossing(first, last), new Ray(mul(add(a, b), .5), direction));
				continue;
			}
			Label side = outside(w, a);
			Wall prior = segments.get(Set.of(prev, a)), after = segments.get(Set.of(b, next));
			if (prior != null && !prev.equals(b) && turn(prev, a, b) == 0) {
				first = outside(prior, prev);
			}
			expected.put(new Crossing(first, side), new Ray(a, direction));
			if (after == null || next.equals(a) || turn(a, b, next) != 0) {
				expected.put(new Crossing(side, last), new Ray(b, direction));
			}
		}
	}

	private void consume(Curve curve, Vec dir, Label before, Label after) {
		var ray = expected.remove(new Crossing(before, after));
		if (ray == null || !(curve instanceof Curve.Line) || dot(dir, ray.direction) < 0 || Math.abs(cross(dir, ray.direction)) > 64 * Math.ulp(1d)
				|| Math.abs(cross(sub(curve.origin(), ray.through), dir)) > 128 * Math.ulp(1d)) {
			throw new VoronoiConstructionException("Unexpected exterior contact " + before + " to " + after);
		}
	}

	double verify(Map<Vec, Feature.Point> points, List<Wall> walls, Collection<Piece> pieces) {
		double extent = 0;
		predict(points, walls);
		for (Piece piece : pieces) {
			Curve c = piece.curve();
			for (double t : new double[] { c.min(), c.max() }) {
				if (Double.isFinite(t)) {
					Vec p = c.at(t);
					extent = Math.max(extent, Math.max(Math.abs(p.x()), Math.abs(p.y())));
				}
			}
			if (!Double.isFinite(c.max())) {
				consume(c, c.axis(), piece.right(), piece.left());
			}
			if (!Double.isFinite(c.min())) {
				consume(c, mul(c.axis(), -1), piece.left(), piece.right());
			}
		}
		if (!expected.isEmpty()) {
			throw new VoronoiConstructionException("Missing exterior contacts " + expected.keySet());
		}
		return extent;
	}
}
