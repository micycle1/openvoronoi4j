package com.github.micycle1.openvoronoi4j.internal.discovery;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import org.locationtech.jts.geom.Triangle;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.numeric.Directions;

/**
 * Dual of the real triangles, with one shared endpoint object per empty circle.
 * Adjacent circles whose centres round to the same coordinate share it too, so
 * that no emitted edge has zero length.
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
	private final boolean[] flat;

	public PointDual(List<Vec> points) {
		this(points, null);
	}

	/**
	 * @param directions if present, points on a line up to rounding are collinear
	 */
	public PointDual(List<Vec> points, Directions directions) {
		this.points = points;
		mesh = new Delaunay(points);
		parent = new int[mesh.triangleCapacity()];
		Arrays.fill(parent, -1);
		centers = new Vec[parent.length];
		flat = new boolean[parent.length];
		for (int t = 0; directions != null && t < flat.length; t++) {
			flat[t] = mesh.real(t) && flat(points.get(mesh.site(t, 0)), points.get(mesh.site(t, 1)), points.get(mesh.site(t, 2)), directions);
		}
		mesh.edges((a, b, left, right) -> {
			if (right >= 0 && !flat[left] && !flat[right] && mesh.cocircular(left, right)) {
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
				centers[t] = new Vec(Triangle.circumcentreDD(sites[i].coordinate(), sites[i + 1].coordinate(), sites[i + 2].coordinate()));
			}
		}
		contract();
	}

	// Vertices of a nearly regular polygon give distinct circumcentres that can
	// round alike. Contract the edge between them. The centre keeps its value, so
	// this creates no further coincidences and a single pass suffices.
	private void contract() {
		boolean[] changed = { false };
		mesh.edges((a, b, left, right) -> {
			if (left < 0 || right < 0 || flat[left] || flat[right]) {
				return;
			}
			int x = root(left), y = root(right);
			if (x != y && centers[x].equals(centers[y])) {
				merge(x, y);
				changed[0] = true;
			}
		});
		if (!changed[0]) {
			return;
		}
		// Sites a few ulps apart can lose their whole cell. A bounded cell needs
		// three sides.
		int[] sides = new int[points.size()];
		boolean[] unbounded = new boolean[sides.length];
		mesh.edges((a, b, left, right) -> {
			if (left < 0 || right < 0 || flat[left] || flat[right]) {
				unbounded[a] = unbounded[b] = true;
			} else if (root(left) != root(right)) {
				sides[a]++;
				sides[b]++;
			}
		});
		for (int i = 0; i < sides.length; i++) {
			if (!unbounded[i] && sides[i] < 3) {
				throw new VoronoiConstructionException("Cell of " + points.get(i) + " is below coordinate resolution");
			}
		}
	}

	private static boolean flat(Vec a, Vec b, Vec c, Directions directions) {
		Vec p = sub(b, a), q = sub(c, a);
		if (Math.abs(cross(p, q)) > 0x1p-30 * Math.max(dot(p, p), dot(q, q))) {
			return false;
		}
		Vec u = directions.of(a, b), v = directions.of(b, c), w = directions.of(c, a);
		return Directions.parallel(u, v) || Directions.parallel(v, w) || Directions.parallel(w, u);
	}

	// The circle of a flat triangle is a half-plane beyond its longest side.
	private boolean longest(int t, int a, int b) {
		if (t < 0 || !flat[t]) {
			return false;
		}
		for (int i = 0; i < 3; i++) {
			int c = mesh.site(t, i);
			if (c != a && c != b) {
				return dot(sub(points.get(a), points.get(c)), sub(points.get(b), points.get(c))) < 0;
			}
		}
		throw new IllegalStateException("Edge is not on this triangle");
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
			if (longest(right, a, b) || longest(left, a, b)) {
				return; // an intermediate point separates these
			}
			Vec start = right < 0 || flat[right] ? null : centers[root(right)];
			Vec end = left < 0 || flat[left] ? null : centers[root(left)];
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
