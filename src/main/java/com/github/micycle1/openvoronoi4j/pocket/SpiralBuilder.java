package com.github.micycle1.openvoronoi4j.pocket;

import java.util.*;

import org.locationtech.jts.algorithm.CGAlgorithmsDD;

import com.github.micycle1.openvoronoi4j.clearance.ClearanceProfile;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.numeric.Vectors;
import com.github.micycle1.openvoronoi4j.medialaxis.MedialComponent;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.topology.*;

// Adapted from jOpenVoronoi's linearized Held and de Lorenzo spiral.
// One builder per component. The two impulse passes mutate the discrete
// tree only, never the analytic diagram.
final class SpiralBuilder {
	private final PolygonDiagram domain;
	private final MedialComponent component;
	private final double maxStepOver, samplingLength, smoothing, epsilon, tolerance;
	private final int maxLaps;
	private final boolean retain;
	private List<List<Vec>> turns = List.of();

	SpiralBuilder(PolygonDiagram domain, SpiralToolPath.Options options, MedialComponent component) {
		this.domain = domain;
		this.component = component;
		maxStepOver = options.stepOver();
		smoothing = options.smoothing();
		tolerance = options.tolerance();
		maxLaps = options.maxLaps();
		retain = options.retainConstruction();
		samplingLength = options.samplingLength();
		epsilon = Math.max(resolution(component), Math.min(component.largestDisk().radius(), Math.min(maxStepOver, samplingLength)) * 1e-10);
	}

	// Far from the origin a length relative to the step-over can be finer than
	// the coordinates themselves. The tree reaches every convex corner, so its
	// vertices bound the outline.
	private static double resolution(MedialComponent component) {
		double max = 0;
		for (var branch : component.branches()) {
			for (HalfEdge h : branch.path()) {
				max = Math.max(max, Math.max(magnitude(h.source().orElseThrow().point()), magnitude(h.target().orElseThrow().point())));
			}
		}
		return resolution(max);
	}

	/** Allowance for a few rounding errors at this coordinate magnitude. */
	static double resolution(double magnitude) {
		return 4 * Math.ulp(magnitude);
	}

	static double magnitude(Vec p) {
		return Math.max(Math.abs(p.x()), Math.abs(p.y()));
	}

	SpiralToolPath.Component build() {
		if (component.cycleRank() != 0) {
			throw new IllegalArgumentException("Spirals require a medial tree");
		}
		var order = AxisWalk.fromPeak(component);
		for (HalfEdge h : order) {
			if (h.source().orElseThrow().point().distance(h.target().orElseThrow().point()) > 2 * maxStepOver * maxLaps) {
				throw new IllegalArgumentException("Requested step-over requires more than " + maxLaps + " laps");
			}
		}
		DiscreteNode root = buildTree(order);
		sortChildrenByEmbedding(root);
		List<DiscreteEdge> edges = depthFirstEdges(root);
		propagate(edges);
		double count = Math.max(1, Math.ceil(root.height / maxStepOver));
		if (count > maxLaps) {
			throw new IllegalArgumentException("Requested step-over requires " + count + " laps");
		}
		int m = (int) count;
		List<List<Vec>> fronts = new ArrayList<>();
		if (retain) {
			for (int i = 0; i <= m; i++) {
				fronts.add(wavefront(edges, i / (double) m));
			}
		}
		List<TreePosition> boundary = new ArrayList<>();
		List<TreePosition> connected = buildSpiral(edges, m, boundary);
		List<Vec> raw = toPoints(connected);
		List<Vec> points = smoothing > 0 ? new SpiralSpline(connected, maxStepOver, smoothing, tolerance).fit(boundary, this::hasCrossings, raw) : raw;
		// Successful spline candidates have already passed the intersection test.
		if (points == raw && hasCrossings(raw)) {
			throw new IllegalStateException("Spiral crosses itself or the boundary. Try a finer step-over.");
		}
		return new SpiralToolPath.Component(points, raw, m, turns, fronts);
	}

	private DiscreteNode buildTree(List<HalfEdge> order) {
		Map<Vertex, DiscreteNode> nodes = new IdentityHashMap<>();
		Vertex peak = order.get(0).source().orElseThrow();
		DiscreteNode root = vertexNode(peak);
		nodes.put(peak, root);
		for (HalfEdge h : order) {
			DiscreteNode parent = nodes.get(h.source().orElseThrow());
			Vertex end = h.target().orElseThrow();
			Edge e = h.edge();
			// Also bound the motion of each foot on the boundary. On a
			// parabola equal parameter steps need not have equal length.
			int n = Math.max(e.curve() instanceof Curve.Parabola ? 10 : 1, (int) Math.min(512, Math.ceil(e.length() / samplingLength)));
			var clearance = e.clearance();
			var prev = sample(h, 0);
			for (int i = 1; i <= n; i++) {
				var next = sample(h, (double) i / n);
				parent = refine(h, clearance, parent, prev, next, 0);
				prev = next;
			}
			nodes.put(end, parent);
		}
		root = balance(root);
		attachClearanceLeaves(root);
		return root;
	}

	private record Sample(double u, Vec point, Vec a, Vec b) {
	}

	private Sample sample(HalfEdge h, double u) {
		Edge e = h.edge();
		Vec p = e.pointAt(AxisWalk.parameter(h, u));
		return new Sample(u, p, e.firstFeature().contact(p), e.secondFeature().orElseThrow().contact(p));
	}

	private DiscreteNode refine(HalfEdge h, ClearanceProfile clearance, DiscreteNode parent, Sample a, Sample b, int depth) {
		double limit = samplingLength + epsilon;
		if (a.point.distance(b.point) > limit || a.a.distance(b.a) > limit || a.b.distance(b.b) > limit) {
			if (depth >= 16) {
				throw new IllegalArgumentException("Unable to resolve medial samples at this step-over");
			}
			Sample mid = sample(h, (a.u + b.u) / 2);
			var node = refine(h, clearance, parent, a, mid, depth + 1);
			return refine(h, clearance, node, mid, b, depth + 1);
		}
		DiscreteNode child;
		if (b.u == 1) {
			child = vertexNode(h.target().orElseThrow());
		} else {
			child = new DiscreteNode();
			child.point = b.point;
			child.clearance = clearance.at(AxisWalk.parameter(h, b.u));
			addTouchPoints(child.touchPoints, List.of(b.a, b.b));
		}
		return connectOrMerge(parent, child, h.edge());
	}

	private DiscreteNode vertexNode(Vertex v) {
		DiscreteNode node = new DiscreteNode();
		node.point = v.point();
		node.clearance = v.clearance();
		addTouchPoints(node.touchPoints, v.contacts());
		return node;
	}

	private DiscreteNode connectOrMerge(DiscreteNode parent, DiscreteNode child, Edge generator) {
		double len = distance(parent.point, child.point);

		if (len <= epsilon) {
			addTouchPoints(parent.touchPoints, child.touchPoints);
			return parent;
		}
		link(parent, child, generator);
		return child;
	}

	// The tree centre is halfway along a weighted diameter. Two farthest-point
	// sweeps suffice. Include the clearance lines at both ends.
	private DiscreteNode balance(DiscreteNode root) {
		DiscreteNode end = farthest(root);
		reroot(end);
		DiscreteNode other = farthest(end);
		double remaining = (other.distanceFromRoot + end.clearance + other.clearance) / 2 - other.clearance;
		while (other.parent != null && remaining >= other.parentEdge.length - epsilon) {
			remaining -= other.parentEdge.length;
			other = other.parent;
		}
		if (remaining <= epsilon || other.parent == null) {
			reroot(other);
			return other;
		}

		// Split a chord, projecting the new centre onto both generating sites
		// so that the root has its own clearance lines, including the lap seam.
		DiscreteEdge chord = other.parentEdge;
		DiscreteNode parent = other.parent;
		DiscreteNode center = new DiscreteNode();
		center.point = interpolate(other.point, parent.point, remaining / chord.length);
		Vec a = chord.generator.firstFeature().contact(center.point);
		Vec b = chord.generator.secondFeature().orElseThrow().contact(center.point);
		addTouchPoints(center.touchPoints, List.of(a, b));
		center.clearance = Math.min(distance(center.point, a), distance(center.point, b));
		parent.children.remove(chord);
		reroot(parent);
		link(center, parent, chord.generator);
		link(center, other, chord.generator);
		return center;
	}

	private DiscreteNode farthest(DiscreteNode root) {
		root.distanceFromRoot = 0;
		DiscreteNode best = root;
		for (DiscreteEdge e : depthFirstEdges(root)) {
			e.child.distanceFromRoot = e.parent.distanceFromRoot + e.length;
			if (e.child.distanceFromRoot + e.child.clearance > best.distanceFromRoot + best.clearance) {
				best = e.child;
			}
		}
		return best;
	}

	private void reroot(DiscreteNode node) {
		DiscreteEdge edge = node.parentEdge;
		node.parent = null;
		node.parentEdge = null;
		while (edge != null) {
			DiscreteNode parent = edge.parent;
			DiscreteEdge next = parent.parentEdge;
			parent.children.remove(edge);
			link(node, parent, edge.generator);
			node = parent;
			edge = next;
		}
	}

	private void link(DiscreteNode parent, DiscreteNode child, Edge generator) {
		DiscreteEdge edge = new DiscreteEdge();
		edge.parent = parent;
		edge.child = child;
		edge.generator = generator;
		edge.length = distance(parent.point, child.point);
		edge.to = edge.length;
		child.parent = parent;
		child.parentEdge = edge;
		parent.children.add(edge);
	}

	private void attachClearanceLeaves(DiscreteNode root) {
		List<DiscreteNode> nodes = new ArrayList<>();
		nodes.add(root);
		for (DiscreteEdge e : depthFirstEdges(root)) {
			nodes.add(e.child);
		}
		for (DiscreteNode center : nodes) {
			for (Vec tp : center.touchPoints) {
				if (distance(center.point, tp) > epsilon) {
					DiscreteNode leaf = new DiscreteNode();
					leaf.point = tp;
					link(center, leaf, null);
				}
			}
		}
	}

	// -------------------------------------------------------------------------
	// Tree ordering / height / times
	// -------------------------------------------------------------------------

	private void sortChildrenByEmbedding(DiscreteNode root) {
		Deque<DiscreteNode> stack = new ArrayDeque<>();
		stack.push(root);

		while (!stack.isEmpty()) {
			DiscreteNode node = stack.pop();

			if (node.children.size() > 1) {
				if (node.parent == null) {
					for (DiscreteEdge e : node.children) {
						e.sortKey = angleOf(node.point, e.child.point);
					}
				} else {
					final double base = angleOf(node.point, node.parent.point);
					for (DiscreteEdge e : node.children) {
						e.sortKey = ccwDelta(base, angleOf(node.point, e.child.point));
					}
				}
				node.children.sort(Comparator.comparingDouble(e -> e.sortKey));
			}

			for (DiscreteEdge e : node.children) {
				stack.push(e.child);
			}
		}

		// Put a root clearance line first. It is traversed at both ends
		// of every lap. Cutting the order on an MA branch would split a subtree.
		for (int i = 0; i < root.children.size(); i++) {
			if (root.children.get(i).generator == null) {
				Collections.rotate(root.children, -i);
				return;
			}
		}
		throw new IllegalStateException("Medial tree has no root clearance line");
	}

	private List<DiscreteEdge> depthFirstEdges(DiscreteNode root) {
		List<DiscreteEdge> order = new ArrayList<>();
		Deque<DiscreteNode> stack = new ArrayDeque<>();
		stack.push(root);
		while (!stack.isEmpty()) {
			DiscreteNode node = stack.pop();
			if (node.parentEdge != null) {
				order.add(node.parentEdge);
			}
			for (int i = node.children.size() - 1; i >= 0; i--) {
				stack.push(node.children.get(i).child);
			}
		}
		return order;
	}

	/**
	 * Propagate an impulse over the active part [from, to] of each edge. Initially
	 * this is the whole tree. For the second propagation the ends are clipped to
	 * the first and last spiral laps (EuroCG 2017, section 5).
	 */
	private void propagate(List<DiscreteEdge> edges) {
		for (DiscreteEdge e : edges) {
			e.parent.height = 0;
		}
		for (int i = edges.size() - 1; i >= 0; i--) {
			DiscreteEdge e = edges.get(i);
			e.parent.height = Math.max(e.parent.height, e.to - e.from + e.child.height);
		}
		for (DiscreteEdge e : edges) {
			double length = e.to - e.from;
			double height = e.child.height;
			e.child.time = height == 0 ? 1 : (length + e.parent.time * height) / (length + height);
		}
	}

	private List<Vec> wavefront(List<DiscreteEdge> edges, double time) {
		List<Vec> points = new ArrayList<>();
		for (DiscreteEdge e : edges) {
			if (e.active(time)) {
				appendPoint(points, e.at(time).point);
			}
		}
		appendPoint(points, points.get(0));
		return points;
	}

	/**
	 * Assign each corner its fractional distance around a closed wavefront. A
	 * single active edge represents every leaf below it. In reverse DFS order the
	 * first child supplies the earliest candidate on each trunk.
	 */
	private void assignPhases(List<DiscreteEdge> edges, double time, boolean first) {
		Vec seam = edges.get(0).at(time).point;
		Vec previous = seam;
		double length = 0;
		for (DiscreteEdge e : edges) {
			if (e.active(time)) {
				Vec corner = e.at(time).point;
				length += distance(previous, corner);
				previous = corner;
			}
			e.phase = length;
		}
		length += distance(previous, seam);
		for (int i = edges.size() - 1; i >= 0; i--) {
			DiscreteEdge e = edges.get(i);
			if (e.child.time < time) {
				e.phase = e.child.children.get(0).phase;
			} else {
				e.phase = length > epsilon ? e.phase / length : 0;
			}
			if (first) {
				e.firstPhase = e.phase;
			}
		}
	}

	private List<TreePosition> buildSpiral(List<DiscreteEdge> edges, int m, List<TreePosition> boundary) {
		DiscreteEdge seam = edges.get(0);
		assignPhases(edges, 1.0 / m, true);
		assignPhases(edges, 1, false);

		// Stop at the first candidate on a shared edge. All its descendants
		// start from the same corner. Limit the time to the outer candidate
		// to (m - 1)/m, so each of the m - 1 intervening steps fits the budget.
		for (DiscreteEdge e : edges) {
			DiscreteEdge parent = e.parent.parentEdge;
			if (parent != null && parent.firstReached) {
				e.firstPhase = parent.firstPhase;
			}
			double firstTime = e.firstPhase / m;
			double lastTime = (m - 1 + Math.min(e.firstPhase, e.phase)) / m;
			boolean pastLast = parent != null && parent.lastReached;
			e.firstReached = firstTime <= e.child.time;
			e.lastReached = pastLast || lastTime <= e.child.time;
			double firstOffset = e.offset(firstTime);
			e.to = pastLast ? 0 : e.offset(lastTime);
			e.from = firstOffset;
		}

		// Emit each corner once, in embedding order, even when thousands of
		// clearance lines share part of the same branch.
		List<List<TreePosition>> laps = new ArrayList<>(m);
		for (int i = 0; i < m; i++) {
			List<TreePosition> lap = new ArrayList<>();
			TreePosition start = seam.position(seam.length * i / m);
			start.inner = i == 0 ? start : laps.get(i - 1).get(0);
			lap.add(start);
			laps.add(lap);
		}
		TreePosition endPoint = seam.position(seam.length);
		endPoint.inner = laps.get(m - 1).get(0);
		// Treat the boundary as a stationary outer turn. Its two copies
		// of the seam point correspond to opposite ends of the last lap.
		boundary.add(endPoint);
		if (m > 1) {
			propagate(edges);
		}
		for (int j = 1; j < edges.size(); j++) {
			DiscreteEdge e = edges.get(j);
			if (m == 1) {
				if (e.to > 0 && e.lastReached) {
					addCorner(laps, 0, e.position(e.to));
				}
			} else if (e.to > e.from) {
				int start = (int) Math.ceil(e.parent.time * (m - 1));
				int end = (int) Math.ceil(e.child.time * (m - 1));
				for (int i = start; i < end; i++) {
					addCorner(laps, i, e.at(i / (double) (m - 1)));
				}
				if (e.lastReached) {
					addCorner(laps, m - 1, e.position(e.to));
				}
			}
			if (smoothing > 0 && e.child.children.isEmpty()) {
				TreePosition contact = e.position(e.length);
				contact.inner = last(laps.get(m - 1));
				boundary.add(contact);
			}
		}
		for (int i = 0; i < m; i++) {
			laps.get(i).add(i + 1 < m ? laps.get(i + 1).get(0) : endPoint);
		}
		TreePosition close = seam.position(seam.length);
		close.inner = endPoint;
		boundary.add(close);
		if (retain) {
			turns = toPointChains(laps);
		}
		return connectLaps(laps);
	}

	// In DFS order the previous turn has already reached this branch.
	// At a fork several successive corners can share the same inner corner.
	private static void addCorner(List<List<TreePosition>> laps, int i, TreePosition corner) {
		corner.inner = i == 0 ? laps.get(0).get(0) : last(laps.get(i - 1));
		laps.get(i).add(corner);
	}

	private static TreePosition last(List<TreePosition> lap) {
		return lap.get(lap.size() - 1);
	}

	// A distance budget alone cannot prevent two close turns from crossing.
	// Check segments (including against the input line sites), using bounding
	// boxes over contiguous subchains to skip distant parts of the spiral.
	private boolean hasCrossings(List<Vec> points) {
		SegmentRange index = new SegmentRange(points, 0, points.size() - 1);
		if (index.crossesItself(points)) {
			return true;
		}
		Vec end = points.get(points.size() - 1);

		for (var segment : domain.segments()) {
			var site = (SegmentSite) domain.diagram().site(segment.siteId());
			int limit = points.size() - 1;
			if (site.distance(end) <= epsilon) {
				limit--;
			}
			if (index.intersects(points, site.a(), site.b(), 0, limit)) {
				return true;
			}
		}
		return false;
	}

	private static final class SegmentRange {
		final int start, end;
		final SegmentRange left, right;
		double minX = Double.POSITIVE_INFINITY, minY = Double.POSITIVE_INFINITY;
		double maxX = Double.NEGATIVE_INFINITY, maxY = Double.NEGATIVE_INFINITY;

		SegmentRange(List<Vec> points, int start, int end) {
			this.start = start;
			this.end = end;
			if (end - start > 8) {
				int mid = (start + end) / 2;
				left = new SegmentRange(points, start, mid);
				right = new SegmentRange(points, mid, end);
				minX = Math.min(left.minX, right.minX);
				minY = Math.min(left.minY, right.minY);
				maxX = Math.max(left.maxX, right.maxX);
				maxY = Math.max(left.maxY, right.maxY);
			} else {
				left = right = null;
				for (int i = start; i <= end; i++) {
					Vec p = points.get(i);
					minX = Math.min(minX, p.x());
					minY = Math.min(minY, p.y());
					maxX = Math.max(maxX, p.x());
					maxY = Math.max(maxY, p.y());
				}
			}
		}

		/** Whether any two nonadjacent segments of this subchain meet. */
		boolean crossesItself(List<Vec> points) {
			if (left != null) {
				return left.crossesItself(points) || right.crossesItself(points) || left.crosses(points, right);
			}
			return crosses(points, this);
		}

		// Compare two subchains, this one first. Whole turns are rejected at once
		// where their boxes are disjoint.
		private boolean crosses(List<Vec> points, SegmentRange later) {
			if (minX > later.maxX || maxX < later.minX || minY > later.maxY || maxY < later.minY) {
				return false;
			}
			if (left != null && (later.left == null || end - start >= later.end - later.start)) {
				return left.crosses(points, later) || right.crosses(points, later);
			}
			if (later.left != null) {
				return crosses(points, later.left) || crosses(points, later.right);
			}
			for (int i = start; i < end; i++) {
				if (later.intersects(points, points.get(i), points.get(i + 1), i + 2, later.end)) {
					return true;
				}
			}
			return false;
		}

		boolean intersects(List<Vec> points, Vec a, Vec b, int from, int to) {
			if (end <= from || start >= to || Math.min(a.x(), b.x()) > maxX || Math.max(a.x(), b.x()) < minX || Math.min(a.y(), b.y()) > maxY
					|| Math.max(a.y(), b.y()) < minY) {
				return false;
			}
			if (left != null) {
				return left.intersects(points, a, b, from, to) || right.intersects(points, a, b, from, to);
			}
			for (int i = Math.max(start, from); i < Math.min(end, to); i++) {
				Vec c = points.get(i);
				Vec d = points.get(i + 1);
				if (Math.max(c.x(), d.x()) >= Math.min(a.x(), b.x()) && Math.min(c.x(), d.x()) <= Math.max(a.x(), b.x())
						&& Math.max(c.y(), d.y()) >= Math.min(a.y(), b.y()) && Math.min(c.y(), d.y()) <= Math.max(a.y(), b.y())
						&& side(a, b, c) * side(a, b, d) <= 0 && side(c, d, a) * side(c, d, b) <= 0) {
					return true;
				}
			}
			return false;
		}

		private static int side(Vec a, Vec b, Vec p) {
			return CGAlgorithmsDD.orientationIndex(a.x(), a.y(), b.x(), b.y(), p.x(), p.y());
		}
	}

	private List<List<Vec>> toPointChains(List<List<TreePosition>> chains) {
		List<List<Vec>> out = new ArrayList<>(chains.size());
		for (List<TreePosition> chain : chains) {
			out.add(toPoints(chain));
		}
		return out;
	}

	private List<Vec> toPoints(List<TreePosition> chain) {
		List<Vec> pts = new ArrayList<>(chain.size());
		for (TreePosition p : chain) {
			appendPoint(pts, p.point);
		}
		return pts;
	}

	private List<TreePosition> connectLaps(List<List<TreePosition>> laps) {
		List<TreePosition> out = new ArrayList<>();
		for (List<TreePosition> lap : laps) {
			for (TreePosition p : lap) {
				if (out.isEmpty() || Vectors.farther(out.get(out.size() - 1).point, p.point, epsilon)) {
					out.add(p);
				}
				p.index = out.size() - 1;
			}
		}
		return out;
	}

	private void appendPoint(List<Vec> out, Vec p) {
		if (out.isEmpty() || Vectors.farther(out.get(out.size() - 1), p, epsilon)) {
			out.add(p);
		}
	}

	// -------------------------------------------------------------------------
	// Geometry helpers
	// -------------------------------------------------------------------------

	private void addTouchPoints(List<Vec> target, List<Vec> pts) {
		outer: for (Vec p : pts) {
			for (Vec q : target) {
				if (distance(p, q) <= epsilon) {
					continue outer;
				}
			}
			target.add(p);
		}
	}

	private static double distance(Vec a, Vec b) {
		return a.distance(b);
	}

	private static Vec interpolate(Vec a, Vec b, double t) {
		return new Vec(a.x() + (b.x() - a.x()) * t, a.y() + (b.y() - a.y()) * t);
	}

	private static double angleOf(Vec from, Vec to) {
		return Math.atan2(to.y() - from.y(), to.x() - from.x());
	}

	private static double ccwDelta(double base, double angle) {
		double d = (angle - base) % (2 * Math.PI);
		return d < 0 ? d + 2 * Math.PI : d;
	}

	// -------------------------------------------------------------------------
	// Internal data
	// -------------------------------------------------------------------------

	private static class DiscreteNode {
		Vec point;
		double clearance;
		final List<Vec> touchPoints = new ArrayList<>();
		DiscreteNode parent;
		DiscreteEdge parentEdge;
		final List<DiscreteEdge> children = new ArrayList<>();

		double distanceFromRoot;
		double height;
		double time;
	}

	private static class DiscreteEdge {
		DiscreteNode parent;
		DiscreteNode child;
		Edge generator; // null for a clearance line
		double length;
		double sortKey;
		double firstPhase;
		double phase;
		boolean firstReached;
		boolean lastReached;
		double from;
		double to;

		boolean active(double time) {
			return time <= child.time && (time > parent.time || time == 0 && parent.parent == null);
		}

		double offset(double time) {
			if (time <= parent.time) {
				return from;
			}
			if (time >= child.time) {
				return to;
			}
			return from + (to - from) * ((time - parent.time) / (child.time - parent.time));
		}

		TreePosition at(double time) {
			return position(offset(time));
		}

		TreePosition position(double offset) {
			TreePosition p = new TreePosition();
			p.point = offset == 0 ? parent.point : offset == length ? child.point : interpolate(parent.point, child.point, offset / length);
			p.clearance = Math.max(0, Math.max(parent.clearance - offset, child.clearance - (length - offset)));
			return p;
		}
	}

	static final class TreePosition {
		TreePosition inner; // matching corner one lap inward
		int index; // position in the connected, deduplicated raw path
		Vec point;
		double clearance;
	}
}
