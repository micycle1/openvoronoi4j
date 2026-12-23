package com.github.micycle1.openvoronoi4j.medialaxis;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.medialaxis.pruning.*;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.topology.*;

/**
 * Peels the trees hanging off protected vertices. A path becomes eligible only
 * after every outward path was removed. No competing removals can approach a
 * path from both ends, so a FIFO queue suffices even for ties.
 */
final class AxisPruner {
	private static final class End {
		final Set<Path> links = new LinkedHashSet<>();
		boolean pinned;
		double inheritedLength;
		double inheritedErosion;

		boolean eligible() {
			return !pinned && links.size() == 1;
		}
	}

	private static final class Path {
		final End start, end;
		final List<HalfEdge> pieces;

		private Path(End start, End end, List<HalfEdge> pieces) {
			this.start = start;
			this.end = end;
			this.pieces = pieces;
		}

		static void connect(End start, End end, List<HalfEdge> pieces) {
			Path path = new Path(start, end, pieces);
			start.links.add(path);
			end.links.add(path);
		}

		List<HalfEdge> from(End tip) {
			if (tip == start) {
				return pieces;
			}
			var reverse = new ArrayList<HalfEdge>(pieces.size());
			for (int i = pieces.size() - 1; i >= 0; i--) {
				reverse.add(pieces.get(i).twin());
			}
			return reverse;
		}
	}

	private final PruningStrategy strategy;
	private final PruningMode mode;
	private final Set<Edge> removed = new HashSet<>();

	AxisPruner(PruningStrategy strategy, PruningMode mode) {
		this.strategy = Objects.requireNonNull(strategy);
		this.mode = Objects.requireNonNull(mode);
	}

	List<Edge> retain(MedialAxis axis) {
		for (MedialComponent component : axis.components()) {
			peel(component);
		}
		return axis.edges().stream().filter(e -> !removed.contains(e)).toList();
	}

	private void peel(MedialComponent component) {
		Vertex peak = component.peak();
		Map<MedialNode, End> ends = new LinkedHashMap<>();
		for (MedialNode node : component.nodes()) {
			var end = new End();
			end.pinned = node.vertex() == peak;
			ends.put(node, end);
		}
		for (MedialBranch branch : component.branches()) {
			End start = ends.get(branch.start());
			End end = ends.get(branch.end());
			if (branch.isOnCycle()) {
				start.pinned = end.pinned = true;
				continue;
			}
			// A maximum can be an intermediate vertex after contraction.
			// Split only the working path, never the original geometry.
			List<HalfEdge> pieces = branch.path();
			for (int i = 1; i < pieces.size(); i++) {
				if (pieces.get(i).source().orElseThrow() == peak) {
					End anchor = new End();
					anchor.pinned = true;
					Path.connect(start, anchor, pieces.subList(0, i));
					start = anchor;
					pieces = pieces.subList(i, pieces.size());
					break;
				}
			}
			Path.connect(start, end, pieces);
		}

		var queue = new ArrayDeque<End>();
		ends.values().stream().filter(End::eligible).forEach(queue::add);
		while (!queue.isEmpty()) {
			End tip = queue.remove();
			Path path = tip.links.iterator().next();
			End parent = tip == path.start ? path.end : path.start;
			BranchMetrics metrics = measure(path.from(tip), tip);
			if (!strategy.shouldPrune(metrics)) {
				continue;
			}
			tip.links.clear();
			parent.links.remove(path);
			for (HalfEdge h : path.pieces) {
				removed.add(h.edge());
			}
			parent.inheritedLength = Math.max(parent.inheritedLength, metrics.accumulatedLength());
			parent.inheritedErosion = Math.max(parent.inheritedErosion, metrics.erosionThickness());
			if (mode == PruningMode.HIERARCHICAL && parent.eligible()) {
				queue.add(parent);
			}
		}
	}

	private static BranchMetrics measure(List<HalfEdge> path, End tip) {
		double length = path.stream().mapToDouble(h -> h.edge().length()).sum();
		double min = Double.POSITIVE_INFINITY, max = 0, angle = 0;
		for (HalfEdge h : path) {
			var profile = h.edge().clearance();
			min = Math.min(min, profile.minimum());
			max = Math.max(max, profile.maximum());
			angle = Math.max(angle, opening(h.edge()));
		}
		double tipRadius = path.get(0).source().orElseThrow().clearance();
		double attachmentRadius = path.get(path.size() - 1).target().orElseThrow().clearance();
		double local = Math.max(0, length + (tipRadius - attachmentRadius));
		return new BranchMetrics(path, length, min, max, angle, length + tip.inheritedLength, local + tip.inheritedErosion);
	}

	// Use the two incident features only. At a junction Vertex.contacts()
	// also contains contacts belonging to other branches.
	private static double opening(Edge edge) {
		Curve c = edge.curve();
		if (c instanceof Curve.Parabola p) {
			// With focal length f the half-angle has tangent 2f / |t|.
			double t = clampToCurve(c, -p.shift()) + p.shift();
			return 2 * Math.atan2(0.5 / norm(c.quadratic()), Math.abs(t));
		}
		if (edge.firstFeature() instanceof Feature.Point a && edge.secondFeature().orElseThrow() instanceof Feature.Point b) {
			// A point pair subtends its largest angle closest to the midpoint.
			double center = dot(sub(a.position(), c.origin()), c.axis());
			return 2 * Math.atan2(a.position().distance(b.position()) / 2, Math.abs(clampToCurve(c, center) - center));
		}
		Vec a = inwardNormal(edge.leftCell().orElseThrow());
		Vec b = inwardNormal(edge.rightCell().orElseThrow());
		return Math.atan2(Math.abs(cross(a, b)), dot(a, b));
	}

	private static double clampToCurve(Curve c, double t) {
		return Math.max(c.min(), Math.min(c.max(), t));
	}

	private static Vec inwardNormal(Cell cell) {
		SegmentSite segment = ((Feature.Segment) cell.feature()).site();
		Vec n = normal(unit(sub(segment.b(), segment.a())));
		return cell.side() == Cell.Side.LEFT ? n : mul(n, -1);
	}
}
