package com.github.micycle1.openvoronoi4j.pocket;

import java.util.*;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.medialaxis.*;
import com.github.micycle1.openvoronoi4j.topology.*;

/**
 * A sequence of maximal inscribed disks for each connected pocket. Use this
 * when you need individual circles, boundary contacts or common tangents. For
 * one continuous polyline per simple polygon see {@link SpiralToolPath}.
 *
 * <pre>{@code
 * var plan = MedialAxisPocket.of(domain.medialAxis(), 0.5);
 * for (var component : plan.components()) {
 * 	var seed = component.seed();
 * 	for (var step : component.steps()) {
 * 		if (step.restart()) {
 * 			// Resume at step.from() after the previous branch ended.
 * 		}
 * 		System.out.println(step.to().center());
 * 	}
 * }
 * }</pre>
 *
 * @param components in input axis order, including isolated seeds after pruning
 */
public record MedialAxisPocket(List<Component> components) {
	public MedialAxisPocket {
		components = List.copyOf(components);
	}

	/**
	 * Walks each component depth first from its largest disk. Every retained
	 * analytic piece is visited once, including cycles around islands. Ends a step
	 * at every piece boundary and subdivides longer moves by cut width. A pruned
	 * axis visits only the retained parts of the pocket.
	 *
	 * @param axis     full or pruned medial axis
	 * @param stepOver maximum cut width in input units, excluding the seed
	 * @throws IllegalArgumentException for a nonpositive or nonfinite width, a step
	 *                                  too small to resolve or more than a million
	 *                                  steps per component
	 */
	public static MedialAxisPocket of(MedialAxis axis, double stepOver) {
		AxisWalk.checkStep(stepOver);
		return new MedialAxisPocket(axis.components().stream().map(c -> walk(c, stepOver)).toList());
	}

	/**
	 * The seed is the initial disk, before any advances. A fully pruned component
	 * has a seed and no steps.
	 * 
	 * @param seed  largest retained disk
	 * @param steps advances in traversal order
	 */
	public record Component(InscribedDisk seed, List<Step> steps) {
		public Component {
			Objects.requireNonNull(seed);
			steps = List.copyOf(steps);
		}
	}

	/**
	 * An advance along one medial edge. At a convex corner the last disk has radius
	 * zero. The tangents describe the two disks geometrically. Check them against
	 * the outline before using them as motion segments, especially on a curved
	 * bisector.
	 *
	 * @param from    disk to advance from
	 * @param to      next disk
	 * @param restart true when the preceding advance ended elsewhere, so the caller
	 *                must first reposition to {@code from}
	 */
	public record Step(InscribedDisk from, InscribedDisk to, boolean restart) {
		/** Distance between centres plus the signed change in radius. */
		public double cutWidth() {
			return width(from, to.center(), to.radius());
		}

		/**
		 * External common tangents in left then right order relative to the advance.
		 * Returns an empty list if rounding or containment leaves no distinct pair.
		 */
		public List<Tangent> tangents() {
			Vec a = from.center(), b = to.center();
			double d = a.distance(b);
			double cos = (from.radius() - to.radius()) / d;
			if (!(Math.abs(cos) < 1)) {
				return List.of();
			}
			double sin = Math.sqrt((1 - cos) * (1 + cos));
			double x = (b.x() - a.x()) / d, y = (b.y() - a.y()) / d;
			return List.of(tangent(x * cos - y * sin, y * cos + x * sin), tangent(x * cos + y * sin, y * cos - x * sin));
		}

		private Tangent tangent(double x, double y) {
			return new Tangent(touch(from, x, y), touch(to, x, y));
		}

		private static Vec touch(InscribedDisk disk, double x, double y) {
			return new Vec(disk.center().x() + x * disk.radius(), disk.center().y() + y * disk.radius());
		}
	}

	/**
	 * One common tangent segment.
	 * 
	 * @param start contact on the old disk
	 * @param end   contact on the new disk
	 */
	public record Tangent(Vec start, Vec end) {
	}

	private static Component walk(MedialComponent component, double limit) {
		var steps = new ArrayList<Step>();
		var seed = component.largestDisk();
		var previous = seed;
		for (HalfEdge h : AxisWalk.fromPeak(component)) {
			Vertex source = h.source().orElseThrow();
			var from = new InscribedDisk(source.point(), source.clearance(), source.contacts());
			Edge edge = h.edge();
			var clearance = edge.clearance();
			Vertex target = h.target().orElseThrow();
			if (width(from, target.point(), target.clearance()) / limit > 1_000_000 - steps.size()) {
				throw new IllegalArgumentException("More than a million advances. Increase the step-over.");
			}
			double u = 0;
			while (u < 1) {
				if (steps.size() >= 1_000_000) {
					throw new IllegalArgumentException("More than a million advances. Increase the step-over.");
				}
				double lo = u, hi = 1;
				// Keep a feasible lower bound. Accept the endpoint directly
				// for the final, possibly shorter, advance on this piece.
				double next = 1;
				while (true) {
					double t = AxisWalk.parameter(h, next);
					if (width(from, edge.pointAt(t), clearance.at(t)) <= limit) {
						lo = next;
					} else {
						hi = next;
					}
					double mid = (lo + hi) / 2;
					if (mid == lo || mid == hi) {
						break;
					}
					next = mid;
				}
				double t = AxisWalk.parameter(h, lo);
				var to = new InscribedDisk(edge.pointAt(t), clearance.at(t), edge.contacts(t));
				if (lo == u || to.center().equals(from.center()) && lo < 1) {
					throw new IllegalArgumentException("Step-over below coordinate resolution");
				}
				steps.add(new Step(from, to, !previous.center().equals(from.center())));
				previous = to;
				from = to;
				u = lo;
			}
		}
		return new Component(seed, steps);
	}

	private static double width(InscribedDisk from, Vec center, double radius) {
		return from.center().distance(center) + (radius - from.radius());
	}
}
