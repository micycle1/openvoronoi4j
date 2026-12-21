package com.github.micycle1.openvoronoi4j.internal.construction;

import java.util.*;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Label;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Piece;
import com.github.micycle1.openvoronoi4j.topology.Edge;

/**
 * Sew the boundary of an edit by balancing incoming and outgoing cell labels.
 * A removed edge contributes the reverse of its original incidence. Thus an
 * unchanged endpoint cancels, and the remaining incidences must close in pairs
 * for each oriented cell. The earliest endpoint wins, preserving existing
 * vertices first, then the crossings on retained curves.
 */
final class Events {
	private static final class Event {
		Vec point;
		Label first, second, third;
		boolean fixed;

		void include(Label l) {
			if (first == null) {
				first = l;
			} else if (!first.equals(l)) {
				if (second == null) {
					second = l;
				} else if (third == null && !second.equals(l)) {
					third = l;
				}
			}
		}

		final int order;
		Event parent = this;

		Event(Vec point, int order) {
			this.point = point;
			this.order = order;
		}

		Event root() {
			if (parent != this) {
				parent = parent.root();
			}
			return parent;
		}

		void join(Event other) {
			Event a = root(), b = other.root();
			if (a == b) {
				return;
			}
			if (a.fixed && b.fixed) {
				throw new VoronoiConstructionException("Edit would merge two existing vertices");
			}
			if (a.order < b.order) {
				b.parent = a;
			} else {
				a.parent = b;
			}
		}
	}

	private final Frontier frame;

	Events(Frontier frame) {
		this.frame = frame;
	}

	private final Map<Vec, Event> events = new HashMap<>();
	private final Map<Label, Map<Event, Integer>> balance = new LinkedHashMap<>();

	private void endpoint(Vec p, Label out, Label in) {
		if (p == null) {
			return;
		}
		Event e = events.computeIfAbsent(p, k -> new Event(k, events.size()));
		balance.computeIfAbsent(out, k -> new LinkedHashMap<>()).merge(e, 1, Integer::sum);
		balance.computeIfAbsent(in, k -> new LinkedHashMap<>()).merge(e, -1, Integer::sum);
	}

	void remove(Piece p) {
		endpoint(p.start(), p.right(), p.left());
		endpoint(p.end(), p.left(), p.right());
	}

	void join(List<Piece> pieces) {
		for (Event old : events.values()) {
			old.fixed = true;
		}
		for (Piece p : pieces) {
			endpoint(p.start(), p.left(), p.right());
			endpoint(p.end(), p.right(), p.left());
		}
		for (var cell : balance.values()) {
			List<Event> starts = new ArrayList<>(), ends = new ArrayList<>();
			cell.forEach((event, count) -> {
				for (int i = 0; i < Math.abs(count); i++) {
					(count > 0 ? starts : ends).add(event);
				}
			});
			if (starts.size() != ends.size()) {
				throw new VoronoiConstructionException("Unbalanced cell in edit");
			}
			pair(starts, ends);
		}
		for (Piece p : pieces) {
			include(p.start(), p);
			include(p.end(), p);
		}
		for (Event e : events.values()) {
			if (e.parent == e && !e.fixed && e.third != null) {
				e.point = Frontier.refine(List.of(frame.generator(e.first), frame.generator(e.second), frame.generator(e.third)), e.point);
			}
		}
		pieces.replaceAll(this::resolve);
	}

	// Incoming and outgoing ends of a cell have the same multiset of
	// positions. Partition both lists by the same coordinate rank. Switch
	// axes within each block to handle equal projections. A split must
	// separate both lists at the same rank, without a distance threshold.
	private static void pair(List<Event> starts, List<Event> ends) {
		int n = starts.size();
		if (n == 0) {
			return;
		}
		if (n == 1) {
			starts.get(0).join(ends.get(0));
			return;
		}
		double minX = Double.POSITIVE_INFINITY, minY = minX, maxX = -minX, maxY = -minX;
		for (Event event : starts) {
			minX = Math.min(minX, event.point.x());
			maxX = Math.max(maxX, event.point.x());
			minY = Math.min(minY, event.point.y());
			maxY = Math.max(maxY, event.point.y());
		}
		boolean x = maxX - minX >= maxY - minY;
		Comparator<Event> order = Comparator.comparingDouble(e -> x ? e.point.x() : e.point.y());
		starts.sort(order);
		ends.sort(order);
		int split = 0;
		double gap = 0;
		for (int i = 1; i < n; i++) {
			Vec a = starts.get(i - 1).point, b = starts.get(i).point;
			double step = x ? b.x() - a.x() : b.y() - a.y();
			if (step > gap && order.compare(starts.get(i - 1), ends.get(i)) < 0
					&& order.compare(ends.get(i - 1), starts.get(i)) < 0) {
				gap = step;
				split = i;
			}
		}
		if (split == 0) {
			if (starts.get(0) != starts.get(n - 1) && ends.get(0) != ends.get(n - 1)) {
				throw new VoronoiConstructionException("Ambiguous ordering of cell endpoints");
			}
			// Multiple incidences at the very same event.
			for (int i = 0; i < n; i++) {
				starts.get(i).join(ends.get(i));
			}
			return;
		}
		pair(starts.subList(0, split), ends.subList(0, split));
		pair(starts.subList(split, n), ends.subList(split, n));
	}

	private void include(Vec point, Piece p) {
		if (point == null) {
			return;
		}
		Event e = events.get(point).root();
		e.include(p.left());
		e.include(p.right());
		if (!e.fixed && p.role() == Edge.Role.GENERATOR) {
			e.point = point;
			e.fixed = true;
		}
	}

	private Piece resolve(Piece p) {
		Vec start = p.start() == null ? null : events.get(p.start()).root().point;
		Vec end = p.end() == null ? null : events.get(p.end()).root().point;
		if (start == p.start() && end == p.end()) {
			return p;
		}
		Curve c = p.curve();
		Vec o = c.origin(), u = c.axis(), q = c.quadratic();
		double a = start == p.start() ? c.min() : Frontier.parameter(o, u, q, start);
		double b = end == p.end() ? c.max() : Frontier.parameter(o, u, q, end);
		if (a < b) {
			c = c instanceof Curve.Line ? new Curve.Line(o, u, a, b) : new Curve.Parabola(o, u, q, a, b);
		}
		return new Piece(c, p.role(), p.left(), p.right(), start, end);
	}
}
