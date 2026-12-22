package com.github.micycle1.openvoronoi4j.internal.construction;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Label;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Piece;
import com.github.micycle1.openvoronoi4j.topology.Edge;

/**
 * Sew the boundary of an edit by balancing incoming and outgoing cell labels. A
 * removed edge contributes the reverse of its original incidence. Thus an
 * unchanged endpoint cancels, and the remaining incidences must close in pairs
 * for each oriented cell. The earliest endpoint wins, preserving existing
 * vertices first, then the crossings on retained curves.
 *
 * <p>
 * Around the centre of a nearly regular polygon many vertices lie within
 * rounding error of one another. Tracing omits spans that short, so their order
 * can be undecidable and the omitted span may have connected two existing
 * vertices. From the first such case on, every negligible edge met by an edit
 * is contracted. Other builds never contract anything.
 */
final class Events {
	private final class Event {
		Vec point;
		Label first, second, third;
		boolean fixed;
		// Set once negligible spans have been contracted here.
		boolean cluster;
		// Existing vertices here, by identity. Distinct ones can round alike.
		final List<Vec> old = new ArrayList<>(1);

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
		// Any cell here, to measure the distance to the nearest site.
		final Label cell;
		Event parent = this;

		Event(Vec point, int order, Label cell) {
			this.point = point;
			this.order = order;
			this.cell = cell;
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
				if (!mergeable(a.point, b.point, a.cell)) {
					throw new VoronoiConstructionException("Edit would merge two existing vertices");
				}
				a.cluster = true;
				frame.contractNegligible();
			}
			boolean first = a.fixed == b.fixed ? a.order < b.order : a.fixed;
			Event root = first ? a : b, child = first ? b : a;
			child.parent = root;
			root.cluster |= child.cluster;
		}
	}

	// Relative to the normalized extent. Observed errors reach 2^-42 for 200
	// sides and grow with the square of that number.
	private static final double RESOLUTION = 0x1p-36;
	// Relative to the distance to the nearest site. Vertices of a feature that is
	// itself tiny are as close to its sites as to each other. They are not noise.
	private static final double SEPARATION = 0x1p-20;
	// Vertices this close cannot be ordered, whatever is near them.
	private static final double UNORDERED = 0x1p-44;

	/** Whether the span between two vertices of a cell can only be noise. */
	private boolean negligible(Vec a, Vec b, Label cell) {
		double clearance = Math.abs(frame.generator(cell).distance(a));
		return within(a, b, Math.min(RESOLUTION * magnitude(a), SEPARATION * clearance));
	}

	/** Whether an edit that cannot tell two vertices apart may merge them. */
	private boolean mergeable(Vec a, Vec b, Label cell) {
		return within(a, b, UNORDERED * magnitude(a)) || negligible(a, b, cell);
	}

	private boolean within(Vec a, Vec b, double r) {
		return !frame.isSite(a) && !frame.isSite(b) && !farther(a, b, r);
	}

	private static double magnitude(Vec p) {
		return Math.max(1, Math.max(Math.abs(p.x()), Math.abs(p.y())));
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
		Event e = events.computeIfAbsent(p, k -> new Event(k, events.size(), out));
		balance.computeIfAbsent(out, k -> new LinkedHashMap<>()).merge(e, 1, Integer::sum);
		balance.computeIfAbsent(in, k -> new LinkedHashMap<>()).merge(e, -1, Integer::sum);
	}

	private Event existing(Vec p, Label cell) {
		Event e = events.computeIfAbsent(p, k -> new Event(k, events.size(), cell));
		if (e.old.stream().noneMatch(q -> q == p)) {
			e.old.add(p);
			e.fixed = true;
		}
		return e;
	}

	void remove(Piece p) {
		for (Vec end : new Vec[] { p.start(), p.end() }) {
			if (end != null) {
				existing(end, p.left());
			}
		}
		endpoint(p.start(), p.right(), p.left());
		endpoint(p.end(), p.left(), p.right());
	}

	private boolean findClusters(GraphView topology, Set<Edge> removed, List<Piece> pieces) {
		if (!frame.contractsNegligible()) {
			return false;
		}
		for (Piece p : pieces) {
			if (contractible(p)) {
				events.get(p.start()).root().cluster = true;
			}
		}
		for (Event e : events.values()) {
			for (Vec p : e.old) {
				for (Edge edge : topology.star(p)) {
					if (!removed.contains(edge) && contractible(topology.geometry(edge))) {
						e.root().cluster = true;
					}
				}
			}
		}
		return events.values().stream().anyMatch(e -> e.cluster);
	}

	private boolean contractible(Piece p) {
		Vec a = p.start(), b = p.end();
		return a != null && b != null && negligible(a, b, p.left());
	}

	/**
	 * Contract every negligible edge connected to a merged cluster, whose direction
	 * would be noise. Contracting a connected subgraph preserves the embedding.
	 */
	private void contract(GraphView topology, Set<Edge> removed, List<Piece> pieces) {
		boolean changed = true;
		while (changed) {
			changed = false;
			for (Piece p : pieces) {
				if (p.start() != null && p.end() != null) {
					changed |= absorb(events.get(p.start()).root(), events.get(p.end()).root());
				}
			}
			for (Event e : List.copyOf(events.values())) {
				if (!e.root().cluster) {
					continue;
				}
				for (Vec p : List.copyOf(e.old)) {
					for (Edge edge : topology.star(p)) {
						if (removed.contains(edge)) {
							continue;
						}
						Piece piece = topology.geometry(edge);
						Vec other = piece.start() == p ? piece.end() : piece.start();
						if (other != null && negligible(e.root().point, other, piece.left())) {
							changed |= absorb(e.root(), existing(other, piece.left()).root());
						}
					}
				}
			}
		}
	}

	/**
	 * Solve for each contracted vertex again. Neighbouring sides of a polygon with
	 * many sides fix its centre poorly, so look for three features that surround
	 * it.
	 */
	private void recenter(GraphView topology, Set<Edge> removed, List<Piece> pieces) {
		Map<Event, Set<Label>> around = new LinkedHashMap<>();
		for (Piece p : pieces) {
			surround(around, p.start(), p);
			surround(around, p.end(), p);
		}
		for (Event e : events.values()) {
			for (Vec p : e.root().cluster ? e.old : List.<Vec>of()) {
				for (Edge edge : topology.star(p)) {
					if (!removed.contains(edge)) {
						surround(around, p, topology.geometry(edge));
					}
				}
			}
		}
		around.forEach((e, labels) -> {
			if (labels.size() < 3 || frame.isSite(e.point)) {
				return;
			}
			var all = labels.stream().map(frame::generator).toList();
			var best = new ArrayList<>(all.subList(0, 3));
			double conditioning = Refine.conditioning(best, e.point);
			for (int slot = 0; slot < 3; slot++) {
				for (var candidate : all) {
					var old = best.get(slot);
					if (best.contains(candidate)) {
						continue;
					}
					best.set(slot, candidate);
					double next = Refine.conditioning(best, e.point);
					if (next > conditioning) {
						conditioning = next;
					} else {
						best.set(slot, old);
					}
				}
			}
			Vec x = Refine.solve(best, e.point, conditioning);
			if (x != null && negligible(e.point, x, e.cell)) {
				e.point = x;
				e.fixed = true;
			}
		});
	}

	private void surround(Map<Event, Set<Label>> around, Vec p, Piece piece) {
		Event e = p == null ? null : events.get(p).root();
		if (e != null && e.cluster) {
			var labels = around.computeIfAbsent(e, k -> new LinkedHashSet<>());
			for (Label l : new Label[] { piece.left(), piece.right() }) {
				if (l != null) {
					labels.add(l);
				}
			}
		}
	}

	/**
	 * Move the remaining edges of every vertex that disappears into the edit, so
	 * that resolving the pieces reconnects them. Their incidences cancel, so the
	 * balance is unaffected.
	 */
	private void reattach(GraphView topology, Set<Edge> removed, List<Piece> pieces) {
		var pending = new ArrayDeque<>(events.values());
		while (!pending.isEmpty()) {
			Event e = pending.remove();
			for (Vec p : List.copyOf(e.old)) {
				if (p == e.root().point) {
					continue;
				}
				for (Edge edge : topology.star(p)) {
					if (removed.add(edge)) {
						Piece piece = topology.geometry(edge);
						pieces.add(piece);
						// Another vertex can round to a position that moved.
						Vec other = piece.start() == p ? piece.end() : piece.start();
						if (other != null && events.containsKey(other)) {
							pending.add(existing(other, piece.left()));
						}
					}
				}
			}
		}
	}

	private boolean absorb(Event a, Event b) {
		if (a == b || !a.cluster && !b.cluster || !negligible(a.point, b.point, a.cell)) {
			return false;
		}
		a.join(b);
		return true;
	}

	/** Sew new pieces into the hole left by the removed edges, and update both. */
	void join(GraphView topology, Set<Edge> removed, List<Piece> pieces) {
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
		if (findClusters(topology, removed, pieces)) {
			contract(topology, removed, pieces);
			recenter(topology, removed, pieces);
		}
		for (Event e : events.values()) {
			if (e.parent == e && !e.fixed && e.third != null) {
				e.point = Frontier.refine(List.of(frame.generator(e.first), frame.generator(e.second), frame.generator(e.third)), e.point);
			}
		}
		reattach(topology, removed, pieces);
		pieces.replaceAll(this::resolve);
	}

	// Merge endpoints too close to order. New ones may also meet at a site, which
	// stays put, but an existing vertex never merges into it.
	private boolean mergeAll(List<Event> starts, List<Event> ends) {
		var all = new ArrayList<>(starts);
		all.addAll(ends);
		Event hub = all.stream().filter(e -> frame.isSite(e.point)).findFirst().orElse(all.get(0));
		boolean site = frame.isSite(hub.point);
		for (Event e : all) {
			if (e.root() != hub.root() && !(site ? !e.root().fixed && !farther(hub.point, e.point, UNORDERED * magnitude(hub.point))
					: mergeable(hub.point, e.point, hub.cell))) {
				return false;
			}
		}
		all.forEach(hub::join);
		if (!site) {
			hub.root().cluster = true;
			frame.contractNegligible();
		}
		return true;
	}

	// Incoming and outgoing ends of a cell have the same multiset of
	// positions. Partition both lists by the same coordinate rank. Switch
	// axes within each block to handle equal projections. A split must
	// separate both lists at the same rank, without a distance threshold.
	private void pair(List<Event> starts, List<Event> ends) {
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
			if (step > gap && order.compare(starts.get(i - 1), ends.get(i)) < 0 && order.compare(ends.get(i - 1), starts.get(i)) < 0) {
				gap = step;
				split = i;
			}
		}
		if (split == 0) {
			if (starts.get(0) != starts.get(n - 1) && ends.get(0) != ends.get(n - 1)) {
				if (mergeAll(starts, ends)) {
					return;
				}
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

	private Vec resolve(Vec p) {
		Event e = p == null ? null : events.get(p);
		return e == null ? p : e.root().point;
	}

	private Piece resolve(Piece p) {
		Vec start = resolve(p.start()), end = resolve(p.end());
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
