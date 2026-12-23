package com.github.micycle1.openvoronoi4j.internal.construction;

import java.util.*;

import com.github.micycle1.openvoronoi4j.internal.discovery.DiscoveryFailure;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Label;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Piece;

/**
 * Each cell loses and gains the same multiset of endpoints in an edit.
 * Match them in algebraic coordinate order. Existing events are identified
 * by object identity, even if their published coordinates happen to agree.
 */
final class Events {
	private final Frontier frame;
	private final boolean compareYFirst;
	private final Map<Vec, Event> events = new IdentityHashMap<>();
	private final Map<Label, Map<Event, Integer>> balance = new LinkedHashMap<>();

	Events(Frontier frame) {
		this(frame, false);
	}

	Events(Frontier frame, boolean compareYFirst) {
		this.frame = frame;
		this.compareYFirst = compareYFirst;
	}

	private final class Event {
		final Vec point;
		boolean existing;
		Event parent = this;

		Event(Vec point) {
			this.point = point;
		}

		Event root() {
			if (parent != this) parent = parent.root();
			return parent;
		}

		void join(Event other) {
			Event x = root(), y = other.root();
			if (x == y) return;
			if (x.existing && y.existing) {
				throw new DiscoveryFailure("Distinct existing events in one contact");
			}
			if (y.existing || !x.existing && frame.isSite(y.point)) x.parent = y;
			else y.parent = x;
		}
	}

	private void endpoint(Vec p, Label out, Label in, boolean old) {
		if (p == null) return;
		var event = events.computeIfAbsent(p, Event::new);
		event.existing |= old;
		balance.computeIfAbsent(out, k -> new LinkedHashMap<>()).merge(event, 1, Integer::sum);
		balance.computeIfAbsent(in, k -> new LinkedHashMap<>()).merge(event, -1, Integer::sum);
	}

	void remove(Piece p) {
		endpoint(p.start(), p.right(), p.left(), true);
		endpoint(p.end(), p.left(), p.right(), true);
	}

	private int order(Event a, Event b) {
		if (a.root() == b.root()) return 0;
		var x = frame.position(a.point);
		var y = frame.position(b.point);
		// Use the same ordering for both lists. Comparing across the
		// inserted segment first avoids ordering equal coordinates on
		// its endpoint bisectors before looking at the other coordinate.
		if (compareYFirst) {
			int c = x.y().compareTo(y.y());
			return c != 0 ? c : x.x().compareTo(y.x());
		}
		int c = x.x().compareTo(y.x());
		return c != 0 ? c : x.y().compareTo(y.y());
	}

	void join(List<Piece> pieces) {
		for (Piece p : pieces) {
			endpoint(p.start(), p.left(), p.right(), false);
			endpoint(p.end(), p.right(), p.left(), false);
		}
		for (var cell : balance.entrySet()) {
			List<Event> starts = new ArrayList<>(), ends = new ArrayList<>();
			cell.getValue().forEach((event, count) -> {
				for (int i = 0; i < Math.abs(count); i++) (count > 0 ? starts : ends).add(event);
			});
			if (starts.size() != ends.size()) throw new DiscoveryFailure("Unbalanced cell " + cell.getKey());
			if (starts.size() > 1) {
				starts.sort(this::order);
				ends.sort(this::order);
			}
			for (int i = 0; i < starts.size(); i++) {
				starts.get(i).join(ends.get(i));
			}
		}
		for (Event e : events.values()) {
			if (e != e.root()) frame.discard(e.point);
		}
		pieces.replaceAll(p -> new Piece(p.curve(), p.role(), p.left(), p.right(), resolve(p.start()), resolve(p.end()), p.section()));
	}

	private Vec resolve(Vec p) {
		return p == null ? null : events.get(p).root().point;
	}
}
