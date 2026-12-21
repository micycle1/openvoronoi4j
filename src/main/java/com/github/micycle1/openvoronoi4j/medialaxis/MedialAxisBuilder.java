package com.github.micycle1.openvoronoi4j.medialaxis;

import java.util.*;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.topology.*;

/**
 * Contracts degree-two paths, then finds bridges in the resulting undirected
 * multigraph.
 */
final class MedialAxisBuilder {
	private final Map<Vertex, List<HalfEdge>> outgoing = new LinkedHashMap<>();
	private final Map<Vertex, MedialNode> stops = new HashMap<>();
	private final Set<Vertex> boundary = new HashSet<>();
	private final Set<Edge> visited = new HashSet<>();
	final List<MedialNode> nodes = new ArrayList<>();
	final List<MedialBranch> branches = new ArrayList<>();
	final List<MedialComponent> components = new ArrayList<>();

	MedialAxisBuilder(List<Edge> edges) {
		this(edges, List.of());
	}

	MedialAxisBuilder(List<Edge> edges, List<Vertex> peaks) {
		for (Edge e : edges) {
			if (!e.isBounded() || !e.isBisector()) {
				throw new VoronoiConstructionException("Expected a finite interior bisector");
			}
			add(e.forward());
			add(e.reverse());
		}
		for (var entry : outgoing.entrySet()) {
			Vertex v = entry.getKey();
			// Separate open interiors can meet at a boundary corner. Never
			// join their branches through a zero-radius tip.
			if (v.incidentEdges().stream().anyMatch(e -> e.role() == Edge.Role.GENERATOR)) {
				boundary.add(v);
				continue;
			}
			if (entry.getValue().size() != 2) {
				stops.put(v, node(v));
			}
		}
		for (var entry : outgoing.entrySet()) {
			Vertex v = entry.getKey();
			if (stops.containsKey(v) || boundary.contains(v)) {
				for (HalfEdge h : entry.getValue()) {
					if (!visited.contains(h.edge())) {
						walk(h);
					}
				}
			}
		}
		// A component consisting entirely of a cycle needs one anchor.
		for (Edge e : edges) {
			if (!visited.contains(e)) {
				Vertex anchor = e.start().orElseThrow();
				stops.put(anchor, node(anchor));
				walk(e.forward());
			}
		}
		for (Vertex peak : peaks) {
			if (!outgoing.containsKey(peak)) {
				node(peak);
			}
		}
		findComponents(new HashSet<>(peaks));
		if (!peaks.isEmpty()) {
			// Keep component order stable even where pruning changes traversal order.
			var byPeak = new HashMap<Vertex, MedialComponent>();
			for (var component : components) {
				byPeak.put(component.peak(), component);
			}
			components.clear();
			peaks.forEach(v -> components.add(byPeak.get(v)));
		}
	}

	private void add(HalfEdge h) {
		outgoing.computeIfAbsent(h.source().orElseThrow(), v -> new ArrayList<>()).add(h);
	}

	private MedialNode node(Vertex v) {
		var result = new MedialNode(v);
		nodes.add(result);
		return result;
	}

	private MedialNode endpoint(Vertex v) {
		return stops.containsKey(v) ? stops.get(v) : node(v);
	}

	private void walk(HalfEdge h) {
		MedialNode start = endpoint(h.source().orElseThrow());
		var path = new ArrayList<HalfEdge>();
		while (true) {
			if (!visited.add(h.edge())) {
				throw new VoronoiConstructionException("Medial paths overlap");
			}
			path.add(h);
			Vertex v = h.target().orElseThrow();
			if (stops.containsKey(v) || boundary.contains(v)) {
				MedialNode end = endpoint(v);
				var branch = new MedialBranch(start, end, path);
				branches.add(branch);
				start.attach(branch);
				if (start != end) {
					end.attach(branch);
				}
				return;
			}
			List<HalfEdge> pair = outgoing.get(v);
			h = pair.get(0) == h.twin() ? pair.get(1) : pair.get(0);
		}
	}

	private static final class Visit {
		final MedialNode node;
		final MedialBranch incoming;
		final Iterator<MedialBranch> remaining;
		final int order;
		int low;

		Visit(MedialNode node, MedialBranch incoming, int order) {
			this.node = node;
			this.incoming = incoming;
			this.order = low = order;
			remaining = node.branches().iterator();
		}
	}

	// Iterative low-link search avoids recursion on long, heavily branched
	// outlines. Skip the parent branch by identity, never by endpoint pair.
	private void findComponents(Set<Vertex> peaks) {
		Map<MedialNode, Visit> visits = new HashMap<>();
		for (MedialNode root : nodes) {
			if (visits.containsKey(root)) {
				continue;
			}
			var stack = new ArrayDeque<Visit>();
			var members = new ArrayList<MedialNode>();
			var links = new ArrayList<MedialBranch>();
			stack.push(new Visit(root, null, visits.size()));
			visits.put(root, stack.peek());
			members.add(root);
			while (!stack.isEmpty()) {
				Visit current = stack.peek();
				if (!current.remaining.hasNext()) {
					stack.pop();
					if (!stack.isEmpty()) {
						Visit parent = stack.peek();
						parent.low = Math.min(parent.low, current.low);
						if (current.low > parent.order) {
							current.incoming.markBridge();
						}
					}
					continue;
				}
				MedialBranch branch = current.remaining.next();
				if (branch.start() == current.node) {
					links.add(branch);
				}
				if (branch == current.incoming) {
					continue;
				}
				MedialNode other = branch.start() == current.node ? branch.end() : branch.start();
				Visit seen = visits.get(other);
				if (seen == null) {
					stack.push(new Visit(other, branch, visits.size()));
					visits.put(other, stack.peek());
					members.add(other);
				} else {
					current.low = Math.min(current.low, seen.order);
				}
			}
			Vertex peak = null;
			if (!peaks.isEmpty()) {
				peak = links.isEmpty() ? root.vertex()
						: links.stream().flatMap(b -> b.path().stream())
								.flatMap(h -> java.util.stream.Stream.of(h.source().orElseThrow(), h.target().orElseThrow())).filter(peaks::contains)
								.findFirst().orElseThrow();
			}
			components.add(new MedialComponent(members, links, peak));
		}
	}
}
