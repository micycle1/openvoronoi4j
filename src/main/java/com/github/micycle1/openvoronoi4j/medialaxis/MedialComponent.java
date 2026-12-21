package com.github.micycle1.openvoronoi4j.medialaxis;

import java.util.List;

/**
 * One connected part of the medial graph. A polygon with holes normally
 * has one component with cycles. Disjoint polygon interiors have separate
 * components, each with its own largest disk.
 */
public final class MedialComponent {
	private final List<MedialNode> nodes;
	private final List<MedialBranch> branches;

	MedialComponent(List<MedialNode> nodes, List<MedialBranch> branches) {
		this.nodes = List.copyOf(nodes);
		this.branches = List.copyOf(branches);
	}

	/** Nodes reachable from any branch in this component. */
	public List<MedialNode> nodes() {
		return nodes;
	}

	/** All branches of this component, each once. */
	public List<MedialBranch> branches() {
		return branches;
	}

	/** Independent cycles, computed as branches minus nodes plus one. A tree has rank zero. */
	public int cycleRank() {
		return branches.size() - nodes.size() + 1;
	}

	/** Sum of the analytic lengths of all branches in this component. */
	public double length() {
		return branches.stream().mapToDouble(MedialBranch::length).sum();
	}

	/** Largest disk in this component, using the first branch in case of equal maxima. */
	public InscribedDisk largestDisk() {
		return MedialAxis.largest(branches).orElseThrow();
	}
}
