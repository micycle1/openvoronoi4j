package com.github.micycle1.openvoronoi4j.medialaxis;

import java.util.Comparator;
import java.util.List;

import com.github.micycle1.openvoronoi4j.topology.Vertex;

/**
 * One connected part of the medial graph. A polygon with holes normally has one
 * component with cycles. Disjoint polygon interiors have separate components,
 * each with its own largest disk.
 */
public final class MedialComponent {
	private final List<MedialNode> nodes;
	private final List<MedialBranch> branches;
	private final Vertex peak;

	MedialComponent(List<MedialNode> nodes, List<MedialBranch> branches, Vertex protectedPeak) {
		this.nodes = List.copyOf(nodes);
		this.branches = List.copyOf(branches);
		peak = protectedPeak != null ? protectedPeak : branches.stream().max(Comparator.comparingDouble(MedialBranch::maximumRadius)).orElseThrow().peak();
	}

	Vertex peak() {
		return peak;
	}

	/** All nodes, including the single isolated node when no branches remain. */
	public List<MedialNode> nodes() {
		return nodes;
	}

	/** All branches of this component, each once. */
	public List<MedialBranch> branches() {
		return branches;
	}

	/**
	 * Independent cycles, computed as branches minus nodes plus one. A tree has
	 * rank zero.
	 */
	public int cycleRank() {
		return branches.size() - nodes.size() + 1;
	}

	/** Sum of the analytic lengths of all branches in this component. */
	public double length() {
		return branches.stream().mapToDouble(MedialBranch::length).sum();
	}

	/**
	 * A largest disk in this component. Pruning preserves the chosen centre even
	 * when several disks tie.
	 */
	public InscribedDisk largestDisk() {
		return InscribedDisk.at(peak);
	}
}
