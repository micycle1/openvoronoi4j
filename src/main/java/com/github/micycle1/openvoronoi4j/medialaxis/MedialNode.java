package com.github.micycle1.openvoronoi4j.medialaxis;

import java.util.*;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.topology.Vertex;

/**
 * End of a maximal medial branch. A junction can have more than three incident
 * branches, for example at the centre of a square. Degree counts only medial
 * branches, so it can differ from {@link Vertex#degree()}.
 */
public final class MedialNode {
	private final Vertex vertex;
	private final List<MedialBranch> branches = new ArrayList<>();
	private int degree;

	MedialNode(Vertex vertex) {
		this.vertex = vertex;
	}

	void attach(MedialBranch branch) {
		branches.add(branch);
		degree += branch.isClosed() ? 2 : 1;
	}

	/**
	 * Original diagram vertex. Separate polygon interiors can touch at the same
	 * vertex.
	 */
	public Vertex vertex() {
		return vertex;
	}

	/** Centre of the inscribed disk at this node. */
	public Vec position() {
		return vertex.point();
	}

	/** Distance from this node to the polygon boundary. */
	public double radius() {
		return vertex.clearance();
	}

	/** Closest positions on the boundary, with shared endpoints counted once. */
	public List<Vec> contacts() {
		return vertex.contacts();
	}

	/** Centre, radius and boundary contacts at this node. */
	public InscribedDisk disk() {
		return InscribedDisk.at(vertex);
	}

	/** Number of incident branch ends. A loop contributes two. */
	public int degree() {
		return degree;
	}

	/** True for a component reduced to its protected largest disk by pruning. */
	public boolean isIsolated() {
		return degree == 0;
	}

	/** True for a terminal node, including a convex polygon corner. */
	public boolean isLeaf() {
		return degree == 1;
	}

	/** True where three or more branch ends meet. */
	public boolean isJunction() {
		return degree >= 3;
	}

	/**
	 * Incident branches. A loop occurs once even though it contributes two ends.
	 */
	public List<MedialBranch> branches() {
		return Collections.unmodifiableList(branches);
	}
}
