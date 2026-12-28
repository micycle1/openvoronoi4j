package com.github.micycle1.openvoronoi4j.medialaxis;

import java.util.List;

import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.GeometryFactory;
import org.locationtech.jts.geom.LineString;

import com.github.micycle1.openvoronoi4j.internal.geometry.PathSampler;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;
import com.github.micycle1.openvoronoi4j.topology.Vertex;

/**
 * A maximal path through vertices of medial degree two. The nearest boundary
 * features can change along the path, so one branch can contain both linear and
 * parabolic pieces. The path has a traversal direction, independent of whether
 * the clearance increases or decreases.
 */
public final class MedialBranch {
	private final MedialNode start, end;
	private final List<HalfEdge> path;
	private final double length, minimum;
	private final Vertex peak;
	private boolean bridge;

	MedialBranch(MedialNode start, MedialNode end, List<HalfEdge> path) {
		this.start = start;
		this.end = end;
		this.path = List.copyOf(path);
		length = path.stream().mapToDouble(h -> h.edge().length()).sum();
		double min = Double.POSITIVE_INFINITY;
		Vertex best = start.vertex();
		double max = start.radius();
		for (HalfEdge h : path) {
			min = Math.min(min, h.edge().clearance().minimum());
			// Every supported profile is convex on its interval, so a
			// maximum occurs at a vertex, even on a constant plateau.
			Vertex v = h.target().orElseThrow();
			double radius = v.clearance();
			if (radius > max) {
				best = v;
				max = radius;
			}
		}
		minimum = min;
		peak = best;
	}

	Vertex peak() {
		return peak;
	}

	void markBridge() {
		bridge = true;
	}

	/** Node at the source of the first directed edge. */
	public MedialNode start() {
		return start;
	}

	/** Node at the target of the last directed edge. */
	public MedialNode end() {
		return end;
	}

	/**
	 * Ordered analytic pieces from start to end. Use {@link HalfEdge#isForward()}
	 * to determine parameter direction. Follow this list, since a half-edge's next
	 * link follows the original cell boundary.
	 */
	public List<HalfEdge> path() {
		return path;
	}

	/** Total analytic arc length, independent of export tolerance. */
	public double length() {
		return length;
	}

	/** Smallest radius anywhere on the branch, including between vertices. */
	public double minimumRadius() {
		return minimum;
	}

	/** Largest radius on the branch, including intermediate vertices. */
	public double maximumRadius() {
		return peak.clearance();
	}

	/**
	 * A largest disk along this branch. Equal maxima favour the first vertex in
	 * path order.
	 */
	public InscribedDisk largestDisk() {
		return InscribedDisk.at(peak);
	}

	/**
	 * Disk at a position on a particular analytic piece of this branch. The
	 * parameter uses the underlying curve's axis even on reversed pieces.
	 *
	 * @param piece     zero-based index into {@link #path()}
	 * @param parameter finite curve parameter within that piece
	 * @see Edge#pointAt(double)
	 */
	public InscribedDisk diskAt(int piece, double parameter) {
		Edge edge = path.get(piece).edge();
		return new InscribedDisk(edge.pointAt(parameter), edge.clearance(parameter), edge.contacts(parameter));
	}

	/**
	 * True when at least one end is a leaf. Pruning can expose a leaf of positive
	 * radius.
	 */
	public boolean isTerminal() {
		return start.isLeaf() || end.isLeaf();
	}

	/** True when removing this branch would disconnect its component. */
	public boolean isBridge() {
		return bridge;
	}

	/**
	 * True when this branch belongs to any cycle, including one through several
	 * junctions.
	 */
	public boolean isOnCycle() {
		return !bridge;
	}

	/** True when the path returns to its own start node. */
	public boolean isClosed() {
		return start == end;
	}

	/**
	 * Samples in path order with a positive finite chord error tolerance in input
	 * units. A branch too short to resolve in double precision gives a zero-length
	 * line of two equal points.
	 */
	public LineString toLineString(GeometryFactory factory, double tolerance) {
		var points = PathSampler.coordinates(path, tolerance);
		if (points.length == 1) {
			points = new Coordinate[] { points[0], points[0].copy() };
		}
		return factory.createLineString(points);
	}
}
