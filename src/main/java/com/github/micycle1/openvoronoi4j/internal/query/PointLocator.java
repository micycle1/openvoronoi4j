package com.github.micycle1.openvoronoi4j.internal.query;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.index.strtree.STRtree;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.discovery.Delaunay;
import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;
import com.github.micycle1.openvoronoi4j.query.Location;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;
import com.github.micycle1.openvoronoi4j.topology.Vertex;

/**
 * Index finite geometry and resolve boundary hits before consulting nearest
 * sites.
 */
public final class PointLocator {
	private final VoronoiDiagram diagram;
	private final Envelope clip;
	private final STRtree spatial = new STRtree();
	private final List<Edge> infinite = new ArrayList<>();

	public PointLocator(VoronoiDiagram diagram) {
		this.diagram = diagram;
		clip = diagram.clipEnvelope().orElse(null);
		for (Vertex v : diagram.vertices()) {
			spatial.insert(new Envelope(v.position()), v);
		}
		for (Edge e : diagram.edges()) {
			Curve c = e.curve();
			if (c.isUnbounded()) {
				infinite.add(e);
				continue;
			}
			var env = new Envelope(c.at(c.min()).coordinate(), c.at(c.max()).coordinate());
			for (double t : new double[] { -c.tangent(0).x() / (2 * c.quadratic().x()), -c.tangent(0).y() / (2 * c.quadratic().y()) }) {
				if (t > c.min() && t < c.max()) {
					env.expandToInclude(c.at(t).coordinate());
				}
			}
			spatial.insert(env, e);
		}
		spatial.build();
	}

	public Location locate(double x, double y) {
		Vec p = new Vec(x, y);
		if (clip != null && !clip.contains(x, y)) {
			return new Location.OutsideDomain();
		}
		if (diagram.sites().isEmpty()) {
			return new Location.Empty();
		}
		var window = new Envelope(p.coordinate());
		List<Edge> candidates = new ArrayList<>(infinite);
		for (Object o : spatial.query(window)) {
			if (o instanceof Vertex v && v.point().equals(p)) {
				return new Location.VertexLocation(v);
			}
			if (o instanceof Edge e) {
				candidates.add(e);
			}
		}
		for (Edge e : candidates) {
			Curve c = e.curve();
			double t = dot(sub(p, c.origin()), c.axis());
			if (t >= c.min() && t <= c.max() && onEdge(e, p)) {
				return new Location.EdgeLocation(e);
			}
		}
		Site s = diagram.nearestSite(x, y).site();
		Vec endpoint = s instanceof SegmentSite line ? Distances.endpoint(line, p) : s.closest(p);
		Cell matched = null;
		int matches = 0;
		for (Cell c : diagram.cellsOf(s.id())) {
			if (c.feature() instanceof Feature.Point v && !v.position().equals(endpoint)) {
				continue;
			}
			if (c.feature() instanceof Feature.Segment seg) {
				SegmentSite l = seg.site();
				if (endpoint != null) {
					continue;
				}
				if ((orientation(l, p) > 0) != (c.side() == Cell.Side.LEFT)) {
					continue;
				}
			}
			matched = c;
			matches++;
			if (c.isUnbounded() || contains(c, p)) {
				return new Location.CellLocation(c);
			}
		}
		// A rounded generator can put a point on the wrong side in the ray
		// test. A unique closest feature and side already identify the cell.
		if (matches == 1) {
			return new Location.CellLocation(matched);
		}
		throw new VoronoiConstructionException("No cell contains " + p);
	}

	private static int orientation(SegmentSite line, Vec p) {
		return Delaunay.orient(line.a().x(), line.a().y(), line.b().x(), line.b().y(), p.x(), p.y());
	}

	// The two angular bisectors of intersecting lines have different side labels.
	private static boolean onSide(HalfEdge h, Vec p) {
		Cell cell = h.cell().orElseThrow();
		return !(cell.feature() instanceof Feature.Segment s) || (orientation(s.site(), p) > 0) == (cell.side() == Cell.Side.LEFT);
	}

	private static boolean onEdge(Edge e, Vec p) {
		return switch (e.role()) {
			case BISECTOR -> onSide(e.forward(), p) && onSide(e.reverse(), p) && Distances.equidistant(p, e.firstFeature(), e.secondFeature().orElseThrow());
			case GENERATOR -> orientation(((Feature.Segment) e.firstFeature()).site(), p) == 0;
			case FEATURE_TRANSITION -> {
				var segment = e.firstFeature() instanceof Feature.Segment s ? s : (Feature.Segment) e.secondFeature().orElseThrow();
				yield Distances.onEndpointNormal(segment.site(), p, e.curve().origin());
			}
			case CLIP_BOUNDARY -> e.curve().axis().x() == 0 ? p.x() == e.curve().origin().x() : p.y() == e.curve().origin().y();
		};
	}

	// Horizontal ray parity on y-monotone intervals. The half-open convention
	// counts a shared vertex once and a tangent zero or two times.
	private static boolean contains(Cell cell, Vec p) {
		int count = 0;
		for (HalfEdge h : cell.halfEdges()) {
			Curve c = h.edge().curve();
			double split = -c.tangent(0).y() / (2 * c.quadratic().y());
			double lo = c.min();
			for (double hi : new double[] { split, c.max() }) {
				if (!(hi > lo && hi <= c.max())) {
					continue;
				}
				double a = lo, b = hi;
				lo = hi;
				boolean above = c.at(a).y() > p.y();
				if (above == (c.at(b).y() > p.y())) {
					continue;
				}
				for (int i = 0; i < 64; i++) {
					double t = a * .5 + b * .5;
					if ((c.at(t).y() > p.y()) == above) {
						a = t;
					} else {
						b = t;
					}
				}
				if (c.at(a * .5 + b * .5).x() > p.x()) {
					count++;
				}
			}
		}
		return count % 2 == 1;
	}
}
