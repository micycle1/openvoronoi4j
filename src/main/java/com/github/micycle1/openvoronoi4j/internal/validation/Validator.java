package com.github.micycle1.openvoronoi4j.internal.validation;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Intervals.mid;
import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;

import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;
import com.github.micycle1.openvoronoi4j.topology.Vertex;
import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;
import com.github.micycle1.openvoronoi4j.validation.ValidationReport;

public final class Validator {
	private final List<ValidationReport.Issue> errors = new ArrayList<>();
	private final VoronoiDiagram diagram;
	private final ValidationLevel level;
	private final Set<HalfEdge> reached = new HashSet<>();

	public Validator(VoronoiDiagram diagram, ValidationLevel level) {
		this.diagram = diagram;
		this.level = Objects.requireNonNull(level);
	}

	private void error(String code, String message, List<Cell> cells) {
		var ids = cells.stream().flatMap(c -> c.owners().stream()).map(Site::id).distinct().toList();
		errors.add(new ValidationReport.Issue(code, message, ids));
	}

	/**
	 * Whether an edge's curve starts at the source of a half-edge, up to rounding.
	 *
	 * @param scale size of the input extent
	 */
	public static boolean attached(HalfEdge h, double scale) {
		Curve c = h.edge().curve();
		double t = h == h.edge().forward() ? c.min() : c.max();
		if (!Double.isFinite(t)) {
			return true;
		}
		Vec q = c.at(t);
		return h.source().isPresent() && h.source().get().point().distance(q) <= 1024 * Math.ulp(Math.max(scale, norm(q)));
	}

	private void incidence(HalfEdge h) {
		if (h.twin().twin() != h || h.source().isPresent() != h.previous().isPresent() || h.target().isPresent() != h.next().isPresent()
				|| reached.contains(h) != h.cell().isPresent()) {
			error("INCIDENCE", "Broken half-edge or boundary", h.edge().cells());
		}
		h.next().ifPresent(n -> {
			if (n.previous().orElse(null) != h || !n.source().equals(h.target()) || !n.cell().equals(h.cell())) {
				error("SUCCESSOR", "Successor changes vertex or cell", h.edge().cells());
			}
		});
	}

	private void geometry(Vec p, List<Cell> cells, Edge.Role role, double scale) {
		double tolerance = 512 * Math.ulp(Math.max(scale, Math.max(Math.abs(p.x()), Math.abs(p.y()))));
		double distance = Double.NaN;
		for (Cell cell : cells) {
			for (Site site : cell.owners()) {
				double d = site.distance(p);
				if (Double.isNaN(distance)) {
					distance = d;
				}
				if (!Double.isFinite(d) || Math.abs(d - distance) > tolerance) {
					error("DISTANCE", "Inconsistent clearance at " + p, cells);
				}
				if (role == Edge.Role.GENERATOR && d > tolerance) {
					error("GENERATOR", "Nonzero generator clearance at " + p, cells);
				}
				if (cell.feature() instanceof Feature.Point point) {
					if (Math.abs(point.position().distance(p) - d) > tolerance) {
						error("CONTACT", "Wrong closest endpoint at " + p, cells);
					}
				} else if (site instanceof SegmentSite s) {
					Vec u = unit(sub(s.b(), s.a()));
					double t = dot(sub(p, s.a()), u), side = cross(u, sub(p, s.a()));
					if (t < -tolerance || t > s.length() + tolerance || (cell.side() == Cell.Side.LEFT ? side : -side) < -tolerance) {
						error("PROJECTION", "Outside segment side at " + p, cells);
					}
				}
			}
		}
		if (level == ValidationLevel.FULL) {
			for (Site s : diagram.sites()) {
				if (s.distance(p) + tolerance < distance) {
					error("CLOSER_SITE", s.id() + " is closer at " + p, cells);
					break;
				}
			}
		}
	}

	public ValidationReport run() {
		if (level == ValidationLevel.NONE) {
			return new ValidationReport(List.of());
		}
		boolean geometric = level != ValidationLevel.TOPOLOGY;
		var extent = new org.locationtech.jts.geom.Envelope();
		for (Site s : diagram.sites()) {
			extent.expandToInclude(s.bounds());
		}
		double scale = Math.max(extent.getWidth(), extent.getHeight());
		for (Cell cell : diagram.cells()) {
			for (HalfEdge h : cell.halfEdges()) {
				if (!reached.add(h) || h.cell().orElse(null) != cell) {
					error("CELL", "Duplicate or misassigned boundary", List.of(cell));
				}
			}
		}
		for (Edge edge : diagram.edges()) {
			incidence(edge.forward());
			incidence(edge.reverse());
			Curve c = edge.curve();
			if (edge.cells().size() != (edge.role() == Edge.Role.CLIP_BOUNDARY ? 1 : 2) || !(c.max() > c.min())) {
				error("EDGE", "Wrong cell count or parameter range", edge.cells());
			}
			if (!geometric) {
				continue;
			}
			for (HalfEdge h : List.of(edge.forward(), edge.reverse())) {
				if (!attached(h, scale)) {
					error("ENDPOINT", "Curve misses vertex at " + c.at(h == edge.forward() ? c.min() : c.max()), edge.cells());
				}
			}
			double m = mid(c.min(), c.max());
			for (double t : new double[] { mid(c.min(), m), m, mid(m, c.max()) }) {
				geometry(c.at(t), edge.cells(), edge.role(), scale);
			}
		}
		for (Vertex vertex : diagram.vertices()) {
			if (vertex.outgoing().size() < 2 || vertex.outgoing().stream().anyMatch(h -> h.source().orElse(null) != vertex)) {
				error("VERTEX", "Invalid incidence at " + vertex.point(), vertex.cells());
			}
			if (geometric) {
				geometry(vertex.point(), vertex.cells(), null, scale);
			}
		}
		return new ValidationReport(errors);
	}
}
