package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.io.WKTReader;

import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.clearance.ClearanceIntersection;
import com.github.micycle1.openvoronoi4j.clearance.ClearanceProfile;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.topology.Edge;

class ClearanceTest {
	private static List<Double> hits(ClearanceProfile profile, double radius) {
		var points = assertInstanceOf(ClearanceIntersection.Points.class, profile.intersect(radius));
		for (double t : points.parameters()) {
			assertEquals(radius, profile.at(t), 1e-12);
		}
		return points.parameters();
	}

	@Test
	void lineTangencyTwoHitsAndClippedEndpoints() {
		var b = VoronoiDiagram.builder();
		b.addPoint(-2, 0);
		b.addPoint(2, 0);
		var d = b.build();
		var p = d.bisectors().get(0).clearance();
		assertFalse(p.isConstant());
		assertFalse(p.isMonotonic());
		assertEquals(Double.POSITIVE_INFINITY, p.maximum());
		assertEquals(1, p.extrema().size());
		assertInstanceOf(ClearanceIntersection.None.class, p.intersect(Math.nextDown(2.0)));
		assertEquals(List.of(0.0), hits(p, 2));
		assertEquals(2, hits(p, Math.nextUp(2.0)).size());
		assertEquals(-3, hits(p, Math.sqrt(13)).get(0), 1e-12);
		Edge e = d.clipTo(new Envelope(-4, 4, -3, 3)).bisectors().get(0);
		assertEquals(3, e.clearance().extrema().size());
		assertEquals(List.of(e.curve().min(), e.curve().max()), hits(e.clearance(), e.clearance().maximum()));
		assertInstanceOf(ClearanceIntersection.None.class, e.clearance().intersect(4));
		var side = d.clipTo(new Envelope(-4, 4, 1, 3)).bisectors().get(0).clearance();
		assertTrue(side.isMonotonic());
		assertEquals(1, hits(side, 3).size());
		for (double r : new double[] { -1, Double.POSITIVE_INFINITY, Double.NaN }) {
			assertThrows(IllegalArgumentException.class, () -> p.intersect(r));
		}
	}

	@Test
	void parabolicClearance() {
		var b = VoronoiDiagram.builder();
		b.addPoint(0, 4);
		b.addSegment(-10, 0, 10, 0);
		var d = b.build();
		var arc = d.bisectors().stream().filter(e -> e.curve() instanceof Curve.Parabola).findFirst().orElseThrow();
		var p = arc.clearance();
		assertEquals(2, p.minimum(), 1e-14);
		assertEquals(1, hits(p, p.minimum()).size());
		assertEquals(2, hits(p, 4).size());
		for (double t : hits(p, 4)) {
			assertEquals(4, Math.abs(arc.pointAt(t).x()), 1e-12);
			assertEquals(2, arc.contacts(t).size());
		}
	}

	@Test
	void parallelAndGeneratorIntervals() {
		var b = VoronoiDiagram.builder();
		b.addSegment(0, 0, 6, 8);
		b.addSegment(2, 11, -4, 3);
		int intervals = 0;
		for (var e : b.build().edges()) {
			if (e.role() == Edge.Role.GENERATOR || e.isBisector() && e.cells().stream().allMatch(Cell::isSegmentCell)) {
				intervals++;
				var p = e.clearance();
				assertTrue(p.isConstant());
				assertTrue(p.isMonotonic());
				assertEquals(e.isBisector() ? 2.5 : 0, p.minimum(), 1e-12);
				assertTrue(p.extrema().isEmpty());
				assertEquals(new ClearanceIntersection.Interval(e.curve().min(), e.curve().max()), p.intersect(p.minimum()));
				assertInstanceOf(ClearanceIntersection.None.class, p.intersect(Math.nextUp(p.minimum())));
			}
		}
		assertEquals(3, intervals);
	}

	@Test
	void rectangleJunctionsAreSharedByTheIntervalAndFourDiagonals() throws Exception {
		var polygon = new WKTReader().read("POLYGON ((0 0,10 0,10 4,0 4,0 0))");
		var edges = PolygonDiagram.of(polygon).interiorBisectors();
		assertEquals(5, edges.size());
		int isolated = 0;
		for (Edge e : edges) {
			var p = e.clearance();
			assertEquals(2, p.maximum());
			if (p.isConstant()) {
				assertInstanceOf(ClearanceIntersection.Interval.class, p.intersect(2));
			} else {
				var parameters = hits(p, 2);
				assertEquals(1, parameters.size());
				double t = parameters.get(0);
				assertTrue(t == e.curve().min() || t == e.curve().max());
				assertEquals(2, e.pointAt(t).y());
				isolated++;
			}
			assertInstanceOf(ClearanceIntersection.None.class, p.intersect(Math.nextUp(2.0)));
		}
		assertEquals(4, isolated);
	}

	@Test
	void profilesMatchIndependentSiteDistancesOnEveryRole() {
		var b = VoronoiDiagram.builder();
		b.addSegment(0, 0, 8, 1);
		b.addSegment(8, 1, 7, 6);
		b.addPoint(3, 4);
		var diagram = b.clipTo(new Envelope(-5, 12, -5, 11)).build();
		var roles = java.util.EnumSet.noneOf(Edge.Role.class);
		for (var edge : diagram.edges()) {
			roles.add(edge.role());
			var c = edge.curve();
			var p = edge.clearance();
			for (int i = 0; i <= 8; i++) {
				double t = i == 8 ? c.max() : c.min() + (c.max() - c.min()) * i / 8;
				assertEquals(diagram.distance(edge.pointAt(t)), p.at(t), 1e-11, edge.curve()::toString);
				if (!p.isConstant()) {
					assertTrue(hits(p, p.at(t)).stream().anyMatch(hit -> Math.abs(hit - t) < 1e-9));
				}
			}
		}
		assertEquals(java.util.EnumSet.allOf(Edge.Role.class), roles);
	}
}
