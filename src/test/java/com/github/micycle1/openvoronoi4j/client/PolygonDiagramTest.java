package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.io.WKTReader;

import com.github.micycle1.openvoronoi4j.BuildOptions;
import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.polygon.BoundarySegment;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;

class PolygonDiagramTest {
	private final WKTReader reader = new WKTReader();

	@Test
	void reflexCornerAndHoleRegionsAgreeWithJts() throws Exception {
		for (String wkt : List.of("POLYGON ((0 0,8 0,8 3,3 3,3 8,0 8,0 0))",
				"POLYGON ((0 0,12 0,12 12,0 12,0 0),(4 4,8 4,8 8,4 8,4 4))",
				"MULTIPOLYGON (((0 0,0 4,4 4,4 0,0 0)),((6 0,10 0,10 4,6 4,6 0)))")) {
			Geometry input = reader.read(wkt);
			var domain = PolygonDiagram.of(input, BuildOptions.DEFAULT.withValidation(ValidationLevel.FULL));
			var diagram = domain.diagram();
			assertEquals(diagram.cells().size(), domain.interiorCells().size() + domain.exteriorCells().size());
			assertTrue(domain.interiorCells().stream().noneMatch(Cell::isUnbounded));
			for (Edge e : diagram.bisectors()) {
				boolean expected = e.isBounded() && input.contains(input.getFactory().createPoint(
						e.pointAt((e.curve().min() + e.curve().max()) / 2).coordinate()));
				assertEquals(expected, domain.interiorBisectors().contains(e), e.curve()::toString);
				assertEquals(expected, domain.isInterior(e.leftCell().orElseThrow()));
				assertEquals(expected, domain.isInterior(e.rightCell().orElseThrow()));
			}
			for (double x = -1.13; x < 13; x += .63) {
				for (double y = -.71; y < 13; y += .58) {
					var p = new Coordinate(x, y);
					var point = input.getFactory().createPoint(p);
					if (input.getBoundary().distance(point) > 1e-10) {
						for (Cell cell : diagram.locate(p).cells()) {
							assertEquals(input.contains(point), domain.isInterior(cell), p::toString);
						}
					}
				}
			}
			if (input instanceof MultiPolygon) {
				assertEquals(4, domain.segments().stream().filter(s -> s.polygonIndex() == 1).count());
			} else {
				assertTrue(domain.interiorCells().stream().anyMatch(Cell::isPointCell));
			}
		}
	}

	@Test
	void reflexCornerTransitionsCloseCellsButAreNotBisectors() throws Exception {
		var domain = PolygonDiagram.of(reader.read("POLYGON ((0 0,8 0,8 3,3 3,3 8,0 8,0 0))"));
		var transitions = domain.interiorTransitions();
		assertEquals(2, transitions.size());
		assertNotSame(transitions.get(0), transitions.get(1));
		assertThrows(UnsupportedOperationException.class, transitions::clear);
		for (Edge edge : transitions) {
			assertEquals(Edge.Role.FEATURE_TRANSITION, edge.role());
			assertFalse(domain.interiorBisectors().contains(edge));
			assertEquals(1, edge.cells().stream().filter(Cell::isPointCell).count());
			assertEquals(1, edge.cells().stream().filter(Cell::isSegmentCell).count());
			assertEquals(List.of(new Vec(3, 3)), edge.contacts((edge.curve().min() + edge.curve().max()) / 2));
			for (Cell cell : edge.cells()) {
				assertTrue(domain.isInterior(cell));
				assertTrue(cell.edges().contains(edge));
				assertTrue(cell.boundaries().get(0).isClosed());
			}
		}
		assertTrue(domain.interiorBisectors().stream().allMatch(Edge::isBisector));
	}

	@Test
	void transitionsExcludeExteriorCornersAndIncludeHoleCorners() throws Exception {
		var square = PolygonDiagram.of(reader.read("POLYGON ((0 0,12 0,12 12,0 12,0 0))"));
		assertTrue(square.interiorTransitions().isEmpty());
		var frame = PolygonDiagram.of(reader.read("POLYGON ((0 0,12 0,12 12,0 12,0 0),(4 4,8 4,8 8,4 8,4 4))"));
		assertEquals(8, frame.interiorTransitions().size());
		for (Edge edge : frame.interiorTransitions()) {
			assertTrue(edge.cells().stream().flatMap(c -> c.owners().stream()).allMatch(s -> frame.source(s.id()).isHole()));
		}
	}

	@Test
	void originalIndicesSurviveReversalAndRepeatedCoordinates() throws Exception {
		var p = (Polygon) reader.read("POLYGON ((0 0,0 10,0 10,10 10,10 0,0 0),(3 3,7 3,7 7,3 7,3 3))");
		var original = p.copy();
		var domain = PolygonDiagram.of(p);
		assertEquals(8, domain.segments().size());
		assertTrue(p.equalsExact(original));
		for (var s : domain.segments()) {
			assertTrue(s.reversed());
			assertEquals(s, domain.source(s.siteId()));
			var ring = s.isHole() ? p.getInteriorRingN(0) : p.getExteriorRing();
			var site = (SegmentSite) domain.diagram().site(s.siteId());
			assertEquals(new Vec(ring.getCoordinateN(s.segmentIndex() + 1)), site.a());
			assertEquals(new Vec(ring.getCoordinateN(s.segmentIndex())), site.b());
			assertEquals(s.isHole() ? BoundarySegment.Corner.REFLEX : BoundarySegment.Corner.CONVEX, s.startCorner());
		}
		assertThrows(IllegalArgumentException.class, () -> domain.source(VoronoiDiagram.builder().addPoint(1, 2)));
	}

	@Test
	void rejectsInvalidAndNonPolygonInputButAcceptsEmpty() throws Exception {
		assertTrue(PolygonDiagram.of(reader.read("POLYGON EMPTY")).interiorCells().isEmpty());
		assertThrows(IllegalArgumentException.class, () -> PolygonDiagram.of(reader.read("POINT (0 0)")));
		assertThrows(IllegalArgumentException.class, () -> PolygonDiagram.of(reader.read("POLYGON ((0 0,2 2,0 2,2 0,0 0))")));
	}
}
