package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;
import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.io.WKTReader;

import com.github.micycle1.openvoronoi4j.BuildOptions;
import com.github.micycle1.openvoronoi4j.ConstructionStrategy;
import com.github.micycle1.openvoronoi4j.VoronoiBuilder;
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
		for (String wkt : List.of("POLYGON ((0 0,8 0,8 3,3 3,3 8,0 8,0 0))", "POLYGON ((0 0,12 0,12 12,0 12,0 0),(4 4,8 4,8 8,4 8,4 4))",
				"MULTIPOLYGON (((0 0,0 4,4 4,4 0,0 0)),((6 0,10 0,10 4,6 4,6 0)))")) {
			Geometry input = reader.read(wkt);
			var domain = PolygonDiagram.of(input, BuildOptions.DEFAULT.withValidation(ValidationLevel.FULL));
			var diagram = domain.diagram();
			assertEquals(diagram.cells().size(), domain.interiorCells().size() + domain.exteriorCells().size());
			assertTrue(domain.interiorCells().stream().noneMatch(Cell::isUnbounded));
			for (Edge e : diagram.bisectors()) {
				boolean expected = e.isBounded()
						&& input.contains(input.getFactory().createPoint(e.pointAt((e.curve().min() + e.curve().max()) / 2).coordinate()));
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

	private static final GeometryFactory GF = new GeometryFactory();

	private static Geometry disk(double x, double y, double radius, int quadrantSegments) {
		return GF.createPoint(new Coordinate(x, y)).buffer(radius, quadrantSegments);
	}

	// The corners of a circle are cocircular only up to rounding, so the vertices
	// around its centre differ by a few ulps or not at all.
	private static void assertBuildsIncrementally(Geometry input) {
		var options = BuildOptions.DEFAULT.withStrategy(ConstructionStrategy.INCREMENTAL).withMaxFallbackSites(0).withValidation(ValidationLevel.FULL);
		var domain = PolygonDiagram.of(input, options);
		assertTrue(domain.diagram().fallbackReason().isEmpty());
		assertFalse(domain.medialAxis().branches().isEmpty());
	}

	@Test
	void circularHoleInLargeOutline() {
		var random = new Random(5);
		var shell = new Coordinate[301];
		for (int i = 0; i < 300; i++) {
			double a = 2 * Math.PI * i / 300;
			double r = 300 * (1 + .35 * Math.sin(3 * a + 5) + .2 * Math.sin(7 * a) + .02 * (random.nextDouble() - .5));
			shell[i] = new Coordinate(500 + r * Math.cos(a), 500 + r * Math.sin(a));
		}
		shell[300] = shell[0];
		assertBuildsIncrementally(GF.createPolygon(shell).difference(disk(500, 500, 60, 16)));
	}

	@Test
	void circlesAndRings() {
		for (int q : new int[] { 2, 4, 7, 8, 16 }) {
			for (double shift : new double[] { 0, 13.7, 29.3 }) {
				double x = 500 + shift, y = 500 - .7 * shift, r = 60 - shift;
				Geometry hole = disk(x, y, r, q);
				assertBuildsIncrementally(hole);
				assertBuildsIncrementally(disk(x, y, r + 50, q).difference(hole));
				assertBuildsIncrementally(disk(x + 9, y + 4, r + 50, q).difference(hole));
				assertBuildsIncrementally(GF.toGeometry(new Envelope(400, 640, 390, 610)).difference(hole));
			}
		}
	}

	// The first attempt fails on these. The second merges tiny edges from the start.
	@Test
	void circlesThatNeedRestart() {
		assertBuildsIncrementally(disk(513, 500, 69, 4));
		assertBuildsIncrementally(disk(500, 500, 36, 6));
		assertBuildsIncrementally(disk(500, 500, 80, 3).difference(disk(500, 500, 39, 3)));
	}

	// The circles make the build merge tiny edges. Points closer together than that
	// must still keep their cells, whichever is inserted first.
	@Test
	void tinyFeaturesBesideCircles() {
		for (int q : new int[] { 3, 4, 8 }) {
			for (int exponent = -24; exponent >= -34; exponent -= 2) {
				for (boolean circleFirst : new boolean[] { true, false }) {
					double e = Math.scalb(1.0, exponent);
					var builder = VoronoiDiagram.builder();
					if (circleFirst) {
						addRing(builder, disk(513, 500, 69, q));
					}
					for (double[] p : new double[][] { { 0, 0 }, { e, e }, { -e, e }, { e, -e }, { -e, -e } }) {
						builder.addPoint(p[0], p[1]);
					}
					builder.addSegment(3 * e, -1, 3 * e, 1);
					if (!circleFirst) {
						addRing(builder, disk(513, 500, 69, q));
					}
					var diagram = builder.options(BuildOptions.DEFAULT.withMaxFallbackSites(0).withValidation(ValidationLevel.FULL)).build();
					for (var site : diagram.sites()) {
						assertFalse(diagram.cellsOf(site.id()).isEmpty(), () -> "No cell for " + site);
					}
				}
			}
		}
	}

	private static void addRing(VoronoiBuilder builder, Geometry disk) {
		var ring = disk.getCoordinates();
		for (int i = 1; i < ring.length; i++) {
			builder.addSegment(ring[i - 1].x, ring[i - 1].y, ring[i].x, ring[i].y);
		}
	}

	@Test
	void roundedCornersAndManySides() {
		var line = GF.createLineString(new Coordinate[] { new Coordinate(3, 7), new Coordinate(120, 31), new Coordinate(80, 160) });
		for (int q : new int[] { 3, 8, 20 }) {
			assertBuildsIncrementally(line.buffer(11.3, q));
			assertBuildsIncrementally(GF.toGeometry(new Envelope(1, 90, 2, 57)).buffer(9.1, q));
		}
		assertBuildsIncrementally(disk(510, 480, 47.3, 64));
	}

	// Opposite sides of these squares are parallel only up to rounding, which must
	// not cut off the rays outside them.
	@Test
	void nearlyParallelSides() {
		for (int seed : new int[] { 10, 13, 55, 77, 241, 283, 363, 397 }) {
			var random = new Random(4000 + seed);
			double x = 500 + 40 * random.nextDouble(), y = 500 + 40 * random.nextDouble(), r = 5 + 70 * random.nextDouble();
			var shell = new Coordinate[5];
			for (int i = 0; i < 4; i++) {
				shell[i] = new Coordinate(x + r * Math.cos(2 * Math.PI * i / 4), y + r * Math.sin(2 * Math.PI * i / 4));
			}
			shell[4] = shell[0];
			var square = GF.createPolygon(shell);
			assertBuildsIncrementally(square);
			assertBuildsIncrementally(GF.toGeometry(new Envelope(300, 740, 310, 750)).difference(square));
		}
		for (int seed : new int[] { 285, 310, 417, 495, 505, 586 }) {
			var random = new Random(seed);
			for (int k = 0; k < 10; k++) {
				var turn = AffineTransformation.rotationInstance(6 * random.nextDouble());
				turn.scale(17.3, 17.3);
				turn.translate(1000 * random.nextDouble(), 1000 * random.nextDouble());
				assertBuildsIncrementally(turn.transform(GF.toGeometry(new Envelope(0, 1 + 5 * random.nextDouble(), 0, 1))));
			}
		}
	}
}
