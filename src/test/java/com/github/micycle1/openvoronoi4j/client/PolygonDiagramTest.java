package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import java.util.Arrays;
import java.util.List;
import java.util.Random;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.coverage.CoverageValidator;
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

	private static double area(List<Cell> cells) {
		return cells.stream().map(c -> c.toPolygon(GF, 1e-4)).peek(p -> assertTrue(p.isValid())).mapToDouble(Geometry::getArea).sum();
	}

	// The last two rectangles share the polygon's envelope and cut through it.
	// Holes and components touching at a vertex have both sides at one point.
	@Test
	void clippingKeepsInteriorAndExterior() throws Exception {
		for (String wkt : List.of("POLYGON ((0 0,8 0,8 3,3 3,3 8,0 8,0 0))", "POLYGON ((0 0,10 0,10 10,5 4,0 10,0 0))",
				"POLYGON ((0 0,12 0,12 12,0 12,0 0),(4 4,8 4,8 8,4 8,4 4))", "POLYGON ((0 0,10 0,10 10,0 10,0 0),(0 0,2 5,3 3,5 2,0 0))",
				"MULTIPOLYGON (((0 0,10 0,10 10,5 4,0 10,0 0)),((10 10,20 10,20 20,14 15,10 10)))")) {
			Geometry input = reader.read(wkt);
			var domain = PolygonDiagram.of(input, BuildOptions.DEFAULT.withValidation(ValidationLevel.FULL));
			var bounds = input.getEnvelopeInternal();
			var wide = new Envelope(bounds);
			wide.expandBy(5);
			for (Envelope clip : List.of(wide, bounds, new Envelope(1.3, 6.1, 2.2, 6.7))) {
				var clipped = domain.clipTo(clip);
				assertEquals(clip, clipped.diagram().clipEnvelope().orElseThrow());
				assertEquals(clipped.diagram().cells().size(), clipped.interiorCells().size() + clipped.exteriorCells().size());
				double inside = input.intersection(GF.toGeometry(clip)).getArea();
				assertEquals(inside, area(clipped.interiorCells()), 1e-2, wkt);
				assertEquals(clip.getArea() - inside, area(clipped.exteriorCells()), 1e-2, wkt);
				for (Cell cell : clipped.diagram().cells()) {
					var point = cell.toPolygon(GF, 1e-4).getInteriorPoint();
					assertEquals(input.contains(point), clipped.isInterior(cell), wkt);
				}
				assertEquals(domain.segments(), clipped.segments());
				for (Edge e : clipped.interiorBisectors()) {
					assertTrue(clipped.isInterior(e.leftCell().orElseThrow()) && clipped.isInterior(e.rightCell().orElseThrow()));
				}
			}
			assertEquals(domain.interiorCells().size(), domain.clipTo(wide).interiorCells().size());
			assertEquals(domain.interiorBisectors().size(), domain.clipTo(wide).interiorBisectors().size());
			assertEquals(domain.interiorTransitions().size(), domain.clipTo(wide).interiorTransitions().size());
		}
	}

	// Bisectors start at corners lying exactly on the rectangle. Recomputing those
	// crossings from rounded curves used to add a second vertex beside the corner.
	@Test
	void clippingThroughPolygonCorners() {
		var random = new Random(1);
		var options = BuildOptions.DEFAULT.withValidation(ValidationLevel.FULL);
		for (int i = 0; i < 200; i++) {
			int n = 3 + random.nextInt(5);
			var shell = new Coordinate[n + 1];
			for (int k = 0; k < n; k++) {
				double a = 2 * Math.PI * (k + .8 * random.nextDouble()) / n, r = 5 + 15 * random.nextDouble();
				shell[k] = new Coordinate(100 + r * Math.cos(a), 100 + r * Math.sin(a));
				if (i % 2 == 0) {
					shell[k] = new Coordinate(Math.rint(shell[k].x), Math.rint(shell[k].y));
				}
			}
			shell[n] = shell[0];
			var input = GF.createPolygon(shell);
			if (!input.isValid()) {
				continue;
			}
			var domain = PolygonDiagram.of(input, options);
			var through = new Envelope(shell[0], new Coordinate(100, 100));
			for (Envelope clip : List.of(input.getEnvelopeInternal(), through)) {
				if (clip.getArea() > 0) {
					var clipped = domain.clipTo(clip);
					double inside = input.intersection(GF.toGeometry(clip)).getArea();
					assertEquals(inside, area(clipped.interiorCells()), 1e-2, input::toString);
					assertEquals(clip.getArea() - inside, area(clipped.exteriorCells()), 1e-2, input::toString);
				}
			}
		}
	}

	// The transition from (10, 0) runs along the rectangle. Its other end is
	// published just inside, which the existing curves alone cannot resolve.
	@Test
	void clippingRebuildsWhenRoundedVerticesMissTheRectangle() throws Exception {
		var input = reader.read("POLYGON ((0 0,10 0,10 5,60 5.01,10 5.02,10 10,0 10,0 0))");
		var clip = input.getEnvelopeInternal();
		var clipped = PolygonDiagram.of(input, BuildOptions.DEFAULT.withValidation(ValidationLevel.FULL)).clipTo(clip);
		assertTrue(clipped.diagram().constructionStrategy().isPresent());
		assertEquals(input.getArea(), area(clipped.interiorCells()), 1e-2);
		assertEquals(clip.getArea() - input.getArea(), area(clipped.exteriorCells()), 1e-2);
	}

	@Test
	void clippingAgainRestoresTheWholePolygon() throws Exception {
		Geometry input = reader.read("POLYGON ((0 0,8 0,8 3,3 3,3 8,0 8,0 0))");
		var domain = PolygonDiagram.of(input);
		assertSame(domain, domain.unclipped());
		// Misses the reflex corner, whose cell must be recognised again afterwards.
		var small = domain.clipTo(new Envelope(5, 7, 1, 5));
		assertTrue(small.interiorCells().stream().noneMatch(Cell::isPointCell));
		var wide = small.clipTo(new Envelope(-5, 13, -5, 13));
		assertSame(domain, wide.unclipped());
		assertEquals(input.getArea(), area(wide.interiorCells()), 1e-2);
		assertTrue(wide.interiorCells().stream().anyMatch(Cell::isPointCell));

		var axis = domain.medialAxis();
		for (var clipped : List.of(small, wide, domain.clipTo(input.getEnvelopeInternal()), domain.clipTo(new Envelope(20, 21, 20, 21)))) {
			assertEquals(axis.edges(), clipped.medialAxis().edges());
			assertEquals(axis.length(), clipped.medialAxis().length());
		}
	}

	@Test
	void clippingAwayFromThePolygonAndClippingEmptyInput() throws Exception {
		var clip = new Envelope(20, 30, 20, 30);
		var away = PolygonDiagram.of(reader.read("POLYGON ((0 0,8 0,8 3,3 3,3 8,0 8,0 0))")).clipTo(clip);
		assertTrue(away.interiorCells().isEmpty());
		assertEquals(clip.getArea(), area(away.exteriorCells()), 1e-2);
		var empty = PolygonDiagram.of(reader.read("POLYGON EMPTY"));
		assertTrue(empty.clipTo(clip).diagram().cells().isEmpty());
		assertThrows(IllegalArgumentException.class, () -> empty.clipTo(new Envelope()));
	}

	@Test
	void coveragesTileTheClipAndThePolygon() throws Exception {
		var input = reader.read("POLYGON ((0 0,12 0,12 12,0 12,0 0),(4 4,8 4,8 8,4 8,4 4))");
		var domain = PolygonDiagram.of(input);
		assertEquals(input.getArea(), domain.interiorCoverage(GF, 1e-4).stream().mapToDouble(Geometry::getArea).sum(), 1e-2);
		assertThrows(IllegalStateException.class, () -> domain.toCoverage(GF, 1e-4));
		assertThrows(IllegalStateException.class, () -> domain.exteriorCoverage(GF, 1e-4));

		var clip = new Envelope(-5, 17, -5, 17);
		var clipped = domain.clipTo(clip);
		var all = clipped.toCoverage(GF, 1e-4);
		var inside = clipped.interiorCoverage(GF, 1e-4);
		var outside = clipped.exteriorCoverage(GF, 1e-4);
		assertEquals(clipped.diagram().cells().size(), all.size());
		assertEquals(all.size(), inside.size() + outside.size());
		assertTrue(CoverageValidator.isValid(all.toArray(Geometry[]::new)));
		assertEquals(clip.getArea(), all.stream().mapToDouble(Geometry::getArea).sum(), 1e-9);
		assertTrue(inside.stream().allMatch(p -> input.contains(p.getInteriorPoint())));
		assertTrue(outside.stream().noneMatch(p -> input.contains(p.getInteriorPoint())));

		assertThrows(IllegalArgumentException.class, () -> clipped.toCoverage(GF, 0));
		assertTrue(PolygonDiagram.of(reader.read("POLYGON EMPTY")).toCoverage(GF, 1).isEmpty());
	}

	// A transition passes through the corner (84, 529) of the rectangle, up to
	// rounding. The cell beyond it collapses to that point.
	@Test
	void coverageOmitsCollapsedCells() throws Exception {
		var input = reader.read("POLYGON ((84 557,63 561,60 570,36 575,42 548,14 529,48 537,53 528,68 522,61 538,84 557))");
		var clip = new Envelope(14, 84, 529, 557);
		var clipped = PolygonDiagram.of(input).clipTo(clip);
		var all = clipped.toCoverage(GF, 1e-3);
		assertEquals(clipped.diagram().cells().size() - 1, all.size());
		assertEquals(clip.getArea(), all.stream().mapToDouble(Geometry::getArea).sum(), 1e-6);
	}

	@Test
	void segmentCoverageHalvesCorners() throws Exception {
		var domain = PolygonDiagram.of(reader.read("POLYGON ((0 0,10 0,10 10,0 10,0 0))"));
		assertThrows(IllegalStateException.class, () -> domain.segmentCoverage(GF, .01));
		var regions = domain.clipTo(new Envelope(-5, 15, -5, 15)).segmentCoverage(GF, .01);
		assertEquals(domain.segments(), List.copyOf(regions.keySet()));
		var bottom = regions.get(domain.segments().stream().filter(s -> s.segmentIndex() == 0).findFirst().orElseThrow());
		assertTrue(bottom.equalsTopo(reader.read("POLYGON ((-5 -5,15 -5,5 5,-5 -5))")), bottom::toString);
		assertThrows(UnsupportedOperationException.class, regions::clear);
		assertTrue(PolygonDiagram.of(reader.read("POLYGON EMPTY")).segmentCoverage(GF, 1).isEmpty());
	}

	// Four segments meet where the rings touch. The last input has a thin spike.
	@Test
	void segmentCoverageTilesTheClip() throws Exception {
		for (String wkt : List.of("POLYGON ((0 0,10 0,10 10,5 4,0 10,0 0))", "POLYGON ((0 0,12 0,12 12,0 12,0 0),(4 4,8 4,8 8,4 8,4 4))",
				"POLYGON ((0 0,10 0,10 10,0 10,0 0),(0 0,2 5,3 3,5 2,0 0))",
				"MULTIPOLYGON (((0 0,10 0,10 10,5 4,0 10,0 0)),((10 10,20 10,20 20,14 15,10 10)))",
				"POLYGON ((0 0,5 0,10 0,10 5,60 5.01,10 5.02,10 10,0 10,0 0))",
				"POLYGON ((84 557,63 561,60 570,36 575,42 548,14 529,48 537,53 528,68 522,61 538,84 557))")) {
			var input = reader.read(wkt);
			var domain = PolygonDiagram.of(input);
			var bounds = input.getEnvelopeInternal();
			var wide = new Envelope(bounds);
			wide.expandBy(5);
			var window = new Envelope(bounds.centre(), new Coordinate(bounds.getMinX() - 1, bounds.getMinY() - 1));
			for (var clip : List.of(wide, bounds, window)) {
				for (double tolerance : new double[] { 1e-3, 1 }) {
					var regions = domain.clipTo(clip).segmentCoverage(GF, tolerance);
					var tiles = regions.values().toArray(Geometry[]::new);
					assertTrue(CoverageValidator.isValid(tiles), wkt);
					assertEquals(clip.getArea(), Arrays.stream(tiles).mapToDouble(Geometry::getArea).sum(), 1e-6, wkt);
					if (clip == wide) {
						assertEquals(domain.segments(), List.copyOf(regions.keySet()), wkt);
						assertTrue(Arrays.stream(tiles).allMatch(Polygon.class::isInstance), wkt);
					}
				}
				domain.clipTo(clip).segmentCoverage(GF, 1e-3).forEach((segment, region) -> {
					var p = region.getInteriorPoint().getCoordinate();
					assertEquals(domain.diagram().distance(p), domain.diagram().site(segment.siteId()).distance(new Vec(p)), 3e-3, wkt);
				});
			}
		}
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
