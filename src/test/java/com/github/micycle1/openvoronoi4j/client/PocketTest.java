package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.io.WKTReader;
import org.locationtech.jts.operation.distance.IndexedFacetDistance;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.medialaxis.pruning.Pruning;
import com.github.micycle1.openvoronoi4j.pocket.*;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;

class PocketTest {
	private static final GeometryFactory GF = new GeometryFactory();
	private static final String RECT = "POLYGON ((0 0,10 0,10 4,0 4,0 0))";
	private static final String FRAME = "POLYGON ((0 0,12 0,12 12,0 12,0 0),(4 4,8 4,8 8,4 8,4 4))";
	private static final String MULTI = "MULTIPOLYGON (((0 0,4 0,4 4,0 4,0 0)),((5 0,7 0,7 2,5 2,5 0)))";

	private static Geometry read(String text) throws Exception {
		return new WKTReader(GF).read(text);
	}

	private static Point point(Vec p) {
		return GF.createPoint(p.coordinate());
	}

	@Test
	void diskWalkIncludesParabolasAndClosesIslandCycles() throws Exception {
		var shape = read(FRAME);
		var domain = PolygonDiagram.of(shape);
		var axis = domain.medialAxis();
		var plan = MedialAxisPocket.of(axis, 0.17);
		assertEquals(1, plan.components().size());
		var c = plan.components().get(0);
		assertEquals(axis.largestDisk().orElseThrow(), c.seed());
		var previous = c.seed();
		var visited = new HashSet<Vec>();
		visited.add(previous.center());
		for (var s : c.steps()) {
			assertEquals(!previous.center().equals(s.from().center()), s.restart());
			assertTrue(visited.contains(s.from().center()));
			assertTrue(s.cutWidth() <= 0.17 && s.cutWidth() > 0);
			previous = s.to();
			visited.add(previous.center());
			assertEquals(shape.getBoundary().distance(point(previous.center())), previous.radius(), 1e-10);
			assertFalse(previous.contacts().isEmpty());
			assertEquals(2, s.tangents().size());
			for (var tangent : s.tangents()) {
				Vec a = tangent.start(), b = tangent.end(), origin = s.from().center();
				assertEquals(s.from().radius(), a.distance(origin), 1e-10);
				assertEquals(s.to().radius(), b.distance(s.to().center()), 1e-10);
				assertEquals(0, (a.x() - origin.x()) * (a.x() - b.x()) + (a.y() - origin.y()) * (a.y() - b.y()), 1e-10);
			}
		}
		assertTrue(c.steps().stream().anyMatch(s -> s.restart()));
		for (var e : axis.edges()) {
			assertTrue(visited.contains(e.start().orElseThrow().point()));
			assertTrue(visited.contains(e.end().orElseThrow().point()));
		}
		assertThrows(UnsupportedOperationException.class, c.steps()::clear);
		assertThrows(IllegalArgumentException.class, () -> SpiralToolPath.of(domain, 0.17));
	}

	@Test
	void squareHasFourAdvancesWhenWidthAllowsAndPruningKeepsTheSeed() throws Exception {
		var axis = PolygonDiagram.of(read(MULTI)).medialAxis();
		var plan = MedialAxisPocket.of(axis, 1);
		assertEquals(2, plan.components().size());
		for (var c : plan.components()) {
			assertEquals(4, c.steps().size());
			assertEquals(3, c.steps().stream().filter(s -> s.restart()).count());
			for (var s : c.steps()) {
				assertEquals(0, s.to().radius());
				assertEquals(c.seed().radius() * (Math.sqrt(2) - 1), s.cutWidth(), 1e-12);
			}
		}
		var reduced = MedialAxisPocket.of(axis.prune(Pruning.length(100)), 0.2);
		for (int i = 0; i < 2; i++) {
			assertEquals(plan.components().get(i).seed(), reduced.components().get(i).seed());
			assertTrue(reduced.components().get(i).steps().isEmpty());
		}
	}

	@Test
	void balancedSpiralAndConstructionGeometry() throws Exception {
		var shape = read(RECT);
		var domain = PolygonDiagram.of(shape);
		var options = SpiralToolPath.Options.of(0.45).withSmoothing(0).withSamplingLength(1.3).withMaxLaps(13).withRetainConstruction(true);
		var path = SpiralToolPath.of(domain, options);
		var c = path.components().get(0);
		assertEquals(13, c.lapCount());
		assertEquals(13, c.laps().size());
		assertEquals(14, c.wavefronts().size());
		assertEquals(1, c.wavefronts().get(0).size());
		assertEquals(0, c.points().get(0).distance(new Vec(5, 2)), 1e-10);
		assertEquals(c.rawPoints(), c.points());
		assertTrue(path.toGeometry(GF).isSimple());
		for (var ring : c.wavefronts()) {
			assertEquals(ring.get(0), ring.get(ring.size() - 1));
		}
		for (var p : c.wavefronts().get(13)) {
			assertEquals(0, shape.getBoundary().distance(point(p)), 1e-10);
		}
		for (int i = 1; i < c.laps().size(); i++) {
			assertWithin(c.laps().get(i), c.laps().get(i - 1), 0.45);
			assertWithin(c.laps().get(i - 1), c.laps().get(i), 0.45);
		}
		Vec end = c.points().get(0);
		for (var turn : c.laps()) {
			assertEquals(end, turn.get(0));
			end = turn.get(turn.size() - 1);
		}
		assertEquals(end, c.points().get(c.points().size() - 1));
		assertEquals(0, shape.getBoundary().distance(point(end)), 1e-10);
		assertThrows(UnsupportedOperationException.class, c.laps().get(0)::clear);
		assertThrows(IllegalArgumentException.class, () -> SpiralToolPath.of(domain, options.withMaxLaps(12)));
	}

	private static void assertWithin(List<Vec> a, List<Vec> b, double step) {
		var line = GF.createLineString(b.stream().map(Vec::coordinate).toArray(Coordinate[]::new));
		for (Vec p : a) {
			assertTrue(line.distance(point(p)) <= step + 1e-10);
		}
	}

	@Test
	void singleLapAndFineDiskSteps() throws Exception {
		var domain = PolygonDiagram.of(read(RECT));
		var c = SpiralToolPath.of(domain, 1e12).components().get(0);
		assertEquals(1, c.lapCount());
		assertTrue(c.points().size() > 1);
		var plan = MedialAxisPocket.of(domain.medialAxis(), 0.25);
		assertTrue(plan.components().get(0).steps().stream()
				.filter(s -> s.to().radius() == 2).allMatch(s -> s.cutWidth() <= 0.25));
		assertThrows(IllegalArgumentException.class, () -> MedialAxisPocket.of(domain.medialAxis(), 1e-20));
		assertThrows(IllegalArgumentException.class, () -> SpiralToolPath.Options.of(1).withSamplingLength(-1));
	}

	@Test
	void independentSpiralsAndEmptyInputs() throws Exception {
		var domain = PolygonDiagram.of(read(MULTI));
		var paths = SpiralToolPath.of(domain, 0.25);
		assertEquals(2, paths.toGeometry(GF).getNumGeometries());
		assertEquals(paths, SpiralToolPath.of(domain, 0.25));
		var empty = PolygonDiagram.of(read("POLYGON EMPTY"));
		assertTrue(SpiralToolPath.of(empty, 1).toGeometry(GF).isEmpty());
		assertTrue(MedialAxisPocket.of(empty.medialAxis(), 1).components().isEmpty());
	}

	@Test
	void smoothedConcaveSpiralsCoverLobes() {
		for (int n : List.of(14, 240)) {
			var coords = new Coordinate[n + 1];
			for (int i = 0; i < n; i++) {
				double a = 2 * Math.PI * i / n;
				double r = n == 14 ? (i % 2 == 0 ? 0.7 : 0.3) : 0.45 + 0.18 * Math.sin(3 * a) + 0.08 * Math.cos(7 * a);
				coords[i] = new Coordinate(r * Math.cos(a), r * Math.sin(a));
			}
			coords[n] = coords[0];
			var shape = GF.createPolygon(coords);
			var path = SpiralToolPath.of(PolygonDiagram.of(shape), 0.03);
			var c = path.components().get(0);
			assertTrue(c.laps().isEmpty() && c.wavefronts().isEmpty());
			assertNotEquals(c.rawPoints(), c.points());
			var lines = path.toGeometry(GF);
			assertTrue(lines.isSimple());
			assertTrue(shape.buffer(1e-10).covers(lines));
			var distance = new IndexedFacetDistance(lines);
			for (int i = -24; i <= 24; i++) {
				for (int j = -24; j <= 24; j++) {
					var p = point(new Vec(i * 0.03, j * 0.03));
					if (shape.contains(p)) {
						assertTrue(distance.distance(p) <= 0.030001, p::toString);
					}
				}
			}
		}
	}

	@Test
	void optionsStartFromDefaultsAndChangeOneSettingAtATime() {
		var options = SpiralToolPath.Options.of(2);
		assertEquals(new SpiralToolPath.Options(2, 0.5, 2, 2000, false, 0.02), options);
		assertEquals(new SpiralToolPath.Options(2, 1, 3, 4, true, 5), options.withSmoothing(1).withSamplingLength(3)
				.withMaxLaps(4).withRetainConstruction(true).withTolerance(5));
	}

	@Test
	void spiralsWorkFarFromTheOrigin() {
		// Magnitude of projected map coordinates, where one ulp exceeds step * 1e-10.
		var shift = AffineTransformation.translationInstance(5e6, 5e6);
		var random = new Random(2);
		for (int k = 0; k < 60; k++) {
			int n = 5 + random.nextInt(40);
			var coords = new Coordinate[n + 1];
			for (int i = 0; i < n; i++) {
				double a = 2 * Math.PI * (i + 0.8 * random.nextDouble()) / n, r = 1 + 4 * random.nextDouble();
				coords[i] = new Coordinate(r * Math.cos(a), r * Math.sin(a));
			}
			coords[n] = coords[0];
			var shape = shift.transform(GF.createPolygon(coords));
			var path = SpiralToolPath.of(PolygonDiagram.of(shape), 0.5);
			var c = path.components().get(0);
			assertNotEquals(c.rawPoints(), c.points());
			assertTrue(path.toGeometry(GF).isSimple());
			assertEquals(0, shape.getBoundary().distance(point(c.points().get(c.points().size() - 1))), 1e-8);
		}
	}

	@Test
	void splineTolerancePreservesTheRawSpiral() throws Exception {
		var domain = PolygonDiagram.of(read(RECT));
		var settings = SpiralToolPath.Options.of(0.25).withRetainConstruction(true);
		assertEquals(0.0025, settings.tolerance());
		var fine = SpiralToolPath.of(domain, settings.withTolerance(0.0001)).components().get(0);
		var coarse = SpiralToolPath.of(domain, settings.withTolerance(0.01)).components().get(0);
		assertEquals(fine.rawPoints(), coarse.rawPoints());
		assertEquals(fine.laps(), coarse.laps());
		assertEquals(fine.wavefronts(), coarse.wavefronts());
		assertTrue(fine.points().size() > coarse.points().size());
		for (double invalid : new double[] { 0, -1, Double.NaN, Double.POSITIVE_INFINITY }) {
			assertThrows(IllegalArgumentException.class, () -> settings.withTolerance(invalid));
		}
	}

	@Test
	void invalidSettings() throws Exception {
		var domain = PolygonDiagram.of(read(RECT));
		for (double bad : new double[] { 0, -1, Double.NaN, Double.POSITIVE_INFINITY }) {
			assertThrows(IllegalArgumentException.class, () -> SpiralToolPath.of(domain, bad));
			assertThrows(IllegalArgumentException.class, () -> MedialAxisPocket.of(domain.medialAxis(), bad));
		}
		assertThrows(IllegalArgumentException.class, () -> SpiralToolPath.Options.of(1).withSmoothing(Double.NaN));
		assertThrows(IllegalArgumentException.class, () -> SpiralToolPath.Options.of(1).withSmoothing(1.1));
		assertThrows(IllegalArgumentException.class, () -> SpiralToolPath.Options.of(1).withMaxLaps(0));
		assertThrows(IllegalArgumentException.class, () -> SpiralToolPath.of(domain, 1e-20));
	}
}
