package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.coverage.CoverageValidator;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.io.WKTReader;
import org.locationtech.jts.operation.union.UnaryUnionOp;

import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.medialaxis.*;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.topology.*;

class MedialAxisTest {
	private static final GeometryFactory FACTORY = new GeometryFactory();
	private static final String RECT = "POLYGON ((0 0,10 0,10 4,0 4,0 0))";
	private static final String ELBOW = "POLYGON ((0 0,8 0,8 3,3 3,3 8,0 8,0 0))";
	private static final String FRAME = "POLYGON ((0 0,12 0,12 12,0 12,0 0),(4 4,8 4,8 8,4 8,4 4))";

	private static Geometry read(String wkt) throws Exception {
		return new WKTReader(FACTORY).read(wkt);
	}

	@Test
	void rectangleHasFourCornerBranchesAndACentralPlateau() throws Exception {
		var axis = PolygonDiagram.of(read(RECT)).medialAxis();
		assertEquals(6, axis.nodes().size());
		assertEquals(4, axis.leaves().size());
		assertEquals(2, axis.junctions().size());
		assertEquals(5, axis.branches().size());
		assertEquals(4, axis.regions().size());
		assertEquals(6 + 8 * Math.sqrt(2), axis.length(), 1e-12);
		assertEquals(4, axis.branches().stream().filter(MedialBranch::isTerminal).count());
		assertTrue(axis.branches().stream().allMatch(MedialBranch::isBridge));
		assertTrue(axis.leaves().stream().allMatch(n -> n.radius() == 0));
		var plateau = axis.branches().stream().filter(b -> !b.isTerminal()).findFirst().orElseThrow();
		assertEquals(2, plateau.minimumRadius());
		assertEquals(2, plateau.maximumRadius());
		assertEquals(6, plateau.length(), 1e-12);
		var disk = axis.largestDisk().orElseThrow();
		assertEquals(2, disk.radius());
		assertEquals(3, disk.contacts().size());
		assertEquals(disk, axis.components().get(0).largestDisk());
		assertEquals(disk, PolygonDiagram.of(read(RECT)).medialAxis().largestDisk().orElseThrow());
		assertThrows(UnsupportedOperationException.class, () -> disk.contacts().clear());
		assertThrows(UnsupportedOperationException.class, () -> plateau.path().clear());
		assertThrows(UnsupportedOperationException.class, () -> plateau.start().branches().clear());
	}

	@Test
	void squareAndTriangleHaveKnownIncircle() throws Exception {
		var square = PolygonDiagram.of(read("POLYGON ((0 0,4 0,4 4,0 4,0 0))")).medialAxis();
		assertEquals(1, square.junctions().size());
		var center = square.junctions().get(0);
		assertEquals(4, center.degree());
		assertEquals(4, center.contacts().size());
		assertEquals(new Vec(2, 2), center.position());
		assertEquals(center.disk(), square.largestDisk().orElseThrow());
		var triangle = PolygonDiagram.of(read("POLYGON ((0 0,4 0,0 3,0 0))")).medialAxis();
		var disk = triangle.largestDisk().orElseThrow();
		assertEquals(1, disk.radius(), 1e-12);
		assertEquals(0, disk.center().distance(new Vec(1, 1)), 1e-12);
	}

	@Test
	void curvedBranchesKeepTheirGeometryAndDissolveTheTwoCornerSeams() throws Exception {
		var poly = read(ELBOW);
		var domain = PolygonDiagram.of(poly);
		var axis = MedialAxis.of(domain);
		assertEquals(5, axis.regions().size());
		assertTrue(axis.regions().stream().anyMatch(r -> r.cells().size() == 3));
		assertTrue(axis.branches().size() < axis.edges().size());
		assertTrue(axis.branches().stream().anyMatch(b -> b.path().size() > 1 && b.path().stream().anyMatch(h -> h.edge().curve() instanceof Curve.Parabola)));
		assertTrue(axis.toGeometry(FACTORY, .001).getNumPoints() > axis.toGeometry(FACTORY, .1).getNumPoints());
		assertEquals(axis.length(), axis.toGeometry(FACTORY, 1e-5).getLength(), 1e-4);
		assertEquals(domain.interiorBisectors(), axis.edges());
		assertEquals(domain.interiorCells().size(), axis.regions().stream().mapToInt(r -> r.cells().size()).sum());
	}

	@Test
	void cyclesAndComponents() throws Exception {
		var frame = PolygonDiagram.of(read(FRAME)).medialAxis();
		assertEquals(1, frame.components().size());
		assertEquals(1, frame.components().get(0).cycleRank());
		assertEquals(4, frame.branches().stream().filter(MedialBranch::isOnCycle).count());
		assertEquals(4, frame.branches().stream().filter(MedialBranch::isBridge).count());
		assertEquals(1, frame.regions().stream().filter(r -> r.boundaries().size() == 2).count());
		assertEquals(1, frame.toCoverage(FACTORY, .01).stream().mapToInt(Polygon::getNumInteriorRing).sum());

		var two = read("POLYGON ((0 0,20 0,20 12,0 12,0 0),(3 4,6 4,6 7,3 7,3 4),(12 4,16 4,16 8,12 8,12 4))");
		check(two, 1, 2);
		for (String wkt : List.of("MULTIPOLYGON (((0 0,4 0,4 4,0 4,0 0)),((6 0,8 0,8 2,6 2,6 0)))",
				"MULTIPOLYGON (((0 0,4 0,4 4,0 4,0 0)),((4 4,6 4,6 6,4 6,4 4)))")) {
			var input = read(wkt);
			check(input, 2, 0);
			var axis = PolygonDiagram.of(input).medialAxis();
			assertEquals(List.of(1.0, 2.0), axis.components().stream().map(c -> c.largestDisk().radius()).sorted().toList());
			assertEquals(2, axis.largestDisk().orElseThrow().radius());
		}
	}

	@Test
	void indentedHoleKeepsSpurInAxisWithoutSlittingTheTile() throws Exception {
		var shape = read("POLYGON ((0 0,20 0,20 20,0 20,0 0),(5 5,15 5,15 15,10 12,5 15,5 5))");
		check(shape, 1, 1);
		var axis = PolygonDiagram.of(shape).medialAxis();
		assertEquals(5, axis.leaves().size());
		var tile = axis.regions().stream().filter(r -> r.boundaries().size() == 2).findFirst().orElseThrow();
		assertTrue(axis.edges().stream().anyMatch(e -> e.cells().stream().allMatch(tile.cells()::contains)));
		for (var ring : tile.boundaries()) {
			for (var h : ring) {
				assertFalse(tile.cells().contains(h.oppositeCell().orElseThrow()));
			}
		}
	}

	@Test
	void coverageAndGraphInvariants() throws Exception {
		check(read(RECT), 1, 0);
		check(read(ELBOW), 1, 0);
		check(read(FRAME), 1, 1);
		check(read("POLYGON ((0 0,5 0,10 0,10 5,0 5,0 0))"), 1, 0);
		check(read("POLYGON ((0 0,10 0,10 10,7 10,7 3,3 3,3 10,0 10,0 0))"), 1, 0);
	}

	private static void check(Geometry input, int components, int holes) {
		var domain = PolygonDiagram.of(input);
		var axis = domain.medialAxis();
		assertEquals(components, axis.components().size());
		assertEquals(holes, axis.components().stream().mapToInt(MedialComponent::cycleRank).sum());
		assertEquals(holes, axis.branches().size() - axis.nodes().size() + components);
		assertEquals(axis.length(), axis.components().stream().mapToDouble(MedialComponent::length).sum(), 1e-10);
		assertEquals(2 * axis.branches().size(), axis.nodes().stream().mapToInt(MedialNode::degree).sum());
		var used = new HashSet<Edge>();
		for (var branch : axis.branches()) {
			assertEquals(branch.isBridge(), disconnects(branch));
			var v = branch.start().vertex();
			for (int i = 0; i < branch.path().size(); i++) {
				var h = branch.path().get(i);
				assertSame(v, h.source().orElseThrow());
				v = h.target().orElseThrow();
				assertTrue(used.add(h.edge()));
				var curve = h.edge().curve();
				var disk = branch.diskAt(i, (curve.min() + curve.max()) / 2);
				assertTrue(disk.contacts().size() >= 2);
				assertEquals(input.getBoundary().distance(FACTORY.createPoint(disk.center().coordinate())), disk.radius(), 1e-9);
				for (Vec contact : disk.contacts()) {
					assertEquals(disk.radius(), contact.distance(disk.center()), 1e-9);
				}
				assertTrue(branch.minimumRadius() <= disk.radius() + 1e-10);
				assertTrue(branch.maximumRadius() >= disk.radius() - 1e-10);
			}
			assertSame(v, branch.end().vertex());
		}
		assertEquals(new HashSet<>(domain.interiorBisectors()), used);
		var cells = new HashSet<Cell>();
		for (var region : axis.regions()) {
			for (var cell : region.cells()) {
				assertTrue(cells.add(cell));
			}
			for (var ring : region.boundaries()) {
				var v = ring.get(ring.size() - 1).target();
				for (HalfEdge h : ring) {
					assertEquals(v, h.source());
					v = h.target();
					assertNotEquals(Edge.Role.FEATURE_TRANSITION, h.edge().role());
				}
			}
		}
		assertEquals(new HashSet<>(domain.interiorCells()), cells);
		var tiles = axis.toCoverage(FACTORY, .001);
		assertTrue(tiles.stream().allMatch(Polygon::isValid));
		assertTrue(CoverageValidator.isValid(tiles.toArray(Polygon[]::new)));
		assertEquals(input.getArea(), tiles.stream().mapToDouble(Polygon::getArea).sum(), 1e-8);
		assertTrue(UnaryUnionOp.union(tiles).equalsTopo(input));
		assertEquals(axis.branches().size(), axis.toGeometry(FACTORY, .001).getNumGeometries());
	}

	// Independent bridge oracle: can the endpoints still reach one another?
	private static boolean disconnects(MedialBranch removed) {
		var seen = new HashSet<MedialNode>();
		var queue = new ArrayDeque<MedialNode>();
		queue.add(removed.start());
		while (!queue.isEmpty()) {
			var node = queue.remove();
			if (!seen.add(node)) {
				continue;
			}
			for (var b : node.branches()) {
				if (b != removed) {
					queue.add(b.start() == node ? b.end() : b.start());
				}
			}
		}
		return !seen.contains(removed.end());
	}

	@Test
	void emptyInputAndInvalidTolerance() throws Exception {
		var axis = PolygonDiagram.of(read("POLYGON EMPTY")).medialAxis();
		assertTrue(axis.nodes().isEmpty());
		assertTrue(axis.components().isEmpty());
		assertTrue(axis.largestDisk().isEmpty());
		assertTrue(axis.toCoverage(FACTORY, .1).isEmpty());
		assertTrue(axis.toGeometry(FACTORY, .1).isEmpty());
		assertThrows(IllegalArgumentException.class, () -> axis.toCoverage(FACTORY, 0));
		assertThrows(IllegalArgumentException.class, () -> axis.toGeometry(FACTORY, Double.NaN));
	}
}
