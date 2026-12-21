package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.operation.union.UnaryUnionOp;

import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.PointSite;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.topology.Cell;

class TagAndPolygonTest {
	private static final GeometryFactory GF = new GeometryFactory();
	private static final Envelope CLIP = new Envelope(-4, 12, -4, 6);

	private static Polygon square(double x, double y, double size) {
		return GF.createPolygon(new Coordinate[] { new Coordinate(x, y), new Coordinate(x + size, y), new Coordinate(x + size, y + size),
				new Coordinate(x, y + size), new Coordinate(x, y) });
	}

	private static VoronoiBuilder twoSquaresAndAPoint() {
		var b = VoronoiDiagram.builder();
		b.addBoundary(square(0, 0, 2), "A");
		b.addBoundary(square(5, 0, 2), "B");
		b.addPoint(3.5, 4);
		return b;
	}

	@Test
	void tagsGroupCellsBySite() {
		var d = twoSquaresAndAPoint().clipTo(CLIP).build();
		assertEquals(Set.of("A", "B"), d.cellsByTag().keySet());
		for (String tag : List.of("A", "B")) {
			var cells = d.cellsTagged(tag);
			// 4 segments x 2 sides + 4 corner cells
			assertEquals(12, cells.size());
			assertEquals(cells.size(), new HashSet<>(cells).size());
			for (Cell c : cells) {
				assertTrue(c.owners().stream().anyMatch(s -> s.tag().equals(Optional.of(tag))));
			}
		}
		assertTrue(d.cellsTagged("missing").isEmpty());
		long untagged = d.sites().stream().filter(s -> s.tag().isEmpty()).count();
		assertEquals(1, untagged);
		assertEquals(d.cells().size() - 1, d.cellsByTag().values().stream().mapToInt(List::size).sum());
	}

	@Test
	void tagsSurviveSnapshots() {
		var b = VoronoiDiagram.builder();
		b.addPoint(0, 0, "p");
		b.addPoint(4, 0, "q");
		b.addPoint(2, 3);
		var d = b.build().withSegment(0, 0, 4, 0, "seg");
		assertEquals(Optional.of("seg"), d.sites().get(d.sites().size() - 1).tag());
		var clipped = d.clipTo(CLIP);
		assertEquals(Set.of("p", "q", "seg"), clipped.cellsByTag().keySet());
	}

	@Test
	void conflictingPointTagsAreRejected() {
		var b = VoronoiDiagram.builder();
		var id = b.addPoint(1, 1, "x");
		assertSame(id, b.addPoint(1, 1, "x"));
		assertThrows(IllegalArgumentException.class, () -> b.addPoint(1, 1, "y"));
		assertThrows(IllegalArgumentException.class, () -> b.addPoint(1, 1));
	}

	@Test
	void cellPolygonsTileTheClipWindow() {
		var d = twoSquaresAndAPoint().clipTo(CLIP).build();
		double tolerance = 1e-3, area = 0;
		var polygons = new HashMap<Cell, Polygon>();
		for (Cell c : d.cells()) {
			Polygon p = c.toPolygon(GF, tolerance);
			assertTrue(p.isValid(), () -> "invalid " + c.id() + ": " + p);
			area += p.getArea();
			polygons.put(c, p);
		}
		// The two square interiors are cells too, so the cells tile the whole window.
		assertEquals(CLIP.getArea(), area, 1e-2);
		var rnd = new Random(7);
		for (int i = 0; i < 500; i++) {
			double x = CLIP.getMinX() + rnd.nextDouble() * CLIP.getWidth(), y = CLIP.getMinY() + rnd.nextDouble() * CLIP.getHeight();
			var pt = GF.createPoint(new Coordinate(x, y));
			for (Cell c : d.locate(x, y).cells()) {
				assertTrue(polygons.get(c).distance(pt) <= tolerance, () -> pt + " outside polygon of " + c.id());
			}
		}
	}

	@Test
	void taggedCellsMergeIntoOneZone() {
		var d = twoSquaresAndAPoint().clipTo(CLIP).build();
		var zone = UnaryUnionOp.union(d.cellsTagged("A").stream().map(c -> (Geometry) c.toPolygon(GF, 1e-3)).toList());
		assertTrue(zone.isValid());
		assertTrue(zone instanceof Polygon, zone::getGeometryType);
		assertTrue(zone.buffer(1e-9).contains(square(0, 0, 2)));
		assertFalse(zone.intersects(GF.createPoint(new Coordinate(6, 1))));
	}

	@Test
	void addGeometryWalksPointsLinesAndPolygons() throws Exception {
		var reader = new org.locationtech.jts.io.WKTReader(GF);
		var g = reader.read("GEOMETRYCOLLECTION (MULTIPOINT ((10 0), (10 4)), LINESTRING (-2 -2, -2 -2, -2 4), "
				+ "MULTIPOLYGON (((0 0, 4 0, 4 4, 0 4, 0 0), (1 1, 1 3, 3 3, 3 1, 1 1))), POINT EMPTY)");
		var b = VoronoiDiagram.builder().addGeometry(g, "g");
		var d = b.clipTo(new Envelope(-5, 14, -5, 8)).build();
		long points = d.sites().stream().filter(s -> s instanceof PointSite).count();
		long segments = d.sites().stream().filter(s -> s instanceof SegmentSite).count();
		// 2 points; 1 line segment (repeated vertex dropped) + 4 shell + 4 hole
		assertEquals(2, points);
		assertEquals(9, segments);
		assertTrue(d.sites().stream().allMatch(s -> s.tag().equals(Optional.of("g"))));
		assertEquals(d.cells().size(), d.cellsTagged("g").size());
		assertThrows(IllegalArgumentException.class,
				() -> VoronoiDiagram.builder().addGeometry(reader.read("LINESTRING (0 0, 4 4)")).addGeometry(reader.read("LINESTRING (0 4, 4 0)")).build());
	}

	@Test
	void boundaryLeftSideIsInterior() throws Exception {
		var reader = new org.locationtech.jts.io.WKTReader(GF);
		// Same polygon with hole, rings given counter-clockwise/clockwise and the
		// reverse.
		for (String wkt : List.of("POLYGON ((0 0, 6 0, 6 4, 0 4, 0 0), (2 1, 2 3, 4 3, 4 1, 2 1))",
				"POLYGON ((0 0, 0 4, 6 4, 6 0, 0 0), (2 1, 4 1, 4 3, 2 3, 2 1))")) {
			var polygon = (Polygon) reader.read(wkt);
			var d = VoronoiDiagram.builder().addBoundary(polygon).clipTo(new Envelope(-3, 9, -3, 7)).build();
			var inside = polygon.buffer(1e-6);
			int left = 0;
			for (Cell c : d.cells()) {
				if (!(c.feature() instanceof Feature.Segment)) {
					continue;
				}
				var p = c.toPolygon(GF, 1e-3);
				if (c.side() == Cell.Side.LEFT) {
					left++;
					assertTrue(inside.contains(p), () -> wkt + ": LEFT cell outside polygon " + p);
				} else {
					assertTrue(p.intersection(polygon).getArea() < 1e-6, () -> wkt + ": RIGHT cell inside polygon " + p);
				}
			}
			assertEquals(8, left);
		}
	}

	@Test
	void unboundedCellsAreRejected() {
		var d = twoSquaresAndAPoint().build();
		var open = d.cells().stream().filter(Cell::isUnbounded).findFirst().orElseThrow();
		assertThrows(IllegalStateException.class, () -> open.toPolygon(GF, 1e-3));
	}
}
