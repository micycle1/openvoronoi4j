package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class PrecisionTest {
	@Test
	void nearlyCocircularEventsStayDistinct() {
		var b = VoronoiDiagram.builder();
		b.addPoint(-1, -1);
		b.addPoint(1, -1);
		b.addPoint(1, 1);
		b.addPoint(-1, 1 + 0x1p-44);
		var d = b.build();
		assertEquals(2, d.vertices().size());
		assertEquals(5, d.edges().size());
		var reference = b.options(BuildOptions.DEFAULT.withStrategy(ConstructionStrategy.EXHAUSTIVE)).build();
		assertEquals(2, reference.vertices().size());
		assertEquals(5, reference.edges().size());
		assertEquals(5, b.clipTo(new org.locationtech.jts.geom.Envelope(-2, 2, -2, 2)).build().bisectors().size());
	}

	@Test
	void normalizationPreservesInteriorPoint() {
		var b = VoronoiDiagram.builder();
		b.addPoint(-1, 0);
		b.addPoint(0, 0x1p-54);
		b.addPoint(1, 0);
		b.addPoint(0, 2);
		var d = b.build();
		assertTrue(d.fallbackReason().isEmpty());
		assertEquals(3, d.vertices().size());
		assertEquals(6, d.edges().size());
	}

	@Test
	void longSegmentContact() {
		var b = VoronoiDiagram.builder();
		b.addSegment(-0x1p54, 0, 0x1p54, 0);
		var d = b.build();
		assertEquals(0, d.distance(1, 0));
		assertEquals(new Vec(1, 0), d.nearestSite(1, 1).contact());
	}

	@Test
	void longDiagonalPreservesSmallOffsets() {
		var b = VoronoiDiagram.builder();
		b.addSegment(-0x1p54, -0x1p54, 0x1p54, 0x1p54);
		var d = b.build();
		assertEquals(new Vec(1.5, 1.5), d.nearestSite(1, 2).contact());
		assertEquals(Math.sqrt(.5), d.distance(1, 2), 1e-16);
		assertEquals(0, d.distance(1, 1));
	}

	@Test
	void diagonalDistanceSurvivesRoundedContact() {
		double x = 0x1p50;
		var b = VoronoiDiagram.builder();
		b.addSegment(x, x, x + 2, x + 2);
		var d = b.build();
		var hit = d.nearestSite(x, x + .25);
		assertEquals(new Vec(x, x), hit.contact());
		assertEquals(.25 / Math.sqrt(2), hit.distance(), 1e-16);
		var location = assertInstanceOf(Location.CellLocation.class, d.locate(x, x + .25));
		assertInstanceOf(Feature.Segment.class, location.cell().feature());
		assertInstanceOf(Location.EdgeLocation.class, d.locate(x - .25, x + .25));
	}

	@Test
	void translatedGeneratorIsInsideCell() {
		double x = 0x1p50;
		var b = VoronoiDiagram.builder();
		b.addPoint(x, 0);
		b.addPoint(x + 2, 0);
		var d = b.build();
		assertInstanceOf(Location.CellLocation.class, d.locate(x, 0));
		assertInstanceOf(Location.EdgeLocation.class, d.locate(x + 1, 0));
	}
}
