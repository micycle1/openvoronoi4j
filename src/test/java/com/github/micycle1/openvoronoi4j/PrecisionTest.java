package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;

import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.query.Location;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;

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
	void nearbyCrossingsKeepTheirParabolicSpan() {
		double d = 0x1p-45;
		for (ConstructionStrategy strategy : ConstructionStrategy.values()) {
			var b = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withStrategy(strategy).withMaxFallbackSites(0));
			b.addPoint(-d, 1);
			b.addPoint(0, 1);
			b.addPoint(d, 1);
			b.addSegment(-1, 0, 1, 0);
			var diagram = b.build();
			diagram.validate(ValidationLevel.FULL).throwIfInvalid();
			var arc = diagram.bisectors().stream().filter(e -> e.curve() instanceof Curve.Parabola && e.curve().origin().x() == 0)
					.findFirst().orElseThrow();
			assertEquals(-d / 2, arc.forward().source().orElseThrow().point().x());
			assertEquals(d / 2, arc.reverse().source().orElseThrow().point().x());
		}
	}

	@Test
	void nearbyPerimeterContactsRemainDistinct() {
		double d = 0x1p-45;
		var b = VoronoiDiagram.builder();
		b.addPoint(-d, 1);
		b.addPoint(0, 1);
		b.addPoint(d, 1);
		var box = new org.locationtech.jts.geom.Envelope(-1, 1, -1, 2);
		for (var diagram : java.util.List.of(b.build().clipTo(box), b.clipTo(box).build())) {
			diagram.validate(ValidationLevel.FULL).throwIfInvalid();
			assertEquals(8, diagram.vertices().size());
			assertEquals(10, diagram.edges().size());
			assertEquals(2, diagram.edges().stream().filter(e -> e.role() == Edge.Role.CLIP_BOUNDARY && e.curve().length() == d).count());
		}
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
