package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.geom.GeometryFactory;

import com.github.micycle1.openvoronoi4j.BuildOptions;
import com.github.micycle1.openvoronoi4j.ConstructionStrategy;
import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.query.Location;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;

class PublicApiTest {
	@Test
	void mixedDiagramAndExport() {
		var builder = VoronoiDiagram.builder();
		var point = builder.addPoint(5, 4, "sensor");
		builder.addSegment(0, 0, 10, 0, "wall");
		var diagram = builder.clipTo(new Envelope(-2, 12, -2, 8)).build();

		assertSame(point, diagram.nearestSite(5, 3).site().id());
		assertEquals(2, diagram.nearestTies(5, 2).size());
		assertEquals(diagram.cellsOf(point), diagram.cellsTagged("sensor"));
		var factory = new GeometryFactory();
		for (Cell cell : diagram.cells()) {
			assertTrue(cell.toPolygon(factory, 0.01).isValid());
		}
		var edge = diagram.bisectors().stream().filter(e -> e.curve() instanceof Curve.Parabola).findFirst().orElseThrow();
		double t = edge.curve().min();
		assertEquals(edge.clearance(t), edge.clearance().at(t));
		for (double invalid : new double[] { Math.nextDown(t), Math.nextUp(edge.curve().max()), Double.NaN }) {
			assertThrows(IllegalArgumentException.class, () -> edge.clearance(invalid));
			assertThrows(IllegalArgumentException.class, () -> edge.clearance().at(invalid));
		}
	}

	@Test
	void clippingIsLocalToEachSnapshot() {
		var builder = VoronoiDiagram.builder();
		var site = builder.addPoint(0, 0);
		var bounds = new Envelope(-1, 1, -1, 1);
		builder.clipTo(bounds);
		bounds.expandBy(10);
		var clipped = builder.build();
		clipped.clipEnvelope().orElseThrow().expandBy(10);
		var plane = builder.clearClip().build();
		assertTrue(plane.clipEnvelope().isEmpty());
		assertInstanceOf(Location.OutsideDomain.class, clipped.locate(2, 0));
		assertSame(site, clipped.nearestSite(2, 0).site().id());
		assertInstanceOf(Location.CellLocation.class, plane.locate(2, 0));
		assertInstanceOf(Location.CellLocation.class, clipped.clipTo(bounds).locate(2, 0));
		assertThrows(IllegalArgumentException.class, () -> plane.clipTo(new Envelope()));
	}

	@Test
	void optionCopiesKeepIndependentSettings() {
		var settings = BuildOptions.DEFAULT.withStrategy(ConstructionStrategy.EXHAUSTIVE)
				.withMaxFallbackSites(0).withValidation(ValidationLevel.FULL).withMaxWindowExpansions(10);
		assertEquals(new BuildOptions(10, 0, ValidationLevel.FULL, ConstructionStrategy.EXHAUSTIVE), settings);
		assertThrows(IllegalArgumentException.class, () -> settings.withMaxWindowExpansions(-1));
	}
}
