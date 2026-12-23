package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;

import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;

class ConstructionPrecisionTest {
	@Test
	void perimeterContactsCanRoundToTheSameCoordinate() {
		// Both perpendicular bisectors round to x=1. Their separation is
		// half the distance between the two outer sites.
		var box = new org.locationtech.jts.geom.Envelope(-2, 2, -2, 2);
		for (ConstructionStrategy strategy : ConstructionStrategy.values()) {
			var b = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withStrategy(strategy)
					.withValidation(ValidationLevel.FULL).withMaxFallbackSites(0));
			b.addPoint(Math.nextDown(1.0), 0);
			b.addPoint(1, 0);
			b.addPoint(Math.nextUp(1.0), 0);
			for (var d : java.util.List.of(b.build().clipTo(box), b.clipTo(box).build())) {
				assertEquals(3, d.cells().size());
				assertEquals(8, d.vertices().size());
				assertEquals(2, d.edges().stream().filter(e -> e.curve().length() == 3 * 0x1p-54).count());
			}
		}
	}

	@Test
	void splitLineAndGenuineBendHaveDifferentExteriors() {
		// At x=0 the projection onto each spoke reaches the outer tip at
		// y=-1/h. No such finite transition exists for a straight line.
		for (ConstructionStrategy strategy : ConstructionStrategy.values()) {
			for (double h : new double[] { 0, 0x1p-54, -0x1p-54 }) {
				for (int first : new int[] { -1, 1 }) {
					var builder = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withStrategy(strategy)
							.withMaxFallbackSites(0).withValidation(ValidationLevel.FULL));
					builder.addSegment(first, 0, 0, h);
					builder.addSegment(0, h, -first, 0);
					var diagram = builder.build();
					var remote = diagram.vertices().stream().filter(v -> Math.abs(v.point().y()) > 1).toList();
					assertEquals(h == 0 ? 0 : 1, remote.size());
					if (h != 0) {
						assertEquals(new Vec(0, -1 / h), remote.get(0).point());
					}
				}
			}
		}
	}

	@Test
	void supportingLineIntersectionOutsideBothSegmentsIsInactive() {
		// The two supporting lines intersect well past their projection
		// strips. The nearest contacts there must be endpoints.
		for (ConstructionStrategy strategy : ConstructionStrategy.values()) {
			var builder = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withStrategy(strategy)
					.withMaxFallbackSites(0).withValidation(ValidationLevel.FULL));
			builder.addSegment(0, 0, 1, 0);
			builder.addSegment(0, 1, 1, Math.nextDown(1.0));
			var d = builder.build();
			assertTrue(d.vertices().stream().allMatch(v -> v.point().distance(new Vec(0, 0)) < 2));
		}
	}

	@Test
	void insertingAtTheFocusPreservesTheOtherArcOnce() {
		// (4,2) cuts the old parabola y = 2 + (x-4)^2/8 in two.
		// Inserting the diagonal removes only the left arc.
		for (ConstructionStrategy strategy : ConstructionStrategy.values()) {
			var b = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withStrategy(strategy)
					.withMaxFallbackSites(0).withValidation(ValidationLevel.FULL));
			b.addPoint(4, 2);
			b.addSegment(0, 0, 10, 0);
			b.addSegment(0, 0, 4, 4);
			var arcs = b.build().bisectors().stream().map(e -> e.curve())
					.filter(c -> c instanceof Curve.Parabola && c.origin().equals(new Vec(4, 2))).toList();
			assertEquals(1, arcs.size());
			assertEquals(Math.sqrt(8), arcs.get(0).min(), 1e-14);
			assertEquals(6, arcs.get(0).max(), 1e-14);
		}
	}

	@Test
	void shiftedArcPreservesFocusLengthAndTangent() {
		var arc = new Curve.Parabola(new Vec(1, 1), new Vec(1, 0), new Vec(0, 1), 0, 0x1p-55, 1);
		assertEquals(new Vec(0, .25), arc.focus());
		assertEquals(new Vec(1, 2), arc.tangent(0));
		assertEquals(Math.sqrt(5) * 0x1p-55, arc.length(), 1e-30);
	}

	@Test
	void remoteCentreIsFiniteOnEitherSideOfCollinearity() {
		for (ConstructionStrategy strategy : ConstructionStrategy.values()) {
			for (double h : new double[] { 0, 0x1p-54, -0x1p-54 }) {
				var builder = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withStrategy(strategy)
						.withValidation(ValidationLevel.FULL).withMaxFallbackSites(0));
				builder.addPoint(-1, 0);
				builder.addPoint(0, h);
				builder.addPoint(1, 0);
				var diagram = builder.build();
				assertEquals(h == 0 ? 0 : 1, diagram.vertices().size());
				if (h != 0) {
					var centre = diagram.vertices().get(0).point();
					assertEquals(0, centre.x());
					assertEquals((h * h - 1) / (2 * h), centre.y());
				}
			}
		}
	}

	@Test
	void rotatedPairsCoverAllQuadrantsAndAxisNeighbors() {
		for (int i = 0; i < 32; i++) {
			double a = i * Math.PI / 16;
			for (double t : new double[] { Math.nextDown(a), a, Math.nextUp(a) }) {
				double c = Math.cos(t), s = Math.sin(t);
				for (ConstructionStrategy strategy : ConstructionStrategy.values()) {
					var builder = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withStrategy(strategy)
							.withValidation(ValidationLevel.FULL).withMaxFallbackSites(0));
					builder.addSegment(100, 100, 100 + c, 100 + s);
					builder.addSegment(100 - s, 100 + c, 100 - s + c, 100 + c + s);
					var d = builder.build();
					assertFalse(d.locate(100 + c / 2, 100 + s / 2).cells().isEmpty());
				}
			}
		}
	}
}
