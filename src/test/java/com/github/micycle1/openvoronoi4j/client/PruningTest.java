package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.coverage.CoverageValidator;
import org.locationtech.jts.geom.*;
import org.locationtech.jts.geom.util.AffineTransformation;
import org.locationtech.jts.io.WKTReader;
import org.locationtech.jts.operation.union.UnaryUnionOp;

import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.medialaxis.*;
import com.github.micycle1.openvoronoi4j.medialaxis.pruning.*;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.topology.Edge;

class PruningTest {
	private static final GeometryFactory GF = new GeometryFactory();
	private static final String RECT = "POLYGON ((0 0,10 0,10 4,0 4,0 0))";
	private static final String FRAME = "POLYGON ((0 0,12 0,12 12,0 12,0 0),(4 4,8 4,8 8,4 8,4 4))";
	private static final String DUMBBELL = "POLYGON ((0 0,6 0,6 2,12 2,12 0,16 0,16 6,12 6,12 4,6 4,6 6,0 6,0 0))";
	private static final String TOOTH = "POLYGON ((0 0,10 0,10 5,6 5,5 5.05,4 5,0 5,0 0))";

	private static Geometry read(String text) throws Exception {
		return new WKTReader(GF).read(text);
	}

	private static MedialAxis axis(String text) throws Exception {
		return PolygonDiagram.of(read(text)).medialAxis();
	}

	@Test
	void rectangleThresholdsAreStrictAndIndependentOfTraversal() throws Exception {
		var original = axis(RECT);
		var tips = new ArrayList<BranchMetrics>();
		original.prune(m -> {
			tips.add(m);
			return false;
		});
		assertEquals(4, tips.size());
		for (var m : tips) {
			assertEquals(0, m.tipRadius());
			assertEquals(2, m.attachmentRadius());
			assertEquals(0, m.minimumRadius());
			assertEquals(2, m.maximumRadius());
			assertEquals(Math.PI / 2, m.maximumContactAngle(), 1e-15);
			assertEquals(Math.sqrt(8), m.length(), 1e-14);
			assertEquals(Math.sqrt(8) - 2, m.erosionThickness(), 1e-14);
			assertEquals(Math.sqrt(2) - 1, m.relativeErosionThickness(), 1e-14);
			assertEquals(Math.sqrt(2), m.relativeLength(), 1e-14);
			assertThrows(UnsupportedOperationException.class, () -> m.path().clear());
		}
		assertEquals(5, original.prune(Pruning.contactAngle(Math.PI / 2)).edges().size());
		assertEquals(5, original.prune(Pruning.length(tips.get(0).length())).edges().size());
		for (var rule : List.of(Pruning.length(3), Pruning.erosionThickness(1), Pruning.relativeLength(1.5),
				Pruning.relativeErosionThickness(.5), Pruning.contactAngle(Math.PI))) {
			var trimmed = original.prune(rule);
			assertEquals(1, trimmed.edges().size());
			assertEquals(6, trimmed.length(), 1e-12);
			assertEquals(original.largestDisk(), trimmed.largestDisk());
			assertTrue(original.edges().containsAll(trimmed.edges()));
			assertEquals(1, trimmed.regions().size());
			checkCoverage(read(RECT), trimmed);
		}
		assertEquals(5, original.edges().size());
		assertEquals(4, original.regions().size());
	}

	@Test
	void carriedSignificanceAndSinglePass() throws Exception {
		var original = axis(RECT);
		assertEquals(1, original.prune(Pruning.length(100), PruningMode.SINGLE_PASS).branches().size());
		assertEquals(1, original.prune(Pruning.length(7)).branches().size());
		assertEquals(1, original.prune(Pruning.erosionThickness(6.5)).branches().size());
		var metrics = new ArrayList<BranchMetrics>();
		var collapsed = original.prune(metrics::add);
		var trunk = metrics.get(4);
		assertEquals(6, trunk.length(), 1e-12);
		assertEquals(6, trunk.localErosionThickness(), 1e-12);
		assertEquals(6 + Math.sqrt(8), trunk.accumulatedLength(), 1e-12);
		assertEquals(4 + Math.sqrt(8), trunk.erosionThickness(), 1e-12);
		assertEquals(Math.PI, trunk.maximumContactAngle());
		assertTrue(collapsed.edges().isEmpty());
		assertTrue(collapsed.branches().isEmpty());
		assertTrue(collapsed.toGeometry(GF, .01).isEmpty());
		assertEquals(1, collapsed.nodes().size());
		assertTrue(collapsed.nodes().get(0).isIsolated());
		assertTrue(collapsed.leaves().isEmpty());
		assertEquals(0, collapsed.components().get(0).cycleRank());
		assertEquals(original.largestDisk(), collapsed.largestDisk());
		assertEquals(collapsed.largestDisk(), collapsed.prune(Pruning.length(1)).largestDisk());
		checkCoverage(read(RECT), collapsed);
	}

	@Test
	void compositeRulesAndCustomCandidates() throws Exception {
		var original = axis(RECT);
		var shortPath = Pruning.length(3);
		var shallow = Pruning.contactAngle(Math.toRadians(30));
		assertEquals(5, original.prune(Pruning.allOf(shortPath, shallow)).edges().size());
		assertEquals(1, original.prune(Pruning.anyOf(shortPath, shallow)).edges().size());
		var trimmed = original.prune(m -> m.tip().point().equals(new Vec(0, 0)));
		assertEquals(3, trimmed.leaves().size());
		assertEquals(3, trimmed.branches().size());
		assertEquals(4, trimmed.edges().size());
		assertEquals(3, trimmed.regions().size());
		assertTrue(trimmed.branches().stream().anyMatch(b -> b.path().size() == 2));
		checkCoverage(read(RECT), trimmed);
		assertEquals(original.largestDisk(), trimmed.prune(m -> true).largestDisk());
	}

	@Test
	void shallowSerrationAndScaleIndependentRules() throws Exception {
		var shape = read(TOOTH);
		var base = PolygonDiagram.of(shape).medialAxis();
		var trimmed = base.prune(Pruning.contactAngle(Math.toRadians(15)));
		assertEquals(5, base.leaves().size());
		assertEquals(4, trimmed.leaves().size());
		assertFalse(trimmed.leaves().stream().anyMatch(n -> n.position().y() > 5));
		checkCoverage(shape, trimmed);
		for (var transform : List.of(AffineTransformation.scaleInstance(8, 8),
				AffineTransformation.rotationInstance(Math.PI / 2), AffineTransformation.translationInstance(31, -12))) {
			var copy = PolygonDiagram.of(transform.transform(shape)).medialAxis();
			for (var rule : List.of(Pruning.relativeLength(1.1), Pruning.relativeErosionThickness(.1),
					Pruning.contactAngle(Math.toRadians(15)))) {
				assertEquals(base.prune(rule).leaves().size(), copy.prune(rule).leaves().size());
			}
		}
	}

	@Test
	void anglesUseTheTwoGeneratingFeaturesEvenOnCurvedPaths() throws Exception {
		var metrics = new ArrayList<BranchMetrics>();
		axis(DUMBBELL).prune(metrics::add);
		boolean curved = false;
		boolean pointPair = false;
		for (var m : metrics) {
			double sampled = 0;
			for (var piece : m.path()) {
				var edge = piece.edge();
				var c = edge.curve();
				curved |= c instanceof Curve.Parabola;
				pointPair |= edge.cells().stream().allMatch(cell -> cell.isPointCell());
				for (int i = 0; i <= 128; i++) {
					var p = edge.pointAt(i == 128 ? c.max() : c.min() + i * (c.max() - c.min()) / 128);
					var a = edge.firstFeature().contact(p);
					var b = edge.secondFeature().orElseThrow().contact(p);
					if (p.distance(a) == 0 || p.distance(b) == 0) {
						continue;
					}
					double angle = Math.abs(Math.atan2(a.y() - p.y(), a.x() - p.x())
							- Math.atan2(b.y() - p.y(), b.x() - p.x()));
					sampled = Math.max(sampled, Math.min(angle, 2 * Math.PI - angle));
				}
			}
			assertEquals(sampled, m.maximumContactAngle(), 1e-10);
		}
		assertTrue(curved && pointPair);
	}

	@Test
	void repeatedPruningProtectsADiskInsideAContractedBranch() throws Exception {
		var full = axis(RECT);
		var center = full.largestDisk().orElseThrow().center();
		var partial = full.prune(m -> m.attachment().point().equals(center) && m.tip().point().y() == 0);
		assertTrue(partial.nodes().stream().noneMatch(n -> n.position().equals(center)));
		var disk = partial.prune(m -> true);
		assertEquals(1, disk.nodes().size());
		assertEquals(center, disk.nodes().get(0).position());
		assertEquals(full.largestDisk(), disk.largestDisk());
	}

	@Test
	void cyclesAndConnectingBridgesSurviveEvenUnconditionalPruning() throws Exception {
		for (String wkt : List.of(FRAME,
				"POLYGON ((0 0,20 0,20 12,0 12,0 0),(3 4,6 4,6 7,3 7,3 4),(12 4,16 4,16 8,12 8,12 4))",
				"POLYGON ((0 0,20 0,20 20,0 20,0 0),(5 5,15 5,15 15,10 12,5 15,5 5))")) {
			var shape = (Polygon) read(wkt);
			var full = PolygonDiagram.of(shape).medialAxis();
			var core = full.prune(m -> true);
			assertEquals(1, core.components().size());
			assertEquals(shape.getNumInteriorRing(), core.components().get(0).cycleRank());
			assertEquals(full.largestDisk(), core.largestDisk());
			for (MedialBranch b : full.branches()) {
				if (b.isOnCycle()) {
					assertTrue(b.path().stream().allMatch(h -> core.edges().contains(h.edge())));
				}
			}
			checkCoverage(shape, core);
		}
		var loop = axis(FRAME).prune(m -> true);
		assertEquals(1, loop.branches().size());
		assertTrue(loop.branches().get(0).isClosed());
		assertEquals(2, loop.regions().size());
	}

	@Test
	void multipleComponentsPreserveTheirOwnDisks() throws Exception {
		var shape = read("MULTIPOLYGON (((0 0,4 0,4 4,0 4,0 0)),((6 0,8 0,8 2,6 2,6 0)))");
		var full = PolygonDiagram.of(shape).medialAxis();
		for (var trimmed : List.of(full.prune(Pruning.length(2)), full.prune(m -> true))) {
			assertEquals(2, trimmed.components().size());
			assertEquals(full.components().stream().map(MedialComponent::largestDisk).toList(),
					trimmed.components().stream().map(MedialComponent::largestDisk).toList());
			assertEquals(full.largestDisk(), trimmed.largestDisk());
			checkCoverage(shape, trimmed);
		}
	}

	@Test
	void increasingThresholdsNeverRestoreBranches() throws Exception {
		for (String wkt : List.of(RECT, DUMBBELL, TOOTH, FRAME,
				"POLYGON ((0 3,3 2,4 0,5 2,8 3,5 4,4 7,3 4,0 3))")) {
			var shape = read(wkt);
			var full = PolygonDiagram.of(shape).medialAxis();
			List<Edge> last = full.edges();
			for (double limit : new double[] { 0, .01, .1, .5, 1, 2, 5, 10, 100 }) {
				var trimmed = full.prune(Pruning.erosionThickness(limit));
				assertTrue(last.containsAll(trimmed.edges()));
				assertEquals(full.largestDisk(), trimmed.largestDisk());
				checkCoverage(shape, trimmed);
				last = trimmed.edges();
			}
		}
	}

	private static void checkCoverage(Geometry shape, MedialAxis axis) {
		var tiles = axis.toCoverage(GF, .001);
		assertTrue(tiles.stream().allMatch(Polygon::isValid));
		assertTrue(CoverageValidator.isValid(tiles.toArray(Polygon[]::new)));
		assertEquals(shape.getArea(), tiles.stream().mapToDouble(Polygon::getArea).sum(), 1e-8);
		assertTrue(UnaryUnionOp.union(tiles).equalsTopo(shape));
	}

	@Test
	void emptyAndInvalidRules() throws Exception {
		var empty = axis("POLYGON EMPTY").prune(m -> true);
		assertTrue(empty.components().isEmpty());
		assertTrue(empty.largestDisk().isEmpty());
		assertTrue(empty.toCoverage(GF, .01).isEmpty());
		for (double threshold : new double[] { -1, Double.NaN, Double.POSITIVE_INFINITY }) {
			assertThrows(IllegalArgumentException.class, () -> Pruning.length(threshold));
			assertThrows(IllegalArgumentException.class, () -> Pruning.relativeLength(threshold));
			assertThrows(IllegalArgumentException.class, () -> Pruning.erosionThickness(threshold));
			assertThrows(IllegalArgumentException.class, () -> Pruning.relativeErosionThickness(threshold));
			assertThrows(IllegalArgumentException.class, () -> Pruning.contactAngle(threshold));
		}
		assertThrows(IllegalArgumentException.class, () -> Pruning.contactAngle(4));
		assertThrows(IllegalArgumentException.class, Pruning::allOf);
		assertThrows(IllegalArgumentException.class, Pruning::anyOf);
	}
}
