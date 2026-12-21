package com.github.micycle1.openvoronoi4j;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;
import static org.junit.jupiter.api.Assertions.*;

import java.util.*;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Envelope;

import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.internal.construction.SegmentPatch;
import com.github.micycle1.openvoronoi4j.internal.discovery.Wall;
import com.github.micycle1.openvoronoi4j.query.Location;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.site.SiteId;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;
import com.github.micycle1.openvoronoi4j.topology.TestTopology;
import com.github.micycle1.openvoronoi4j.topology.Vertex;
import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;

/**
 * Compare every incremental edit, including its half-edge permutation, to a
 * fresh all-pairs build.
 */
class SegmentConflictTest {
	private static final BuildOptions REFERENCE = new BuildOptions(24, 0, ValidationLevel.NONE, ConstructionStrategy.EXHAUSTIVE);

	private record Face(Vec point, Cell.Side side, List<Integer> owners) {
	}

	private static Face face(HalfEdge h, int limit) {
		return h.cell().map(c -> new Face(c.feature() instanceof Feature.Point p ? p.position() : null, c.side(),
				c.owners().stream().map(s -> s.id().index()).filter(i -> i < limit).toList())).orElse(null);
	}

	private static boolean near(double a, double b) {
		return a == b || Double.isFinite(a) && Double.isFinite(b) && Math.abs(a - b) <= 1e-10 * Math.max(1, Math.abs(a));
	}

	private static boolean matches(Edge a, Edge b, int limit) {
		Curve x = a.curve(), y = b.curve();
		return a.role() == b.role() && x.getClass() == y.getClass() && near(x.min(), y.min()) && near(x.max(), y.max())
				&& x.origin().distance(y.origin()) < 1e-10 && x.axis().distance(y.axis()) < 1e-10 && x.quadratic().distance(y.quadratic()) < 1e-10
				&& Objects.equals(face(a.forward(), limit), face(b.forward(), limit)) && Objects.equals(face(a.reverse(), limit), face(b.reverse(), limit));
	}

	private static void compare(VoronoiDiagram expected, VoronoiDiagram actual) {
		assertEquals(ConstructionStrategy.INCREMENTAL, actual.constructionStrategy().orElseThrow());
		assertTrue(actual.fallbackReason().isEmpty());
		actual.validate(ValidationLevel.FULL).throwIfInvalid();
		compareGraph(expected, actual.edges(), actual.cells(), actual.vertices());
	}

	private static void compareGraph(VoronoiDiagram expected, Collection<Edge> edges, Collection<Cell> liveCells, Collection<Vertex> liveVertices) {
		int limit = expected.sites().size();
		assertEquals(expected.edges().size(), edges.size());
		assertEquals(expected.cells().size(), liveCells.size());
		assertEquals(expected.vertices().size(), liveVertices.size());
		Map<HalfEdge, HalfEdge> image = new HashMap<>();
		var remaining = new ArrayList<>(edges);
		for (Edge a : expected.edges()) {
			Edge b = remaining.stream().filter(e -> matches(a, e, limit)).findFirst()
					.orElseThrow(() -> new AssertionError("Missing " + a.role() + " " + a.curve() + " " + face(a.forward(), limit)));
			remaining.remove(b);
			image.put(a.forward(), b.forward());
			image.put(a.reverse(), b.reverse());
		}
		Map<Cell, Cell> cells = new HashMap<>();
		Map<Vertex, Vertex> vertices = new HashMap<>();
		image.forEach((a, b) -> {
			assertSame(image.get(a.twin()), b.twin());
			assertEquals(a.next().map(image::get), b.next());
			assertEquals(a.previous().map(image::get), b.previous());
			a.cell().ifPresent(c -> assertSame(cells.computeIfAbsent(c, k -> b.cell().orElseThrow()), b.cell().orElseThrow()));
			a.source().ifPresent(v -> {
				Vertex w = b.source().orElseThrow();
				assertSame(vertices.computeIfAbsent(v, k -> w), w);
				assertTrue(w.point().distance(v.point()) <= 1e-10 * Math.max(1, norm(v.point())));
			});
		});
		assertEquals(new HashSet<>(liveCells), new HashSet<>(cells.values()));
		assertEquals(new HashSet<>(liveVertices), new HashSet<>(vertices.values()));
	}

	@Test
	void pointPrefixesMatchExhaustiveTopology() {
		// Start with parallel strips, then open a fan, create multiway
		// vertices and finally cut through the interior of the diagram.
		var points = new ArrayList<>(List.of(new double[] { -1, 0 }, new double[] { 1, 0 }, new double[] { 0, 0 },
				new double[] { .5, 0 }, new double[] { 0, 1 }, new double[] { 1, 1 }, new double[] { -1, 1 }));
		points.addAll(StressTest.random(701, 0, 18).points());
		for (boolean bounded : List.of(false, true)) {
			var b = VoronoiDiagram.builder();
			if (bounded) {
				b.clipTo(StressTest.BOX);
			}
			for (double[] point : points) {
				b.addPoint(point[0], point[1]);
				var expected = b.options(REFERENCE).build();
				var actual = b.options(REFERENCE.withStrategy(ConstructionStrategy.INCREMENTAL)).build();
				if (expected.edges().isEmpty()) {
					assertEquals(1, actual.cells().size());
					assertTrue(actual.edges().isEmpty());
				} else {
					compare(expected, actual);
				}
			}
		}
	}

	private static void check(StressTest.Input in, Envelope clip) {
		var b = VoronoiDiagram.builder().options(REFERENCE);
		if (clip != null) {
			b.clipTo(clip);
		}
		for (double[] p : in.points()) {
			b.addPoint(p[0], p[1]);
		}
		for (double[] s : in.segments()) {
			b.addPoint(s[0], s[1]);
			b.addPoint(s[2], s[3]);
		}
		var sites = new ArrayList<>(b.build().sites());
		int graphSiteIndex = sites.size();
		for (double[] s : in.segments()) {
			sites.add(new SegmentSite(new SiteId(sites.size()), new Vec(s[0], s[1]), new Vec(s[2], s[3])));
		}
		var frame = new Frontier(sites, clip, ConstructionStrategy.INCREMENTAL, 2, null);
		var graph = new TestTopology(frame);
		for (double[] s : in.segments()) {
			try {
				SegmentSite site = (SegmentSite) sites.get(graphSiteIndex++);
				Wall wall = (Wall) frame.key(new Feature.Segment(site));
				// A global scan only in the test catches a missed component of the walk.
				var conflicts = graph.edges.stream().filter(e -> SegmentPatch.conflictIntervals(frame, graph.geometry(e), wall) > 0).toList();
				var unchanged = graph.edges.stream().filter(e -> e.role() == Edge.Role.BISECTOR && !conflicts.contains(e)).toList();
				graph.insertNext();
				assertTrue(graph.edges.containsAll(unchanged), "Replaced a bisector outside the conflict intervals");
				for (Edge e : conflicts) {
					assertFalse(graph.edges.contains(e), () -> "Missed " + e.curve());
				}
				b.addSegment(s[0], s[1], s[2], s[3]);
				if (clip == null) {
					compareGraph(b.build(), graph.edges, graph.cells, graph.vertices);
				} else {
					assertTrue(graph.edges.stream().noneMatch(e -> e.role() == Edge.Role.CLIP_BOUNDARY));
					var expected = b.options(REFERENCE).build();
					compare(expected, b.options(REFERENCE.withStrategy(ConstructionStrategy.INCREMENTAL)).build());
				}
			} catch (RuntimeException | AssertionError failure) {
				throw new AssertionError("Inserting " + Arrays.toString(s) + " in " + clip + "\n" + in, failure);
			}
		}
		var reference = b.options(REFERENCE).build();
		graph.finish(24);
		compareGraph(reference, graph.edges, graph.cells, graph.vertices);
		compare(reference, b.options(REFERENCE.withStrategy(ConstructionStrategy.INCREMENTAL)).build());
	}

	@Test
	void retainedSpanSharesBothCrossingsWithNewBranches() {
		var b = VoronoiDiagram.builder().options(REFERENCE);
		b.addPoint(0, 1);
		b.addPoint(0, -1);
		b.addSegment(-5, 2, 5, 2);
		var expected = b.build();
		var frame = new Frontier(expected.sites(), null, ConstructionStrategy.INCREMENTAL, 2, null);
		var graph = new TestTopology(frame);
		var original = graph.edges.stream().map(graph::geometry)
				.filter(e -> frame.world(e.curve().origin()).equals(new Vec(0, 0))).findFirst().orElseThrow();
		graph.insertNext();
		compareGraph(expected, graph.edges, graph.cells, graph.vertices);
		var pieces = graph.edges.stream().map(graph::geometry).toList();
		var span = pieces.stream().filter(p -> p.curve().origin() == original.curve().origin()).findFirst().orElseThrow();
		assertSame(original.curve().axis(), span.curve().axis());
		assertSame(original.left(), span.left());
		assertSame(original.right(), span.right());
		assertTrue(span.curve().min() > original.curve().min());
		assertTrue(span.curve().max() < original.curve().max());
		for (Vec crossing : List.of(span.start(), span.end())) {
			assertEquals(3, pieces.stream().filter(p -> p.start() == crossing || p.end() == crossing).count());
		}
	}

	@Test
	void twoConflictsOnOneEdge() {
		var b = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withStrategy(ConstructionStrategy.EXHAUSTIVE));
		b.addPoint(0, 1);
		b.addPoint(0, -1);
		b.addPoint(-5, 2);
		b.addPoint(5, 2);
		var before = b.build();
		Vec a = new Vec(-5, 2), z = new Vec(5, 2);
		var s = new SegmentSite(b.addSegment(-5, 2, 5, 2), a, z);
		// On y = 0, sqrt(x*x + 1) > 2 exactly outside [-sqrt(3), sqrt(3)].
		var frame = new Frontier(before.sites(), null, ConstructionStrategy.EXHAUSTIVE, 2, null);
		var graph = new TestTopology(frame);
		var piece = graph.edges.stream().map(graph::geometry).filter(e -> frame.world(e.curve().origin()).equals(new Vec(0, 0))).findFirst().orElseThrow();
		assertEquals(2, SegmentPatch.conflictIntervals(frame, piece, new Wall(frame.local(a), frame.local(z), s, 0)));
		var after = before.withSegment(-5, 2, 5, 2);
		compare(b.build(), after);
		var center = after.bisectors().stream().filter(e -> e.curve().origin().equals(new Vec(0, 0))).findFirst().orElseThrow().curve();
		assertEquals(-Math.sqrt(3), center.min(), 1e-12);
		assertEquals(Math.sqrt(3), center.max(), 1e-12);
	}

	private static VoronoiDiagram clipped(VoronoiBuilder b, Envelope clip) {
		var expected = b.clipTo(clip).options(REFERENCE).build();
		var actual = b.options(new BuildOptions(0, 0, ValidationLevel.NONE, ConstructionStrategy.INCREMENTAL)).build();
		compare(expected, actual);
		assertEquals(0, actual.windowExpansions());
		return actual;
	}

	@Test
	void finalClipSplitsParabolaWithBothEndsInsideAndHandlesTangency() {
		var b = VoronoiDiagram.builder();
		b.addSegment(-4, 0, 4, 0);
		b.addPoint(0, 2);
		var split = clipped(b, new Envelope(-5, 5, 1.5, 6));
		assertEquals(2, split.edges().stream().filter(e -> e.curve() instanceof Curve.Parabola).count());
		var tangent = clipped(b, new Envelope(-3, 3, 1, 2));
		assertInstanceOf(Location.VertexLocation.class, tangent.locate(0, 1));
	}

	@Test
	void finalClipHandlesEmptyInteriorAndRemoteVertices() {
		var b = VoronoiDiagram.builder();
		b.addPoint(-1, 0);
		assertEquals(1, clipped(b, StressTest.BOX).cells().size());
		b.addPoint(1, 0);
		assertEquals(1, clipped(b, new Envelope(2, 3, 1, 2)).cells().size());
		b.addSegment(0, 1e-6, 0, 1);
		clipped(b, StressTest.BOX);
	}

	@Test
	void finalClipRetainsInteriorEdgeObjects() {
		var in = StressTest.random(6, 6, 6);
		var b = in.builder().clipTo(StressTest.BOX).options(REFERENCE);
		var reference = b.build();
		var frame = new Frontier(reference.sites(), StressTest.BOX, ConstructionStrategy.INCREMENTAL, 2, null);
		var graph = new TestTopology(frame);
		while (frame.hasNextWall()) {
			graph.insertNext();
		}
		var interior = graph.edges.stream().filter(e -> e.role() == Edge.Role.GENERATOR).toList();
		assertEquals(6, interior.size());
		graph.finish(0);
		assertTrue(graph.edges.containsAll(interior));
		compareGraph(reference, graph.edges, graph.cells, graph.vertices);
	}

	@Test
	void clipCanExcludeSegmentOrMidpoint() {
		for (int i = 0; i < Integer.getInteger("clip.seeds", 8); i++) {
			check(StressTest.random(i, 6, 6), new Envelope(.2, .7, -.4, .3));
		}
		check(new StressTest.Input(List.of(), List.of(new double[] { -2, 0, 2, 0 })), new Envelope(1, 1.5, 1, 2));
	}

	@Test
	void existingWallsAndImplicitEndpoints() {
		for (boolean bounded : List.of(false, true)) {
			var b = VoronoiDiagram.builder();
			if (bounded) {
				b.clipTo(StressTest.BOX);
			}
			b.addSegment(-1, -1, 1, -1);
			b.addSegment(1, 1, -1, 1);
			var before = b.build();
			var after = before.withSegment(1, -1, 1, 1);
			b.addSegment(1, -1, 1, 1);
			compare(b.options(REFERENCE).build(), after);
			var closed = after.withSegment(-1, 1, -1, -1);
			b.addSegment(-1, 1, -1, -1);
			compare(b.build(), closed);
		}
	}

	@Test
	void rejectInvalidEditsAndPreserveSnapshot() {
		var b = VoronoiDiagram.builder();
		b.addSegment(-1, 0, 1, 0);
		b.addPoint(0, -1);
		b.addPoint(0, 1);
		b.addPoint(0, 2);
		var d = b.build();
		assertThrows(IllegalArgumentException.class, () -> d.withSegment(0, 1, 0, 1));
		assertThrows(IllegalArgumentException.class, () -> d.withSegment(0, 1, 2, 2));
		assertThrows(IllegalArgumentException.class, () -> d.withSegment(1, 0, -1, 0));
		assertThrows(IllegalArgumentException.class, () -> d.withSegment(0, -1, 0, 1));
		assertThrows(IllegalArgumentException.class, () -> d.withSegment(0, -1, 0, 2));
		d.validate(ValidationLevel.FULL).throwIfInvalid();
	}

	@Test
	void pointSeedAndUntouchedRegion() {
		var in = StressTest.random(23, 0, 100);
		var b = in.builder();
		b.addPoint(.11, .12);
		b.addPoint(.12, .13);
		var before = b.options(BuildOptions.DEFAULT.withStrategy(ConstructionStrategy.INCREMENTAL)).build();
		var after = before.withSegment(.11, .12, .12, .13);
		for (Site s : before.sites()) {
			assertSame(s, after.site(s.id()));
		}
		assertEquals(before.sites().size() + 1, after.sites().size());
		before.validate(ValidationLevel.FULL).throwIfInvalid();
		assertTrue(before.distance(.115, .125) > 0);
		assertEquals(0, after.distance(.115, .125), 1e-15);
		b.addSegment(.11, .12, .12, .13);
		var reference = b.options(REFERENCE).build();
		compare(reference, after);
		var frame = new Frontier(reference.sites(), null, ConstructionStrategy.INCREMENTAL, 2, null);
		var graph = new TestTopology(frame);
		var original = Set.copyOf(graph.edges);
		var originalCells = Set.copyOf(graph.cells);
		var originalVertices = Set.copyOf(graph.vertices);
		graph.insertNext();
		assertTrue(graph.edges.stream().filter(original::contains).count() > original.size() / 2);
		assertTrue(graph.cells.stream().filter(originalCells::contains).count() > originalCells.size() / 2);
		assertTrue(graph.vertices.stream().filter(originalVertices::contains).count() > originalVertices.size() / 2);
		after.clipTo(StressTest.BOX).validate(ValidationLevel.FULL).throwIfInvalid();
	}

	@Test
	void angularBisectorPassesThroughExactHub() {
		// Projecting the shared endpoint onto the bisector used to create a
		// spurious conflict interval about 1e-17 long on the fourth insertion.
		check(StressTest.random(100, 6, 6), StressTest.BOX);
	}

	@Test
	void multiJunctionsAndLongerSequences() {
		for (Envelope clip : new Envelope[] { null, StressTest.BOX }) {
			check(StressTest.stars(8, 3, 5), clip);
			check(StressTest.random(29, 14, 8), clip);
			check(new StressTest.Input(List.of(), List.of(new double[] { 0, 0, 1, 0 }, new double[] { 0, 0, -1, 0 }, new double[] { 0, 0, 0, 1 },
					new double[] { 0, 0, 0, -1 }, new double[] { 1, 0, 0, 1 }, new double[] { 0, -1, 1, 0 })), clip);
		}
	}

	@Test
	void insertAfterClipping() {
		var b = StressTest.random(29, 4, 5).builder().options(REFERENCE);
		b.addPoint(-1.5, 1.5);
		b.addPoint(1.5, 1.5);
		var before = b.build().clipTo(StressTest.BOX);
		var after = before.withSegment(-1.5, 1.5, 1.5, 1.5);
		b.addSegment(-1.5, 1.5, 1.5, 1.5);
		compare(b.clipTo(StressTest.BOX).build(), after);
	}

	@Test
	void parallelAndCollinearWalls() {
		var in = new StressTest.Input(List.of(),
				List.of(new double[] { -1, 0, 0, 0 }, new double[] { 0, 0, 1, 0 }, new double[] { -1, 1, 1, 1 }, new double[] { 1, -1, -1, -1 }));
		check(in, null);
		check(in, StressTest.BOX);
	}

	@Test
	void incrementalIsReadOnlyAndIndependentOfBuilderReuse() {
		var b = VoronoiDiagram.builder().options(REFERENCE.withStrategy(ConstructionStrategy.INCREMENTAL));
		b.addSegment(0, 0, 1, 0);
		b.addSegment(1, 0, 1, 1);
		var d = b.build();
		assertThrows(UnsupportedOperationException.class, () -> d.edges().clear());
		assertThrows(UnsupportedOperationException.class, () -> d.cells().clear());
		assertThrows(UnsupportedOperationException.class, () -> d.vertices().clear());
		assertThrows(UnsupportedOperationException.class, () -> d.sites().clear());
		assertThrows(UnsupportedOperationException.class, () -> d.features().clear());
		var v = d.vertices().get(0);
		assertThrows(UnsupportedOperationException.class, () -> v.outgoing().clear());
		assertThrows(UnsupportedOperationException.class, () -> d.cells().get(0).halfEdges().clear());
		var outgoing = v.outgoing();
		b.addSegment(1, 1, 0, 1);
		var later = b.build();
		assertEquals(2, d.sites().size());
		assertEquals(3, later.sites().size());
		assertEquals(outgoing, v.outgoing());
		d.validate(ValidationLevel.FULL).throwIfInvalid();
		compare(b.options(REFERENCE).build(), later);
	}

	@Test
	void segmentOnlyWithImplicitEndpoints() {
		// Include near-parallel separator (100) and steep parabola (193) regressions.
		var seeds = new LinkedHashSet<>(List.of(100, 193));
		for (int i = 0; i < Integer.getInteger("implicit.seeds", 4); i++) {
			seeds.add(i);
		}
		for (int seed : seeds) {
			var input = StressTest.random(seed, 10, 0).map(p -> new double[] { .71 * p[0] + .19 * p[1], .71 * p[1] - .19 * p[0] });
			for (Envelope clip : new Envelope[] { null, StressTest.BOX, new Envelope(-.2, .4, -.3, .5) }) {
				var b = input.builder();
				if (clip != null) {
					b.clipTo(clip);
				}
				var d = b.options(REFERENCE.withStrategy(ConstructionStrategy.INCREMENTAL)).build();
				compare(b.options(REFERENCE).build(), d);
			}
		}
	}

	@Test
	void longIncrementalBuilds() {
		for (boolean bounded : List.of(false, true)) {
			var b = VoronoiDiagram.builder().options(REFERENCE.withStrategy(ConstructionStrategy.INCREMENTAL));
			var r = new Random(42);
			for (int i = 0; i < 1000; i++) {
				double x = r.nextDouble(-.45, .45), y = r.nextDouble(-.45, .45);
				if (i % 2 == 0) {
					b.addPoint(x, y);
				} else {
					b.addSegment(x, y, x + .0001, y);
				}
			}
			if (bounded) {
				b.clipTo(new Envelope(-.5, .5, -.5, .5));
			}
			var d = b.build();
			assertEquals(ConstructionStrategy.INCREMENTAL, d.constructionStrategy().orElseThrow());
			d.validate(ValidationLevel.FULL).throwIfInvalid();
		}
	}

	@Test
	void faceWalkMatchesExhaustiveNeighbors() {
		for (Envelope clip : new Envelope[] { null, StressTest.BOX }) {
			check(new StressTest.Input(List.of(), List.of(new double[] { -1, 0, 0, 0 }, new double[] { 0, 0, 1, 0 })), clip);
			for (int i = 0; i < Integer.getInteger("walk.seeds", 11); i++) {
				check(StressTest.random(i, 6, 6), clip);
				check(StressTest.stars(i, 1, 4), clip);
			}
		}
	}
}
