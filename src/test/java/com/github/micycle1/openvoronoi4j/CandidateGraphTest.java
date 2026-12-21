package com.github.micycle1.openvoronoi4j;

import static com.github.micycle1.openvoronoi4j.ConstructionStrategy.*;
import static org.junit.jupiter.api.Assertions.*;

import java.util.*;

import org.junit.jupiter.api.Test;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.internal.discovery.Key;
import com.github.micycle1.openvoronoi4j.internal.discovery.PointDual;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.PointSite;
import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.site.SiteId;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.TestTopology;
import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;

class CandidateGraphTest {
	private static VoronoiDiagram build(StressTest.Input input, ConstructionStrategy strategy, boolean bounded) {
		var b = input.builder().options(new BuildOptions(24, 0, ValidationLevel.FULL, strategy));
		if (bounded) {
			b.clipTo(StressTest.BOX);
		}
		var diagram = b.build();
		assertTrue(diagram.fallbackReason().isEmpty());
		assertEquals(Optional.of(strategy), diagram.constructionStrategy());
		return diagram;
	}

	// SiteId identity is local to each build. Compare the same features by input
	// order.
	private record Label(Vec point, List<Integer> owners) {
		Label(Feature f) {
			this(f instanceof Feature.Point p ? p.position() : null, f.owners().stream().map(s -> s.id().index()).toList());
		}
	}

	private record Contact(Edge.Role role, Label left, Optional<Label> right, boolean infinite) {
	}

	private static Map<Contact, Integer> contacts(VoronoiDiagram diagram) {
		Map<Contact, Integer> result = new HashMap<>();
		for (Edge e : diagram.edges()) {
			result.merge(new Contact(e.role(), new Label(e.firstFeature()), e.secondFeature().map(Label::new), e.isUnbounded()), 1, Integer::sum);
		}
		return result;
	}

	private static void compare(StressTest.Input input) {
		for (boolean bounded : List.of(true, false)) {
			var reference = build(input, EXHAUSTIVE, bounded);
			var incremental = build(input, INCREMENTAL, bounded);
			assertEquals(StressTest.shape(reference), StressTest.shape(incremental));
			assertEquals(contacts(reference), contacts(incremental));
		}
	}

	@Test
	void defaultAndExplicitIncrementalUseTheSameRecoveryBudget() {
		var defaults = BuildOptions.DEFAULT;
		assertEquals(INCREMENTAL, defaults.strategy());
		assertEquals(defaults, defaults.withStrategy(INCREMENTAL));
		var strict = defaults.withMaxFallbackSites(0);
		assertEquals(0, strict.withStrategy(EXHAUSTIVE).maxFallbackSites());
		assertThrows(IllegalArgumentException.class, () -> defaults.withMaxFallbackSites(-1));
		for (var input : List.of(StressTest.random(4, 0, 5), StressTest.random(4, 3, 5))) {
			assertEquals(Optional.of(INCREMENTAL), input.builder().build().constructionStrategy());
		}
	}

	@Test
	void points() {
		for (int i = 0; i < 10; i++) {
			compare(StressTest.random(i, 0, 30));
		}
		compare(new StressTest.Input(List.of(new double[] { 0, 0 }, new double[] { 1, 0 }, new double[] { -1, 0 }, new double[] { .5, 0 }), List.of()));
		compare(new StressTest.Input(List.of(new double[] { 1, 1 }, new double[] { 1, -1 }, new double[] { -1, 1 }, new double[] { -1, -1 }), List.of()));
	}

	@Test
	void mixed() {
		for (int i = 0; i < 5; i++) {
			compare(StressTest.random(i, 8, 7));
		}
		compare(StressTest.stars(2, 2, 3));
		compare(StressTest.random(42, 12, 0));
	}

	@Test
	void exteriorAndReclipping() {
		var input = new StressTest.Input(List.of(new double[] { -1, 0 }, new double[] { 1, 0 }), List.of(new double[] { 0, 1e-6, 0, 1 }));
		var d = build(input, INCREMENTAL, false);
		assertTrue(d.windowExpansions() > 0);
		assertEquals(contacts(build(input, EXHAUSTIVE, false)), contacts(d));
		var clipped = d.clipTo(StressTest.BOX);
		assertTrue(clipped.constructionStrategy().isEmpty());
		assertEquals(contacts(build(input, EXHAUSTIVE, true)), contacts(clipped));
	}

	@Test
	void cocircularFanSharesOneEventAcrossPermutations() {
		var ring = new ArrayList<Vec>();
		for (int x = -5; x <= 5; x++) {
			for (int y = -5; y <= 5; y++) {
				if (x * x + y * y == 25) {
					ring.add(new Vec(x, y));
				}
			}
		}
		for (int seed = 0; seed < 8; seed++) {
			Collections.shuffle(ring, new Random(seed));
			Set<Vec> events = Collections.newSetFromMap(new IdentityHashMap<>());
			Set<Set<Vec>> pairs = new HashSet<>();
			new PointDual(ring).emit((a, b, start, end) -> {
				assertTrue(pairs.add(Set.of(a, b)));
				assertNotEquals(start == null, end == null);
				events.add(start == null ? end : start);
			});
			assertEquals(ring.size(), pairs.size());
			assertEquals(1, events.size());
			assertEquals(new Vec(0, 0), events.iterator().next());
		}
	}

	@Test
	void nearCocircularEdgeSurvivesConstructionAndClipping() {
		var builder = VoronoiDiagram.builder().options(new BuildOptions(24, 0, ValidationLevel.FULL, INCREMENTAL));
		builder.addPoint(-1, -1);
		builder.addPoint(1, -1);
		builder.addPoint(1, 1 + 0x1p-46);
		builder.addPoint(-1, 1);
		var plane = builder.build();
		for (var diagram : List.of(plane, plane.clipTo(StressTest.BOX), builder.clipTo(StressTest.BOX).build())) {
			var shortEdges = diagram.bisectors().stream().filter(e -> e.curve().length() < 1e-13).toList();
			assertEquals(1, shortEdges.size());
			Edge edge = shortEdges.get(0);
			assertTrue(edge.curve().length() > 0);
			assertNotSame(edge.forward().source().orElseThrow(), edge.reverse().source().orElseThrow());
			assertEquals(5, diagram.bisectors().size());
		}
	}

	@Test
	void collinearDualUsesOnlyConsecutiveSites() {
		List<Vec> points = List.of(new Vec(4, -4), new Vec(-1, 1), new Vec(2, -2), new Vec(0, 0));
		Set<Set<Vec>> pairs = new HashSet<>();
		new PointDual(points).emit((a, b, start, end) -> {
			assertNull(start);
			assertNull(end);
			assertTrue(pairs.add(Set.of(a, b)));
		});
		assertEquals(Set.of(Set.of(points.get(1), points.get(3)), Set.of(points.get(3), points.get(2)), Set.of(points.get(2), points.get(0))), pairs);
	}

	@Test
	void gridHasOnlyHorizontalAndVerticalNeighbors() {
		List<Vec> points = new ArrayList<>();
		for (int i = 0; i < 100; i++) {
			points.add(new Vec(i % 10, i / 10));
		}
		List<Site> sites = new ArrayList<>();
		points.forEach(v -> sites.add(new PointSite(new SiteId(sites.size()), v)));
		var frame = new Frontier(sites, null, INCREMENTAL, 2, null);
		var graph = new TestTopology(frame);
		int count = 0;
		for (Vec point : points) {
			for (var h : graph.incident(new Key.Point(frame.local(point)))) {
				var neighbor = (Feature.Point) h.twin().cell().orElseThrow().feature();
				assertEquals(1, point.distance(neighbor.position()));
				assertTrue(graph.incident(frame.key(neighbor)).contains(h.twin()));
				count++;
			}
		}
		assertEquals(360, count);
	}

	@Test
	void thousandSiteBuilds() {
		var baseline = new Baseline();
		baseline.size = 1000;
		baseline.setup();
		for (var d : List.of(baseline.v2Points(), baseline.v2Mixed())) {
			assertTrue(d.fallbackReason().isEmpty());
			d.validate(ValidationLevel.FULL).throwIfInvalid();
		}
	}
}
