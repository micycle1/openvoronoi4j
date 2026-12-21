package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;
import static com.github.micycle1.openvoronoi4j.CandidateStrategy.*;

import java.util.*;
import org.junit.jupiter.api.Test;
import com.github.micycle1.openvoronoi4j.internal.discovery.CandidateGraph;
import com.github.micycle1.openvoronoi4j.internal.discovery.Key;

class CandidateGraphTest {
    private static VoronoiDiagram build(StressTest.Input input, CandidateStrategy strategy, boolean bounded) {
        var b = input.builder().options(new BuildOptions(24, 0, ValidationLevel.FULL, strategy));
        if (bounded) b.clipTo(StressTest.BOX);
        var diagram = b.build();
        assertTrue(diagram.fallbackReason().isEmpty());
        var expected = strategy == AUTO ? (input.segments().isEmpty() ? DELAUNAY : NATIVE) : strategy;
        assertEquals(Optional.of(expected), diagram.candidateStrategy());
        return diagram;
    }

    // SiteId identity is local to each build. Compare the same features by input order.
    private record Label(Vec point, List<Integer> owners) {
        Label(Feature f) {
            this(f instanceof Feature.Point p ? p.position() : null,
                    f.owners().stream().map(s -> s.id().order).toList());
        }
    }
    private record Contact(Edge.Role role, Label left, Optional<Label> right, boolean infinite) {}

    private static Map<Contact, Integer> contacts(VoronoiDiagram diagram) {
        Map<Contact, Integer> result = new HashMap<>();
        for (Edge e : diagram.edges())
            result.merge(new Contact(e.role(), new Label(e.firstFeature()), e.secondFeature().map(Label::new),
                    e.isUnbounded()), 1, Integer::sum);
        return result;
    }

    private static void compare(StressTest.Input input, CandidateStrategy... strategies) {
        for (boolean bounded : List.of(true, false)) {
            var reference = build(input, EXHAUSTIVE, bounded);
            for (var strategy : strategies) {
                var d = build(input, strategy, bounded);
                assertEquals(StressTest.shape(reference), StressTest.shape(d), strategy.name());
                assertEquals(contacts(reference), contacts(d), strategy.name());
            }
        }
    }

    @Test
    void points() {
        for (int i = 0; i < 10; i++)
            compare(StressTest.random(i, 0, 30), DELAUNAY, SPATIAL, AUTO);
        compare(new StressTest.Input(List.of(new double[]{0, 0}, new double[]{1, 0},
                new double[]{-1, 0}, new double[]{.5, 0}), List.of()), DELAUNAY, SPATIAL);
        compare(new StressTest.Input(List.of(new double[]{1, 1}, new double[]{1, -1},
                new double[]{-1, 1}, new double[]{-1, -1}), List.of()), DELAUNAY, SPATIAL);
    }

    @Test
    void mixed() {
        for (int i = 0; i < 5; i++)
            compare(StressTest.random(i, 8, 7), SPATIAL, NATIVE, AUTO);
        compare(StressTest.stars(2, 2, 3), SPATIAL, NATIVE);
        compare(StressTest.random(42, 12, 0), SPATIAL, AUTO);
        assertThrows(IllegalArgumentException.class, () -> StressTest.random(5, 1, 1).builder()
                .options(BuildOptions.DEFAULT.withCandidates(DELAUNAY)).build());
    }

    @Test
    void exteriorAndReclipping() {
        var input = new StressTest.Input(List.of(new double[]{-1, 0}, new double[]{1, 0}),
                List.of(new double[]{0, 1e-6, 0, 1}));
        var d = build(input, SPATIAL, false);
        assertTrue(d.windowExpansions() > 0);
        assertEquals(contacts(build(input, EXHAUSTIVE, false)), contacts(d));
        var clipped = d.clipTo(StressTest.BOX);
        assertTrue(clipped.candidateStrategy().isEmpty());
        assertEquals(contacts(build(input, EXHAUSTIVE, true)), contacts(clipped));
    }

    @Test
    void sparseGraphsPruneAndStaySymmetric() {
        List<Vec> points = new ArrayList<>();
        for (int i = 0; i < 100; i++) points.add(new Vec(i % 10, i / 10));
        for (var strategy : List.of(SPATIAL, DELAUNAY)) {
            var graph = CandidateGraph.discover(strategy, points, List.of(), StressTest.BOX);
            int count = 0;
            for (Vec point : points) {
                for (var neighbor : graph.of(new Key.Point(point))) {
                    assertTrue(graph.of(neighbor).contains(new Key.Point(point)));
                    count++;
                }
            }
            assertTrue(count >= 360 && count < 5000, strategy + " directed pairs " + count);
        }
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
