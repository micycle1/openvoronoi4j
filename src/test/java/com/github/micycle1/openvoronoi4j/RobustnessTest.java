package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;
import static com.github.micycle1.openvoronoi4j.internal.numeric.Intervals.mid;

import java.util.*;
import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;

class RobustnessTest {
    private static final Envelope BOX = new Envelope(-2, 2, -2, 2);
    @Test
    void fan() {
        var b = VoronoiDiagram.builder();
        for (int i = 0; i < 8; i++) {
            double angle = i * Math.PI / 4;
            b.addSegment(0, 0, Math.cos(angle), Math.sin(angle));
        }
        var d = b.clipTo(BOX).build();
        assertEquals(8, d.nearestTies(0, 0).size());
        probe(d, new Random(5));
    }
    @Test
    void concave() {
        var b = VoronoiDiagram.builder();
        var ring = new GeometryFactory().createLineString(
                new Coordinate[] {new Coordinate(-1, -1), new Coordinate(1, -1), new Coordinate(1, 1),
                        new Coordinate(.01, 1), new Coordinate(.01, 0), new Coordinate(-.01, 0),
                        new Coordinate(-.01, 1), new Coordinate(-1, 1), new Coordinate(-1, -1)});
        b.addLineString(ring);
        var d = b.build();
        probe(d, new Random(3));
        probe(d.clipTo(BOX), new Random(4));
    }
    @Test
    void circular() {
        var b = VoronoiDiagram.builder();
        for (int i = 0; i < 32; i++) {
            double angle = i * Math.PI / 16;
            b.addPoint(Math.cos(angle), Math.sin(angle));
        }
        var d = b.clipTo(BOX).build();
        assertEquals(32, d.cells().size());
        probe(d, new Random(6));
    }
    @Test
    void largeUnbounded() {
        var b = VoronoiDiagram.builder();
        var r = new Random(42);
        for (int i = 0; i < 1000; i++) b.addPoint(r.nextDouble(-.45, .45), r.nextDouble(-.45, .45));
        var d = b.build();
        assertEquals(1000, d.cells().size());
    }
    @Test
    void pointEngine() {
        var b = VoronoiDiagram.builder();
        var r = new Random(42);
        for (int i = 0; i < 1000; i++) b.addPoint(r.nextDouble() - .5, r.nextDouble() - .5);
        var d = b.clipTo(BOX).build();
        assertEquals(Optional.empty(), d.fallbackReason());
        assertEquals(1000, d.cells().size());
    }
    @Test
    void unboundedMixed() {
        for (int seed = 0; seed < 15; seed++) {
            var r = new Random(seed);
            var b = VoronoiDiagram.builder();
            for (int i = 0; i < 3; i++) {
                double x = i * .5 - 1;
                b.addSegment(x, r.nextDouble() - .5, x + .4, r.nextDouble() - .5);
                b.addPoint(x, r.nextDouble() + .5);
            }
            var d = b.build();
            probe(d, r);
            probe(d.clipTo(BOX), r);
        }
    }
    @Test
    void chain() {
        var b = VoronoiDiagram.builder();
        b.addSegment(-1, 0, 0, 0);
        b.addSegment(0, 0, 1, 0);
        probe(b.build(), new Random(42));
    }
    @Test
    void mixed() {
        for (int seed = 0; seed < 30; seed++) {
            var r = new Random(seed);
            var b = VoronoiDiagram.builder();
            for (int i = 0; i < 4; i++) {
                double x = i * .5 - 1;
                b.addSegment(x, r.nextDouble() - .5, x + .4, r.nextDouble() - .5);
                b.addPoint(x, r.nextDouble() + .5);
            }
            var d = b.clipTo(BOX).build();
            probe(d, r);
        }
    }
    static void probe(VoronoiDiagram d, Random r) {
        d.validate(ValidationLevel.FULL).throwIfInvalid();
        for (int i = 0; i < 50; i++) {
            Vec p = new Vec(4 * r.nextDouble() - 2, 4 * r.nextDouble() - 2);
            var owners = d.locate(p.x(), p.y()).cells().get(0).owners();
            double expected = d.sites().stream().mapToDouble(s -> s.distance(p)).min().orElseThrow();
            assertEquals(expected, owners.get(0).distance(p), 1e-12);
        }
        for (Edge e : d.edges()) {
            Curve c = e.curve();
            Vec p = c.at(mid(c.min(), c.max()));
            double nearest = d.distance(p.x(), p.y());
            for (Cell cell : e.cells())
                for (Site s : cell.owners()) assertEquals(nearest, s.distance(p), 1e-10);
        }
    }
    @Test
    void rings() {
        var b = VoronoiDiagram.builder();
        for (double t : new double[] {.5, 1})
            b.addBoundary((Polygon) new GeometryFactory().toGeometry(new Envelope(-t, t, -t, t)));
        probe(b.build(), new Random(123));
        probe(b.clipTo(BOX).build(), new Random(123));
    }
    @Test
    void grid() {
        var b = VoronoiDiagram.builder();
        for (int i = -2; i <= 2; i++)
            for (int j = -2; j <= 2; j++) b.addPoint(i, j);
        assertEquals(25, b.clipTo(BOX).build().cells().size());
    }
    @Test
    void shifted() {
        for (double t : new double[] {0, 1e8, 1e12}) {
            var b = VoronoiDiagram.builder();
            b.addSegment(t - 1, t, t + 1, t + .5);
            b.addPoint(t, t + 1);
            var d = b.clipTo(new Envelope(t - 2, t + 2, t - 2, t + 2)).build();
            assertEquals(5, d.cells().size());
        }
    }
    @Test
    void parallel() {
        var b = VoronoiDiagram.builder();
        b.addSegment(-1, 0, 1, 0);
        b.addSegment(-1, 1, 1, 1);
        probe(b.build(), new Random(14));
        probe(b.clipTo(BOX).build(), new Random(14));
    }
    @Test
    void tangent() {
        var b = VoronoiDiagram.builder();
        b.addSegment(-5, 0, 5, 0);
        b.addPoint(0, 2);
        var d = b.clipTo(new Envelope(-3, 3, 1, 2)).build();
        assertInstanceOf(Location.VertexLocation.class, d.locate(0, 1));
    }
    @Test
    void nearlyOppositeSpokesPreserveThePointSeed() {
        var b = VoronoiDiagram.builder().clipTo(BOX);
        b.addPoint(0, 0);
        for (int i : new int[]{0, 1, 2, 7}) {
            double a = i * 2 * Math.PI / 12 + .1;
            b.addPoint(Math.cos(a), Math.sin(a));
        }
        // Spokes 1 and 7 have nonzero orientation but their rounded projection is zero.
        var reference = b.options(BuildOptions.DEFAULT.withCandidates(CandidateStrategy.EXHAUSTIVE)).build();
        var nativeSeed = b.options(BuildOptions.DEFAULT.withCandidates(CandidateStrategy.NATIVE)).build();
        assertEquals(StressTest.shape(reference), StressTest.shape(nativeSeed));
        nativeSeed.validate(ValidationLevel.FULL).throwIfInvalid();
    }

    // Default discovery must handle all adjacent walls at a high-valence junction.
    @Test
    void junctionFans() {
        for (int k = 3; k <= 12; k++) {
            var b = VoronoiDiagram.builder();
            for (int i = 0; i < k; i++) {
                double a = i * 2 * Math.PI / k + .1;
                b.addSegment(0, 0, Math.cos(a), Math.sin(a));
            }
            var d = b.clipTo(BOX).build();
            assertEquals(Optional.empty(), d.fallbackReason(), "fan " + k);
            d.validate(ValidationLevel.FULL).throwIfInvalid();
            var exhaustive = new Topology(new Frontier(d.sites(), BOX, CandidateStrategy.EXHAUSTIVE, 2, null));
            assertEquals(exhaustive.cells.size(), d.cells().size(), "fan " + k);
            assertEquals(exhaustive.edges.size(), d.edges().size(), "fan " + k);
            assertEquals(exhaustive.vertices.size(), d.vertices().size(), "fan " + k);
            assertEquals(k, d.nearestTies(0, 0).size());
            probe(d, new Random(k));
        }
    }
    // A corner whose other endpoints are cocircular about it gives vertices exactly on
    // the new segment's clearance disk. The port used to reject them by a few ulps.
    @Test
    void cocircularCorner() {
        var b = VoronoiDiagram.builder();
        for (int i = 0; i < 4; i++) {
            double a = i * Math.PI / 2 + .1;
            if (i < 2)
                b.addSegment(0, 0, .5 * Math.cos(a), .5 * Math.sin(a));
            else
                b.addPoint(.5 * Math.cos(a), .5 * Math.sin(a));
        }
        var d = b.clipTo(BOX).build();
        assertEquals(Optional.empty(), d.fallbackReason());
        probe(d, new Random(9));
    }
    @Test
    void coincident() {
        var b = VoronoiDiagram.builder();
        b.addSegment(0, 0, 1, 0);
        assertEquals(1, b.clipTo(new Envelope(0, 1, 0, 1)).build().cells().size());
    }
}
