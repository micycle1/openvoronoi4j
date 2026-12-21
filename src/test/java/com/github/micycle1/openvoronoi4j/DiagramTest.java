package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;

class DiagramTest {
    VoronoiBuilder builder = VoronoiDiagram.builder();
    Envelope rect = new Envelope(-3, 3, -3, 3);
    @Test
    void empty() {
        var d = builder.build();
        assertInstanceOf(Location.Empty.class, d.locate(0, 0));
        assertThrows(NoSuchElementException.class, () -> d.nearestSite(1, 1));
        assertEquals(Double.POSITIVE_INFINITY, d.distance(1, 1));
    }
    @Test
    void point() {
        var p = new Coordinate(1, 1);
        var id = builder.addPoint(p);
        p.x = 5;
        assertSame(id, builder.addPoint(1, 1));
        assertEquals(1, builder.build().cells().size());
        var d = builder.clipTo(rect).build();
        assertEquals(4, d.edges().size());
        assertEquals(0, d.distance(1, 1));
        assertInstanceOf(Location.OutsideDomain.class, d.locate(5, 1));
        assertEquals(4, d.distance(5, 1));
    }
    @Test
    void two() {
        builder.addPoint(-1, 0);
        builder.addPoint(1, 0);
        var d = builder.build();
        assertEquals(1, d.edges().size());
        assertEquals(2, d.nearestTies(0, 2).size());
        assertInstanceOf(Location.EdgeLocation.class, d.locate(0, 1));
        assertEquals(7, d.clipTo(rect).edges().size());
    }
    @Test
    void square() {
        for (double x : new double[] {-1, 1})
            for (double y : new double[] {-1, 1}) builder.addPoint(x, y);
        var d = builder.build();
        assertEquals(4, d.edges().size());
        assertEquals(4, d.vertices().get(0).outgoing().size());
        assertEquals(4, d.clipTo(rect).cells().size());
    }
    @Test
    void segment() {
        builder.addSegment(-1, 0, 1, 0);
        var d = builder.build();
        assertEquals(4, d.cells().size());
        assertEquals(5, d.edges().size());
        assertEquals(4, d.clipTo(rect).cells().size());
        assertInstanceOf(Location.EdgeLocation.class, d.locate(0, 0));
    }
    @Test
    void disconnected() {
        var id = builder.addSegment(-5, 0, 5, 0);
        builder.addPoint(0, 2);
        var d = builder.clipTo(new Envelope(-3, 3, 1.5, 2)).build();
        assertEquals(2, d.cellsOf(id).size());
        var a = (Location.CellLocation) d.locate(-2.5, 1.75);
        var b = (Location.CellLocation) d.locate(2.5, 1.75);
        assertNotEquals(a.cell().id(), b.cell().id());
        assertEquals(a.cell().feature(), b.cell().feature());
        assertEquals(2, d.edges().stream().filter(e -> e.curve() instanceof Curve.Parabola).count());
    }
    @Test
    void corner() {
        var first = builder.addSegment(-2, 0, 0, 0);
        builder.addSegment(0, 0, 0, 2);
        var d = builder.clipTo(rect).build();
        assertEquals(2, d.nearestTies(1, -1).size());
        assertSame(first, d.nearestSites(1, -1, 1).get(0).site().id());
        assertInstanceOf(Location.CellLocation.class, d.locate(1, -1));
        assertInstanceOf(Location.VertexLocation.class, d.locate(0, 0));
    }
    @Test
    void spike() {
        Coordinate a = new Coordinate(.4676644843944667, .14559440261470627);
        Coordinate b = new Coordinate(.5299451505909778, .22422772973181948);
        Coordinate c = new Coordinate(.6406656057326543, .3640239162472442);
        Coordinate e = new Coordinate(.20962013060047913, .48303100856119374);
        builder.addSegment(a, b);
        builder.addSegment(b, c);
        builder.addSegment(e, b);
        var d = builder.clipTo(new Envelope(0, 1, 0, 1)).build();
        d.validate(ValidationLevel.FULL).throwIfInvalid();
        assertEquals(3, d.nearestTies(b.x, b.y).size());
        assertInstanceOf(Location.VertexLocation.class, d.locate(b.x, b.y));
    }
    @Test
    void distant() {
        builder.addPoint(-1, 0);
        builder.addPoint(1, 0);
        builder.addSegment(0, 1e-6, 0, 1);
        var d = builder.build();
        d.validate(ValidationLevel.FULL).throwIfInvalid();
        assertTrue(d.windowExpansions() > 0);
        assertTrue(d.vertices().stream().anyMatch(v -> Math.abs(v.point().y() + 499999.9999995) < .0001));
    }
    @Test
    void collinear() {
        builder.addSegment(-1, 0, 0, 0);
        builder.addSegment(0, 0, 1, 0);
        assertEquals(6, builder.clipTo(rect).build().cells().size());
    }
    @Test
    void polygon() {
        builder.addBoundary((Polygon) new GeometryFactory().toGeometry(new Envelope(-1, 1, -1, 1)));
        assertEquals(12, builder.clipTo(rect).build().cells().size());
    }
    @Test
    void validateInput() {
        assertThrows(IllegalArgumentException.class, () -> builder.addPoint(Double.NaN, 0));
        builder.addSegment(0, 0, 1, 1);
        builder.addSegment(0, 1, 1, 0);
        assertThrows(IllegalArgumentException.class, builder::build);
    }
    @Test
    void randomPoints() {
        var r = new Random(1);
        for (int i = 0; i < 40; i++) builder.addPoint(r.nextDouble(), r.nextDouble());
        var d = builder.clipTo(rect).build();
        for (int i = 0; i < 100; i++) {
            Vec p = new Vec(r.nextDouble(), r.nextDouble());
            var expected = d.sites()
                                   .stream()
                                   .sorted(Comparator.comparingDouble(s -> s.distance(p)))
                                   .limit(5)
                                   .toList();
            assertEquals(expected, d.nearestSites(p.x(), p.y(), 5).stream().map(NearestSite::site).toList());
            assertEquals(expected.get(0), d.locate(p.x(), p.y()).cells().get(0).owners().get(0));
        }
    }
}
