package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;
import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.*;

class ContractsTest {
    @Test
    void explicitWindowBudget() {
        var b = VoronoiDiagram.builder().options(new BuildOptions(0, 256, ValidationLevel.FULL));
        b.addPoint(-1, 0);
        b.addPoint(1, 0);
        b.addSegment(0, 1e-6, 0, 1);
        assertThrows(VoronoiConstructionException.class, b::build);
        b.clipTo(new Envelope(-2, 2, -2, 2)).build();
    }
    @Test
    void parabola() {
        var b = VoronoiDiagram.builder();
        b.addSegment(-4, 0, 4, 0);
        b.addPoint(0, 2);
        var d = b.build();
        var edge = d.bisectors()
                           .stream()
                           .filter(e -> e.curve() instanceof Curve.Parabola)
                           .findFirst()
                           .orElseThrow();
        Curve.Parabola p = (Curve.Parabola) edge.curve();
        assertEquals(new Vec(0, 2), p.focus());
        assertEquals(0, p.directrix().origin().y());
        assertEquals(1, edge.clearance().minimum(), 1e-12);
        assertEquals(5, edge.clearance().maximum(), 1e-12);
        assertEquals(11.83154286, p.length(), 1e-7);
        assertEquals(5, p.sample(5).size());
        var line = p.toLineString(new GeometryFactory(), .01);
        for (double t = -4; t < 4; t += .01)
            assertTrue(line.distance(new GeometryFactory().createPoint(p.at(t).coordinate())) <= .01);
        var env = new Envelope(-3, 3, 1.5, 2);
        var extracted = d.clipTo(env);
        var direct = b.clipTo(env).build();
        assertEquals(direct.cells().size(), extracted.cells().size());
        assertEquals(direct.edges().size(), extracted.edges().size());
        extracted.validate(ValidationLevel.FULL).throwIfInvalid();
    }
    @Test
    void invalidArrangement() {
        for (int i = 0; i < 3; i++) {
            var b = VoronoiDiagram.builder();
            b.addSegment(0, 0, 5, 0);
            if (i == 0) b.addSegment(2, 0, 6, 0);
            if (i == 1) b.addPoint(2, 0);
            if (i == 2) b.addSegment(2, 0, 2, 1);
            assertThrows(IllegalArgumentException.class, b::build);
        }
    }
    @Test
    void snapshot() {
        var b = VoronoiDiagram.builder();
        var id = b.addPoint(1, 2);
        var d = b.build();
        b.addPoint(3, 4);
        assertEquals(1, d.sites().size());
        assertThrows(UnsupportedOperationException.class, () -> d.cells().clear());
        ((PointSite) d.site(id)).position().setX(8);
        assertEquals(0, d.distance(1, 2));
        assertFalse(d.containsSite(VoronoiDiagram.builder().addPoint(1, 2)));
    }
    @Test
    void reversalAndScale() {
        for (double scale : new double[] {1e-7, 1, 1e8})
            for (int sign : new int[] {1, -1}) {
                var b = VoronoiDiagram.builder();
                b.addSegment(-scale * sign, 0, scale * sign, 0);
                b.addPoint(0, scale);
                var d = b.build();
                d.validate(ValidationLevel.FULL).throwIfInvalid();
                var cell = d.locate(0, scale * .2).cells().get(0);
                assertEquals(sign > 0 ? Cell.Side.LEFT : Cell.Side.RIGHT, cell.side());
                assertEquals(scale * .2, d.distance(0, scale * .2), Math.ulp(scale));
            }
    }
}
