package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import java.lang.reflect.Modifier;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Envelope;
import com.github.micycle1.openvoronoi4j.*;

/** Exercise the API from outside the package that owns the mutable graph. */
class PublishedDiagramTest {
    @Test
    void graphObjectsExposeNoEditors() {
        for (var type : List.of(Vertex.class, Edge.class, HalfEdge.class, Cell.class)) {
            assertTrue(Modifier.isFinal(type.getModifiers()));
            assertEquals(0, type.getConstructors().length);
            assertEquals(0, type.getFields().length);
            for (var method : type.getDeclaredMethods()) {
                if (!Modifier.isPublic(method.getModifiers())) continue;
                assertNotEquals(void.class, method.getReturnType(), method::toString);
                assertFalse(method.toGenericString().contains(".v2.internal."), method::toString);
            }
        }
    }

    @Test
    void rebuildingAndClippingPreserveThePublishedGraph() {
        var b = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withCandidates(CandidateStrategy.NATIVE));
        var id = b.addSegment(-1, 0, 1, 0);
        b.addPoint(0, 1);
        var first = b.build();
        var vertex = first.vertices().get(0);
        var point = vertex.point();
        var h = vertex.outgoing().get(0);
        var cell = h.cell().orElseThrow();
        var prev = h.previous().orElseThrow();

        vertex.position().x += 10;
        assertEquals(point.x(), vertex.position().x);
        assertThrows(UnsupportedOperationException.class, () -> first.cellsOf(id).clear());
        assertThrows(UnsupportedOperationException.class, () -> cell.owners().clear());
        assertThrows(UnsupportedOperationException.class, () -> h.edge().cells().clear());

        b.addSegment(1, 0, 1, 1);
        b.build().validate(ValidationLevel.FULL).throwIfInvalid();
        first.clipTo(new Envelope(-2, 2, -2, 2)).validate(ValidationLevel.FULL).throwIfInvalid();
        assertSame(cell, h.cell().orElseThrow());
        assertSame(prev, h.previous().orElseThrow());
        assertSame(h, prev.next().orElseThrow());
        assertSame(vertex, h.source().orElseThrow());
        first.validate(ValidationLevel.FULL).throwIfInvalid();
    }
}
