package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.Envelope;

import com.github.micycle1.openvoronoi4j.BuildOptions;
import com.github.micycle1.openvoronoi4j.ConstructionStrategy;
import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.geometry.ContactType;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.query.Location;
import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;

class TraversalTest {
	@Test
	void stripHasTwoIndependentOpenWalks() {
		var b = VoronoiDiagram.builder();
		var id = b.addPoint(0, 0);
		assertTrue(b.build().cells().get(0).boundaries().isEmpty());
		b.addPoint(-2, 0);
		b.addPoint(2, 0);
		var diagram = b.build();
		Cell strip = diagram.cellsOf(id).get(0);
		assertTrue(strip.isPointCell());
		assertEquals(2, strip.boundaries().size());
		assertEquals(2, strip.edges().size());
		for (var boundary : strip.boundaries()) {
			assertFalse(boundary.isClosed());
			assertFalse(boundary.isBounded());
			assertEquals(1, boundary.halfEdges().size());
			var h = boundary.halfEdges().get(0);
			assertTrue(h.tangentAtStart().isEmpty());
			assertTrue(h.tangentAtEnd().isEmpty());
			assertTrue(h.oppositeCell().isPresent());
		}
		for (Cell cell : diagram.clipTo(new Envelope(-4, 4, -4, 4)).cells()) {
			assertEquals(1, cell.boundaries().size());
			var boundary = cell.boundaries().get(0);
			assertTrue(boundary.isClosed());
			assertTrue(boundary.isBounded());
			assertEquals(cell.halfEdges(), boundary.halfEdges());
			assertThrows(UnsupportedOperationException.class, () -> boundary.halfEdges().clear());
		}
	}

	@Test
	void directionsAndContactsAtVertices() {
		var b = VoronoiDiagram.builder();
		b.addPoint(0, 4);
		b.addSegment(-5, 0, 5, 0);
		var d = b.build();
		var arc = d.bisectors().stream().filter(e -> e.curve() instanceof Curve.Parabola).findFirst().orElseThrow();
		assertTrue(arc.isBounded());
		assertEquals(arc.curve().length(), arc.length());
		assertEquals(arc.start().orElseThrow().point(), arc.pointAt(arc.curve().min()));
		assertThrows(IllegalArgumentException.class, () -> arc.pointAt(Math.nextUp(arc.curve().max())));
		assertTrue(arc.forward().isForward());
		assertFalse(arc.reverse().isForward());
		var u = arc.forward().tangentAtStart().orElseThrow();
		var v = arc.reverse().tangentAtEnd().orElseThrow();
		assertEquals(1, Math.hypot(u.x(), u.y()), 1e-14);
		assertEquals(new Vec(-v.x(), -v.y()), u);
		for (var vertex : d.vertices()) {
			assertEquals(vertex.degree(), vertex.incidentEdges().size());
			assertEquals(vertex.incidentEdges().stream().filter(Edge::isBisector).toList(), vertex.incidentBisectors());
			assertEquals(vertex.contacts().stream().distinct().count(), vertex.contacts().size());
		}
		for (var e : d.edges()) {
			if (e.role() == Edge.Role.FEATURE_TRANSITION) {
				assertEquals(1, e.contacts(e.curve().min() == 0 ? 1 : -1).size());
			}
		}
		var corner = VoronoiDiagram.builder();
		corner.addSegment(0, 0, 4, 0);
		corner.addSegment(0, 0, 0, 4);
		var origin = assertInstanceOf(Location.VertexLocation.class, corner.build().locate(0, 0)).vertex();
		assertEquals(2, origin.incidentSites().size());
		assertEquals(List.of(new Vec(0, 0)), origin.contacts());
	}

	@Test
	void siteProjectionRespectsDirectionAndEndpointNormals() {
		var b = VoronoiDiagram.builder();
		var line = b.addSegment(6, 8, 0, 0);
		var point = b.addPoint(10, 0);
		var d = b.build();
		Site s = d.site(line);
		assertEquals(ContactType.START, s.project(2, 11).type());
		assertEquals(ContactType.END, s.project(-1, -1).type());
		var projection = s.project(new Coordinate(-1, 7));
		assertEquals(ContactType.INTERIOR, projection.type());
		assertEquals(new Vec(3, 4), projection.point());
		assertEquals(.5, projection.parameter());
		assertEquals(5, projection.distance());
		assertEquals(ContactType.POINT, d.site(point).project(new Vec(0, 0)).type());
	}

	@Test
	void queryOverloadsAndBuilderCopyUseTheSameInputs() {
		var builder = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withStrategy(ConstructionStrategy.EXHAUSTIVE));
		var first = builder.addPoint(1, 1, "first");
		var d = builder.clipTo(new Envelope(0, 4, 0, 4)).build();
		var copy = d.toBuilder();
		assertSame(first, copy.addPoint(1, 1, "first"));
		copy.addPoint(3, 1);
		var updated = copy.build();
		assertEquals(d.clipEnvelope(), updated.clipEnvelope());
		assertEquals(1, d.sites().size());
		assertSame(first, updated.sites().get(0).id());
		assertEquals(ConstructionStrategy.EXHAUSTIVE, updated.diagnostics().strategy().orElseThrow());
		assertEquals(d.windowExpansions(), d.diagnostics().windowExpansions());
		assertEquals(d.fallbackReason(), d.diagnostics().fallbackReason());
		var p = new Vec(2, 1);
		var c = p.coordinate();
		assertEquals(updated.locate(p), updated.locate(c));
		assertEquals(updated.nearestSite(p), updated.nearestSite(c));
		assertEquals(updated.distance(p), updated.distance(c));
		assertEquals(updated.nearestTies(p), updated.nearestTies(c));
		assertEquals(updated.nearestSites(p, 2), updated.nearestSites(c, 2));
		assertEquals(2, updated.nearestTies(p).size());
	}
}
