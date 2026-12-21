package com.github.micycle1.openvoronoi4j.client;

import static org.junit.jupiter.api.Assertions.*;

import java.lang.reflect.Modifier;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Envelope;

import com.github.micycle1.openvoronoi4j.BuildDiagnostics;
import com.github.micycle1.openvoronoi4j.BuildOptions;
import com.github.micycle1.openvoronoi4j.ConstructionStrategy;
import com.github.micycle1.openvoronoi4j.VoronoiBuilder;
import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.clearance.ClearanceExtremum;
import com.github.micycle1.openvoronoi4j.clearance.ClearanceIntersection;
import com.github.micycle1.openvoronoi4j.clearance.ClearanceProfile;
import com.github.micycle1.openvoronoi4j.geometry.ContactType;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Projection;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.medialaxis.*;
import com.github.micycle1.openvoronoi4j.medialaxis.pruning.*;
import com.github.micycle1.openvoronoi4j.pocket.*;
import com.github.micycle1.openvoronoi4j.polygon.BoundarySegment;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.query.Location;
import com.github.micycle1.openvoronoi4j.query.NearestSite;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.PointSite;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.Site;
import com.github.micycle1.openvoronoi4j.site.SiteId;
import com.github.micycle1.openvoronoi4j.topology.Boundary;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.CellId;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;
import com.github.micycle1.openvoronoi4j.topology.Vertex;
import com.github.micycle1.openvoronoi4j.validation.ValidationLevel;
import com.github.micycle1.openvoronoi4j.validation.ValidationReport;

/** Exercise the API from outside the package that owns the mutable graph. */
class PublishedDiagramTest {
	@Test
	void publicSignaturesDoNotExposeInternals() {
		for (var type : List.of(VoronoiBuilder.class, VoronoiDiagram.class, BuildOptions.class, ConstructionStrategy.class,
				Cell.class, CellId.class, Edge.class, HalfEdge.class, Vertex.class, ClearanceProfile.class, Curve.class,
				Feature.class, Location.class, NearestSite.class, Site.class, SiteId.class, PointSite.class, SegmentSite.class,
				BuildDiagnostics.class, Boundary.class, BoundarySegment.class, PolygonDiagram.class, Projection.class,
				ContactType.class, ClearanceExtremum.class, ClearanceIntersection.class,
				MedialAxis.class, MedialBranch.class, MedialComponent.class, MedialNode.class, MedialRegion.class,
				Pruning.class, PruningMode.class, PruningStrategy.class, BranchMetrics.class,
				MedialAxisPocket.class, MedialAxisPocket.Component.class, MedialAxisPocket.Step.class, MedialAxisPocket.Tangent.class,
				SpiralToolPath.class, SpiralToolPath.Component.class, SpiralToolPath.Options.class,
				InscribedDisk.class, Vec.class, ValidationLevel.class, ValidationReport.class, VoronoiConstructionException.class)) {
			checkSignatures(type);
		}
	}

	private static void checkSignatures(Class<?> type) {
		String internal = VoronoiDiagram.class.getPackageName() + ".internal.";
		for (var method : type.getMethods()) {
			assertFalse(method.toGenericString().contains(internal), method::toString);
		}
		for (var constructor : type.getConstructors()) {
			assertFalse(constructor.toGenericString().contains(internal), constructor::toString);
		}
		for (var field : type.getFields()) {
			assertFalse(field.toGenericString().contains(internal), field::toString);
		}
		for (var nested : type.getDeclaredClasses()) {
			if (Modifier.isPublic(nested.getModifiers())) {
				checkSignatures(nested);
			}
		}
	}

	@Test
	void graphObjectsExposeNoEditors() {
		for (var type : List.of(Vertex.class, Edge.class, HalfEdge.class, Cell.class,
				MedialAxis.class, MedialBranch.class, MedialComponent.class, MedialNode.class, MedialRegion.class)) {
			assertTrue(Modifier.isFinal(type.getModifiers()));
			assertEquals(0, type.getConstructors().length);
			assertEquals(0, type.getFields().length);
			for (var method : type.getDeclaredMethods()) {
				if (!Modifier.isPublic(method.getModifiers())) {
					continue;
				}
				assertNotEquals(void.class, method.getReturnType(), method::toString);
			}
		}
	}

	@Test
	void rebuildingAndClippingPreserveThePublishedGraph() {
		var b = VoronoiDiagram.builder().options(BuildOptions.DEFAULT.withStrategy(ConstructionStrategy.INCREMENTAL));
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
