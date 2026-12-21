package com.github.micycle1.openvoronoi4j.pocket;

import static org.junit.jupiter.api.Assertions.*;

import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.geom.Coordinate;
import org.locationtech.jts.geom.GeometryFactory;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.pocket.SpiralBuilder.TreePosition;

class SpiralSplineTest {
	private static List<Vec> fit(List<Vec> raw, double tolerance) {
		var path = new ArrayList<TreePosition>();
		for (Vec p : raw) {
			var position = new TreePosition();
			position.point = p;
			position.clearance = 10;
			position.inner = position;
			position.index = path.size();
			path.add(position);
		}
		return new SpiralSpline(path, 4, 1, tolerance).fit(List.of(), points -> false, raw);
	}

	@Test
	void straightRunsNeedNoExtraSamples() {
		var line = List.of(new Vec(0, 0), new Vec(500, 0), new Vec(1000, 0));
		assertEquals(line, fit(line, 1e-5));
	}

	@Test
	void opposingBendsCannotHideAtTheMidpoint() {
		var raw = List.of(new Vec(-20, 0), new Vec(0, 0), new Vec(0, 4), new Vec(20, 4));
		double tolerance = 0.01;
		var points = fit(raw, tolerance);
		assertTrue(points.size() > fit(raw, 0.1).size());
		assertEquals(raw.get(0), points.get(0));
		assertEquals(raw.get(3), points.get(points.size() - 1));
		var factory = new GeometryFactory();
		var line = factory.createLineString(points.stream().map(Vec::coordinate).toArray(Coordinate[]::new));
		// Both corners have support 6. Their displacement vectors are
		// (-1,1) and (1,-1), so the central chord midpoint is exact.
		for (int i = 0; i <= 4400; i++) {
			double t = i * 0.01 - 20;
			double shift = Math.pow(Math.max(0, 6 - Math.abs(t)), 3) / 216
					- Math.pow(Math.max(0, 6 - Math.abs(t - 4)), 3) / 216;
			double x = Math.min(t, 0) + Math.max(0, t - 4) - shift;
			double y = Math.max(0, Math.min(t, 4)) + shift;
			assertTrue(line.distance(factory.createPoint(new Coordinate(x, y))) <= tolerance);
		}
	}
}
