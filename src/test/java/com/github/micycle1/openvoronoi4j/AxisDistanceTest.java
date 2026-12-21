package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;

import org.junit.jupiter.api.Test;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.SiteId;

class AxisDistanceTest {
	@Test
	void projectionAndEndpointTiesInBothDirections() {
		for (boolean vertical : new boolean[] { false, true }) {
			Vec a = new Vec(1, 1), b = vertical ? new Vec(1, 3) : new Vec(3, 1);
			for (var s : List.of(new SegmentSite(new SiteId(0), a, b), new SegmentSite(new SiteId(1), b, a))) {
				for (double t : new double[] { 0, 1, Math.nextUp(1d), 2, Math.nextDown(3d), 3, 4 }) {
					Vec q = vertical ? new Vec(2, t) : new Vec(t, 2);
					var left = new Feature.Point(a, List.of(s));
					var right = new Feature.Point(b, List.of(s));
					assertEquals(t <= 1 ? 0 : -1, Distances.compareExact(q, s, left));
					assertEquals(t >= 3 ? 0 : -1, Distances.compareExact(q, s, right));
					assertEquals(t > 1 && t < 3, Distances.closerThanBoth(q, s, left, right));
				}
			}
		}
	}
}
