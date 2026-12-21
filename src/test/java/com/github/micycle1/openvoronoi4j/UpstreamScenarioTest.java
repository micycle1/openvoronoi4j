package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.algorithm.construct.MaximumInscribedCircle;
import org.locationtech.jts.geom.*;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.medialaxis.pruning.Pruning;
import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.query.Location;
import com.github.micycle1.openvoronoi4j.topology.Vertex;

/**
 * Scenarios adapted from the C++ OpenVoronoi test suite (src/test): irregular
 * closed polygons, random simple polygons and opposed collinear chains.
 */
class UpstreamScenarioTest {
	private static final GeometryFactory GF = new GeometryFactory();
	private static final Envelope BOX = new Envelope(-2, 2, -2, 2);

	/** cpptest_medial_axis / cpptest_offset. */
	private static final double[][] PENTAGON = { { -.1, -.2 }, { .2, .1 }, { .4, .2 }, { .6, .6 }, { -.6, .3 } };
	/** cpptest_polygon. */
	private static final double[][] HEXAGON = { { 0, .5 }, { .5, .5 }, { .7, 0 }, { .4, -.3 }, { -.2, -.2 }, { 0, 0 } };
	/** cpptest_square: non-dyadic half-width. */
	private static final double[][] SQUARE = { { -.4567, -.4567 }, { -.4567, .4567 }, { .4567, .4567 }, { .4567, -.4567 } };

	@Test
	void pentagon() {
		fixedPolygon(PENTAGON);
	}

	@Test
	void hexagon() {
		fixedPolygon(HEXAGON);
	}

	@Test
	void nonDyadicSquare() {
		fixedPolygon(SQUARE);
	}

	/**
	 * Every rotation and reversal of the ring describes the same sites, so must
	 * give the same diagram; each must also agree with JTS on clearance.
	 */
	private static void fixedPolygon(double[][] ring) {
		List<Vec> reference = null;
		for (boolean reverse : new boolean[] { false, true }) {
			for (int start = 0; start < ring.length; start++) {
				var poly = polygon(ring, start, reverse);
				var d = VoronoiDiagram.builder().addBoundary(poly).build();
				RobustnessTest.probe(d, new Random(start));
				RobustnessTest.probe(VoronoiDiagram.builder().addBoundary(poly).clipTo(BOX).build(), new Random(start));
				checkClearance(d, poly);
				var vertices = sortedVertices(d);
				String label = "start=" + start + " reverse=" + reverse;
				if (reference == null) {
					reference = vertices;
				} else {
					assertEquals(reference.size(), vertices.size(), label);
					for (int i = 0; i < vertices.size(); i++) {
						assertEquals(0, reference.get(i).distance(vertices.get(i)), 1e-9, label);
					}
				}
			}
		}
	}

	@Test
	void irregularMedialCoverage() {
		for (int n : new int[] { 8, 16, 32, 64 }) {
			for (int seed = 0; seed < Integer.getInteger("coverage.seeds", 5); seed++) {
				var input = twoOptPolygon(n, new Random(seed * 1000L + n));
				String label = "n=" + n + " seed=" + seed;
				var axis = PolygonDiagram.of(input).medialAxis();
				assertEquals(1, axis.components().size(), label);
				assertEquals(0, axis.components().get(0).cycleRank(), label);
				var disk = axis.largestDisk().orElseThrow();
				assertEquals(input.getBoundary().distance(GF.createPoint(disk.center().coordinate())), disk.radius(), 1e-10, label);
				assertEquals(MaximumInscribedCircle.getRadiusLine(input, 1e-4).getLength(), disk.radius(), 2e-4, label);
				for (var graph : List.of(axis, axis.prune(Pruning.relativeErosionThickness(.3)),
						axis.prune(Pruning.contactAngle(Math.toRadians(65))))) {
					assertEquals(axis.largestDisk(), graph.largestDisk(), label);
					assertEquals(1, graph.components().size(), label);
					assertEquals(0, graph.components().get(0).cycleRank(), label);
					assertTrue(axis.edges().containsAll(graph.edges()), label);
					var tiles = graph.toCoverage(GF, 1e-4);
					assertTrue(tiles.stream().allMatch(Polygon::isValid), label);
					assertTrue(org.locationtech.jts.coverage.CoverageValidator.isValid(tiles.toArray(Polygon[]::new)), label);
					assertEquals(input.getArea(), tiles.stream().mapToDouble(Polygon::getArea).sum(), 1e-10, label);
				}
			}
		}
	}

	/** pytest_2opt_rpg: random simple polygons from 2-opt untangling. */
	@Test
	void randomSimplePolygons() {
		var failures = new StringBuilder();
		int count = 0;
		for (int n : new int[] { 5, 8, 16, 32, 64 }) {
			for (int seed = 0; seed < Integer.getInteger("polygon.seeds", 20); seed++) {
				var r = new Random(seed * 1000L + n);
				var poly = twoOptPolygon(n, r);
				try {
					var d = VoronoiDiagram.builder().addBoundary(poly).build();
					RobustnessTest.probe(d, r);
					checkClearance(d, poly);
					RobustnessTest.probe(VoronoiDiagram.builder().addBoundary(poly).clipTo(BOX).build(), r);
				} catch (AssertionError | RuntimeException e) {
					count++;
					failures.append("n=").append(n).append(" seed=").append(seed).append(": ").append(e.getMessage()).append('\n').append(poly)
							.append('\n');
				}
			}
		}
		assertEquals(0, count, failures::toString);
	}

	/**
	 * cpptest_para_lines: two collinear diagonal segments sharing a point, in all
	 * four orientation combinations (upstream's "-r" makes the shared point the
	 * end of both).
	 */
	@Test
	void opposedCollinearChain() {
		Vec a = new Vec(0, 0), m = new Vec(.1, .1), c = new Vec(.2, .2);
		Vec[][][] variants = { { { a, m }, { m, c } }, { { a, m }, { c, m } }, { { m, a }, { m, c } }, { { m, a }, { c, m } } };
		List<Vec> reference = null;
		int cells = -1;
		for (Vec[][] v : variants) {
			var b = VoronoiDiagram.builder();
			for (Vec[] s : v) {
				b.addSegment(s[0].x(), s[0].y(), s[1].x(), s[1].y());
			}
			var d = b.build();
			RobustnessTest.probe(d, new Random(7));
			var clipped = b.clipTo(BOX).build();
			RobustnessTest.probe(clipped, new Random(7));
			assertEquals(2, d.nearestTies(m.x(), m.y()).size());
			assertInstanceOf(Location.VertexLocation.class, d.locate(m.x(), m.y()));
			// the shared point's cell must not leak past the perpendicular through it
			assertEquals(0, d.distance(.1 + 1e-3, .1 + 1e-3), 1e-15);
			var vertices = sortedVertices(d);
			if (reference == null) {
				reference = vertices;
				cells = clipped.cells().size();
			} else {
				assertEquals(cells, clipped.cells().size());
				assertEquals(reference.size(), vertices.size());
				for (int i = 0; i < vertices.size(); i++) {
					assertEquals(0, reference.get(i).distance(vertices.get(i)), 1e-12);
				}
			}
		}
	}

	/**
	 * Vertex clearance must match the nearest-site query everywhere, and inside
	 * the polygon the distance to its boundary; the largest interior clearance is
	 * the maximum inscribed circle (cpptest_medial_axis's clearance discs).
	 */
	private static void checkClearance(VoronoiDiagram d, Polygon poly) {
		double best = 0;
		for (Vertex v : d.vertices()) {
			Vec p = v.point();
			assertEquals(d.distance(p.x(), p.y()), v.clearance(), 1e-12);
			var pt = GF.createPoint(p.coordinate());
			if (poly.contains(pt)) {
				assertEquals(poly.getExteriorRing().distance(pt), v.clearance(), 1e-12);
				best = Math.max(best, v.clearance());
			}
		}
		double tolerance = 1e-7;
		double mic = MaximumInscribedCircle.getRadiusLine(poly, tolerance).getLength();
		assertTrue(best >= mic - 1e-12, () -> "no interior vertex reaches the inscribed radius " + mic);
		assertTrue(best <= mic + 2 * tolerance, () -> "interior clearance exceeds the inscribed radius " + mic);
	}

	private static Polygon polygon(double[][] ring, int start, boolean reverse) {
		int n = ring.length;
		var cs = new Coordinate[n + 1];
		for (int i = 0; i < n; i++) {
			int j = reverse ? Math.floorMod(start - i, n) : (start + i) % n;
			cs[i] = new Coordinate(ring[j][0], ring[j][1]);
		}
		cs[n] = cs[0];
		return GF.createPolygon(cs);
	}

	/**
	 * Random points in a random order, untangled by reversing the path between
	 * any two crossing edges until none cross (each reversal shortens the tour).
	 */
	static Polygon twoOptPolygon(int n, Random r) {
		var p = new Coordinate[n];
		for (int i = 0; i < n; i++) {
			p[i] = new Coordinate(2 * r.nextDouble() - 1, 2 * r.nextDouble() - 1);
		}
		var li = new org.locationtech.jts.algorithm.RobustLineIntersector();
		boolean changed = true;
		while (changed) {
			changed = false;
			for (int i = 0; i < n && !changed; i++) {
				for (int j = i + 2; j < n && !changed; j++) {
					if (i == 0 && j == n - 1) {
						continue; // adjacent through the closing edge
					}
					li.computeIntersection(p[i], p[i + 1], p[j], p[(j + 1) % n]);
					if (li.hasIntersection()) {
						Collections.reverse(Arrays.asList(p).subList(i + 1, j + 1));
						changed = true;
					}
				}
			}
		}
		var cs = Arrays.copyOf(p, n + 1);
		cs[n] = p[0];
		var poly = GF.createPolygon(cs);
		assertTrue(poly.isValid(), poly::toString);
		return poly;
	}

	private static List<Vec> sortedVertices(VoronoiDiagram d) {
		var out = new ArrayList<Vec>();
		for (Vertex v : d.vertices()) {
			out.add(v.point());
		}
		out.sort(Comparator.comparingDouble(Vec::x).thenComparingDouble(Vec::y));
		return out;
	}
}
