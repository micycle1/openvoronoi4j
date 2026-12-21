package com.github.micycle1.openvoronoi4j.medialaxis;

import static org.junit.jupiter.api.Assertions.*;

import java.util.*;

import org.junit.jupiter.api.Test;
import org.locationtech.jts.io.WKTReader;

import com.github.micycle1.openvoronoi4j.polygon.PolygonDiagram;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.HalfEdge;

/** Exercise multigraph cases on subsets of an actual square frame. */
class MedialAxisBuilderTest {
	@Test
	void loopAndParallelBranchesSurviveContraction() throws Exception {
		var frame = new WKTReader().read("POLYGON ((0 0,12 0,12 12,0 12,0 0),(4 4,8 4,8 8,4 8,4 4))");
		var axis = PolygonDiagram.of(frame).medialAxis();
		List<Edge> edges = new ArrayList<>();
		for (var b : axis.branches()) {
			if (!b.isTerminal()) {
				b.path().stream().map(HalfEdge::edge).forEach(edges::add);
			}
		}
		for (int tips = 0; tips <= 2; tips++) {
			var graph = new MedialAxisBuilder(edges);
			assertEquals(1, graph.components.size());
			assertEquals(1, graph.components.get(0).cycleRank());
			assertEquals(tips, graph.branches.stream().filter(MedialBranch::isBridge).count());
			assertEquals(tips == 2 ? 2 : 1, graph.branches.stream().filter(MedialBranch::isOnCycle).count());
			assertEquals(tips == 2 ? 0 : 1, graph.branches.stream().filter(MedialBranch::isClosed).count());
			assertEquals(graph.branches.size() * 2, graph.nodes.stream().mapToInt(MedialNode::degree).sum());
			if (tips < 2) {
				var next = axis.branches().stream().filter(MedialBranch::isTerminal).skip(tips).findFirst().orElseThrow();
				next.path().stream().map(HalfEdge::edge).forEach(edges::add);
			}
		}
	}
}
