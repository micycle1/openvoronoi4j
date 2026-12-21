package com.github.micycle1.openvoronoi4j.query;

import java.util.List;

import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;
import com.github.micycle1.openvoronoi4j.topology.Vertex;

/**
 * Result of point location within the diagram domain. Boundary locations can
 * have multiple incident cells.
 */
public sealed interface Location {
	/** Incident cells, empty for outside-domain and empty results. */
	List<Cell> cells();

	/** The query lies strictly inside one cell. */
	record CellLocation(Cell cell) implements Location {
		@Override
		public List<Cell> cells() {
			return List.of(cell);
		}
	}

	/** The query lies along an edge, away from its finite endpoints. */
	record EdgeLocation(Edge edge) implements Location {
		@Override
		public List<Cell> cells() {
			return edge.cells();
		}
	}

	/** The query coincides with a finite vertex, including a corner of the clip. */
	record VertexLocation(Vertex vertex) implements Location {
		@Override
		public List<Cell> cells() {
			return vertex.cells();
		}
	}

	/**
	 * The query is outside the clipping rectangle. Nearest-site queries are still
	 * available.
	 */
	record OutsideDomain() implements Location {
		@Override
		public List<Cell> cells() {
			return List.of();
		}
	}

	/** There are no sites and the query is inside the domain. */
	record Empty() implements Location {
		@Override
		public List<Cell> cells() {
			return List.of();
		}
	}
}
