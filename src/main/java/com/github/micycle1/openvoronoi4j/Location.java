package com.github.micycle1.openvoronoi4j;

import java.util.List;

/** Result of point location within the diagram domain. Boundary locations can have multiple incident cells. */
public sealed interface Location {
	/** Incident cells, empty for outside-domain and empty results. */
	List<Cell> cells();

	record CellLocation(Cell cell) implements Location {
		@Override
		public List<Cell> cells() {
			return List.of(cell);
		}
	}

	record EdgeLocation(Edge edge) implements Location {
		@Override
		public List<Cell> cells() {
			return edge.cells();
		}
	}

	record VertexLocation(Vertex vertex) implements Location {
		@Override
		public List<Cell> cells() {
			return vertex.cells();
		}
	}

	record OutsideDomain() implements Location {
		@Override
		public List<Cell> cells() {
			return List.of();
		}
	}

	record Empty() implements Location {
		@Override
		public List<Cell> cells() {
			return List.of();
		}
	}
}
