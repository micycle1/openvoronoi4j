package com.github.micycle1.openvoronoi4j;

import java.util.List;

public sealed interface Location {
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
