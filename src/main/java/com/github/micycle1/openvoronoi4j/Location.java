package com.github.micycle1.openvoronoi4j;

import java.util.List;

public sealed interface Location {
    List<Cell> cells();
    record CellLocation(Cell cell) implements Location {
        public List<Cell> cells() { return List.of(cell); }
    }
    record EdgeLocation(Edge edge) implements Location {
        public List<Cell> cells() { return edge.cells(); }
    }
    record VertexLocation(Vertex vertex) implements Location {
        public List<Cell> cells() { return vertex.cells(); }
    }
    record OutsideDomain() implements Location {
        public List<Cell> cells() { return List.of(); }
    }
    record Empty() implements Location {
        public List<Cell> cells() { return List.of(); }
    }
}
