package com.github.micycle1.openvoronoi4j;

import java.util.*;

public final class Cell {
    public enum Side { LEFT, RIGHT, POINT }
    private final CellId id;
    private final Feature feature;
    private final Side side;
    private final List<HalfEdge> edges;
    Cell(int index, Feature feature, Side side, List<HalfEdge> edges) {
        this.id = new CellId(index);
        this.feature = feature;
        this.side = side;
        this.edges = List.copyOf(edges);
    }
    public CellId id() { return id; }
    public Feature feature() { return feature; }
    public Side side() { return side; }
    public List<Site> owners() { return feature.owners(); }
    public List<HalfEdge> halfEdges() { return edges; }
    public List<Cell> neighbors() {
        return edges.stream().flatMap(e -> e.twin().cell().stream()).distinct().toList();
    }
    public boolean isUnbounded() {
        return edges.isEmpty() || edges.stream().anyMatch(h -> h.edge().isUnbounded());
    }
}
