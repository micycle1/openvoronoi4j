package com.github.micycle1.openvoronoi4j;

import java.util.*;

public final class HalfEdge {
    private final Edge edge;
    private final Vertex source;
    private HalfEdge next, previous;
    private Cell cell;
    HalfEdge(Edge edge, Vertex source) {
        this.edge = edge;
        this.source = source;
        if (source != null) source.add(this);
    }
    void link(HalfEdge successor) {
        if (next != null || successor.previous != null)
            throw new VoronoiConstructionException("Duplicate successor");
        next = successor;
        successor.previous = this;
    }
    void unlinkNext() {
        if (next != null) next.previous = null;
        next = null;
    }
    void assign(Cell owner) { cell = owner; }
    public Edge edge() { return edge; }
    public Optional<Vertex> source() { return Optional.ofNullable(source); }
    public Optional<Vertex> target() { return twin().source(); }
    public Optional<Cell> cell() { return Optional.ofNullable(cell); }
    public Optional<HalfEdge> next() { return Optional.ofNullable(next); }
    public Optional<HalfEdge> previous() { return Optional.ofNullable(previous); }
    public HalfEdge twin() { return edge.forward() == this ? edge.reverse() : edge.forward(); }
}
