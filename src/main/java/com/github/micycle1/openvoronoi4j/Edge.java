package com.github.micycle1.openvoronoi4j;

import java.util.*;

public final class Edge {
    public enum Role { BISECTOR, FEATURE_TRANSITION, GENERATOR, CLIP_BOUNDARY }
    private final Curve curve;
    private final Role role;
    private final HalfEdge forward, reverse;
    Edge(Curve curve, Role role, Vertex a, Vertex b) {
        this.curve = curve;
        this.role = role;
        forward = new HalfEdge(this, a);
        reverse = new HalfEdge(this, b);
    }
    public Curve curve() { return curve; }
    public Role role() { return role; }
    public HalfEdge forward() { return forward; }
    public HalfEdge reverse() { return reverse; }
    public boolean isUnbounded() { return curve.isUnbounded(); }
    public List<Cell> cells() {
        return java.util.stream.Stream.of(forward, reverse).flatMap(h -> h.cell().stream()).toList();
    }
    public Feature firstFeature() { return forward.cell().orElseThrow().feature(); }
    public Optional<Feature> secondFeature() { return reverse.cell().map(Cell::feature); }
    public ClearanceProfile clearance() { return new ClearanceProfile(this); }
    public double clearance(double parameter) {
        return cells().get(0).owners().get(0).distance(curve.at(parameter));
    }
}
