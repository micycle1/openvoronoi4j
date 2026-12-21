[![](https://jitpack.io/v/micycle1/openvoronoi4j.svg)](https://jitpack.io/#micycle1/openvoronoi4j)


# OpenVoronoi4J

OpenVoronoi4J is a Java 17+ library for constructing analytic Voronoi diagrams of **points** and finite **line segments**.

Unlike libraries that flatten every result to line segments, OpenVoronoi4J preserves its supported geometry analytically:

- Point–point bisectors are lines, rays, or finite line segments.
- Point–segment bisectors are parabolic arcs.
- Segment–segment bisectors are linear.
- Segment endpoint and interior regions remain distinct geometric features.
- Unbounded edges are represented as rays or infinite lines, not distant artificial coordinates.

The returned diagram is immutable and exposes cells, edges, half-edges, vertices, analytic curves, clearance information, nearest-site queries, and JTS-compatible coordinates.

## Lineage

OpenVoronoi4J is a fresh implementation _inspired_ by the C++ **OpenVoronoi** project and its Java port, **jOpenVoronoi**.

Its design separates:

```text
Input sites
    ↓
Point, endpoint, and segment-interior features
    ↓
Analytic Voronoi curves and clearance geometry
    ↓
Immutable half-edge topology
```

Internally, construction uses robust predicates, analytical branch tracing, incremental segment patching, and an exhaustive reference strategy for small diagrams.

## Quick start

```java
import com.github.micycle1.openvoronoi4j.*;
import org.locationtech.jts.geom.Coordinate;

var builder = VoronoiDiagram.builder();

builder.addPoint(2, 4);
builder.addPoint(8, 5);

builder.addSegment(
    new Coordinate(0, 0),
    new Coordinate(10, 0)
);

VoronoiDiagram diagram = builder.build();
```

Inspect Voronoi cells and their analytic boundaries:

```java
for (Cell cell : diagram.cells()) {
    System.out.println(cell.feature());

    for (HalfEdge halfEdge : cell.halfEdges()) {
        Edge edge = halfEdge.edge();

        System.out.println(
            edge.role() + ": " + edge.curve()
        );
    }
}
```

OpenVoronoi4J uses [JTS](https://locationtech.github.io/jts/) for coordinate and geometry interoperability. Input `Coordinate` values are copied; mutating a coordinate after insertion does not affect a built diagram.