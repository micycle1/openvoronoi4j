[![](https://jitpack.io/v/micycle1/openvoronoi4j.svg)](https://jitpack.io/#micycle1/openvoronoi4j)


# OpenVoronoi4J

OpenVoronoi4J is a Java 17+ library for constructing analytic Voronoi diagrams of **points** and finite **line segments**.

Edges are kept as exact curve types rather than flattened to line segments: a point and a segment are separated by a true parabolic arc, and unbounded edges are real rays or lines.

Diagrams are immutable. You can walk their cells and edges, query nearest sites and clearances, and export to JTS geometries.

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

To build a diagram, OpenVoronoi4J first computes the Voronoi diagram of all points and segment endpoints (via a Delaunay triangulation), then inserts the segments one at a time, recomputing only the part of the diagram each one affects. Where double precision isn't enough to decide a geometric test reliably, it switches to higher-precision arithmetic. If construction fails on a small input, it retries with a slower brute-force method.

## Quick start

```java
import com.github.micycle1.openvoronoi4j.VoronoiDiagram;
import com.github.micycle1.openvoronoi4j.topology.*;
import com.github.micycle1.openvoronoi4j.query.NearestSite;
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

Find the input nearest to a position:

```java
NearestSite nearest = diagram.nearestSite(5, 3);
System.out.println(nearest.site().id() + " at " + nearest.distance());
```

Segments may share endpoints but must not cross or overlap; split them at intersections first.

OpenVoronoi4J uses [JTS](https://locationtech.github.io/jts/) for coordinate and geometry interoperability. Input `Coordinate` values are copied; mutating a coordinate after insertion does not affect a built diagram.

## Polygons and medial axes

`PolygonDiagram` accepts a JTS `Polygon` or `MultiPolygon`, including holes, and gives access to its medial axis:

```java
Geometry polygon = new WKTReader().read("POLYGON ((0 0, 10 0, 10 4, 0 4, 0 0))");
PolygonDiagram domain = PolygonDiagram.of(polygon);

MedialAxis axis = domain.medialAxis();
MedialAxis pruned = axis.prune(Pruning.erosionThickness(1)); // drop insignificant branches

// Curves are only sampled on export, here to within 0.01 units
MultiLineString lines = pruned.toGeometry(polygon.getFactory(), 0.01);
```

## Pocketing

Generate spiral tool paths for clearing out a polygon (pocket machining).

`SpiralToolPath` produces one continuous outward spiral per polygon (without holes):

```java
SpiralToolPath spiral = SpiralToolPath.of(domain, 0.5); // step-over

var options = SpiralToolPath.Options.of(0.5).withSmoothing(1);
MultiLineString smooth = SpiralToolPath.of(domain, options).toGeometry(polygon.getFactory());
```

`MedialAxisPocket` walks a sequence of maximal inscribed disks, and supports holes:

```java
for (var component : MedialAxisPocket.of(axis, 0.5).components()) {
    for (var step : component.steps()) {
        System.out.println(step.to().center() + " r=" + step.to().radius());
    }
}
```
