[![](https://jitpack.io/v/micycle1/openvoronoi4j.svg)](https://jitpack.io/#micycle1/openvoronoi4j)


# OpenVoronoi4J

OpenVoronoi4J is a Java 17+ library for constructing analytic Voronoi diagrams of **points** and finite **line segments**.

Edges are kept as exact curve types rather than flattened to line segments: a point and a segment are separated by a true parabolic arc, and unbounded edges are real rays or lines.

Diagrams are immutable. You can walk their cells and edges, query nearest sites and clearances, and export to JTS geometries.

## Experimental predicate generation

This branch uses the local `0.1.0-SNAPSHOT` of
[robust-predicates](https://github.com/micycle1/robust-predicates) on
`experiment/voronoi-predicates`. With the two checkouts side by side and
JDK 21, run these commands from openvoronoi4j.

```sh
mvn -f ../robust-predicates/pom.xml install
mvn -Pcodegen generate-sources
mvn test
```

Edit [GenerateVoronoiPredicates.java](src/codegen/GenerateVoronoiPredicates.java)
to change the six custom predicates. The generated Java is checked in.
Ordinary builds need only the installed runtime module. Generation also uses
the framework module. Orientation and incircle come from the runtime directly.

The expansion path accepts zero and magnitudes from 2^-96 through 2^96.
Other inputs use the existing staged arithmetic. Curvature comparisons use
the generated radical predicate only for exact cross products and squared
speeds. Rounded intermediates retain their construction expressions in `Scalar`.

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

OpenVoronoi4J first constructs the Delaunay dual of the points and segment endpoints. It then inserts each segment by updating the part of the diagram it affects. If incremental discovery misses a necessary contact, small inputs can fall back to all-pairs discovery.

### Numerical behaviour

The solver uses the supplied double coordinates. An almost-parallel pair can have a distant finite vertex, even if the original shape was a grid before rotation. Branches are restricted by polynomial inequalities. When the order of two roots is uncertain, the solver re-evaluates their defining expressions with binary interval arithmetic and, if necessary, exact signs of expressions containing square roots. Both discovery strategies use the same geometric tests.

Coordinates and curve parameters in the published diagram are still doubles. Distinct vertices can round to the same position. Traverse the half-edges to determine incidence. A very short parabolic arc may use a local parameter origin, in which case the vertex parameter is `-parabola.shift()`. The five-argument constructor still uses a shift of zero. Use `curve.at(t)` and `curve.tangent(t)` to evaluate either representation.

Construction checks that finite curve endpoints reach their vertices even with optional validation disabled. A diagram outside the representable range can raise `VoronoiConstructionException`. Full validation additionally checks incidence and distances against the input sites.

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

Export the cells as polygons. Outer exterior cells extend to infinity, so clip the domain first (this returns a new domain):

```java
Envelope view = polygon.getEnvelopeInternal();
view.expandBy(10);

PolygonDiagram clipped = domain.clipTo(view);
List<Polygon> all = clipped.toCoverage(polygon.getFactory(), 0.01);
List<Polygon> inside = clipped.interiorCoverage(polygon.getFactory(), 0.01); // needs no clip
List<Polygon> outside = clipped.exteriorCoverage(polygon.getFactory(), 0.01);
```

Corners have cells of their own. `segmentCoverage` instead gives one region per input segment, halving each corner cell along its bisector. Intersect the regions with a buffer to divide a wide stroke between the segments:

```java
Geometry stroke = polygon.buffer(1).difference(polygon.buffer(-1));

clipped.segmentCoverage(polygon.getFactory(), 0.01).forEach((segment, region) ->
    System.out.println(segment.segmentIndex() + ": " + region.intersection(stroke)));
```

For lines, `VoronoiDiagram` gives the medial axis of the space around them. Add a frame to enclose that space:

```java
Envelope frame = network.getEnvelopeInternal();
frame.expandBy(10);

MedialAxis around = VoronoiDiagram.builder()
        .addGeometry(network)
        .addGeometry(network.getFactory().toGeometry(frame))
        .build()
        .medialAxis()
        .prune(Pruning.erosionThickness(1));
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
