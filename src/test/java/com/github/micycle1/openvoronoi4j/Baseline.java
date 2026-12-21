package com.github.micycle1.openvoronoi4j;

import java.util.*;
import java.util.concurrent.TimeUnit;
import org.openjdk.jmh.annotations.*;
import org.openjdk.jmh.profile.GCProfiler;
import org.openjdk.jmh.runner.*;
import org.openjdk.jmh.runner.options.*;

@State(Scope.Thread)
@BenchmarkMode(Mode.AverageTime)
@OutputTimeUnit(TimeUnit.MILLISECONDS)
public class Baseline {
    @Param({"1000"}) public int size;
    private double[] xy;
    @Setup
    public void setup() {
        xy = new Random(42).doubles(2L * size, -.45, .45).toArray();
    }
    @Benchmark
    public Object points() throws Exception {
        var diagram = Class.forName("org.rogach.jopenvoronoi.VoronoiDiagram");
        var d = diagram.getConstructor().newInstance();
        var add = diagram.getMethod("insertPointSite", double.class, double.class);
        for (int i = 0; i < xy.length; i += 2) add.invoke(d, xy[i], xy[i + 1]);
        return d;
    }
    @Benchmark
    public VoronoiDiagram v2Points() {
        var builder = VoronoiDiagram.builder();
        for (int i = 0; i < xy.length; i += 2) builder.addPoint(xy[i], xy[i + 1]);
        return builder.build();
    }
    @Benchmark
    public VoronoiDiagram v2Mixed() {
        var builder = VoronoiDiagram.builder();
        for (int i = 0; i < xy.length; i += 2) {
            if (i % 4 == 0)
                builder.addPoint(xy[i], xy[i + 1]);
            else
                builder.addSegment(xy[i], xy[i + 1], xy[i] + .0001, xy[i + 1]);
        }
        return builder.clipTo(new org.locationtech.jts.geom.Envelope(-.5, .5, -.5, .5)).build();
    }
    public static void main(String[] args) throws Exception {
        var diagram = Class.forName("org.rogach.jopenvoronoi.VoronoiDiagram");
        var d = diagram.getConstructor().newInstance();
        var add = diagram.getMethod("insertPointSite", double.class, double.class);
        var line = diagram.getMethod("insertLineSite", add.getReturnType(), add.getReturnType());
        var a = add.invoke(d, .4676644843944667, .14559440261470627);
        var b = add.invoke(d, .5299451505909778, .22422772973181948);
        var c = add.invoke(d, .6406656057326543, .3640239162472442);
        var e = add.invoke(d, .20962013060047913, .48303100856119374);
        try {
            line.invoke(d, a, b);
            line.invoke(d, b, c);
            line.invoke(d, e, b);
            System.out.println("Spike check = " + diagram.getMethod("check").invoke(d));
        } catch (java.lang.reflect.InvocationTargetException ex) {
            System.out.println("Spike failure = " + ex.getCause());
        }
        new Runner(new OptionsBuilder()
                           .include(Baseline.class.getName())
                           .warmupIterations(2)
                           .measurementIterations(3)
                           .forks(1)
                           .warmupTime(TimeValue.seconds(1))
                           .measurementTime(TimeValue.seconds(1))
                           .addProfiler(GCProfiler.class)
                           .build())
                .run();
    }
}
