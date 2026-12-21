package com.github.micycle1.openvoronoi4j;

import java.util.List;

public sealed interface Feature permits Feature.Point, Feature.Segment {
    List<Site> owners();
    record Point(Vec position, List<Site> owners) implements Feature {
        public Point { owners = List.copyOf(owners); }
    }
    record Segment(SegmentSite site) implements Feature {
        public List<Site> owners() { return List.of(site); }
    }
}
