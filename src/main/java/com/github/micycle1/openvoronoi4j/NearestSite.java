package com.github.micycle1.openvoronoi4j;

import org.locationtech.jts.geom.Coordinate;

public record NearestSite(Site site, Vec contact, double distance) {
    public Coordinate closestPoint() { return contact.coordinate(); }
}
