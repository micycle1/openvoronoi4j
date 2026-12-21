package com.github.micycle1.openvoronoi4j;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Vectors.*;

import java.util.*;
import org.locationtech.jts.geom.Coordinate;

public final class Vertex {
	private final Vec point;
	private final List<HalfEdge> outgoing = new ArrayList<>();

	Vertex(Vec point) {
		this.point = point;
	}

	void add(HalfEdge edge) {
		outgoing.add(edge);
	}

	public Vec point() {
		return point;
	}

	public List<Feature> incidentFeatures() {
		return cells().stream().map(Cell::feature).distinct().toList();
	}

	public double clearance() {
		return cells().get(0).owners().get(0).distance(point);
	}

	public Coordinate position() {
		return point.coordinate();
	}

	void remove(HalfEdge edge) {
		outgoing.remove(edge);
	}

	boolean isolated() {
		return outgoing.isEmpty();
	}

	void sort() {
		outgoing.sort(Comparator.comparingDouble(h -> {
			Curve c = h.edge().curve();
			Vec d = h == h.edge().forward() ? c.tangent(c.min()) : mul(c.tangent(c.max()), -1);
			return Math.atan2(d.y(), d.x());
		}));
	}

	int degree() {
		return outgoing.size();
	}

	HalfEdge outgoing(int index) {
		return outgoing.get(index);
	}

	public List<HalfEdge> outgoing() {
		return List.copyOf(outgoing);
	}

	public List<Cell> cells() {
		return outgoing.stream().flatMap(e -> e.cell().stream()).distinct().toList();
	}
}
