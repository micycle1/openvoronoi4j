package com.github.micycle1.openvoronoi4j.topology;

import java.util.*;

import org.locationtech.jts.geom.Envelope;

import com.github.micycle1.openvoronoi4j.BuildDiagnostics;
import com.github.micycle1.openvoronoi4j.BuildOptions;
import com.github.micycle1.openvoronoi4j.ConstructionStrategy;
import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.Site;

/**
 * Construction bridge for the diagram facade. Mutable topology never leaves this package.
 * @hidden
 */
public final class DiagramConstruction {
	private DiagramConstruction() {
	}

	/** @hidden */
	public record Result(List<Edge> edges, List<Vertex> vertices, List<Cell> cells,
			List<Feature> features, BuildDiagnostics diagnostics) {
	}

	public static Result build(List<Site> sites, Envelope clip, BuildOptions options, List<Edge> source) {
		if (sites.isEmpty()) {
			return new Result(List.of(), List.of(), List.of(), List.of(),
					new BuildDiagnostics(Optional.empty(), 0, Optional.empty()));
		}
		Frontier frontier;
		Topology graph;
		String reason = null;
		ConstructionStrategy strategy = options.strategy();
		int count;
		// Reference radius for the expansion budget and diagnostic count.
		double radius = clip == null ? Math.max(2, Math.min(256, sites.size() / 4.0)) : 2;
		while (true) {
			try {
				frontier = new Frontier(sites, clip, strategy, radius, source);
				graph = new Topology(frontier);
				count = source == null ? graph.finish(options.maxWindowExpansions()) : 0;
				break;
			} catch (AssertionError | RuntimeException failure) {
				if (source != null || strategy == ConstructionStrategy.EXHAUSTIVE || options.maxFallbackSites() == 0) {
					throw failure;
				}
				if (sites.size() > options.maxFallbackSites()) {
					throw new VoronoiConstructionException("Exhaustive rebuild exceeds fallback budget", failure);
				}
				reason = failure.toString();
				strategy = ConstructionStrategy.EXHAUSTIVE;
			}
		}
		var diagnostics = new BuildDiagnostics(source == null ? Optional.of(strategy) : Optional.empty(),
				count, Optional.ofNullable(reason));
		return new Result(List.copyOf(graph.edges), List.copyOf(graph.vertices), List.copyOf(graph.cells),
				frontier.features(), diagnostics);
	}
}
