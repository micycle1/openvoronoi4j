package com.github.micycle1.openvoronoi4j.topology;

import java.util.*;

import org.locationtech.jts.geom.Envelope;

import com.github.micycle1.openvoronoi4j.BuildDiagnostics;
import com.github.micycle1.openvoronoi4j.BuildOptions;
import com.github.micycle1.openvoronoi4j.ConstructionStrategy;
import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.internal.validation.Validator;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.Site;

/**
 * Construction bridge for the diagram facade. Mutable topology never leaves
 * this package.
 * 
 * @hidden
 */
public final class DiagramConstruction {
	private DiagramConstruction() {
	}

	/** @hidden */
	public record Result(List<Edge> edges, List<Vertex> vertices, List<Cell> cells, List<Feature> features, BuildDiagnostics diagnostics) {
	}

	public static Result build(List<Site> sites, Envelope clip, BuildOptions options, List<Edge> source) {
		if (sites.isEmpty()) {
			return new Result(List.of(), List.of(), List.of(), List.of(), new BuildDiagnostics(Optional.empty(), 0, Optional.empty()));
		}
		Frontier frontier;
		Topology graph;
		String reason = null;
		Throwable first = null;
		ConstructionStrategy strategy = options.strategy();
		boolean contract = false, rounded = false;
		Result inaccurate = null;
		// Reference radius for the expansion budget and diagnostic count.
		double radius = clip == null ? Math.max(2, Math.min(256, sites.size() / 4.0)) : 2;
		while (true) {
			try {
				frontier = new Frontier(sites, clip, strategy, radius, source, rounded);
				if (contract) {
					frontier.contractNegligible();
				}
				graph = new Topology(frontier);
				int count = source == null ? graph.finish(options.maxWindowExpansions()) : 0;
				var diagnostics = new BuildDiagnostics(source == null ? Optional.of(strategy) : Optional.empty(), count, Optional.ofNullable(reason));
				var result = new Result(List.copyOf(graph.edges), List.copyOf(graph.vertices), List.copyOf(graph.cells), frontier.features(), diagnostics);
				if (source != null || attached(result.edges, sites)) {
					return result;
				}
				if (rounded) {
					return inaccurate != null ? inaccurate : result;
				}
				// Lines parallel only up to rounding may meet at points too remote to
				// represent, which edges then miss. Treat such lines as parallel.
				inaccurate = result;
				rounded = true;
				contract = true;
			} catch (AssertionError | RuntimeException failure) {
				if (inaccurate != null) {
					return inaccurate;
				}
				if (source == null && !rounded) {
					// Clusters of vertices at rounding level can go unnoticed until
					// linking fails. Contract them from the start. If that fails too,
					// treat lines parallel up to rounding as parallel before giving up.
					rounded = contract;
					contract = true;
					if (first == null) {
						first = failure;
					}
					continue;
				}
				if (source != null || strategy == ConstructionStrategy.EXHAUSTIVE || options.maxFallbackSites() == 0) {
					throw failure;
				}
				if (sites.size() > options.maxFallbackSites()) {
					throw new VoronoiConstructionException("Exhaustive rebuild exceeds fallback budget", first);
				}
				reason = first.toString();
				strategy = ConstructionStrategy.EXHAUSTIVE;
				contract = rounded = false;
			}
		}
	}

	private static boolean attached(List<Edge> edges, List<Site> sites) {
		var extent = new Envelope();
		sites.forEach(s -> extent.expandToInclude(s.bounds()));
		double scale = Math.max(extent.getWidth(), extent.getHeight());
		return edges.stream().allMatch(e -> Validator.attached(e.forward(), scale) && Validator.attached(e.reverse(), scale));
	}
}
