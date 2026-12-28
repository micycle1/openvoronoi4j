package com.github.micycle1.openvoronoi4j.topology;

import java.util.*;

import org.locationtech.jts.geom.Envelope;

import com.github.micycle1.openvoronoi4j.BuildDiagnostics;
import com.github.micycle1.openvoronoi4j.BuildOptions;
import com.github.micycle1.openvoronoi4j.ConstructionStrategy;
import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier;
import com.github.micycle1.openvoronoi4j.internal.discovery.DiscoveryFailure;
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
		ConstructionStrategy strategy = options.strategy();
		String reason = null;
		double radius = clip == null ? Math.max(2, Math.min(256, sites.size() / 4.0)) : 2;
		while (true) {
			try {
				var frontier = new Frontier(sites, clip, strategy, radius, source);
				var graph = new Topology(frontier);
				int count = source == null ? graph.finish(options.maxWindowExpansions()) : 0;
				requireAttached(graph.edges, sites);
				graph.release();
				var diagnostics = new BuildDiagnostics(source == null ? Optional.of(strategy) : Optional.empty(), count, Optional.ofNullable(reason));
				return new Result(List.copyOf(graph.edges), List.copyOf(graph.vertices), List.copyOf(graph.cells), frontier.features(), diagnostics);
			} catch (DiscoveryFailure failure) {
				if (source != null) {
					// Published vertices are rounded, so one can miss a side of the
					// rectangle that it should lie on. Construction clips exact events.
					source = null;
					continue;
				}
				if (strategy == ConstructionStrategy.EXHAUSTIVE || options.maxFallbackSites() == 0) {
					throw failure;
				}
				if (sites.size() > options.maxFallbackSites()) {
					throw new VoronoiConstructionException("Exhaustive rebuild exceeds fallback budget", failure);
				}
				reason = failure.toString();
				strategy = ConstructionStrategy.EXHAUSTIVE;
			}
		}
	}

	private static void requireAttached(Collection<Edge> edges, List<Site> sites) {
		var extent = new Envelope();
		sites.forEach(s -> extent.expandToInclude(s.bounds()));
		double scale = Math.max(extent.getWidth(), extent.getHeight());
		for (Edge e : edges) {
			if (!(e.curve().max() > e.curve().min()) || !Validator.attached(e.forward(), scale) || !Validator.attached(e.reverse(), scale)) {
				throw new VoronoiConstructionException("Unrepresentable " + e.role() + " between " + e.firstFeature() + " and "
						+ e.secondFeature() + " on " + e.curve());
			}
		}
	}
}
