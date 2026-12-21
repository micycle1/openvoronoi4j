package com.github.micycle1.openvoronoi4j.internal.query;

import static com.github.micycle1.openvoronoi4j.internal.numeric.Distances.compare;

import java.util.*;

import org.locationtech.jts.geom.Envelope;
import org.locationtech.jts.index.strtree.STRtree;

import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.numeric.Distances;
import com.github.micycle1.openvoronoi4j.query.NearestSite;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.Site;

public final class NearestSiteIndex {
	private final List<Site> sites;
	private final STRtree index;

	public NearestSiteIndex(List<Site> sites, STRtree index) {
		this.sites = sites;
		this.index = index;
	}

	public List<NearestSite> find(Vec p, int k, boolean ties) {
		if (k < 0) {
			throw new IllegalArgumentException("Negative k");
		}
		if (k == 0 || sites.isEmpty()) {
			return List.of();
		}
		var hits = new ArrayList<NearestSite>();
		List<?> candidates = sites;
		if (k < sites.size()) {
			// Any k sites supply an upper bound. Re-query inclusively for all cutoff ties.
			Object[] seed = index.nearestNeighbour(new Envelope(p.coordinate()), p,
					(a, b) -> a.getItem() instanceof Site s ? s.distance(p) : ((Site) b.getItem()).distance(p), k);
			double r = 0;
			for (Object o : seed) {
				r = Math.max(r, ((Site) o).distance(p));
			}
			var window = new Envelope(p.coordinate());
			window.expandBy(r + 32 * Math.ulp(Math.max(r, Math.max(Math.abs(p.x()), Math.abs(p.y())))));
			candidates = index.query(window);
		}
		for (Object item : candidates) {
			Site s = (Site) item;
			hits.add(s instanceof SegmentSite line ? Distances.project(line, p) : new NearestSite(s, s.closest(p), s.distance(p)));
		}
		hits.sort((a, b) -> {
			int c = compare(p, a, b);
			return c != 0 ? c : Integer.compare(a.site().id().index(), b.site().id().index());
		});
		int count = Math.min(k, hits.size());
		if (ties) {
			while (count < hits.size() && compare(p, hits.get(0), hits.get(count)) == 0) {
				count++;
			}
		}
		return List.copyOf(hits.subList(0, count));
	}
}
