package com.github.micycle1.openvoronoi4j.validation;

import java.util.*;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.site.SiteId;

/**
 * Immutable list of issues detected by a validation pass. An empty list
 * indicates success.
 */
public record ValidationReport(List<Issue> issues) {
	public record Issue(String code, String message, List<SiteId> sites) {
		public Issue {
			sites = List.copyOf(sites);
		}
	}

	public ValidationReport {
		issues = List.copyOf(issues);
	}

	/** True when the selected checks found no issues. */
	public boolean isValid() {
		return issues.isEmpty();
	}

	/**
	 * Throws {@link VoronoiConstructionException} with the first issue if a check
	 * failed.
	 */
	public void throwIfInvalid() {
		if (!isValid()) {
			throw new VoronoiConstructionException(issues.size() + " validation issues. First: " + issues.get(0));
		}
	}
}
