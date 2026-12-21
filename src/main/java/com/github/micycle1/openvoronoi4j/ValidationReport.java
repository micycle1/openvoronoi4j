package com.github.micycle1.openvoronoi4j;

import java.util.*;

/** Immutable list of issues detected by a validation pass. An empty list indicates success. */
public record ValidationReport(List<Issue> issues) {
	public record Issue(String code, String message, List<SiteId> sites) {
		public Issue {
			sites = List.copyOf(sites);
		}
	}

	public ValidationReport {
		issues = List.copyOf(issues);
	}

	public boolean isValid() {
		return issues.isEmpty();
	}

	public void throwIfInvalid() {
		if (!isValid()) {
			throw new VoronoiConstructionException(issues.size() + " validation issues. First: " + issues.get(0));
		}
	}
}
