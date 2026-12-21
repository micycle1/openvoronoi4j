package com.github.micycle1.openvoronoi4j;

/** Selects the source of candidate pairs for analytic reconstruction. */
public enum CandidateStrategy {
    /** Delaunay for points, native insertion for mixed inputs. Allows budgeted exhaustive recovery. */
    AUTO,
    /** Point Delaunay seed, in-place analytic segment insertion and optional final clipping. No fallback. */
    NATIVE,
    /** Point sites only. */
    DELAUNAY,
    /** Conservative subdivision for points and segments. */
    SPATIAL,
    /** All pairs and all competitors. Intended for small reference builds. */
    EXHAUSTIVE
}
