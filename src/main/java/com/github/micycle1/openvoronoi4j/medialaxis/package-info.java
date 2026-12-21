/**
 * Analytic medial branches, maximal inscribed disks and polygonal coverage.
 * Build a {@link MedialAxis} from a polygon diagram, then follow
 * {@link MedialBranch#path()} for individual lines and parabolas or
 * {@link MedialRegion#boundaries()} for the areas between them. Use
 * {@link MedialAxis#prune(com.github.micycle1.openvoronoi4j.medialaxis.pruning.PruningStrategy)}
 * with the rules in
 * {@link com.github.micycle1.openvoronoi4j.medialaxis.pruning.Pruning} to
 * simplify the graph and merge adjoining tiles. The graph retains the diagram's
 * vertices and directed edges. Only JTS export approximates the curves with
 * line segments.
 */
package com.github.micycle1.openvoronoi4j.medialaxis;
