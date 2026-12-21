package com.github.micycle1.openvoronoi4j.medialaxis.pruning;

import java.util.List;

/**
 * Terminal branch pruning rules. Every threshold is strict. A candidate exactly
 * at the threshold survives. Zero disables that rule.
 *
 * <p>
 * Start with {@link #erosionThickness(double)} when you know the scale of
 * boundary noise in drawing units. Use
 * {@link #relativeErosionThickness(double)} to apply the same rule to
 * differently sized copies of a shape.
 *
 * <pre>{@code
 * var fine = axis.prune(Pruning.erosionThickness(0.1));
 * var shortAndShallow = axis.prune(Pruning.allOf(Pruning.relativeLength(1.5), Pruning.contactAngle(Math.toRadians(45))));
 * }</pre>
 */
public final class Pruning {
	private Pruning() {
	}

	/**
	 * Removes paths whose accumulated erosion is below the given distance. A tip at
	 * radius zero connected by length 10.05 to a disk of radius 10 contributes only
	 * 0.05. Further removals carry forward the largest contribution from any child,
	 * so splitting a path cannot hide its length.
	 */
	public static PruningStrategy erosionThickness(double distance) {
		check(distance);
		return m -> m.erosionThickness() < distance;
	}

	/**
	 * Removes paths whose accumulated erosion divided by attachment radius is below
	 * the ratio.
	 */
	public static PruningStrategy relativeErosionThickness(double ratio) {
		check(ratio);
		return m -> m.relativeErosionThickness() < ratio;
	}

	/**
	 * Removes paths shorter than the given distance in input units. In hierarchical
	 * mode the longest removed continuation counts towards the length. Use a custom
	 * predicate on {@link BranchMetrics#length()} for local length alone.
	 */
	public static PruningStrategy length(double distance) {
		check(distance);
		return m -> m.accumulatedLength() < distance;
	}

	/**
	 * Removes paths whose accumulated length divided by their maximum radius is
	 * below the ratio.
	 */
	public static PruningStrategy relativeLength(double ratio) {
		check(ratio);
		return m -> m.relativeLength() < ratio;
	}

	/**
	 * Removes a path only when the opening angle between its two boundary contacts
	 * stays below the threshold along every piece. A rectangular corner gives pi/2
	 * and opposing parallel walls give pi. Extra contacts belonging to other
	 * branches at a junction are excluded.
	 *
	 * @param radians threshold in [0, pi], for example {@code Math.toRadians(30)}
	 */
	public static PruningStrategy contactAngle(double radians) {
		check(radians);
		if (radians > Math.PI) {
			throw new IllegalArgumentException("Contact angle exceeds pi radians");
		}
		return m -> m.maximumContactAngle() < radians;
	}

	/**
	 * Removes a path when every supplied rule agrees. Requires at least one rule.
	 */
	public static PruningStrategy allOf(PruningStrategy... rules) {
		var strategies = checkedRules(rules);
		return m -> strategies.stream().allMatch(s -> s.shouldPrune(m));
	}

	/**
	 * Removes a path when at least one supplied rule agrees. Requires at least one
	 * rule.
	 */
	public static PruningStrategy anyOf(PruningStrategy... rules) {
		var strategies = checkedRules(rules);
		return m -> strategies.stream().anyMatch(s -> s.shouldPrune(m));
	}

	private static List<PruningStrategy> checkedRules(PruningStrategy[] rules) {
		if (rules.length == 0) {
			throw new IllegalArgumentException("Expected at least one pruning rule");
		}
		return List.of(rules);
	}

	private static void check(double value) {
		if (!Double.isFinite(value) || value < 0) {
			throw new IllegalArgumentException("Expected a finite nonnegative threshold");
		}
	}
}
