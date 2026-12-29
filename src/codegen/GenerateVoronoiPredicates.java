import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import com.github.micycle1.robustpredicates.codegen.CodeGenerator;
import com.github.micycle1.robustpredicates.expr.PredicateSpec;

/** Regenerate with mvn -Pcodegen generate-sources. */
public final class GenerateVoronoiPredicates {
	private static final String PACKAGE = "com.github.micycle1.openvoronoi4j.internal.numeric";
	private static final String NAME = "VoronoiPredicates";
	private static final List<PredicateSpec> SPECS = List.of(
			new PredicateSpec("parallel2d", List.of("ax", "ay", "bx", "by", "cx", "cy", "dx", "dy"),
					"det2(bx - ax, by - ay, dx - cx, dy - cy)", "Zero for parallel directions AB and CD."),
			new PredicateSpec("projection2d", List.of("ax", "ay", "bx", "by", "px", "py"),
					"(px - ax) * (bx - ax) + (py - ay) * (by - ay)", "Sign of AP dot AB."),
			new PredicateSpec("comparePointPoint", List.of("px", "py", "ax", "ay", "bx", "by"),
					"sumSq(px - ax, py - ay) - sumSq(px - bx, py - by)", "Negative if P is closer to A than B."),
			new PredicateSpec("comparePointLine", List.of("px", "py", "ax", "ay", "bx", "by", "cx", "cy"), """
					ux = cx - bx
					uy = cy - by
					h = det2(ux, uy, px - bx, py - by)
					sumSq(px - ax, py - ay) * sumSq(ux, uy) - h * h
					""", "Negative if P is closer to A than line BC."),
			new PredicateSpec("compareLineLine", List.of("px", "py", "ax", "ay", "bx", "by", "cx", "cy", "dx", "dy"), """
					ux = bx - ax
					uy = by - ay
					vx = dx - cx
					vy = dy - cy
					h = det2(ux, uy, px - ax, py - ay)
					k = det2(vx, vy, px - cx, py - cy)
					h * h * sumSq(vx, vy) - k * k * sumSq(ux, uy)
					""", "Negative if P is closer to line AB than line CD."),
			new PredicateSpec("compareCurvature", List.of("ka", "na", "kb", "nb"), """
					ka * sqrt(nb * nb * nb) - kb * sqrt(na * na * na)
					""", "Compare signed curvatures given cross products and positive squared speeds."));

	public static void main(String[] args) throws Exception {
		Path file = Path.of("src/main/java", PACKAGE.replace('.', '/'), NAME + ".java");
		Files.createDirectories(file.getParent());
		Files.writeString(file, CodeGenerator.generateClass(PACKAGE, NAME, SPECS));
	}
}
