package com.github.micycle1.openvoronoi4j;

import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.util.*;
import java.util.regex.Pattern;
import java.util.stream.Stream;
import org.junit.jupiter.api.DynamicTest;
import org.junit.jupiter.api.TestFactory;

/**
 * Inputs that once failed, stored as builder calls in src/test/resources/regressions.
 * Each is built bounded and unbounded, validated at FULL and compared after clipping.
 */
class RegressionTest {
    private static final Pattern NUMBER = Pattern.compile("-?[0-9.]+(?:E-?[0-9]+)?");

    static StressTest.Input parse(BufferedReader reader) throws IOException {
        List<double[]> points = new ArrayList<>(), segments = new ArrayList<>();
        for (String line; (line = reader.readLine()) != null;) {
            if (!line.startsWith("b.add")) continue;
            var m = NUMBER.matcher(line.substring(line.indexOf('(')));
            List<Double> v = new ArrayList<>();
            while (m.find()) v.add(Double.parseDouble(m.group()));
            double[] values = v.stream().mapToDouble(Double::doubleValue).toArray();
            (line.startsWith("b.addPoint") ? points : segments).add(values);
        }
        return new StressTest.Input(points, segments);
    }

    @TestFactory
    Stream<DynamicTest> regressions() throws IOException {
        List<String> names;
        try (var index = getClass().getResourceAsStream("/regressions/index.txt")) {
            names = new String(index.readAllBytes(), StandardCharsets.UTF_8).lines().filter(l -> !l.isBlank()).toList();
        }
        return names.stream().map(name -> DynamicTest.dynamicTest(name, () -> {
            StressTest.Input in;
            try (var reader = new BufferedReader(new InputStreamReader(
                         getClass().getResourceAsStream("/regressions/" + name), StandardCharsets.UTF_8))) {
                in = parse(reader);
            }
            var bounded = in.builder().clipTo(StressTest.BOX).build();
            bounded.validate(ValidationLevel.FULL).throwIfInvalid();
            var unbounded = in.builder().build();
            unbounded.validate(ValidationLevel.FULL).throwIfInvalid();
            var clipped = unbounded.clipTo(StressTest.BOX);
            clipped.validate(ValidationLevel.FULL).throwIfInvalid();
            assertEquals(StressTest.shape(bounded), StressTest.shape(clipped));
            var r = new Random(name.hashCode());
            StressTest.check(clipped, StressTest.BOX, r);
        }));
    }
}
