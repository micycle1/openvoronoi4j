package com.github.micycle1.openvoronoi4j.internal.construction;

import static com.github.micycle1.openvoronoi4j.internal.construction.Scalar.*;
import static org.junit.jupiter.api.Assertions.*;

import java.math.BigDecimal;
import java.util.Random;
import org.junit.jupiter.api.Test;

import com.github.micycle1.openvoronoi4j.internal.construction.Domain.Polynomial;

class DomainTest {
	@Test
	void outputRecoversSmallDifferencesAfterDivisionAndSquareRoot() {
		var mc = new java.math.MathContext(90);
		for (double x : new double[] { 1.01, 1.5, 2, Math.PI, 123.456 }) {
			double nearby = Math.sqrt(x) / 3 + 0x1p-24;
			Scalar value = of(x).sqrt().div(of(3)).sub(of(nearby)).mul(of(x));
			BigDecimal reference = new BigDecimal(x).sqrt(mc).divide(BigDecimal.valueOf(3), mc)
					.subtract(new BigDecimal(nearby)).multiply(new BigDecimal(x));
			assertEquals(reference.doubleValue(), value.rounded(), Math.ulp(reference.doubleValue()));
		}
	}

	@Test
	void narrowIntervalWithIdenticalRoundedEndpoints() {
		// -(x-1)^2 + 2^-120 is positive strictly between 1 ± 2^-60.
		var d = new Domain(Domain.ALL);
		d.positive(new Polynomial(of(0x1p-120).sub(ONE), TWO, ONE.neg()), true);
		assertEquals(1, d.spans().size());
		var s = d.spans().get(0);
		assertEquals(s.lo().rounded(), s.hi().rounded());
		assertTrue(s.lo().compareTo(s.hi()) < 0);
		assertEquals(0, s.hi().sub(s.lo()).compareTo(of(0x1p-59)));
	}

	@Test
	void constantLinearAndTangent() {
		var d = new Domain(Domain.ALL);
		d.positive(new Polynomial(ZERO, ZERO, ZERO), false);
		d.positive(new Polynomial(ONE, ONE, ZERO), true);
		d.positive(new Polynomial(ZERO, ZERO, ONE), true, true);
		assertEquals(2, d.spans().size());
		assertEquals(-1, d.spans().get(0).lo().rounded());
		assertSame(d.spans().get(0).hi(), d.spans().get(1).lo());
		d.positive(new Polynomial(ZERO, ZERO, ZERO), true);
		assertTrue(d.empty());
	}

	@Test
	void dependentRadicalsAndTinyPerturbations() {
		Scalar sum = TWO.sqrt().add(of(3).sqrt());
		Scalar same = of(5).add(TWO.mul(of(6).sqrt())).sqrt();
		assertEquals(0, sum.compareTo(same));
		assertTrue(sum.add(of(0x1p-500)).compareTo(same) > 0);
		assertTrue(sum.sub(of(0x1p-500)).compareTo(same) < 0);
		assertEquals(0, of(8).sqrt().div(TWO).compareTo(TWO.sqrt()));
	}

	@Test
	void filteredDifferencesAgreeWithAnIndependentExactProduct() {
		var random = new Random(12345);
		for (int i = 0; i < 1000; i++) {
			double x = Math.scalb(1 + random.nextDouble(), random.nextInt(1601) - 800);
			double y = Math.scalb(1 + random.nextDouble(), random.nextInt(1601) - 800);
			double z = Math.nextUp(y);
			BigDecimal expected = new BigDecimal(x).multiply(new BigDecimal(y)).subtract(new BigDecimal(x).multiply(new BigDecimal(z)));
			assertEquals(expected.signum(), of(x).mul(of(y)).sub(of(x).mul(of(z))).sign());
		}
	}
}
