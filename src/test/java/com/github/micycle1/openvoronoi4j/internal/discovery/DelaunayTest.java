package com.github.micycle1.openvoronoi4j.internal.discovery;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class DelaunayTest {
	@Test
	void subnormalIncircleTerms() {
		double s = 0x1.4p-269;
		assertEquals(0, Delaunay.incircle(s, 0, s, s, 0, s, 0, 0));
	}
}
