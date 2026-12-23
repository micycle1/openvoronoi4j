package com.github.micycle1.openvoronoi4j.internal.construction;

import static com.github.micycle1.openvoronoi4j.internal.construction.Scalar.*;

import java.util.ArrayList;
import java.util.List;

/**
 * Positive-length spans of a branch. Contacts at a single parameter do not
 * disconnect a span. Null lower and upper bounds denote the two infinities.
 */
final class Domain {
	record Span(Scalar lo, Scalar hi) {
		Span intersect(Span b) {
			Scalar l = lo == null || b.lo != null && b.lo.compareTo(lo) > 0 ? b.lo : lo;
			Scalar h = hi == null || b.hi != null && b.hi.compareTo(hi) < 0 ? b.hi : hi;
			return l != null && h != null && l.compareTo(h) >= 0 ? null : new Span(l, h);
		}
	}

	static final Span ALL = new Span(null, null);
	private final List<Span> spans = new ArrayList<>(2);

	Domain(Span span) {
		spans.add(span);
	}

	List<Span> spans() {
		return spans;
	}

	boolean empty() {
		return spans.isEmpty();
	}

	Span extent() {
		return spans.size() == 1 ? spans.get(0) : new Span(spans.get(0).lo(), spans.get(spans.size() - 1).hi());
	}

	void remove(Span cut) {
		for (int i = spans.size() - 1; i >= 0; i--) {
			Span original = spans.get(i);
			Span middle = original.intersect(cut);
			if (middle == null) continue;
			spans.remove(i);
			if (middle.hi != original.hi && (original.hi == null || middle.hi.compareTo(original.hi) < 0)) {
				spans.add(i, new Span(middle.hi, original.hi));
			}
			if (middle.lo != original.lo && (original.lo == null || middle.lo.compareTo(original.lo) > 0)) {
				spans.add(i, new Span(original.lo, middle.lo));
			}
		}
	}

	void intersect(Span cut) {
		for (int i = spans.size() - 1; i >= 0; i--) {
			Span overlap = spans.get(i).intersect(cut);
			if (overlap == null) spans.remove(i);
			else spans.set(i, overlap);
		}
	}

	record Polynomial(Scalar c, Scalar b, Scalar a) {
		Polynomial sub(Polynomial other) {
			return new Polynomial(c.sub(other.c), b.sub(other.b), a.sub(other.a));
		}

		Polynomial neg() {
			return new Polynomial(c.neg(), b.neg(), a.neg());
		}

		Polynomial squareLinear() {
			return new Polynomial(c.sq(), TWO.mul(c).mul(b), b.sq());
		}
	}

	// Keep the open intervals on which the polynomial is positive. Equality
	// identically on a branch is permitted for non-strict constraints.
	void positive(Polynomial p, boolean strict) {
		positive(p, strict, false);
	}

	// A tangency to the clipping rectangle is a vertex of its perimeter.
	void positive(Polynomial p, boolean strict, boolean splitTangency) {
		if (empty()) return;
		Scalar a = p.a, b = p.b, c = p.c;
		int quadratic = a.sign();
		if (quadratic == 0) {
			int linear = b.sign();
			if (linear == 0) {
				if (c.sign() < (strict ? 1 : 0)) spans.clear();
			} else {
				Scalar t = c.neg().div(b);
				intersect(linear > 0 ? new Span(t, null) : new Span(null, t));
			}
			return;
		}
		Scalar disc = b.sq().sub(TWO.mul(TWO).mul(a).mul(c));
		int sign = disc.sign();
		if (sign <= 0) {
			if (quadratic < 0) spans.clear();
			else if (splitTangency && sign == 0) {
				Scalar t = b.neg().div(TWO.mul(a));
				for (int i = 0; i < spans.size(); i++) {
					Span s = spans.get(i);
					if ((s.lo == null || t.compareTo(s.lo) > 0) && (s.hi == null || t.compareTo(s.hi) < 0)) {
						spans.set(i, new Span(s.lo, t));
						spans.add(i + 1, new Span(t, s.hi));
						break;
					}
				}
			}
			return;
		}
		Scalar root = disc.sqrt();
		boolean negative = b.sign() < 0;
		Scalar q = (negative ? root.sub(b) : root.add(b).neg()).div(TWO);
		Scalar x = q.div(a), y = c.div(q);
		Span between = negative == (quadratic > 0) ? new Span(y, x) : new Span(x, y);
		if (quadratic > 0) remove(between);
		else intersect(between);
	}
}
