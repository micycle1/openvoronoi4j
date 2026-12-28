package com.github.micycle1.openvoronoi4j.internal.construction;

import java.math.BigInteger;
import java.util.IdentityHashMap;
import java.util.concurrent.atomic.LongAdder;

/**
 * A construction expression. The double and its absolute error bound are
 * normally sufficient to decide order. Keep the operations, including the
 * original coordinate subtractions, so a difficult comparison can be replayed.
 */
final class Scalar implements Comparable<Scalar> {
	static final LongAdder FILTERED = new LongAdder();
	static final LongAdder EXACT = new LongAdder();

	static final Scalar ZERO = new Scalar(0), ONE = new Scalar(1), TWO = new Scalar(2);
	final double value;
	private final double error;
	private final char op;
	private final Scalar a, b;
	private Bounds bounds;
	private Correction correction;

	private Scalar(double value) {
		this(value, 0, 'd', null, null);
	}

	private Scalar(double value, double error, char op, Scalar a, Scalar b) {
		this.value = value;
		this.error = error;
		this.op = op;
		this.a = a;
		this.b = b;
	}

	static Scalar of(double d) {
		return d == 0 ? ZERO : d == 1 ? ONE : new Scalar(d);
	}

	// Outward allowance for the absolute-error arithmetic itself, including
	// underflow in intermediate products. An infinite bound forces replay.
	private static double bound(double x, double e) {
		return (e + Math.max(4 * Double.MIN_VALUE, Math.ulp(x))) * (1 + 0x1p-48);
	}

	// TwoSum and the fused product residual can prove that the rounded
	// result is the exact dyadic input to the next operation. Drop the
	// expression below such nodes, including exact cancellations.
	private static boolean exactSum(double x, double y, double sum) {
		double z = sum - x;
		return (x - (sum - z)) + (y - z) == 0;
	}

	private static boolean exactProduct(double x, double y, double product) {
		// Above this exponent the least bit of the exact product cannot
		// underflow in the fused subtraction.
		return Math.abs(product) >= 0x1p-968 && Math.fma(x, y, -product) == 0;
	}

	Scalar add(Scalar s) {
		if (this == ZERO) return s;
		if (s == ZERO) return this;
		double v = value + s.value;
		if (error == 0 && s.error == 0 && exactSum(value, s.value, v)) return of(v);
		return new Scalar(v, bound(v, error + s.error), '+', this, s);
	}

	Scalar sub(Scalar s) {
		if (this == s || op == 'd' && s.op == 'd' && value == s.value) return ZERO;
		if (s == ZERO) return this;
		double v = value - s.value;
		if (error == 0 && s.error == 0 && exactSum(value, -s.value, v)) return of(v);
		return new Scalar(v, bound(v, error + s.error), '-', this, s);
	}

	Scalar neg() {
		return ZERO.sub(this);
	}

	Scalar mul(Scalar s) {
		if (this == ZERO || s == ZERO) return ZERO;
		if (this == ONE) return s;
		if (s == ONE) return this;
		double v = value * s.value;
		if (error == 0 && s.error == 0 && exactProduct(value, s.value, v)) return of(v);
		return new Scalar(v, bound(v, error * (Math.abs(s.value) + s.error) + Math.abs(value) * s.error), '*', this, s);
	}

	Scalar sq() {
		return op == 'r' ? a : mul(this);
	}

	Scalar div(Scalar s) {
		if (s == ZERO) throw new ArithmeticException("Zero denominator");
		if (this == ZERO || s == ONE) return this;
		if (s == this) return ONE;
		double v = value / s.value;
		if (error == 0 && s.error == 0 && exactProduct(v, s.value, value)) return of(v);
		double lower = Math.nextDown(Math.abs(s.value) - s.error);
		double e = lower > 0 ? bound(v, (error + (Math.abs(v) + Math.ulp(v)) * s.error + 4 * Double.MIN_VALUE) / lower)
				: Double.POSITIVE_INFINITY;
		return new Scalar(v, e, '/', this, s);
	}

	Scalar sqrt() {
		if (this == ZERO || this == ONE) return this;
		double v = Math.sqrt(Math.max(0, value));
		if (error == 0 && exactProduct(v, v, value)) return of(v);
		return new Scalar(v, bound(v, v > 0 ? error / v : Math.sqrt(error)), 'r', this, null);
	}

	/** Bound on the absolute difference between value and the exact result. */
	double error() {
		return error;
	}

	int sign() {
		if (error == 0) return value == 0 ? 0 : value > 0 ? 1 : -1;
		if (Math.abs(value) > error) return value > 0 ? 1 : -1;
		FILTERED.increment();
		Bounds range = bounds();
		if (range != null) {
			if (range.lo.signum() > 0) return 1;
			if (range.hi.signum() < 0) return -1;
			if (range.lo.equals(range.hi)) return 0;
		}
		EXACT.increment();
		return new Radicals().sign(this);
	}

	@Override
	public int compareTo(Scalar other) {
		if (this == other) return 0;
		double d = value - other.value;
		if (Math.abs(d) > 2 * (error + other.error)) return d > 0 ? 1 : -1;
		if (op == 'd' && other.op == 'd') return value == other.value ? 0 : Double.compare(value, other.value);
		if (op == '/' && other.op == '/' && b == other.b) return a.compareTo(other.a) * b.sign();
		FILTERED.increment();
		Bounds left = bounds(), right = other.bounds();
		if (left != null && right != null) {
			if (left.lo.compareTo(right.hi) > 0) return 1;
			if (left.hi.compareTo(right.lo) < 0) return -1;
			if (left.lo.equals(left.hi) && left.lo.equals(right.lo) && right.lo.equals(right.hi)) return 0;
		}
		EXACT.increment();
		return new Radicals().sign(sub(other));
	}

	static int crossSign(Scalar ax, Scalar ay, Scalar bx, Scalar by) {
		double left = ax.value * by.value;
		double right = ay.value * bx.value;
		double l = bound(left, ax.error * (Math.abs(by.value) + by.error) + Math.abs(ax.value) * by.error);
		double r = bound(right, ay.error * (Math.abs(bx.value) + bx.error) + Math.abs(ay.value) * bx.error);
		double diff = left - right;
		if (Math.abs(diff) > 2 * (l + r)) return diff > 0 ? 1 : -1;
		return ax.mul(by).compareTo(ay.mul(bx));
	}

	// Rounding coordinates is separate from deciding topology.
	double rounded() {
		if (error <= 32 * Math.ulp(value) && Double.isFinite(value)) return value;
		if (bounds == null && Double.isFinite(error)) {
			Correction c = correction();
			double corrected = value + c.delta;
			if (Double.isFinite(corrected) && c.error < Math.ulp(corrected)) return corrected;
		}
		Bounds range = bounds();
		if (range != null) {
			double l = Math.scalb(range.lo.doubleValue(), -Bounds.BITS);
			double h = Math.scalb(range.hi.doubleValue(), -Bounds.BITS);
			if (Double.isFinite(l) && (l == h || Math.nextUp(l) == h)) return l;
		}
		// If the fixed grid could not resolve the value, use ordered
		// double bit patterns. This also covers subnormal results and
		// intervals produced by cancellation beyond the grid precision.
		int polarity = sign();
		if (polarity == 0) return 0;
		Scalar positive = polarity < 0 ? neg() : this;
		long low = 0, high = Double.doubleToLongBits(Double.MAX_VALUE);
		while (low + 1 < high) {
			long mid = (low + high) >>> 1;
			int cmp = positive.compareTo(of(Double.longBitsToDouble(mid)));
			if (cmp == 0) return polarity * Double.longBitsToDouble(mid);
			if (cmp < 0) high = mid;
			else low = mid;
		}
		double l = Double.longBitsToDouble(low), h = Double.longBitsToDouble(high);
		if (h == Double.MAX_VALUE && positive.compareTo(of(h)) > 0) {
			throw new com.github.micycle1.openvoronoi4j.VoronoiConstructionException("Finite construction exceeds double range");
		}
		int half = positive.mul(TWO).compareTo(of(l).add(of(h)));
		return polarity * (half < 0 || half == 0 && (low & 1) == 0 ? l : h);
	}

	// Recover low bits for output coordinates without replaying every
	// ordinary circumcentre and parameter on the BigInteger grid. Delta
	// estimates the exact value minus value. Propagate its absolute error,
	// allowing for rounding in the residual calculation as well. This
	// shortcut is never used to decide a sign or compare two parameters.
	private record Correction(double delta, double error) {
		static final Correction EXACT = new Correction(0, 0);
	}

	private Correction correction() {
		if (error == 0) return Correction.EXACT;
		if (correction != null) return correction;
		Correction x = a.correction(), y = b == null ? Correction.EXACT : b.correction();
		double u = a.value, v = b == null ? 0 : b.value;
		double residual, delta, magnitude, uncertainty;
		if (op == '+' || op == '-') {
			double z = value - u;
			residual = (u - (value - z)) + ((op == '+' ? v : -v) - z);
			delta = residual + (op == '+' ? x.delta + y.delta : x.delta - y.delta);
			magnitude = Math.abs(residual) + Math.abs(x.delta) + Math.abs(y.delta);
			uncertainty = x.error + y.error;
		} else if (op == '*') {
			residual = Math.fma(u, v, -value);
			delta = residual + (u * y.delta + v * x.delta);
			magnitude = Math.abs(residual) + Math.abs(u * y.delta) + Math.abs(v * x.delta);
			uncertainty = Math.abs(u) * y.error + Math.abs(v) * x.error + a.error * b.error;
		} else if (op == '/') {
			// (v + dv) * delta = u - value*v + du - value*dv.
			// Bound the omitted dv*delta with the first-pass errors.
			residual = Math.fma(-value, v, u);
			delta = (residual + (x.delta - value * y.delta)) / v;
			magnitude = Math.abs(residual) + Math.abs(x.delta) + Math.abs(value * y.delta);
			uncertainty = x.error + Math.abs(value) * y.error + error * b.error;
			return correction = new Correction(delta, residualError(magnitude, uncertainty) / Math.abs(v) + 4 * Double.MIN_VALUE);
		} else {
			// 2*value*delta = u - value² + du - delta².
			residual = Math.fma(-value, value, u);
			delta = (residual + x.delta) / (2 * value);
			magnitude = Math.abs(residual) + Math.abs(x.delta);
			uncertainty = x.error + error * error;
			return correction = new Correction(delta, residualError(magnitude, uncertainty) / (2 * value) + 4 * Double.MIN_VALUE);
		}
		return correction = new Correction(delta, residualError(magnitude, uncertainty));
	}

	private static double residualError(double magnitude, double uncertainty) {
		return (uncertainty + magnitude * 0x1p-48 + 16 * Double.MIN_VALUE) * (1 + 0x1p-48);
	}

	// A second filter for small angles, short edges, and degree decisions.
	// Outward rounding on a binary grid. A denominator straddling zero
	// leaves the decision to exact radical arithmetic.
	private Bounds bounds() {
		if (bounds != null) return bounds;
		if (op == 'd') return bounds = Bounds.input(value);
		Bounds x = a.bounds(), y = b == null ? x : b.bounds();
		if (x == null || y == null) return null;
		return bounds = switch (op) {
			case '+' -> new Bounds(x.lo.add(y.lo), x.hi.add(y.hi));
			case '-' -> new Bounds(x.lo.subtract(y.hi), x.hi.subtract(y.lo));
			case '*' -> x.multiply(y);
			case '/' -> x.divide(y);
			default -> {
				BigInteger lo = Bounds.root(x.lo);
				// Radicands such as squared lengths are often exact.
				BigInteger hi = x.lo.equals(x.hi) ? lo : Bounds.root(x.hi);
				yield new Bounds(lo, hi.add(BigInteger.ONE));
			}
		};
	}

	private record Bounds(BigInteger lo, BigInteger hi) {
		static final int BITS = 384;

		static Bounds input(double n) {
			long bits = Double.doubleToLongBits(n);
			int exp = (int) (bits >>> 52) & 2047;
			long mantissa = bits & ((1L << 52) - 1);
			if (exp != 0) mantissa |= 1L << 52;
			BigInteger m = BigInteger.valueOf(n < 0 ? -mantissa : mantissa);
			int shift = BITS + Math.max(1, exp) - 1075;
			return new Bounds(m.shiftLeft(shift), m.negate().shiftLeft(shift).negate());
		}

		static BigInteger root(BigInteger n) {
			return n.max(BigInteger.ZERO).shiftLeft(BITS).sqrt();
		}

		Bounds multiply(Bounds b) {
			BigInteger p = lo.multiply(b.lo), q = hi.multiply(b.hi), r = lo.multiply(b.hi), s = hi.multiply(b.lo);
			BigInteger min = p.min(q).min(r).min(s), max = p.max(q).max(r).max(s);
			return new Bounds(min.shiftRight(BITS), max.negate().shiftRight(BITS).negate());
		}

		Bounds divide(Bounds b) {
			if (b.hi.signum() < 0) return new Bounds(hi.negate(), lo.negate()).divide(new Bounds(b.hi.negate(), b.lo.negate()));
			if (b.lo.signum() <= 0) return null;
			if (lo.equals(hi) && b.lo.equals(b.hi)) {
				var qr = lo.shiftLeft(BITS).divideAndRemainder(b.lo);
				if (qr[1].signum() == 0) return new Bounds(qr[0], qr[0]);
				return qr[1].signum() < 0 ? new Bounds(qr[0].subtract(BigInteger.ONE), qr[0])
						: new Bounds(qr[0], qr[0].add(BigInteger.ONE));
			}
			return new Bounds(lo.shiftLeft(BITS).divide(lo.signum() >= 0 ? b.hi : b.lo).subtract(BigInteger.ONE),
					hi.shiftLeft(BITS).divide(hi.signum() >= 0 ? b.lo : b.hi).add(BigInteger.ONE));
		}
	}


	/**
	 * Exact sign in a tower of real quadratic extensions. Leave denominators
	 * explicit, even if two radicals are dependent. For sqrt(P/Q) introduce
	 * sqrt(P*Q)/abs(Q). No approximate equality or factorization is needed.
	 */
	private static final class Radicals {
		private final IdentityHashMap<Scalar, Fraction> values = new IdentityHashMap<>();
		private int depth;

		int sign(Scalar x) {
			Fraction f = expand(x);
			int denominator = f.d.sign();
			if (denominator == 0) throw new ArithmeticException("Zero denominator");
			return f.n.sign() * denominator;
		}

		private Fraction expand(Scalar x) {
			Fraction f = values.get(x);
			if (f != null) return f;
			if (x.op == 'd') {
				f = new Fraction(Term.input(x.value), Term.UNIT);
			} else {
				Fraction l = expand(x.a);
				if (x.op == 'r') {
					Term d = l.d.sign() < 0 ? l.d.neg() : l.d;
					Term radicand = l.n.mul(l.d);
					int sign = radicand.sign();
					if (sign < 0) throw new ArithmeticException("Negative radicand");
					f = new Fraction(sign == 0 ? Term.NIL : new Term(++depth, radicand, Term.NIL, Term.UNIT), d);
				} else {
					Fraction r = expand(x.b);
					f = switch (x.op) {
						case '*' -> new Fraction(l.n.mul(r.n), l.d.mul(r.d));
						case '/' -> new Fraction(l.n.mul(r.d), l.d.mul(r.n));
						default -> {
							Term right = x.op == '+' ? r.n : r.n.neg();
							yield l.d == r.d ? new Fraction(l.n.add(right), l.d)
									: new Fraction(l.n.mul(r.d).add(right.mul(l.d)), l.d.mul(r.d));
						}
					};
				}
			}
			values.put(x, f);
			return f;
		}

		private record Fraction(Term n, Term d) {}
	}

	// a + b sqrt(d), with a,b,d at strictly lower levels.
	private static final class Term {
		static final Term NIL = new Term(BigInteger.ZERO, 0), UNIT = new Term(BigInteger.ONE, 0);
		final int level, exponent;
		final BigInteger number;
		final Term d, a, b;

		// Products here can have thousands of factors. Store the power of
		// two separately, avoiding the powers of five of a decimal expansion.
		Term(BigInteger number, int exponent) {
			level = 0;
			this.exponent = exponent;
			this.number = number;
			a = b = d = null;
		}

		static Term input(double n) {
			long bits = Double.doubleToLongBits(n);
			int exp = (int) (bits >>> 52) & 2047;
			long mantissa = bits & ((1L << 52) - 1);
			if (exp != 0) mantissa |= 1L << 52;
			return constant(BigInteger.valueOf(n < 0 ? -mantissa : mantissa), Math.max(1, exp) - 1075);
		}

		Term(int level, Term d, Term a, Term b) {
			this.level = level;
			exponent = 0;
			this.d = d;
			this.a = a;
			this.b = b;
			number = null;
		}

		static Term constant(BigInteger n, int e) {
			if (n.signum() == 0) return NIL;
			int zeros = n.getLowestSetBit();
			if (zeros > 0) {
				e += zeros;
				n = n.shiftRight(zeros);
			}
			return e == 0 && n.equals(BigInteger.ONE) ? UNIT : new Term(n, e);
		}

		Term pair(Term x, Term y) {
			return y == NIL ? x : new Term(level, d, x, y);
		}

		Term neg() {
			return level == 0 ? constant(number.negate(), exponent) : pair(a.neg(), b.neg());
		}

		Term add(Term t) {
			if (t == NIL) return this;
			if (this == NIL) return t;
			if (level < t.level) return t.add(this);
			if (level > t.level) return pair(a.add(t), b);
			if (level != 0) return pair(a.add(t.a), b.add(t.b));
			int e = Math.min(exponent, t.exponent);
			return constant(number.shiftLeft(exponent - e).add(t.number.shiftLeft(t.exponent - e)), e);
		}

		Term mul(Term t) {
			if (t == NIL || this == NIL) return NIL;
			if (t == UNIT) return this;
			if (this == UNIT) return t;
			if (level < t.level) return t.mul(this);
			if (level > t.level) return pair(a.mul(t), b.mul(t));
			return level == 0 ? constant(number.multiply(t.number), exponent + t.exponent) : pair(a.mul(t.a).add(b.mul(t.b).mul(d)), a.mul(t.b).add(b.mul(t.a)));
		}

		int sign() {
			if (level == 0) return number.signum();
			int x = a.sign(), y = b.sign();
			if (x == 0) return y;
			if (y == 0 || x == y) return x;
			return x * a.mul(a).add(b.mul(b).mul(d).neg()).sign();
		}
	}
}
