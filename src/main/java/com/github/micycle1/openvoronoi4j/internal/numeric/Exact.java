package com.github.micycle1.openvoronoi4j.internal.numeric;

import com.mvohm.quadruple.Quadruple;
import java.math.BigDecimal;
import java.math.MathContext;
import java.util.concurrent.atomic.LongAdder;
import org.locationtech.jts.math.DD;

/**
 * Staged arithmetic for signs of polynomials in double inputs and for small Newton solves:
 * double, then JTS {@code DD}, then {@link Quadruple}, then exact {@link BigDecimal}.
 *
 * <p>A {@link Poly} is written once against {@link Arith} and evaluated in each stage until
 * one certifies its sign. A stage certifies the sign when the computed value exceeds a
 * forward error bound, or when every operation was exact. Exactness is decided statically:
 * each value carries the window of bit positions its exact value can occupy, and an operation
 * is exact when the window of its exact result fits the stage's significand. Double and
 * Quadruple round correctly, so the test is sound for them. DD is used as a filter only,
 * because its operations are not correctly rounded. BigDecimal without a MathContext is
 * exact, and so decides whatever the earlier stages leave open.
 */
public final class Exact {
    private Exact() {}

    public static long[] decisions() {
        return java.util.Arrays.stream(DECIDED).mapToLong(LongAdder::sum).toArray();
    }

    /** Number of sign evaluations decided by each stage: double, DD, Quadruple, BigDecimal. */
    static final LongAdder[] DECIDED = {new LongAdder(), new LongAdder(), new LongAdder(), new LongAdder()};

    /** Ring operations of one stage. Division and square root are only for Newton solves. */
    public interface Arith<V> {
        V of(double x);
        V add(V a, V b);
        V sub(V a, V b);
        V mul(V a, V b);
        V div(V a, V b);
        V sqrt(V a);
        int signum(V a);
        double toDouble(V a);
        default V neg(V a) { return sub(of(0), a); }
        default V abs(V a) { return signum(a) < 0 ? neg(a) : a; }
        default V sq(V a) { return mul(a, a); }
        default V cross(V ax, V ay, V bx, V by) { return sub(mul(ax, by), mul(ay, bx)); }
    }

    /** A polynomial in double inputs, evaluated in any stage. */
    public interface Poly {
        <V> V eval(Arith<V> m);
    }

    /** Exact sign of the polynomial. */
    public static int signum(Poly p) {
        for (int stage = 0; stage < FILTERS.length; stage++) {
            int sign = FILTERS[stage].certify(p);
            if (sign != UNKNOWN) {
                DECIDED[stage].increment();
                return sign;
            }
        }
        DECIDED[3].increment();
        return p.eval(BIG).signum();
    }

    static int compare(Poly a, Poly b) {
        return signum(new Poly() {
            public <V> V eval(Arith<V> m) { return m.sub(a.eval(m), b.eval(m)); }
        });
    }

    private static final int UNKNOWN = 2;

    static final Arith<Double> DOUBLE = new Arith<>() {
        public Double of(double x) { return x; }
        public Double add(Double a, Double b) { return a + b; }
        public Double sub(Double a, Double b) { return a - b; }
        public Double mul(Double a, Double b) { return a * b; }
        public Double div(Double a, Double b) { return a / b; }
        public Double sqrt(Double a) { return Math.sqrt(a); }
        public int signum(Double a) { return (int) Math.signum(a); }
        public double toDouble(Double a) { return a; }
    };

    public static final Arith<DD> DOUBLE_DOUBLE = new Arith<>() {
        public DD of(double x) { return DD.valueOf(x); }
        public DD add(DD a, DD b) { return a.add(b); }
        public DD sub(DD a, DD b) { return a.subtract(b); }
        public DD mul(DD a, DD b) { return a.multiply(b); }
        public DD div(DD a, DD b) { return a.divide(b); }
        public DD sqrt(DD a) { return a.sqrt(); }
        public int signum(DD a) { return a.signum(); }
        public double toDouble(DD a) { return a.doubleValue(); }
    };

    /** Quadruple: 129-bit significand, correctly rounded, exponent range far beyond double. */
    public static final Arith<Quadruple> QUAD = new Arith<>() {
        public Quadruple of(double x) { return new Quadruple(x); }
        public Quadruple add(Quadruple a, Quadruple b) { return Quadruple.add(a, b); }
        public Quadruple sub(Quadruple a, Quadruple b) { return Quadruple.subtract(a, b); }
        public Quadruple mul(Quadruple a, Quadruple b) { return Quadruple.multiply(a, b); }
        public Quadruple div(Quadruple a, Quadruple b) { return Quadruple.divide(a, b); }
        public Quadruple sqrt(Quadruple a) { return Quadruple.sqrt(a); }
        public Quadruple neg(Quadruple a) { return new Quadruple(a).negate(); }
        public int signum(Quadruple a) { return a.isZero() ? 0 : a.isNegative() ? -1 : 1; }
        public double toDouble(Quadruple a) { return a.doubleValue(); }
    };

    /** Exact for the ring operations. Division and square root round to 48 digits. */
    static final Arith<BigDecimal> BIG = new Arith<>() {
        private final MathContext mc = new MathContext(48);
        public BigDecimal of(double x) { return new BigDecimal(x); }
        public BigDecimal add(BigDecimal a, BigDecimal b) { return a.add(b); }
        public BigDecimal sub(BigDecimal a, BigDecimal b) { return a.subtract(b); }
        public BigDecimal mul(BigDecimal a, BigDecimal b) { return a.multiply(b); }
        public BigDecimal div(BigDecimal a, BigDecimal b) { return a.divide(b, mc); }
        public BigDecimal sqrt(BigDecimal a) { return a.sqrt(mc); }
        public BigDecimal neg(BigDecimal a) { return a.negate(); }
        public int signum(BigDecimal a) { return a.signum(); }
        public double toDouble(BigDecimal a) { return a.doubleValue(); }
    };

    /** BigDecimal rounded to 48 digits for iterative solves, where exact products would grow without bound. */
    public static final Arith<BigDecimal> BIG_ROUNDED = new Arith<>() {
        private final MathContext mc = new MathContext(48);
        public BigDecimal of(double x) { return new BigDecimal(x); }
        public BigDecimal add(BigDecimal a, BigDecimal b) { return a.add(b, mc); }
        public BigDecimal sub(BigDecimal a, BigDecimal b) { return a.subtract(b, mc); }
        public BigDecimal mul(BigDecimal a, BigDecimal b) { return a.multiply(b, mc); }
        public BigDecimal div(BigDecimal a, BigDecimal b) { return a.divide(b, mc); }
        public BigDecimal sqrt(BigDecimal a) { return a.sqrt(mc); }
        public BigDecimal neg(BigDecimal a) { return a.negate(); }
        public int signum(BigDecimal a) { return a.signum(); }
        public double toDouble(BigDecimal a) { return a.doubleValue(); }
    };

    private static final Filter<?>[] FILTERS = {
        new Filter<>(DOUBLE, 53, 0x1p-53, -1074, 1024),
        // JTS DD is not correctly rounded: a generous unit, and no exactness claims.
        new Filter<>(DOUBLE_DOUBLE, 0, 0x1p-100, -1074, 1024),
        new Filter<>(QUAD, 129, 0x1p-128, -1_000_000_000, 1_000_000_000),
    };

    /**
     * A value with a forward error bound and the bit window of its exact value.
     *
     * <p>{@code error} bounds the accumulated rounding as {@code error * unit * magnitude}, where
     * {@code magnitude} is the same polynomial evaluated on absolute values. It counts rounding
     * operations along the deepest path: sums take the maximum of their operands, products the
     * sum. When {@code exact} holds, every set bit of the exact value lies in {@code [lo, hi)}.
     */
    private record Tracked<V>(V value, double magnitude, int error, boolean exact, int lo, int hi) {
        boolean zero() { return lo >= hi; }
    }

    /** Evaluates a polynomial on tracked values of one stage and decides its sign if it can. */
    private static final class Filter<V> implements Arith<Tracked<V>> {
        final Arith<V> base;
        final int precision;
        final double unit;
        /** Representable bit positions: every set bit at least {@code minLo}, all below {@code maxHi}. */
        final int minLo, maxHi;
        Filter(Arith<V> base, int precision, double unit, int minLo, int maxHi) {
            this.base = base;
            this.precision = precision;
            this.unit = unit;
            this.minLo = minLo;
            this.maxHi = maxHi;
        }

        int certify(Poly p) {
            Tracked<V> t;
            try {
                t = p.eval(this);
            } catch (ArithmeticException e) {
                return UNKNOWN;
            }
            double v = base.toDouble(t.value);
            if (Double.isNaN(v) || !Double.isFinite(t.magnitude)) return UNKNOWN;
            int sign = base.signum(t.value);
            if (t.exact) return sign;
            // Factor 2 covers gamma_n = n u / (1 - n u) and rounding of the magnitude itself.
            double bound = 2 * t.error * unit * t.magnitude;
            if (bound >= Double.MIN_NORMAL && Math.abs(v) > bound) return sign;
            return UNKNOWN;
        }

        private Tracked<V> result(V value, double magnitude, int error, boolean exact, int lo, int hi) {
            boolean fits = exact && (lo >= hi || (hi - lo <= precision && lo >= minLo && hi <= maxHi));
            return new Tracked<>(value, magnitude, fits ? error : error + 1, fits, lo, hi);
        }

        public Tracked<V> of(double x) {
            if (x == 0) return new Tracked<>(base.of(0), 0, 0, true, 0, 0);
            if (!Double.isFinite(x)) throw new ArithmeticException("Non-finite input");
            long significand = Double.doubleToRawLongBits(x) & 0x000fffffffffffffL;
            int unitExponent = -1074;
            if (Math.getExponent(x) >= Double.MIN_EXPONENT) {
                significand |= 1L << 52;
                unitExponent = Math.getExponent(x) - 52;
            }
            int lo = unitExponent + Long.numberOfTrailingZeros(significand);
            int hi = unitExponent + 64 - Long.numberOfLeadingZeros(significand);
            return new Tracked<>(base.of(x), Math.abs(x), 0, true, lo, hi);
        }
        public Tracked<V> add(Tracked<V> a, Tracked<V> b) { return sum(a, b, base.add(a.value, b.value)); }
        public Tracked<V> sub(Tracked<V> a, Tracked<V> b) { return sum(a, b, base.sub(a.value, b.value)); }
        private Tracked<V> sum(Tracked<V> a, Tracked<V> b, V value) {
            int lo, hi;
            if (a.zero()) { lo = b.lo; hi = b.hi; }
            else if (b.zero()) { lo = a.lo; hi = a.hi; }
            else { lo = Math.min(a.lo, b.lo); hi = Math.max(a.hi, b.hi) + 1; }
            return result(value, a.magnitude + b.magnitude, Math.max(a.error, b.error), a.exact && b.exact, lo, hi);
        }
        public Tracked<V> mul(Tracked<V> a, Tracked<V> b) {
            V value = base.mul(a.value, b.value);
            if ((a.exact && a.zero()) || (b.exact && b.zero()))
                return new Tracked<>(value, a.magnitude * b.magnitude, 0, true, 0, 0);
            return result(value, a.magnitude * b.magnitude, a.error + b.error, a.exact && b.exact, a.lo + b.lo, a.hi + b.hi);
        }
        public Tracked<V> div(Tracked<V> a, Tracked<V> b) { throw new UnsupportedOperationException(); }
        public Tracked<V> sqrt(Tracked<V> a) { throw new UnsupportedOperationException(); }
        public Tracked<V> neg(Tracked<V> a) {
            return new Tracked<>(base.neg(a.value), a.magnitude, a.error, a.exact, a.lo, a.hi);
        }
        public int signum(Tracked<V> a) { throw new UnsupportedOperationException("Branching on an uncertified sign"); }
        public double toDouble(Tracked<V> a) { return base.toDouble(a.value); }
    }
}
