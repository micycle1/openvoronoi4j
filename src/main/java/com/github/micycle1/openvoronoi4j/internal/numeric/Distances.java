package com.github.micycle1.openvoronoi4j.internal.numeric;

import java.math.BigDecimal;
import java.math.MathContext;

import com.github.micycle1.openvoronoi4j.geometry.ContactType;
import com.github.micycle1.openvoronoi4j.geometry.Projection;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.query.NearestSite;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.site.PointSite;
import com.github.micycle1.openvoronoi4j.site.SegmentSite;
import com.github.micycle1.openvoronoi4j.site.Site;

/**
 * Filtered comparisons shared by site queries and incremental conflict
 * discovery.
 */
public final class Distances {
	private Distances() {
	}

	/**
	 * Squared distance from p to a site as num / den, polynomials in the input
	 * coordinates: to a point (den 1), or to the supporting line of a segment when
	 * p projects inside it.
	 */
	private record Squared(Vec p, Vec a, Vec b) {
		static Squared of(Site s, Vec p) {
			if (s instanceof SegmentSite line) {
				Vec a = line.a(), b = line.b();
				// On an axis the coordinate order gives the exact projection region.
				if (a.y() == b.y()) {
					return axis(p, a, b, p.x(), a.x(), b.x());
				}
				if (a.x() == b.x()) {
					return axis(p, a, b, p.y(), a.y(), b.y());
				}
				if (ExpansionRange.contains(p) && ExpansionRange.contains(a) && ExpansionRange.contains(b)) {
					if (projectionSign(a, b, p) <= 0) return new Squared(p, a, null);
					if (projectionSign(b, a, p) <= 0) return new Squared(p, b, null);
					return new Squared(p, a, b);
				}
				Exact.Poly dot = dot(p, a, b);
				if (Exact.compare(dot, length(a, b)) >= 0) {
					return new Squared(p, b, null);
				}
				if (Exact.signum(dot) > 0) {
					return new Squared(p, a, b);
				}
				return new Squared(p, a, null);
			}
			return new Squared(p, ((PointSite) s).point(), null);
		}

		private static Squared axis(Vec p, Vec a, Vec b, double x, double start, double end) {
			if (start < end ? x <= start : x >= start) {
				return new Squared(p, a, null);
			}
			if (start < end ? x >= end : x <= end) {
				return new Squared(p, b, null);
			}
			return new Squared(p, a, b);
		}

		static Exact.Poly dot(Vec p, Vec a, Vec b) {
			return new Exact.Poly() {
				@Override
				public <V> V eval(Exact.Arith<V> m) {
					return m.add(m.mul(diff(m, p.x(), a.x()), diff(m, b.x(), a.x())), m.mul(diff(m, p.y(), a.y()), diff(m, b.y(), a.y())));
				}
			};
		}

		static Exact.Poly length(Vec a, Vec b) {
			return new Exact.Poly() {
				@Override
				public <V> V eval(Exact.Arith<V> m) {
					return m.add(m.sq(diff(m, b.x(), a.x())), m.sq(diff(m, b.y(), a.y())));
				}
			};
		}

		static <V> V diff(Exact.Arith<V> m, double x, double y) {
			return m.sub(m.of(x), m.of(y));
		}

		<V> V num(Exact.Arith<V> m) {
			V x = diff(m, p.x(), a.x()), y = diff(m, p.y(), a.y());
			if (b == null) {
				return m.add(m.sq(x), m.sq(y));
			}
			return m.sq(m.cross(x, y, diff(m, b.x(), a.x()), diff(m, b.y(), a.y())));
		}

		<V> V den(Exact.Arith<V> m) {
			return b == null ? m.of(1) : length(a, b).eval(m);
		}
	}

	/** Detect parallel supporting lines before normalizing their directions. */
	public static boolean parallel(SegmentSite a, SegmentSite b) {
		return parallel(a.a(), a.b(), b.a(), b.b());
	}

	public static boolean parallel(Vec a0, Vec a1, Vec b0, Vec b1) {
		// Equal coordinates decide axis-aligned cases exactly, including zero vectors.
		if (b0.y() == b1.y()) {
			return b0.x() == b1.x() || a0.y() == a1.y();
		}
		if (b0.x() == b1.x()) {
			return a0.x() == a1.x();
		}
		if (a0.x() == a1.x() || a0.y() == a1.y()) {
			return a0.x() == a1.x() && a0.y() == a1.y();
		}
		if (ExpansionRange.contains(a0) && ExpansionRange.contains(a1) && ExpansionRange.contains(b0) && ExpansionRange.contains(b1)) {
			return VoronoiPredicates.parallel2d(a0.x(), a0.y(), a1.x(), a1.y(), b0.x(), b0.y(), b1.x(), b1.y()) == 0;
		}
		return Exact.signum(new Exact.Poly() {
			@Override
			public <V> V eval(Exact.Arith<V> m) {
				return m.cross(Squared.diff(m, a1.x(), a0.x()), Squared.diff(m, a1.y(), a0.y()),
						Squared.diff(m, b1.x(), b0.x()), Squared.diff(m, b1.y(), b0.y()));
			}
		}) == 0;
	}

	private static int projectionSign(Vec a, Vec b, Vec p) {
		return VoronoiPredicates.projection2d(a.x(), a.y(), b.x(), b.y(), p.x(), p.y());
	}

	/** Null means the perpendicular foot lies strictly inside the segment. */
	public static Vec endpoint(SegmentSite line, Vec p) {
		var region = Squared.of(line, p);
		return region.b == null ? region.a : null;
	}

	public static Projection projection(SegmentSite line, Vec p) {
		Vec end = endpoint(line, p);
		var nearest = project(line, p, end);
		if (end != null) {
			boolean start = end.equals(line.a());
			return new Projection(end, nearest.distance(), start ? 0 : 1, start ? ContactType.START : ContactType.END);
		}
		// Use the input coordinates, since a rounded foot may coincide with an
		// endpoint.
		var dot = Squared.dot(p, line.a(), line.b()).eval(Exact.BIG);
		var norm2 = Squared.length(line.a(), line.b()).eval(Exact.BIG);
		double t = dot.divide(norm2, MathContext.DECIMAL128).doubleValue();
		return new Projection(nearest.contact(), nearest.distance(), t, ContactType.INTERIOR);
	}

	public static NearestSite project(SegmentSite line, Vec p) {
		return project(line, p, endpoint(line, p));
	}

	private static NearestSite project(SegmentSite line, Vec p, Vec end) {
		if (end != null) {
			return new NearestSite(line, end, p.distance(end));
		}
		Vec a = line.a(), b = line.b();
		if (a.y() == b.y()) {
			return new NearestSite(line, new Vec(p.x(), a.y()), Math.abs(p.y() - a.y()));
		}
		if (a.x() == b.x()) {
			return new NearestSite(line, new Vec(a.x(), p.y()), Math.abs(p.x() - a.x()));
		}
		double dx = b.x() - a.x(), dy = b.y() - a.y();
		double left = dx * (p.y() - a.y()), right = dy * (p.x() - a.x());
		double det = left - right, length = Math.hypot(dx, dy);
		if (Double.isFinite(length) && Double.isFinite(det) && Math.abs(det) >= Double.MIN_NORMAL
				&& Math.abs(det) > .25 * Math.max(Math.abs(left), Math.abs(right))) {
			double norm2 = dx * dx + dy * dy;
			double ratio = det / norm2;
			if (norm2 >= Double.MIN_NORMAL && Double.isFinite(ratio) && Math.abs(ratio) >= Double.MIN_NORMAL) {
				Vec foot = new Vec(Math.fma(ratio, dy, p.x()), Math.fma(-ratio, dx, p.y()));
				return new NearestSite(line, foot, Math.abs(det / length));
			}
		}
		// Cancellation can occur in the coordinate differences themselves.
		// Form both projection numerators exactly before rounding the quotients.
		var mc = MathContext.DECIMAL128;
		var x = new BigDecimal(p.x());
		var y = new BigDecimal(p.y());
		var u = Squared.diff(Exact.BIG, b.x(), a.x());
		var v = Squared.diff(Exact.BIG, b.y(), a.y());
		var cross = Exact.BIG.cross(u, v, x.subtract(new BigDecimal(a.x())), y.subtract(new BigDecimal(a.y())));
		var norm2 = u.multiply(u).add(v.multiply(v));
		var foot = new Vec(x.multiply(norm2).add(v.multiply(cross)).divide(norm2, mc).doubleValue(),
				y.multiply(norm2).subtract(u.multiply(cross)).divide(norm2, mc).doubleValue());
		return new NearestSite(line, foot, cross.abs().divide(norm2.sqrt(mc), mc).doubleValue());
	}

	public static boolean onEndpointNormal(SegmentSite line, Vec p, Vec origin) {
		Vec a = line.a(), b = line.b();
		if (ExpansionRange.contains(p) && ExpansionRange.contains(a) && ExpansionRange.contains(b)) {
			return (origin.distance(a) < origin.distance(b) ? projectionSign(a, b, p) : projectionSign(b, a, p)) == 0;
		}
		return Exact.signum(origin.distance(a) < origin.distance(b) ? Squared.dot(p, a, b) : Squared.dot(p, b, a)) == 0;
	}

	public static boolean equidistant(Vec p, Feature left, Feature right) {
		var a = squared(p, left);
		var b = squared(p, right);
		if (left instanceof Feature.Segment && a.b == null || right instanceof Feature.Segment && b.b == null) {
			return false;
		}
		return compareExact(a, b) == 0;
	}

	public static int compare(Vec p, NearestSite a, NearestSite b) {
		double scale = Math.max(Math.max(a.distance(), b.distance()), Math.max(Math.abs(p.x()), Math.abs(p.y())));
		if (Math.abs(a.distance() - b.distance()) > 32 * Math.ulp(scale)) {
			return Double.compare(a.distance(), b.distance());
		}
		return compareExact(Squared.of(a.site(), p), Squared.of(b.site(), p));
	}

	// During construction a point can already list a segment that has not been
	// inserted yet. Measure to the point itself, never to that owner's interior.
	public static int compareExact(Vec p, SegmentSite inserted, Feature old) {
		return compareExact(Squared.of(inserted, p), squared(p, old));
	}

	public static boolean closerThanBoth(Vec p, SegmentSite inserted, Feature left, Feature right) {
		var x = Squared.of(inserted, p);
		return compareExact(x, squared(p, left)) < 0 && compareExact(x, squared(p, right)) < 0;
	}

	private static Squared squared(Vec p, Feature old) {
		return old instanceof Feature.Point point ? new Squared(p, point.position(), null) : Squared.of(((Feature.Segment) old).site(), p);
	}

	private static int compareExact(Squared x, Squared y) {
		if (x.b == null && y.b == null && x.a.equals(y.a)) {
			return 0;
		}
		Vec p = x.p;
		if (ExpansionRange.contains(p) && ExpansionRange.contains(x.a) && ExpansionRange.contains(y.a)
				&& (x.b == null || ExpansionRange.contains(x.b)) && (y.b == null || ExpansionRange.contains(y.b))) {
			if (x.b == null && y.b == null) {
				return VoronoiPredicates.comparePointPoint(p.x(), p.y(), x.a.x(), x.a.y(), y.a.x(), y.a.y());
			}
			if (x.b == null) return comparePointLine(p, x.a, y);
			if (y.b == null) return -comparePointLine(p, y.a, x);
			return VoronoiPredicates.compareLineLine(p.x(), p.y(), x.a.x(), x.a.y(), x.b.x(), x.b.y(),
					y.a.x(), y.a.y(), y.b.x(), y.b.y());
		}
		return Exact.signum(new Exact.Poly() {
			@Override
			public <V> V eval(Exact.Arith<V> m) {
				return m.sub(m.mul(x.num(m), y.den(m)), m.mul(y.num(m), x.den(m)));
			}
		});
	}

	private static int comparePointLine(Vec p, Vec point, Squared line) {
		return VoronoiPredicates.comparePointLine(p.x(), p.y(), point.x(), point.y(), line.a.x(), line.a.y(), line.b.x(), line.b.y());
	}
}
