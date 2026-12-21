package com.github.micycle1.openvoronoi4j.internal.numeric;

import com.github.micycle1.openvoronoi4j.*;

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
				Exact.Poly dot = new Exact.Poly() {
					@Override
					public <V> V eval(Exact.Arith<V> m) {
						return m.add(m.mul(diff(m, p.x(), a.x()), diff(m, b.x(), a.x())), m.mul(diff(m, p.y(), a.y()), diff(m, b.y(), a.y())));
					}
				};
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
			// Interior projection has one coordinate identical to the query.
			Vec foot = a.y() == b.y() ? new Vec(p.x(), a.y()) : new Vec(a.x(), p.y());
			return new Squared(p, foot, null);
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
		return Exact.signum(new Exact.Poly() {
			@Override
			public <V> V eval(Exact.Arith<V> m) {
				return m.sub(m.mul(x.num(m), y.den(m)), m.mul(y.num(m), x.den(m)));
			}
		});
	}
}
