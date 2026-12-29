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
import com.github.micycle1.robustpredicates.RobustPredicates;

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
				if (projectionSign(a, b, p) <= 0) return new Squared(p, a, null);
				if (projectionSign(b, a, p) <= 0) return new Squared(p, b, null);
				return new Squared(p, a, b);
			}
			return new Squared(p, ((PointSite) s).point(), null);
		}
	}

	/** Detect parallel supporting lines before normalizing their directions. */
	public static boolean parallel(SegmentSite a, SegmentSite b) {
		return parallel(a.a(), a.b(), b.a(), b.b());
	}

	public static boolean parallel(Vec a0, Vec a1, Vec b0, Vec b1) {
		return RobustPredicates.parallel2d(a0.x(), a0.y(), a1.x(), a1.y(), b0.x(), b0.y(), b1.x(), b1.y()) == 0;
	}

	private static int projectionSign(Vec a, Vec b, Vec p) {
		return RobustPredicates.projection2d(a.x(), a.y(), b.x(), b.y(), p.x(), p.y());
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
		Vec a = line.a(), b = line.b();
		var u = diff(b.x(), a.x());
		var v = diff(b.y(), a.y());
		var dot = diff(p.x(), a.x()).multiply(u).add(diff(p.y(), a.y()).multiply(v));
		var norm2 = u.multiply(u).add(v.multiply(v));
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
		var u = diff(b.x(), a.x());
		var v = diff(b.y(), a.y());
		var cross = u.multiply(diff(p.y(), a.y())).subtract(v.multiply(diff(p.x(), a.x())));
		var norm2 = u.multiply(u).add(v.multiply(v));
		var foot = new Vec(x.multiply(norm2).add(v.multiply(cross)).divide(norm2, mc).doubleValue(),
				y.multiply(norm2).subtract(u.multiply(cross)).divide(norm2, mc).doubleValue());
		return new NearestSite(line, foot, cross.abs().divide(norm2.sqrt(mc), mc).doubleValue());
	}

	private static BigDecimal diff(double x, double y) {
		return new BigDecimal(x).subtract(new BigDecimal(y));
	}

	public static boolean onEndpointNormal(SegmentSite line, Vec p, Vec origin) {
		Vec a = line.a(), b = line.b();
		return (origin.distance(a) < origin.distance(b) ? projectionSign(a, b, p) : projectionSign(b, a, p)) == 0;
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
		Vec p = x.p;
		if (x.b == null && y.b == null) {
			return RobustPredicates.comparePointPoint(p.x(), p.y(), x.a.x(), x.a.y(), y.a.x(), y.a.y());
		}
		if (x.b == null) return comparePointLine(p, x.a, y);
		if (y.b == null) return -comparePointLine(p, y.a, x);
		return RobustPredicates.compareLineLine(p.x(), p.y(), x.a.x(), x.a.y(), x.b.x(), x.b.y(), y.a.x(), y.a.y(), y.b.x(), y.b.y());
	}

	private static int comparePointLine(Vec p, Vec point, Squared line) {
		return RobustPredicates.comparePointLine(p.x(), p.y(), point.x(), point.y(), line.a.x(), line.a.y(), line.b.x(), line.b.y());
	}
}
