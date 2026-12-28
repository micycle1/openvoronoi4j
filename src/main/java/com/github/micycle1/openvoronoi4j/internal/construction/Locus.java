package com.github.micycle1.openvoronoi4j.internal.construction;

import static com.github.micycle1.openvoronoi4j.internal.construction.Scalar.*;
import static com.github.micycle1.openvoronoi4j.topology.Edge.Role.*;

import java.util.ArrayList;
import java.util.List;

import com.github.micycle1.openvoronoi4j.VoronoiConstructionException;
import com.github.micycle1.openvoronoi4j.geometry.Curve;
import com.github.micycle1.openvoronoi4j.geometry.Vec;
import com.github.micycle1.openvoronoi4j.internal.construction.Domain.Polynomial;
import com.github.micycle1.openvoronoi4j.internal.construction.Domain.Span;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Label;
import com.github.micycle1.openvoronoi4j.internal.construction.Frontier.Piece;
import com.github.micycle1.openvoronoi4j.internal.discovery.CandidateGraph.Competitors;
import com.github.micycle1.openvoronoi4j.internal.discovery.Wall;
import com.github.micycle1.openvoronoi4j.site.Feature;
import com.github.micycle1.openvoronoi4j.topology.Cell;
import com.github.micycle1.openvoronoi4j.topology.Edge;

/**
 * A bisector in construction coordinates. Restrict its parameter domain by
 * each competitor independently. No evaluation at a rounded midpoint is
 * needed, even when there is no double between two consecutive events.
 */
final class Locus {
	record XY(Scalar x, Scalar y) {
		static final XY ORIGIN = new XY(ZERO, ZERO);

		static XY of(Vec p) {
			return new XY(Scalar.of(p.x()), Scalar.of(p.y()));
		}

		XY add(XY p) {
			return new XY(x.add(p.x), y.add(p.y));
		}

		XY sub(XY p) {
			return new XY(x.sub(p.x), y.sub(p.y));
		}

		XY mul(Scalar s) {
			return new XY(x.mul(s), y.mul(s));
		}

		XY div(Scalar s) {
			return new XY(x.div(s), y.div(s));
		}

		XY normal() {
			return new XY(y.neg(), x);
		}

		Scalar dot(XY p) {
			return x.mul(p.x).add(y.mul(p.y));
		}

		Scalar norm2() {
			return x.sq().add(y.sq());
		}

		Vec vec() {
			return new Vec(x.rounded(), y.rounded());
		}
	}

	record Line(Wall wall, XY a, XY b, XY d, Scalar length, Scalar lengthSquared, XY normal) {
		static Line of(Wall w) {
			XY a = XY.of(w.a()), b = XY.of(w.b()), d = b.sub(a);
			Scalar lengthSquared = d.norm2();
			Scalar length = d.x == ZERO ? (w.b().y() > w.a().y() ? d.y : d.y.neg())
					: d.y == ZERO ? (w.b().x() > w.a().x() ? d.x : d.x.neg()) : lengthSquared.sqrt();
			return new Line(w, a, b, d, length, lengthSquared, d.normal().div(length));
		}

		Label side(int sign) {
			return new Label(new Feature.Segment(wall.site()), sign > 0 ? Cell.Side.LEFT : Cell.Side.RIGHT);
		}
	}

	record Section(Locus locus, Span span) {
		XY tangent(boolean forward) {
			if (locus.q == XY.ORIGIN) return forward ? locus.u : locus.reverse;
			Scalar t = forward ? span.lo() : span.hi();
			XY d = locus.u.add(locus.q.mul(TWO.mul(t)));
			return forward ? d : d.mul(ONE.neg());
		}

		Section clipped(Span part) {
			return new Section(locus, part);
		}
	}

	private final Frontier frame;
	private final XY o, u, q, reverse;
	private final Scalar speed;
	private final Vec focus, second;
	private final Line wall, other;
	private final Edge.Role role;
	private final int sense;
	private final Polynomial radius;
	// Retained spans share the original frame, including object identity.
	private Vec origin, axis;

	private Locus(Frontier frame, XY o, XY u, XY q, Scalar speed, Vec focus, Vec second, Line wall, Line other, Edge.Role role, int sense) {
		this.frame = frame;
		this.o = o;
		this.u = u;
		this.q = q;
		reverse = q == XY.ORIGIN ? new XY(u.x.neg(), u.y.neg()) : null;
		this.speed = speed;
		this.focus = focus;
		this.second = second;
		this.wall = wall;
		this.other = other;
		this.role = role;
		this.sense = sense;
		if (wall == null) {
			radius = null;
		} else {
			// Measure from the endpoint where the locus starts, if any. The
			// constant term is then ZERO itself instead of a product with
			// the normal that needs exact radicals to be recognised as zero.
			boolean end = o == wall.b || role == FEATURE_TRANSITION && wall.wall.b().equals(focus);
			radius = project(end ? wall.b : wall.a, wall.normal);
		}
	}

	static Locus points(Frontier frame, Vec a, Vec b) {
		XY x = frame.position(a), y = frame.position(b), d = y.sub(x).normal();
		return new Locus(frame, x.add(y).div(TWO), d, XY.ORIGIN, d.norm2().sqrt(), a, b, null, null, BISECTOR, 0);
	}

	static Locus pointWall(Frontier frame, Vec p, Line w) {
		XY x = frame.position(p), n = w.d.normal();
		if (w.wall.owns(p)) {
			return new Locus(frame, x, n, XY.ORIGIN, w.length, p, null, w, null, FEATURE_TRANSITION, 0);
		}
		Scalar h = x.sub(w.a).dot(n);
		int sign = h.sign();
		if (sign == 0) return null;
		// In coordinates parallel and perpendicular to the *unnormalized*
		// segment the parabola has rational coefficients.
		XY origin = x.sub(n.mul(h.div(TWO.mul(w.lengthSquared))));
		XY quadratic = n.mul(w.lengthSquared.div(TWO.mul(h)));
		return new Locus(frame, origin, w.d, quadratic, w.length, p, null, w, null, BISECTOR, sign);
	}

	static Locus walls(Frontier frame, Line w, Line v, int sign) {
		// n.(p-a) = sign * height_v(a). Distinguish true parallelism
		// before computing any difference of rounded unit normals.
		if (Frontier.parallel(w.wall.a(), w.wall.b(), v.wall.a(), v.wall.b()) && w.d.dot(v.d).sign() == sign) return null;
		XY n = sign > 0 ? w.normal.sub(v.normal) : w.normal.add(v.normal);
		Scalar d2 = n.norm2();
		XY origin;
		if (v.wall.owns(w.wall.a())) origin = w.a;
		else if (v.wall.owns(w.wall.b())) origin = w.b;
		else origin = w.a.add(n.mul(w.a.sub(v.a).dot(v.normal).mul(Scalar.of(sign)).div(d2)));
		return new Locus(frame, origin, n.normal(), XY.ORIGIN, d2.sqrt(), null, null, w, v, BISECTOR, sign);
	}

	XY quadratic() {
		return q;
	}

	XY at(Scalar t) {
		return o.add(u.add(q.mul(t)).mul(t));
	}

	Scalar parameter(XY point) {
		return point.sub(o).dot(u).div(u.norm2());
	}

	// A Delaunay centre lies on the exact point bisector. Recover its
	// parameter directly from the coordinate with the larger derivative.
	Scalar parameterOnLine(XY point) {
		return Math.abs(u.x.value) > Math.abs(u.y.value) ? point.x.sub(o.x).div(u.x) : point.y.sub(o.y).div(u.y);
	}

	Polynomial project(XY origin, XY d) {
		return new Polynomial(o.sub(origin).dot(d), u.dot(d), q.dot(d));
	}

	private Polynomial distance2(XY p) {
		XY delta = o.sub(p);
		return new Polynomial(delta.norm2(), TWO.mul(delta.dot(u)), u.norm2());
	}

	private void strip(Domain d, Line s) {
		if (s == wall && focus != null) {
			// Both the vertex displacement and the quadratic term of a
			// point-line parabola are perpendicular to the directrix.
			XY p = frame.position(focus);
			Scalar square = s.lengthSquared;
			d.intersect(new Span(s.a.sub(p).dot(s.d).div(square), s.b.sub(p).dot(s.d).div(square)));
			return;
		}
		d.positive(project(s.a, s.d), true);
		if (!d.empty()) d.positive(project(s.b, s.d).neg(), true);
	}

	// Compute where s wins strictly. The two signed factors of the
	// height difference are quadratic even on a parabolic branch.
	List<Span> conflicts(Line s, Span span) {
		Domain strip = new Domain(span);
		strip(strip, s);
		if (strip.empty() || s.wall.owns(focus) || s.wall.owns(second)) return strip.spans();
		Polynomial h = project(s.a, s.normal);
		if (wall == null) {
			strip.positive(distance2(frame.position(focus)).sub(h.squareLinear()), true);
			return strip.spans();
		}
		var result = new ArrayList<Span>(2);
		Polynomial minus = radius.sub(h), plus = radius.sub(h.neg());
		for (Span part : strip.spans()) {
			Domain positive = new Domain(part), negative = new Domain(part);
			positive.positive(minus, true);
			positive.positive(plus, true);
			negative.positive(minus.neg(), true);
			negative.positive(plus.neg(), true);
			result.addAll(positive.spans());
			result.addAll(negative.spans());
		}
		return result;
	}

	void trace(Competitors blockers, List<Piece> output) {
		Domain active = new Domain(Domain.ALL);
		if (wall != null && role != FEATURE_TRANSITION) strip(active, wall);
		if (other != null) strip(active, other);
		XY f = focus == null ? null : frame.position(focus);
		for (Vec p : blockers.points()) {
			if (active.empty()) return;
			if (p.equals(focus) || p.equals(second) || wall != null && wall.wall.owns(p) || other != null && other.wall.owns(p)) continue;
			XY x = frame.position(p);
			if (focus != null) {
				active.positive(project(f.add(x).div(TWO), f.sub(x)), false);
			} else {
				active.positive(distance2(x).sub(radius.squareLinear()), false);
			}
		}
		Line continuation = null;
		for (Wall w : blockers.walls()) {
			if (active.empty()) return;
			if (wall != null && w == wall.wall || other != null && w == other.wall) continue;
			if (role == FEATURE_TRANSITION && w.owns(focus) && Frontier.parallel(w.a(), w.b(), wall.wall.a(), wall.wall.b())) {
				if (w.order() < wall.wall.order()) return;
				continuation = frame.line(w);
				continue;
			}
			for (Span loss : conflicts(frame.line(w), active.extent())) active.remove(loss);
		}
		for (Span span : active.spans()) {
			if (wall == null) {
				emit(span, frame.labelOf(focus), frame.labelOf(second), output);
			} else if (role == BISECTOR && focus != null) {
				Label point = frame.labelOf(focus), side = wall.side(sense);
				emit(span, sense > 0 ? point : side, sense > 0 ? side : point, output);
			} else {
				for (int side : new int[] { -1, 1 }) {
					Domain half = new Domain(span);
					half.positive(side > 0 ? radius : radius.neg(), true);
					for (Span part : half.spans()) {
						Label left = wall.side(side), right;
						boolean direct;
						if (role == FEATURE_TRANSITION) {
							right = continuation == null ? frame.labelOf(focus) : continuation.side(side * wall.d.dot(continuation.d).sign());
							direct = focus.equals(wall.wall.b());
						} else {
							right = other.side(side * sense);
							direct = side > 0;
						}
						emit(part, direct ? left : right, direct ? right : left, output);
					}
				}
			}
		}
	}

	void emit(Span s, Label l, Label r, List<Piece> output) {
		emit(s, l, r, output, null);
	}

	void emit(Span s, Label l, Label r, List<Piece> output, Piece previous) {
		Span before = previous == null ? null : previous.section().span();
		Vec start = before != null && s.lo() == before.lo() ? previous.start() : s.lo() == null ? null : frame.event(at(s.lo()));
		Vec end = before != null && s.hi() == before.hi() ? previous.end() : s.hi() == null ? null : frame.event(at(s.hi()));
		output.add(new Piece(curve(s, start), role, l, r, start, end, new Section(this, s)));
	}

	Curve curve(Span s, Vec start) {
		double a = s.lo() == null ? Double.NEGATIVE_INFINITY : s.lo().mul(speed).rounded();
		double b = s.hi() == null ? Double.POSITIVE_INFINITY : s.hi().mul(speed).rounded();
		if (axis == null) {
			axis = u.div(speed).vec();
			origin = o.vec();
		}
		// Rebase before rounding the difference. A genuinely short arc can
		// have two large, indistinguishable absolute parameters.
		double shift = 0;
		Vec base = origin;
		if (!(a < b)) {
			shift = a;
			base = start;
			a = 0;
			b = s.hi().sub(s.lo()).mul(speed).rounded();
			if (!(b > 0)) {
				throw new VoronoiConstructionException("A positive bisector interval is outside the range of double parameters");
			}
		}
		return q == XY.ORIGIN ? new Curve.Line(base, axis, a, b) : new Curve.Parabola(base, axis, q.div(speed.sq()).vec(), a, b, shift);
	}
}
