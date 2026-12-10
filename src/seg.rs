//! Exact integer segment geometry: orientation, intersection, and Euclidean distances between
//! points and segments, for edges at any angle.
//!
//! Every decision is made in integers: no floating point is used to decide a predicate. Distances
//! are kept as squared values, a point-to-segment distance as an exact fraction (`SqDist`), and are
//! compared against a squared limit with a 256-bit product, so a Euclidean `< d` is decided exactly.
//!
//! Range: coordinates must lie within `±COORD_LIMIT` (2^30 database units; one metre at 1 nm). In
//! that range every product below fits its integer type; [`in_range`] tells a caller whether a
//! point qualifies, and the functions debug-assert it.

use std::cmp::Ordering;

/// A point in database units.
pub type Pt = (i32, i32);

/// The largest coordinate magnitude the exact predicates accept.
pub const COORD_LIMIT: i32 = 1 << 30;

/// True when `p` lies within the range the exact predicates accept.
pub fn in_range(p: Pt) -> bool {
    p.0.abs() <= COORD_LIMIT && p.1.abs() <= COORD_LIMIT
}

fn sub(a: Pt, b: Pt) -> (i128, i128) {
    (a.0 as i128 - b.0 as i128, a.1 as i128 - b.1 as i128)
}

/// Twice the signed area of triangle `a b c`: positive when `c` lies left of `a -> b` (a
/// counter-clockwise turn), negative when right, zero when the three are collinear.
pub fn orient(a: Pt, b: Pt, c: Pt) -> i128 {
    let (ux, uy) = sub(b, a);
    let (vx, vy) = sub(c, a);
    ux * vy - uy * vx
}

/// Dot product of `b - a` and `c - a`.
pub fn dot(a: Pt, b: Pt, c: Pt) -> i128 {
    let (ux, uy) = sub(b, a);
    let (vx, vy) = sub(c, a);
    ux * vx + uy * vy
}

/// Squared length of `b - a`.
pub fn len2(a: Pt, b: Pt) -> u128 {
    let (x, y) = sub(b, a);
    (x * x + y * y) as u128
}

/// True when `p` lies on the closed segment `s` (end points included).
pub fn on_segment(p: Pt, s: (Pt, Pt)) -> bool {
    orient(s.0, s.1, p) == 0
        && s.0 .0.min(s.1 .0) <= p.0
        && p.0 <= s.0 .0.max(s.1 .0)
        && s.0 .1.min(s.1 .1) <= p.1
        && p.1 <= s.0 .1.max(s.1 .1)
}

/// A point with rational coordinates `(x / den, y / den)`, `den > 0`, in lowest terms.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct RatPt {
    pub x: i128,
    pub y: i128,
    pub den: i128,
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

impl RatPt {
    fn new(x: i128, y: i128, den: i128) -> RatPt {
        let (x, y, den) = if den < 0 { (-x, -y, -den) } else { (x, y, den) };
        let g = gcd(gcd(x, y), den).max(1);
        RatPt { x: x / g, y: y / g, den: den / g }
    }

    /// The point itself when both coordinates are whole database units; `None` when it falls off
    /// the grid.
    pub fn on_grid(&self) -> Option<Pt> {
        if self.den == 1 {
            Some((self.x as i32, self.y as i32))
        } else {
            None
        }
    }
}

/// How two closed segments meet.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Crossing {
    /// No point in common.
    None,
    /// Exactly one point in common (a crossing, or an end point touching the other segment). The
    /// point may fall off the database grid: see [`RatPt::on_grid`].
    Point(RatPt),
    /// Collinear and overlapping over a run of positive length, from the first point to the second
    /// (both on the grid: each is an end point of one of the segments).
    Overlap(Pt, Pt),
}

/// Where segments `a` and `b` meet, exactly.
pub fn intersection(a: (Pt, Pt), b: (Pt, Pt)) -> Crossing {
    debug_assert!([a.0, a.1, b.0, b.1].into_iter().all(in_range));
    let d1 = orient(b.0, b.1, a.0);
    let d2 = orient(b.0, b.1, a.1);
    let d3 = orient(a.0, a.1, b.0);
    let d4 = orient(a.0, a.1, b.1);
    if d1 == 0 && d2 == 0 {
        // collinear (or a degenerate segment): the overlap along the common line
        return collinear(a, b);
    }
    if (d1 > 0 && d2 > 0) || (d1 < 0 && d2 < 0) || (d3 > 0 && d4 > 0) || (d3 < 0 && d4 < 0) {
        return Crossing::None;
    }
    // one point: a = a0 + t (a1 - a0), t = d1 / (d1 - d2)
    let den = d1 - d2;
    if den == 0 {
        // a is a point (a0 == a1) lying on b's line; both orientations zero is handled above
        return Crossing::None;
    }
    let (ax, ay) = (a.0 .0 as i128, a.0 .1 as i128);
    let (dx, dy) = sub(a.1, a.0);
    Crossing::Point(RatPt::new(ax * den + d1 * dx, ay * den + d1 * dy, den))
}

fn collinear(a: (Pt, Pt), b: (Pt, Pt)) -> Crossing {
    // order along the dominant axis of the longer direction
    let key = |p: Pt, s: (Pt, Pt)| -> i64 {
        if (s.1 .0 - s.0 .0).abs() >= (s.1 .1 - s.0 .1).abs() {
            p.0 as i64
        } else {
            p.1 as i64
        }
    };
    let s = if len2(a.0, a.1) >= len2(b.0, b.1) { a } else { b };
    if s.0 == s.1 {
        // both are points
        return if a.0 == b.0 { Crossing::Point(RatPt::new(a.0 .0 as i128, a.0 .1 as i128, 1)) } else { Crossing::None };
    }
    if orient(s.0, s.1, a.0) != 0 || orient(s.0, s.1, a.1) != 0 || orient(s.0, s.1, b.0) != 0 || orient(s.0, s.1, b.1) != 0 {
        return Crossing::None;
    }
    let (mut alo, mut ahi) = (a.0, a.1);
    if key(alo, s) > key(ahi, s) {
        std::mem::swap(&mut alo, &mut ahi);
    }
    let (mut blo, mut bhi) = (b.0, b.1);
    if key(blo, s) > key(bhi, s) {
        std::mem::swap(&mut blo, &mut bhi);
    }
    let lo = if key(alo, s) >= key(blo, s) { alo } else { blo };
    let hi = if key(ahi, s) <= key(bhi, s) { ahi } else { bhi };
    match key(lo, s).cmp(&key(hi, s)) {
        Ordering::Less => Crossing::Overlap(lo, hi),
        Ordering::Equal => Crossing::Point(RatPt::new(lo.0 as i128, lo.1 as i128, 1)),
        Ordering::Greater => Crossing::None,
    }
}

/// A squared distance as an exact fraction `num / den` (`den >= 1`).
#[derive(Debug, Clone, Copy)]
pub struct SqDist {
    pub num: u128,
    pub den: u128,
}

/// The 256-bit product of two u128 values, as (high, low) halves.
fn mul_wide(a: u128, b: u128) -> (u128, u128) {
    let mask = u64::MAX as u128;
    let (a0, a1) = (a & mask, a >> 64);
    let (b0, b1) = (b & mask, b >> 64);
    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;
    let mid = (p00 >> 64) + (p01 & mask) + (p10 & mask);
    let lo = (p00 & mask) | (mid << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);
    (hi, lo)
}

impl SqDist {
    /// The squared distance zero.
    pub const ZERO: SqDist = SqDist { num: 0, den: 1 };

    /// Exact comparison with a squared limit `limit2` (a whole number of squared units).
    pub fn cmp_int(&self, limit2: u128) -> Ordering {
        mul_wide(self.num, 1).cmp(&mul_wide(limit2, self.den))
    }

    /// Exact comparison of the distance itself with `d` (database units): `dist < d` iff `Less`.
    pub fn cmp_dist(&self, d: i64) -> Ordering {
        let d = d.unsigned_abs() as u128;
        self.cmp_int(d * d)
    }

    /// True when the squared distance is a whole number.
    pub fn is_int(&self) -> bool {
        self.num.is_multiple_of(self.den)
    }
}

impl PartialEq for SqDist {
    fn eq(&self, o: &SqDist) -> bool {
        self.cmp(o) == Ordering::Equal
    }
}
impl Eq for SqDist {}
impl PartialOrd for SqDist {
    fn partial_cmp(&self, o: &SqDist) -> Option<Ordering> {
        Some(self.cmp(o))
    }
}
impl Ord for SqDist {
    fn cmp(&self, o: &SqDist) -> Ordering {
        mul_wide(self.num, o.den).cmp(&mul_wide(o.num, self.den))
    }
}

/// Squared Euclidean distance from point `p` to the closed segment `s`.
pub fn point_seg_dist2(p: Pt, s: (Pt, Pt)) -> SqDist {
    debug_assert!([p, s.0, s.1].into_iter().all(in_range));
    let l2 = len2(s.0, s.1);
    if l2 == 0 || dot(s.0, s.1, p) <= 0 {
        return SqDist { num: len2(s.0, p), den: 1 };
    }
    if dot(s.1, s.0, p) <= 0 {
        return SqDist { num: len2(s.1, p), den: 1 };
    }
    // the foot of the perpendicular lies inside: distance = |cross| / |s|
    let c = orient(s.0, s.1, p).unsigned_abs();
    SqDist { num: c * c, den: l2 }
}

/// Squared Euclidean distance between the closed segments `a` and `b` (zero when they meet).
pub fn seg_seg_dist2(a: (Pt, Pt), b: (Pt, Pt)) -> SqDist {
    if intersection(a, b) != Crossing::None {
        return SqDist::ZERO;
    }
    [point_seg_dist2(a.0, b), point_seg_dist2(a.1, b), point_seg_dist2(b.0, a), point_seg_dist2(b.1, a)]
        .into_iter()
        .min()
        .unwrap_or(SqDist::ZERO)
}

/// A signed 256-bit product compared: `a * b` against `c * d`.
fn cmp_prod(a: i128, b: i128, c: i128, d: i128) -> Ordering {
    let sign = |x: i128, y: i128| -> i8 {
        if x == 0 || y == 0 {
            0
        } else if (x < 0) == (y < 0) {
            1
        } else {
            -1
        }
    };
    let (sl, sr) = (sign(a, b), sign(c, d));
    if sl != sr {
        return sl.cmp(&sr);
    }
    let (l, r) = (mul_wide(a.unsigned_abs(), b.unsigned_abs()), mul_wide(c.unsigned_abs(), d.unsigned_abs()));
    if sl >= 0 {
        l.cmp(&r)
    } else {
        r.cmp(&l)
    }
}

/// The 256-bit sum of two 256-bit values (high, low); no overflow for the sums used here.
fn add_wide(a: (u128, u128), b: (u128, u128)) -> (u128, u128) {
    let (lo, carry) = a.1.overflowing_add(b.1);
    (a.0 + b.0 + u128::from(carry), lo)
}

/// Is some point of segment `e`, on the closed side `side` of the line through `s` (`side > 0`:
/// left of `s.0 -> s.1`, where [`orient`] is positive; `side < 0`: right), closer than `d` to the
/// segment `s`? Decided exactly.
///
/// This is the one-sided Euclidean measurement of an edge pair: the part of `e` on the measured
/// side of `s` and within `d` of it. Where `e` crosses the line through `s`, the crossing point
/// (generally off the grid) bounds that part; it is kept as a fraction, never rounded.
///
/// The least distance of the clipped part `e'` to `s` is the least of: the distance of each end of
/// `e'` (a whole end point, or the crossing point on the line, whose distance to `s` is along that
/// line), and the distance of each end of `s` to the line of `e` where its foot lies within `e'`.
pub fn near_on_side(e: (Pt, Pt), s: (Pt, Pt), side: i8, d: i64) -> bool {
    near_on_side_lim(e, s, side, d, false)
}

/// [`near_on_side`] with the limit's kind: `incl` true decides `dist <= d` (a tie at exactly `d` is in),
/// false `dist < d`. Decided exactly either way.
pub fn near_on_side_lim(e: (Pt, Pt), s: (Pt, Pt), side: i8, d: i64, incl: bool) -> bool {
    debug_assert!([e.0, e.1, s.0, s.1].into_iter().all(in_range));
    debug_assert!(s.0 != s.1 && e.0 != e.1 && side != 0);
    if d < 0 || (d == 0 && !incl) {
        return false;
    }
    let under = |o: Ordering| o == Ordering::Less || (incl && o == Ordering::Equal);
    let sd = i128::from(side.signum());
    let (r0, r1) = (orient(s.0, s.1, e.0), orient(s.0, s.1, e.1));
    let (in0, in1) = (sd * r0 >= 0, sd * r1 >= 0);
    if !in0 && !in1 {
        return false;
    }
    // every distance in range is under 2^32; a larger limit holds them all
    let du = (d.unsigned_abs() as u128).min(1 << 33);
    let d = du as i64;
    let less = |p: Pt| under(point_seg_dist2(p, s).cmp_dist(d));
    if (in0 && less(e.0)) || (in1 && less(e.1)) {
        return true;
    }
    // the part of e on the side: parameters [lo, hi] along e as fractions (num, den > 0)
    let (lo, hi) = if in0 && in1 {
        ((0i128, 1i128), (1i128, 1i128))
    } else {
        // the crossing with the line through s: t = r0 / (r0 - r1)
        let (mut n, mut q) = (r0, r0 - r1);
        if q < 0 {
            (n, q) = (-n, -q);
        }
        if intersection(e, s) != Crossing::None {
            // the crossing (or an end on the line) lies on s itself: distance zero
            return true;
        }
        // the crossing lies on the line beyond an end of s: its distance to s is to the nearer end,
        // |X - P|^2 = |(e0 - P) q + n (e1 - e0)|^2 / q^2, compared with d^2 in 256 bits
        let (ex, ey) = sub(e.1, e.0);
        let near_end = |p: Pt| {
            let (ox, oy) = sub(e.0, p);
            let (cx, cy) = (ox * q + n * ex, oy * q + n * ey);
            let l = add_wide(mul_wide(cx.unsigned_abs(), cx.unsigned_abs()), mul_wide(cy.unsigned_abs(), cy.unsigned_abs()));
            let r = du * q.unsigned_abs();
            under(l.cmp(&mul_wide(r, r)))
        };
        if near_end(s.0) || near_end(s.1) {
            return true;
        }
        if in0 { ((0, 1), (n, q)) } else { ((n, q), (1, 1)) }
    };
    // an end of s whose foot on e's line lies within [lo, hi]: its distance to that line
    let l2 = len2(e.0, e.1);
    let l2i = l2 as i128;
    for p in [s.0, s.1] {
        let m = dot(e.0, e.1, p);
        let inside = cmp_prod(m, lo.1, lo.0, l2i) != Ordering::Less && cmp_prod(m, hi.1, hi.0, l2i) != Ordering::Greater;
        if inside {
            let c = orient(e.0, e.1, p).unsigned_abs();
            if under(mul_wide(c, c).cmp(&mul_wide(du * du, l2))) {
                return true;
            }
        }
    }
    false
}

/// The coordinate range of [`near_in_strip`]: within it every product there fits its type.
pub const STRIP_LIMIT: i32 = 1 << 26;

/// Is some part of segment `e` (of positive length), on the closed side `side` of the line through
/// `s` and within the band square across `s` (its foot on `s`), closer than `d` to that line? The
/// projection (OPPOSITE) measurement of an edge pair, decided exactly. `None` when a coordinate lies
/// outside `±STRIP_LIMIT`.
///
/// Along `e` the signed distance to the line and the position along `s` are linear, so the points
/// that qualify form one interval of `e`'s parameter, bounded by fractions; the distance is least at
/// one of its ends.
pub fn near_in_strip(e: (Pt, Pt), s: (Pt, Pt), side: i8, d: i64) -> Option<bool> {
    near_in_strip_lim(e, s, side, d, false)
}

/// [`near_in_strip`] with the limit's kind: `incl` true decides `dist <= d`, false `dist < d`.
pub fn near_in_strip_lim(e: (Pt, Pt), s: (Pt, Pt), side: i8, d: i64, incl: bool) -> Option<bool> {
    if [e.0, e.1, s.0, s.1].iter().any(|p| p.0.abs() > STRIP_LIMIT || p.1.abs() > STRIP_LIMIT) {
        return None;
    }
    debug_assert!(s.0 != s.1 && side != 0);
    if d < 0 || (d == 0 && !incl) {
        return Some(false);
    }
    let sd = i128::from(side.signum());
    let (o0, o1) = (sd * orient(s.0, s.1, e.0), sd * orient(s.0, s.1, e.1));
    let (m0, m1) = (dot(s.0, s.1, e.0), dot(s.0, s.1, e.1));
    let l = len2(s.0, s.1) as i128;
    // t in [lo, hi] (fractions num/den, den > 0) where a + b t >= 0 for each constraint
    let (mut lo, mut hi) = ((0i128, 1i128), (1i128, 1i128));
    for (a, b) in [(o0, o1 - o0), (m0, m1 - m0), (l - m0, m0 - m1)] {
        if b == 0 {
            if a < 0 {
                return Some(false);
            }
        } else if b > 0 {
            // t >= -a / b
            let f = (-a, b);
            if f.0 * lo.1 > lo.0 * f.1 {
                lo = f;
            }
        } else {
            // t <= a / -b
            let f = (a, -b);
            if f.0 * hi.1 < hi.0 * f.1 {
                hi = f;
            }
        }
    }
    // a part of positive length: an edge meeting the band only at a point (an end of the band, or the
    // line) is not across it
    if lo.0 * hi.1 >= hi.0 * lo.1 {
        return Some(false);
    }
    // the side distance at t = n / q is (o0 q + n (o1 - o0)) / q / |s|; under d iff its square is under
    // d^2 |s|^2 (both ends are on the side, so the value is not negative)
    let du = (d.unsigned_abs() as u128).min(1 << 30);
    let under = |(n, q): (i128, i128)| {
        let v = (o0 * q + n * (o1 - o0)).unsigned_abs();
        let qq = q.unsigned_abs();
        let o = mul_wide(v, v).cmp(&mul_wide(du * du * (l as u128), qq * qq));
        o == Ordering::Less || (incl && o == Ordering::Equal)
    };
    Some(under(lo) || under(hi))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Rule: orientation is the sign of the cross product, exact at the extremes of the range
    /// (a float cross product of these points rounds to zero).
    #[test]
    fn orientation_is_exact_at_full_range() {
        let a = (-COORD_LIMIT, -COORD_LIMIT);
        let b = (COORD_LIMIT, COORD_LIMIT - 1);
        // c is one unit off the line a-b, far out
        let c = (COORD_LIMIT - 2, COORD_LIMIT - 3);
        assert!(orient(a, b, c) != 0);
        assert_eq!(orient(a, b, c).signum(), -orient(b, a, c).signum());
        assert_eq!(orient((0, 0), (10, 0), (5, 1)), 10);
        assert_eq!(orient((0, 0), (10, 0), (5, -1)), -10);
        assert_eq!(orient((0, 0), (10, 10), (3, 3)), 0);
    }

    /// Rule: two 45-degree lines cross at a half-unit point when the sum of their intercepts is odd;
    /// the crossing is reported exactly and flagged off the grid, never rounded.
    #[test]
    fn crossing_off_the_grid_is_reported_exactly() {
        let a = ((0, 0), (10, 10)); // y = x
        let b = ((0, 3), (10, -7)); // y = 3 - x
        match intersection(a, b) {
            Crossing::Point(p) => {
                assert_eq!((p.x, p.y, p.den), (3, 3, 2)); // (1.5, 1.5)
                assert_eq!(p.on_grid(), None);
            }
            c => panic!("{c:?}"),
        }
        let b2 = ((0, 4), (10, -6)); // y = 4 - x: crosses at (2, 2)
        assert_eq!(intersection(a, b2), Crossing::Point(RatPt { x: 2, y: 2, den: 1 }));
        match intersection(a, b2) {
            Crossing::Point(p) => assert_eq!(p.on_grid(), Some((2, 2))),
            c => panic!("{c:?}"),
        }
    }

    /// Rule: touching at an end point is one point in common; parallel disjoint is none; collinear
    /// overlap is the shared run; collinear end-to-end is the one shared point.
    #[test]
    fn intersection_cases() {
        let a = ((0, 0), (10, 0));
        assert_eq!(intersection(a, ((5, 0), (5, 7))), Crossing::Point(RatPt { x: 5, y: 0, den: 1 }));
        assert_eq!(intersection(a, ((0, 1), (10, 1))), Crossing::None);
        assert_eq!(intersection(a, ((4, 0), (20, 0))), Crossing::Overlap((4, 0), (10, 0)));
        assert_eq!(intersection(a, ((10, 0), (20, 0))), Crossing::Point(RatPt { x: 10, y: 0, den: 1 }));
        assert_eq!(intersection(a, ((11, 0), (20, 0))), Crossing::None);
        // diagonal collinear overlap, reversed direction
        assert_eq!(intersection(((0, 0), (6, 6)), ((9, 9), (3, 3))), Crossing::Overlap((3, 3), (6, 6)));
        // lines cross but the segments do not reach
        assert_eq!(intersection(((0, 0), (2, 2)), ((0, 10), (10, 0))), Crossing::None);
        assert!(on_segment((3, 3), ((0, 0), (6, 6))));
        assert!(!on_segment((7, 7), ((0, 0), (6, 6))));
    }

    /// Rule: a Euclidean `dist < d` is decided exactly. Point (0, 0) to the 45-degree segment
    /// x + y = 10 is 10 / sqrt(2) = 7.0710678...; `< 7.07107` in floats is the wrong place to decide,
    /// the squared fraction 50 / 1 against 49 and 51 is exact.
    #[test]
    fn point_segment_distance_is_exact() {
        let s = ((10, 0), (0, 10));
        let d = point_seg_dist2((0, 0), s);
        assert_eq!(d, SqDist { num: 50, den: 1 });
        assert_eq!(d.cmp_dist(7), Ordering::Greater); // 7.07 > 7
        assert_eq!(d.cmp_dist(8), Ordering::Less);
        // beyond an end: the distance to that end point
        assert_eq!(point_seg_dist2((20, 0), ((0, 0), (10, 0))), SqDist { num: 100, den: 1 });
        // a steep segment: foot inside, squared distance 36^2/(1+9^2*..) exact fraction
        let s2 = ((0, 0), (1, 3));
        let d2 = point_seg_dist2((3, 0), s2); // |cross| = 9, len2 = 10 -> 81/10
        assert_eq!(d2, SqDist { num: 81, den: 10 });
        assert_eq!(d2.cmp_int(8), Ordering::Greater);
        assert_eq!(d2.cmp_int(9), Ordering::Less);
        assert!(!d2.is_int());
    }

    /// Rule: an exact tie (distance exactly d) compares Equal, so `< d` excludes it. At the edge of
    /// the range the squared numerators exceed 2^64: the 256-bit comparison keeps it exact.
    #[test]
    fn distance_ties_and_large_values() {
        // 3-4-5: distance exactly 5
        assert_eq!(point_seg_dist2((3, 4), ((0, 0), (0, -10))).cmp_dist(5), Ordering::Equal);
        let l = COORD_LIMIT;
        let d = point_seg_dist2((l - 2, -l), ((-l, -l), (l, l - 1)));
        let q = d.num / d.den;
        assert!(d.num > u64::MAX as u128, "the numerator is past 64 bits");
        assert_ne!(d.cmp_int(q), Ordering::Less);
        assert_eq!(d.cmp_int(q + 1), Ordering::Less);
        // fractions whose cross products overflow 128 bits: a = 2^63 + 1, b = 2^63 + 2 + 1/(2^63 - 2)
        let a = SqDist { num: (1u128 << 126) - 1, den: (1u128 << 63) - 1 };
        let b = SqDist { num: (1u128 << 126) - 3, den: (1u128 << 63) - 2 };
        assert!(a < b);
        // a pair whose 128-bit products wrap the other way round
        let c = SqDist { num: (1u128 << 126) - 1, den: (1u128 << 63) - 4 };
        let e = SqDist { num: (1u128 << 126) - 12, den: (1u128 << 63) - 1 };
        assert!(c > e);
        assert_eq!(a.cmp_int((1u128 << 63) + 1), Ordering::Equal);
        assert_eq!(mul_wide(u128::MAX, u128::MAX), (u128::MAX - 1, 1));
    }

    /// Rule: segment-to-segment distance is zero when they meet, else the least end-point distance.
    #[test]
    fn segment_segment_distance() {
        assert_eq!(seg_seg_dist2(((0, 0), (10, 10)), ((0, 10), (10, 0))), SqDist::ZERO);
        // two parallel 45-degree segments one diagonal unit apart: squared distance 1/2
        let d = seg_seg_dist2(((0, 0), (10, 10)), ((1, 0), (11, 10)));
        assert_eq!(d, SqDist { num: 1, den: 2 });
        assert_eq!(d.cmp_dist(1), Ordering::Less);
        // end to end
        assert_eq!(seg_seg_dist2(((0, 0), (1, 0)), ((4, 4), (9, 9))), SqDist { num: 25, den: 1 });
    }

    /// Rule: the one-sided measurement takes only the part of `e` on the measured side of `s`, and
    /// decides `< d` exactly, including where `e` crosses the line through `s` off the grid.
    #[test]
    fn near_on_side_cases() {
        let s = ((0, 0), (10, 0)); // left (side +1) is y > 0
        // parallel above, gap 3
        assert!(near_on_side(((0, 3), (10, 3)), s, 1, 4));
        assert!(!near_on_side(((0, 3), (10, 3)), s, 1, 3), "a tie is not under the limit");
        assert!(!near_on_side(((0, 3), (10, 3)), s, -1, 100), "wholly on the other side");
        // 45-degree edge from below the line to above, crossing it at x = 13 (beyond s's end):
        // only the part above counts; its nearest point to s is the crossing, 3 from (10, 0)
        let e = ((12, -1), (16, 3));
        assert!(!near_on_side(e, s, 1, 3));
        assert!(near_on_side(e, s, 1, 4));
        // the same edge measured on the lower side: the end (12, -1) is sqrt(5) away
        assert!(near_on_side(e, s, -1, 3));
        assert!(!near_on_side(e, s, -1, 2));
        // crossing off the grid at x = 10.5: distance 1/2 from (10, 0)
        let e2 = ((10, -1), (11, 1));
        assert!(near_on_side(e2, s, 1, 1));
        // an end of s whose foot on e's line lies inside the part: (100, 0) to the line x + y = 160 is
        // 60 / sqrt(2) = 42.43, nearer than either end of e (44.7 and 60)
        let (s4, e4) = (((0, 0), (100, 0)), ((120, 40), (160, 0)));
        assert!(near_on_side(e4, s4, 1, 43));
        assert!(!near_on_side(e4, s4, 1, 42));
    }

    /// Rule (`EXT/INT ... <= d`, HRP_O_1 and DEUPAD_R_7 of the ICsprout deck): an inclusive limit takes in a
    /// pair at exactly `d`, which `< d` leaves out; everything nearer or farther is decided as before. Ties on
    /// a whole distance (parallel at 3) and on a 3-4-5 corner (an end of `e` 5 from an end of `s`).
    #[test]
    fn inclusive_limit_takes_in_the_tie() {
        let s = ((0, 0), (10, 0));
        let par = ((0, 3), (10, 3));
        assert!(!near_on_side(par, s, 1, 3));
        assert!(near_on_side_lim(par, s, 1, 3, true));
        assert!(!near_on_side_lim(par, s, 1, 2, true));
        assert!(near_on_side_lim(par, s, 1, 4, false));
        // below the line (right side): (-3, -4) is 5 from (0, 0)
        let e = ((-3, -4), (-6, -8));
        assert!(!near_on_side(e, s, -1, 5));
        assert!(near_on_side_lim(e, s, -1, 5, true));
        assert!(!near_on_side_lim(e, s, -1, 4, true));
        // a crossing beyond the end of s, 3 from (10, 0): a tie through the 256-bit product
        let c = ((12, -1), (16, 3));
        assert!(!near_on_side(c, s, 1, 3));
        assert!(near_on_side_lim(c, s, 1, 3, true));
        // an end of s whose foot falls inside e: (100, 0) to x + y = 160 is 42.43, no whole tie either way
        assert!(near_on_side_lim(((120, 40), (160, 0)), ((0, 0), (100, 0)), 1, 43, true));
        assert!(!near_on_side_lim(((120, 40), (160, 0)), ((0, 0), (100, 0)), 1, 42, true));
        // a vertical pair 7 apart, measured on the left of a downward s (the +x side)
        assert!(near_on_side_lim(((17, -5), (17, 5)), ((10, 5), (10, -5)), 1, 7, true));
        assert!(!near_on_side(((17, -5), (17, 5)), ((10, 5), (10, -5)), 1, 7));
        // projection: parallel above at 3, and the 45-degree edge entering the band at y = 3
        assert_eq!(near_in_strip(((5, 3), (20, 3)), s, 1, 3), Some(false));
        assert_eq!(near_in_strip_lim(((5, 3), (20, 3)), s, 1, 3, true), Some(true));
        assert_eq!(near_in_strip_lim(((5, 3), (20, 3)), s, 1, 2, true), Some(false));
        assert_eq!(near_in_strip_lim(((12, 1), (6, 7)), s, 1, 3, true), Some(true));
        assert_eq!(near_in_strip_lim(((12, 1), (6, 7)), s, 1, 2, true), Some(false));
        // a limit of 0: only a touch, and only when inclusive
        assert!(near_on_side_lim(((5, 0), (5, 4)), s, 1, 0, true));
        assert!(!near_on_side(((5, 0), (5, 4)), s, 1, 0));
    }

    /// Rule (oracle): against a dense float search over the clipped part, on random small segments,
    /// wherever the float answer is not within 1e-6 of the limit.
    #[test]
    fn near_on_side_matches_a_float_search() {
        let mut x: u64 = 0x9e3779b97f4a7c15;
        let mut rnd = |n: i32| -> i32 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x % (2 * n as u64 + 1)) as i32 - n
        };
        let (mut checked, mut ties) = (0, 0);
        for _ in 0..20000 {
            let s = ((rnd(12), rnd(12)), (rnd(12), rnd(12)));
            let e = ((rnd(12), rnd(12)), (rnd(12), rnd(12)));
            if s.0 == s.1 || e.0 == e.1 {
                continue;
            }
            let side: i8 = if rnd(1) >= 0 { 1 } else { -1 };
            let d = i64::from(rnd(8).abs() + 1);
            let f = |p: (f64, f64)| -> f64 { (side as f64) * ((s.1 .0 - s.0 .0) as f64 * (p.1 - s.0 .1 as f64) - (s.1 .1 - s.0 .1) as f64 * (p.0 - s.0 .0 as f64)) };
            let dist = |p: (f64, f64)| -> f64 {
                let (ax, ay, bx, by) = (s.0 .0 as f64, s.0 .1 as f64, s.1 .0 as f64, s.1 .1 as f64);
                let t = (((p.0 - ax) * (bx - ax) + (p.1 - ay) * (by - ay)) / ((bx - ax).powi(2) + (by - ay).powi(2))).clamp(0.0, 1.0);
                ((p.0 - ax - t * (bx - ax)).powi(2) + (p.1 - ay - t * (by - ay)).powi(2)).sqrt()
            };
            let at = |t: f64| (e.0 .0 as f64 + t * (e.1 .0 - e.0 .0) as f64, e.0 .1 as f64 + t * (e.1 .1 - e.0 .1) as f64);
            let (f0, f1) = (f(at(0.0)), f(at(1.0)));
            let (lo, hi) = match (f0 >= 0.0, f1 >= 0.0) {
                (true, true) => (0.0, 1.0),
                (false, false) => (1.0, 0.0),
                (true, false) => (0.0, f0 / (f0 - f1)),
                (false, true) => (f0 / (f0 - f1), 1.0),
            };
            let best = if lo > hi {
                f64::INFINITY
            } else {
                // the distance is convex along e: ternary search, then the ends
                let (mut a, mut b) = (lo, hi);
                for _ in 0..200 {
                    let (m1, m2) = (a + (b - a) / 3.0, b - (b - a) / 3.0);
                    if dist(at(m1)) <= dist(at(m2)) {
                        b = m2;
                    } else {
                        a = m1;
                    }
                }
                dist(at(a)).min(dist(at(lo))).min(dist(at(hi)))
            };
            if lo <= hi && (f0 == 0.0 || f1 == 0.0) && best.is_infinite() {
                continue;
            }
            if (best - d as f64).abs() < 1e-6 {
                // a tie (small coordinates: the squared distance is a fraction of small denominator, so this
                // close is equal): `<= d` takes it in, `< d` does not
                assert!(near_on_side_lim(e, s, side, d, true) && !near_on_side(e, s, side, d), "tie: e {e:?} s {s:?} side {side} d {d}");
                ties += 1;
                continue;
            }
            assert_eq!(near_on_side(e, s, side, d), best < d as f64, "e {e:?} s {s:?} side {side} d {d} best {best}");
            assert_eq!(near_on_side_lim(e, s, side, d, true), best < d as f64, "<=: e {e:?} s {s:?} side {side} d {d} best {best}");
            checked += 1;
        }
        assert!(checked > 10000, "{checked}");
        assert!(ties > 20, "{ties}");
    }

    /// Rule: products of 128-bit values compare exactly in 256 bits, signs included.
    #[test]
    fn signed_wide_products() {
        let big = 1i128 << 100;
        assert_eq!(cmp_prod(big, big, big - 1, big + 1), Ordering::Greater);
        assert_eq!(cmp_prod(-big, big, big - 1, -(big + 1)), Ordering::Less);
        assert_eq!(cmp_prod(0, 5, -1, 1), Ordering::Greater);
        assert_eq!(add_wide((0, u128::MAX), (0, 1)), (1, 0));
    }

    /// Rule: the projection measurement takes only the part of `e` square across `s` and on its side:
    /// a 45-degree edge whose near end lies past the end of `s` is measured where it enters the band.
    #[test]
    fn near_in_strip_cases() {
        let s = ((0, 0), (10, 0));
        // parallel above, gap 3, overlapping the band
        assert_eq!(near_in_strip(((5, 3), (20, 3)), s, 1, 4), Some(true));
        assert_eq!(near_in_strip(((5, 3), (20, 3)), s, 1, 3), Some(false));
        // wholly past the end of s: outside the band
        assert_eq!(near_in_strip(((11, 1), (20, 1)), s, 1, 100), Some(false));
        // rising from (12, 1) to (6, 7): it enters the band at x = 10, y = 3 (distance 3)
        let e = ((12, 1), (6, 7));
        assert_eq!(near_in_strip(e, s, 1, 3), Some(false));
        assert_eq!(near_in_strip(e, s, 1, 4), Some(true));
        // on the other side nothing
        assert_eq!(near_in_strip(e, s, -1, 100), Some(false));
        // entering the band at a third of a unit: (31, 3) to (1, 33) crosses x = 10 at y = 24
        assert_eq!(near_in_strip(((31, 3), (1, 33)), s, 1, 24), Some(false));
        assert_eq!(near_in_strip(((31, 3), (1, 33)), s, 1, 25), Some(true));
        assert_eq!(near_in_strip(((0, 0), (1, STRIP_LIMIT + 1)), s, 1, 1), None);
        // parallel, meeting the band only at its end (x = 10): no run across
        assert_eq!(near_in_strip(((10, 2), (20, 2)), s, 1, 5), Some(false));
        assert_eq!(near_in_strip(((9, 2), (20, 2)), s, 1, 5), Some(true));
    }

    /// Rule (oracle): against a float scan of the band, on random small segments, away from ties.
    #[test]
    fn near_in_strip_matches_a_float_scan() {
        let mut x: u64 = 0x5851f42d4c957f2d;
        let mut rnd = |n: i32| -> i32 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            (x % (2 * n as u64 + 1)) as i32 - n
        };
        let mut checked = 0;
        for _ in 0..20000 {
            let (s, e) = (((rnd(12), rnd(12)), (rnd(12), rnd(12))), ((rnd(12), rnd(12)), (rnd(12), rnd(12))));
            if s.0 == s.1 || e.0 == e.1 {
                continue;
            }
            let side: i8 = if rnd(1) >= 0 { 1 } else { -1 };
            let d = i64::from(rnd(8).abs() + 1);
            let (sx, sy) = ((s.1 .0 - s.0 .0) as f64, (s.1 .1 - s.0 .1) as f64);
            let l = (sx * sx + sy * sy).sqrt();
            let mut best = f64::INFINITY;
            let mut near_edge = false;
            for k in 0..=4000 {
                let t = k as f64 / 4000.0;
                let (px, py) = (e.0 .0 as f64 + t * (e.1 .0 - e.0 .0) as f64, e.0 .1 as f64 + t * (e.1 .1 - e.0 .1) as f64);
                let o = side as f64 * (sx * (py - s.0 .1 as f64) - sy * (px - s.0 .0 as f64)) / l;
                let m = ((px - s.0 .0 as f64) * sx + (py - s.0 .1 as f64) * sy) / (l * l);
                if o.abs() < 1e-3 || m.abs() < 1e-3 || (m - 1.0).abs() < 1e-3 {
                    near_edge = true;
                }
                if o >= 0.0 && (0.0..=1.0).contains(&m) {
                    best = best.min(o);
                }
            }
            if near_edge || (best - d as f64).abs() < 0.05 {
                continue;
            }
            assert_eq!(near_in_strip(e, s, side, d), Some(best < d as f64), "e {e:?} s {s:?} side {side} d {d} best {best}");
            assert_eq!(near_in_strip_lim(e, s, side, d, true), Some(best < d as f64), "<=: e {e:?} s {s:?} side {side} d {d} best {best}");
            checked += 1;
        }
        assert!(checked > 5000, "{checked}");
    }
}
