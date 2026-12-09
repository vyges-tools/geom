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
}
