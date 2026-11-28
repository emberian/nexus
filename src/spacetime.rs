//! Relativistic geometry in (1+3)-dimensional Minkowski spacetime (c = 1, years & light-years).
//!
//! Scalar geometry and outward-rounded enclosures for inertial and accelerated trajectories.

/// Astronomical units per light-year (IAU exact definitions: c * Julian year / AU).
pub const AU_PER_LY: f64 = 63_241.077_084_266_28;
/// Days per Julian year.
pub const DAYS_PER_YEAR: f64 = 365.25;
/// Standard Earth gravity in ly / yr^2 (9.80665 m/s^2 * Julian_year / c).
pub const ONE_G_LY_PER_YR2: f64 = 1.032_275_537_913_679;
/// Orion's Arm modified Morris-Thorne-Kuhfittig Transition mouth radius (327 AU in ly).
pub const OA_MOUTH_RADIUS_LY: f64 = 327.0 / AU_PER_LY;
/// Equal-mass energetic chain-collapse distance (327/2 * sqrt(70) = 1367.94 AU; 1382 AU rounded).
pub const OA_CHAIN_COLLAPSE_EQUAL_MASS_LY: f64 = 1_367.939_143_383_213_6 / AU_PER_LY;

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Vec3(pub [f64; 3]);

impl Vec3 {
    pub const ZERO: Self = Self([0.0, 0.0, 0.0]);

    #[inline]
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self([x, y, z])
    }

    #[inline]
    pub fn add(self, rhs: Self) -> Self {
        Self([
            self.0[0] + rhs.0[0],
            self.0[1] + rhs.0[1],
            self.0[2] + rhs.0[2],
        ])
    }

    #[inline]
    pub fn sub(self, rhs: Self) -> Self {
        Self([
            self.0[0] - rhs.0[0],
            self.0[1] - rhs.0[1],
            self.0[2] - rhs.0[2],
        ])
    }

    #[inline]
    pub fn scale(self, s: f64) -> Self {
        Self([self.0[0] * s, self.0[1] * s, self.0[2] * s])
    }

    #[inline]
    pub fn dot(self, rhs: Self) -> f64 {
        self.0[0] * rhs.0[0] + self.0[1] * rhs.0[1] + self.0[2] * rhs.0[2]
    }

    #[inline]
    pub fn norm_sq(self) -> f64 {
        self.dot(self)
    }

    #[inline]
    pub fn norm(self) -> f64 {
        self.0[0].hypot(self.0[1]).hypot(self.0[2])
    }

    #[inline]
    pub fn dist(self, other: Self) -> f64 {
        self.sub(other).norm()
    }
}

/// Spacetime event p = (t, x) in R^{1,3} with metric signature (-, +, +, +) and c = 1.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Event4 {
    pub t: f64,
    pub x: Vec3,
}

impl Event4 {
    #[inline]
    pub const fn new(t: f64, x: Vec3) -> Self {
        Self { t, x }
    }

    /// Minkowski inner product η(a, b) = -a^0 b^0 + a · b.
    #[inline]
    pub fn minkowski_dot(self, rhs: Self) -> f64 {
        -self.t * rhs.t + self.x.dot(rhs.x)
    }

    /// Displacement 4-vector self - origin.
    #[inline]
    pub fn sub(self, origin: Self) -> Self {
        Self {
            t: self.t - origin.t,
            x: self.x.sub(origin.x),
        }
    }

    /// Numerically stable invariant interval squared η(self - origin, self - origin)
    /// evaluated by pairing `Δt` against the largest spatial component `|Δx_k|` first:
    /// `(|Δx_k| - Δt)(|Δx_k| + Δt) + sum_{j != k} Δx_j^2`, retaining full 53-bit precision
    /// even when `|Δx_k| ≈ |Δt| >> |Δx_perp|`.
    #[inline]
    pub fn interval_sq_from(self, origin: Self) -> f64 {
        let dt = self.t - origin.t;
        let dx = self.x.sub(origin.x).0;
        let ax = [dx[0].abs(), dx[1].abs(), dx[2].abs()];
        let (k, max_c) = if ax[0] >= ax[1] && ax[0] >= ax[2] {
            (0, ax[0])
        } else if ax[1] >= ax[2] {
            (1, ax[1])
        } else {
            (2, ax[2])
        };
        let mut perp_sq = 0.0;
        for (idx, &c) in ax.iter().enumerate() {
            if idx != k {
                perp_sq += c * c;
            }
        }
        (max_c - dt) * (max_c + dt) + perp_sq
    }

    /// Chronological precedence `self ≪ other`: `other.t - self.t > ‖other.x - self.x‖`.
    #[inline]
    pub fn chronologically_precedes(self, other: Self) -> bool {
        (other.t - self.t) - self.x.dist(other.x) > 0.0
    }

    /// Causal precedence `self ≺ other` (or equal if `allow_equal`).
    #[inline]
    pub fn causally_precedes(self, other: Self, tol: f64) -> bool {
        (other.t - self.t) - self.x.dist(other.x) >= -tol
    }

    /// Exact 3D orthochronous Lorentz boost to a frame moving with 3-velocity `vel` (‖vel‖ < 1)
    /// relative to the current frame:
    ///   t' = γ (t - v · x)
    ///   x' = x + (γ^2 / (γ + 1) * (v · x) - γ t) v
    /// Uses γ^2 / (γ + 1) = (γ - 1) / v^2 so v = 0 has no 0/0 singularity.
    pub fn boost(self, vel: Vec3) -> Self {
        let gamma = lorentz_factor(vel);
        let vx = vel.dot(self.x);
        let t_prime = gamma * (self.t - vx);
        let coeff = (gamma * gamma / (gamma + 1.0)) * vx - gamma * self.t;
        let x_prime = self.x.add(vel.scale(coeff));
        Self {
            t: t_prime,
            x: x_prime,
        }
    }
}

/// Inertial timelike worldline γ(τ) = p0 + (γ τ, γ v τ) parameterized by proper time τ.
#[derive(Clone, Copy, Debug)]
pub struct InertialRay {
    pub p0: Event4,
    pub vel: Vec3,
    pub gamma: f64,
}

impl InertialRay {
    pub fn new(p0: Event4, vel: Vec3) -> Self {
        let gamma = lorentz_factor(vel);
        Self { p0, vel, gamma }
    }

    #[inline]
    pub fn event_at(&self, tau: f64) -> Event4 {
        Event4 {
            t: self.p0.t + self.gamma * tau,
            x: self.p0.x.add(self.vel.scale(self.gamma * tau)),
        }
    }

    /// Exact earliest causal arrival proper time `T_u(src)` (CHRONOLOGY.md Lemma 1(4)):
    /// unique root τ' of `t_u(τ') - src.t = ‖x_u(τ') - src.x‖`.
    ///
    /// Uses two cancellation-free identities:
    /// 1. `d_rest = sqrt(η(w, Δ)^2 + η(Δ, Δ)) = sqrt(‖r‖^2 + γ^2 (v · r)^2)` where `r = Δx - v Δt`.
    /// 2. When `-η(w, Δ) < 0` (source in the past of `p0`), rationalizes
    ///    `-a + sqrt(a^2 + η(Δ, Δ)) = (‖Δx‖ - Δt)(‖Δx‖ + Δt) / (a + d_rest)`.
    pub fn earliest_causal_arrival(&self, src: Event4) -> f64 {
        let dt = src.t - self.p0.t;
        let dx = src.x.sub(self.p0.x);
        // -η(w, Δ) = γ (Δt - v · Δx), which is Δt' in the ray's rest frame.
        let dt_rest = self.gamma * (dt - self.vel.dot(dx));
        // Spatial separation in the ray's rest frame via sum-of-squares vector identity:
        let r = dx.sub(self.vel.scale(dt));
        let vr = self.vel.dot(r);
        let d_rest = (r.norm_sq() + (self.gamma * vr) * (self.gamma * vr)).sqrt();

        if dt_rest >= 0.0 {
            dt_rest + d_rest
        } else {
            let a = -dt_rest; // a > 0
            let denom = a + d_rest;
            if denom == 0.0 {
                0.0
            } else {
                src.interval_sq_from(self.p0) / denom
            }
        }
    }

    /// Exact latest causal emission proper time `L_u(obs) = sup { τ : γ_u(τ) ⪯ obs }`
    /// (past-light-cone intersection of `obs` with this inertial worldline):
    /// unique root τ of `obs.t - t_u(τ) = ‖obs.x - x_u(τ)‖`.
    /// In the ray's rest frame this is `dt_rest - d_rest`, rationalized when `dt_rest > 0`
    /// as `-η(Δ, Δ) / (dt_rest + d_rest)` to prevent cancellation near the future null cone.
    pub fn latest_causal_emission(&self, obs: Event4) -> f64 {
        let dt = obs.t - self.p0.t;
        let dx = obs.x.sub(self.p0.x);
        let dt_rest = self.gamma * (dt - self.vel.dot(dx));
        let r = dx.sub(self.vel.scale(dt));
        let vr = self.vel.dot(r);
        let d_rest = (r.norm_sq() + (self.gamma * vr) * (self.gamma * vr)).sqrt();

        if dt_rest <= 0.0 {
            dt_rest - d_rest
        } else {
            let denom = dt_rest + d_rest;
            if denom == 0.0 {
                0.0
            } else {
                -obs.interval_sq_from(self.p0) / denom
            }
        }
    }
}

/// Clock-lag slope κ(β) = (1 - sqrt(1 - β^2)) / β = β / (1 + sqrt(1 - β^2)) ∈ [0, 1)
/// induced per unit distance when one mouth travels at cruise speed β ∈ [0, 1).
#[inline]
pub fn linelayer_shift_per_ly(beta: f64) -> f64 {
    assert!((0.0..1.0).contains(&beta), "invalid linelayer speed beta = {beta}");
    beta / (1.0 + (1.0 - beta * beta).sqrt())
}

/// Exact inverse β(κ) = 2κ / (1 + κ^2) giving the one-sided cruise speed required to
/// induce clock shift κ * D across distance D.
#[inline]
pub fn linelayer_speed_for_slope(kappa: f64) -> f64 {
    assert!((0.0..1.0).contains(&kappa), "invalid foliation slope kappa = {kappa}");
    (2.0 * kappa) / (1.0 + kappa * kappa)
}

/// Relativistic midpoint-flip brachistochrone (accelerate at `accel_g` for D/2, decelerate
/// at `accel_g` for D/2, starting and ending at rest). Returns `(coord_time_yr, proper_time_yr)`.
pub fn brachistochrone_transit(distance_ly: f64, accel_g: f64) -> (f64, f64) {
    assert!(distance_ly >= 0.0 && accel_g > 0.0);
    if distance_ly == 0.0 {
        return (0.0, 0.0);
    }
    let a = accel_g * ONE_G_LY_PER_YR2;
    let half_d = 0.5 * distance_ly;
    // cosh(a τ_half) = 1 + a * half_d, sinh(a τ_half) = sqrt((a * half_d)^2 + 2 a * half_d)
    let u = a * half_d;
    let sinh_val = (u * (u + 2.0)).sqrt();
    let tau_half = (1.0 + u + sinh_val).ln() / a;
    let t_half = sinh_val / a;
    (2.0 * t_half, 2.0 * tau_half)
}

/// Bounds `lo <= hi` on a quantity that is either a real number or "never"
/// (`+infinity`, used for a missed lifetime). Use `new` or `point` to establish
/// the invariant. All arithmetic is IEEE Std 1788.1 set-based interval
/// arithmetic from the `maryada` crate: `+ - * /`, `square` and `sqrt` return
/// the tightest binary64 enclosure (exact integer dyadic kernels rounded once
/// in the required direction, with no floating-point rounding mode and no
/// one-ulp widening), `sinh` and `cosh` return a valid enclosure. The same
/// code runs on native targets and on `wasm32-unknown-unknown`.
///
/// An endpoint at infinity stands for an unbounded set of reals, so the
/// sentinel `[+inf, +inf]` enters arithmetic as `[f64::MAX, +inf]`. Division
/// by the exact zero interval, which has no real value, returns the whole line.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interval {
    pub lo: f64,
    pub hi: f64,
}

impl Interval {
    pub const WHOLE: Self = Self {
        lo: f64::NEG_INFINITY,
        hi: f64::INFINITY,
    };
    pub fn new(lo: f64, hi: f64) -> Self {
        assert!(lo <= hi, "invalid interval endpoints");
        Self { lo, hi }
    }
    pub fn point(x: f64) -> Self {
        Self::new(x, x)
    }
    /// Tightest enclosure of an exact rational by adjacent or equal binary64 values.
    pub fn enclosing_rational(exact: &num_rational::BigRational) -> Self {
        use num_rational::BigRational;
        use num_traits::ToPrimitive;
        let nearest = exact.to_f64().expect("finite rational");
        match BigRational::from_float(nearest)
            .expect("finite rational")
            .cmp(exact)
        {
            std::cmp::Ordering::Less => Self::new(nearest, nearest.next_up()),
            std::cmp::Ordering::Equal => Self::point(nearest),
            std::cmp::Ordering::Greater => Self::new(nearest.next_down(), nearest),
        }
    }
    fn real(self) -> maryada::Interval {
        maryada::Interval::try_new(self.lo.min(f64::MAX), self.hi.max(-f64::MAX))
            .expect("ordered non-NaN endpoints")
    }
    fn enclosing(set: maryada::Interval) -> Self {
        if maryada::is_empty(set) {
            Self::WHOLE
        } else {
            Self {
                lo: maryada::inf(set),
                hi: maryada::sup(set),
            }
        }
    }
    pub fn contains(self, x: f64) -> bool {
        self.lo <= x && x <= self.hi
    }
    pub fn hull(self, rhs: Self) -> Self {
        Self {
            lo: self.lo.min(rhs.lo),
            hi: self.hi.max(rhs.hi),
        }
    }
    pub fn intersect(self, rhs: Self) -> Option<Self> {
        let lo = self.lo.max(rhs.lo);
        let hi = self.hi.min(rhs.hi);
        (lo <= hi).then_some(Self { lo, hi })
    }
    fn abs(self) -> Self {
        Self::enclosing(maryada::abs(self.real()))
    }
    pub fn square(self) -> Self {
        Self::enclosing(maryada::sqr(self.real()))
    }
    /// Range on the nonnegative part of the input. Caller must supply an interval
    /// meeting that domain.
    pub fn sqrt(self) -> Self {
        assert!(self.hi >= 0.0, "square root outside its real domain");
        Self::enclosing(maryada::sqrt(self.real()))
    }
    pub fn sinh(self) -> Self {
        Self::enclosing(maryada::sinh(self.real()))
    }
    pub fn cosh(self) -> Self {
        Self::enclosing(maryada::cosh(self.real()))
    }
}

impl std::ops::Add for Interval {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::enclosing(maryada::add(self.real(), rhs.real()))
    }
}
impl std::ops::Sub for Interval {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::enclosing(maryada::sub(self.real(), rhs.real()))
    }
}
impl std::ops::Neg for Interval {
    type Output = Self;
    fn neg(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }
}
impl std::ops::Mul for Interval {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::enclosing(maryada::mul(self.real(), rhs.real()))
    }
}
impl std::ops::Div for Interval {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        Self::enclosing(maryada::div(self.real(), rhs.real()))
    }
}

/// Enclose sum_{k>=0} z^(2k)/(2k+order)! for |z| <= 1/2 and order 0, 1, 2.
/// Each successive nonnegative term is at most 1/8 of the previous one.
/// After eight terms the remaining tail is smaller than twice its first term.
/// Orders 1 and 2 are sinh(z)/z and (cosh(z)-1)/z^2 without the cancellation
/// that dividing the library's sinh and cosh by a small z would incur.
fn hyperbolic_series(z: Interval, order: u32) -> Interval {
    let zz = z.square();
    let mut term = Interval::point(if order == 2 { 0.5 } else { 1.0 });
    let mut sum = term;
    for k in 1..=8 {
        let n = 2 * k + order;
        term = term * zz / Interval::point(f64::from(n * (n - 1)));
        if k < 8 {
            sum = sum + term;
        }
    }
    let remainder = Interval::point(2.0) * term;
    sum + Interval::new(0.0, remainder.hi)
}

/// Cartesian enclosure of a set of spacetime events.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IntervalEvent {
    pub t: Interval,
    pub x: [Interval; 3],
}

fn dot_box(x: [Interval; 3], y: [Interval; 3]) -> Interval {
    x[0] * y[0] + x[1] * y[1] + x[2] * y[2]
}

fn norm_sq_box(x: [Interval; 3]) -> Interval {
    x[0].square() + x[1].square() + x[2].square()
}

impl IntervalEvent {
    pub fn from_event(event: Event4) -> Self {
        Self {
            t: Interval::point(event.t),
            x: event.x.0.map(Interval::point),
        }
    }
    fn scale(self, s: Interval) -> Self {
        Self {
            t: self.t * s,
            x: self.x.map(|x| x * s),
        }
    }
    pub fn hull(self, rhs: Self) -> Self {
        Self {
            t: self.t.hull(rhs.t),
            x: std::array::from_fn(|i| self.x[i].hull(rhs.x[i])),
        }
    }
    /// Positive values put the receiver strictly inside the future light cone of the source.
    pub fn cone_margin_from(self, source: Self) -> Interval {
        let delta = self - source;
        delta.t - norm_sq_box(delta.x).sqrt()
    }
}

impl std::ops::Add for IntervalEvent {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self {
            t: self.t + rhs.t,
            x: std::array::from_fn(|i| self.x[i] + rhs.x[i]),
        }
    }
}
impl std::ops::Sub for IntervalEvent {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self {
            t: self.t - rhs.t,
            x: std::array::from_fn(|i| self.x[i] - rhs.x[i]),
        }
    }
}

/// Gap to the light-speed boundary for the exact dyadic input. Recover a
/// near-cancelling sum of squares with rationals only when sign or precision
/// would otherwise be lost.
fn speed_gap(vel: Vec3) -> Interval {
    use num_rational::BigRational;
    use num_traits::One;
    let gap = Interval::point(1.0) - norm_sq_box(vel.0.map(Interval::point));
    if gap.lo > 1e-8 || gap.hi < 0.0 {
        return gap;
    }
    let exact = vel.0.into_iter().fold(BigRational::one(), |r, v| {
        let x = BigRational::from_float(v).expect("finite velocity");
        r - &x * &x
    });
    Interval::enclosing_rational(&exact)
}

fn gamma_box(vel: Vec3) -> Interval {
    Interval::point(1.0) / speed_gap(vel).sqrt()
}

/// Receiver's future null-cone intersection, in proper time relative to its
/// origin on the complete inertial line. Both input event boxes may enclose
/// rounding error from earlier legs. Clip to a finite segment in the caller.
pub fn inertial_arrival_offset(
    vel: Vec3,
    origin: IntervalEvent,
    source: IntervalEvent,
) -> Interval {
    let delta = source - origin;
    let v = vel.0.map(Interval::point);
    let gamma = gamma_box(vel);
    let dt_rest = gamma * (delta.t - dot_box(v, delta.x));
    let r = std::array::from_fn(|i| delta.x[i] - v[i] * delta.t);
    let distance = (norm_sq_box(r) + (gamma * dot_box(v, r)).square()).sqrt();
    dt_rest + distance
}

/// Motion starting with lab three-velocity `vel`. Rindler acceleration has
/// constant proper magnitude (ly/yr²); its direction is specified in the
/// initial comoving frame obtained by the rotation-free boost from the lab.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum WorldlineSegmentKind {
    Inertial,
    Rindler {
        proper_accel: f64,
        rest_direction: Vec3,
    },
}

fn axis_scale(n: Vec3) -> f64 {
    n.0.into_iter().map(f64::abs).fold(0.0, f64::max)
}

fn lorentz_factor(vel: Vec3) -> f64 {
    let gap = 1.0 - vel.norm_sq();
    if gap > 1e-8 {
        return 1.0 / gap.sqrt();
    }
    assert!(vel.0.into_iter().all(f64::is_finite), "nonfinite velocity");
    let exact_gap = speed_gap(vel);
    assert!(exact_gap.lo > 0.0, "velocity must be strictly subluminal");
    let g = Interval::point(1.0) / exact_gap.sqrt();
    0.5 * g.lo + 0.5 * g.hi
}

fn tangent(vel: Vec3) -> Event4 {
    let gamma = lorentz_factor(vel);
    Event4::new(gamma, vel.scale(gamma))
}

/// Boost the rest-frame four-vector (0,n) into the lab.
fn unit_normal(vel: Vec3, gamma: f64, direction: Vec3) -> Event4 {
    let scaled = Vec3(direction.0.map(|c| c / axis_scale(direction)));
    let n = scaled.scale(1.0 / scaled.norm());
    let time = gamma * vel.dot(n);
    Event4::new(time, n.add(vel.scale(time * (gamma / (gamma + 1.0)))))
}

impl WorldlineSegmentKind {
    pub fn is_valid(self, vel: Vec3) -> bool {
        if !vel.0.into_iter().all(f64::is_finite) || speed_gap(vel).lo <= 0.0 {
            return false;
        }
        match self {
            Self::Inertial => true,
            Self::Rindler {
                proper_accel,
                rest_direction,
            } => {
                proper_accel.is_finite()
                    && proper_accel > 0.0
                    && rest_direction.0.into_iter().all(f64::is_finite)
                    && axis_scale(rest_direction) > 0.0
            }
        }
    }

    /// Coordinate displacement at local proper time. Use the enclosure variant for certificates.
    pub fn displacement(self, vel: Vec3, dtau: f64) -> Event4 {
        let u = tangent(vel);
        match self {
            Self::Inertial => Event4::new(u.t * dtau, u.x.scale(dtau)),
            Self::Rindler {
                proper_accel: a,
                rest_direction,
            } => {
                let n = unit_normal(vel, u.t, rest_direction);
                let z = a * dtau;
                let (du, dn) = if z == 0.0 {
                    (dtau, 0.0)
                } else {
                    // The half-angle form avoids subtracting nearly equal coshes.
                    let half = (0.5 * z).sinh();
                    (dtau * (z.sinh() / z), dtau * (2.0 * half / z) * half)
                };
                Event4::new(u.t * du + n.t * dn, u.x.scale(du).add(n.x.scale(dn)))
            }
        }
    }

    pub fn velocity_at(self, vel: Vec3, dtau: f64) -> (f64, Vec3) {
        let u = tangent(vel);
        match self {
            Self::Inertial => (u.t, vel),
            Self::Rindler {
                proper_accel,
                rest_direction,
            } => {
                let n = unit_normal(vel, u.t, rest_direction);
                let z = proper_accel * dtau;
                let (s, c) = (z.sinh(), z.cosh());
                let g = u.t * c + n.t * s;
                (g, u.x.scale(c).add(n.x.scale(s)).scale(1.0 / g))
            }
        }
    }

    /// Re-express the rest-frame direction after boosting the lab by `boost`.
    pub fn boosted(self, vel: Vec3, boost: Vec3) -> Self {
        match self {
            Self::Inertial => Self::Inertial,
            Self::Rindler {
                proper_accel,
                rest_direction,
            } => {
                let u = tangent(vel);
                let n_b = unit_normal(vel, u.t, rest_direction).boost(boost);
                let u_b = u.boost(boost);
                let rest_direction = n_b.x.sub(u_b.x.scale(n_b.t / (1.0 + u_b.t)));
                Self::Rindler {
                    proper_accel,
                    rest_direction,
                }
            }
        }
    }

    /// Worldline displacement with interval inputs. U is the lab four-velocity
    /// and N the boosted rest direction. Integrating U cosh(aτ) + N sinh(aτ)
    /// gives U sinh(aτ)/a + N (cosh(aτ)-1)/a.
    pub fn displacement_enclosure(self, vel: Vec3, dtau: Interval) -> IntervalEvent {
        let v = vel.0.map(Interval::point);
        let g = gamma_box(vel);
        let u = IntervalEvent {
            t: g,
            x: v.map(|b| b * g),
        };
        match self {
            Self::Inertial => u.scale(dtau),
            Self::Rindler {
                proper_accel,
                rest_direction,
            } => {
                let a = Interval::point(proper_accel);
                let scale = Interval::point(axis_scale(rest_direction));
                let scaled = rest_direction.0.map(|d| Interval::point(d) / scale);
                let length = norm_sq_box(scaled).sqrt();
                let axis = scaled.map(|d| d / length);
                let time = g * dot_box(v, axis);
                let factor = time * (g / (g + Interval::point(1.0)));
                let n = IntervalEvent {
                    t: time,
                    x: std::array::from_fn(|i| axis[i] + v[i] * factor),
                };
                let z = a * dtau;
                let (du, dn) = if z.abs().hi <= 0.5 {
                    (
                        dtau * hyperbolic_series(z, 1),
                        dtau * z * hyperbolic_series(z, 2),
                    )
                } else {
                    let two = Interval::point(2.0);
                    (z.sinh() / a, two * (z / two).sinh().square() / a)
                };
                u.scale(du) + n.scale(dn)
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fifo_interval_arithmetic_covers_exact_dyadics_and_extremes() {
        use num_rational::BigRational;
        let r = |v| BigRational::from_float(v).unwrap();
        let checks = [(0.1, -0.7), (1.0, 3.0), (-f64::MIN_POSITIVE, 0.25)];
        for (a, b) in checks {
            let (x, y) = (Interval::point(a), Interval::point(b));
            for (enclosure, exact) in [
                (x + y, r(a) + r(b)),
                (x - y, r(a) - r(b)),
                (x * y, r(a) * r(b)),
                (x / y, r(a) / r(b)),
            ] {
                assert!(r(enclosure.lo) <= exact && exact <= r(enclosure.hi));
            }
        }
        let x = Interval::new(-2.0, 3.0);
        assert_eq!(x.square().lo, 0.0);
        assert!(x.square().contains(9.0));
        let sq = Interval::point(2.0).sqrt();
        assert!(r(sq.lo) * r(sq.lo) <= r(2.0) && r(sq.hi) * r(sq.hi) >= r(2.0));
        assert_eq!(Interval::point(1.0) / x, Interval::WHOLE);
        let overflow = Interval::point(f64::MAX) * Interval::point(2.0);
        assert_eq!(overflow, Interval::new(f64::MAX, f64::INFINITY));
        // The "never" sentinel enters arithmetic as the unbounded set [MAX, +inf).
        let never = Interval::point(f64::INFINITY);
        assert_eq!(never + Interval::point(1.0), Interval::new(f64::MAX, f64::INFINITY));
        assert_eq!(Interval::point(0.0) * never, Interval::point(0.0));
        assert_eq!(Interval::point(1.0) / Interval::point(0.0), Interval::WHOLE);
    }

    /// Tooth for the interval engine. Round-to-nearest endpoints (no outward
    /// rounding) fail the enclosure half; widening a nearest result by one ulp
    /// on each side fails the tightness half. Checked against exact rationals.
    #[test]
    fn interval_engine_is_outward_and_tight_against_exact_rationals() {
        use num_rational::BigRational;
        use num_traits::{Signed, Zero};
        let r = |v: f64| BigRational::from_float(v).unwrap();
        // Tightest: lo <= exact <= hi, and each endpoint is exact or the
        // strict neighbour of the other.
        let tight = |got: Interval, exact: &BigRational, what: &str| {
            assert!(got.lo.is_finite() && got.hi.is_finite(), "{what}: {got:?}");
            assert!(&r(got.lo) <= exact && exact <= &r(got.hi), "{what}: not outward {got:?}");
            if &r(got.lo) == exact || &r(got.hi) == exact {
                assert_eq!(got.lo, got.hi, "{what}: exact result widened {got:?}");
            } else {
                assert_eq!(got.lo.next_up(), got.hi, "{what}: wider than one ulp {got:?}");
            }
        };
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut bits = || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            state ^ (state >> 29)
        };
        let mut sample = |spread: u64| {
            // Sign, a full random significand, and an exponent within `spread`
            // binades of one, so sums cancel and products stay finite.
            let b = bits();
            let exponent = 1023 - spread / 2 + (bits() >> 11) % spread;
            f64::from_bits((b & (1 << 63)) | (exponent << 52) | (b >> 12))
        };
        let mut inexact = [0_usize; 5];
        for round in 0..4000 {
            let spread = [2, 8, 60, 400][round % 4];
            let (a, b) = (sample(spread), sample(spread));
            let (x, y) = (Interval::point(a), Interval::point(b));
            let cases = [
                (x + y, r(a) + r(b), "add"),
                (x - y, r(a) - r(b), "sub"),
                (x * y, r(a) * r(b), "mul"),
                (x / y, r(a) / r(b), "div"),
                (x.square(), r(a) * r(a), "sqr"),
            ];
            for (i, (got, exact, what)) in cases.into_iter().enumerate() {
                tight(got, &exact, what);
                inexact[i] += usize::from(got.lo != got.hi);
            }
            let root = Interval::point(a.abs()).sqrt();
            let (lo, hi, target) = (r(root.lo), r(root.hi), r(a.abs()));
            assert!(&lo * &lo <= target && target <= &hi * &hi, "sqrt not outward {root:?}");
            assert!(root.lo == root.hi || root.lo.next_up() == root.hi, "sqrt loose {root:?}");
            // Proper intervals: every corner of the exact range is enclosed, and
            // the hull of the exact corners is missed by less than one ulp a side.
            let (c, d) = (sample(spread), sample(spread));
            let (u, v) = (
                Interval::new(a.min(c), a.max(c)),
                Interval::new(b.min(d), b.max(d)),
            );
            let product = u * v;
            let corners = [u.lo, u.hi].map(|p| [v.lo, v.hi].map(|q| r(p) * r(q)));
            let least = corners.iter().flatten().min().unwrap();
            let most = corners.iter().flatten().max().unwrap();
            assert!(&r(product.lo) <= least && most <= &r(product.hi), "mul box {product:?}");
            assert!(&r(product.lo.next_up()) > least && &r(product.hi.next_down()) < most);
        }
        // The sample must exercise rounding in every operation.
        assert!(inexact.iter().all(|&n| n > 1000), "{inexact:?}");
        // Subnormal and cancelling cases.
        let tiny = f64::from_bits(1);
        tight(
            Interval::point(tiny) * Interval::point(0.5),
            &(r(tiny) * r(0.5)),
            "subnormal mul",
        );
        tight(
            Interval::point(1.0) + Interval::point(-1.0_f64.next_down()),
            &(r(1.0) - r(1.0_f64.next_down())),
            "cancel",
        );
        assert!((r(0.1) + r(0.2) - r(0.3)).abs() > BigRational::zero());
        let third = Interval::point(1.0) / Interval::point(3.0);
        assert!(third.lo < third.hi && r(third.lo) * r(3.0) < r(1.0) && r(third.hi) * r(3.0) > r(1.0));
    }

    #[test]
    fn fifo_hyperbolics_enclose_rational_series_after_argument_doubling() {
        use num_rational::BigRational;
        use num_traits::One;
        let r = |v| BigRational::from_float(v).unwrap();
        for x in [0.25, 1.0, 16.0] {
            for order in 0..=1 {
                let mut term = if order == 0 { BigRational::one() } else { r(x) };
                let mut sum = term.clone();
                for i in 1..=50 {
                    let n = 2 * i + order;
                    term *= r(x) * r(x) / r(f64::from(n * (n - 1)));
                    sum += &term;
                }
                // At order >= 100 and x <= 16, the rest sums to less than this last term.
                let bounds = if order == 0 {
                    Interval::point(x).cosh()
                } else {
                    Interval::point(x).sinh()
                };
                assert!(r(bounds.lo) <= sum && sum + &term <= r(bounds.hi));
                assert!(bounds.hi - bounds.lo < 1e-12 * bounds.hi);
            }
        }
        let cross = Interval::new(-2.0, 1.0);
        assert_eq!(cross.cosh().lo, 1.0);
        assert!(cross.cosh().contains(2.0_f64.cosh()));
        assert!(cross.sinh().contains(-2.0_f64.sinh()));
        // sinh(1024) > 2^1024: the library's valid (not tightest) lower bound
        // must still be at least 2^1023, with an infinite upper bound.
        let overflow = Interval::point(1024.0).sinh();
        assert!(overflow.lo >= 2.0_f64.powi(1023) && overflow.hi == f64::INFINITY);
        let underflow = Interval::point(-1024.0).sinh();
        assert!(underflow.hi <= -(2.0_f64.powi(1023)) && underflow.lo == f64::NEG_INFINITY);
    }

    #[test]
    fn fifo_rindler_null_arrival_and_boost() {
        let along_x = WorldlineSegmentKind::Rindler {
            proper_accel: 1.0,
            rest_direction: Vec3::new(3.0, 0.0, 0.0),
        };
        let src = IntervalEvent::from_event(Event4::new(0.0, Vec3::new(1.0, 0.0, 0.0)));
        let margin = |t: f64| {
            along_x
                .displacement_enclosure(Vec3::ZERO, Interval::point(t))
                .cone_margin_from(src)
        };
        // x = cosh(tau)-1, t = sinh(tau). On the left-going ray t+x=1.
        assert!(margin(0.69314718055).hi < 0.0);
        assert!(margin(0.69314718057).lo > 0.0);
        for g in [2.3, 10.0] {
            let kind = WorldlineSegmentKind::Rindler {
                proper_accel: g * ONE_G_LY_PER_YR2,
                rest_direction: Vec3::new(-1.0, 3.0, 0.1),
            };
            let vel = Vec3::new(-0.1, 0.4, 0.3);
            let boost = Vec3::new(0.6, -0.2, 0.0);
            let u_b = tangent(vel).boost(boost);
            let v_b = u_b.x.scale(1.0 / u_b.t);
            let boosted_kind = kind.boosted(vel, boost);
            let bounds = kind.displacement_enclosure(vel, Interval::new(-0.1, 0.4));
            for t in [-0.1, 0.0, 0.2, 0.4] {
                let event = kind.displacement(vel, t);
                assert!(bounds.t.contains(event.t));
                for i in 0..3 {
                    assert!(bounds.x[i].contains(event.x.0[i]));
                }
                let a = event.boost(boost);
                let b = boosted_kind.displacement(v_b, t);
                assert!((a.t - b.t).abs() + a.x.dist(b.x) < 2e-13);
            }
        }
    }

    #[test]
    fn fifo_extreme_timelike_and_inertial_light_cone_enclosures() {
        let kind = WorldlineSegmentKind::Inertial;
        // The dyadic norm is below one, although the ordinary scalar sum rounds to one.
        let near_light = Vec3::new(0.04, 0.9991996797437437, 0.0);
        assert_eq!(near_light.norm_sq(), 1.0);
        assert!(kind.is_valid(near_light));
        assert!(InertialRay::new(Event4::default(), near_light).gamma.is_finite());
        assert!(kind.is_valid(Vec3::new(1.0_f64.next_down(), 0.0, 0.0)));
        assert!(!kind.is_valid(Vec3::new(1.0, 0.0, 0.0)));
        assert!(!kind.is_valid(Vec3::new(1.0, f64::MIN_POSITIVE, 0.0)));
        assert!(!kind.is_valid(Vec3::new(f64::NAN, 0.0, 0.0)));
        let origin = IntervalEvent::from_event(Event4::new(0.0, Vec3::ZERO));
        let source = IntervalEvent::from_event(Event4::new(-4.0, Vec3::new(3.0, 4.0, 0.0)));
        let arrival = inertial_arrival_offset(Vec3::ZERO, origin, source);
        assert!(arrival.contains(1.0) && arrival.hi - arrival.lo < 1e-13);
    }

    #[test]
    fn boost_preserves_minkowski_interval_and_arrival_time() {
        let p0 = Event4::new(1.25, Vec3::new(-3.0, 2.0, 0.5));
        let vel = Vec3::new(0.48, -0.36, 0.0); // ||v|| = 0.6, gamma = 1.25
        let ray = InertialRay::new(p0, vel);

        let src = Event4::new(-4.0, Vec3::new(7.5, -1.0, 2.0));
        let tau_star = ray.earliest_causal_arrival(src);
        let hit = ray.event_at(tau_star);

        // Hit must lie on the future null cone of src:
        assert!(hit.t >= src.t);
        assert!(hit.interval_sq_from(src).abs() < 1e-12);

        // Boost both events into an arbitrary frame w and re-check invariance:
        let w = Vec3::new(-0.5, 0.2, 0.4);
        let p0_b = p0.boost(w);
        let p1_b = ray.event_at(1.0).boost(w);
        let dt_b = p1_b.t - p0_b.t;
        let vel_b = p1_b.x.sub(p0_b.x).scale(1.0 / dt_b);
        let ray_b = InertialRay::new(p0_b, vel_b);
        let tau_b = ray_b.earliest_causal_arrival(src.boost(w));
        assert!((tau_star - tau_b).abs() < 1e-12, "{tau_star} vs {tau_b}");
    }

    #[test]
    fn near_null_cancellation_free_arrival_accuracy() {
        // Source 10,000 ly in the past along -x, offset transversely by 1e-3 ly:
        // Δt = -10000, Δx = (-10000, 1e-3, 0), rest-frame arrival τ* = sqrt(10000^2 + 1e-6) - 10000 ≈ 5e-11 yr!
        let ray = InertialRay::new(Event4::new(0.0, Vec3::ZERO), Vec3::ZERO);
        let src = Event4::new(-10_000.0, Vec3::new(-10_000.0, 1e-3, 0.0));
        let tau = ray.earliest_causal_arrival(src);
        let exact = 1e-6 / (10_000.0 + (10_000.0_f64.powi(2) + 1e-6).sqrt());
        assert!((tau - exact).abs() / exact < 1e-12, "got {tau}, expected {exact}");
    }

    #[test]
    fn orions_arm_high_road_brachistochrones_match_primary_sources() {
        // Crossing a 327 AU mouth = two stop-at-throat legs of 327 AU each:
        let leg_ly = OA_MOUTH_RADIUS_LY;
        let (_, tau_1g_one_side) = brachistochrone_transit(leg_ly, 1.0);
        let (_, tau_10g_one_side) = brachistochrone_transit(leg_ly, 10.0);
        let days_1g = 2.0 * tau_1g_one_side * DAYS_PER_YEAR;
        let days_10g = 2.0 * tau_10g_one_side * DAYS_PER_YEAR;
        // Getchell (2006) p. 3 & p. 9: "103 days" at 1g, "32 days" at 10g
        assert!((days_1g - 103.35).abs() < 0.2, "1g transit days = {days_1g}");
        assert!((days_10g - 32.63).abs() < 0.2, "10g transit days = {days_10g}");

        // Drashner (2017) High Road: 4401 AU across a relay at 10g -> 65.15 d external, 58.33 d ship
        let (t_ext, tau_ship) = brachistochrone_transit(4401.0 / AU_PER_LY, 10.0);
        assert!((t_ext * DAYS_PER_YEAR - 65.15).abs() < 0.1);
        assert!((tau_ship * DAYS_PER_YEAR - 58.33).abs() < 0.1);
    }
}
