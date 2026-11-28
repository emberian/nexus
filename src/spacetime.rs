//! Relativistic geometry in (1+3)-dimensional Minkowski spacetime (c = 1, years & light-years).
//!
//! All light-cone intersection and interval computations use algebraically factored
//! sum-of-squares forms to avoid catastrophic floating-point cancellation near null cones.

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
        let v2 = vel.norm_sq();
        assert!(v2 < 1.0, "superluminal boost velocity ||v||^2 = {v2}");
        let gamma = 1.0 / (1.0 - v2).sqrt();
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
        let v2 = vel.norm_sq();
        assert!(v2 < 1.0, "worldline speed must be strictly subluminal: ||v||^2 = {v2}");
        let gamma = 1.0 / (1.0 - v2).sqrt();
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

#[cfg(test)]
mod tests {
    use super::*;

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
