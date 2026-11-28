//! Constructive Orion's Arm 126-Super-Relay Nexus Foliation & Linelayer Scheduler.
//!
//! [`moving_trunk_schedule`] optimizes seeded deployment to moving stellar ports over
//! the 8,332-year Wormhole Era. [`docked_trunk_network`] opens the resulting 7,875
//! trunks on their common commissioning leaf. The older synthetic rings remain
//! available for comparing one-sided deployment and stationary bilateral forging.
//!
//! ```
//! use nexus::galaxy::{catalog, Cohort, MIN_MOUTH_HOP_LY};
//! use nexus::nexus_canon::{docked_trunk_network, moving_trunk_schedule,
//!     OA_MAX_LINELAYER_BETA, OA_WORMHOLE_ERA_YEARS};
//! use nexus::spacetime::Vec3;
//! let stars = catalog(Cohort::Terragen)?;
//! let vega = stars.iter().find(|s| s.name == "Vega").unwrap().pos_ly;
//! let links = moving_trunk_schedule(&stars, vega, Vec3::ZERO,
//!     OA_WORMHOLE_ERA_YEARS, OA_MAX_LINELAYER_BETA, MIN_MOUTH_HOP_LY)?;
//! let net = docked_trunk_network(&links, None)?;
//! assert_eq!(net.num_wormholes, 7_875);
//! # Ok::<(), String>(())
//! ```

use crate::galaxy::{port_star, Star};
use crate::spacetime::{linelayer_shift_per_ly, linelayer_speed_for_slope, Event4, Vec3, AU_PER_LY};
use crate::static_net::StaticNetwork;
use crate::worldline_net::{PiecewiseWorldline, WorldlineNetwork};

/// Maximum non-void linelayer cruise speed in Orion's Arm (`γ <= 1.5` -> ~0.74c).
pub const OA_MAX_LINELAYER_BETA: f64 = 0.74;
/// Years elapsed between the first wormhole at Vega (`2268 A.T.`) and present canon (`10600 A.T.`).
pub const OA_WORMHOLE_ERA_YEARS: f64 = 10_600.0 - 2_268.0; // 8,332 yr
/// FCC maximum sphere-packing density `π / (3 sqrt(2)) ≈ 0.74048049`.
pub const FCC_PACKING_DENSITY: f64 = 0.740_480_489_693_061;

/// Cruise speed of an unladen forge seed in the deployment model.
pub const FORGE_SEED_BETA: f64 = 0.90;

/// A link's two *moving port* positions on the common commissioning leaf,
/// expressed in that leaf's rest frame about the seed departure event.
#[derive(Clone, Debug)]
pub struct MovingTrunkWindow {
    pub u: usize,
    pub v: usize,
    pub endpoints_ly: [Vec3; 2],
    /// Opening events and subsequent host velocities in catalogue coordinates.
    pub docking_events: [Event4; 2],
    pub host_velocities: [Vec3; 2],
    pub chord_ly: f64,
    pub era_yr: f64,
    pub beta_cap: f64,
    /// Best peak cruise speed, including travel of a seed from the common origin.
    pub min_beta: f64,
    pub speed_headroom: f64,
    /// Position and earliest launch for the optimal seeded forge.
    pub forge_pos_ly: Vec3,
    pub launch_yr: f64,
    /// Projection of the cap-feasible seeded set over *all* forge positions.
    pub launch_window_yr: Option<(f64, f64)>,
    /// Feasible chord fractions measured from u, including the seed's travel time.
    pub chord_zone: Option<(f64, f64)>,
    /// Lower bound on increase in proper age since docking for the exterior
    /// transfer following either traversal, over another era of operations.
    pub chronology_slack_yr: f64,
}

impl MovingTrunkWindow {
    /// Sufficient *open* interval of admissible reciprocal offsets in proper
    /// years after docking. All links may independently choose within their
    /// intervals: each exterior hop gains more age than its preceding throat
    /// can lose. Summing proves a positive margin for every reduced cycle.
    pub fn proper_offset_window_yr(&self) -> (f64, f64) {
        (-self.chronology_slack_yr, self.chronology_slack_yr)
    }

    /// Necessary and sufficient half-plane constraints on (fraction, launch time)
    /// for a forge already present on the chord: 0 ≤ f ≤ 1, 0 ≤ t ≤ T,
    /// f D ≤ β(T−t), (1−f)D ≤ β(T−t). Includes t=0 and the boundary.
    pub fn prepositioned_chord_zone(&self, launch_yr: f64) -> Option<(f64, f64)> {
        if !(0.0..=self.era_yr).contains(&launch_yr) {
            return None;
        }
        let reach = self.beta_cap * (self.era_yr - launch_yr);
        if 2.0 * reach < self.chord_ly {
            return None;
        }
        if self.chord_ly == 0.0 {
            return Some((0.0, 1.0));
        }
        let f = (reach / self.chord_ly).min(1.0);
        Some((1.0 - f, f))
    }

    /// Chord position (ly) × launch time (yr), for a prepositioned forge.
    pub fn prepositioned_chord_area_ly_yr(&self) -> f64 {
        let d = self.chord_ly;
        let excess = (2. * self.beta_cap * self.era_yr - d).max(0.);
        // Triangular ramp of slice widths, then a rectangle once the full
        // chord is accessible. This form avoids subtracting nearly equal areas.
        let ramp = excess.min(d);
        (ramp * ramp + 2. * d * (excess - d).max(0.)) / (4. * self.beta_cap)
    }

    /// Forge position (ly³) × launch time (yr), for a prepositioned forge.
    pub fn prepositioned_spacetime_volume_ly3_yr(&self) -> f64 {
        let reach = 2. * self.beta_cap * self.era_yr;
        let excess = (reach - self.chord_ly).max(0.);
        std::f64::consts::PI * excess.powi(3) * (reach + self.chord_ly) / (48. * self.beta_cap)
    }

    /// Forge position (ly³) × launch time (yr), with a seed from the origin.
    /// Integrates exact disk intersections through both halves of the lens.
    pub fn seeded_spacetime_volume_ly3_yr(&self) -> f64 {
        let Some((early, late)) = self.launch_window_yr else {
            return 0.;
        };
        if late <= early {
            return 0.;
        }
        // Normalize all spacetime coordinates by T for quadrature.
        let [a, b] = self.endpoints_ly.map(|p| p.scale(1. / self.era_yr));
        let half = 0.5 * self.chord_ly / self.era_yr;
        let axis = if half == 0. {
            Vec3::new(1., 0., 0.)
        } else {
            self.endpoints_ly[1]
                .sub(self.endpoints_ly[0])
                .scale(1. / self.chord_ly)
        };
        let mid = a.add(b).scale(0.5);
        let p = -mid.dot(axis); // seed's axial coordinate about the midpoint
        let q = mid.add(axis.scale(p)).norm(); // perpendicular distance to axis
        let beta = self.beta_cap;
        let seed = FORGE_SEED_BETA;
        let lo = early / self.era_yr;
        let hi = late / self.era_yr;
        let mut cuts = vec![lo, hi];
        // Times at which either pair of spherical boundaries first/last meets.
        for l in [a.norm(), b.norm()] {
            for t in [
                (l - beta) / (seed - beta),
                (beta - l) / (seed + beta),
                (beta + l) / (seed + beta),
            ] {
                if t > lo && t < hi {
                    cuts.push(t);
                }
            }
        }
        // The seed crosses the lens rim when (S²-p²-q²-r²)² = 4q²r²,
        // r²=R²-half². Split at real roots before integrating in time.
        let b2 = beta * beta;
        let r0 = b2 - half * half;
        let u = -p * p - q * q - r0;
        let v = 2. * b2;
        let w = seed * seed - b2;
        let poly = [
            u * u - 4. * q * q * r0,
            2. * u * v + 8. * q * q * b2,
            v * v + 2. * u * w - 4. * q * q * b2,
            2. * v * w,
            w * w,
        ];
        cuts.extend(polynomial_roots(&poly, lo, hi));
        cuts.sort_by(f64::total_cmp);
        let volume = |t| {
            let r = beta * (1. - t);
            let s = seed * t;
            lens_half_slice(half, p, q, r, s) + lens_half_slice(half, -p, q, r, s)
        };
        cuts.windows(2)
            .map(|t| integrate_smooth(&volume, t[0], t[1]))
            .sum::<f64>()
            * self.era_yr.powi(4)
    }

    /// Exact launch window at a specified stationary forge, including its seed.
    /// The seed is dispatched at t'=0. A late launch waits at the forge.
    pub fn launch_at_forge(&self, forge: Vec3) -> Option<(f64, f64)> {
        let early = forge.norm() / FORGE_SEED_BETA;
        let late = self.era_yr - self.longer_arm(forge) / self.beta_cap;
        (early <= late).then_some((early, late))
    }

    fn longer_arm(&self, forge: Vec3) -> f64 {
        self.endpoints_ly[0]
            .dist(forge)
            .max(self.endpoints_ly[1].dist(forge))
    }

    /// Explicit two-leg routes for an available forge and launch time in the
    /// window. Both mouths fly at the same constant speed through the same
    /// coordinate duration, accumulate equal proper times, and dock together.
    /// Each turn is along the arm beyond its delivery point. An idealized
    /// velocity change at a turn or docking has zero duration.
    pub fn cruise_turns(&self, forge: Vec3, launch_yr: f64) -> Option<(f64, [Vec3; 2])> {
        let (early, late) = self.launch_at_forge(forge)?;
        if !(early..=late).contains(&launch_yr) || launch_yr >= self.era_yr {
            return None;
        }
        let length = self.longer_arm(forge);
        let turns = self.endpoints_ly.map(|end| {
            let d = end.dist(forge);
            let along = if d == 0.0 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                end.sub(forge).scale(1.0 / d)
            };
            end.add(along.scale(0.5 * (length - d)))
        });
        Some((length / (self.era_yr - launch_yr), turns))
    }
}

// Isolate the simple real roots of a low-degree polynomial between consecutive
// stationary points. An even-multiplicity contact cannot exchange regimes.
fn polynomial_roots(c: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    if c.len() == 2 {
        let x = -c[0] / c[1];
        return if lo < x && x < hi {
            vec![x]
        } else {
            Vec::new()
        };
    }
    let derivative: Vec<_> = (1..c.len()).map(|i| i as f64 * c[i]).collect();
    let mut boundaries = polynomial_roots(&derivative, lo, hi);
    boundaries.insert(0, lo);
    boundaries.push(hi);
    let eval = |x: f64| c.iter().rev().fold(0_f64, |a, b| a.mul_add(x, *b));
    let mut roots = Vec::new();
    for pair in boundaries.windows(2) {
        let (mut a, mut b) = (pair[0], pair[1]);
        let fa = eval(a);
        if fa == 0. {
            roots.push(a);
        }
        if (fa < 0.) == (eval(b) < 0.) {
            continue;
        }
        for _ in 0..52 {
            let m = 0.5 * (a + b);
            if (eval(m) < 0.) == (fa < 0.) {
                a = m;
            } else {
                b = m;
            }
        }
        roots.push(0.5 * (a + b));
    }
    roots
}

// Positive abscissas and weights of the 32-point Gauss–Legendre rule.
const GAUSS32: [(f64, f64); 16] = [
    (0.048307665687738324, 0.09654008851472785),
    (0.1444719615827965, 0.09563872007927485),
    (0.23928736225213706, 0.09384439908080454),
    (0.33186860228212767, 0.0911738786957639),
    (0.42135127613063533, 0.08765209300440374),
    (0.5068999089322294, 0.08331192422694672),
    (0.5877157572407623, 0.07819389578707044),
    (0.6630442669302152, 0.07234579410884862),
    (0.7321821187402897, 0.06582222277636195),
    (0.7944837959679424, 0.05868409347853558),
    (0.84936761373257, 0.050998059262376154),
    (0.8963211557660521, 0.042835898022226704),
    (0.9349060759377397, 0.03427386291302141),
    (0.9647622555875064, 0.02539206530926214),
    (0.9856115115452684, 0.01627439473090571),
    (0.9972638618494816, 0.007018610009470136),
];

// t = lo+(hi-lo)u²(3-2u) smooths square roots at tangencies on either end.
fn integrate_smooth(f: &impl Fn(f64) -> f64, lo: f64, hi: f64) -> f64 {
    let width = hi - lo;
    if width <= 0. {
        return 0.;
    }
    let mut sum = 0.;
    for (x, w) in GAUSS32 {
        let u = 0.5 * (1. - x);
        let y = width * u * u * (3. - 2. * u);
        sum += w * 3. * u * (1. - u) * (f(lo + y) + f(hi - y));
    }
    sum * width
}

// Circular segment r²(θ−sin θ cos θ), with θ the half opening angle.
fn circle_segment(r2: f64, height: f64, axial: f64) -> f64 {
    let theta = height.atan2(axial);
    if theta < 0.02 {
        let t2 = theta * theta;
        return r2 * theta * t2 * (2. / 3. + t2 * (-2. / 15. + t2 * (4. / 315. - t2 * 2. / 2835.)));
    }
    r2 * theta - height * axial
}

fn disk_overlap(r2: f64, s2: f64, q: f64) -> f64 {
    let (r, s) = (r2.sqrt(), s2.sqrt());
    if r + s <= q {
        return 0.;
    }
    if (r - s).abs() >= q {
        return std::f64::consts::PI * r2.min(s2);
    }
    let height =
        (((r + s - q) * (r + s + q) * (q + r - s) * (q - r + s)).max(0.)).sqrt() / (2. * q);
    let offset = (r - s) * (r + s) / q;
    circle_segment(r2, height, 0.5 * (q + offset)) + circle_segment(s2, height, 0.5 * (q - offset))
}

// On the positive chord half the farther delivery ball is centered at -half.
// Its overlap with the seed changes disk regime only at the axial extrema of
// the circle where their sphere boundaries meet.
fn lens_half_slice(half: f64, p: f64, q: f64, r: f64, s: f64) -> f64 {
    let lo = 0_f64.max(p - s);
    let hi = (r - half).min(p + s);
    if hi <= lo {
        return 0.;
    }
    let dz = p + half;
    let l = dz.hypot(q);
    if l >= r + s {
        return 0.;
    }
    let mut cuts = [lo, hi, hi, hi];
    if l > (r - s).abs() {
        let axial = 0.5 * (l + (r - s) * (r + s) / l);
        let radius =
            (((r + s - l) * (r + s + l) * (l + r - s) * (l - r + s)).max(0.)).sqrt() / (2. * l);
        let center = -half + axial * (dz / l);
        let span = radius * (q / l);
        cuts[1] = (center - span).clamp(lo, hi);
        cuts[2] = (center + span).clamp(lo, hi);
    }
    let disks = |z: f64| {
        let x = z + half;
        let y = z - p;
        (((r - x) * (r + x)).max(0.), ((s - y) * (s + y)).max(0.))
    };
    let mut volume = 0.;
    for ab in cuts.windows(2) {
        let width = ab[1] - ab[0];
        if width <= 0. {
            continue;
        }
        let (rr, ss) = disks(0.5 * (ab[0] + ab[1]));
        if rr.sqrt() + ss.sqrt() <= q {
            continue;
        }
        if (rr.sqrt() - ss.sqrt()).abs() >= q {
            // Containment over this interval: disk area is quadratic in z.
            volume += std::f64::consts::PI * width * (rr.min(ss) - width * width / 12.);
        } else {
            volume += integrate_smooth(
                &|z| {
                    let (rr, ss) = disks(z);
                    disk_overlap(rr, ss, q)
                },
                ab[0],
                ab[1],
            );
        }
    }
    volume
}

struct DockedRelay {
    center: Vec3,
    ports: Vec<Vec3>,
    /// Spatial part of four-velocity, dx'/dτ.
    proper_velocity: Vec3,
    gamma: f64,
}

/// Boost the entire worldline, then intersect with the commissioning slice.
/// Boosting just a catalogue position would leave the event on the wrong slice.
fn docked_relay(star: &Star, origin: Vec3, normal: Vec3, era: f64, degree: usize) -> DockedRelay {
    let gamma = 1.0 / (1.0 - star.vel.norm_sq()).sqrt();
    let four_vel = Event4::new(gamma, star.vel.scale(gamma)).boost(normal);
    let vel = four_vel.x.scale(1.0 / four_vel.t);
    let landing = |x: Vec3| {
        let initial = Event4::new(0.0, x.sub(origin)).boost(normal);
        initial.x.add(vel.scale(era - initial.t))
    };
    let ports = (0..degree)
        .map(|slot| landing(port_star(star, slot, degree, 0.09).pos_ly))
        .collect();
    DockedRelay {
        center: landing(star.pos_ly),
        ports,
        proper_velocity: four_vel.x,
        gamma: four_vel.t,
    }
}

/// Positive lower bound on the proper-age cost of any nontrivial exterior hop
/// from each relay. At equal age a, two centers have spatial displacement
/// r + a(w_j−w_i), with w=γv, and time difference a(γ_j−γ_i). Contracted
/// port offsets have norm ≤ the rest radius. For a receiver with age increment
/// h the light-cone inequality gives (γ_j+|w_j|)h ≥ |Δx(a)|−Δt(a).
fn operational_slack(relays: &[DockedRelay], era: f64, min_hop: f64) -> Result<Vec<f64>, String> {
    let mut slack = vec![f64::INFINITY; relays.len()];
    for (i, relay) in relays.iter().enumerate() {
        let receiver_rate = relay.gamma + relay.proper_velocity.norm();
        for (k, &port) in relay.ports.iter().enumerate() {
            for &other in &relay.ports[..k] {
                let sep = port.dist(other);
                // Separate at least min_hop in the host frame. Equal t' port
                // positions contract along the host velocity; invert the ruler.
                let dx = port.sub(other);
                let rest_sep = sep.hypot(dx.dot(relay.proper_velocity));
                if rest_sep < min_hop {
                    return Err(format!(
                        "relay {i}: port spacing {rest_sep} ly below {min_hop} ly"
                    ));
                }
                slack[i] = slack[i].min(sep / receiver_rate);
            }
        }
        for (j, other) in relays[..i].iter().enumerate() {
            let dx = relay.center.sub(other.center);
            let dw = relay.proper_velocity.sub(other.proper_velocity);
            let closest = if dw.norm_sq() == 0.0 {
                0.0
            } else {
                (-dx.dot(dw) / dw.norm_sq()).clamp(0.0, era)
            };
            let clearance = dx.add(dw.scale(closest)).norm()
                - 2.0 * 0.09
                - era * (relay.gamma - other.gamma).abs();
            if clearance <= 0.0 {
                return Err(format!(
                    "relays {i},{j}: equal-age inter-relay clearance uncertified"
                ));
            }
            slack[i] = slack[i].min(clearance / (other.gamma + other.proper_velocity.norm()));
            slack[j] = slack[j].min(clearance / receiver_rate);
        }
    }
    Ok(slack)
}

/// Minimize max(|F−A|, |F−B|)/(T−|F|/s), with seed velocity s. If this
/// optimum is below s, moving toward the farther port improves any point off
/// the perpendicular bisector (seed time worsens by at most ds/s). On the
/// bisector, project onto the line from its midpoint toward the projected
/// origin, reducing both distances. The residual one-dimensional ratio has
/// convex numerator and positive concave denominator, hence a single minimum.
fn best_seeded_forge(ends: [Vec3; 2], era: f64) -> Vec3 {
    if ends[0].norm().max(ends[1].norm()) >= FORGE_SEED_BETA * era {
        // No slower-than-seed mouth can reach the outer port. When the mouth
        // itself is faster than a seed, direct travel from the origin is optimal.
        return Vec3::ZERO;
    }
    let delta = ends[1].sub(ends[0]);
    let chord = delta.norm();
    if chord == 0.0 {
        return ends[0];
    }
    let mid = ends[0].add(ends[1]).scale(0.5);
    let n = delta.scale(1.0 / chord);
    let h = mid.dot(n);
    let toward_origin = n.scale(h).sub(mid);
    let span = toward_origin.norm();
    if span == 0.0 {
        return mid;
    }
    let mut lo = 0.0;
    let mut hi = span;
    for _ in 0..60 {
        let z = 0.5 * (lo + hi);
        let seed_dist = h.hypot(span - z);
        let arm = (0.5 * chord).hypot(z);
        let remaining = era - seed_dist / FORGE_SEED_BETA;
        // Sign of the derivative, multiplied by positive factors.
        let derivative = z * remaining * FORGE_SEED_BETA * seed_dist - arm * arm * (span - z);
        if remaining <= 0.0 || derivative < 0.0 {
            lo = z;
        } else {
            hi = z;
        }
    }
    mid.add(toward_origin.scale((0.5 * (lo + hi)) / span))
}

/// Distance from origin to the intersection of two equal closed balls. If a
/// nearest point of one ball is inside the other, it is optimal. Otherwise the
/// nearest feasible point lies on the circle where both boundaries meet.
fn nearest_seed_distance(ends: [Vec3; 2], radius: f64) -> f64 {
    if ends[0].norm().max(ends[1].norm()) <= radius {
        return 0.0;
    }
    let delta = ends[1].sub(ends[0]);
    let chord = delta.norm();
    if 2.0 * radius < chord {
        return f64::INFINITY;
    }
    if chord == 0.0 {
        return (ends[0].norm() - radius).max(0.0);
    }
    for (i, &end) in ends.iter().enumerate() {
        let d = end.norm();
        if d > radius {
            let nearest = end.scale(1.0 - radius / d);
            if nearest.dist(ends[1 - i]) <= radius {
                return nearest.norm();
            }
        }
    }
    let mid = ends[0].add(ends[1]).scale(0.5);
    let axial = mid.dot(delta) / chord;
    let lateral = mid.sub(delta.scale(axial / chord)).norm();
    let circle = ((radius - 0.5 * chord) * (radius + 0.5 * chord)).sqrt();
    axial.hypot(lateral - circle)
}

/// Endpoint of a closed convex feasible interval, bracketed by an exterior
/// candidate and an interior witness. Return the interior side at roundoff.
fn window_boundary(outside: f64, inside: f64, feasible: impl Fn(f64) -> bool) -> f64 {
    if feasible(outside) {
        return outside;
    }
    let (mut a, mut b) = (outside, inside);
    for _ in 0..60 {
        let m = 0.5 * (a + b);
        if feasible(m) {
            b = m;
        } else {
            a = m;
        }
    }
    b
}

/// Compute every pair's delivery at the single commissioning time t'=era_yr in
/// the inertial frame with catalogue velocity foliation_normal. The t'=0
/// origin is (catalogue t=0, seed_origin_ly); all seed and cruise speeds are
/// measured in this frame. For U and a gradient specified in U's frame use
/// galaxy::foliation_normal. Times are Julian years, spatial units light-years.
///
/// Godtech seeds depart concurrently, with no fabricator throughput limit or
/// construction latency. Compacted throats open only at commissioning. Matched
/// cruise ages then allow *passive* equal-age identification for the following
/// era: each link preserves age since docking, even though different pairs
/// accumulated different ages in transit. The operational bound checks every
/// exterior hop, including free flights between different stars. This proves
/// chronology on the certified age interval without active throat rate control.
pub fn moving_trunk_schedule(
    stars: &[Star],
    seed_origin_ly: Vec3,
    foliation_normal: Vec3,
    era_yr: f64,
    beta_cap: f64,
    min_hop_ly: f64,
) -> Result<Vec<MovingTrunkWindow>, String> {
    if stars.len() < 2
        || !seed_origin_ly.norm().is_finite()
        || !matches!(foliation_normal.norm(), n if n < 1.0)
        || !era_yr.is_finite()
        || era_yr <= 0.0
        || !(0.0 < beta_cap && beta_cap < FORGE_SEED_BETA)
        || !min_hop_ly.is_finite()
        || min_hop_ly <= 0.0
        || stars
            .iter()
            .any(|s| !s.pos_ly.norm().is_finite() || !(s.vel.norm_sq() < 1.0))
    {
        return Err("invalid deployment geometry, speed, horizon, or port spacing".into());
    }
    let degree = stars.len() - 1;
    let relays: Vec<_> = stars
        .iter()
        .map(|s| docked_relay(s, seed_origin_ly, foliation_normal, era_yr, degree))
        .collect();
    let slack = operational_slack(&relays, era_yr, min_hop_ly)?;
    let mut schedule = Vec::with_capacity(stars.len() * degree / 2);
    for u in 0..stars.len() {
        for v in (u + 1)..stars.len() {
            let ends = [relays[u].ports[v - 1], relays[v].ports[u]];
            let delta = ends[1].sub(ends[0]);
            let chord = delta.norm();
            let forge = best_seeded_forge(ends, era_yr);
            let launch = forge.norm() / FORGE_SEED_BETA;
            let min_beta = ends[0].dist(forge).max(ends[1].dist(forge)) / (era_yr - launch);
            let mut e = MovingTrunkWindow {
                u,
                v,
                endpoints_ly: ends,
                docking_events: ends.map(|x| {
                    let event = Event4::new(era_yr, x).boost(foliation_normal.scale(-1.0));
                    Event4::new(event.t, event.x.add(seed_origin_ly))
                }),
                host_velocities: [stars[u].vel, stars[v].vel],
                chord_ly: chord,
                era_yr,
                beta_cap,
                min_beta,
                speed_headroom: beta_cap - min_beta,
                forge_pos_ly: forge,
                launch_yr: launch,
                launch_window_yr: None,
                chord_zone: None,
                chronology_slack_yr: slack[u].min(slack[v]),
            };
            if min_beta <= beta_cap {
                // A seed launched at t'=0 can reach a point in both delivery
                // balls on the launch slice iff their intersection meets its
                // seed ball. The joint feasible set in (F,t') is convex.
                let feasible =
                    |t| nearest_seed_distance(ends, beta_cap * (era_yr - t)) <= FORGE_SEED_BETA * t;
                e.launch_window_yr = Some((
                    window_boundary(0.0, launch, feasible),
                    window_boundary(era_yr - 0.5 * chord / beta_cap, launch, feasible),
                ));
                let chord_feasible = |f| e.launch_at_forge(ends[0].add(delta.scale(f))).is_some();
                // Along the chord the farther-arm time grows away from the
                // midpoint faster than seed time can fall (beta_cap < seed).
                if chord_feasible(0.5) {
                    e.chord_zone = Some((
                        window_boundary(0.0, 0.5, chord_feasible),
                        window_boundary(1.0, 0.5, chord_feasible),
                    ));
                }
            }
            schedule.push(e);
        }
    }
    Ok(schedule)
}

/// Realize the seeded schedule as distinct port worldlines in catalogue
/// coordinates. A mouth's proper zero is its actual docking event. Worldlines
/// end one proper era later, the lifetime certified by the transfer bound.
/// Optional residual offsets, in schedule order, introduce τ_v−τ_u on the
/// forward orientation and its negative on the reverse.
pub fn docked_trunk_network(
    schedule: &[MovingTrunkWindow],
    offsets_yr: Option<&[f64]>,
) -> Result<WorldlineNetwork, String> {
    if offsets_yr.is_some_and(|offsets| offsets.len() != schedule.len()) {
        return Err("expected one reciprocal clock offset per trunk".into());
    }
    let mut net = WorldlineNetwork::new();
    for (i, e) in schedule.iter().enumerate() {
        let bias = offsets_yr.map_or(0.0, |offsets| offsets[i]);
        if e.launch_window_yr.is_none() || !(bias.abs() < e.chronology_slack_yr) {
            return Err(format!(
                "trunk {}–{} exceeds its deployment or clock window",
                e.u, e.v
            ));
        }
        let mouths = [0, 1].map(|j| {
            let (src, dst) = if j == 0 { (e.u, e.v) } else { (e.v, e.u) };
            net.add_mouth(PiecewiseWorldline::inertial(
                format!("relay {src} port to {dst}"),
                e.docking_events[j],
                e.host_velocities[j],
                0.0,
                e.era_yr,
            ))
        });
        net.add_bidirectional_wormhole(mouths[0], mouths[1], bias, 0.0);
    }
    Ok(net)
}

#[derive(Clone, Debug)]
pub struct SuperRelayNode {
    pub id: usize,
    pub name: String,
    pub ring: usize,
    pub pos_ly: Vec3,
}

#[derive(Clone, Debug)]
pub struct TrunkScheduleEntry {
    pub u: usize,
    pub v: usize,
    pub chord_ly: f64,
    pub forge_pos_ly: Vec3,
    pub dist_u_ly: f64,
    pub dist_v_ly: f64,
    pub beta_u: f64,
    pub beta_v: f64,
    pub racetrack_hold_u_yr: f64,
    pub completion_time_yr: f64,
    pub resulting_dt_yr: f64,
}

#[derive(Clone, Debug)]
pub struct OneSidedBottleneckReport {
    pub num_links: usize,
    pub min_required_beta: f64,
    pub median_required_beta: f64,
    pub max_flight_years: f64,
    pub links_exceeding_era: usize,
    pub worst_pair: (usize, usize, f64, f64), // (u, v, chord_ly, flight_yr)
}

#[derive(Clone, Debug)]
pub struct SecularDriftAudit {
    /// Sagnac / simultaneity holonomy (years) around an outer 5,000 ly triangle if synchronized
    /// pairwise in local stellar comoving frames under Galactic differential rotation.
    pub pairwise_comoving_holonomy_yr: f64,
    /// Minimum 3-hop intra-super-relay light-travel clearance `3 * 1382 AU` (years).
    pub triangle_min_mouth_clearance_yr: f64,
    /// Differential gravitational redshift rate (seconds/year) at a solar photosphere (`GM/Rc^2`).
    pub solar_surface_redshift_sec_per_yr: f64,
    /// Time for *two clock readings* at differential lapse 1e-6 to differ by
    /// one solar diameter in light-seconds. The historical field name is
    /// misleading: a single lapse per host cancels in a same-age cycle.
    pub stellar_comms_collapse_days: f64,
}

/// Correct FCC sphere-packing container radius `R = (N / η_FCC)^(1/3) * (safe_sep / 2)` (in ly),
/// paired with the inverted typo `R_typo = (η_FCC * N)^(1/3) * (safe_sep / 2)` from Footnote [2].
pub fn relay_cluster_radii_ly(num_mouths: usize, safe_separation_au: f64) -> (f64, f64) {
    let r_excl_ly = (0.5 * safe_separation_au) / AU_PER_LY;
    let n = num_mouths as f64;
    let r_exact = (n / FCC_PACKING_DENSITY).cbrt() * r_excl_ly;
    let r_typo = (FCC_PACKING_DENSITY * n).cbrt() * r_excl_ly;
    (r_exact, r_typo)
}

/// Constructs the 126 super-relays of the Traversable Nexus across the 12,000 ly Terragen Sphere:
/// - Ring 1 (`1..=6`): Aksijaha central cluster (radius `0.15 ly`).
/// - Rings 2..=6: concentric hexagonal rings out to radius `5,800 ly` (`12, 18, 24, 30, 34` = 118,
///   matching the canon's `124` hexagonal nodes + `2` Carina Rush nodes `125c, 126c` = 126 total),
///   with deterministic thin-disk vertical offsets `z ∈ [-450, +450] ly`.
pub fn build_canon_126_super_relays() -> Vec<SuperRelayNode> {
    let mut nodes = Vec::with_capacity(126);

    // Ring 1: Aksijaha 6-super-relay heart (0.15 ly cluster around Vega / Inner Sphere core)
    for k in 0..6 {
        let angle = (k as f64) * std::f64::consts::TAU / 6.0;
        nodes.push(SuperRelayNode {
            id: nodes.len(),
            name: format!("Aksijaha-{}", k + 1),
            ring: 1,
            pos_ly: Vec3::new(0.15 * angle.cos(), 0.15 * angle.sin(), 0.0),
        });
    }

    // Rings 2..=6: counts [12, 18, 24, 30, 34] -> 6 + 118 = 124 hexagonal super-relays,
    // spaced radially up to R_6 = 5,800 ly (spanning ~11,600 ly across the disk):
    let ring_specs: [(usize, usize, f64); 5] = [
        (2, 12, 1_160.0),
        (3, 18, 2_320.0),
        (4, 24, 3_480.0),
        (5, 30, 4_640.0),
        (6, 34, 5_800.0),
    ];

    for (ring, count, radius_ly) in ring_specs {
        for j in 0..count {
            let id = nodes.len();
            // Clockwise spiral angle + slight hexagonal facet modulation:
            let theta = -(j as f64) * std::f64::consts::TAU / (count as f64);
            let z_ly = 450.0 * ((id as f64 * 1.618_033_988_75).sin());
            nodes.push(SuperRelayNode {
                id,
                name: format!("SR-{}", id + 1),
                ring,
                pos_ly: Vec3::new(radius_ly * theta.cos(), radius_ly * theta.sin(), z_ly),
            });
        }
    }

    // Carina Rush spurs: 125c and 126c near the 6,000 ly boundary of the 12,000 ly Bubble:
    nodes.push(SuperRelayNode {
        id: 124,
        name: "SR-125c".to_string(),
        ring: 7,
        pos_ly: Vec3::new(4_900.0, -2_600.0, -120.0),
    });
    nodes.push(SuperRelayNode {
        id: 125,
        name: "SR-126c".to_string(),
        ring: 7,
        pos_ly: Vec3::new(5_150.0, -2_900.0, 85.0),
    });

    assert_eq!(nodes.len(), 126);
    nodes
}

/// Evaluates the unavoidable cruise-speed bottleneck when every trunk wormhole `{u, v}` in `K_126`
/// is deployed one-sided (stationary origin mouth `σ_u = 0`, moving destination mouth `β_{uv} <= 0.74`)
/// against a valid sub-critical foliation `ψ(node)` (allowing up to `intra_relay_slack_yr` = `0.18 yr`).
pub fn analyze_one_sided_deployment_bottleneck(
    nodes: &[SuperRelayNode],
    potential_yr: &[f64],
    intra_relay_slack_yr: f64,
) -> OneSidedBottleneckReport {
    assert_eq!(nodes.len(), potential_yr.len());
    let k_max = linelayer_shift_per_ly(OA_MAX_LINELAYER_BETA);
    let mut betas = Vec::with_capacity(nodes.len() * (nodes.len() - 1) / 2);
    let mut max_flight_yr = 0.0_f64;
    let mut worst_pair = (0, 1, 0.0, 0.0);
    let mut exceeding = 0usize;

    for u in 0..nodes.len() {
        for v in (u + 1)..nodes.len() {
            let d = nodes[u].pos_ly.dist(nodes[v].pos_ly);
            // Best permissible shift on {u, v} within intra-relay slack without breaking `ψ`:
            let target_shift = (potential_yr[v] - potential_yr[u]).abs() + intra_relay_slack_yr;
            let kappa = (target_shift / d).min(k_max);
            let beta = if kappa <= 0.0 {
                1e-12
            } else {
                linelayer_speed_for_slope(kappa).min(OA_MAX_LINELAYER_BETA)
            };
            let flight_yr = d / beta;
            // Also include earliest-arrival time to reach `min(u, v)` from Aksijaha at 0.74c:
            let origin_r = nodes[u]
                .pos_ly
                .norm()
                .min(nodes[v].pos_ly.norm());
            let total_yr = origin_r / OA_MAX_LINELAYER_BETA + flight_yr;
            if total_yr > OA_WORMHOLE_ERA_YEARS {
                exceeding += 1;
            }
            if total_yr > max_flight_yr {
                max_flight_yr = total_yr;
                worst_pair = (u, v, d, total_yr);
            }
            betas.push(beta);
        }
    }

    betas.sort_by(|a, b| a.partial_cmp(b).unwrap());
    OneSidedBottleneckReport {
        num_links: betas.len(),
        min_required_beta: betas[0],
        median_required_beta: betas[betas.len() / 2],
        max_flight_years: max_flight_yr,
        links_exceeding_era: exceeding,
        worst_pair,
    }
}

/// Synthesizes a complete, chronology-safe bilateral inner-Weylforge deployment schedule for all
/// 7,875 trunk wormholes of `K_126` under `β <= 0.74c` that finishes within the 8,332-year
/// Wormhole Era (`2268 A.T.` to `10600 A.T.`) and aligns every gate to `ψ ≡ 0` (`Δt = 0`).
///
/// Key geometric mechanism: forging long-chord pairs `{u, v}` at Aksijaha (`r ≈ 0`) and launching
/// BOTH mouths simultaneously at `0.74c` halves antipodal delivery time from `~15,700 yr` down to
/// `max(r_u, r_v) / 0.74c <= 6,625 / 0.74 = 8,952 yr` (or `<= 8,332 yr` when forged at the
/// geometric midpoint once interior Neumann/Weylforge seeds reach `(x_u + x_v)/2` at `0.9c`!).
pub fn synthesize_bilateral_k126_schedule(
    nodes: &[SuperRelayNode],
    neumann_seed_beta: f64, // Canon (`linelayer.txt` line 56): Neumann fleets cruise at ~0.9c!
) -> Vec<TrunkScheduleEntry> {
    let mut schedule = Vec::with_capacity(nodes.len() * (nodes.len() - 1) / 2);
    let core = Vec3::ZERO;

    for u in 0..nodes.len() {
        for v in (u + 1)..nodes.len() {
            let pu = nodes[u].pos_ly;
            let pv = nodes[v].pos_ly;
            let chord = pu.dist(pv);

            // Option 1: Forge directly at Aksijaha (`t_forge = 0`) and fly both mouths out at 0.74c,
            // holding the closer mouth in a local 0.74c storage racetrack upon arrival so `σ_u = σ_v`.
            let du_core = pu.dist(core);
            let dv_core = pv.dist(core);
            let t_core_forge = du_core.max(dv_core) / OA_MAX_LINELAYER_BETA;

            // Option 2: Neumann fleet (`0.9c`) builds a Weylforge at midpoint `m = (pu + pv)/2`,
            // then both mouths fly distance `chord / 2` symmetrically at `0.74c` with zero hold needed!
            let mid = pu.add(pv).scale(0.5);
            let t_mid_forge =
                mid.dist(core) / neumann_seed_beta + (0.5 * chord) / OA_MAX_LINELAYER_BETA;

            if t_core_forge <= t_mid_forge {
                let t_u = du_core / OA_MAX_LINELAYER_BETA;
                let t_v = dv_core / OA_MAX_LINELAYER_BETA;
                schedule.push(TrunkScheduleEntry {
                    u,
                    v,
                    chord_ly: chord,
                    forge_pos_ly: core,
                    dist_u_ly: du_core,
                    dist_v_ly: dv_core,
                    beta_u: OA_MAX_LINELAYER_BETA,
                    beta_v: OA_MAX_LINELAYER_BETA,
                    racetrack_hold_u_yr: (t_v - t_u).abs(),
                    completion_time_yr: t_core_forge,
                    resulting_dt_yr: 0.0,
                });
            } else {
                schedule.push(TrunkScheduleEntry {
                    u,
                    v,
                    chord_ly: chord,
                    forge_pos_ly: mid,
                    dist_u_ly: 0.5 * chord,
                    dist_v_ly: 0.5 * chord,
                    beta_u: OA_MAX_LINELAYER_BETA,
                    beta_v: OA_MAX_LINELAYER_BETA,
                    racetrack_hold_u_yr: 0.0,
                    completion_time_yr: t_mid_forge,
                    resulting_dt_yr: 0.0,
                });
            }
        }
    }
    schedule
}

/// Materializes a full `StaticNetwork` of `2 * 7,875 = 15,750` mouths across the 126 super-relays
/// (placing each super-relay's 125 trunk mouths on a sphere of radius `0.09 ly` with pairwise
/// separation >= `1,382 AU`) from a `TrunkScheduleEntry` list, for direct chronology verification.
pub fn build_k126_mouth_network(
    nodes: &[SuperRelayNode],
    schedule: &[TrunkScheduleEntry],
) -> StaticNetwork {
    let mut net = StaticNetwork::new();
    let mut per_relay_count = vec![0usize; nodes.len()];
    let sr_radius_ly = 0.090_73; // 424-mouth FCC radius

    // Golden-spiral spherical placement on each super-relay's 0.09 ly shell ensures all 125 trunk
    // mouths at a super-relay sit well above the 1,382 AU (0.02185 ly) chain-collapse separation:
    let golden_angle = std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    let slot_pos = |center: Vec3, slot: usize, total: usize| -> Vec3 {
        let y = 1.0 - 2.0 * ((slot as f64 + 0.5) / (total as f64));
        let r_xy = (1.0 - y * y).max(0.0).sqrt();
        let phi = golden_angle * (slot as f64);
        center.add(Vec3::new(
            sr_radius_ly * r_xy * phi.cos(),
            sr_radius_ly * y,
            sr_radius_ly * r_xy * phi.sin(),
        ))
    };

    for entry in schedule {
        let su = per_relay_count[entry.u];
        per_relay_count[entry.u] += 1;
        let sv = per_relay_count[entry.v];
        per_relay_count[entry.v] += 1;

        let mu = net.add_mouth(
            format!("SR{}_to_{}", entry.u + 1, entry.v + 1),
            slot_pos(nodes[entry.u].pos_ly, su, 125),
            50_000.0, // 50 km trunk throat radius
            3.4e28,   // MTK mass scaling M ∝ r0^2
            Some(entry.u),
        );
        let mv = net.add_mouth(
            format!("SR{}_to_{}", entry.v + 1, entry.u + 1),
            slot_pos(nodes[entry.v].pos_ly, sv, 125),
            50_000.0,
            3.4e28,
            Some(entry.v),
        );
        net.add_bidirectional_wormhole(mu, mv, entry.resulting_dt_yr);
    }

    net
}

/// Evaluates the relay-center foliation certificate (`R = 126` super-relays, `7,875` bidirectional
/// trunk links) in `< 2 ms`, checking `|ψ(v) - ψ(u) - dt| == 0` and `|ψ(v) - ψ(u)| <= κ D_{uv}`
/// plus intra-super-relay mouth clearance `s_r = 1,382 AU`.
pub fn verify_k126_foliation_fast(
    nodes: &[SuperRelayNode],
    schedule: &[TrunkScheduleEntry],
) -> Result<f64, String> {
    let n = nodes.len();
    let mut pot = vec![0.0_f64; n];
    // Tree-span potential assignment + consistency check on all 7,875 chords:
    let mut adj: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for e in schedule {
        adj[e.u].push((e.v, e.resulting_dt_yr));
        adj[e.v].push((e.u, -e.resulting_dt_yr));
    }
    let mut visited = vec![false; n];
    let mut stack = vec![0usize];
    visited[0] = true;
    while let Some(u) = stack.pop() {
        for &(v, dt) in &adj[u] {
            if !visited[v] {
                visited[v] = true;
                pot[v] = pot[u] + dt;
                stack.push(v);
            }
        }
    }

    let min_triangle_clearance_yr = 3.0 * (1_382.0 / AU_PER_LY);
    for e in schedule {
        let mismatch = ((pot[e.v] - pot[e.u]) - e.resulting_dt_yr).abs();
        if mismatch * 3.0 >= min_triangle_clearance_yr {
            return Err(format!(
                "link ({}, {}) violates foliation holonomy by {:.6} yr",
                e.u, e.v, mismatch
            ));
        }
    }

    let mut max_kappa = 0.0_f64;
    for u in 0..n {
        for v in (u + 1)..n {
            let d = nodes[u].pos_ly.dist(nodes[v].pos_ly);
            let k = (pot[v] - pot[u]).abs() / d;
            if k >= 1.0 {
                return Err(format!("superluminal foliation slope {k} between {u} and {v}"));
            }
            if k > max_kappa {
                max_kappa = k;
            }
        }
    }
    Ok(max_kappa)
}

/// Computes the quantitative GR & Galactic-rotation secular drift audit from CHRONOLOGY.md Part III §3.
pub fn compute_secular_drift_audit() -> SecularDriftAudit {
    // 1. Milky Way differential shear across L = 5,000 ly (`Δv ≈ 85 km/s * (5/10) ≈ 42.5..85 km/s`):
    //    Around an equilateral 5,000 ly triangle in a linear shear flow `v_y(x) = (dv/dx) x` with
    //    `Oort A - B ≈ 27 km/s/kpc = 8.28 km/s / kly`: across base 5 kly and height 4.33 kly,
    //    circulation `∮ v · dx / c = (dv/dx) * Area / c`:
    let area_kly2 = 0.5 * 5.0 * (5.0 * 0.866_025_4);
    let dv_dx_per_kly_c = 8.28 / 299_792.458; // (km/s / kly) / c
    // Note: if two polities instead synchronize to local peculiar velocities Δv = 85 km/s = 2.835e-4 c:
    let peculiar_holonomy_yr = (85.0 / 299_792.458) * 5_000.0;
    let _shear_only_yr = dv_dx_per_kly_c * area_kly2 * 1_000.0;

    let triangle_min_mouth_clearance_yr = 3.0 * (1_382.0 / AU_PER_LY);

    // 2. Solar photosphere gravitational redshift `G M_sun / (R_sun c^2) = 1.4766 km / 695,700 km`:
    let z_sun = 1.476_625 / 695_700.0;
    let sec_per_yr = 365.25 * 86_400.0;
    let solar_surface_redshift_sec_per_yr = z_sun * sec_per_yr;

    // 3. Stellar-interior Comms Relay (`K_10000`) router diameter `~ 2 R_sun = 4.64 light-seconds`:
    //    With differential potential `Δ(GM/Rc^2) = 1.0e-6` between two host stars, drift is
    //    `31.5576 s/yr`; accumulating a pairwise clock discrepancy of `4.64 s` takes 53.7 days.
    //    An actual cycle depends on the *within-host* difference between its two ports.
    let router_perimeter_sec = (2.0 * 695_700.0) / 299_792.458; // 4.6412 light-seconds
    let drift_sec_per_day = 1.0e-6 * 86_400.0;
    let stellar_comms_collapse_days = router_perimeter_sec / drift_sec_per_day;

    SecularDriftAudit {
        pairwise_comoving_holonomy_yr: peculiar_holonomy_yr,
        triangle_min_mouth_clearance_yr,
        solar_surface_redshift_sec_per_yr,
        stellar_comms_collapse_days,
    }
}

/// Checks single-wormhole vs N-wormhole Roman-ring Buy Time Machine compute speedup (`v_mote -> c`).
pub fn buy_time_machine_speedup(
    num_wormholes: usize,
    shift_per_wormhole_yr: f64,
    ambient_hop_ly: f64,
    mote_beta: f64,
) -> Result<f64, &'static str> {
    if ambient_hop_ly <= shift_per_wormhole_yr {
        return Err("supercritical or null Roman ring: triggers Visser collapse");
    }
    let compute_yr = (num_wormholes as f64) * (ambient_hop_ly / mote_beta);
    let home_wait_yr = compute_yr - (num_wormholes as f64) * shift_per_wormhole_yr;
    if home_wait_yr <= 0.0 {
        return Err("mote trajectory closes a timelike curve");
    }
    Ok(compute_yr / home_wait_yr)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::static_net::ChronologyReport;

    #[test]
    fn galaxy_seed_optimizer_and_ball_intersection() {
        let ends = [Vec3::new(3.0, 4.0, 0.0), Vec3::new(3.0, -4.0, 0.0)];
        // The perpendicular bisector contains the seed origin. With z the
        // distance from the midpoint toward it, stationarity gives z=4²/(sT−3).
        let z = 16.0 / (FORGE_SEED_BETA * 11.0 - 3.0);
        assert!(best_seeded_forge(ends, 11.0).dist(Vec3::new(3.0 - z, 0.0, 0.0)) < 1e-12);
        assert!(best_seeded_forge(ends, 7.0).norm() < 1e-12);
        assert_eq!(nearest_seed_distance(ends, 4.0), 3.0);
        assert_eq!(nearest_seed_distance(ends, 5.0), 0.0);
        let asym = [Vec3::new(0.0, 0.0, 0.0), Vec3::new(7.0, 0.0, 0.0)];
        assert!((nearest_seed_distance(asym, 4.0) - 3.0).abs() < 1e-12);
    }

    #[test]
    fn galaxy_tilted_foliation_delivers_to_the_moving_ports() {
        let star = Star::new("A", Vec3::new(6.0, 2.0, -1.0), Vec3::new(0.15, -0.31, 0.09));
        let normal = Vec3::new(-0.12, 0.13, 0.24);
        let origin = Vec3::new(0.1, 1.0, 3.0);
        let era = 18.0;
        let docked = docked_relay(&star, origin, normal, era, 2);
        for (i, &port) in docked.ports.iter().enumerate() {
            let event = Event4::new(era, port).boost(normal.scale(-1.0));
            let physical = port_star(&star, i, 2, 0.09).position(event.t);
            assert!(event.x.add(origin).dist(physical) < 1e-12);
        }
    }

    #[test]
    fn galaxy_deployment_measure_matches_spatial_grids() {
        // Integrate the allowed time at each spatial grid midpoint. This uses
        // only point-to-port distances, independent of all disk/lens formulas.
        let stars = [
            Star::new("A", Vec3::new(-0.3, 0.1, 0.2), Vec3::ZERO),
            Star::new("B", Vec3::new(0.6, 0.3, -0.1), Vec3::ZERO),
        ];
        let mut e = moving_trunk_schedule(&stars, Vec3::ZERO, Vec3::ZERO, 2., 0.6, 0.01)
            .unwrap()
            .remove(0);
        let width = 2. * e.beta_cap * e.era_yr;
        let side = 112;
        let dx = width / side as f64;
        let center = e.endpoints_ly[0].add(e.endpoints_ly[1]).scale(0.5);
        let mut prep = 0.;
        let mut seeded = 0.;
        for i in 0..side {
            for j in 0..side {
                for k in 0..side {
                    let coord = |n| (n as f64 + 0.5) * dx - 0.5 * width;
                    let pos = center.add(Vec3::new(coord(i), coord(j), coord(k)));
                    let latest = e.era_yr - e.longer_arm(pos) / e.beta_cap;
                    prep += latest.max(0.);
                    seeded += (latest - pos.norm() / FORGE_SEED_BETA).max(0.);
                }
            }
        }
        assert!((prep * dx.powi(3) / e.prepositioned_spacetime_volume_ly3_yr() - 1.).abs() < 1e-4);
        assert!((seeded * dx.powi(3) / e.seeded_spacetime_volume_ly3_yr() - 1.).abs() < 1e-4);
        for d in [0., 0.7, 1.6, 2.4, 3.] {
            e.chord_ly = d;
            let dx = d / 20000.;
            let grid = (0..20000)
                .map(|i| {
                    let x = (i as f64 + 0.5) * dx;
                    dx * (e.era_yr - x.max(d - x) / e.beta_cap).max(0.)
                })
                .sum::<f64>();
            assert!((grid - e.prepositioned_chord_area_ly_yr()).abs() < 1e-8);
        }
        assert_eq!(e.prepositioned_spacetime_volume_ly3_yr(), 0.);
        e.endpoints_ly = [Vec3::ZERO; 2];
        e.chord_ly = 0.;
        e.launch_window_yr = Some((0., e.era_yr));
        let sphere = std::f64::consts::PI * e.era_yr.powi(4) / 3.;
        let b = e.beta_cap;
        let s = FORGE_SEED_BETA;
        assert!(
            (e.prepositioned_spacetime_volume_ly3_yr() / (sphere * b.powi(3)) - 1.).abs() < 1e-13
        );
        assert!(
            (e.seeded_spacetime_volume_ly3_yr() / (sphere * (s * b / (s + b)).powi(3)) - 1.).abs()
                < 1e-13
        );
        // Coincident off-origin docks with a delayed first feasible launch.
        // Here each time slice is an ordinary unequal-sphere intersection.
        let dist = 1.5;
        e.endpoints_ly = [Vec3::new(0., dist, 0.); 2];
        let first = (dist - b * e.era_yr) / (s - b);
        e.launch_window_yr = Some((first, e.era_yr));
        let dt = (e.era_yr - first) / 20000.;
        let reference = (0..20000)
            .map(|i| {
                let t = first + (i as f64 + 0.5) * dt;
                let r = b * (e.era_yr - t);
                let seed = s * t;
                if seed >= dist + r {
                    return 4. * std::f64::consts::PI * r.powi(3) / 3.;
                }
                std::f64::consts::PI
                    * (r + seed - dist).powi(2)
                    * (dist * dist + 2. * dist * (r + seed) - 3. * (r - seed).powi(2))
                    / (12. * dist)
            })
            .sum::<f64>()
            * dt;
        assert!((e.seeded_spacetime_volume_ly3_yr() / reference - 1.).abs() < 1e-9);
        e.launch_window_yr = None;
        assert_eq!(e.seeded_spacetime_volume_ly3_yr(), 0.);
    }

    #[test]
    fn galaxy_real_deployment_windows() {
        use crate::galaxy::{catalog, Cohort, MIN_MOUTH_HOP_LY};
        let stars = catalog(Cohort::Terragen).unwrap();
        let vega = stars.iter().find(|s| s.name == "Vega").unwrap().pos_ly;
        let schedule = moving_trunk_schedule(
            &stars,
            vega,
            Vec3::ZERO,
            OA_WORMHOLE_ERA_YEARS,
            OA_MAX_LINELAYER_BETA,
            MIN_MOUTH_HOP_LY,
        )
        .unwrap();
        assert_eq!(schedule.len(), 7875);
        let mut ranges = [(f64::INFINITY, 0_f64); 3];
        for e in &schedule {
            let metrics = [
                e.prepositioned_chord_area_ly_yr(),
                e.prepositioned_spacetime_volume_ly3_yr(),
                e.seeded_spacetime_volume_ly3_yr(),
            ];
            assert!(metrics[2] > 0. && metrics[2] <= metrics[1]);
            for (range, &x) in ranges.iter_mut().zip(&metrics) {
                range.0 = range.0.min(x);
                range.1 = range.1.max(x);
            }
            let reference = match (stars[e.u].hip, stars[e.v].hip) {
                (Some(28500), Some(89596)) => Some(47_980_702_094.19),
                (Some(89596), Some(40233)) => Some(67_552_771_175.93),
                _ => None,
            };
            if let Some(seed_volume_64_point) = reference {
                assert!((metrics[2] / seed_volume_64_point - 1.).abs() < 1e-10);
                eprintln!(
                    "volumes {} – {} {metrics:?}",
                    stars[e.u].name, stars[e.v].name
                );
            }
        }
        eprintln!("volume ranges {ranges:?}");
        let net = docked_trunk_network(&schedule, None).unwrap();
        assert_eq!(net.mouths.len(), 15_750);
        let forward_01 = 0;
        let forward_12 = 2 * (stars.len() - 1);
        let reverse_02 = 3;
        let triangle = [forward_01, forward_12, reverse_02];
        let bound: f64 = triangle
            .iter()
            .map(|&t| schedule[t / 2].chronology_slack_yr)
            .sum();
        for start in [0.0, 1000.0, 8300.0] {
            assert!(net.round_trip(&triangle, start).unwrap() - start >= bound);
        }
        let mut residuals = vec![0.0; schedule.len()];
        residuals[0] = schedule[0].proper_offset_window_yr().1;
        assert!(docked_trunk_network(&schedule, Some(&residuals)).is_err());
        for e in &schedule {
            assert!(e.min_beta < e.beta_cap);
            let (t0, t1) = e.launch_window_yr.unwrap();
            assert!(t0 <= e.launch_yr + 1e-8 && e.launch_yr <= t1 + 1e-8);
            let (speed, turns) = e.cruise_turns(e.forge_pos_ly, e.launch_yr).unwrap();
            assert!((speed - e.min_beta).abs() < 1e-12);
            for (j, &turn) in turns.iter().enumerate() {
                let flown = e.forge_pos_ly.dist(turn) + turn.dist(e.endpoints_ly[j]);
                assert!((flown - speed * (e.era_yr - e.launch_yr)).abs() < 1e-8);
            }
            if let Some((f0, f1)) = e.chord_zone {
                for f in [f0, 0.5, f1] {
                    let forge =
                        e.endpoints_ly[0].add(e.endpoints_ly[1].sub(e.endpoints_ly[0]).scale(f));
                    assert!(e.launch_at_forge(forge).is_some());
                }
            }
            assert!(e.chronology_slack_yr > 0.0);
        }
        let extremes = |metric: fn(&MovingTrunkWindow) -> f64| {
            schedule
                .iter()
                .map(metric)
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), x| {
                    (lo.min(x), hi.max(x))
                })
        };
        eprintln!(
            "moving schedule: chord {:?}, preseeded beta {:?}, seeded beta {:?}, headroom {:?}",
            extremes(|e| e.chord_ly),
            extremes(|e| 0.5 * e.chord_ly / e.era_yr),
            extremes(|e| e.min_beta),
            extremes(|e| e.speed_headroom)
        );
        eprintln!("seeded launches earliest {:?}, latest {:?}; selected launch {:?}; passive hop slack {:?}",
            extremes(|e| e.launch_window_yr.unwrap().0), extremes(|e| e.launch_window_yr.unwrap().1),
            extremes(|e| e.launch_yr), extremes(|e| e.chronology_slack_yr));
        eprintln!("prepositioned chord zone width at t=0 {:?}; seeded chord locations available for {}, Vega alone for {}",
            extremes(|e| { let z=e.prepositioned_chord_zone(0.0).unwrap(); z.1-z.0 }),
            schedule.iter().filter(|e| e.chord_zone.is_some()).count(),
            schedule.iter().filter(|e| e.launch_at_forge(Vec3::ZERO).is_some()).count());
        for (label, worst) in [
            (
                "largest minimum beta",
                schedule
                    .iter()
                    .max_by(|a, b| a.min_beta.total_cmp(&b.min_beta))
                    .unwrap(),
            ),
            (
                "longest chord",
                schedule
                    .iter()
                    .max_by(|a, b| a.chord_ly.total_cmp(&b.chord_ly))
                    .unwrap(),
            ),
        ] {
            eprintln!("{}: {} – {}: chord {:.8}, beta {:.10}, forge {:?}, launch {:.8}, window {:?}, chord zone {:?}",
                label, stars[worst.u].name, stars[worst.v].name, worst.chord_ly,
                worst.min_beta, worst.forge_pos_ly, worst.launch_yr, worst.launch_window_yr, worst.chord_zone);
        }
    }

    #[test]
    fn canon_sphere_packing_confirms_footnote_2_inversion() {
        let (r_relay, r_relay_typo) = relay_cluster_radii_ly(301, 1_382.0);
        let (r_sr, _) = relay_cluster_radii_ly(424, 1_382.0);
        let (r_gal, _) = relay_cluster_radii_ly(5_260, 1_382.0);

        // Exact `(N / k)^(1/3) r` reproduces `0.08 ly`, `0.09 ly`, `0.21 ly` in `Wormhole Nexus, The`:
        assert!((r_relay - 0.0809).abs() < 0.002, "r_relay = {r_relay}");
        assert!((r_sr - 0.0907).abs() < 0.002, "r_sr = {r_sr}");
        assert!((r_gal - 0.2100).abs() < 0.002, "r_gal = {r_gal}");
        // Whereas printed Footnote [2] `(k * N)^(1/3) r` gives 0.066 ly instead of 0.08 ly:
        assert!((r_relay_typo - 0.0662).abs() < 0.002, "typo = {r_relay_typo}");
    }

    #[test]
    fn one_sided_k126_fails_era_budget_while_bilateral_schedule_succeeds_and_is_safe() {
        let nodes = build_canon_126_super_relays();
        assert_eq!(nodes.len(), 126);

        // Test one-sided deployment against BOTH radial conical foliation `ψ(x) = κ(0.74) ||x||`
        // AND linear gradient foliation `ψ(x) = 0.40 * x`:
        let k74 = linelayer_shift_per_ly(OA_MAX_LINELAYER_BETA);
        let radial_psi: Vec<f64> = nodes.iter().map(|n| k74 * n.pos_ly.norm()).collect();
        let rep_radial = analyze_one_sided_deployment_bottleneck(&nodes, &radial_psi, 0.18);
        assert_eq!(rep_radial.num_links, 7_875);
        assert!(
            rep_radial.min_required_beta < 0.01,
            "expected <0.01c crawl on same-ring chords, got {}",
            rep_radial.min_required_beta
        );
        assert!(
            rep_radial.max_flight_years > 200_000.0,
            "expected >200 kyr flight, got {}",
            rep_radial.max_flight_years
        );

        let linear_psi: Vec<f64> = nodes.iter().map(|n| 0.40 * n.pos_ly.0[0]).collect();
        let rep_linear = analyze_one_sided_deployment_bottleneck(&nodes, &linear_psi, 0.18);
        assert!(rep_linear.max_flight_years > 100_000.0);

        // Now synthesize the bilateral inner-forge / 0.9c-Neumann-midpoint schedule:
        let sched = synthesize_bilateral_k126_schedule(&nodes, 0.90);
        assert_eq!(sched.len(), 7_875);
        let max_completion = sched
            .iter()
            .map(|e| e.completion_time_yr)
            .fold(0.0_f64, f64::max);
        // Every single one of the 7,875 trunk wormholes finishes within the 8,332-year Wormhole Era!
        assert!(
            max_completion < OA_WORMHOLE_ERA_YEARS,
            "max_completion = {max_completion} vs era {OA_WORMHOLE_ERA_YEARS}"
        );
        let kappa = verify_k126_foliation_fast(&nodes, &sched).expect("K_126 foliation must be valid");
        assert!(kappa < 1e-12);

        // Also test a 15-node full-mesh subset (`K_15`, 210 mouths) through the full 3D mouth-level
        // Bellman-Ford + McShane-Whitney verifier to confirm mouth-packing geometry has zero CTCs:
        let sub_nodes = &nodes[..15];
        let sub_sched = synthesize_bilateral_k126_schedule(sub_nodes, 0.90);
        let sub_net = build_k126_mouth_network(sub_nodes, &sub_sched);
        match sub_net.check_chronology(true) {
            ChronologyReport::Safe(cert) => {
                assert!(sub_net.verify_certificate(&cert, 1e-9));
                assert_eq!(cert.kappa, 0.0);
            }
            ChronologyReport::Violated(v) => panic!("unexpected violation: {v:?}"),
        }
    }

    #[test]
    fn secular_drift_and_roman_btm_audits_hold() {
        let audit = compute_secular_drift_audit();
        assert!(audit.pairwise_comoving_holonomy_yr > 20.0 * audit.triangle_min_mouth_clearance_yr);
        assert!((audit.solar_surface_redshift_sec_per_yr - 67.0).abs() < 0.5);
        assert!(audit.stellar_comms_collapse_days < 60.0);

        // Ryan B's single-wormhole 0.7071c BTM at 0.99c mote speed -> ~1.695x (+69.5%):
        let sigma_707 = 10.0 * (2.0_f64.sqrt() - 1.0);
        let g1 = buy_time_machine_speedup(1, sigma_707, 10.0, 0.99).unwrap();
        assert!((g1 - 1.695).abs() < 0.01, "g1 = {g1}");

        // 3-wormhole sub-critical Roman BTM (each σ = 4.08 yr, polygon side l = 4.13 ly): > 75x speedup!
        let g3 = buy_time_machine_speedup(3, 4.08, 4.13, 0.999).unwrap();
        assert!(g3 > 75.0, "g3 = {g3}");
    }
}
