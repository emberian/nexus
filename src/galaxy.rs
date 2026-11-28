//! Measured stellar worldlines and clock identifications for the Traversable Nexus.
//! Coordinates are heliocentric equatorial, in Julian years and light-years with c = 1.
//! The inertial extrapolation is an engineering experiment on catalog point estimates.
//! A link commissioned with equal mouth ages thereafter transports **proper time**.
//! Enforcing simultaneity continuously is a different transfer law.
//!
//! Load the radial growth sequence with [`catalog`]. [`router_census`] tests fixed
//! switch times. [`physical_port_prefix_audit`] and [`port_triangle_report`] resolve
//! the individual mouths and their vacuum light paths. [`calibration_tolerance`]
//! and [`port_calibration_tolerance`] bracket the worst shared forge error for
//! triangles. [`all_cycle_calibration`] audits all reduced routed walks.
//! [`crate::nexus_canon::moving_trunk_schedule`] returns the construction
//! and operating windows of the same physical mesh.

use crate::spacetime::{Event4, Vec3, AU_PER_LY};
use crate::static_net::StaticNetwork;
use crate::worldline_net::{PiecewiseWorldline, WorldlineNetwork};

pub const LY_PER_PC: f64 = 3.261_563_777;
pub const KM_S_PER_C: f64 = 299_792.458;
pub const MIN_MOUTH_HOP_LY: f64 = 1_382.0 / AU_PER_LY;
pub const CLUSTER_RADIUS_LY: f64 = 0.09;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cohort {
    Nearby,
    Terragen,
}

#[derive(Clone, Debug)]
pub struct Star {
    pub hyg_id: Option<u32>,
    pub hip: Option<u32>,
    pub gaia_dr3_id: Option<u64>,
    pub name: String,
    pub pos_ly: Vec3,
    /// dx/dt in the catalogue frame, in units of c.
    pub vel: Vec3,
}

impl Star {
    pub fn new(name: impl Into<String>, pos_ly: Vec3, vel: Vec3) -> Self {
        Self {
            name: name.into(),
            pos_ly,
            vel,
            hyg_id: None,
            hip: None,
            gaia_dr3_id: None,
        }
    }

    pub fn position(&self, t: f64) -> Vec3 {
        self.pos_ly.add(self.vel.scale(t))
    }

    pub fn proper_rate(&self) -> f64 {
        (1.0 - self.vel.norm_sq()).sqrt()
    }

    pub fn proper_time(&self, t: f64) -> f64 {
        self.proper_rate() * t
    }

    fn validate(&self) -> Result<(), String> {
        if self.pos_ly.norm().is_finite() && self.vel.norm() < 1.0 {
            Ok(())
        } else {
            Err(format!(
                "invalid stellar position or velocity for {}",
                self.name
            ))
        }
    }

    /// Proper zero is the mouth's event on the catalogue t=0 slice.
    pub fn worldline(&self, coord_window: (f64, f64)) -> Result<PiecewiseWorldline, String> {
        self.validate()?;
        let (lo, hi) = coord_window;
        if !(lo.is_finite() && hi.is_finite() && lo < hi) {
            return Err("a finite nonempty worldline interval is required".into());
        }
        Ok(PiecewiseWorldline::inertial(
            self.name.clone(),
            Event4::new(0.0, self.pos_ly),
            self.vel,
            self.proper_time(lo),
            self.proper_time(hi),
        ))
    }
}

/// Load one distance-ordered cohort. Coordinates and velocities are both converted from
/// catalogue parsecs using the same factor. Multiply `vel` by `KM_S_PER_C` for km/s.
pub fn catalog(cohort: Cohort) -> Result<Vec<Star>, String> {
    let tag = match cohort {
        Cohort::Nearby => "A",
        Cohort::Terragen => "B",
    };
    let mut stars = Vec::new();
    for (line_num, line) in include_str!("../data/hyg_kinematic_stars.tsv")
        .lines()
        .enumerate()
    {
        if line.is_empty() || line.starts_with('#') || line.starts_with("cohort\t") {
            continue;
        }
        let fields: Vec<_> = line.split('\t').collect();
        let malformed = || format!("invalid stellar catalogue row {}", line_num + 1);
        if fields.len() != 11 || !matches!(fields[0], "A" | "B") {
            return Err(malformed());
        }
        if fields[0] != tag {
            continue;
        }
        let component = |i: usize| {
            fields[i]
                .parse::<f64>()
                .map(|v| v * LY_PER_PC)
                .map_err(|_| malformed())
        };
        let hip_id = |i: usize| {
            if fields[i].is_empty() {
                Ok(None)
            } else {
                fields[i].parse::<u32>().map(Some).map_err(|_| malformed())
            }
        };
        let star = Star {
            hyg_id: hip_id(1)?,
            hip: hip_id(2)?,
            name: fields[3].into(),
            pos_ly: Vec3::new(component(4)?, component(5)?, component(6)?),
            vel: Vec3::new(component(7)?, component(8)?, component(9)?),
            gaia_dr3_id: if matches!(fields[10], "" | "-") {
                None
            } else {
                Some(fields[10].parse().map_err(|_| malformed())?)
            },
        };
        star.validate()?;
        stars.push(star);
    }
    if stars.is_empty() {
        return Err("empty stellar cohort".into());
    }
    Ok(stars)
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SyncConvention {
    /// One forge per physical link. Reverse traversal uses the inverse identification.
    LocalStarRest { forge_at_src: bool },
    /// Arithmetic mean of catalogue three-velocities, as specified by the convention.
    /// A relativistic center-of-momentum frame would require endpoint masses.
    LocalBarycentricPairMean,
    /// The home mouth stays with the source. Its twin intercepts the moving target
    /// on a straight cruise of the stated speed in the source's inertial frame.
    OneSidedRelativisticTow { cruise_beta: f64 },
    /// In the frame boosted by U, leaves are t' - p·x' = constant.
    NexusFoliationFrame {
        frame_vel: Vec3,
        potential_slope: Vec3,
    },
}

pub const HELIOCENTRIC_FOLIATION: SyncConvention = SyncConvention::NexusFoliationFrame {
    frame_vel: Vec3::ZERO,
    potential_slope: Vec3::ZERO,
};

/// Pull back t'−p·x' under a Lorentz boost and normalize the coefficient of t to one.
pub fn foliation_normal(frame_vel: Vec3, potential_slope: Vec3) -> Result<Vec3, String> {
    if !(frame_vel.norm() < 1.0 && potential_slope.norm() < 1.0) {
        return Err("the boost and the potential gradient must be subluminal".into());
    }
    let gamma = 1.0 / (1.0 - frame_vel.norm_sq()).sqrt();
    let uv = frame_vel.dot(potential_slope);
    Ok(frame_vel
        .scale(gamma + gamma * gamma / (gamma + 1.0) * uv)
        .add(potential_slope)
        .scale(1.0 / (gamma * (1.0 + uv))))
}

/// Exact coordinate time jump between events simultaneous in the frame moving at b.
/// With entry time t and d=x_j(t)−x_i(t), Lorentz simultaneity gives
/// Δt=b·(d+v_j Δt), including the motion during the jump.
pub fn simultaneous_jump(src: &Star, dst: &Star, t: f64, b: Vec3) -> Result<f64, String> {
    src.validate()?;
    dst.validate()?;
    if !(b.norm() < 1.0 && t.is_finite()) {
        return Err("invalid synchronization frame or epoch".into());
    }
    Ok(b.dot(dst.position(t).sub(src.position(t))) / (1.0 - b.dot(dst.vel)))
}

/// Catalogue time at which a host meets t−b·x = epoch.
fn leaf_time(star: &Star, epoch: f64, b: Vec3) -> f64 {
    (epoch + b.dot(star.pos_ly)) / (1.0 - b.dot(star.vel))
}

/// Operate with equal leaf time on every traversal, including after commissioning.
/// Unlike a passive equal-age throat, this affine proper-time map generally has slope ≠ 1.
pub fn maintained_transfer(src: &Star, dst: &Star, tau: f64, b: Vec3) -> Result<f64, String> {
    let t = tau / src.proper_rate();
    Ok(dst.proper_time(t + simultaneous_jump(src, dst, t, b)?))
}

/// A forge's error is an additive error in the catalogue components of the effective
/// normal b. Calibrate through the *intended* source event on the common epoch leaf.
/// Reusing one error vector on every link owned by this forge preserves correlations.
pub fn calibrated_offset(
    src: &Star,
    dst: &Star,
    epoch: f64,
    b: Vec3,
    error: Vec3,
    bound: f64,
) -> Result<f64, String> {
    if !(b.norm() < 1.0 && bound.is_finite() && error.norm() <= bound) {
        return Err("invalid leaf normal or forge calibration outside its bound".into());
    }
    let t = leaf_time(src, epoch, b);
    let jump = simultaneous_jump(src, dst, t, b.add(error))?;
    Ok((dst.proper_rate() - src.proper_rate()) * t + dst.proper_rate() * jump)
}

#[derive(Clone, Copy, Debug)]
struct Commission {
    offset: f64,
    /// Earliest operational events after a tow, in catalogue coordinates.
    docking: Option<(f64, f64)>,
}

/// Earliest positive solution |r+v t|=βt. The rationalized near root also covers a
/// target faster than the ship approaching from ahead.
fn cruise_intercept(r: Vec3, v: Vec3, beta: f64) -> Result<f64, String> {
    if !(beta > 0.0 && beta < 1.0) {
        return Err("cruise speed must lie strictly between 0 and c".into());
    }
    let r2 = r.norm_sq();
    if r2 == 0.0 {
        return Ok(0.0);
    }
    let rv = r.dot(v);
    let a = beta * beta - v.norm_sq();
    let disc = rv * rv + a * r2;
    if disc < 0.0 {
        return Err("target cannot be intercepted at this cruise speed".into());
    }
    let root = disc.sqrt();
    let t = if rv < 0.0 {
        r2 / (root - rv)
    } else if a > 0.0 {
        (rv + root) / a
    } else {
        f64::INFINITY
    };
    if t.is_finite() {
        Ok(t)
    } else {
        Err("target recedes beyond the cruise-speed cone".into())
    }
}

fn commission(
    src: &Star,
    dst: &Star,
    epoch: f64,
    convention: SyncConvention,
) -> Result<Commission, String> {
    src.validate()?;
    dst.validate()?;
    if !epoch.is_finite() {
        return Err("invalid calibration epoch".into());
    }
    let normal = match convention {
        SyncConvention::LocalStarRest { forge_at_src } => {
            if forge_at_src {
                src.vel
            } else {
                dst.vel
            }
        }
        SyncConvention::LocalBarycentricPairMean => src.vel.add(dst.vel).scale(0.5),
        SyncConvention::NexusFoliationFrame {
            frame_vel,
            potential_slope,
        } => {
            let b = foliation_normal(frame_vel, potential_slope)?;
            return Ok(Commission {
                offset: dst.proper_time(leaf_time(dst, epoch, b))
                    - src.proper_time(leaf_time(src, epoch, b)),
                docking: None,
            });
        }
        SyncConvention::OneSidedRelativisticTow { cruise_beta } => {
            // Put the source launch at the origin of the forge frame. Use the target's
            // boosted four-velocity to avoid differencing nearly equal positions.
            let e = Event4::new(0.0, dst.position(epoch).sub(src.position(epoch))).boost(src.vel);
            let q = Event4::new(1.0, dst.vel).boost(src.vel);
            let v = q.x.scale(1.0 / q.t);
            let duration = cruise_intercept(e.x.sub(v.scale(e.t)), v, cruise_beta)?;
            let dst_elapsed = (duration - e.t) / q.t;
            let carried_age = duration * (1.0 - cruise_beta * cruise_beta).sqrt();
            return Ok(Commission {
                offset: (dst.proper_rate() - src.proper_rate()) * epoch
                    + dst.proper_time(dst_elapsed)
                    - carried_age,
                docking: Some((epoch + duration / src.proper_rate(), epoch + dst_elapsed)),
            });
        }
    };
    let jump = simultaneous_jump(src, dst, epoch, normal)?;
    Ok(Commission {
        offset: (dst.proper_rate() - src.proper_rate()) * epoch + dst.proper_rate() * jump,
        docking: None,
    })
}

/// Passive proper-clock translation τ_dst−τ_src. Local simultaneity is commissioned
/// at a source entry on catalogue time `epoch`. Nexus calibration uses the single
/// leaf through (epoch, 0) for every forge. For a tow, `epoch` is the launch time.
pub fn commissioned_offset(
    src: &Star,
    dst: &Star,
    epoch: f64,
    convention: SyncConvention,
) -> Result<f64, String> {
    Ok(commission(src, dst, epoch, convention)?.offset)
}

/// Place a physical port on a golden spiral in the host rest frame; transform its
/// offset to a simultaneous catalogue displacement (Lorentz contraction along v).
pub fn port_star(host: &Star, slot: usize, degree: usize, radius: f64) -> Star {
    assert!(slot < degree && radius.is_finite() && radius >= 0.0);
    let z = 1.0 - 2.0 * (slot as f64 + 0.5) / degree as f64;
    let phi = slot as f64 * std::f64::consts::PI * (3.0 - 5.0_f64.sqrt());
    let s = (1.0 - z * z).sqrt();
    let offset = Vec3::new(s * phi.cos(), s * phi.sin(), z).scale(radius);
    let contracted = offset.sub(
        host.vel
            .scale(offset.dot(host.vel) / (1.0 + host.proper_rate())),
    );
    let mut port = host.clone();
    port.pos_ly = host.pos_ly.add(contracted);
    port.name = format!("{} port {}", host.name, slot + 1);
    port
}

fn for_each_link(
    stars: &[Star],
    radius: f64,
    mut add: impl FnMut(usize, usize, Star, Star) -> Result<(), String>,
) -> Result<(), String> {
    if !(radius >= 0.0 && radius.is_finite()) {
        return Err("invalid port radius".into());
    }
    for (i, si) in stars.iter().enumerate() {
        si.validate()?;
        for (j, sj) in stars.iter().enumerate().skip(i + 1) {
            let a = port_star(si, j - 1, stars.len() - 1, radius);
            let b = port_star(sj, i, stars.len() - 1, radius);
            add(i, j, a, b)?;
        }
    }
    Ok(())
}

/// Build distinct moving worldlines for both mouths of every trunk. Link order is
/// lexicographic, forward i<j then inverse. Exterior paths use full vacuum light cones.
pub fn moving_mouth_network(
    stars: &[Star],
    convention: SyncConvention,
    calibration_epoch: f64,
    radius_ly: f64,
    coord_window: (f64, f64),
) -> Result<WorldlineNetwork, String> {
    let mut net = WorldlineNetwork::new();
    for_each_link(stars, radius_ly, |_, _, a, b| {
        let c = commission(&a, &b, calibration_epoch, convention)?;
        let (open_a, open_b) = c.docking.unwrap_or((coord_window.0, coord_window.0));
        let u = net.add_mouth(a.worldline((coord_window.0.max(open_a), coord_window.1))?);
        let v = net.add_mouth(b.worldline((coord_window.0.max(open_b), coord_window.1))?);
        net.add_bidirectional_wormhole(u, v, c.offset, 0.0);
        Ok(())
    })?;
    Ok(net)
}

/// Build the passive mesh with one bounded calibration error per forge. Each
/// lower-index source owns all its outward links. The zero-error network aligns
/// every commissioning event on the same leaf, including for tilted standards.
pub fn calibrated_mouth_network(
    stars: &[Star],
    normals: (Vec3, Vec3),
    calibration_epoch: f64,
    errors: &[Vec3],
    error_bound: f64,
    radius_ly: f64,
    coord_window: (f64, f64),
) -> Result<WorldlineNetwork, String> {
    if stars.len() != errors.len()
        || !error_bound.is_finite()
        || error_bound < 0.0
        || errors.iter().any(|e| !(e.norm() <= error_bound))
    {
        return Err("one bounded calibration error per forge is required".into());
    }
    let b = foliation_normal(normals.0, normals.1)?;
    let mut net = WorldlineNetwork::new();
    for_each_link(stars, radius_ly, |i, _, a, z| {
        let offset = calibrated_offset(&a, &z, calibration_epoch, b, errors[i], error_bound)?;
        let u = net.add_mouth(a.worldline(coord_window)?);
        let v = net.add_mouth(z.worldline(coord_window)?);
        net.add_bidirectional_wormhole(u, v, offset, 0.0);
        Ok(())
    })?;
    Ok(net)
}

/// Frozen-position comparison only. Sample the forward entry at snapshot time and
/// give the stationary reverse link its reciprocal jump. A moving equal-age reverse
/// sampled at this same coordinate time need not have that jump.
pub fn static_mouth_snapshot(
    stars: &[Star],
    convention: SyncConvention,
    calibration_epoch: f64,
    radius_ly: f64,
    snapshot: f64,
) -> Result<StaticNetwork, String> {
    if !snapshot.is_finite() {
        return Err("invalid snapshot time".into());
    }
    let mut net = StaticNetwork::new();
    for_each_link(stars, radius_ly, |i, j, a, b| {
        let c = commission(&a, &b, calibration_epoch, convention)?;
        let jump = ((a.proper_rate() - b.proper_rate()) * snapshot + c.offset) / b.proper_rate();
        if let Some((ta, tb)) = c.docking {
            if snapshot < ta || snapshot + jump < tb {
                return Err("snapshot precedes a tow's opening".into());
            }
        }
        let u = net.add_mouth(
            a.name.clone(),
            a.position(snapshot),
            50_000.0,
            3.4e28,
            Some(i),
        );
        let v = net.add_mouth(
            b.name.clone(),
            b.position(snapshot),
            50_000.0,
            3.4e28,
            Some(j),
        );
        net.add_bidirectional_wormhole(u, v, jump);
        Ok(())
    })?;
    Ok(net)
}

/// The specified prefix admits a closed timelike router walk. Vertex indices
/// refer to the input order, and the first vertex repeats at the end.
#[derive(Clone, Debug)]
pub struct RouterFailure {
    pub relay_count: usize,
    pub radius_ly: f64,
    pub cycle: Vec<usize>,
    pub return_shift_yr: f64,
}

#[derive(Clone, Debug)]
pub struct RouterCensus {
    pub triangle_count: usize,
    pub timelike_triangles: usize,
    pub null_triangles: usize,
    pub worst_triangle: [usize; 3],
    pub max_abs_holonomy_yr: f64,
    pub min_triangle_margin_yr: f64,
    pub first_ctc: Option<RouterFailure>,
}

// Store a physical link once and use its proper clock inverse on the return
// leg. Letting the reverse traversal choose a new forge changes the network.
fn router_offsets(
    stars: &[Star],
    epoch: f64,
    convention: SyncConvention,
) -> Result<Vec<Vec<f64>>, String> {
    if stars.len() < 3 || !epoch.is_finite() {
        return Err("a census needs three or more stars and a finite epoch".into());
    }
    let n = stars.len();
    let mut offsets = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in i + 1..n {
            let clock = commissioned_offset(&stars[i], &stars[j], epoch, convention)?;
            if !clock.is_finite() {
                return Err(format!("nonfinite clock offset on {i} to {j}"));
            }
            offsets[i][j] = clock;
            offsets[j][i] = -clock;
        }
    }
    Ok(offsets)
}

fn require_router_hop(hop_yr: f64) -> Result<(), String> {
    if hop_yr.is_finite() && hop_yr > 0.0 {
        Ok(())
    } else {
        Err("a router needs a positive finite proper transfer time".into())
    }
}

// Incremental Floyd–Warshall. Before pivot k, all internal vertices of every
// admitted path have index < k. A first negative cycle in prefix 0..=k must
// pass through k, hence dist[k][k] < 0 already detects it before relaxation.
fn first_router_cycle(offsets: &[Vec<f64>], hop_yr: f64) -> Option<(usize, Vec<usize>, f64)> {
    let n = offsets.len();
    let mut dist = offsets.to_vec();
    let mut next = vec![(0..n).collect::<Vec<_>>(); n];
    for (i, row) in dist.iter_mut().enumerate() {
        for (j, weight) in row.iter_mut().enumerate() {
            if j != i {
                *weight += hop_yr;
            }
        }
    }
    for k in 0..n {
        if dist[k][k] < 0.0 {
            let mut cycle = vec![k];
            let mut u = k;
            loop {
                let v = next[u][k];
                cycle.push(v);
                if v == k {
                    return Some((k + 1, cycle, dist[k][k]));
                }
                assert!(cycle.len() <= k + 1, "invalid shortest-path successor");
                u = v;
            }
        }
        for i in 0..n {
            let through_k = dist[i][k];
            for j in 0..n {
                let candidate = through_k + dist[k][j];
                if candidate < dist[i][j] {
                    dist[i][j] = candidate;
                    next[i][j] = next[i][k];
                }
            }
        }
    }
    None
}

fn triangle_extrema(offsets: &[Vec<f64>], hop_yr: f64) -> (usize, usize, [usize; 3], f64) {
    let mut max_abs = 0.0;
    let mut worst = [0, 1, 2];
    let mut timelike = 0;
    let mut null = 0;
    let clearance = 3.0 * hop_yr;
    for i in 0..offsets.len() {
        for j in i + 1..offsets.len() {
            for k in j + 1..offsets.len() {
                let abs_curl = (offsets[i][j] + offsets[j][k] - offsets[i][k]).abs();
                if abs_curl > max_abs {
                    max_abs = abs_curl;
                    worst = [i, j, k];
                }
                timelike += usize::from(abs_curl > clearance);
                null += usize::from(abs_curl == clearance);
            }
        }
    }
    (timelike, null, worst, max_abs)
}

/// Exact relay-clock return shifts for an inertial switched network. Each
/// throat identifies equal proper-time increments after commissioning. Each
/// local transfer takes exactly `hop_yr` in the host rest frame. This models
/// a fixed-latency router. A shell radius alone does not set that latency.
/// The audit describes the operating mesh after all links have opened.
/// Only trunk itineraries using these routers are included. The input order
/// is the growth order; the catalogue supplies heliocentric radial order.
///
/// For C = (i,...,i), F_C(τ) − τ = Σ c_ab + |C| h for *every* τ. We count
/// an unordered triangle once if either direction is timelike. The first
/// prefix is tested for cycles of every length, independently of the triangle
/// census. Equality is a null boundary, with floating-point comparisons
/// applied to the supplied catalogue values.
pub fn router_census(
    stars: &[Star],
    epoch: f64,
    convention: SyncConvention,
    hop_yr: f64,
) -> Result<RouterCensus, String> {
    require_router_hop(hop_yr)?;
    let offsets = router_offsets(stars, epoch, convention)?;
    let (timelike_triangles, null_triangles, worst_triangle, max_abs_holonomy_yr) =
        triangle_extrema(&offsets, hop_yr);
    let first_ctc = first_router_cycle(&offsets, hop_yr).map(|(relay_count, cycle, shift)| {
        let radius_ly = stars[..relay_count]
            .iter()
            .map(|s| s.position(epoch).norm())
            .fold(0.0_f64, f64::max);
        RouterFailure {
            relay_count,
            radius_ly,
            cycle,
            return_shift_yr: shift,
        }
    });
    let n = stars.len();
    Ok(RouterCensus {
        triangle_count: n * (n - 1) * (n - 2) / 6,
        timelike_triangles,
        null_triangles,
        worst_triangle,
        max_abs_holonomy_yr,
        min_triangle_margin_yr: 3.0 * hop_yr - max_abs_holonomy_yr,
        first_ctc,
    })
}

/// Exact triangle statistics for one physical assignment of mouths to relay ports.
/// Margins are return proper-time differences on the starting port, in Julian years.
#[derive(Debug, Clone)]
pub struct PortTriangleReport {
    pub triangles: usize,
    pub violating_triangles: usize,
    /// Smallest prefix containing a strictly violating triangle. Slots stay fixed as
    /// the catalogue grows, so adding a relay never moves an already deployed mouth.
    pub first_triangle_prefix: Option<usize>,
    pub minimum_margin_yr: f64,
    /// Physical traversal order; closing the last edge returns to the first relay.
    pub worst_cycle: [usize; 3],
    pub minimum_rest_port_spacing_ly: f64,
}

// For comoving ports with ages set to zero at catalogue t=0, the future null
// transfer in proper age is τ_out = τ_in + |d'| + γ v·d. Here d is the
// simultaneous catalogue separation; |d'| is the constant separation in the
// host rest frame. The odd term changes sign when the hop is reversed.
fn port_light_chord(d: Vec3, gamma_vel: Vec3) -> (f64, f64) {
    let odd = gamma_vel.dot(d);
    ((d.norm_sq() + odd * odd).sqrt(), odd)
}

/// Enumerate all unordered triples and both traversal directions on spherical
/// relays. The experiment admits an ambient null hop between the two distinct
/// ports of each visited relay. It counts triangles, independently of any
/// possible longer itineraries or shortcuts between different relay envelopes.
/// `epoch` is the epoch of commissioning; traversing these **passive** throats
/// later gives exactly the same return margin while all ports comove per host.
pub fn port_triangle_report(
    stars: &[Star],
    radius_ly: f64,
    epoch: f64,
    convention: SyncConvention,
) -> Result<PortTriangleReport, String> {
    let n = stars.len();
    if n < 3 || !radius_ly.is_finite() || radius_ly <= 0.0 || !epoch.is_finite() {
        return Err("a port triangle census needs at least three stars, a positive radius and a finite epoch".into());
    }
    let ports = PhysicalPorts::new(stars, radius_ly, epoch, convention)?;
    let offsets = &ports.clocks;
    let mut report = PortTriangleReport {
        triangles: 0,
        violating_triangles: 0,
        first_triangle_prefix: None,
        minimum_margin_yr: f64::INFINITY,
        worst_cycle: [0, 1, 2],
        minimum_rest_port_spacing_ly: f64::INFINITY,
    };
    for k in 2..n {
        for j in 1..k {
            for i in 0..j {
                let (di, oi) = ports.chord(i, k, j);
                let (dj, oj) = ports.chord(j, i, k);
                let (dk, ok) = ports.chord(k, j, i);
                let circulation =
                    offsets[i * n + j] + offsets[j * n + k] + offsets[k * n + i] + oi + oj + ok;
                let margin = di + dj + dk - circulation.abs();
                report.triangles += 1;
                report.minimum_rest_port_spacing_ly =
                    report.minimum_rest_port_spacing_ly.min(di.min(dj).min(dk));
                if margin < 0.0 {
                    report.violating_triangles += 1;
                    report.first_triangle_prefix.get_or_insert(k + 1);
                }
                if margin < report.minimum_margin_yr {
                    report.minimum_margin_yr = margin;
                    report.worst_cycle = if circulation > 0.0 {
                        [i, k, j]
                    } else {
                        [i, j, k]
                    };
                }
            }
        }
    }
    Ok(report)
}

/// Negative-cycle witness in physical turns, and a certificate for every earlier
/// prefix of the same fixed port layout. All margins are proper years.
#[derive(Debug, Clone)]
pub struct PortPrefixAudit {
    pub first_routed_ctc: Option<usize>,
    /// Each (host, incoming peer, outgoing peer) identifies a light-speed port turn.
    pub witness_turns: Vec<(usize, usize, usize)>,
    pub witness_margin_yr: Option<f64>,
    /// Catalogue date range of all witness events when starting at mid-era.
    pub witness_event_span: Option<(f64, f64)>,
    pub safe_routed_prefix: usize,
    pub potential_spread_yr: f64,
    /// If positive, all vacuum hops to a different host also increase the clock
    /// on the safe prefix, throughout the supplied finite coordinate-time window.
    pub cross_host_margin_yr: f64,
}

struct PhysicalPorts {
    n: usize,
    positions: Vec<Vec3>,
    clocks: Vec<f64>,
    gamma_vel: Vec<Vec3>,
}

impl PhysicalPorts {
    fn new(
        stars: &[Star],
        radius_ly: f64,
        calibration_epoch: f64,
        convention: SyncConvention,
    ) -> Result<Self, String> {
        let n = stars.len();
        let mut ports = PhysicalPorts {
            n,
            positions: vec![Vec3::ZERO; n * n],
            clocks: vec![0.; n * n],
            gamma_vel: stars
                .iter()
                .map(|s| s.vel.scale(1. / s.proper_rate()))
                .collect(),
        };
        for_each_link(stars, radius_ly, |i, j, a, b| {
            let c = commissioned_offset(&a, &b, calibration_epoch, convention)?;
            ports.positions[i * n + j] = a.pos_ly;
            ports.positions[j * n + i] = b.pos_ly;
            ports.clocks[i * n + j] = c;
            ports.clocks[j * n + i] = -c;
            Ok(())
        })?;
        Ok(ports)
    }

    fn chord(&self, host: usize, from: usize, to: usize) -> (f64, f64) {
        let base = host * self.n;
        port_light_chord(
            self.positions[base + to].sub(self.positions[base + from]),
            self.gamma_vel[host],
        )
    }

    fn turn_time(&self, host: usize, from: usize, to: usize) -> f64 {
        let (l, odd) = self.chord(host, from, to);
        l + odd
    }

    // Contract each reciprocal throat to one unknown: H at its lower-index port
    // is p_e, and at the other port is p_e+c_e. Q=τ-H is then exactly throat-invariant.
    fn link_id(&self, a: usize, b: usize) -> usize {
        a.max(b) * (a.max(b) - 1) / 2 + a.min(b)
    }

    fn end_shift(&self, host: usize, peer: usize) -> f64 {
        if peer < host {
            self.clocks[peer * self.n + host]
        } else {
            0.0
        }
    }

    fn solve(&self, m: usize) -> Result<PortDifferenceSolution, String> {
        let count = m * (m - 1) / 2;
        let mut p = vec![0.0; count];
        let mut pred = vec![None; count];
        // Debit makes a returned potential certify strict gain on every distinct
        // ambient turn. Recompute the undeformed sum before accepting a CTC.
        const DEBIT: f64 = 1e-11;
        for _ in 0..=count {
            let mut changed = None;
            for h in 0..m {
                for a in 0..m {
                    if h == a {
                        continue;
                    }
                    let e = self.link_id(h, a);
                    let base = p[e] + self.end_shift(h, a);
                    for b in 0..m {
                        if b == h || b == a {
                            continue;
                        }
                        let f = self.link_id(h, b);
                        let bound = base + self.turn_time(h, a, b) - self.end_shift(h, b) - DEBIT;
                        if p[f] > bound {
                            p[f] = bound;
                            pred[f] = Some((h, a, b));
                            changed = Some(f);
                        }
                    }
                }
            }
            let Some(mut end) = changed else {
                return Ok(PortDifferenceSolution::Safe(p));
            };
            // Follow predecessor turns back. This also catches a short negative
            // circuit immediately, without waiting for O(m²) complete sweeps.
            let mut seen = vec![false; count];
            let mut chain = vec![];
            while let Some((h, a, b)) = pred[end] {
                if seen[end] {
                    let begin = chain
                        .iter()
                        .position(|&(h, _, b)| self.link_id(h, b) == end)
                        .unwrap();
                    let mut turns = chain.split_off(begin);
                    turns.reverse();
                    let margin: f64 = turns
                        .iter()
                        .map(|&(h, a, b)| {
                            self.turn_time(h, a, b) + self.end_shift(h, a) - self.end_shift(h, b)
                        })
                        .sum();
                    if margin < -DEBIT {
                        return Ok(PortDifferenceSolution::Violated(turns, margin));
                    }
                    return Err(
                        "physical port cycle is within the numerical horizon tolerance".into(),
                    );
                }
                seen[end] = true;
                chain.push((h, a, b));
                end = self.link_id(h, a);
            }
        }
        Err("could not resolve physical port potentials".into())
    }
}

enum PortDifferenceSolution {
    Safe(Vec<f64>),
    Violated(Vec<(usize, usize, usize)>, f64),
}

/// Search all lengths by monotone prefix growth and bisection. The same physical
/// mouth slots stay in service for every prefix. The certificate uses exact
/// inertial null transfers within a relay and a conservative analytic bound
/// for *all* ambient inter-host shortcuts during the coordinate-time era.
pub fn physical_port_prefix_audit(
    stars: &[Star],
    radius_ly: f64,
    convention: SyncConvention,
    calibration_epoch: f64,
    era: (f64, f64),
) -> Result<PortPrefixAudit, String> {
    let n = stars.len();
    if n < 3
        || !era.0.is_finite()
        || !era.1.is_finite()
        || era.0 >= era.1
        || !calibration_epoch.is_finite()
        || radius_ly <= 0.0
    {
        return Err(
            "a port audit needs at least three hosts, a positive radius and a finite era".into(),
        );
    }
    if matches!(convention, SyncConvention::OneSidedRelativisticTow { .. }) {
        return Err(
            "prefix witness requires already commissioned trunks throughout the era".into(),
        );
    }
    let ports = PhysicalPorts::new(stars, radius_ly, calibration_epoch, convention)?;
    let mut lo = 2;
    let mut hi = 3;
    let mut potential = vec![0.0];
    let mut witness = vec![];
    let mut margin = None;
    while lo < n {
        match ports.solve(hi)? {
            PortDifferenceSolution::Safe(p) => {
                lo = hi;
                potential = p;
                hi = n.min(2 * lo);
            }
            PortDifferenceSolution::Violated(turns, cost) => {
                witness = turns;
                margin = Some(cost);
                break;
            }
        }
    }
    if margin.is_some() {
        while lo + 1 < hi {
            let mid = lo + (hi - lo) / 2;
            match ports.solve(mid)? {
                PortDifferenceSolution::Safe(p) => {
                    lo = mid;
                    potential = p;
                }
                PortDifferenceSolution::Violated(turns, cost) => {
                    hi = mid;
                    witness = turns;
                    margin = Some(cost);
                }
            }
        }
    }
    let mut h_min = f64::INFINITY;
    let mut h_max = f64::NEG_INFINITY;
    for h in 0..lo {
        for a in 0..lo {
            if h != a {
                let h_value = potential[ports.link_id(h, a)] + ports.end_shift(h, a);
                h_min = h_min.min(h_value);
                h_max = h_max.max(h_value);
            }
        }
    }
    let spread = h_max - h_min;
    let mut center_clearance = f64::INFINITY;
    for i in 0..lo {
        for j in i + 1..lo {
            let r = stars[i].pos_ly.sub(stars[j].pos_ly);
            let v = stars[i].vel.sub(stars[j].vel);
            let t = if v.norm_sq() > 0.0 {
                (-r.dot(v) / v.norm_sq()).clamp(era.0, era.1)
            } else {
                era.0
            };
            center_clearance = center_clearance.min(r.add(v.scale(t)).norm());
        }
    }
    let max_v = stars[..lo].iter().map(|s| s.vel.norm()).fold(0., f64::max);
    let min_s = stars[..lo].iter().map(Star::proper_rate).fold(1., f64::min);
    let max_s = stars[..lo].iter().map(Star::proper_rate).fold(0., f64::max);
    // Δt≥d/(1+max_v) by the triangle inequality. The difference between
    // host proper-clock rates costs at most max|t| (max_s-min_s).
    let cross = min_s * (center_clearance - 2. * radius_ly).max(0.) / (1. + max_v)
        - era.0.abs().max(era.1.abs()) * (max_s - min_s)
        - spread;
    let mut event_span = None;
    if !witness.is_empty() {
        let t0 = 0.5 * (era.0 + era.1);
        let mut tau = t0 * stars[witness[0].0].proper_rate();
        let mut t_min = t0;
        let mut t_max = t0;
        for (idx, &(h, a, b)) in witness.iter().enumerate() {
            tau += ports.turn_time(h, a, b);
            let t = tau / stars[h].proper_rate();
            t_min = t_min.min(t);
            t_max = t_max.max(t);
            let next_host = witness[(idx + 1) % witness.len()].0;
            if h != next_host {
                debug_assert_eq!(b, next_host);
                tau += ports.clocks[h * n + b];
                let t = tau / stars[b].proper_rate();
                t_min = t_min.min(t);
                t_max = t_max.max(t);
            }
        }
        event_span = Some((t_min, t_max));
    }
    Ok(PortPrefixAudit {
        first_routed_ctc: margin.map(|_| hi),
        witness_turns: witness,
        witness_margin_yr: margin,
        witness_event_span: event_span,
        safe_routed_prefix: lo,
        potential_spread_yr: spread,
        cross_host_margin_yr: cross,
    })
}

/// A bracket on the critical Euclidean velocity-error norm, in units of c.
/// The lower endpoint guarantees nonnegative return times on every triangle;
/// operate strictly below it to retain a positive margin. The upper endpoint
/// (if present) comes from an explicit violating triangle and owner errors.
#[derive(Clone, Debug)]
pub struct CalibrationTolerance {
    pub safe_beta: f64,
    pub failing_beta: Option<f64>,
    pub witness_triangle: [usize; 3],
    /// Directions of the errors on the lower two indices of the witness.
    pub witness_directions: [Vec3; 2],
}

/// Worst-case uniform ball around the zero-velocity, zero-slope Nexus frame.
/// Every bidirectional physical link has one owner (its lower-index star);
/// the same error vector applies to all links owned by that forge. Clocks
/// are commissioned at source coordinate time zero. Bounds use the exact
/// relativistic simultaneity denominator and proper clock rates.
pub fn calibration_tolerance(stars: &[Star], hop_yr: f64) -> Result<CalibrationTolerance, String> {
    require_router_hop(hop_yr)?;
    calibration_bounds(stars, hop_yr, None)
}

/// Sharp to the returned bracket for the physical golden-sphere port layout,
/// under the same shared-per-forge error model as `calibration_tolerance`.
pub fn port_calibration_tolerance(
    stars: &[Star],
    radius_ly: f64,
) -> Result<CalibrationTolerance, String> {
    require_router_hop(radius_ly)?;
    let ports = PhysicalPorts::new(stars, radius_ly, 0.0, HELIOCENTRIC_FOLIATION)?;
    calibration_bounds(stars, 0.0, Some(&ports))
}

fn calibration_chord(stars: &[Star], ports: Option<&PhysicalPorts>, i: usize, j: usize) -> Vec3 {
    let sep = match ports {
        Some(p) => p.positions[j * p.n + i].sub(p.positions[i * p.n + j]),
        None => stars[j].pos_ly.sub(stars[i].pos_ly),
    };
    sep.scale(stars[j].proper_rate())
}

fn calibration_bounds(
    stars: &[Star],
    hop_yr: f64,
    ports: Option<&PhysicalPorts>,
) -> Result<CalibrationTolerance, String> {
    let n = stars.len();
    if n < 3
        || stars
            .iter()
            .any(|s| !s.pos_ly.norm().is_finite() || !(s.vel.norm() < 1.0))
    {
        return Err("calibration needs three or more finite timelike stars".into());
    }
    let mut chords = vec![vec![Vec3::ZERO; n]; n];
    let mut lengths = vec![vec![0.0; n]; n];
    let mut speed = 0.0_f64;
    for i in 0..n {
        speed = speed.max(stars[i].vel.norm());
        for j in i + 1..n {
            let d = calibration_chord(stars, ports, i, j);
            chords[i][j] = d;
            lengths[i][j] = d.norm();
        }
    }
    if lengths.iter().flatten().any(|d| !d.is_finite()) {
        return Err("stellar chord exceeds floating-point range".into());
    }
    let mut max_linear = 0.0;
    let mut witness_clearance = 0.0;
    let mut witness_odd = 0.0;
    let mut max_perimeter = 0.0_f64;
    let mut tri = [0, 1, 2];
    let mut dirs = [Vec3::ZERO; 2];
    for i in 0..n {
        for j in i + 1..n {
            for k in j + 1..n {
                // δ_i appears twice, with opposite signs. δ_j appears once.
                let a = chords[i][j].sub(chords[i][k]);
                let b = chords[j][k];
                let alen = a.norm();
                let blen = lengths[j][k];
                let (total, odd) = match ports {
                    None => (3.0 * hop_yr, 0.0),
                    Some(p) => {
                        let (di, oi) = p.chord(i, k, j);
                        let (dj, oj) = p.chord(j, i, k);
                        let (dk, ok) = p.chord(k, j, i);
                        (di + dj + dk, oi + oj + ok)
                    }
                };
                let clearance = total - odd.abs();
                if !(clearance > 0.0 && clearance.is_finite()) {
                    return Err("triangle has no positive finite nominal margin".into());
                }
                let normalized = (alen + blen) / clearance;
                if normalized > max_linear {
                    max_linear = normalized;
                    witness_clearance = total;
                    witness_odd = odd;
                    let sign = if odd < 0.0 { -1.0 } else { 1.0 };
                    tri = [i, j, k];
                    dirs = [
                        a.scale(if alen > 0.0 { sign / alen } else { 0.0 }),
                        b.scale(if blen > 0.0 { sign / blen } else { 0.0 }),
                    ];
                }
                max_perimeter =
                    max_perimeter.max((lengths[i][j] + lengths[j][k] + lengths[i][k]) / clearance);
            }
        }
    }
    // If |δ| ≤ e, |1/(1−δ·u) − 1| ≤ e vmax/(1−e vmax).
    if !max_linear.is_finite() || !max_perimeter.is_finite() {
        return Err("nonfinite calibration scale".into());
    }
    let bounded_curl = |e: f64| e * max_linear + max_perimeter * e * e * speed / (1.0 - e * speed);
    let velocity_limit = 1.0 - f64::EPSILON;
    let mut safe = 0.0;
    let mut hi = velocity_limit;
    for _ in 0..64 {
        let mid = 0.5 * (safe + hi);
        if bounded_curl(mid) <= 1.0 {
            safe = mid;
        } else {
            hi = mid;
        }
    }
    let [i, j, k] = tri;
    let witness_curl = |e: f64| {
        let edge = |src: usize, dst: usize, dir: Vec3| {
            e * dir.dot(chords[src][dst]) / (1.0 - e * dir.dot(stars[dst].vel))
        };
        (witness_odd + edge(i, j, dirs[0]) + edge(j, k, dirs[1]) - edge(i, k, dirs[0])).abs()
    };
    let mut failing = None;
    if max_linear > 0.0 {
        let mut upper = ((1.0 + 1e-8) / max_linear).clamp(f64::MIN_POSITIVE, velocity_limit);
        while witness_curl(upper) <= witness_clearance && upper < velocity_limit {
            upper = (2.0 * upper).min(velocity_limit);
        }
        if witness_curl(upper) > witness_clearance {
            let mut lo = safe;
            for _ in 0..64 {
                let mid = 0.5 * (lo + upper);
                if witness_curl(mid) > witness_clearance {
                    upper = mid;
                } else {
                    lo = mid;
                }
            }
            failing = Some(upper);
        }
    }
    Ok(CalibrationTolerance {
        safe_beta: safe,
        failing_beta: failing,
        witness_triangle: tri,
        witness_directions: dirs,
    })
}

/// Proper-time transfer between distinct trunks at the same relay.
#[derive(Clone, Copy, Debug)]
pub enum CalibrationRouter {
    Constant { hop_yr: f64 },
    GoldenShell { radius_ly: f64 },
}

/// One realizable calibration at epoch zero in the heliocentric frame.
#[derive(Clone, Debug)]
pub struct CalibrationWitness {
    pub beta: f64,
    /// Relay traversal order; the final link closes to the first relay.
    pub cycle: Vec<usize>,
    /// One vector per traversed trunk, always in its lower-index owner's convention.
    /// Shared-forge witnesses repeat exactly the same vector for an owner.
    pub errors: Vec<Vec3>,
    pub return_margin_yr: f64,
}

#[derive(Clone, Debug)]
pub struct AllCycleCalibration {
    /// Lower endpoint for min_C (nominal proper margin / sum of chord norms).
    pub perimeter_ratio: f64,
    /// Perimeter certificate with the relativistic denominator included.
    pub perimeter_safe_beta: f64,
    /// Exact per-edge support, relaxed over directed nonbacktracking walks.
    pub independent_safe_beta: f64,
    pub independent_witness: Option<CalibrationWitness>,
    /// Also groups the two owned chords at each local minimum of a walk.
    pub forge_safe_beta: f64,
    pub forge_witness: Option<CalibrationWitness>,
    /// Exact replay of the best linear four-link circuit (both orientations checked).
    pub four_link_forge_witness: Option<CalibrationWitness>,
}

#[derive(Clone, Copy)]
enum ErrorModel {
    Perimeter,
    Independent,
    SharedForge,
}

struct CalibrationGraph<'a> {
    stars: &'a [Star],
    // Signed effective displacement in traversal order; velocity in the
    // denominator is always that of the original higher-index destination.
    chord: Vec<Vec3>,
    length: Vec<f64>,
    turn: Vec<f64>,
    // At a turn through the common owner of two links, this much of the
    // independent linear support cancels. Any further repeated owners can
    // only improve the resulting lower bound.
    cancellation: Vec<f64>,
    vmax: f64,
}

impl<'a> CalibrationGraph<'a> {
    fn new(stars: &'a [Star], router: CalibrationRouter) -> Result<Self, String> {
        let n = stars.len();
        if n < 3 {
            return Err("calibration requires at least three relays".into());
        }
        for s in stars {
            s.validate()?;
        }
        let (hop, ports) = match router {
            CalibrationRouter::Constant { hop_yr } => {
                require_router_hop(hop_yr)?;
                (hop_yr, None)
            }
            CalibrationRouter::GoldenShell { radius_ly } => {
                require_router_hop(radius_ly)?;
                (
                    0.,
                    Some(PhysicalPorts::new(
                        stars,
                        radius_ly,
                        0.,
                        HELIOCENTRIC_FOLIATION,
                    )?),
                )
            }
        };
        let mut chord = vec![Vec3::ZERO; n * n];
        let mut length = vec![0.; n * n];
        for h in 0..n {
            for b in h + 1..n {
                let d = calibration_chord(stars, ports.as_ref(), h, b);
                let l = d.norm();
                if !l.is_finite() {
                    return Err("nonfinite calibration chord".into());
                }
                chord[h * n + b] = d;
                chord[b * n + h] = d.scale(-1.);
                length[h * n + b] = l;
                length[b * n + h] = l;
            }
        }
        let mut turn = vec![f64::INFINITY; n * n * n];
        let mut cancellation = vec![0.; n * n * n];
        for a in 0..n {
            for h in 0..n {
                if a == h {
                    continue;
                }
                for b in 0..n {
                    if a == b || h == b {
                        continue;
                    }
                    let i = (a * n + h) * n + b;
                    turn[i] = ports.as_ref().map_or(hop, |p| p.turn_time(h, a, b));
                    if !(turn[i] > 0. && turn[i].is_finite()) {
                        return Err("turns require positive finite transfer times".into());
                    }
                    if h < a && h < b {
                        cancellation[i] = length[a * n + h] + length[h * n + b]
                            - chord[a * n + h].add(chord[h * n + b]).norm();
                    }
                }
            }
        }
        Ok(Self {
            stars,
            chord,
            length,
            turn,
            cancellation,
            vmax: stars.iter().map(|s| s.vel.norm()).fold(0., f64::max),
        })
    }

    // For signed D, min δ·D/(1−δ·v) = −q, where q = ε |D−qv|.
    // The rationalized positive quadratic root also works as ε tends to zero.
    fn support(&self, edge: usize, e: f64) -> f64 {
        let n = self.stars.len();
        let l = self.length[edge];
        if l == 0. {
            return 0.;
        }
        let v = self.stars[(edge / n).max(edge % n)].vel;
        let projection = e * self.chord[edge].dot(v) / l;
        let denom = 1. - e * e * v.norm_sq();
        let root = (denom + projection * projection).sqrt();
        if projection < 0. {
            e * l * (root - projection) / denom
        } else {
            e * l / (root + projection)
        }
    }

    /// Frontier Bellman–Ford from an implicit zero-cost super-source. A state
    /// is an arrival (a,h). Only (h,b) with b != a,h can follow it. A fixed
    /// point supplies potentials on every arrival; a predecessor cycle supplies
    /// the opposing walk. The debit leaves slack for floating-point addition.
    fn turn_losses(&self, e: f64, model: ErrorModel) -> (Vec<f64>, f64) {
        let size = self.stars.len() * self.stars.len();
        let loss = (0..size)
            .map(|i| match model {
                ErrorModel::Perimeter => e * self.length[i],
                ErrorModel::Independent => self.support(i, e),
                ErrorModel::SharedForge => e * self.length[i] / (1. - e * self.vmax),
            })
            .collect();
        let credit = if matches!(model, ErrorModel::SharedForge) {
            e
        } else {
            0.
        };
        (loss, credit)
    }

    fn negative_cycle(&self, e: f64, model: ErrorModel) -> Option<Vec<usize>> {
        self.relax(e, model).err()
    }

    /// Check a potential on arrival states directly against every turn:
    /// `p[(h,b)] <= p[(a,h)] + turn(a,h,b) - loss(h,b) + credit * cancellation(a,h,b)`.
    /// Summing around any reduced closed walk then bounds its worst-case return
    /// from below by zero. This does not rely on how the potential was found.
    fn potential_certifies(&self, e: f64, model: ErrorModel, p: &[f64]) -> bool {
        let n = self.stars.len();
        let (loss, credit) = self.turn_losses(e, model);
        (0..n * n).filter(|&s| s / n != s % n).all(|state| {
            let h = state % n;
            (0..n).all(|b| {
                let k = state * n + b;
                !self.turn[k].is_finite()
                    || p[h * n + b]
                        <= p[state] + (self.turn[k] - loss[h * n + b]) + credit * self.cancellation[k]
            })
        })
    }

    /// Arrival-state potentials at a fixed point, or a predecessor cycle.
    fn relax(&self, e: f64, model: ErrorModel) -> Result<Vec<f64>, Vec<usize>> {
        let n = self.stars.len();
        let size = n * n;
        let (loss, credit) = self.turn_losses(e, model);
        let mut dist = vec![0.; size];
        let mut pred = vec![usize::MAX; size];
        let mut front: Vec<_> = (0..size).filter(|&i| i / n != i % n).collect();
        let mut queued = vec![false; size];
        let mut next = Vec::new();
        while !front.is_empty() {
            for &state in &front {
                let h = state % n;
                let base = dist[state];
                for b in 0..n {
                    let to = h * n + b;
                    let k = state * n + b;
                    let turn = self.turn[k];
                    if !turn.is_finite() {
                        continue;
                    }
                    let debit = 64.
                        * f64::EPSILON
                        * (turn
                            + loss[to]
                            + f64::abs(base)
                            + credit * (self.length[state] + self.cancellation[k].abs()));
                    let cost = (turn - loss[to]) + credit * self.cancellation[k] - debit;
                    if base + cost < dist[to] {
                        dist[to] = base + cost;
                        pred[to] = state;
                        if !queued[to] {
                            queued[to] = true;
                            next.push(to);
                        }
                    }
                }
            }
            // Functional predecessor graph; each state is inspected at most
            // once in this sweep. Reverse the chain to recover traversal order.
            let mut mark = vec![usize::MAX; size];
            for &start in &next {
                let mut u = start;
                while u != usize::MAX && mark[u] == usize::MAX {
                    mark[u] = start;
                    u = pred[u];
                }
                if u != usize::MAX && mark[u] == start {
                    let mut cycle = vec![u % n];
                    let mut v = pred[u];
                    while v != u {
                        cycle.push(v % n);
                        v = pred[v];
                    }
                    cycle.reverse();
                    return Err(cycle);
                }
            }
            for &i in &next {
                queued[i] = false;
            }
            front.clear();
            std::mem::swap(&mut front, &mut next);
        }
        Ok(dist)
    }

    // Every simple quadrilateral has a unique least relay and three cyclic
    // orders up to reversal. Grouped linear support is reversal invariant;
    // retain the orientation with the smaller physical return time.
    fn four_link_witness(&self) -> Option<CalibrationWitness> {
        let n = self.stars.len();
        let mut best = f64::INFINITY;
        let mut cycle = Vec::new();
        for a in 0..n {
            for b in a + 1..n {
                for c in b + 1..n {
                    for d in c + 1..n {
                        for [p, q, r] in [[b, c, d], [b, d, c], [c, b, d]] {
                            let order = [a, p, q, r];
                            let mut perimeter = 0.;
                            let mut forward = 0.;
                            let mut reverse = 0.;
                            for i in 0..4 {
                                let (j, h, k) = (order[(i + 3) % 4], order[i], order[(i + 1) % 4]);
                                let turn = (j * n + h) * n + k;
                                perimeter += self.length[h * n + k] - self.cancellation[turn];
                                forward += self.turn[turn];
                                reverse += self.turn[(k * n + h) * n + j];
                            }
                            let ratio = forward.min(reverse) / perimeter;
                            if ratio < best {
                                best = ratio;
                                cycle = if forward <= reverse {
                                    order.to_vec()
                                } else {
                                    vec![a, r, q, p]
                                };
                            }
                        }
                    }
                }
            }
        }
        // Use the linear minimizer's owner directions and replay exact offsets.
        self.forge_witness(cycle, 0.)
    }

    /// Improve simple multi-hop candidates by inserting, deleting or replacing
    /// a relay. On a simple ring the per-turn cancellations account for every
    /// repeated owner, so the linear ratio ranks real shared assignments.
    fn improve_forge_cycle(&self, seed: &[usize]) -> Option<CalibrationWitness> {
        let n = self.stars.len();
        let mut walk = Vec::new();
        for h in seed {
            if !walk.contains(h) {
                walk.push(*h);
            }
        }
        if walk.len() < 3 {
            return None;
        }
        let ratio = |w: &[usize]| {
            let mut gain = 0.;
            let mut support = 0.;
            let len = w.len();
            for i in 0..len {
                let (a, h, b) = (w[(i + len - 1) % len], w[i], w[(i + 1) % len]);
                let k = (a * n + h) * n + b;
                gain += self.turn[k];
                support += self.length[h * n + b] - self.cancellation[k];
            }
            gain / support
        };
        loop {
            let mut best = walk.clone();
            let mut score = ratio(&walk);
            let consider = |candidate: &[usize], best: &mut Vec<usize>, score: &mut f64| {
                let next = ratio(candidate);
                if next < *score * (1. - 1e-13) {
                    *best = candidate.to_vec();
                    *score = next;
                }
            };
            for i in 0..walk.len() {
                let mut trial = walk.clone();
                trial.remove(i);
                if trial.len() >= 3 {
                    consider(&trial, &mut best, &mut score);
                }
                for h in 0..n {
                    if walk.contains(&h) {
                        continue;
                    }
                    let mut replacement = walk.clone();
                    replacement[i] = h;
                    consider(&replacement, &mut best, &mut score);
                    let mut insertion = walk.clone();
                    insertion.insert(i, h);
                    consider(&insertion, &mut best, &mut score);
                }
                for j in i + 1..walk.len() {
                    let mut reversed = walk.clone();
                    reversed[i..=j].reverse();
                    consider(&reversed, &mut best, &mut score);
                }
            }
            if best == walk {
                // A single insertion can lengthen the ring without gain while two
                // adjacent relays together shorten its ratio. Try every ordered pair
                // only once the cheaper moves are exhausted.
                for i in 0..walk.len() {
                    for h in (0..n).filter(|h| !walk.contains(h)) {
                        for g in (0..n).filter(|g| *g != h && !walk.contains(g)) {
                            let mut insertion = walk.clone();
                            insertion.splice(i..i, [h, g]);
                            consider(&insertion, &mut best, &mut score);
                        }
                    }
                }
            }
            if best == walk {
                break;
            }
            walk = best;
        }
        self.forge_witness(walk, 0.)
    }

    fn forge_witness(&self, mut cycle: Vec<usize>, lower: f64) -> Option<CalibrationWitness> {
        let forward = self.witness(cycle.clone(), ErrorModel::SharedForge, lower);
        cycle.reverse();
        let reverse = self.witness(cycle, ErrorModel::SharedForge, lower);
        forward
            .into_iter()
            .chain(reverse)
            .min_by(|a, b| a.beta.total_cmp(&b.beta))
    }

    fn threshold(&self, model: ErrorModel, initial: f64) -> (f64, Vec<usize>) {
        let limit = if matches!(model, ErrorModel::Perimeter) {
            f64::INFINITY
        } else {
            1. - f64::EPSILON
        };
        if !initial.is_finite() {
            return (limit, Vec::new());
        }
        let mut lo = 0.;
        let mut hi = initial.clamp(f64::MIN_POSITIVE, limit);
        let mut cycle = loop {
            if let Some(w) = self.negative_cycle(hi, model) {
                break w;
            }
            lo = hi;
            if hi == limit {
                return (lo, Vec::new());
            }
            hi = (2. * hi).min(limit);
        };
        while hi - lo > hi * 2e-11 {
            let mid = 0.5 * (lo + hi);
            if let Some(w) = self.negative_cycle(mid, model) {
                hi = mid;
                cycle = w;
            } else {
                lo = mid;
            }
        }
        (lo, cycle)
    }

    fn witness(&self, cycle: Vec<usize>, model: ErrorModel, lo: f64) -> Option<CalibrationWitness> {
        if cycle.is_empty() {
            return None;
        }
        let n = self.stars.len();
        let k = cycle.len();
        let mut turns = 0.;
        let mut owned = vec![Vec3::ZERO; n];
        let mut net_count = vec![0_i32; n * n];
        let mut edges = Vec::with_capacity(k);
        for i in 0..k {
            let (a, h, b) = (cycle[(i + k - 1) % k], cycle[i], cycle[(i + 1) % k]);
            turns += self.turn[(a * n + h) * n + b];
            let edge = h * n + b;
            owned[h.min(b)] = owned[h.min(b)].add(self.chord[edge]);
            net_count[h.min(b) * n + h.max(b)] += if h < b { 1 } else { -1 };
            edges.push(edge);
        }
        let evaluate = |e: f64| {
            let errors: Vec<_> = edges
                .iter()
                .map(|&edge| {
                    let (h, b) = (edge / n, edge % n);
                    let (u, v) = (h.min(b), h.max(b));
                    let d = match model {
                        ErrorModel::Independent => {
                            let balance = net_count[u * n + v];
                            if balance == 0 {
                                return Vec3::ZERO;
                            }
                            let dir = if balance > 0 { u * n + v } else { v * n + u };
                            self.chord[dir].sub(self.stars[v].vel.scale(self.support(dir, e)))
                        }
                        _ => owned[u],
                    };
                    let len = d.norm();
                    if len == 0. {
                        Vec3::ZERO
                    } else {
                        d.scale(-e / len)
                    }
                })
                .collect();
            let margin = edges.iter().zip(&errors).fold(turns, |sum, (&i, &d)| {
                sum + d.dot(self.chord[i]) / (1. - d.dot(self.stars[(i / n).max(i % n)].vel))
            });
            (margin, errors)
        };
        let mut lower = lo;
        let mut upper = (lo * (1. + 1e-8)).max(1e-15).min(1. - f64::EPSILON);
        // Replay with one assignment per physical trunk/owner, including
        // cancellation when a walk uses the same trunk in opposite directions.
        let fails = |e| evaluate(e).0 < -128. * f64::EPSILON * (k as f64) * turns;
        while !fails(upper) {
            if upper >= 1. - f64::EPSILON {
                return None;
            }
            upper = (2. * upper).min(1. - f64::EPSILON);
        }
        while upper - lower > upper * 2e-11 {
            let mid = 0.5 * (upper + lower);
            if fails(mid) {
                upper = mid;
            } else {
                lower = mid;
            }
        }
        let (return_margin_yr, errors) = evaluate(upper);
        Some(CalibrationWitness {
            beta: errors.iter().map(|d| d.norm()).fold(upper, f64::max),
            cycle,
            errors,
            return_margin_yr,
        })
    }
}

/// Heliocentric, epoch-zero all-length bounds. Bisection uses all reduced
/// routed walks, including repeated relays. An independent threshold is sharp
/// to the reported bracket when the directed relaxation has a matching
/// reciprocal witness. A shared witness always reuses its owner's vector.
pub fn all_cycle_calibration(
    stars: &[Star],
    router: CalibrationRouter,
) -> Result<AllCycleCalibration, String> {
    let g = CalibrationGraph::new(stars, router)?;
    let min_turn = g.turn.iter().copied().fold(f64::INFINITY, f64::min);
    let longest = g.length.iter().copied().fold(0., f64::max);
    let (ratio, _) = g.threshold(ErrorModel::Perimeter, 2. * min_turn / longest);
    let (ind, ic) = g.threshold(ErrorModel::Independent, ratio * (1. + 1e-6));
    let (forge, fc) = g.threshold(ErrorModel::SharedForge, ind * 1.2);
    let four_link_forge_witness = g.four_link_witness();
    let mut forge_witness = g
        .forge_witness(fc.clone(), forge)
        .into_iter()
        .chain(four_link_forge_witness.clone())
        .min_by(|a, b| a.beta.total_cmp(&b.beta));
    for seed in [
        &fc[..],
        &ic[..],
        four_link_forge_witness
            .as_ref()
            .map_or(&[][..], |w| &w.cycle),
    ] {
        // A repeated relay can be shortcut on either visit. Try each
        // starting leg before simplifying a walk to its first relay visits.
        let mut ring = seed.to_vec();
        for _ in 0..ring.len() {
            if let Some(w) = g.improve_forge_cycle(&ring) {
                if forge_witness.as_ref().is_none_or(|best| w.beta < best.beta) {
                    forge_witness = Some(w);
                }
            }
            ring.rotate_left(1);
        }
    }
    Ok(AllCycleCalibration {
        perimeter_ratio: ratio,
        perimeter_safe_beta: (1. / (1. / ratio + g.vmax)).min(1. - f64::EPSILON),
        independent_safe_beta: ind,
        independent_witness: g.witness(ic, ErrorModel::Independent, ind),
        forge_safe_beta: forge,
        forge_witness,
        four_link_forge_witness,
    })
}

/// The routed-mesh geometry behind `all_cycle_calibration`, for consumers that
/// price or allocate the same slack (the tolerance exchange).
#[derive(Clone, Debug)]
pub struct MeshTables {
    pub n: usize,
    /// Effective chord norm per ordered relay pair, index `h * n + b`, in ly.
    pub length: Vec<f64>,
    /// Proper transfer time at relay `h` from the port facing `a` to the port
    /// facing `b`, index `(a * n + h) * n + b`, in yr. Infinite off the domain.
    pub turn: Vec<f64>,
    /// Worst-case clock loss per ordered pair for one independent velocity
    /// error of the given norm on that trunk, in yr (`None` when no error was asked for).
    pub independent_loss: Option<Vec<f64>>,
}

/// `velocity_error` is in units of c.
pub fn mesh_tables(
    stars: &[Star],
    router: CalibrationRouter,
    velocity_error: Option<f64>,
) -> Result<MeshTables, String> {
    let g = CalibrationGraph::new(stars, router)?;
    let n = stars.len();
    let independent_loss = match velocity_error {
        Some(e) if e.is_finite() && (0. ..1.).contains(&e) => {
            Some((0..n * n).map(|i| g.support(i, e)).collect())
        }
        Some(_) => return Err("velocity error must lie in [0, 1)".into()),
        None => None,
    };
    Ok(MeshTables {
        n,
        length: g.length,
        turn: g.turn,
        independent_loss,
    })
}

#[derive(Clone, Debug)]
pub struct SecularMargin {
    pub epoch_yr: f64,
    pub passive_triangle_margin_yr: f64,
    pub recommissioned_triangle_margin_yr: f64,
    pub recommissioned_timelike_triangles: usize,
    /// Largest change since commissioning in the coordinate-time jump on
    /// either orientation of any individual throat, at this source epoch.
    pub max_edge_coordinate_drift_yr: f64,
    pub max_host_clock_lag_yr: f64,
}

/// Follow a network commissioned at zero, and compare it with a *different*
/// network newly commissioned at each epoch. Host-rate differences at the
/// two ends of a passive throat change its coordinate-time gap. Around a
/// switched cycle the proper-time translations and host-clock conversions
/// telescope exactly; the passive proper margin is time-independent.
pub fn secular_margins(
    stars: &[Star],
    convention: SyncConvention,
    hop_yr: f64,
    epochs: &[f64],
) -> Result<Vec<SecularMargin>, String> {
    require_router_hop(hop_yr)?;
    let initial = router_offsets(stars, 0.0, convention)?;
    let (_, _, _, initial_curl) = triangle_extrema(&initial, hop_yr);
    let min_rate = stars.iter().map(Star::proper_rate).fold(1.0_f64, f64::min);
    let max_rate = stars.iter().map(Star::proper_rate).fold(0.0_f64, f64::max);
    let vmax2 = stars
        .iter()
        .map(|s| s.vel.norm_sq())
        .fold(0.0_f64, f64::max);
    // Stable versions of 1−s_min and s_max/s_min−1 at stellar speeds.
    let vmin2 = stars
        .iter()
        .map(|s| s.vel.norm_sq())
        .fold(1.0_f64, f64::min);
    let edge_rate_spread = (vmax2 - vmin2) / ((max_rate + min_rate) * min_rate);
    let mut rows = Vec::with_capacity(epochs.len());
    for &epoch in epochs {
        let fresh = router_offsets(stars, epoch, convention)?;
        let (timelike, _, _, fresh_curl) = triangle_extrema(&fresh, hop_yr);
        rows.push(SecularMargin {
            epoch_yr: epoch,
            passive_triangle_margin_yr: 3.0 * hop_yr - initial_curl,
            recommissioned_triangle_margin_yr: 3.0 * hop_yr - fresh_curl,
            recommissioned_timelike_triangles: timelike,
            max_edge_coordinate_drift_yr: epoch.abs() * edge_rate_spread,
            max_host_clock_lag_yr: epoch.abs() * vmax2 / (1.0 + min_rate),
        });
    }
    Ok(rows)
}

/// Circular motion in an inertial host's rest frame. The radius follows the
/// Newtonian circular Kepler law; the Lorentz transformation and clock rates
/// are exact in flat spacetime. Local gravitational redshift is excluded.
/// Rest-frame axes are parallel to the catalogue axes under a rotation-free boost.
#[derive(Clone, Debug)]
pub struct KeplerianPort {
    host: Star,
    radius: f64,
    beta: f64,
    rate: f64,
    // Local time on the common catalogue commissioning leaf t=0.
    origin_time: f64,
}

impl KeplerianPort {
    /// gm_km3_s2 is the auxiliary mass parameter GM in km³/s².
    pub fn new(host: &Star, gm_km3_s2: f64, speed_km_s: f64) -> Result<Self, String> {
        host.validate()?;
        let beta = speed_km_s / KM_S_PER_C;
        if !(gm_km3_s2 > 0.0 && beta > 0.0 && beta < 1.0) {
            return Err("positive mass and subluminal circular speed required".into());
        }
        let km_per_ly = KM_S_PER_C * 31_557_600.0;
        let radius = (gm_km3_s2 / speed_km_s.powi(2)) / km_per_ly;
        if !(radius > 0.0 && radius.is_finite()) {
            return Err("invalid circular radius".into());
        }
        Ok(Self {
            host: host.clone(),
            radius,
            beta,
            rate: (1.0 - beta * beta).sqrt(),
            origin_time: -host.vel.0[0] * radius,
        })
    }

    pub fn radius_ly(&self) -> f64 {
        self.radius
    }

    /// Lorentz-boost the helix (s, r cos θ, r sin θ, 0) into the catalogue.
    /// Phase θ=0 and proper clock τ=0 coincide with catalogue t=0 on this port.
    pub fn event_at(&self, tau: f64) -> Event4 {
        let elapsed = tau / self.rate;
        let (sin, cos) = (self.beta * elapsed / self.radius).sin_cos();
        let q = Vec3::new(self.radius * cos, self.radius * sin, 0.0);
        let boosted = Event4::new(self.origin_time + elapsed, q).boost(self.host.vel.scale(-1.0));
        Event4::new(boosted.t, self.host.pos_ly.add(boosted.x))
    }

    /// Invert t=γ_host(s+u·q(s)) using the bounded radius of the circular
    /// orbit and its strictly timelike motion. Returns age since commissioning.
    pub fn proper_age_at(&self, t: f64) -> f64 {
        let center = self.rate * (t * self.host.proper_rate() - self.origin_time);
        let width = self.rate * self.host.vel.norm() * self.radius;
        let (mut lo, mut hi) = (center - width, center + width);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if self.event_at(mid).t < t {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        0.5 * (lo + hi)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct OrbitalTriangleMargin {
    /// Both are F_C(τ)−τ on the same held port at host A.
    pub forward_yr: f64,
    pub reverse_yr: f64,
}

/// Cross a triangle of passive throats calibrated on catalogue t=0. At A the
/// held port is at (0,0,z) and the orbiting port runs in the xy plane, with
/// z²+r²=h². At B,C two ports are held at 0 and h ŷ. For either direction,
/// independently of emission phase, the moving receiver's first intersection
/// with the future light cone is precisely h host-frame years later. Proper
/// clock origins include the relativity of simultaneity, s₀=−u·q₀.
/// Forward departs the held A port through the throat to B; reverse begins
/// there with the null transfer to the orbiting A port. Interstellar distances
/// enter commissioning; once leaf-zero ages match, only local hops enter F.
pub fn orbital_triangle_margin(
    orbit: &KeplerianPort,
    b: &Star,
    c: &Star,
    hop_ly: f64,
    catalog_epoch: f64,
) -> Result<OrbitalTriangleMargin, String> {
    b.validate()?;
    c.validate()?;
    if !(hop_ly >= orbit.radius && hop_ly.is_finite() && catalog_epoch.is_finite()) {
        return Err("axial hop must reach the orbit radius and use a finite epoch".into());
    }
    let z = ((hop_ly - orbit.radius) * (hop_ly + orbit.radius)).sqrt();
    let held_origin = -orbit.host.vel.0[2] * z;
    let origin_diff = held_origin - orbit.origin_time;
    let other_odd = hop_ly * (b.vel.0[1] + c.vel.0[1]);
    let held_tau = orbit.host.proper_time(catalog_epoch);
    // Rationalize 1−√(1−β²) before multiplying by a millennial age.
    let age_loss = held_tau * orbit.beta.powi(2) / (1.0 + orbit.rate);
    Ok(OrbitalTriangleMargin {
        forward_yr: (age_loss + 2.0 * hop_ly + other_odd) / orbit.rate - origin_diff + hop_ly,
        reverse_yr: -age_loss + orbit.rate * (origin_diff + hop_ly) + 2.0 * hop_ly - other_odd,
    })
}

#[cfg(test)]
mod synchronization_tests {
    use super::*;

    fn moving_pair() -> [Star; 2] {
        [
            Star::new("A", Vec3::new(4., -2., 9.), Vec3::new(0.18, 0.3, -0.08)),
            Star::new("B", Vec3::new(-3., 8., 2.), Vec3::new(-0.41, 0.06, 0.22)),
        ]
    }

    #[test]
    fn galaxy_measured_vega_standard_and_one_sided_tows() {
        use crate::nexus_canon::{
            moving_trunk_schedule, OA_MAX_LINELAYER_BETA, OA_WORMHOLE_ERA_YEARS,
        };
        let rule = SyncConvention::OneSidedRelativisticTow {
            cruise_beta: OA_MAX_LINELAYER_BETA,
        };
        for cohort in [Cohort::Nearby, Cohort::Terragen] {
            let stars = catalog(cohort).unwrap();
            let mut late = 0;
            let mut last: f64 = 0.;
            for i in 0..stars.len() {
                for j in i + 1..stars.len() {
                    let (home, away) = commission(&stars[i], &stars[j], 0., rule)
                        .unwrap()
                        .docking
                        .unwrap();
                    let t = home.max(away);
                    last = last.max(t);
                    late += usize::from(t > OA_WORMHOLE_ERA_YEARS);
                }
            }
            let census = router_census(&stars, 0., rule, MIN_MOUTH_HOP_LY).unwrap();
            let first = census.first_ctc.unwrap();
            assert!(first.return_shift_yr < 0.0);
            println!("source-frame tow {cohort:?}: {late} late, last {last:.6} yr, {} timelike triangles after docking; first prefix {}",census.timelike_triangles,first.relay_count);
            if cohort == Cohort::Terragen {
                let vega = stars.iter().find(|s| s.hip == Some(91262)).unwrap();
                let links = moving_trunk_schedule(
                    &stars,
                    vega.pos_ly,
                    vega.vel,
                    OA_WORMHOLE_ERA_YEARS,
                    OA_MAX_LINELAYER_BETA,
                    MIN_MOUTH_HOP_LY,
                )
                .unwrap();
                let vmax = links.iter().map(|e| e.min_beta).fold(0., f64::max);
                let slack = links
                    .iter()
                    .map(|e| e.chronology_slack_yr)
                    .fold(f64::INFINITY, f64::min);
                assert_eq!(links.len(), 7875);
                assert!(vmax < OA_MAX_LINELAYER_BETA && slack > MIN_MOUTH_HOP_LY);
                println!("Vega standard: slope {:.12e}, km/s {:.8}, maximum required speed {vmax:.10}, minimum exterior gain {slack:.10} yr",vega.vel.norm(),vega.vel.norm()*KM_S_PER_C);
            }
        }
    }

    #[test]
    fn catalogue_membership_units_and_kinematics() {
        let a = catalog(Cohort::Nearby).unwrap();
        let b = catalog(Cohort::Terragen).unwrap();
        assert_eq!((a.len(), b.len()), (199, 126));
        assert_eq!(b.iter().filter(|s| s.gaia_dr3_id.is_some()).count(), 48);
        for stars in [&a, &b] {
            assert!(stars
                .windows(2)
                .all(|s| s[0].pos_ly.norm() <= s[1].pos_ly.norm()));
            assert!(stars
                .iter()
                .all(|s| s.hyg_id == Some(0) || s.vel.norm() > 0.0));
            assert_eq!(
                stars
                    .iter()
                    .filter_map(|s| s.hyg_id)
                    .collect::<std::collections::HashSet<_>>()
                    .len(),
                stars.len()
            );
        }
        let vega = a.iter().find(|s| s.hip == Some(91262)).unwrap();
        assert_eq!(vega.pos_ly.0[0], 0.960565 * LY_PER_PC);
        assert_eq!(vega.vel.0[2], 0.00000059 * LY_PER_PC);
        assert!(b.last().unwrap().pos_ly.norm() > 5700.);
    }

    #[test]
    fn simultaneity_is_exact_and_reverse_uses_same_forge() {
        let [a, b] = moving_pair();
        for normal in [a.vel, b.vel, a.vel.add(b.vel).scale(0.5), Vec3::ZERO] {
            let t = 7.;
            let dt = simultaneous_jump(&a, &b, t, normal).unwrap();
            let first = Event4::new(t, a.position(t)).boost(normal);
            let second = Event4::new(t + dt, b.position(t + dt)).boost(normal);
            assert!((first.t - second.t).abs() < 1e-14);
            let reverse = simultaneous_jump(&b, &a, t + dt, normal).unwrap();
            assert!((reverse + dt).abs() < 1e-14);
            let tau = a.proper_time(t);
            let dest_tau = maintained_transfer(&a, &b, tau, normal).unwrap();
            assert!((dest_tau - b.proper_time(t + dt)).abs() < 1e-14);
            assert!((maintained_transfer(&b, &a, dest_tau, normal).unwrap() - tau).abs() < 1e-14);
        }
    }

    #[test]
    fn tilted_foliation_in_a_moving_frame_is_a_common_leaf() {
        let [a, b] = moving_pair();
        let u = Vec3::new(0.3, -0.2, 0.15);
        let p = Vec3::new(0.22, 0.43, 0.0);
        let n = foliation_normal(u, p).unwrap();
        let conv = SyncConvention::NexusFoliationFrame {
            frame_vel: u,
            potential_slope: p,
        };
        let epoch = 2.5;
        let t = leaf_time(&a, epoch, n);
        let c = commissioned_offset(&a, &b, epoch, conv).unwrap();
        let td = (a.proper_time(t) + c) / b.proper_rate();
        let leaf = |s: &Star, t: f64| {
            let ev = Event4::new(t, s.position(t)).boost(u);
            ev.t - p.dot(ev.x)
        };
        assert!((leaf(&b, td) - leaf(&a, t)).abs() < 1e-14);
        assert!((calibrated_offset(&a, &b, epoch, n, Vec3::ZERO, 0.).unwrap() - c).abs() < 1e-14);
        let eps = Vec3::new(2e-6, 0., 0.);
        let net = calibrated_mouth_network(
            &[a, b],
            (u, p),
            epoch,
            &[eps, Vec3::ZERO],
            2e-6,
            0.,
            (-30., 30.),
        )
        .unwrap();
        assert_ne!(net.throats[0].clock_offset, c);
        assert_eq!(net.throats[0].clock_offset, -net.throats[1].clock_offset);
    }

    #[test]
    fn symmetric_pair_circulation_is_not_half_the_tail_rule() {
        let x = [Vec3::ZERO, Vec3::new(1., 0., 0.), Vec3::new(0., 1., 0.)];
        for (v, want) in [(x, 0.), (x.map(|r| Vec3::new(-r.0[1], r.0[0], 0.)), 1.)] {
            let mut tail = 0.;
            let mut head = 0.;
            let mut pair = 0.;
            for i in 0..3 {
                let j = (i + 1) % 3;
                let d = x[j].sub(x[i]);
                tail += v[i].dot(d);
                head += v[j].dot(d);
                pair += 0.5 * v[i].add(v[j]).dot(d);
            }
            assert_eq!(pair, (tail + head) / 2.);
            assert_eq!(pair, want);
            assert_ne!(pair, tail / 2.);
        }
    }

    #[test]
    fn tow_intercepts_in_the_source_frame_and_opens_after_delivery() {
        let [a, b] = moving_pair();
        let start = 3.;
        let beta = 0.74;
        let rule = SyncConvention::OneSidedRelativisticTow { cruise_beta: beta };
        let c = commission(&a, &b, start, rule).unwrap();
        let (ta, tb) = c.docking.unwrap();
        let launch = Event4::new(start, a.position(start));
        let arrival = Event4::new(tb, b.position(tb));
        let travel = arrival.sub(launch).boost(a.vel);
        assert!((travel.x.norm() / travel.t - beta).abs() < 1e-13);
        assert!((a.proper_time(ta - start) - travel.t).abs() < 1e-13);
        let age = (-arrival.interval_sq_from(launch)).sqrt();
        assert!((b.proper_time(tb) - a.proper_time(start) - age - c.offset).abs() < 1e-13);
        let net = moving_mouth_network(
            &[a.clone(), b.clone()],
            rule,
            start,
            0.,
            (-10., ta.max(tb) + 20.),
        )
        .unwrap();
        assert!((net.mouths[1].tau_min() - b.proper_time(tb)).abs() < 1e-13);
        assert!(static_mouth_snapshot(&[a, b], rule, start, 0., start).is_err());
        assert!(cruise_intercept(Vec3::new(2., 0., 0.), Vec3::new(0.8, 0., 0.), 0.5).is_err());
        assert!(
            (cruise_intercept(Vec3::new(2., 0., 0.), Vec3::new(-0.8, 0., 0.), 0.5).unwrap()
                - 2. / 1.3)
                .abs()
                < 1e-14
        );
        let x = Star::new("home", Vec3::ZERO, Vec3::ZERO);
        let y = Star::new("away", Vec3::new(12., 0., 0.), Vec3::ZERO);
        assert!(
            (commissioned_offset(&x, &y, 0., rule).unwrap()
                - 12. * crate::spacetime::linelayer_shift_per_ly(beta))
            .abs()
                < 1e-13
        );
    }

    #[test]
    fn snapshot_matches_the_forward_entry_event() {
        let stars = moving_pair();
        let conv = SyncConvention::LocalStarRest {
            forge_at_src: false,
        };
        let moving = moving_mouth_network(&stars, conv, 3., 0.09, (-100., 100.)).unwrap();
        let t = 12.;
        let frozen = static_mouth_snapshot(&stars, conv, 3., 0.09, t).unwrap();
        let e = &moving.throats[0];
        let out = moving.mouths[e.dst]
            .event_at(e.transfer(stars[0].proper_time(t)))
            .unwrap();
        assert!((frozen.throats[0].dt - (out.t - t)).abs() < 2e-13);
        assert_eq!(frozen.throats[1].dt, -frozen.throats[0].dt);
    }
}

#[cfg(test)]
mod router_census_tests {
    use super::*;

    #[test]
    fn galaxy_four_cycle_precedes_every_triangle() {
        let mut offsets = vec![vec![0.0; 4]; 4];
        for (i, j) in [(0, 1), (1, 2), (2, 3), (3, 0)] {
            offsets[i][j] = -1.2;
            offsets[j][i] = 1.2;
        }
        assert_eq!(triangle_extrema(&offsets, 1.0).0, 0);
        let (n, cycle, shift) = first_router_cycle(&offsets, 1.0).unwrap();
        assert_eq!(n, 4);
        assert_eq!(cycle.len(), 5);
        let sum: f64 = cycle.windows(2).map(|p| 1.0 + offsets[p[0]][p[1]]).sum();
        assert!((shift - sum).abs() < 1e-13 && (shift + 0.8).abs() < 1e-13);
    }

    #[test]
    fn galaxy_shared_forge_calibration_has_two_chord_limit() {
        let stars = [0.0, 4.0, 7.0].map(|x| Star::new("clock", Vec3::new(x, 0.0, 0.0), Vec3::ZERO));
        // For the sole triangle, δ_0·(x_1−x_2) + δ_1·(x_2−x_1).
        let bound = calibration_tolerance(&stars, 0.2).unwrap();
        assert!((bound.safe_beta - 0.1).abs() < 1e-14);
        assert!((bound.failing_beta.unwrap() - 0.1).abs() < 1e-14);
        // Relaxing the inverse of the 7-ly trunk independently would give
        // 0.2/7 from an impossible two-cycle. The reduced triangle costs 0.6.
        let all =
            all_cycle_calibration(&stars, CalibrationRouter::Constant { hop_yr: 0.2 }).unwrap();
        assert!((all.independent_safe_beta - 0.6 / 14.).abs() < 1e-11);
        assert!((all.independent_witness.unwrap().beta - 0.6 / 14.).abs() < 1e-11);
        assert!((all.forge_safe_beta - 0.1).abs() < 1e-11);
        assert!((all.forge_witness.unwrap().beta - 0.1).abs() < 1e-11);
        assert!(all.four_link_forge_witness.is_none());
    }

    #[test]
    fn galaxy_calibration_exact_directed_support() {
        let stars = [(0., 0.1), (4., 0.8), (7., -0.6)]
            .map(|(x, v)| Star::new("clock", Vec3::new(x, 0., 0.), Vec3::new(v, 0., 0.)));
        let g = CalibrationGraph::new(&stars, CalibrationRouter::Constant { hop_yr: 0.2 }).unwrap();
        for (h, b) in [(0, 1), (1, 0), (1, 2), (2, 1)] {
            let e = 0.3;
            let (u, v) = (h.min(b), h.max(b));
            let sign = if h < b { 1. } else { -1. };
            let d = Vec3::new(-sign * e, 0., 0.);
            let offset = calibrated_offset(&stars[u], &stars[v], 0., Vec3::ZERO, d, e).unwrap();
            assert!((g.support(h * 3 + b, e) + sign * offset).abs() < 1e-14);
        }
    }

    #[test]
    fn galaxy_all_cycle_catalog_calibration() {
        let stars = catalog(Cohort::Terragen).unwrap();
        for router in [
            CalibrationRouter::Constant {
                hop_yr: MIN_MOUTH_HOP_LY,
            },
            CalibrationRouter::Constant { hop_yr: 0.09 },
            CalibrationRouter::GoldenShell { radius_ly: 0.09 },
        ] {
            let audit = all_cycle_calibration(&stars, router).unwrap();
            let ind = audit.independent_witness.as_ref().unwrap();
            let forge = audit.forge_witness.as_ref().unwrap();
            eprintln!("{router:?} perimeter {:.14e} safe {:.14e} independent {:.14e}..{:.14e} {:?} forge {:.14e}..{:.14e} {:?}",
                audit.perimeter_ratio,audit.perimeter_safe_beta,audit.independent_safe_beta,ind.beta,ind.cycle,
                audit.forge_safe_beta,forge.beta,forge.cycle);
            let four = audit.four_link_forge_witness.as_ref().unwrap();
            eprintln!("four {:.14e} {:?}", four.beta, four.cycle);
            assert_eq!((ind.cycle.len(), four.cycle.len()), (4, 4));
            // The independent threshold is exact (certificate and witness meet) and is
            // reproduced by scripts/galaxy_recheck.py. The shared-forge witness is only
            // the best failing circuit a local search has found: require that it fails,
            // that it beats every four-link ring, and that it sits within 1% of the
            // certified bound, without freezing which circuit the search happens to find.
            let ind_kms = match router {
                CalibrationRouter::Constant { hop_yr } if hop_yr < 0.03 => 0.601444869,
                CalibrationRouter::Constant { .. } => 2.477020202,
                CalibrationRouter::GoldenShell { .. } => 0.788629054,
            };
            assert!((ind.beta * KM_S_PER_C - ind_kms).abs() < 1e-8);
            assert!(forge.cycle.len() > 4 && forge.beta < four.beta);
            assert!(forge.beta < audit.forge_safe_beta * 1.01);
            assert!(audit.perimeter_safe_beta <= audit.independent_safe_beta);
            assert!(
                audit.forge_safe_beta >= audit.independent_safe_beta
                    && audit.forge_safe_beta <= forge.beta
            );
            // Rebuild every link in canonical commissioning order. Check that
            // the advertised errors coexist on the physical network and make
            // its actual proper-clock return negative.
            for (w, shared) in [(ind, false), (forge, true), (four, true)] {
                let mut assignments = std::collections::HashMap::new();
                let mut margin = 0.;
                for (i, &h) in w.cycle.iter().enumerate() {
                    let len = w.cycle.len();
                    let a = w.cycle[(i + len - 1) % len];
                    let b = w.cycle[(i + 1) % len];
                    assert_ne!(a, b);
                    let (u, v) = (h.min(b), h.max(b));
                    let key = (u, if shared { u } else { v });
                    let d = w.errors[i];
                    assert_eq!(*assignments.entry(key).or_insert(d), d);
                    let (src, dst, turn) = match router {
                        CalibrationRouter::Constant { hop_yr } => {
                            (stars[u].clone(), stars[v].clone(), hop_yr)
                        }
                        CalibrationRouter::GoldenShell { radius_ly } => {
                            let port = |host: usize, peer: usize| {
                                port_star(
                                    &stars[host],
                                    peer - usize::from(peer > host),
                                    stars.len() - 1,
                                    radius_ly,
                                )
                            };
                            let delta = port(h, b).pos_ly.sub(port(h, a).pos_ly);
                            let (light, odd) = port_light_chord(
                                delta,
                                stars[h].vel.scale(1. / stars[h].proper_rate()),
                            );
                            (port(u, v), port(v, u), light + odd)
                        }
                    };
                    let offset = calibrated_offset(&src, &dst, 0., Vec3::ZERO, d, w.beta).unwrap();
                    margin += turn + if h < b { offset } else { -offset };
                }
                assert!(margin < 0. && (margin - w.return_margin_yr).abs() < 1e-13);
            }
            assert!(ind.return_margin_yr < 0. && forge.return_margin_yr < 0.);
            // The safe endpoints are certificates, not search outcomes: verify the
            // potentials turn by turn, and see the same check refuse the witness speed.
            let g = CalibrationGraph::new(&stars, router).unwrap();
            for (model, safe, failing) in [
                (ErrorModel::Independent, audit.independent_safe_beta, ind.beta),
                (ErrorModel::SharedForge, audit.forge_safe_beta, forge.beta),
            ] {
                let p = g.relax(safe, model).expect("safe endpoint has potentials");
                assert!(g.potential_certifies(safe, model, &p));
                assert!(!g.potential_certifies(failing * (1. + 1e-6), model, &p));
            }
            assert!(
                ind.beta >= audit.independent_safe_beta
                    && ind.beta < audit.independent_safe_beta * (1. + 1e-8)
            );
        }
    }

    #[test]
    fn galaxy_real_star_router_results() {
        let conventions = [
            SyncConvention::LocalStarRest { forge_at_src: true },
            SyncConvention::LocalBarycentricPairMean,
            SyncConvention::NexusFoliationFrame {
                frame_vel: Vec3::ZERO,
                potential_slope: Vec3::ZERO,
            },
        ];
        for (cohort, regression) in [
            (
                Cohort::Nearby,
                [[(155, 52_666), (166, 11_003)], [(176, 782), (195, 6)]],
            ),
            (
                Cohort::Terragen,
                [
                    [(13, 268_465), (15, 243_658)],
                    [(26, 159_068), (37, 109_887)],
                ],
            ),
        ] {
            let stars = catalog(cohort).unwrap();
            let n = stars.len();
            for (latency, h) in [MIN_MOUTH_HOP_LY, CLUSTER_RADIUS_LY]
                .into_iter()
                .enumerate()
            {
                let bound = calibration_tolerance(&stars, h).unwrap();
                let upper = bound.failing_beta.unwrap();
                assert!(upper >= bound.safe_beta && upper - bound.safe_beta < 5e-5 * upper);
                println!(
                    "calibration n={n} h={h:.9}: lower={:.12e} upper={upper:.12e} triangle={:?}",
                    bound.safe_beta, bound.witness_triangle
                );
                for (policy, &convention) in conventions.iter().enumerate() {
                    let census = router_census(&stars, 0.0, convention, h).unwrap();
                    assert_eq!(census.triangle_count, n * (n - 1) * (n - 2) / 6);
                    let first_count = census.first_ctc.as_ref().map_or(0, |f| f.relay_count);
                    let expected = regression[latency].get(policy).copied().unwrap_or((0, 0));
                    assert_eq!((first_count, census.timelike_triangles), expected);
                    if let Some(ref f) = census.first_ctc {
                        assert!(f.return_shift_yr < 0.0);
                        assert_eq!(f.cycle.first(), f.cycle.last());
                        // Replay the witness from the commissioning rule itself, and
                        // certify the preceding prefix by potentials checked edge by edge.
                        let clock = |a: usize, b: usize| {
                            let c = commissioned_offset(
                                &stars[a.min(b)],
                                &stars[a.max(b)],
                                0.0,
                                convention,
                            )
                            .unwrap();
                            if a < b {
                                c
                            } else {
                                -c
                            }
                        };
                        let replay: f64 = f.cycle.windows(2).map(|w| clock(w[0], w[1]) + h).sum();
                        assert!(replay < 0.0 && (replay - f.return_shift_yr).abs() < 1e-12);
                        assert!(f.cycle.iter().all(|&v| v < f.relay_count));
                        let m = f.relay_count - 1;
                        let mut p = vec![0.0_f64; m];
                        for _ in 0..m {
                            for a in 0..m {
                                for b in 0..m {
                                    if a != b {
                                        p[b] = p[b].min(p[a] + clock(a, b) + h);
                                    }
                                }
                            }
                        }
                        assert!((0..m).all(|a| (0..m)
                            .all(|b| a == b || p[b] <= p[a] + clock(a, b) + h)));
                    }
                    println!("router n={n} h={h:.9} convention={convention:?} {census:?}");
                    if n == 126 && h < 0.03 {
                        let rows =
                            secular_margins(&stars, convention, h, &[0.0, 100.0, 1000.0, 8332.0])
                                .unwrap();
                        for row in &rows {
                            assert_eq!(
                                row.passive_triangle_margin_yr,
                                census.min_triangle_margin_yr
                            );
                            println!("secular {convention:?} {row:?}");
                        }
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod port_triangle_tests {
    use super::*;

    #[test]
    fn galaxy_physical_port_return_agrees_with_worldlines_over_an_era() {
        // Large, nonparallel velocities exercise Lorentz contraction and the directional
        // terms that are tiny for the catalogue velocities. Stations use passive clocks.
        let stars = [
            Star::new("North", Vec3::new(0., 0., 0.), Vec3::new(0.31, 0.04, -0.06)),
            Star::new("South", Vec3::new(3., 9., 4.), Vec3::new(-0.08, 0.43, 0.12)),
            Star::new("Pole", Vec3::new(8., 2., -1.), Vec3::new(0.09, -0.07, 0.21)),
        ];
        let convention = SyncConvention::LocalBarycentricPairMean;
        let report = port_triangle_report(&stars, 0.09, 2.5, convention).unwrap();
        let net = moving_mouth_network(&stars, convention, 2.5, 0.09, (-1000., 20_000.)).unwrap();
        // Lexicographic pairs (0,1), (0,2), (1,2), then forward/reverse traversals.
        let entry = [[usize::MAX, 0, 2], [1, usize::MAX, 4], [3, 5, usize::MAX]];
        let [i, j, k] = report.worst_cycle;
        let walk = [entry[i][j], entry[j][k], entry[k][i]];
        for tau in [0.0, 100.0, 1000.0, 8332.0] {
            let margin = net.round_trip(&walk, tau).unwrap() - tau;
            assert!((margin - report.minimum_margin_yr).abs() < 2e-10);
        }
    }

    #[test]
    fn galaxy_real_port_triangles() {
        let stars = catalog(Cohort::Terragen).unwrap();
        let calibration = port_calibration_tolerance(&stars, CLUSTER_RADIUS_LY).unwrap();
        let failing = calibration.failing_beta.unwrap();
        assert!(failing >= calibration.safe_beta && failing < calibration.safe_beta * 1.000001);
        println!(
            "physical port calibration {calibration:?} km/s={}",
            calibration.safe_beta * KM_S_PER_C
        );
        let [i, j, k] = calibration.witness_triangle;
        let error = failing * 1.001;
        let mut errors = vec![Vec3::ZERO; stars.len()];
        errors[i] = calibration.witness_directions[0].scale(error);
        errors[j] = calibration.witness_directions[1].scale(error);
        let witness = calibrated_mouth_network(
            &stars,
            (Vec3::ZERO, Vec3::ZERO),
            0.,
            &errors,
            error * 1.0000001,
            CLUSTER_RADIUS_LY,
            (-10., 50.),
        )
        .unwrap();
        let forward = |u: usize, v: usize| u * (2 * stars.len() - 1 - u) + 2 * (v - u - 1);
        let a = forward(i, j);
        let b = forward(j, k);
        let c = forward(i, k);
        assert!(
            witness
                .round_trip(&[a, b, c + 1], 10.)
                .unwrap()
                .min(witness.round_trip(&[c, b + 1, a + 1], 10.).unwrap())
                < 10.
        );
        for (convention, expected) in [
            (
                SyncConvention::LocalStarRest { forge_at_src: true },
                129_416,
            ),
            (SyncConvention::LocalBarycentricPairMean, 81_176),
            (HELIOCENTRIC_FOLIATION, 0),
        ] {
            let report = port_triangle_report(&stars, 0.09, 0.0, convention).unwrap();
            assert_eq!(report.triangles, 325_500);
            assert!(report.minimum_rest_port_spacing_ly > 1382.0 / crate::spacetime::AU_PER_LY);
            assert_eq!(report.violating_triangles, expected);
            println!("ports {convention:?}: {report:?}");
        }
    }
}

#[cfg(test)]
mod physical_prefix_tests {
    use super::*;
    #[test]
    fn galaxy_port_prefixes_include_all_exterior_hops_over_era() {
        let stars = catalog(Cohort::Terragen).unwrap();
        for (conv, expected) in [
            (SyncConvention::LocalStarRest { forge_at_src: true }, 21),
            (SyncConvention::LocalBarycentricPairMean, 26),
        ] {
            let audit = physical_port_prefix_audit(&stars, 0.09, conv, 0.0, (0.0, 8332.0)).unwrap();
            assert_eq!(audit.first_routed_ctc, Some(expected));
            assert!(audit.cross_host_margin_yr > 0.0);
            assert!(audit.witness_margin_yr.unwrap() < 0.0);
            let (tmin, tmax) = audit.witness_event_span.unwrap();
            assert!(tmin >= 0.0 && tmax <= 8332.0);
            println!("physical {conv:?}: {audit:?}");
        }
        let aligned = physical_port_prefix_audit(
            &stars,
            CLUSTER_RADIUS_LY,
            HELIOCENTRIC_FOLIATION,
            0.,
            (0., 8332.),
        )
        .unwrap();
        assert_eq!(aligned.first_routed_ctc, None);
        assert_eq!(aligned.safe_routed_prefix, 126);
        assert!(aligned.cross_host_margin_yr > 5.0);
    }
}

#[cfg(test)]
mod orbital_port_tests {
    use super::*;

    #[test]
    fn galaxy_circular_port_null_transfer_and_millennial_margin() {
        let hosts = catalog(Cohort::Terragen).unwrap();
        let host = |hip| hosts.iter().find(|s| s.hip == Some(hip)).unwrap();
        let (a, b, c) = (host(91262), host(71683), host(40233));
        for (km_s, reference) in [
            (1., 0.06555336267),
            (10., 0.06554854831),
            (30., 0.06551146387),
        ] {
            let orbit = KeplerianPort::new(a, 1.327_124_4e11, km_s).unwrap();
            let h = MIN_MOUTH_HOP_LY;
            let z = ((h - orbit.radius) * (h + orbit.radius)).sqrt();
            for t in [0., 100., 1000., 8332.] {
                let tc = orbit.proper_age_at(t);
                assert!((orbit.event_at(tc).t - t).abs() < 1e-10);
                // Direct Lorentz-event check of the axial null leg held→moving.
                let s = t * a.proper_rate() - a.vel.0[2] * z;
                let held = Event4::new(s, Vec3::new(0., 0., z)).boost(a.vel.scale(-1.));
                let held = Event4::new(held.t, a.pos_ly.add(held.x));
                let recv = orbit.event_at(orbit.rate * (s + h - orbit.origin_time));
                assert!(recv.t > held.t && recv.interval_sq_from(held).abs() < 1e-11);
                let m = orbital_triangle_margin(&orbit, b, c, h, t).unwrap();
                let minimum = m.forward_yr.min(m.reverse_yr);
                assert!(minimum > 0.);
                if t == 8332. {
                    assert!((minimum - reference).abs() < 8e-12);
                }
                println!("orbital {km_s} km/s at {t} yr, minimum return {minimum:.11} yr");
            }
        }
    }
}
