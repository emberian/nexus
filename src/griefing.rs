//! Entry into a stationary wormhole network. Distances are light-years and
//! durations are years in the common rest frame, with c = 1.
//!
//! An entrant is a *new* physical link. Crossing it forward and coming back
//! through an old link is a real itinerary, even when their offsets agree.

use crate::game::{EpistemicView, Faction, VesselFate, VesselRole};
use crate::spacetime::Vec3;
use crate::static_net::{StaticNetwork, ThroatStatic};

#[derive(Clone, Debug, PartialEq)]
pub struct PathLeg {
    pub from: Vec3,
    pub to: Vec3,
    /// Directed throat id, or None for a future-directed exterior light ray.
    pub throat_id: Option<usize>,
    pub duration: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct IncumbentPath {
    pub legs: Vec<PathLeg>,
    pub duration: f64,
}

#[derive(Clone, Debug)]
pub struct EntryWindow {
    pub lower: f64,
    pub upper: f64,
    /// Fastest incumbent itinerary u -> v. Binds the entrant's reverse crossing.
    pub forward: IncumbentPath,
    /// Fastest incumbent itinerary v -> u. Binds the entrant's forward crossing.
    pub reverse: IncumbentPath,
}

#[derive(Debug)]
pub struct EntryRefusal<'a> {
    pub entrant_forward: bool,
    /// The proposed directed crossing followed by the incumbent return.
    /// A negative surplus can be waited away; zero realizes the null boundary.
    pub cycle_weight: f64,
    pub return_path: &'a IncumbentPath,
}

impl EntryWindow {
    pub fn admits(&self, z: f64) -> bool {
        self.lower < z && z < self.upper
    }

    /// Provides a constructive refusal for a finite proposed offset.
    pub fn refusal(&self, z: f64) -> Option<EntryRefusal<'_>> {
        assert!(z.is_finite(), "the proposed offset must be finite");
        if z <= self.lower {
            Some(EntryRefusal {
                entrant_forward: true,
                cycle_weight: z - self.lower,
                return_path: &self.reverse,
            })
        } else if z >= self.upper {
            Some(EntryRefusal {
                entrant_forward: false,
                cycle_weight: self.upper - z,
                return_path: &self.forward,
            })
        } else {
            None
        }
    }
}

struct Traversal<'a> {
    throat: &'a ThroatStatic,
    entry: Vec3,
    exit: Vec3,
}

/// States are *exits of directed throats*. Two successive exterior rays can
/// be replaced by a single ray by the triangle inequality. An immediate
/// inverse can be erased. Thus these transitions span all minimizing paths.
struct StationaryRoutes<'a> {
    gates: Vec<Traversal<'a>>,
    distances: Vec<Vec<f64>>,
    next: Vec<Vec<Option<usize>>>,
}

impl<'a> StationaryRoutes<'a> {
    fn new(net: &'a StaticNetwork) -> Result<Self, &'static str> {
        let mut gates = Vec::new();
        for t in net.throats.iter().filter(|t| t.alive) {
            let a = net.mouths.get(t.src).ok_or("missing source mouth")?;
            let b = net.mouths.get(t.dst).ok_or("missing destination mouth")?;
            if a.alive && b.alive {
                if !t.dt.is_finite() || !finite_position(a.pos) || !finite_position(b.pos) {
                    return Err("nonfinite incumbent geometry");
                }
                gates.push(Traversal {
                    throat: t,
                    entry: a.pos,
                    exit: b.pos,
                });
            }
        }

        // No zero-length diagonal initialization. A nonpositive attained
        // diagonal then witnesses an actual reduced circuit, including a
        // one-gate exterior return. Reciprocal identity pairs are suppressed.
        let n = gates.len();
        let mut distances = vec![vec![f64::INFINITY; n]; n];
        let mut next = vec![vec![None; n]; n];
        for (i, first) in gates.iter().enumerate() {
            for (j, second) in gates.iter().enumerate() {
                if first.throat.inverse == Some(second.throat.id)
                    && first.throat.dt + second.throat.dt >= 0.0
                {
                    continue;
                }
                let time = first.exit.dist(second.entry) + second.throat.dt;
                if !time.is_finite() {
                    return Err("incumbent travel time exceeds floating-point range");
                }
                distances[i][j] = time;
                next[i][j] = Some(j);
            }
        }
        for k in 0..n {
            for i in 0..n {
                for j in 0..n {
                    let via_k = distances[i][k] + distances[k][j];
                    if via_k < distances[i][j] {
                        distances[i][j] = via_k;
                        next[i][j] = next[i][k];
                    }
                }
            }
            if (0..n).any(|i| distances[i][i] <= 0.0) {
                return Err("incumbent already contains a nonpositive reduced circuit");
            }
        }
        Ok(Self {
            gates,
            distances,
            next,
        })
    }

    fn shortest_path(&self, u: Vec3, v: Vec3) -> Result<IncumbentPath, &'static str> {
        let mut best = u.dist(v);
        let mut endpoints = None;
        for (i, first) in self.gates.iter().enumerate() {
            let start = u.dist(first.entry) + first.throat.dt;
            for (j, last) in self.gates.iter().enumerate() {
                let between = if i == j { 0.0 } else { self.distances[i][j] };
                let candidate = start + between + last.exit.dist(v);
                if candidate < best {
                    best = candidate;
                    endpoints = Some((i, j));
                }
            }
        }
        if !best.is_finite() {
            return Err("path travel time exceeds floating-point range");
        }
        let mut legs = Vec::new();
        let mut pos = u;
        if let Some((mut i, last)) = endpoints {
            loop {
                let g = &self.gates[i];
                append_light(&mut legs, pos, g.entry);
                legs.push(PathLeg {
                    from: g.entry,
                    to: g.exit,
                    throat_id: Some(g.throat.id),
                    duration: g.throat.dt,
                });
                pos = g.exit;
                if i == last {
                    break;
                }
                i = self.next[i][last].ok_or("missing incumbent path witness")?;
                if legs.len() > 2 * self.gates.len() {
                    return Err("cyclic incumbent path witness");
                }
            }
        }
        append_light(&mut legs, pos, v);
        Ok(IncumbentPath {
            legs,
            duration: best,
        })
    }

    fn entry_window(
        &self,
        u: Vec3,
        v: Vec3,
        eta_plus: f64,
        eta_minus: f64,
    ) -> Result<EntryWindow, &'static str> {
        let forward = self.shortest_path(u, v)?;
        let reverse = self.shortest_path(v, u)?;
        let lower = -reverse.duration - eta_plus;
        let upper = forward.duration + eta_minus;
        if !lower.is_finite() || !upper.is_finite() {
            return Err("entry window exceeds floating-point range");
        }
        Ok(EntryWindow {
            lower,
            upper,
            forward,
            reverse,
        })
    }
}

fn finite_position(p: Vec3) -> bool {
    p.0.iter().all(|c| c.is_finite())
}

fn append_light(legs: &mut Vec<PathLeg>, from: Vec3, to: Vec3) {
    if from != to {
        legs.push(PathLeg {
            from,
            to,
            throat_id: None,
            duration: from.dist(to),
        });
    }
}

/// Nicoll's admission theorem for two proposed port locations with directional
/// processing delays. Endpoints are open because a null cycle is refused.
/// Bellman inequalities reduce here to all-pairs shortest signed paths on a
/// finite graph. Numerical precision is that of the supplied f64 geometry.
pub fn compute_entry_window(
    net: &StaticNetwork,
    u: Vec3,
    v: Vec3,
    eta_plus: f64,
    eta_minus: f64,
) -> Result<EntryWindow, &'static str> {
    if !finite_position(u) || !finite_position(v) || !nonnegative(&[eta_plus, eta_minus]) {
        return Err("entry requires finite ports and nonnegative processing delays");
    }
    StationaryRoutes::new(net)?.entry_window(u, v, eta_plus, eta_minus)
}

fn nonnegative(values: &[f64]) -> bool {
    values.iter().all(|v| v.is_finite() && *v >= 0.0)
}

#[derive(Clone, Debug)]
pub struct StarMinimax {
    /// Optimal phase at every picket, with the home phase set to zero.
    pub picket_phase: f64,
    pub spoke_reserve: f64,
    pub lateral_reserve: f64,
    pub margin: f64,
}

/// Equal-radius star with at least two pickets, shortest lateral chord s,
/// processing time eta per spoke, promised picket -> home lead delta and
/// maximum entrant saving b = r_max + A(r_max). The short bridge is safe
/// by itself (A < r_max < min(d,s)). Returns a signed worst-case margin.
pub fn solve_fortress_star_minimax(
    d: f64,
    delta: f64,
    s: f64,
    eta: f64,
    b: f64,
) -> Result<StarMinimax, &'static str> {
    if !nonnegative(&[d, delta, s, eta, b]) || d == 0.0 || s == 0.0 || s > 2.0 * d {
        return Err("star requires finite nonnegative parameters and a realizable picket chord");
    }
    if delta + 2.0 * eta > d || 2.0 * eta > s {
        return Err("direct light is faster than an assumed star service; use the entry window");
    }
    if b >= 2.0 * d.min(s) {
        return Err("saving exceeds the individually safe short-bridge budget");
    }
    let spoke_reserve = d - delta;
    let lateral_reserve = s + 2.0 * eta;
    Ok(StarMinimax {
        picket_phase: delta + eta,
        spoke_reserve,
        lateral_reserve,
        margin: spoke_reserve.min(lateral_reserve) - b,
    })
}

#[derive(Clone, Debug)]
pub struct PolygonMinimax {
    /// Phase of each vertex in cyclic order, with the promise from q to 0.
    pub potentials: Vec<f64>,
    pub margin: f64,
}

/// Minimax ramp for a regular polygon with circumradius radius. The two
/// pinned posts are 0 and q, spaced q hops along the shorter arc. Both
/// arcs interpolate between the same endpoint potentials.
pub fn solve_polygon_minimax(
    m: usize,
    radius: f64,
    q: usize,
    delta: f64,
    eta: f64,
    b: f64,
) -> Result<PolygonMinimax, &'static str> {
    if m < 3
        || q == 0
        || q > m / 2
        || !nonnegative(&[radius, delta, eta, b])
        || radius == 0.0
        || eta == 0.0
    {
        return Err(
            "polygon requires at least three ports, a shorter arc and positive radius and latency",
        );
    }
    let chord = |j: usize| 2.0 * radius * (std::f64::consts::PI * j as f64 / m as f64).sin();
    if b >= 2.0 * chord(1) {
        return Err("saving exceeds the individually safe short-bridge budget");
    }
    let rise = delta + q as f64 * eta;
    for j in 1..=m / 2 {
        // For j > q the steepest j-edge arc contains the entire short arc
        // and descends for j-q edges on the long arc.
        let max_phase_gap = if j <= q {
            rise * (j as f64 / q as f64)
        } else {
            rise * ((m - j) as f64 / (m - q) as f64)
        };
        if j as f64 * eta + max_phase_gap > chord(j) {
            return Err(
                "direct light is faster than an assumed polygon service; use the entry window",
            );
        }
    }
    let potentials = (0..m)
        .map(|i| {
            if i <= q {
                rise * (i as f64 / q as f64)
            } else {
                rise * ((m - i) as f64 / (m - q) as f64)
            }
        })
        .collect();
    let margin = (chord(1) - delta / q as f64).min(chord(q) - delta) - b;
    Ok(PolygonMinimax { potentials, margin })
}

/// Paired clock reading at two settled mouths. Both sightings and the
/// synchronization record must have reached the viewpoint before publication.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ObservedGate {
    pub gate_id: usize,
    pub owner: Faction,
    pub a: Vec3,
    pub b: Vec3,
    pub offset_a_to_b: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AdversaryOrder {
    DarkStrike,
    Feint,
    /// Commission the reciprocal bridge after its two tows arrive and the
    /// phased clocks are ready. Times and travel are resolved by the referee.
    TowBridge {
        a: Vec3,
        b: Vec3,
        offset_a_to_b: f64,
    },
}

/// Vesper's shipyard can tow a bridge of span r <= max_span_ly with either
/// sign of proper clock shift A(r) = phase_fraction * r in the yard frame.
#[derive(Clone, Copy, Debug)]
pub struct AdversaryPolicy {
    pub max_span_ly: f64,
    pub phase_fraction: f64,
}

impl Default for AdversaryPolicy {
    fn default() -> Self {
        Self {
            max_span_ly: 2.0,
            phase_fraction: 0.4,
        }
    }
}

impl AdversaryPolicy {
    /// Only the observation delivered at the Vesper yard enters this decision.
    /// Place both ends inside a port-to-port chord, test both offset signs
    /// against actual shortest incumbent returns, and pick the deepest closure.
    pub fn choose(&self, view: &EpistemicView) -> AdversaryOrder {
        if let Some(order) = self.bridge(&view.observed_gates) {
            return order;
        }
        let interceptor_seen = view.vessel_sightings.iter().any(|(_, s)| {
            s.owner == Faction::Solaris
                && matches!(s.role, VesselRole::Interceptor { .. })
                && s.fate == VesselFate::Active
        });
        if interceptor_seen {
            AdversaryOrder::Feint
        } else {
            AdversaryOrder::DarkStrike
        }
    }

    fn bridge(&self, observed: &[ObservedGate]) -> Option<AdversaryOrder> {
        if !(self.max_span_ly.is_finite() && self.max_span_ly > 0.0)
            || !(0.0..1.0).contains(&self.phase_fraction)
        {
            return None;
        }
        let mut incumbent = StaticNetwork::new();
        // A witness made solely from observed Solaris gates guarantees that
        // a mixed circuit contains incumbent infrastructure.
        for g in observed.iter().filter(|g| g.owner == Faction::Solaris) {
            let a = incumbent.add_mouth("observed A", g.a, 0.0, 0.0, None);
            let b = incumbent.add_mouth("observed B", g.b, 0.0, 0.0, None);
            incumbent.add_bidirectional_wormhole(a, b, g.offset_a_to_b);
        }
        let routes = StationaryRoutes::new(&incumbent).ok()?;
        let mut best_weight = f64::INFINITY;
        let mut best = None;
        for (i, first) in incumbent.mouths.iter().enumerate() {
            for last in &incumbent.mouths[i + 1..] {
                let distance = first.pos.dist(last.pos);
                if distance == 0.0 {
                    continue;
                }
                let span = self.max_span_ly.min(distance);
                let access_fraction = 0.5 * (1.0 - span / distance);
                let chord = last.pos.sub(first.pos);
                let a = first.pos.add(chord.scale(access_fraction));
                let b = last.pos.sub(chord.scale(access_fraction));
                let window = routes.entry_window(a, b, 0.0, 0.0).ok()?;
                let shift = span * self.phase_fraction;
                for z in [-shift, shift] {
                    if let Some(refusal) = window.refusal(z) {
                        if refusal.cycle_weight < best_weight {
                            best_weight = refusal.cycle_weight;
                            best = Some(AdversaryOrder::TowBridge {
                                a,
                                b,
                                offset_a_to_b: z,
                            });
                        }
                    }
                }
            }
        }
        best
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn x(distance: f64) -> Vec3 {
        Vec3::new(distance, 0.0, 0.0)
    }

    fn service(net: &mut StaticNetwork, a: Vec3, b: Vec3, phase: f64, eta: f64) {
        let ma = net.add_mouth("start", a, 1.0, 1.0, None);
        let mb = net.add_mouth("end", b, 1.0, 1.0, None);
        let first = net.throats.len();
        net.add_bidirectional_wormhole(ma, mb, phase);
        net.throats[first].dt += eta;
        net.throats[first + 1].dt += eta;
    }

    fn close(a: f64, b: f64) {
        assert!((a - b).abs() < 1e-10, "{a} != {b}");
    }

    fn check_return(path: &IncumbentPath, from: Vec3, to: Vec3) {
        let mut location = from;
        let mut duration = 0.0;
        for leg in &path.legs {
            assert_eq!(leg.from, location);
            if leg.throat_id.is_none() {
                close(leg.duration, leg.from.dist(leg.to));
            }
            duration += leg.duration;
            location = leg.to;
        }
        assert_eq!(location, to);
        close(duration, path.duration);
    }

    #[test]
    fn both_orientations_bind_with_replayable_incumbent_paths() {
        let u = x(-0.5);
        let v = x(18.25);
        let mut net = StaticNetwork::new();
        service(&mut net, x(0.0), x(10.0), 3.0, 0.0);
        service(&mut net, x(10.5), x(18.0), -4.0, 0.0);
        let window = compute_entry_window(&net, u, v, 0.25, 0.125).unwrap();
        close(window.lower, -2.5);
        close(window.upper, 0.375);
        assert!(window.admits(0.0));
        for z in [
            window.lower,
            window.upper,
            window.lower - 1.0,
            window.upper + 1.0,
        ] {
            let refusal = window.refusal(z).unwrap();
            let (from, to, crossing, ids) = if refusal.entrant_forward {
                (v, u, z + 0.25, [3, 1])
            } else {
                (u, v, -z + 0.125, [0, 2])
            };
            let actual: Vec<_> = refusal
                .return_path
                .legs
                .iter()
                .filter_map(|leg| leg.throat_id)
                .collect();
            assert_eq!(actual, ids);
            check_return(refusal.return_path, from, to);
            close(
                crossing + refusal.return_path.duration,
                refusal.cycle_weight,
            );
            assert!(refusal.cycle_weight <= 0.0);
        }
        net.mouths[1].alive = false;
        let wider = compute_entry_window(&net, u, v, 0.25, 0.125).unwrap();
        assert!(wider.lower < window.lower && wider.upper > window.upper);
    }

    #[test]
    fn light_only_and_invalid_incumbent() {
        let mut net = StaticNetwork::new();
        let u = x(0.0);
        let v = x(3.0);
        let bare = compute_entry_window(&net, u, v, 0.0, 0.0).unwrap();
        assert_eq!((bare.lower, bare.upper), (-3.0, 3.0));
        assert!(!bare.admits(3.0));
        service(&mut net, u, v, 3.0, 0.0);
        assert!(compute_entry_window(&net, u, v, 0.0, 0.0).is_err());
        net.throats[1].dt = -3.01;
        assert!(compute_entry_window(&net, u, v, 0.0, 0.0).is_err());
    }

    #[test]
    fn lateral_bridge_can_reach_horizon_with_safe_spokes() {
        // Reach the placement bound with two actual light access legs, two
        // old services through home, and a bridge safe by itself.
        let d = 20.0_f64;
        let s = 2.0;
        let eta = 0.125;
        let delta = 12.0;
        let span = 1.75;
        let offset = -0.75;
        let b = span - offset;
        let star = solve_fortress_star_minimax(d, delta, s, eta, b).unwrap();
        assert!(star.spoke_reserve - b > 5.0);
        assert_eq!(star.margin, -0.25);
        let side_x = (d * d - s * s / 4.0).sqrt();
        let side = |y| Vec3::new(side_x, y, 0.0);
        let u = side(-span / 2.0);
        let v = side(span / 2.0);
        for extra_phase in [0.0, 0.5] {
            let mut network = StaticNetwork::new();
            service(&mut network, x(0.0), side(-s / 2.0), star.picket_phase, eta);
            service(
                &mut network,
                x(0.0),
                side(s / 2.0),
                star.picket_phase + extra_phase,
                eta,
            );
            let win = compute_entry_window(&network, u, v, 0.0, 0.0).unwrap();
            let refusal = win.refusal(offset).unwrap();
            check_return(refusal.return_path, v, u);
            close(refusal.cycle_weight, star.margin - extra_phase);
            // At b=2.0 the equalized pickets hold. Overpromising at just one
            // picket costs another half-year of lateral reserve.
            assert_eq!(win.admits(-0.25), extra_phase == 0.0);
        }
        assert!(solve_fortress_star_minimax(d, delta, 0.2, eta, 0.1).is_err());
    }

    #[test]
    fn polygon_ramp_attains_the_bound_over_every_chord() {
        for (m, q, delta) in [(6, 3, 0.3), (6, 3, 1.65), (9, 3, 1.0), (7, 1, 0.45)] {
            let eta = 0.02;
            let radius = 1.0;
            let b = 0.3;
            let optimum = solve_polygon_minimax(m, radius, q, delta, eta, b).unwrap();
            close(
                optimum.potentials[q] - optimum.potentials[0] - q as f64 * eta,
                delta,
            );
            let mut minimum = f64::INFINITY;
            for i in 0..m {
                for j in (i + 1)..m {
                    let hops = (j - i).min(m - (j - i));
                    let chord =
                        2.0 * radius * (std::f64::consts::PI * hops as f64 / m as f64).sin();
                    let gap = (optimum.potentials[j] - optimum.potentials[i]).abs();
                    assert!(gap + hops as f64 * eta <= chord);
                    minimum = minimum.min(chord + hops as f64 * eta - gap - b);
                }
            }
            close(minimum, optimum.margin);
        }
        assert!(solve_polygon_minimax(6, 1.0, 3, 1.99, 0.02, 0.3).is_err());
    }

    #[test]
    fn bridge_only_after_observed_excessive_lead() {
        let policy = AdversaryPolicy::default();
        let mut gate = ObservedGate {
            gate_id: 0,
            owner: Faction::Solaris,
            a: x(0.0),
            b: x(10.0),
            offset_a_to_b: 4.0,
        };
        assert!(policy.bridge(&[]).is_none());
        assert!(policy.bridge(&[gate]).is_none());
        gate.offset_a_to_b = 8.0;
        let Some(AdversaryOrder::TowBridge {
            a,
            b,
            offset_a_to_b,
        }) = policy.bridge(&[gate])
        else {
            panic!("known overextended picket admits an offensive tow");
        };
        assert!(a.dist(b) <= policy.max_span_ly && offset_a_to_b.abs() < a.dist(b));
        let mut incumbent = StaticNetwork::new();
        service(&mut incumbent, gate.a, gate.b, gate.offset_a_to_b, 0.0);
        let window = compute_entry_window(&incumbent, a, b, 0.0, 0.0).unwrap();
        close(window.refusal(offset_a_to_b).unwrap().cycle_weight, -0.8);
    }
}
