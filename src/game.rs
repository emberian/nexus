//! Relativistic wormhole strategy engine ("Causal Fortress"):
//! - Spacetime state is a 4D history of piecewise-inertial worldlines and wormhole throat links;
//!   there is no shared server tick or leaked galactic present.
//! - Every observer acts at a local spacetime event `p` seeing ONLY the quotient causal past
//!   `J^-_N(p)` via ambient past light cones and live pre-collapse wormhole throats.
//! - Legality of burns/launches is strictly local to `J^-(p)` (never leaking hidden enemy mouths).
//! - Chronodynamics resolves `F_C(τ) -> τ^+` at the earliest proper-time horizon `τ_c` by
//!   collapsing the throat of least stability `Λ = σ min(μ_A, μ_B)`, pinching ships mid-throat
//!   while preserving signals/fleets that exited at `τ < τ_c`, and propagating the 70%-mass
//!   blast shell at `c` across the exact `r_j / 2 * sqrt(0.70 μ_i / (σ_j μ_j))` kill radius.

use crate::spacetime::{Event4, Vec3, AU_PER_LY, OA_MOUTH_RADIUS_LY};
use crate::worldline_net::{PiecewiseWorldline, WorldlineNetwork};

/// Meters in one Julian light-year.
pub const LY_METERS: f64 = 9.460_730_472_580_8e15;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Faction {
    Solaris,
    Vesper,
    Neutral,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum GateClass {
    /// Hayward communication-gauge wormhole: flatness radius `10^4 * r0` (centimeters for nm throats,
    /// so it does NOT chain-cascade across AU!), bare stability threshold `σ = 0.01` (1% rule),
    /// atomic null transit `λ = 0`.
    CommGauge { throat_radius_m: f64 },
    /// Modified Morris-Thorne-Kuhfittig traversable stargate: 327 AU transition radius,
    /// active stabilization `σ = 1.0` (or custom `sigma` if unshielded `0.01` against radiation),
    /// non-zero ship transit proper duration `λ > 0`.
    Traversable {
        throat_radius_m: f64,
        radiation_sigma: f64,
        ship_transit_yr: f64,
    },
}

impl GateClass {
    /// Transition-region flatness radius `r_m` in light-years.
    pub fn flatness_radius_ly(self) -> f64 {
        match self {
            Self::CommGauge { throat_radius_m } => (1.0e4 * throat_radius_m) / LY_METERS,
            Self::Traversable { .. } => OA_MOUTH_RADIUS_LY,
        }
    }

    /// Perturbation fraction `σ` for stability metric `Λ = σ μ` and cascade capture.
    pub fn stability_sigma(self) -> f64 {
        match self {
            Self::CommGauge { .. } => 0.01,
            Self::Traversable {
                radiation_sigma, ..
            } => radiation_sigma,
        }
    }

    pub fn ship_transit_yr(self) -> Option<f64> {
        match self {
            Self::CommGauge { .. } => None,
            Self::Traversable {
                ship_transit_yr, ..
            } => Some(ship_transit_yr),
        }
    }
}

#[derive(Clone, Debug)]
pub enum CollapseReason {
    VisserHorizon {
        cycle_throats: Vec<usize>,
    },
    RadiationCascade {
        source_gate_id: usize,
        detonation_event: Event4,
        separation_ly: f64,
        kill_radius_ly: f64,
    },
}

#[derive(Clone, Debug)]
pub struct GateCollapse {
    /// Proper time `τ_c` on both synchronized mouths at which the throat pinches off.
    pub collapse_tau: f64,
    pub event_a: Event4,
    pub event_b: Event4,
    pub radiated_mass_kg: f64,
    pub remnant_bh_mass_kg: f64,
    pub reason: CollapseReason,
}

#[derive(Clone, Debug)]
pub struct WormholeGate {
    pub id: usize,
    pub label: String,
    pub owner: Faction,
    pub class: GateClass,
    pub mass_kg: f64,
    /// Proper-time shift `τ_B - τ_A` (`0.0` when forged together at the same Weylforge event).
    pub proper_offset_a_to_b: f64,
    pub mouth_a: PiecewiseWorldline,
    pub mouth_b: PiecewiseWorldline,
    pub collapse: Option<GateCollapse>,
}

impl WormholeGate {
    /// Deterministic Visser stability index `Λ = σ * μ`.
    pub fn stability_lambda(&self) -> f64 {
        self.class.stability_sigma() * self.mass_kg
    }

    pub fn boost(&self, vel: Vec3) -> Self {
        Self {
            id: self.id,
            label: self.label.clone(),
            owner: self.owner,
            class: self.class,
            mass_kg: self.mass_kg,
            proper_offset_a_to_b: self.proper_offset_a_to_b,
            mouth_a: self.mouth_a.boost(vel),
            mouth_b: self.mouth_b.boost(vel),
            collapse: None, // Recomputed covariantly by `adjudicate_history`!
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum VesselRole {
    StrikeFleet { power: f64 },
    Interceptor { power: f64 },
    VoidMote { compute_per_yr: f64 },
}

#[derive(Clone, Debug)]
pub struct BookedTransit {
    pub gate_id: usize,
    pub enter_a_to_b: bool,
    pub entry_mouth_tau: f64,
    pub transit_duration_yr: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VesselFate {
    Active,
    PinchedInThroat { gate_id: usize },
    DestroyedInEngagement { by_vessel: usize },
}

#[derive(Clone, Debug)]
pub struct Vessel {
    pub id: usize,
    pub name: String,
    pub owner: Faction,
    pub role: VesselRole,
    pub worldline: PiecewiseWorldline,
    pub booked_transits: Vec<BookedTransit>,
    pub fate: VesselFate,
}

impl Vessel {
    pub fn boost(&self, vel: Vec3) -> Self {
        Self {
            id: self.id,
            name: self.name.clone(),
            owner: self.owner,
            role: self.role,
            worldline: self.worldline.boost(vel),
            booked_transits: self.booked_transits.clone(),
            fate: VesselFate::Active,
        }
    }
}

#[derive(Clone, Debug)]
pub enum ObservationChannel {
    DirectLight {
        light_delay_yr: f64,
    },
    ViaWormhole {
        first_entry_gate_id: usize,
        /// `t_observed_event - viewpoint.t` in the current coordinate frame:
        /// **positive** when a future-displaced Causal Fortress mouth shows an event whose
        /// coordinate timestamp lies in the global coordinate future of `viewpoint`!
        coordinate_slice_lead_yr: f64,
        /// Time saved relative to waiting for direct ambient starlight from `observed_event` to `viewpoint.x`:
        /// `(t_observed + ‖x_observed - viewpoint.x‖) - viewpoint.t`.
        warning_lead_over_light_yr: f64,
    },
}

#[derive(Clone, Debug)]
pub struct WorldlineSighting {
    pub label: String,
    pub owner: Faction,
    pub latest_proper_time: f64,
    pub latest_event: Event4,
    pub channel: ObservationChannel,
}

#[derive(Clone, Debug)]
pub struct EpistemicView {
    pub viewpoint: Event4,
    /// Latest observable proper time `(tau_a_opt, tau_b_opt)` on each gate's mouths `(A, B)`.
    pub gate_mouth_cutoffs: Vec<(Option<f64>, Option<f64>)>,
    pub vessel_sightings: Vec<(usize, WorldlineSighting)>,
    pub observed_collapses: Vec<(usize, GateCollapse)>,
    /// Minimum chronology slack `ρ = min_C (F_C(τ) - τ)` computed strictly on the subgraph of
    /// mouths visible in `J^-(viewpoint)` (never querying hidden enemy mouths!).
    pub known_subgraph_min_margin_yr: Option<f64>,
}

#[derive(Clone, Debug, Default)]
pub struct SpacetimeBattle {
    pub gates: Vec<WormholeGate>,
    pub vessels: Vec<Vessel>,
    pub planning_tau_horizon: f64,
}

impl SpacetimeBattle {
    pub fn new(planning_tau_horizon: f64) -> Self {
        Self {
            gates: Vec::new(),
            vessels: Vec::new(),
            planning_tau_horizon,
        }
    }

    pub fn add_gate(
        &mut self,
        label: impl Into<String>,
        owner: Faction,
        class: GateClass,
        mass_kg: f64,
        proper_offset_a_to_b: f64,
        mouth_a: PiecewiseWorldline,
        mouth_b: PiecewiseWorldline,
    ) -> usize {
        let id = self.gates.len();
        self.gates.push(WormholeGate {
            id,
            label: label.into(),
            owner,
            class,
            mass_kg,
            proper_offset_a_to_b,
            mouth_a,
            mouth_b,
            collapse: None,
        });
        id
    }

    pub fn add_vessel(
        &mut self,
        name: impl Into<String>,
        owner: Faction,
        role: VesselRole,
        worldline: PiecewiseWorldline,
    ) -> usize {
        let id = self.vessels.len();
        self.vessels.push(Vessel {
            id,
            name: name.into(),
            owner,
            role,
            worldline,
            booked_transits: Vec::new(),
            fate: VesselFate::Active,
        });
        id
    }

    /// Validates a linelayer cruise speed locally (`<= 0.74c` Lorentz-contraction cap).
    /// Crucially, legality NEVER inspects hidden enemy mouths outside `J^-(p)`.
    pub fn validate_local_linelayer_burn(vel: Vec3) -> Result<(), &'static str> {
        if vel.norm() > 0.74 {
            return Err("linelayer speed exceeds 0.74c Lorentz-contraction stability cap");
        }
        Ok(())
    }

    /// Boosts the entire 4D history into an inertial frame moving at `vel`, clearing derived
    /// referee outcomes so `adjudicate_history` can verify exact Poincaré invariance.
    pub fn boost_history(&self, vel: Vec3) -> Self {
        Self {
            gates: self.gates.iter().map(|g| g.boost(vel)).collect(),
            vessels: self.vessels.iter().map(|v| v.boost(vel)).collect(),
            planning_tau_horizon: self.planning_tau_horizon,
        }
    }

    /// Resolves Chronodynamic Visser collapses, light-speed energetic cascade shells, and
    /// mid-throat ship pinches across the entire committed spacetime history.
    pub fn adjudicate_history(&mut self) {
        for g in &mut self.gates {
            g.collapse = None;
        }
        for v in &mut self.vessels {
            v.fate = VesselFate::Active;
        }

        const TOL: f64 = 1e-7;

        loop {
            // 1. Build `WorldlineNetwork` truncated to each gate's still-alive proper-time window:
            let mut wnet = WorldlineNetwork::new();
            let mut gate_for_throat: Vec<usize> = Vec::new();
            for g in &self.gates {
                let cap_a = g
                    .collapse
                    .as_ref()
                    .map(|c| c.collapse_tau)
                    .unwrap_or(self.planning_tau_horizon);
                let cap_b = g
                    .collapse
                    .as_ref()
                    .map(|c| c.collapse_tau + g.proper_offset_a_to_b)
                    .unwrap_or(self.planning_tau_horizon);

                let ma = wnet.add_mouth(truncate_worldline(&g.mouth_a, cap_a));
                let mb = wnet.add_mouth(truncate_worldline(&g.mouth_b, cap_b));
                if g.collapse.is_none() {
                    wnet.add_bidirectional_wormhole(ma, mb, g.proper_offset_a_to_b, 0.0);
                    gate_for_throat.push(g.id);
                    gate_for_throat.push(g.id);
                }
            }

            // Find the earliest Visser horizon crossing `(victim_gate_id, victim_tau_a, cycle)`:
            let mut earliest_visser: Option<(usize, f64, Vec<usize>)> = None;
            if wnet.num_wormholes > 0 {
                let scans = wnet.scan_all_simple_cycles(
                    0.0,
                    self.planning_tau_horizon,
                    wnet.mouths.len().min(6),
                    TOL,
                );
                for s in scans {
                    let Some(tau_hit) = s.first_horizon_tau else {
                        continue;
                    };
                    // Identify all gates participating in `s.cycle`, and pick least `Λ = σ μ`:
                    let victim_gate = s
                        .cycle
                        .iter()
                        .map(|&tid| gate_for_throat[tid])
                        .min_by(|&ga, &gb| {
                            self.gates[ga]
                                .stability_lambda()
                                .partial_cmp(&self.gates[gb].stability_lambda())
                                .unwrap()
                                .then_with(|| ga.cmp(&gb))
                        })
                        .unwrap();

                    // Propagate `tau_hit` around `s.cycle` to obtain the exact proper time on `victim_gate`'s mouth A:
                    if let Some(victim_tau_a) =
                        self.proper_time_on_gate_along_cycle(&wnet, &gate_for_throat, &s.cycle, tau_hit, victim_gate)
                    {
                        let replace = match &earliest_visser {
                            None => true,
                            Some((_, best_tau, _)) => victim_tau_a < *best_tau - TOL,
                        };
                        if replace {
                            earliest_visser = Some((victim_gate, victim_tau_a, s.cycle.clone()));
                        }
                    }
                }
            }

            // 2. Also check light-speed energetic cascade shells from ALREADY collapsed gates
            //    hitting any still-alive gate mouth within `s_kill = (r_j / 2) * sqrt(0.70 μ_i / (σ_j μ_j))`:
            let mut earliest_cascade: Option<(usize, f64, CollapseReason)> = None;
            for src_g in &self.gates {
                let Some(ref col) = src_g.collapse else {
                    continue;
                };
                let tau_a_col = col.collapse_tau.clamp(src_g.mouth_a.tau_min(), src_g.mouth_a.tau_max());
                let tau_b_col = (col.collapse_tau + src_g.proper_offset_a_to_b)
                    .clamp(src_g.mouth_b.tau_min(), src_g.mouth_b.tau_max());
                let u_a = src_g.mouth_a.velocity_at(tau_a_col).unwrap_or((1.0, Vec3::ZERO));
                let u_b = src_g.mouth_b.velocity_at(tau_b_col).unwrap_or((1.0, Vec3::ZERO));
                for (det_ev, (gamma_src, vel_src)) in [(col.event_a, u_a), (col.event_b, u_b)] {
                    for dst_g in &self.gates {
                        if dst_g.collapse.is_some() || dst_g.id == src_g.id {
                            continue;
                        }
                        let r_j = dst_g.class.flatness_radius_ly();
                        let sigma_j = dst_g.class.stability_sigma();
                        let kill_r =
                            0.5 * r_j * ((0.70 * src_g.mass_kg) / (sigma_j * dst_g.mass_kg)).sqrt();

                        // Check blast shell arrival on `dst_g.mouth_a` and `dst_g.mouth_b` at speed c,
                        // measuring radial distance via the Lorentz scalar `-η(u_src, hit_ev - det_ev)`
                        // (the shell radius in the collapsing mouth's instantaneous rest frame):
                        if let Some(tau_hit_a) = dst_g.mouth_a.earliest_causal_arrival(det_ev) {
                            if tau_hit_a <= self.planning_tau_horizon {
                                if let Some(hit_ev) = dst_g.mouth_a.event_at(tau_hit_a) {
                                    let delta = hit_ev.sub(det_ev);
                                    let sep = gamma_src * (delta.t - vel_src.dot(delta.x));
                                    if sep <= kill_r {
                                        let replace = earliest_cascade
                                            .as_ref()
                                            .map_or(true, |(_, bt, _)| tau_hit_a < *bt - TOL);
                                        if replace {
                                            earliest_cascade = Some((
                                                dst_g.id,
                                                tau_hit_a,
                                                CollapseReason::RadiationCascade {
                                                    source_gate_id: src_g.id,
                                                    detonation_event: det_ev,
                                                    separation_ly: sep,
                                                    kill_radius_ly: kill_r,
                                                },
                                            ));
                                        }
                                    }
                                }
                            }
                        }
                        if let Some(tau_hit_b) = dst_g.mouth_b.earliest_causal_arrival(det_ev) {
                            let tau_a_equiv = tau_hit_b - dst_g.proper_offset_a_to_b;
                            if tau_a_equiv >= dst_g.mouth_a.tau_min()
                                && tau_a_equiv <= self.planning_tau_horizon
                            {
                                if let Some(hit_ev) = dst_g.mouth_b.event_at(tau_hit_b) {
                                    let delta = hit_ev.sub(det_ev);
                                    let sep = gamma_src * (delta.t - vel_src.dot(delta.x));
                                    if sep <= kill_r {
                                        let replace = earliest_cascade
                                            .as_ref()
                                            .map_or(true, |(_, bt, _)| tau_a_equiv < *bt - TOL);
                                        if replace {
                                            earliest_cascade = Some((
                                                dst_g.id,
                                                tau_a_equiv,
                                                CollapseReason::RadiationCascade {
                                                    source_gate_id: src_g.id,
                                                    detonation_event: det_ev,
                                                    separation_ly: sep,
                                                    kill_radius_ly: kill_r,
                                                },
                                            ));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // Pick whichever event happens earlier (cascade vs new Visser horizon):
            let next_collapse = match (earliest_visser, earliest_cascade) {
                (None, None) => break,
                (Some((gid, tau_a, cyc)), None) => {
                    Some((gid, tau_a, CollapseReason::VisserHorizon { cycle_throats: cyc }))
                }
                (None, Some(c)) => Some(c),
                (Some((vg, vt, cyc)), Some((cg, ct, creason))) => {
                    if ct <= vt {
                        Some((cg, ct, creason))
                    } else {
                        Some((vg, vt, CollapseReason::VisserHorizon { cycle_throats: cyc }))
                    }
                }
            };

            if let Some((gid, tau_a, reason)) = next_collapse {
                let g = &mut self.gates[gid];
                let tau_a_clamped = tau_a.clamp(g.mouth_a.tau_min(), g.mouth_a.tau_max());
                let tau_b_clamped = (tau_a_clamped + g.proper_offset_a_to_b)
                    .clamp(g.mouth_b.tau_min(), g.mouth_b.tau_max());
                let ev_a = g.mouth_a.event_at(tau_a_clamped).unwrap();
                let ev_b = g.mouth_b.event_at(tau_b_clamped).unwrap();
                g.collapse = Some(GateCollapse {
                    collapse_tau: tau_a_clamped,
                    event_a: ev_a,
                    event_b: ev_b,
                    radiated_mass_kg: 0.70 * g.mass_kg,
                    remnant_bh_mass_kg: 0.30 * g.mass_kg,
                    reason,
                });
            }
        }

        // 3. Adjudicate booked vessel transits against `collapse_tau` (§2.4 pinch rule):
        for v in &mut self.vessels {
            for tr in &v.booked_transits {
                if let Some(ref col) = self.gates[tr.gate_id].collapse {
                    let tau_a_entry = if tr.enter_a_to_b {
                        tr.entry_mouth_tau
                    } else {
                        tr.entry_mouth_tau - self.gates[tr.gate_id].proper_offset_a_to_b
                    };
                    let tau_a_exit = tau_a_entry + tr.transit_duration_yr;
                    // Strictly cleared before collapse (`tau_a_exit < collapse_tau`): ship survives!
                    // Otherwise if `tau_a_entry <= collapse_tau <= tau_a_exit`, ship is pinched in throat!
                    if tau_a_entry <= col.collapse_tau && col.collapse_tau <= tau_a_exit {
                        v.fate = VesselFate::PinchedInThroat {
                            gate_id: tr.gate_id,
                        };
                        break;
                    }
                }
            }
        }
    }

    fn proper_time_on_gate_along_cycle(
        &self,
        wnet: &WorldlineNetwork,
        gate_for_throat: &[usize],
        cycle: &[usize],
        tau_start: f64,
        target_gate: usize,
    ) -> Option<f64> {
        let mut tau = tau_start;
        for idx in 0..cycle.len() {
            let tid = cycle[idx];
            let gid = gate_for_throat[tid];
            if gid == target_gate {
                // Even throat indices are `A -> B` (`src = A`), odd are `B -> A` (`src = B`):
                let tau_a = if tid % 2 == 0 {
                    tau
                } else {
                    tau - self.gates[gid].proper_offset_a_to_b
                };
                return Some(tau_a);
            }
            let e = &wnet.throats[tid];
            let e_next = &wnet.throats[cycle[(idx + 1) % cycle.len()]];
            let exit_ev = wnet.mouths[e.dst].event_at(e.transfer(tau))?;
            tau = wnet.mouths[e_next.src].earliest_causal_arrival(exit_ev)?;
        }
        None
    }

    /// Computes the exact quotient past-light-cone projection `J^-_N(viewpoint)`:
    /// everything causally observable at `viewpoint` via direct ambient light and live throats,
    /// with zero server-present leakage.
    pub fn observe_at(&self, viewpoint: Event4) -> EpistemicView {
        const EPS: f64 = 1e-9;
        let m_count = 2 * self.gates.len();
        // Mouth index `2*g` is `gates[g].mouth_a`, `2*g + 1` is `gates[g].mouth_b`.
        let mouth_wl = |m_idx: usize| -> &PiecewiseWorldline {
            let g = &self.gates[m_idx / 2];
            if m_idx % 2 == 0 {
                &g.mouth_a
            } else {
                &g.mouth_b
            }
        };
        let mouth_alive_cap = |m_idx: usize| -> f64 {
            let g = &self.gates[m_idx / 2];
            match g.collapse {
                Some(ref c) => {
                    if m_idx % 2 == 0 {
                        c.collapse_tau - EPS
                    } else {
                        c.collapse_tau + g.proper_offset_a_to_b - EPS
                    }
                }
                None => self.planning_tau_horizon,
            }
        };

        // `cutoff[m]` = `(latest_tau_on_m_reaching_viewpoint, first_gate_entered_or_direct)`
        // First seed direct past light cone from `viewpoint`:
        let mut cutoff: Vec<Option<f64>> = (0..m_count)
            .map(|m| mouth_wl(m).latest_causal_emission(viewpoint))
            .collect();

        // Backward relaxation across live comm/traversable throats for `m_count` rounds:
        // If exit mouth `v` can reach `viewpoint` at proper time `tau_v <= mouth_alive_cap(v)`,
        // then entry mouth `u` at `tau_u` (identified with `tau_v`) ALSO reaches `viewpoint`
        // atomically (`λ = 0` for signals!), extending `J^-(viewpoint)` to `J^-(γ_u(tau_u))`!
        let mut relay_collectors: Vec<(usize, Event4)> = Vec::new(); // (gate_id, collector_entry_event)
        for _ in 0..=m_count {
            let mut updated = false;
            for g in &self.gates {
                let ma = 2 * g.id;
                let mb = 2 * g.id + 1;

                // Signal entering B (`mb`) and exiting A (`ma`) toward `viewpoint`:
                if let Some(tau_a_obs) = cutoff[ma] {
                    let tau_a_live = tau_a_obs.min(mouth_alive_cap(ma));
                    if tau_a_live >= g.mouth_a.tau_min() {
                        let tau_b_entry = tau_a_live + g.proper_offset_a_to_b;
                        if tau_b_entry >= g.mouth_b.tau_min() && tau_b_entry <= mouth_alive_cap(mb)
                        {
                            if cutoff[mb].map_or(true, |cur| tau_b_entry > cur + EPS) {
                                cutoff[mb] = Some(tau_b_entry);
                                updated = true;
                            }
                            if let Some(ev_b) = g.mouth_b.event_at(tau_b_entry) {
                                relay_collectors.push((g.id, ev_b));
                                for other_m in 0..m_count {
                                    if let Some(t_other) =
                                        mouth_wl(other_m).latest_causal_emission(ev_b)
                                    {
                                        if cutoff[other_m].map_or(true, |cur| t_other > cur + EPS) {
                                            cutoff[other_m] = Some(t_other);
                                            updated = true;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }

                // Signal entering A (`ma`) and exiting B (`mb`) toward `viewpoint`:
                if let Some(tau_b_obs) = cutoff[mb] {
                    let tau_b_live = tau_b_obs.min(mouth_alive_cap(mb));
                    if tau_b_live >= g.mouth_b.tau_min() {
                        let tau_a_entry = tau_b_live - g.proper_offset_a_to_b;
                        if tau_a_entry >= g.mouth_a.tau_min() && tau_a_entry <= mouth_alive_cap(ma)
                        {
                            if cutoff[ma].map_or(true, |cur| tau_a_entry > cur + EPS) {
                                cutoff[ma] = Some(tau_a_entry);
                                updated = true;
                            }
                            if let Some(ev_a) = g.mouth_a.event_at(tau_a_entry) {
                                relay_collectors.push((g.id, ev_a));
                                for other_m in 0..m_count {
                                    if let Some(t_other) =
                                        mouth_wl(other_m).latest_causal_emission(ev_a)
                                    {
                                        if cutoff[other_m].map_or(true, |cur| t_other > cur + EPS) {
                                            cutoff[other_m] = Some(t_other);
                                            updated = true;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if !updated {
                break;
            }
        }

        // Sightings of all vessels strictly within `J^-_N(viewpoint)`:
        let mut vessel_sightings = Vec::new();
        for v in &self.vessels {
            let direct_tau = v.worldline.latest_causal_emission(viewpoint);
            let mut best_tau = direct_tau;
            let mut best_via_gate: Option<usize> = None;

            for &(gid, collector_ev) in &relay_collectors {
                if let Some(t_rel) = v.worldline.latest_causal_emission(collector_ev) {
                    if best_tau.map_or(true, |cur| t_rel > cur + EPS) {
                        best_tau = Some(t_rel);
                        best_via_gate = Some(gid);
                    }
                }
            }

            if let Some(tau_obs) = best_tau {
                let ev_obs = v.worldline.event_at(tau_obs).unwrap();
                let channel = match best_via_gate {
                    None => ObservationChannel::DirectLight {
                        light_delay_yr: (viewpoint.t - ev_obs.t).max(0.0),
                    },
                    Some(gid) => {
                        let slice_lead = ev_obs.t - viewpoint.t;
                        let direct_light_arrival_t = ev_obs.t + ev_obs.x.dist(viewpoint.x);
                        ObservationChannel::ViaWormhole {
                            first_entry_gate_id: gid,
                            coordinate_slice_lead_yr: slice_lead,
                            warning_lead_over_light_yr: direct_light_arrival_t - viewpoint.t,
                        }
                    }
                };
                vessel_sightings.push((
                    v.id,
                    WorldlineSighting {
                        label: v.name.clone(),
                        owner: v.owner,
                        latest_proper_time: tau_obs,
                        latest_event: ev_obs,
                        channel,
                    },
                ));
            }
        }

        // Collapse events are observable iff at least one mouth's collapse event lies in `J^-_N(viewpoint)`:
        let event_in_past = |ev: Event4| -> bool {
            if viewpoint.t - ev.t >= viewpoint.x.dist(ev.x) - 1e-8 {
                return true;
            }
            relay_collectors
                .iter()
                .any(|&(_, col_ev)| col_ev.t - ev.t >= col_ev.x.dist(ev.x) - 1e-8)
        };
        let observed_collapses = self
            .gates
            .iter()
            .filter_map(|g| {
                let col = g.collapse.as_ref()?;
                if event_in_past(col.event_a) || event_in_past(col.event_b) {
                    Some((g.id, col.clone()))
                } else {
                    None
                }
            })
            .collect();

        // Compute chronology margin strictly on the subgraph of gates where BOTH mouths have entered `J^-(viewpoint)`:
        let mut known_net = WorldlineNetwork::new();
        for g in &self.gates {
            let (Some(ta), Some(tb)) = (cutoff[2 * g.id], cutoff[2 * g.id + 1]) else {
                continue;
            };
            if g.collapse
                .as_ref()
                .is_some_and(|c| event_in_past(c.event_a) || event_in_past(c.event_b))
            {
                continue;
            }
            let ma = known_net.add_mouth(truncate_worldline(&g.mouth_a, ta.max(0.01)));
            let mb = known_net.add_mouth(truncate_worldline(&g.mouth_b, tb.max(0.01)));
            known_net.add_bidirectional_wormhole(ma, mb, g.proper_offset_a_to_b, 0.0);
        }
        let known_subgraph_min_margin_yr = if known_net.num_wormholes > 0 {
            let scans =
                known_net.scan_all_simple_cycles(0.0, self.planning_tau_horizon, 4, 1e-4);
            scans
                .into_iter()
                .filter(|s| s.min_shift.is_finite())
                .map(|s| s.min_shift)
                .reduce(f64::min)
        } else {
            None
        };

        let gate_mouth_cutoffs = (0..self.gates.len())
            .map(|gid| (cutoff[2 * gid], cutoff[2 * gid + 1]))
            .collect();

        EpistemicView {
            viewpoint,
            gate_mouth_cutoffs,
            vessel_sightings,
            observed_collapses,
            known_subgraph_min_margin_yr,
        }
    }
}

fn truncate_worldline(wl: &PiecewiseWorldline, tau_cap: f64) -> PiecewiseWorldline {
    let cap = tau_cap.clamp(wl.tau_min() + 1e-9, wl.tau_max());
    let mut segs = Vec::new();
    for s in &wl.segments {
        if s.tau_start >= cap {
            break;
        }
        let mut clipped = s.clone();
        if clipped.tau_end > cap {
            clipped.tau_end = cap;
        }
        segs.push(clipped);
    }
    PiecewiseWorldline {
        label: wl.label.clone(),
        segments: segs,
    }
}

/// Scenario 1: Causal Fortress Early-Warning Intercept.
/// Returns `(battle, fortress_view_at_t12, bare_light_view_at_t12)`.
pub fn scenario_causal_fortress_intercept() -> (SpacetimeBattle, EpistemicView, EpistemicView) {
    // Defender Home at x = 0. Comm picket forged at (t=0, x=0) with 10 AU Weylforge dock clearance:
    // mouth A stays at x = 0, mouth B cruises 10 ly to x = +10 ly at β = 1/sqrt(2) ≈ 0.70710678c
    // (arriving at t = 14.142 yr, proper time τ = 10.000 yr -> Δt = 4.142 yr into the coordinate future!),
    // then parks at x = 10 ly.
    let beta = 0.5_f64.sqrt();
    let dock_ly = 10.0 / AU_PER_LY;
    let mouth_a = PiecewiseWorldline::inertial(
        "HomeMouth_A",
        Event4::new(0.0, Vec3::ZERO),
        Vec3::ZERO,
        0.0,
        60.0,
    );
    let mut mouth_b = PiecewiseWorldline::inertial(
        "PicketMouth_B",
        Event4::new(0.0, Vec3::new(dock_ly, 0.0, 0.0)),
        Vec3::new(beta, 0.0, 0.0),
        0.0,
        10.0,
    );
    mouth_b.push_leg(Vec3::ZERO, 50.0); // Park at x ≈ 10.0 ly

    // Attacker Raider launches from x = 11.6 ly at t = 13.0 yr, cruising at -0.80c toward Home (x = 0):
    // Crosses x = 10.0 ly at t = 13.0 + 1.6 / 0.8 = 15.000 yr, and would hit x = 0 at t = 27.500 yr!
    let raider_wl = PiecewiseWorldline::inertial(
        "VesperRaider",
        Event4::new(13.0, Vec3::new(11.6, 0.0, 0.0)),
        Vec3::new(-0.80, 0.0, 0.0),
        0.0,
        25.0,
    );

    let mut with_fortress = SpacetimeBattle::new(60.0);
    with_fortress.add_gate(
        "FortressPicket-1",
        Faction::Solaris,
        GateClass::CommGauge {
            throat_radius_m: 1.0e-9,
        },
        6.73e19,
        0.0,
        mouth_a,
        mouth_b,
    );
    with_fortress.add_vessel(
        "VesperRaider-1",
        Faction::Vesper,
        VesselRole::StrikeFleet { power: 100.0 },
        raider_wl.clone(),
    );
    with_fortress.adjudicate_history();

    let mut bare_light = SpacetimeBattle::new(60.0);
    bare_light.add_vessel(
        "VesperRaider-1",
        Faction::Vesper,
        VesselRole::StrikeFleet { power: 100.0 },
        raider_wl,
    );
    bare_light.adjudicate_history();

    // Query Defender HQ at (t = 11.0 yr, x = 0):
    // Notice at t = 11.0 yr, the Raider hasn't even LAUNCHED yet in Home's simultaneous coordinate
    // slice (t_launch = 13.0 yr, crossing x=10 at t = 15.0 yr)!
    // Yet at τ_A = 11.0 yr, Picket B is at (t_B = 15.1421 yr, x = 10.0 ly), which ALREADY saw the
    // Raider cross x = 10.0 ly at t = 15.0 yr and relayed the warning back to Home at t = 10.8579 yr!
    let hq_event = Event4::new(11.0, Vec3::ZERO);
    let view_fortress = with_fortress.observe_at(hq_event);
    let view_bare = bare_light.observe_at(hq_event);
    (with_fortress, view_fortress, view_bare)
}

/// Scenario 2: Offensive Roman-Loop Demolition & Mass-Ratio Backfire.
/// When `bridge_mass_kg > picket_mass_kg`, Attacker's bridge kills Defender's Causal Fortress picket
/// (after the picket still transmits a final warning pre-collapse!). When `bridge_mass_kg` is lighter,
/// Attacker's own bridge blows up instead!
pub fn scenario_offensive_roman_demolition(bridge_mass_kg: f64) -> SpacetimeBattle {
    let beta = 0.70_f64;
    let gamma = 1.0 / (1.0 - beta * beta).sqrt();
    let d = 10.0_f64;
    let sigma1 = (d / beta) * (1.0 - 1.0 / gamma);

    let mut battle = SpacetimeBattle::new(30.0);
    // Defender holds an established 10 ly comm picket: B was carried from x=0 to x=10, so at equal
    // coordinate time t, B's proper clock lags A's by `sigma1` (`proper_offset_a_to_b = +sigma1` on
    // zero-origin stationary rays means entering B at coordinate time `t` (`τ_B = t`) exits A at
    // `τ_A = t - sigma1`, stepping backward into the past from x=10 to x=0!).
    battle.add_gate(
        "DefenderPicket",
        Faction::Solaris,
        GateClass::CommGauge {
            throat_radius_m: 1.0e-9,
        },
        6.73e19, // Λ = 0.01 * 6.73e19 = 6.73e17 kg
        sigma1,
        PiecewiseWorldline::inertial("Def_A", Event4::new(0.0, Vec3::ZERO), Vec3::ZERO, -10.0, 30.0),
        PiecewiseWorldline::inertial(
            "Def_B",
            Event4::new(0.0, Vec3::new(d, 0.0, 0.0)),
            Vec3::ZERO,
            -10.0,
            30.0,
        ),
    );

    // Attacker forges a siege bridge at x = 10 ly (with 10 AU dock clearance) at t = 0 and tows
    // mouth A toward x = 0 at -0.70c (anti-parallel advance: entering towed mouth A exits anchor B
    // at x = 10 in the past, feeding directly into Defender's B -> A jump back to x = 0!):
    let dock = 10.0 / AU_PER_LY;
    battle.add_gate(
        "AttackerBridge",
        Faction::Vesper,
        GateClass::CommGauge {
            throat_radius_m: 5.0e-9,
        },
        bridge_mass_kg,
        0.0,
        PiecewiseWorldline::inertial(
            "Atk_Towed",
            Event4::new(0.0, Vec3::new(d - dock, 0.001, 0.0)),
            Vec3::new(-beta, 0.0, 0.0),
            0.0,
            15.0,
        ),
        PiecewiseWorldline::inertial(
            "Atk_Anchor",
            Event4::new(0.0, Vec3::new(d, 0.001, 0.0)),
            Vec3::ZERO,
            0.0,
            30.0,
        ),
    );

    battle.adjudicate_history();
    battle
}

/// Scenario 3: Clustered Stargate Yard Chain-Collapse vs. Non-Chaining Hayward Comm Shell.
pub fn scenario_yard_cascade_vs_comm_shell(use_comm_gauges: bool) -> SpacetimeBattle {
    let mut battle = SpacetimeBattle::new(20.0);
    let class = if use_comm_gauges {
        GateClass::CommGauge {
            throat_radius_m: 1.0e-9,
        }
    } else {
        GateClass::Traversable {
            throat_radius_m: 100.0,
            radiation_sigma: 0.01,
            ship_transit_yr: 32.63 / 365.25,
        }
    };

    // Gate 0 is pushed across its own chronology horizon (distance 0.5 ly, backward shift 0.8 yr):
    battle.add_gate(
        "SacrificialTrigger",
        Faction::Vesper,
        class,
        1.36e17,
        -0.80,
        PiecewiseWorldline::inertial("Trig_A", Event4::new(0.0, Vec3::ZERO), Vec3::ZERO, 0.0, 20.0),
        PiecewiseWorldline::inertial(
            "Trig_B",
            Event4::new(0.0, Vec3::new(0.50, 0.0, 0.0)),
            Vec3::ZERO,
            0.0,
            20.0,
        ),
    );

    // Three neighboring gates parked 500 AU, 900 AU, and 2,000 AU away from Trig_A:
    // Notice 2,000 AU > 1,367.94 AU (outside Trig_A's primary kill sphere), YET the 900 AU gate's
    // secondary detonation sits only 2,000 - 900 = 1,100 AU < 1,367.94 AU from the 2,000 AU gate,
    // so a physical second-hop cascade destroys all four traversable gates!
    for (idx, dist_au) in [500.0, 900.0, 2_000.0].into_iter().enumerate() {
        let x_ly = dist_au / AU_PER_LY;
        battle.add_gate(
            format!("YardGate-{}", idx + 1),
            Faction::Solaris,
            class,
            1.36e17,
            0.0,
            PiecewiseWorldline::inertial(
                format!("Yard{}_A", idx + 1),
                Event4::new(0.0, Vec3::new(0.0, x_ly, 0.0)),
                Vec3::ZERO,
                0.0,
                20.0,
            ),
            PiecewiseWorldline::inertial(
                format!("Yard{}_B", idx + 1),
                Event4::new(0.0, Vec3::new(15.0, x_ly, 0.0)),
                Vec3::ZERO,
                0.0,
                20.0,
            ),
        );
    }

    battle.adjudicate_history();
    battle
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn causal_fortress_sees_global_future_without_leaking_and_is_boost_invariant() {
        let (battle, view_f, view_bare) = scenario_causal_fortress_intercept();

        // Bare starlight at (t = 11.0 yr, x = 0) CANNOT see a raider that launches at (t = 13.0, x = 11.6)!
        assert!(
            view_bare.vessel_sightings.is_empty(),
            "bare light leaked a future/spacelike launch!"
        );

        // With the 0.7071c Causal Fortress picket, Home at t = 11.0 yr ALREADY observes the raider
        // in its global coordinate future (`t_obs > 15.0 yr` -> +4.0+ yr slice lead, >14 yr ahead of light)!
        assert_eq!(view_f.vessel_sightings.len(), 1);
        let (_, ref sight) = view_f.vessel_sightings[0];
        match sight.channel {
            ObservationChannel::ViaWormhole {
                coordinate_slice_lead_yr,
                warning_lead_over_light_yr,
                ..
            } => {
                assert!(
                    coordinate_slice_lead_yr > 4.0,
                    "expected > +4 yr lead into global future, got {coordinate_slice_lead_yr}"
                );
                assert!(
                    warning_lead_over_light_yr > 14.0,
                    "expected > 14 yr lead over direct light, got {warning_lead_over_light_yr}"
                );
            }
            ObservationChannel::DirectLight { .. } => panic!("expected wormhole relay sighting"),
        }

        // Replay the ENTIRE 4D history in a Lorentz-boosted frame moving at v = (-0.45, 0.30, -0.15)c!
        // Every proper-time observation cutoff and vessel sighting proper time must agree!
        let w = Vec3::new(-0.45, 0.30, -0.15);
        let mut boosted = battle.boost_history(w);
        boosted.adjudicate_history();
        let view_boosted = boosted.observe_at(Event4::new(11.0, Vec3::ZERO).boost(w));
        assert_eq!(view_boosted.vessel_sightings.len(), 1);
        let tau_orig = sight.latest_proper_time;
        let tau_boost = view_boosted.vessel_sightings[0].1.latest_proper_time;
        assert!(
            (tau_orig - tau_boost).abs() < 1e-6,
            "Lorentz covariance broken: {tau_orig} vs {tau_boost}"
        );
    }

    #[test]
    fn roman_demolition_selects_lighter_throat_and_preserves_pre_collapse_warnings() {
        // Heavy siege bridge (5e20 kg > 6.73e19 kg): Defender's picket dies at x_crit ≈ 5.80 ly!
        let heavy = scenario_offensive_roman_demolition(5.0e20);
        assert!(heavy.gates[0].collapse.is_some(), "defender picket should collapse");
        assert!(heavy.gates[1].collapse.is_none(), "heavier attacker bridge should survive");

        // Light siege bridge (1e19 kg < 6.73e19 kg): Attacker's own bridge blows up instead!
        let light = scenario_offensive_roman_demolition(1.0e19);
        assert!(light.gates[0].collapse.is_none(), "heavier defender picket must survive");
        assert!(light.gates[1].collapse.is_some(), "lighter attacker bridge must self-destruct");

        // Verify Lorentz invariance of WHICH gate dies and AT WHAT PROPER TIME `collapse_tau`!
        let mut heavy_boosted = heavy.boost_history(Vec3::new(0.55, -0.25, 0.1));
        heavy_boosted.adjudicate_history();
        let t_orig = heavy.gates[0].collapse.as_ref().unwrap().collapse_tau;
        let t_boost = heavy_boosted.gates[0].collapse.as_ref().unwrap().collapse_tau;
        assert!((t_orig - t_boost).abs() < 1e-4, "{t_orig} vs {t_boost}");
    }

    #[test]
    fn traversable_yard_chains_within_1368_au_while_comm_gauges_do_not_chain() {
        let yard = scenario_yard_cascade_vs_comm_shell(false);
        // Trigger (0) collapses at τ=0; 500 AU (1) and 900 AU (2) collapse on the primary shell
        // (< 1,367.94 AU); and 2,000 AU (3) collapses on the second-hop shell from 900 AU
        // (2,000 - 900 = 1,100 AU < 1,367.94 AU)!
        assert!(yard.gates[0].collapse.is_some());
        assert!(yard.gates[1].collapse.is_some());
        assert!(yard.gates[2].collapse.is_some());
        assert!(yard.gates[3].collapse.is_some());

        // Verify exact Lorentz boost invariance of the multi-hop radiation cascade across all 4 gates!
        let w = Vec3::new(-0.55, 0.35, -0.20);
        let mut yard_boosted = yard.boost_history(w);
        yard_boosted.adjudicate_history();
        for gid in 0..4 {
            let t_orig = yard.gates[gid].collapse.as_ref().unwrap().collapse_tau;
            let t_boost = yard_boosted.gates[gid].collapse.as_ref().unwrap().collapse_tau;
            assert!(
                (t_orig - t_boost).abs() < 1e-6,
                "gate {gid} boost mismatch: {t_orig} vs {t_boost}"
            );
        }

        // Comm-gauge shell at identical 500 AU / 900 AU / 2,000 AU spacing: ONLY Trigger (0) dies!
        let comm_shell = scenario_yard_cascade_vs_comm_shell(true);
        assert!(comm_shell.gates[0].collapse.is_some());
        assert!(comm_shell.gates[1].collapse.is_none());
        assert!(comm_shell.gates[2].collapse.is_none());
        assert!(comm_shell.gates[3].collapse.is_none());
    }
}
