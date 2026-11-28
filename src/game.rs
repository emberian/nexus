//! Finite spacetime encounters. Exterior propagation, paired gate clocks and
//! observer records are shared by all four chronology laws. Optical scenarios
//! specify radial, thin-shell matching in the common rest frame of parked ports.

pub use crate::chronodynamics::CausalityAxiom;
use crate::chronodynamics::{
    analyze_radial_cycle, solve_deutsch_recorded, solve_novikov, CompiledEncounter, LocalRule,
    RadialCycle, TacticalEncounter,
};
use crate::griefing::{
    compute_entry_window, AdversaryOrder, AdversaryPolicy, EntryWindow, ObservedGate,
};
use crate::spacetime::InertialRay;
use crate::spacetime::{Event4, Vec3, AU_PER_LY, OA_MOUTH_RADIUS_LY};
use crate::static_net::StaticNetwork;
use crate::worldline_net::WorldlineSegment;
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

    /// Fractional energy deposit required by the scenario radiation damage rule.
    pub fn stability_sigma(self) -> f64 {
        match self {
            Self::CommGauge { .. } => 0.01,
            Self::Traversable {
                radiation_sigma, ..
            } => radiation_sigma,
        }
    }

    pub fn throat_radius_m(self) -> f64 {
        match self {
            Self::CommGauge { throat_radius_m }
            | Self::Traversable {
                throat_radius_m, ..
            } => throat_radius_m,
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
    ImperialLatch {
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
    /// Commissioning can stop a phase sweep before the offered offset.
    stopped_offset: Option<f64>,
    /// End of semiclassical predictive control on this gate’s A clock.
    pub unresolved_from: Option<f64>,
    pub mouth_a: PiecewiseWorldline,
    pub mouth_b: PiecewiseWorldline,
    pub collapse: Option<GateCollapse>,
}

impl WormholeGate {
    pub fn operating_offset(&self) -> f64 {
        self.stopped_offset.unwrap_or(self.proper_offset_a_to_b)
    }

    pub fn boost(&self, vel: Vec3) -> Self {
        Self {
            id: self.id,
            label: self.label.clone(),
            owner: self.owner,
            class: self.class,
            mass_kg: self.mass_kg,
            proper_offset_a_to_b: self.proper_offset_a_to_b,
            stopped_offset: None,
            unresolved_from: None,
            mouth_a: self.mouth_a.boost(vel),
            mouth_b: self.mouth_b.boost(vel),
            collapse: None, // Recomputed covariantly by `adjudicate_history`!
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum VesselRole {
    Linelayer,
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

#[derive(Clone, Debug, PartialEq)]
pub enum TransitResult {
    Completed {
        entry_tau: f64,
        exit_tau: f64,
        entry: Event4,
        exit: Event4,
    },
    Pinched {
        entry_tau: f64,
    },
    Refused(&'static str),
    VesselLost,
    UnknownBeyondHorizon,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum VesselFate {
    Active,
    PinchedInThroat { gate_id: usize },
    UnknownBeyondHorizon { gate_id: usize },
    DestroyedInEngagement { by_vessel: usize },
}

#[derive(Clone, Debug)]
pub struct Vessel {
    pub id: usize,
    pub name: String,
    pub owner: Faction,
    pub role: VesselRole,
    /// Submitted exterior flight plan, retained to make adjudication replayable.
    pub worldline: PiecewiseWorldline,
    /// Realized exterior segments in ship-clock order. A throat crossing leaves a gap.
    pub exterior_legs: Vec<WorldlineSegment>,
    pub booked_transits: Vec<BookedTransit>,
    pub transit_results: Vec<TransitResult>,
    pub fate: VesselFate,
    pub fate_event: Option<Event4>,
}

impl Vessel {
    pub fn boost(&self, vel: Vec3) -> Self {
        let worldline = self.worldline.boost(vel);
        Self {
            id: self.id,
            name: self.name.clone(),
            owner: self.owner,
            role: self.role,
            exterior_legs: worldline.segments.clone(),
            worldline,
            booked_transits: self.booked_transits.clone(),
            transit_results: Vec::new(),
            fate: VesselFate::Active,
            fate_event: None,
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
    pub role: VesselRole,
    pub velocity: Vec3,
    pub fate: VesselFate,
    pub latest_proper_time: f64,
    pub latest_event: Event4,
    pub channel: ObservationChannel,
}

#[derive(Clone, Debug)]
pub struct EpistemicView {
    pub viewpoint: Event4,
    pub observed_gates: Vec<ObservedGate>,
    /// Paired cutoffs for gates with at least one observed mouth, in discovery-id order.
    pub gate_mouth_cutoffs: Vec<(Option<f64>, Option<f64>)>,
    pub vessel_sightings: Vec<(usize, WorldlineSighting)>,
    pub signals: Vec<LocalSignal>,
    pub observed_collapses: Vec<(usize, GateCollapse)>,
    /// Stationary service reserve inferred from observed paired clock readings.
    pub known_subgraph_min_margin_yr: Option<f64>,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum FeedbackOrder {
    Warn,
    #[default]
    Copy,
    Flip,
}

impl FeedbackOrder {
    fn encounter(self) -> CompiledEncounter {
        // Sensor records a launch (2), relay returns it to launch control
        // (0), and the defender diverts on the local sensor output (3).
        let order = match self {
            Self::Warn => LocalRule::Input(true),
            Self::Copy => LocalRule::Copy(0),
            Self::Flip => LocalRule::Not(0),
        };
        TacticalEncounter {
            slots: vec![
                LocalRule::Copy(2),
                order,
                LocalRule::Copy(1),
                LocalRule::Copy(2),
            ],
            cut: vec![0],
        }
        .compile()
        .expect("cutting the launch-report wire opens this encounter")
    }
}

#[derive(Clone, Debug)]
pub enum ChronologyOutcome {
    Disrupted {
        gates: Vec<usize>,
    },
    Latched {
        gate: usize,
    },
    PlanckReliabilityHorizonUnresolved,
    OpticalGeometryUnspecified,
    Novikov {
        histories: Vec<usize>,
        selected: Option<usize>,
    },
    Deutsch {
        probabilities: Vec<f64>,
        entropy_nats: f64,
        record: usize,
    },
}

#[derive(Clone, Debug)]
pub struct ChronologyReport {
    pub cycle: Vec<usize>,
    pub optics: Option<RadialCycle>,
    /// Proper offset A→B at the transition of the commanded gate.
    pub crossing_offset: f64,
    /// Positive return margin at the physical boundary, log metres. For an
    /// astronomical yard this lies far below one ulp of coordinate time.
    pub log_critical_margin_m: Option<f64>,
    /// Paired A-clock reading on each visited gate, in flight order.
    pub mouth_a_times: Vec<f64>,
    pub outcome: ChronologyOutcome,
}

#[derive(Clone, Copy, Debug)]
pub struct LocalSignal {
    pub event: Event4,
    pub action: SignalAction,
    pub received: bool,
    pub issued: bool,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SignalAction {
    LaunchRaider,
    DivertInterceptor,
}
#[derive(Clone, Debug, Default)]
pub struct SpacetimeBattle {
    pub gates: Vec<WormholeGate>,
    pub vessels: Vec<Vessel>,
    pub planning_tau_horizon: f64,
    pub axiom: CausalityAxiom,
    pub feedback: FeedbackOrder,
    pub seed: u32,
    pub committed_report: Option<usize>,
    pub signals: Vec<LocalSignal>,
    pub commissioned_gate: Option<usize>,
    /// Specified geodesic families for an optical exhibit. Empty searches the
    /// encounter's primitive gate words in both directions.
    pub radial_itineraries: Vec<Vec<usize>>,
    pub reports: Vec<ChronologyReport>,
    /// A separate scenario constitutive law for an energetic shell after a pinch.
    pub discharge_fraction: f64,
}

impl SpacetimeBattle {
    pub fn new(planning_tau_horizon: f64) -> Self {
        Self {
            gates: Vec::new(),
            vessels: Vec::new(),
            planning_tau_horizon,
            ..Self::default()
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
            stopped_offset: None,
            unresolved_from: None,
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
            exterior_legs: worldline.segments.clone(),
            worldline,
            booked_transits: Vec::new(),
            transit_results: Vec::new(),
            fate: VesselFate::Active,
            fate_event: None,
        });
        id
    }

    /// Validates a linelayer cruise speed locally (`<= 0.74c` Lorentz-contraction cap).
    /// Crucially, legality NEVER inspects hidden enemy mouths outside `J^-(p)`.
    pub fn validate_local_linelayer_burn(vel: Vec3) -> Result<(), &'static str> {
        if !vel.norm().is_finite() || vel.norm() > 0.74 {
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
            reports: Vec::new(),
            signals: self
                .signals
                .iter()
                .map(|s| LocalSignal {
                    event: s.event.boost(vel),
                    ..*s
                })
                .collect(),
            ..self.clone()
        }
    }

    /// Replay concession decisions in filing order. A witness is dated on the
    /// offending gate's own clock, so unrelated mouth ages are never compared.
    pub fn adjudicate_history(&mut self) {
        self.reports.clear();
        for gate in &mut self.gates {
            gate.collapse = None;
            gate.stopped_offset = None;
            gate.unresolved_from = None;
        }
        let network = self.worldline_network();
        let mut encounters = Vec::new();
        let mut visit = |word: &[usize]| {
            if let Some(encounter) = self.cycle_encounter(&network, word) {
                encounters.push(encounter);
            }
        };
        if self.radial_itineraries.is_empty() {
            primitive_words(self, &network, &mut visit);
        } else {
            for word in &self.radial_itineraries {
                visit(word);
            }
        }
        let axiom = self.axiom;
        let compare = |a: &CycleEncounter, b: &CycleEncounter| {
            let optical_tie = if axiom == CausalityAxiom::SemiclassicalVisser {
                let margin = |e: &CycleEncounter| {
                    e.report.log_critical_margin_m.unwrap_or(f64::NEG_INFINITY)
                };
                margin(b).total_cmp(&margin(a))
            } else {
                std::cmp::Ordering::Equal
            };
            a.commission
                .cmp(&b.commission)
                .then_with(|| b.sweep_remaining.total_cmp(&a.sweep_remaining))
                .then(optical_tie)
                .then_with(|| a.commission_tau.total_cmp(&b.commission_tau))
        };
        encounters.sort_by(|a, b| compare(a, b).then_with(|| a.report.cycle.cmp(&b.report.cycle)));
        for group in encounters.chunk_by(|a, b| compare(a, b).is_eq()) {
            // Every simultaneous witness sees the same pre-transition windows.
            let active: Vec<_> = group
                .iter()
                .filter(|e| {
                    e.report.cycle.iter().all(|t| {
                        let g = &self.gates[t / 2];
                        g.collapse.is_none() && g.unresolved_from.is_none()
                    })
                })
                .collect();
            let mut fire = false;
            for encounter in active {
                let report = &encounter.report;
                match &report.outcome {
                    ChronologyOutcome::Disrupted { gates } => {
                        fire |= self.discharge_fraction > 0.;
                        for &gid in gates {
                            if self.gates[gid].collapse.is_some() {
                                continue;
                            }
                            let i = report.cycle.iter().position(|t| t / 2 == gid).unwrap();
                            if gid == encounter.commission {
                                self.gates[gid].stopped_offset = Some(report.crossing_offset);
                            }
                            self.close_gate(
                                gid,
                                report.mouth_a_times[i],
                                CollapseReason::VisserHorizon {
                                    cycle_throats: report.cycle.clone(),
                                },
                                self.discharge_fraction,
                            );
                        }
                    }
                    ChronologyOutcome::Latched { gate } => {
                        let i = report.cycle.iter().position(|t| t / 2 == *gate).unwrap();
                        self.gates[*gate].stopped_offset = Some(report.crossing_offset);
                        self.close_gate(
                            *gate,
                            report.mouth_a_times[i],
                            CollapseReason::ImperialLatch {
                                cycle_throats: report.cycle.clone(),
                            },
                            0.0,
                        );
                    }
                    ChronologyOutcome::PlanckReliabilityHorizonUnresolved
                    | ChronologyOutcome::OpticalGeometryUnspecified => {
                        self.gates[encounter.commission].stopped_offset =
                            Some(report.crossing_offset);
                        for (&tid, &age) in report.cycle.iter().zip(&report.mouth_a_times) {
                            let g = &mut self.gates[tid / 2];
                            g.unresolved_from =
                                Some(g.unresolved_from.map_or(age, |old| old.min(age)));
                        }
                    }
                    _ => {}
                }
                self.reports.push(report.clone());
            }
            if fire {
                self.propagate_discharges();
            }
        }

        self.resolve_vessels();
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
                        c.collapse_tau.next_down()
                    } else {
                        (c.collapse_tau + g.operating_offset()).next_down()
                    }
                }
                None => g.unresolved_from.map_or(self.planning_tau_horizon, |a| {
                    (if m_idx % 2 == 0 {
                        a
                    } else {
                        a + g.operating_offset()
                    })
                    .next_down()
                }),
            }
        };

        // `cutoff[m]` = `(latest_tau_on_m_reaching_viewpoint, first_gate_entered_or_direct)`
        // First seed direct past light cone from `viewpoint`:
        let mut cutoff: Vec<Option<f64>> = (0..m_count)
            .map(|m| mouth_wl(m).latest_causal_emission(viewpoint))
            .collect();

        // Propagate a past cutoff through the paired, actually operating
        // interval. Keep only the latest collector on each timelike port.
        let mut collectors = vec![None::<(f64, Event4)>; m_count];
        let repeatable = self.stationary_receive_windows();
        loop {
            let mut updated = false;
            for circuit in &repeatable {
                // Once an observer can receive a negative lap, each repetition
                // extends the visible cut until a port closes. Jump directly to
                // the latest feasible cut on each port of this stationary orbit.
                if circuit
                    .iter()
                    .any(|&(m, lo, _)| cutoff[m].is_some_and(|t| t >= lo))
                {
                    for &(m, _, hi) in circuit {
                        if cutoff[m].is_none_or(|old| hi > old + EPS) {
                            cutoff[m] = Some(hi);
                            updated = true;
                        }
                    }
                }
            }
            for g in &self.gates {
                for (exit, entry, shift) in [
                    (2 * g.id, 2 * g.id + 1, g.operating_offset()),
                    (2 * g.id + 1, 2 * g.id, -g.operating_offset()),
                ] {
                    let Some(seen) = cutoff[exit] else { continue };
                    let exit_tau = seen
                        .min(mouth_alive_cap(exit))
                        .min(mouth_wl(exit).tau_max())
                        .min(mouth_alive_cap(entry) - shift)
                        .min(mouth_wl(entry).tau_max() - shift);
                    if exit_tau < mouth_wl(exit).tau_min() {
                        continue;
                    }
                    let tau = exit_tau + shift;
                    let Some(ev) = mouth_wl(entry).event_at(tau) else {
                        continue;
                    };
                    if collectors[entry].is_some_and(|(old, _)| tau <= old) {
                        continue;
                    }
                    collectors[entry] = Some((tau, ev));
                    for (m, latest) in cutoff.iter_mut().enumerate() {
                        if let Some(t) = mouth_wl(m).latest_causal_emission(ev) {
                            if latest.is_none_or(|old| t > old + EPS) {
                                *latest = Some(t);
                                updated = true;
                            }
                        }
                    }
                }
            }
            if !updated {
                break;
            }
        }
        let relay_collectors: Vec<_> = collectors
            .into_iter()
            .enumerate()
            .filter_map(|(i, c)| c.map(|(_, p)| (i / 2, p)))
            .collect();

        let event_in_past = |ev: Event4| {
            ev.causally_precedes(viewpoint, EPS)
                || relay_collectors
                    .iter()
                    .any(|(_, p)| ev.causally_precedes(*p, EPS))
        };

        // Search exterior segments individually: spacecraft can leave ordinary space
        // for a finite proper time, and emerge earlier in chart time than they entered.
        let mut vessel_sightings = Vec::new();
        for v in &self.vessels {
            let mut best = v.latest_emission(viewpoint);
            let mut best_via_gate: Option<usize> = None;

            for &(gid, collector_ev) in &relay_collectors {
                if let Some(report) = v.latest_emission(collector_ev) {
                    if best.is_none_or(|(tau, _, _)| report.0 > tau + EPS) {
                        best = Some(report);
                        best_via_gate = Some(gid);
                    }
                }
            }

            if let Some((tau_obs, ev_obs, velocity)) = best {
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
                        role: v.role,
                        velocity,
                        fate: if v.fate_event.is_some_and(event_in_past) {
                            v.fate
                        } else {
                            VesselFate::Active
                        },
                        latest_proper_time: tau_obs,
                        latest_event: ev_obs,
                        channel,
                    },
                ));
            }
        }

        // Collapse events are observable iff at least one mouth's collapse event lies in `J^-_N(viewpoint)`:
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

        let observed_gates: Vec<_> = self
            .gates
            .iter()
            .filter_map(|g| {
                if g.collapse
                    .as_ref()
                    .is_some_and(|c| event_in_past(c.event_a) || event_in_past(c.event_b))
                {
                    return None;
                }
                let tau = cutoff[2 * g.id]?.min(cutoff[2 * g.id + 1]? - g.operating_offset());
                if g.unresolved_from.is_some_and(|end| tau >= end) {
                    return None;
                }
                let paired = tau + g.operating_offset();
                let a = g.mouth_a.event_at(tau)?;
                let b = g.mouth_b.event_at(paired)?;
                if g.mouth_a.velocity_at(tau)?.1.norm() > EPS
                    || g.mouth_b.velocity_at(paired)?.1.norm() > EPS
                {
                    return None;
                }
                Some(ObservedGate {
                    gate_id: g.id,
                    owner: g.owner,
                    a: a.x,
                    b: b.x,
                    offset_a_to_b: b.t - a.t,
                })
            })
            .collect();
        let known_subgraph_min_margin_yr = observed_gates
            .iter()
            .filter_map(|g| {
                let net =
                    observed_network(observed_gates.iter().filter(|old| old.gate_id != g.gate_id));
                let w = compute_entry_window(&net, g.a, g.b, 0., 0.).ok()?;
                Some((g.offset_a_to_b - w.lower).min(w.upper - g.offset_a_to_b))
            })
            .reduce(f64::min);
        let gate_mouth_cutoffs = cutoff
            .chunks_exact(2)
            .filter(|p| p[0].is_some() || p[1].is_some())
            .map(|p| (p[0], p[1]))
            .collect();

        EpistemicView {
            viewpoint,
            signals: self
                .signals
                .iter()
                .copied()
                .filter(|s| event_in_past(s.event))
                .collect(),
            observed_gates,
            gate_mouth_cutoffs,
            vessel_sightings,
            observed_collapses,
            known_subgraph_min_margin_yr,
        }
    }
}

fn four_velocity(ray: &InertialRay) -> Event4 {
    Event4::new(ray.gamma, ray.vel.scale(ray.gamma))
}

/// Rotation-free transport taking the entry mouth's four-velocity u to the exit
/// mouth's v and fixing both transverse axes orthogonal to span(u,v).
fn transport_velocity(w: Event4, u: Event4, v: Event4) -> Vec3 {
    let sum = Event4::new(u.t + v.t, u.x.add(v.x));
    let a = w.minkowski_dot(sum) / (1.0 - u.minkowski_dot(v));
    let b = -2.0 * w.minkowski_dot(u);
    let t = w.t + a * sum.t + b * v.t;
    w.x.add(sum.x.scale(a)).add(v.x.scale(b)).scale(1.0 / t)
}

fn clip_flight(legs: &mut Vec<WorldlineSegment>, end: f64) {
    legs.retain(|s| s.tau_start <= end);
    if let Some(s) = legs.last_mut() {
        s.tau_end = s.tau_end.min(end);
    }
}

impl Vessel {
    /// Exterior event on the ship's own clock, including both ends of a booking.
    pub fn exterior_event_at(&self, tau: f64) -> Option<Event4> {
        let leg = self
            .exterior_legs
            .iter()
            .rev()
            .find(|leg| leg.tau_start <= tau && tau <= leg.tau_end)?;
        Some(leg.ray.event_at(tau - leg.tau_start))
    }

    fn latest_emission(&self, receiver: Event4) -> Option<(f64, Event4, Vec3)> {
        self.exterior_legs.iter().rev().find_map(|leg| {
            let t = leg.ray.latest_causal_emission(receiver);
            if t < 0.0 {
                return None;
            }
            let elapsed = t.min(leg.tau_end - leg.tau_start);
            Some((
                leg.tau_start + elapsed,
                leg.ray.event_at(elapsed),
                leg.ray.vel,
            ))
        })
    }

    fn realize_bookings(&mut self, gates: &[WormholeGate]) {
        self.exterior_legs.clone_from(&self.worldline.segments);
        self.fate = VesselFate::Active;
        self.fate_event = None;
        self.transit_results.clear();
        let mut available_from = self.worldline.tau_min();
        for i in 0..self.booked_transits.len() {
            if self.fate != VesselFate::Active {
                self.transit_results.push(
                    if matches!(self.fate, VesselFate::UnknownBeyondHorizon { .. }) {
                        TransitResult::UnknownBeyondHorizon
                    } else {
                        TransitResult::VesselLost
                    },
                );
                continue;
            }
            let booking = self.booked_transits[i].clone();
            let result = gates
                .get(booking.gate_id)
                .ok_or("unknown gate")
                .and_then(|g| self.enter_gate(g, &booking, available_from))
                .unwrap_or_else(TransitResult::Refused);
            if let TransitResult::Completed { exit_tau, .. } = result {
                available_from = exit_tau;
            }
            self.transit_results.push(result);
        }
    }

    fn enter_gate(
        &mut self,
        g: &WormholeGate,
        booking: &BookedTransit,
        available_from: f64,
    ) -> Result<TransitResult, &'static str> {
        let delay = booking.transit_duration_yr;
        let minimum = g.class.ship_transit_yr().ok_or("signal-only gate")?;
        if !delay.is_finite()
            || delay <= 0.0
            || delay < minimum
            || !booking.entry_mouth_tau.is_finite()
        {
            return Err("invalid booked passage time");
        }
        let (from, to, offset, closure_shift) = if booking.enter_a_to_b {
            (&g.mouth_a, &g.mouth_b, g.operating_offset(), 0.0)
        } else {
            (
                &g.mouth_b,
                &g.mouth_a,
                -g.operating_offset(),
                g.operating_offset(),
            )
        };
        let entry_stamp = booking.entry_mouth_tau;
        let exit_stamp = entry_stamp + delay + offset;
        let entry = from
            .event_at(entry_stamp)
            .ok_or("entry outside mouth lifetime")?;
        let closes = g.collapse.as_ref().map(|c| c.collapse_tau + closure_shift);
        if closes.is_some_and(|stamp| stamp < entry_stamp) {
            return Err("gate already closed");
        }
        // A reservation commits a ship already physically at this mouth. Project
        // the boarding event into each eligible flight segment's local tetrad.
        let (index, entry_tau) = self
            .exterior_legs
            .iter()
            .enumerate()
            .find_map(|(i, s)| {
                let rest = entry.sub(s.ray.p0).boost(s.ray.vel);
                let tau = s.tau_start + rest.t;
                let roundoff = 128.0
                    * f64::EPSILON
                    * (1.0 + entry.t.abs() + entry.x.norm() + s.ray.p0.t.abs() + s.ray.p0.x.norm())
                    * s.ray.gamma;
                let lo = s.tau_start.max(available_from);
                (lo <= s.tau_end
                    && rest.x.norm() <= roundoff
                    && tau >= lo - roundoff
                    && tau <= s.tau_end + roundoff)
                    .then(|| (i, tau.clamp(lo, s.tau_end)))
            })
            .ok_or("ship misses the booked entry event")?;

        if g.unresolved_from
            .is_some_and(|end| end + closure_shift <= entry_stamp + delay)
        {
            clip_flight(&mut self.exterior_legs, entry_tau);
            self.fate = VesselFate::UnknownBeyondHorizon { gate_id: g.id };
            return Ok(TransitResult::UnknownBeyondHorizon);
        }
        if closes.is_some_and(|stamp| stamp <= entry_stamp + delay) {
            clip_flight(&mut self.exterior_legs, entry_tau);
            self.fate = VesselFate::PinchedInThroat { gate_id: g.id };
            let c = g.collapse.as_ref().unwrap();
            self.fate_event = Some(if booking.enter_a_to_b {
                c.event_a
            } else {
                c.event_b
            });
            return Ok(TransitResult::Pinched { entry_tau });
        }
        let exit = to
            .event_at(exit_stamp)
            .ok_or("exit outside mouth lifetime")?;
        let velocity = |mouth: &PiecewiseWorldline, stamp: f64| {
            let (gamma, speed) = mouth.velocity_at(stamp).unwrap();
            Event4::new(gamma, speed.scale(gamma))
        };
        let u = velocity(from, entry_stamp);
        let v = velocity(to, exit_stamp);
        let exit_tau = entry_tau + delay;
        let mut suffix = self.exterior_legs.split_off(index);
        let mut inbound = suffix[0].clone();
        inbound.tau_end = entry_tau;
        self.exterior_legs.push(inbound);
        // Freeze remaining exterior burn durations through transit. The ship
        // resumes that plan in the exit-mouth frame with its proper age advanced.
        let mut origin = exit;
        suffix[0].tau_start = entry_tau;
        for leg in &mut suffix {
            let dtau = leg.tau_end - leg.tau_start;
            let new_vel = transport_velocity(four_velocity(&leg.ray), u, v);
            leg.retarget_inertial(origin, new_vel, leg.tau_start + delay, leg.tau_end + delay);
            origin = leg.ray.event_at(dtau);
        }
        self.exterior_legs.extend(suffix);
        Ok(TransitResult::Completed {
            entry_tau,
            exit_tau,
            entry,
            exit,
        })
    }
}

/// Tactical contact distance in the engaging fleet's instantaneous rest frame.
pub const ENGAGEMENT_RANGE_LY: f64 = 1.0 / AU_PER_LY;

/// The closest pair of simultaneous events within the two finite legs,
/// measured in the engaging fleet's own rest frame.
fn closest_approach(a: &WorldlineSegment, b: &WorldlineSegment) -> Option<(Event4, f64)> {
    let r = b.ray.p0.sub(a.ray.p0).boost(a.ray.vel);
    let u = four_velocity(&b.ray).boost(a.ray.vel);
    let a_duration = a.tau_end - a.tau_start;
    let b_duration = b.tau_end - b.tau_start;
    let lo = 0.0_f64.max(-r.t / u.t);
    let hi = b_duration.min((a_duration - r.t) / u.t);
    if lo > hi {
        return None;
    }
    let speed_sq = u.x.norm_sq();
    let closest = if speed_sq <= 1e-28 {
        lo
    } else {
        (-r.x.dot(u.x) / speed_sq).clamp(lo, hi)
    };
    if r.x.add(u.x.scale(closest)).norm() > ENGAGEMENT_RANGE_LY {
        return None;
    }
    let emit = a.ray.event_at((r.t + closest * u.t).clamp(0.0, a_duration));
    Some((emit, b.tau_start + closest))
}

fn first_contact_receipt(
    legs: &[WorldlineSegment],
    emit: Event4,
    after: f64,
) -> Option<(f64, Event4)> {
    // A target may burn or enter a throat between encounter and receipt. Require
    // an actual null intersection on a surviving exterior leg of its own history.
    legs.iter().find_map(|leg| {
        let local = leg.ray.earliest_causal_arrival(emit);
        let span = leg.tau_end - leg.tau_start;
        let roundoff = 64.0 * f64::EPSILON * (1.0 + local.abs() + span + leg.tau_start.abs());
        if local < -roundoff || local > span + roundoff || leg.tau_start + local < after - roundoff
        {
            return None;
        }
        let local = local.clamp(0.0, span);
        Some((leg.tau_start + local, leg.ray.event_at(local)))
    })
}

impl SpacetimeBattle {
    fn resolve_vessels(&mut self) {
        for vessel in &mut self.vessels {
            vessel.realize_bookings(&self.gates);
        }
        // Higher combat power wins an encounter. Equal-power fleets have public
        // priority by commissioning order. All possible destroyers of a fleet
        // therefore have final flight histories before that fleet can engage.
        let mut combat: Vec<_> = self
            .vessels
            .iter()
            .filter_map(|v| match v.role {
                VesselRole::Interceptor { power } | VesselRole::StrikeFleet { power }
                    if power.is_finite() && power > 0.0 && v.owner != Faction::Neutral =>
                {
                    Some((v.id, power))
                }
                _ => None,
            })
            .collect();
        combat.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(&b.0)));
        for (rank, &(id, _)) in combat.iter().enumerate() {
            let target = &self.vessels[id];
            let mut earliest: Option<(f64, Event4, usize)> = None;
            for &(other, _) in &combat[..rank] {
                let attacker = &self.vessels[other];
                if attacker.owner == target.owner {
                    continue;
                }
                for a in &attacker.exterior_legs {
                    for (i, b) in target.exterior_legs.iter().enumerate() {
                        let hit = closest_approach(a, b).and_then(|(emit, after)| {
                            first_contact_receipt(&target.exterior_legs[i..], emit, after)
                        });
                        if let Some((tau, event)) = hit {
                            if earliest.is_none_or(|(previous, _, _)| tau < previous) {
                                earliest = Some((tau, event, other));
                            }
                        }
                    }
                }
            }
            if let Some((tau, event, by_vessel)) = earliest {
                let v = &mut self.vessels[id];
                clip_flight(&mut v.exterior_legs, tau);
                v.fate = VesselFate::DestroyedInEngagement { by_vessel };
                v.fate_event = Some(event);
                let mut lost = false;
                for transit in &mut v.transit_results {
                    if matches!(transit, TransitResult::Completed { entry_tau, .. }
                        | TransitResult::Pinched { entry_tau } if *entry_tau >= tau)
                    {
                        lost = true;
                    }
                    if lost {
                        *transit = TransitResult::VesselLost;
                    }
                }
            }
        }
    }
}

fn observed_network<'a>(gates: impl Iterator<Item = &'a ObservedGate>) -> StaticNetwork {
    let mut net = StaticNetwork::new();
    for g in gates {
        let a = net.add_mouth("A", g.a, 1., 1., None);
        let b = net.add_mouth("B", g.b, 1., 1., None);
        net.add_bidirectional_wormhole(a, b, g.offset_a_to_b);
    }
    net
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

/// Two parked radial pairs with short exterior access legs. Holding mass fixed
/// while varying the entrant radius exchanges the material pinch victim.
pub fn scenario_offensive_roman_demolition(bridge_radius_m: f64) -> SpacetimeBattle {
    let mut battle = SpacetimeBattle::new(40.);
    for (name, owner, radius, a, b, offset) in [
        (
            "Defender picket",
            Faction::Solaris,
            100.,
            Vec3::ZERO,
            Vec3::new(10., 0., 0.),
            8.,
        ),
        (
            "Siege bridge",
            Faction::Vesper,
            bridge_radius_m,
            Vec3::new(4., 0., 0.),
            Vec3::new(6., 0., 0.),
            -0.8,
        ),
    ] {
        battle.add_gate(
            name,
            owner,
            GateClass::CommGauge {
                throat_radius_m: radius,
            },
            1e17,
            offset,
            parked("A", a, 0., 40.),
            parked("B", b, 0., 40.),
        );
    }
    battle.adjudicate_history();
    battle
}

/// Scenario 3: Clustered Stargate Yard Chain-Collapse vs. Non-Chaining Hayward Comm Shell.
pub fn scenario_yard_cascade_vs_comm_shell(use_comm_gauges: bool) -> SpacetimeBattle {
    let mut battle = SpacetimeBattle::new(20.0);
    battle.discharge_fraction = 0.70;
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
        PiecewiseWorldline::inertial(
            "Trig_A",
            Event4::new(0.0, Vec3::ZERO),
            Vec3::ZERO,
            0.0,
            20.0,
        ),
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

    if let Some(duration) = class.ship_transit_yr() {
        // The first yard port is struck at 0.50 yr + 500 AU/c. The day
        // ferry clears it; the relief ferry is still in the throat.
        for (name, departure) in [("Day ferry", 0.25), ("Relief ferry", 0.47)] {
            let gate_id = 1;
            let docked = battle.gates[gate_id].mouth_a.clone();
            let id = battle.add_vessel(
                name,
                Faction::Solaris,
                VesselRole::VoidMote {
                    compute_per_yr: 1.0,
                },
                docked,
            );
            battle.vessels[id].booked_transits.push(BookedTransit {
                gate_id,
                enter_a_to_b: true,
                entry_mouth_tau: departure,
                transit_duration_yr: duration,
            });
        }
    }
    battle.adjudicate_history();
    battle
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ship_gate(battle: &mut SpacetimeBattle, offset: f64, exit_velocity: Vec3) -> usize {
        battle.add_gate(
            "Ferry",
            Faction::Solaris,
            GateClass::Traversable {
                throat_radius_m: 100.0,
                radiation_sigma: 1.0,
                ship_transit_yr: 0.5,
            },
            1.0,
            offset,
            PiecewiseWorldline::inertial("West", Event4::default(), Vec3::ZERO, 0.0, 20.0),
            PiecewiseWorldline::inertial(
                "East",
                Event4::new(0.0, Vec3::new(10.0, 0.0, 0.0)),
                exit_velocity,
                0.0,
                20.0,
            ),
        )
    }

    fn ship_booking(gate_id: usize, enter_a_to_b: bool, entry_mouth_tau: f64) -> BookedTransit {
        BookedTransit {
            gate_id,
            enter_a_to_b,
            entry_mouth_tau,
            transit_duration_yr: 0.5,
        }
    }

    #[test]
    fn bookings_cross_both_directions_without_emitting_from_inside_a_throat() {
        let mut battle = SpacetimeBattle::new(20.0);
        let gate = ship_gate(&mut battle, -2.0, Vec3::ZERO);
        let id = battle.add_vessel(
            "Courier",
            Faction::Solaris,
            VesselRole::VoidMote {
                compute_per_yr: 1.0,
            },
            PiecewiseWorldline::inertial("Courier", Event4::default(), Vec3::ZERO, 0.0, 10.0),
        );
        battle.vessels[id].booked_transits = vec![
            ship_booking(gate, true, 5.0),
            ship_booking(gate, false, 4.5),
            // Already back at West, hence this East reservation cannot be used.
            ship_booking(gate, false, 8.0),
        ];
        battle.adjudicate_history();
        let v = &battle.vessels[id];
        assert!(v.exterior_event_at(5.25).is_none());
        assert_eq!(
            v.exterior_event_at(5.5),
            battle.gates[gate].mouth_b.event_at(3.5)
        );
        assert_eq!(
            v.exterior_event_at(6.5),
            battle.gates[gate].mouth_b.event_at(4.5)
        );
        assert!(v.exterior_event_at(6.75).is_none());
        assert_eq!(
            v.exterior_event_at(7.0),
            battle.gates[gate].mouth_a.event_at(7.0)
        );
        assert!(matches!(v.transit_results[2], TransitResult::Refused(_)));
        let report = v
            .latest_emission(Event4::new(4.0, Vec3::new(10.0, 0.0, 0.0)))
            .unwrap();
        assert_eq!(report.0, 6.0);
        let fate = v.transit_results.clone();
        battle.adjudicate_history();
        assert_eq!(battle.vessels[id].transit_results, fate);
    }

    #[test]
    fn transit_transports_relative_velocity_and_subsequent_burns_covariantly() {
        let mut battle = SpacetimeBattle::new(15.0);
        let gate = ship_gate(&mut battle, 0.0, Vec3::new(0.3, 0.2, 0.0));
        let mut flight =
            PiecewiseWorldline::inertial("Trip", Event4::default(), Vec3::ZERO, 0.0, 2.0);
        flight.push_leg(Vec3::new(0.0, 0.4, 0.0), 4.0);
        let id = battle.add_vessel(
            "Courier",
            Faction::Solaris,
            VesselRole::VoidMote {
                compute_per_yr: 1.0,
            },
            flight,
        );
        battle.vessels[id]
            .booked_transits
            .push(ship_booking(gate, true, 1.0));
        battle.adjudicate_history();
        let v = &battle.vessels[id];
        assert!(
            v.exterior_event_at(2.0)
                .unwrap()
                .x
                .dist(battle.gates[gate].mouth_b.event_at(2.0).unwrap().x)
                < 1e-12
        );
        let w = Vec3::new(-0.41, 0.19, 0.23);
        let mut boosted = battle.boost_history(w);
        boosted.adjudicate_history();
        for tau in [0.5, 1.6, 2.3, 5.5] {
            let expected = v.exterior_event_at(tau).unwrap().boost(w);
            let actual = boosted.vessels[id].exterior_event_at(tau).unwrap();
            assert!(expected.x.dist(actual.x) < 1e-11 && (expected.t - actual.t).abs() < 1e-11);
        }
    }

    #[test]
    fn closure_at_booked_exit_pinches_reverse_passenger_and_preserves_earlier_exits() {
        let mut battle = SpacetimeBattle::new(15.0);
        let gate = ship_gate(&mut battle, -2.0, Vec3::ZERO);
        let g = &mut battle.gates[gate];
        g.collapse = Some(GateCollapse {
            collapse_tau: 6.0,
            event_a: g.mouth_a.event_at(6.0).unwrap(),
            event_b: g.mouth_b.event_at(4.0).unwrap(),
            radiated_mass_kg: 0.0,
            remnant_bh_mass_kg: 0.0,
            reason: CollapseReason::ImperialLatch {
                cycle_throats: vec![gate],
            },
        });
        for stamp in [3.0, 3.5, 4.1] {
            let id = battle.add_vessel(
                "Passenger",
                Faction::Solaris,
                VesselRole::VoidMote {
                    compute_per_yr: 1.0,
                },
                PiecewiseWorldline::inertial(
                    "Passenger",
                    Event4::new(0.0, Vec3::new(10.0, 0.0, 0.0)),
                    Vec3::ZERO,
                    0.0,
                    10.0,
                ),
            );
            battle.vessels[id]
                .booked_transits
                .push(ship_booking(gate, false, stamp));
        }
        battle.resolve_vessels();
        assert!(matches!(
            battle.vessels[0].transit_results[0],
            TransitResult::Completed { .. }
        ));
        assert_eq!(
            battle.vessels[1].fate,
            VesselFate::PinchedInThroat { gate_id: gate }
        );
        assert!(battle.vessels[1].exterior_event_at(4.0).is_none());
        assert!(matches!(
            battle.vessels[2].transit_results[0],
            TransitResult::Refused(_)
        ));
        assert_eq!(battle.vessels[2].fate, VesselFate::Active);
    }

    #[test]
    fn engagements_use_causal_receipt_clip_future_flight_and_preserve_boosted_fates() {
        let mut battle = SpacetimeBattle::new(20.0);
        let range = ENGAGEMENT_RANGE_LY;
        let defender = battle.add_vessel(
            "Guard",
            Faction::Solaris,
            VesselRole::Interceptor { power: 2.0 },
            PiecewiseWorldline::inertial("Guard", Event4::default(), Vec3::ZERO, 0.0, 10.0),
        );
        let incoming = |impact| {
            PiecewiseWorldline::inertial(
                "Path",
                Event4::new(0.0, Vec3::new(1.0, impact, 0.0)),
                Vec3::new(-0.5, 0.0, 0.0),
                0.0,
                10.0,
            )
        };
        let inside = battle.add_vessel(
            "Inbound",
            Faction::Vesper,
            VesselRole::StrikeFleet { power: 1.0 },
            incoming(0.8 * range),
        );
        let outside = battle.add_vessel(
            "Wide",
            Faction::Vesper,
            VesselRole::StrikeFleet { power: 1.0 },
            incoming(1.2 * range),
        );
        battle.adjudicate_history();
        let impact = battle.vessels[inside].fate_event.unwrap();
        assert!(impact.t > 2.0);
        assert!(impact.interval_sq_from(Event4::new(2.0, Vec3::ZERO)).abs() < 1e-16);
        assert_eq!(
            battle.vessels[inside].fate,
            VesselFate::DestroyedInEngagement {
                by_vessel: defender
            }
        );
        assert_eq!(battle.vessels[outside].fate, VesselFate::Active);
        let earlier = battle.observe_at(Event4::new(2.0, Vec3::ZERO));
        assert_eq!(
            earlier
                .vessel_sightings
                .iter()
                .find(|(i, _)| *i == inside)
                .unwrap()
                .1
                .fate,
            VesselFate::Active
        );
        let later = battle.observe_at(Event4::new(3.0, Vec3::ZERO));
        let hit = &later
            .vessel_sightings
            .iter()
            .find(|(i, _)| *i == inside)
            .unwrap()
            .1;
        assert_eq!(hit.latest_event, impact);
        assert_eq!(hit.fate, battle.vessels[inside].fate);
        let w = Vec3::new(0.31, -0.22, 0.1);
        let mut boosted = battle.boost_history(w);
        boosted.adjudicate_history();
        let actual = boosted.vessels[inside].fate_event.unwrap();
        assert!(actual.x.dist(impact.boost(w).x) < 1e-11);
        assert_eq!(battle.vessels[inside].fate, boosted.vessels[inside].fate);
        assert_eq!(boosted.vessels[outside].fate, VesselFate::Active);
    }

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
    fn reactive_raid_uses_the_warning_budget_and_only_visible_fleet_orders() {
        use CausalityAxiom::*;
        let turn = |w, order| {
            play_fortress(SemiclassicalVisser, w, order, FeedbackOrder::Copy, 1).unwrap()
        };
        let blind = turn(0., SolarisOrder::Hold);
        let alerted = turn(4., SolarisOrder::Hold);
        assert_eq!(blind.vesper_order, AdversaryOrder::DarkStrike);
        assert!(blind.verdict.contains("reached Home"));
        assert_eq!(alerted.vesper_order, AdversaryOrder::DarkStrike);
        assert!(alerted.verdict.contains("intercepted"));
        assert_eq!(
            turn(4., SolarisOrder::DispatchInterceptor).vesper_order,
            AdversaryOrder::Feint
        );
        let mut hidden = SpacetimeBattle::new(60.);
        hidden.add_vessel(
            "Undelivered order",
            Faction::Solaris,
            VesselRole::Interceptor { power: 500. },
            parked("Remote fleet", Vec3::new(60., 0., 0.), 14., 60.),
        );
        assert_eq!(
            AdversaryPolicy::default().choose(&hidden.observe_at(blind.vesper_event)),
            AdversaryOrder::DarkStrike
        );
        let offensive = turn(8., SolarisOrder::Hold);
        assert!(matches!(
            offensive.vesper_order,
            AdversaryOrder::TowBridge { .. }
        ));
        assert!(offensive.battle.gates[0].collapse.is_some());
        assert!(offensive.vesper_view.observed_collapses.is_empty());
        let imperial = play_fortress(
            ChronodynamicLatch,
            8.,
            SolarisOrder::Hold,
            FeedbackOrder::Flip,
            0,
        )
        .unwrap();
        assert!(imperial.battle.gates[0].collapse.is_none());
        let c = imperial.battle.gates[1].collapse.as_ref().unwrap();
        assert_eq!(c.radiated_mass_kg, 0.);
        assert_eq!(
            imperial.battle.gates[1].operating_offset(),
            imperial.entry_window.unwrap().lower
        );
    }

    #[test]
    fn closed_encounter_registers_reach_fleet_orders_and_observations() {
        use CausalityAxiom::*;
        let turn =
            |law, order, seed| play_fortress(law, 8., SolarisOrder::Hold, order, seed).unwrap();
        let refused = turn(NovikovSelfConsistent, FeedbackOrder::Flip, 3);
        assert!(
            matches!(&refused.battle.reports[0].outcome, ChronologyOutcome::Novikov{histories,selected:None} if histories.is_empty())
        );
        assert!(refused.battle.signals.is_empty());
        for (order, count) in [(FeedbackOrder::Warn, 1), (FeedbackOrder::Copy, 2)] {
            let classical = turn(NovikovSelfConsistent, order, 3);
            assert!(
                matches!(&classical.battle.reports[0].outcome,ChronologyOutcome::Novikov{histories,..} if histories.len()==count)
            );
            assert!(classical
                .battle
                .signals
                .iter()
                .all(|r| r.received == r.issued));
        }
        let mut seen = [false; 2];
        for seed in 0..12 {
            let quantum = turn(DeutschQuantumFixedPoint, FeedbackOrder::Flip, seed);
            let ChronologyOutcome::Deutsch {
                probabilities,
                record,
                ..
            } = &quantum.battle.reports[0].outcome
            else {
                panic!("missing fixed point")
            };
            seen[*record] = true;
            assert_eq!(probabilities, &[0.5, 0.5]);
            let records = &quantum.battle.signals;
            assert_eq!(records.len(), 2);
            assert!(quantum.vesper_view.signals.is_empty());
            assert_ne!(records[0].received, records[0].issued);
            assert_eq!(records[1].received, records[0].issued);
            assert_eq!(records[1].issued, records[1].received);
            assert_eq!(
                quantum
                    .battle
                    .vessels
                    .iter()
                    .any(|v| matches!(v.role, VesselRole::StrikeFleet { .. })),
                records[0].issued
            );
            assert_eq!(
                quantum
                    .battle
                    .vessels
                    .iter()
                    .any(|v| matches!(v.role, VesselRole::Interceptor { .. })),
                records[1].issued
            );
        }
        assert_eq!(seen, [true, true]);
    }

    #[test]
    fn roman_demolition_material_response_is_boost_invariant() {
        let small = scenario_offensive_roman_demolition(20.);
        assert!(small.gates[0].collapse.is_some() && small.gates[1].collapse.is_none());
        let large = scenario_offensive_roman_demolition(200.);
        assert!(large.gates[1].collapse.is_some() && large.gates[0].collapse.is_none());
        let mut replay = large.boost_history(Vec3::new(0.55, -0.25, 0.1));
        replay.adjudicate_history();
        let tau = |b: &SpacetimeBattle| b.gates[1].collapse.as_ref().unwrap().collapse_tau;
        assert!((tau(&replay) - tau(&large)).abs() < 1e-7);
    }

    #[test]
    fn traversable_yard_chains_within_1368_au_while_comm_gauges_do_not_chain() {
        let yard = scenario_yard_cascade_vs_comm_shell(false);
        // Trigger (0) closes at its first support crossover; 500 AU (1) and 900 AU (2) collapse on the primary shell
        // (< 1,367.94 AU); and 2,000 AU (3) collapses on the second-hop shell from 900 AU
        // (2,000 - 900 = 1,100 AU < 1,367.94 AU)!
        assert!(yard.gates[0].collapse.is_some());
        assert!(yard.gates[1].collapse.is_some());
        assert!(yard.gates[2].collapse.is_some());
        assert!(yard.gates[3].collapse.is_some());
        assert!(matches!(
            yard.vessels[0].transit_results[0],
            TransitResult::Completed { .. }
        ));
        assert_eq!(yard.vessels[0].exterior_event_at(1.0).unwrap().x.0[0], 15.0);
        assert_eq!(
            yard.vessels[1].fate,
            VesselFate::PinchedInThroat { gate_id: 1 }
        );

        // Verify exact Lorentz boost invariance of the multi-hop radiation cascade across all 4 gates!
        let w = Vec3::new(-0.55, 0.35, -0.20);
        let mut yard_boosted = yard.boost_history(w);
        yard_boosted.adjudicate_history();
        assert_eq!(yard_boosted.vessels[1].fate, yard.vessels[1].fate);
        for gid in 0..4 {
            let t_orig = yard.gates[gid].collapse.as_ref().unwrap().collapse_tau;
            let t_boost = yard_boosted.gates[gid]
                .collapse
                .as_ref()
                .unwrap()
                .collapse_tau;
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

struct CycleEncounter {
    commission: usize,
    commission_tau: f64,
    sweep_remaining: f64,
    report: ChronologyReport,
}

/// Ignoring operating windows gives the least travel time for an oriented
/// crossing followed by a light flight to the next entry. Waiting can only
/// increase it. Construct this table only when every mouth shares one frame.
struct StationaryCycleCosts {
    edge: Vec<Vec<f64>>,
    max_margin: f64,
}

impl StationaryCycleCosts {
    fn new(battle: &SpacetimeBattle, net: &WorldlineNetwork) -> Option<Self> {
        let rest = net.mouths.first()?.segments.first()?.ray.vel;
        let ports: Vec<_> = net
            .mouths
            .iter()
            .map(|m| {
                if m.segments.iter().any(|s| s.ray.vel != rest) {
                    return None;
                }
                let first = m.segments.first()?;
                let event = first.ray.p0.boost(rest);
                Some(Event4::new(event.t - first.tau_start, event.x))
            })
            .collect::<Option<_>>()?;

        let mut min_leg = f64::INFINITY;
        let mut largest_term = 0.0_f64;
        let mut edge = Vec::with_capacity(net.throats.len());
        for t in &net.throats {
            let jump = ports[t.dst].t - ports[t.src].t + t.clock_offset;
            let mut row = Vec::with_capacity(net.throats.len());
            for next in &net.throats {
                let leg = ports[t.dst].x.dist(ports[next.src].x);
                let step = jump + leg;
                if !step.is_finite() {
                    return None;
                }
                if leg > 0.0 {
                    min_leg = min_leg.min(leg);
                }
                largest_term = largest_term.max(jump.abs()).max(leg);
                row.push(step);
            }
            edge.push(row);
        }

        // Defocusing implies B >= L so sqrt(Delta) <= 1. For the game's
        // unit response projection the largest possible boundary length is
        // max(N*l_P, sqrt(R_max*l_P)). W_* = s²/(L+T) <= s²/L_min.
        // Zero-leg words have unspecified optics and require W <= 0.
        let n = battle.gates.len() as f64;
        let optical_allowance = if battle.axiom == CausalityAxiom::SemiclassicalVisser {
            let lp = crate::chronodynamics::PLANCK_LENGTH_M.ln();
            let max_radius = battle
                .gates
                .iter()
                .map(|g| g.class.throat_radius_m())
                .fold(0.0_f64, f64::max);
            let log_boundary = (n.ln() + lp).max(0.5 * (max_radius.ln() + lp));
            (2.0 * (log_boundary - LY_METERS.ln()) - min_leg.ln()).exp()
        } else {
            0.0
        };
        // The referee sums legs and jumps separately. Leave a forward-error
        // allowance for both associations of at most 2N floating-point terms.
        let roundoff = 32.0 * f64::EPSILON * n * n * largest_term.max(f64::MIN_POSITIVE);
        Some(Self {
            edge,
            max_margin: optical_allowance + roundoff,
        })
    }

    /// Row k allows at most k intermediate gates before returning to first.
    /// A completion may revisit gates already in the prefix, giving a lower
    /// bound even in a network with a negative cycle. The finite hop budget
    /// avoids treating an arbitrarily repeated negative lap as a shortcut.
    fn cheapest_returns(&self, first: usize) -> Vec<Vec<f64>> {
        let gates = self.edge.len() / 2;
        let next_min = 2 * (first / 2 + 1);
        let mut costs = vec![self.edge.iter().map(|row| row[first]).collect::<Vec<_>>()];
        for _ in first / 2 + 1..gates {
            let prev = costs.last().unwrap();
            let mut row = prev.clone();
            for (last, cost) in row.iter_mut().enumerate() {
                for next in next_min..self.edge.len() {
                    if last / 2 != next / 2 {
                        *cost = cost.min(self.edge[last][next] + prev[next]);
                    }
                }
            }
            costs.push(row);
        }
        costs
    }
}

/// Visit every potentially critical primitive word, rotated to its smallest
/// gate. Only the current branch and its suffix bounds occupy search memory.
fn primitive_words(
    battle: &SpacetimeBattle,
    net: &WorldlineNetwork,
    visit: &mut impl FnMut(&[usize]),
) {
    fn extend(
        word: &mut Vec<usize>,
        used: &mut [bool],
        prefix: f64,
        bound: Option<(&StationaryCycleCosts, &[Vec<f64>])>,
        visit: &mut impl FnMut(&[usize]),
    ) {
        let first = word[0];
        let last = *word.last().unwrap();
        if let Some((weights, suffix)) = bound {
            let remaining = used.len() - first / 2 - word.len();
            if prefix + suffix[remaining][last] > weights.max_margin {
                return;
            }
            if prefix + weights.edge[last][first] <= weights.max_margin {
                visit(word);
            }
        } else {
            visit(word);
        }
        for gate in first / 2 + 1..used.len() {
            if used[gate] {
                continue;
            }
            used[gate] = true;
            for next in [2 * gate, 2 * gate + 1] {
                let cost = bound.map_or(0.0, |(w, _)| prefix + w.edge[last][next]);
                word.push(next);
                extend(word, used, cost, bound, visit);
                word.pop();
            }
            used[gate] = false;
        }
    }
    let weights = StationaryCycleCosts::new(battle, net);
    if weights.is_none() && battle.gates.len() > 5 {
        let lo = net
            .mouths
            .iter()
            .map(PiecewiseWorldline::tau_min)
            .fold(f64::INFINITY, f64::min);
        let hi = net
            .mouths
            .iter()
            .map(PiecewiseWorldline::tau_max)
            .fold(f64::NEG_INFINITY, f64::max)
            .min(battle.planning_tau_horizon);
        if lo <= hi {
            for row in net.scan_all_simple_cycles(lo, hi, battle.gates.len(), 1e-8) {
                if row.first_horizon_tau.is_some() {
                    visit(&row.cycle);
                }
            }
        }
        return;
    }
    let mut used = vec![false; battle.gates.len()];
    for first in 0..net.throats.len() {
        let returns = weights.as_ref().map(|w| w.cheapest_returns(first));
        let bound = weights.as_ref().zip(returns.as_deref());
        used[first / 2] = true;
        extend(&mut vec![first], &mut used, 0.0, bound, visit);
        used[first / 2] = false;
    }
}

#[cfg(test)]
#[test]
fn pruning_preserves_positive_return_at_the_material_threshold() {
    // One drift has unit Hadamard amplitude. W=10^-22 m is positive,
    // but smaller than W_* ≈ l_P R / (2L) for this radial stress model.
    let length = 1e-12 / LY_METERS;
    let w = 1e-22 / LY_METERS;
    let mut battle = SpacetimeBattle::new(1.0);
    battle.add_gate(
        "Radial shell",
        Faction::Neutral,
        GateClass::CommGauge {
            throat_radius_m: 100.0,
        },
        1.0,
        w - length,
        parked("A", Vec3::ZERO, 0.0, 1.0),
        parked("B", Vec3::new(length, 0.0, 0.0), 0.0, 1.0),
    );
    battle.axiom = CausalityAxiom::ChronodynamicLatch;
    battle.adjudicate_history();
    assert!(battle.reports.is_empty());
    battle.axiom = CausalityAxiom::SemiclassicalVisser;
    battle.adjudicate_history();
    assert!(matches!(
        &battle.reports[..],
        [ChronologyReport { outcome: ChronologyOutcome::Disrupted { gates }, .. }] if gates == &[0]
    ));
}

/// A bijective integer mixer gives reproducible Born draws for the exterior
/// record. Replaying an encounter uses the same draw across observers.
fn record_draw(seed: u32) -> f64 {
    let mut x = seed ^ 0x9e37_79b9;
    x = (x ^ (x >> 16)).wrapping_mul(0x7feb_352d);
    x = (x ^ (x >> 15)).wrapping_mul(0x846c_a68b);
    ((x ^ (x >> 16)) as f64 + 0.5) / 4294967296.0
}

impl SpacetimeBattle {
    fn worldline_network(&self) -> WorldlineNetwork {
        let mut net = WorldlineNetwork::new();
        for g in &self.gates {
            let a = net.add_mouth(g.mouth_a.clone());
            let b = net.add_mouth(g.mouth_b.clone());
            net.add_bidirectional_wormhole(a, b, g.proper_offset_a_to_b, 0.0);
        }
        net
    }

    fn tactical_outcome(&self) -> ChronologyOutcome {
        let returns = self.feedback.encounter().returns;
        let draw = record_draw(self.seed);
        if self.axiom == CausalityAxiom::NovikovSelfConsistent {
            let histories = solve_novikov(&returns, self.committed_report).unwrap_or_default();
            let selected = histories
                .get((draw * histories.len() as f64) as usize)
                .copied();
            ChronologyOutcome::Novikov {
                histories,
                selected,
            }
        } else {
            let state =
                solve_deutsch_recorded(&returns).expect("finite recorded one-qubit channel");
            let probabilities = state.probabilities();
            let record = usize::from(draw >= probabilities[0]);
            ChronologyOutcome::Deutsch {
                probabilities,
                entropy_nats: state.entropy_nats,
                record,
            }
        }
    }

    fn cycle_encounter(&self, net: &WorldlineNetwork, word: &[usize]) -> Option<CycleEncounter> {
        if word.is_empty() || word.iter().any(|t| *t >= net.throats.len()) {
            return None;
        }
        let commission = self
            .commissioned_gate
            .filter(|g| word.iter().any(|t| t / 2 == *g))
            .unwrap_or_else(|| word.iter().max().unwrap() / 2);
        let i = word.iter().position(|t| t / 2 == commission)?;
        let mut cycle = word.to_vec();
        cycle.rotate_left(i);
        let stationary = self.rest_cycle(net, &cycle);
        let target_offset = self.gates[commission].proper_offset_a_to_b;
        let mut crossing_offset = target_offset;
        let mut sweep_remaining = 0.;
        let (ages, optics, critical_margin) = if let Some(rest) = stationary {
            let (legs, mut jumps, origins) = rest;
            let length: f64 = legs.iter().sum();
            // Sum the rest of the circuit before adding the offered phase.
            // This also recovers a zero phase boundary exactly on a balanced
            // corridor, independently of the amount by which the offer overshot.
            let orientation = if cycle[0] % 2 == 0 { 1. } else { -1. };
            let old_return = legs.iter().chain(jumps[1..].iter()).copied().sum::<f64>()
                + (jumps[0] - orientation * target_offset);
            let w = old_return + orientation * target_offset;
            let radii: Vec<_> = cycle
                .iter()
                .map(|t| self.gates[t / 2].class.throat_radius_m())
                .collect();
            let legs_m: Vec<_> = legs.iter().map(|l| l * LY_METERS).collect();
            let optics = analyze_radial_cycle(&radii, &legs_m, &vec![1.; cycle.len()]).ok();
            let boundary = optics.as_ref().map(|c| {
                c.throats
                    .iter()
                    .map(|t| t.log_s_star_m)
                    .fold(c.reliability_m.ln(), f64::max)
            });
            // For an approaching parked orbit s²=(L+T)W. Compare in logs on
            // the safe side; the physical threshold often rounds to the same
            // coordinate year as W=0. Retain the positive margin separately.
            let total_m = length * LY_METERS;
            let critical = boundary.filter(|_| length > 0.).map(|s| {
                let r = (s - total_m.ln()).exp().min(1.);
                2. * s - total_m.ln() - ((1. - r) * (1. + r)).sqrt().ln_1p()
            });
            if w > 0.
                && !(self.axiom == CausalityAxiom::SemiclassicalVisser
                    && critical.is_some_and(|m| (w * LY_METERS).ln() <= m))
            {
                return None;
            }
            // Sweep the new phase from inside its admission interval. The
            // first boundary has the greatest remaining distance to the offer.
            // Record W* independently when z* rounds to its null value.
            let boundary_w = match self.axiom {
                CausalityAxiom::SemiclassicalVisser => {
                    Some(critical.map_or(0., |m| m.exp() / LY_METERS))
                }
                CausalityAxiom::ChronodynamicLatch => Some(0.),
                _ => None,
            };
            if let Some(stop) = boundary_w {
                sweep_remaining = (stop - w).max(0.);
                crossing_offset = orientation * (stop - old_return);
                jumps[0] = (jumps[0] - orientation * target_offset) + orientation * crossing_offset;
            }
            let directed_offset = |t: usize| {
                if t / 2 != commission {
                    net.throats[t].clock_offset
                } else if t % 2 == 0 {
                    crossing_offset
                } else {
                    -crossing_offset
                }
            };
            // Signed travel times in one common rest frame. Find the earliest
            // feasible schedule subject to the finite lifetime of BOTH ports.
            let floors: Vec<_> = cycle
                .iter()
                .enumerate()
                .map(|(i, &t)| {
                    let e = &net.throats[t];
                    net.mouths[e.src]
                        .tau_min()
                        .max(net.mouths[e.dst].tau_min() - directed_offset(t))
                        + origins[i]
                })
                .collect();
            let mut times = floors;
            for _ in 0..cycle.len() {
                for j in 0..cycle.len() {
                    let next = (j + 1) % cycle.len();
                    let end_gap = if next == 0 {
                        boundary_w.unwrap_or(w).max(0.)
                    } else {
                        0.
                    };
                    times[next] = times[next].max(times[j] + jumps[j] + legs[j] - end_gap);
                }
            }
            let mut ages = Vec::new();
            for (j, &t) in cycle.iter().enumerate() {
                let e = &net.throats[t];
                let tau = (times[j] - origins[j])
                    .max(net.mouths[e.src].tau_min())
                    .max(net.mouths[e.dst].tau_min() - directed_offset(t));
                let tau_a = if t % 2 == 0 {
                    tau
                } else {
                    tau + directed_offset(t)
                };
                if tau > net.mouths[e.src].tau_max()
                    || tau + directed_offset(t) > net.mouths[e.dst].tau_max()
                    || tau_a > self.planning_tau_horizon
                {
                    return None;
                }
                ages.push(tau_a);
            }
            (ages, optics, critical)
        } else {
            // Timing alone suffices for a latch or a feedback register. Moving
            // mouths need optical affine lengths and matching tetrads for stress.
            let first = &net.throats[cycle[0]];
            let lo = net.mouths[first.src]
                .tau_min()
                .max(net.mouths[first.dst].tau_min() - first.clock_offset);
            let hi = net.mouths[first.src]
                .tau_max()
                .min(self.planning_tau_horizon);
            if hi < lo {
                return None;
            }
            let tau0 = net.scan_cycle(&cycle, lo, hi, 1e-8).first_horizon_tau?;
            let entries = net.cycle_entry_times(&cycle, tau0)?;
            let mut ages = Vec::with_capacity(cycle.len());
            for (&t, &tau) in cycle.iter().zip(&entries) {
                let e = &net.throats[t];
                let tau_a = if t % 2 == 0 {
                    tau
                } else {
                    tau + e.clock_offset
                };
                if tau > net.mouths[e.src].tau_max()
                    || e.transfer(tau) > net.mouths[e.dst].tau_max()
                    || tau_a > self.planning_tau_horizon
                {
                    return None;
                }
                ages.push(tau_a);
            }
            (ages, None, None)
        };
        let outcome = match self.axiom {
            CausalityAxiom::SemiclassicalVisser => match &optics {
                None => ChronologyOutcome::OpticalGeometryUnspecified,
                Some(c) => {
                    let gates = c
                        .first_disruptions()
                        .iter()
                        .map(|&i| cycle[i] / 2)
                        .collect::<Vec<_>>();
                    if gates.is_empty() {
                        ChronologyOutcome::PlanckReliabilityHorizonUnresolved
                    } else {
                        ChronologyOutcome::Disrupted { gates }
                    }
                }
            },
            CausalityAxiom::ChronodynamicLatch => ChronologyOutcome::Latched { gate: commission },
            _ => self.tactical_outcome(),
        };
        Some(CycleEncounter {
            commission,
            commission_tau: ages[0],
            sweep_remaining,
            report: ChronologyReport {
                cycle,
                optics,
                mouth_a_times: ages,
                crossing_offset,
                log_critical_margin_m: critical_margin,
                outcome,
            },
        })
    }

    /// Simultaneous separations of parked ports in their common rest frame.
    /// The origin is t'(tau=0) of each entry mouth, including forged clock phases.
    fn rest_cycle(
        &self,
        net: &WorldlineNetwork,
        cycle: &[usize],
    ) -> Option<(Vec<f64>, Vec<f64>, Vec<f64>)> {
        let rest = net.mouths[net.throats[cycle[0]].src].segments[0].ray.vel;
        let port = |i: usize| -> Option<Event4> {
            let wl = &net.mouths[i];
            if wl.segments.iter().any(|s| s.ray.vel.dist(rest) > 1e-12) {
                return None;
            }
            let s = &wl.segments[0];
            let ev = s.ray.p0.boost(rest);
            Some(Event4::new(ev.t - s.tau_start, ev.x))
        };
        let mut legs = Vec::new();
        let mut jumps = Vec::new();
        let mut origins = Vec::new();
        for (i, &t) in cycle.iter().enumerate() {
            let e = &net.throats[t];
            let from = port(e.src)?;
            let to = port(e.dst)?;
            let next = port(net.throats[cycle[(i + 1) % cycle.len()]].src)?;
            legs.push(to.x.dist(next.x));
            jumps.push(to.t - from.t + e.clock_offset);
            origins.push(from.t);
        }
        Some((legs, jumps, origins))
    }

    fn stationary_receive_windows(&self) -> Vec<Vec<(usize, f64, f64)>> {
        if self.reports.is_empty() {
            return Vec::new();
        }
        let net = self.worldline_network();
        self.reports
            .iter()
            .filter_map(|report| {
                if !matches!(
                    report.outcome,
                    ChronologyOutcome::Novikov {
                        selected: Some(_),
                        ..
                    } | ChronologyOutcome::Deutsch { .. }
                ) {
                    return None;
                }
                let word = &report.cycle;
                let (legs, jumps, origins) = self.rest_cycle(&net, word)?;
                let costs: Vec<_> = legs.iter().zip(&jumps).map(|(l, z)| l + z).collect();
                let slack: f64 = costs.iter().sum();
                let roundoff = 32. * f64::EPSILON * costs.iter().map(|c| c.abs()).sum::<f64>();
                if slack >= -roundoff {
                    return None;
                }
                let mut upper: Vec<_> = word
                    .iter()
                    .enumerate()
                    .map(|(j, &t)| {
                        let e = &net.throats[t];
                        let end = net.mouths[e.src]
                            .tau_max()
                            .min(self.planning_tau_horizon)
                            .min(
                                net.mouths[e.dst].tau_max().min(self.planning_tau_horizon)
                                    - e.clock_offset,
                            );
                        end + origins[j]
                    })
                    .collect();
                for _ in 0..word.len() {
                    for j in (0..word.len()).rev() {
                        upper[j] = upper[j].min(upper[(j + 1) % word.len()] - costs[j]);
                    }
                }
                Some(
                    word.iter()
                        .enumerate()
                        .map(|(j, &t)| {
                            let e = &net.throats[t];
                            let earliest = if t % 2 == 0 {
                                report.mouth_a_times[j]
                            } else {
                                report.mouth_a_times[j] - e.clock_offset
                            };
                            (e.src, earliest, upper[j] - origins[j])
                        })
                        .collect(),
                )
            })
            .collect()
    }

    fn close_gate(&mut self, gid: usize, tau_a: f64, reason: CollapseReason, fraction: f64) {
        let g = &mut self.gates[gid];
        let tau_b = tau_a + g.operating_offset();
        let (Some(a), Some(b)) = (g.mouth_a.event_at(tau_a), g.mouth_b.event_at(tau_b)) else {
            return;
        };
        g.collapse = Some(GateCollapse {
            collapse_tau: tau_a,
            event_a: a,
            event_b: b,
            radiated_mass_kg: fraction * g.mass_kg,
            remnant_bh_mass_kg: if fraction > 0. {
                (1. - fraction) * g.mass_kg
            } else {
                0.
            },
            reason,
        });
    }

    fn propagate_discharges(&mut self) {
        // Resolve shell intersections in the scenario yard frame; proper ages
        // on different mouth clocks need not even have the same origin.
        let Some(origin) = self.gates.first().map(|g| g.mouth_a.segments[0].ray) else {
            return;
        };
        loop {
            let mut earliest: Option<(f64, usize, f64, CollapseReason)> = None;
            for src in &self.gates {
                let Some(c) = &src.collapse else { continue };
                if c.radiated_mass_kg <= 0. {
                    continue;
                }
                let sources = [
                    (&src.mouth_a, c.collapse_tau, c.event_a),
                    (
                        &src.mouth_b,
                        c.collapse_tau + src.operating_offset(),
                        c.event_b,
                    ),
                ];
                for (emitter, tau, det) in sources {
                    let Some((gamma, v)) = emitter.velocity_at(tau) else {
                        continue;
                    };
                    for dst in self.gates.iter().filter(|g| g.collapse.is_none()) {
                        for (mouth, offset) in
                            [(&dst.mouth_a, 0.), (&dst.mouth_b, dst.operating_offset())]
                        {
                            let Some(hit) = mouth.earliest_causal_arrival(det) else {
                                continue;
                            };
                            let a = hit - offset;
                            if a > self.planning_tau_horizon
                                || dst.mouth_a.event_at(a).is_none()
                                || dst.mouth_b.event_at(a + dst.operating_offset()).is_none()
                            {
                                continue;
                            }
                            let p = mouth.event_at(hit).unwrap();
                            let ray = p.sub(det);
                            let radius = gamma * (ray.t - v.dot(ray.x));
                            // earliest_causal_arrival can return the birth event
                            // strictly inside an old shell, after the pulse passed.
                            if (ray.t - ray.x.norm()).abs() > 1e-8 * (1. + ray.t.abs()) {
                                continue;
                            }
                            let (gd, vd) = mouth.velocity_at(hit).unwrap();
                            let doppler = if radius > 0. {
                                gd * (ray.t - vd.dot(ray.x)) / radius
                            } else {
                                1.
                            };
                            let kill = 0.5
                                * dst.class.flatness_radius_ly()
                                * (doppler * c.radiated_mass_kg
                                    / (dst.class.stability_sigma() * dst.mass_kg))
                                    .sqrt();
                            if radius > kill {
                                continue;
                            }
                            let stamp = p.sub(origin.p0).boost(origin.vel).t;
                            if earliest.as_ref().is_none_or(|e| stamp < e.0) {
                                earliest = Some((
                                    stamp,
                                    dst.id,
                                    a,
                                    CollapseReason::RadiationCascade {
                                        source_gate_id: src.id,
                                        detonation_event: det,
                                        separation_ly: radius,
                                        kill_radius_ly: kill,
                                    },
                                ));
                            }
                        }
                    }
                }
            }
            match earliest {
                None => break,
                Some((_, g, a, reason)) => self.close_gate(g, a, reason, self.discharge_fraction),
            }
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolarisOrder {
    Hold,
    DispatchInterceptor,
}

#[derive(Clone, Debug)]
pub struct FortressTurn {
    pub battle: SpacetimeBattle,
    pub vesper_order: AdversaryOrder,
    pub vesper_view: EpistemicView,
    pub vesper_event: Event4,
    pub hq_event: Event4,
    pub entry_window: Option<EntryWindow>,
    pub bridge_offset: Option<f64>,
    pub verdict: String,
}

fn parked(label: &str, pos: Vec3, start: f64, end: f64) -> PiecewiseWorldline {
    PiecewiseWorldline::inertial(label, Event4::new(0., pos), Vec3::ZERO, start, end)
}

fn flight(label: &str, from: Event4, target: Vec3, speed: f64) -> PiecewiseWorldline {
    let chord = target.sub(from.x);
    let distance = chord.norm();
    let velocity = chord.scale(speed / distance);
    let duration = distance / speed * (1. - speed * speed).sqrt();
    let mut line = PiecewiseWorldline::inertial(label, from, velocity, 0., duration);
    line.push_leg(Vec3::ZERO, 60.);
    line
}

/// Players submit a service promise and contingent orders for one finite
/// encounter. Vesper's shipyard receives a single causal observation at q.
/// Subsequent turns are fresh concessions, so a refused order cannot mutate
/// an earlier committed play. Years and light-years are in the shipyard frame.
pub fn play_fortress(
    axiom: CausalityAxiom,
    warning_yr: f64,
    order: SolarisOrder,
    feedback: FeedbackOrder,
    seed: u32,
) -> Result<FortressTurn, &'static str> {
    if !(0.0..=9.9).contains(&warning_yr) {
        return Err("warning lead must be between 0 and 9.9 years");
    }
    let home = Vec3::ZERO;
    let picket = Vec3::new(10., 0., 0.);
    let stage = Vec3::new(10., 1., 0.);
    let q = Event4::new(16., stage);
    let mut battle = SpacetimeBattle::new(90.);
    battle.axiom = axiom;
    battle.feedback = feedback;
    battle.seed = seed;
    let picket_id = battle.add_gate(
        "Solaris warning picket",
        Faction::Solaris,
        GateClass::CommGauge {
            throat_radius_m: 100.,
        },
        1.0e17,
        warning_yr,
        parked("Home", home, 0., 100.),
        parked("Picket", picket, 0., 100.),
    );
    if order == SolarisOrder::DispatchInterceptor {
        let line = flight("Standing patrol", Event4::new(1., home), picket, 0.8);
        battle.add_vessel(
            "Solaris standing patrol",
            Faction::Solaris,
            VesselRole::Interceptor { power: 130. },
            line,
        );
    }
    battle.adjudicate_history();
    let vesper_view = battle.observe_at(q);
    let vesper_order = AdversaryPolicy::default().choose(&vesper_view);
    let mut entry_window = None;
    let mut bridge_offset = None;
    let mut raid_origin = None;
    let mut diversion_receipt = None;
    let mut verdict = String::new();
    match vesper_order {
        AdversaryOrder::DarkStrike => {
            raid_origin = Some(q);
        }
        AdversaryOrder::Feint => {
            let feint = battle.add_vessel(
                "Vesper feint",
                Faction::Vesper,
                VesselRole::StrikeFleet { power: 40. },
                flight("Feint", q, Vec3::new(12., 4., 0.), 0.68),
            );
            let sighting_event = Event4::new(q.t + q.x.dist(picket) + 1e-7, picket);
            let patrol_view = battle.observe_at(sighting_event);
            if let Some((_, contact)) = patrol_view
                .vessel_sightings
                .iter()
                .find(|(id, _)| *id == feint)
            {
                // Two years of observed track projected from the received bearing.
                let aim = contact.latest_event.x.add(contact.velocity.scale(2.));
                let chase = flight("Patrol diversion", sighting_event, aim, 0.8);
                let plan = &mut battle.vessels[0].worldline;
                let moored = plan.segments.last_mut().unwrap();
                moored.tau_end = moored.tau_start + (sighting_event.t - moored.ray.p0.t);
                for leg in chase.segments {
                    plan.push_leg(leg.ray.vel, leg.tau_end - leg.tau_start);
                }
            }
            verdict.push_str("Vesper drew the standing patrol onto the outer approach. Home retained its picket.");
        }
        AdversaryOrder::TowBridge {
            a,
            b,
            offset_a_to_b,
        } => {
            let net = observed_network(vesper_view.observed_gates.iter());
            entry_window = Some(compute_entry_window(&net, a, b, 0., 0.)?);
            bridge_offset = Some(offset_a_to_b);
            // Both tenders leave the decision event. Wait for delivery and
            // exchanged light receipts before opening the prepared pair.
            let mut ready = q.t;
            for (label, port) in [("Vesper tow A", a), ("Vesper tow B", b)] {
                let tow = flight(label, q, port, 0.70);
                let arrival = tow.segments[1].ray.p0.t;
                ready = ready.max(arrival + a.dist(b));
                battle.add_vessel(label, Faction::Vesper, VesselRole::Linelayer, tow);
            }
            let id = battle.add_gate(
                "Vesper siege bridge",
                Faction::Vesper,
                GateClass::CommGauge {
                    throat_radius_m: 20.,
                },
                1.0e17,
                offset_a_to_b,
                parked("Bridge A", a, ready, 100.),
                parked("Bridge B", b, ready, 100.),
            );
            battle.commissioned_gate = Some(id);
            battle.adjudicate_history();
            let report = battle
                .reports
                .iter()
                .find(|r| r.cycle.iter().any(|t| t / 2 == id))
                .ok_or("the commissioned bridge did not close its predicted itinerary")?;
            // A controller and launch token occupy the visited bridge slot.
            // Only events on this solved circuit feed the returned register.
            let k = report.cycle.iter().position(|t| t / 2 == id).unwrap();
            let control = battle.gates[id]
                .mouth_a
                .event_at(report.mouth_a_times[k])
                .unwrap();
            match &report.outcome {
                ChronologyOutcome::Novikov { selected: None, .. } => {
                    verdict.push_str(
                        "Order refused. No deterministic launch report extends this encounter.",
                    );
                }
                ChronologyOutcome::Novikov {
                    selected: Some(x), ..
                }
                | ChronologyOutcome::Deutsch { record: x, .. } => {
                    let slots = feedback.encounter().transcript(*x).unwrap();
                    let home_slot = report
                        .cycle
                        .iter()
                        .position(|t| t / 2 == picket_id)
                        .unwrap();
                    let home_event = battle.gates[picket_id]
                        .mouth_a
                        .event_at(report.mouth_a_times[home_slot])
                        .unwrap();
                    battle.signals.extend([
                        LocalSignal {
                            event: control,
                            action: SignalAction::LaunchRaider,
                            received: *x != 0,
                            issued: slots[1],
                        },
                        LocalSignal {
                            event: home_event,
                            action: SignalAction::DivertInterceptor,
                            received: slots[2],
                            issued: slots[3],
                        },
                    ]);
                    if battle
                        .observe_at(home_event)
                        .signals
                        .iter()
                        .any(|s| s.action == SignalAction::DivertInterceptor && s.issued)
                    {
                        diversion_receipt = Some(home_event.t);
                    }
                    if battle
                        .observe_at(control)
                        .signals
                        .iter()
                        .any(|s| s.action == SignalAction::LaunchRaider && s.issued)
                    {
                        raid_origin = Some(control);
                    } else {
                        verdict.push_str(
                            "The received picket record kept the contingent raider in reserve.",
                        );
                    }
                }
                ChronologyOutcome::Disrupted { gates } if gates.contains(&picket_id) => {
                    // The forward contingent raid requires a local damage
                    // report. The tender listens one corridor light time.
                    let listen = Event4::new(control.t + a.dist(home) + b.dist(picket), control.x);
                    if battle
                        .observe_at(listen)
                        .observed_collapses
                        .iter()
                        .any(|(g, _)| *g == picket_id)
                    {
                        raid_origin = Some(listen);
                    }
                    verdict.push_str("The siege bridge disrupted the Solaris picket. ");
                }
                ChronologyOutcome::Latched { .. } => {
                    verdict.push_str(
                        "The Exchange latched the entrant. Solaris kept its warning service.",
                    );
                }
                _ => verdict.push_str("The bridge operation stopped at the chronology boundary."),
            }
        }
    }
    if let Some(launch) = raid_origin {
        let strike = battle.add_vessel(
            "Vesper dark strike",
            Faction::Vesper,
            VesselRole::StrikeFleet { power: 100. },
            flight("Dark strike", launch, home, 0.75),
        );
        // HQ mobilizes its reserve only on receipt of a launch sighting.
        // Candidate direct and picket receipts are independently checked
        // through the adjudicated past projection, including gate closures.
        let mut receipts = [
            launch.t + launch.x.dist(home),
            launch.t + launch.x.dist(picket) - warning_yr,
        ];
        receipts.sort_by(f64::total_cmp);
        let receipt = receipts.into_iter().find(|&t| {
            battle
                .observe_at(Event4::new(t + 1e-8, home))
                .vessel_sightings
                .iter()
                .any(|(id, _)| *id == strike)
        });
        if order == SolarisOrder::Hold {
            if let Some(t) = diversion_receipt.or(receipt) {
                // A reserve needs fifteen home years to refit and depart.
                battle.add_vessel(
                    "Solaris reserve",
                    Faction::Solaris,
                    VesselRole::Interceptor { power: 130. },
                    flight("Reserve sortie", Event4::new(t + 15., home), launch.x, 0.8),
                );
            }
        }
        battle.adjudicate_history();
        let ship = &battle.vessels[strike];
        let arrival = launch.t + launch.x.dist(home) / 0.75;
        if ship.fate_event.is_some_and(|p| p.t < arrival) {
            verdict.push_str("Solaris intercepted the raider before it reached Home.");
        } else {
            verdict.push_str("The raider reached Home before an interception.");
        }
    } else {
        battle.adjudicate_history();
    }
    let hq_event = Event4::new(50., home);
    Ok(FortressTurn {
        battle,
        vesper_order,
        vesper_view,
        vesper_event: q,
        hq_event,
        entry_window,
        bridge_offset,
        verdict,
    })
}
