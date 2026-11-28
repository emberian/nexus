//! Offline browser interface to the Rust referee. All input is passed by value.
//! `nexus_turn` returns UTF-8 JSON in engine-owned memory valid until the next
//! call on the same thread. Copy `nexus_result_len()` bytes before another turn.
//! The returned diagram is an after-action replay. Each policy is evaluated in
//! the game engine before this transcript is made available.

use std::cell::RefCell;
use std::f64::consts::{LN_10, TAU};
use std::fmt::Write;

use crate::chronodynamics::CausalityAxiom;
use crate::game::{
    play_fortress, CollapseReason, Faction, FeedbackOrder, GateClass, ObservationChannel,
    SolarisOrder, SpacetimeBattle,
};
use crate::griefing::{compute_entry_window, EntryWindow};
use crate::spacetime::{Event4, Vec3};
use crate::static_net::StaticNetwork;
use crate::worldline_net::{PiecewiseWorldline, WorldlineSegment};

thread_local! { static RESPONSE: RefCell<String> = const { RefCell::new(String::new()) }; }

/// Scenarios: fortress (0), two-gate orientations AB/AB through BA/BA (1..=4),
/// three-gate Roman ring (5), radiating yard (6), interstellar ten-gate ring (7).
/// Axioms: Visser, latch, Novikov, Deutsch. Defenses: hold, dispatch.
/// Feedback: invert, copy, always warn. The seed selects a consistent record.
#[no_mangle]
pub extern "C" fn nexus_turn(
    scenario: u32,
    axiom: u32,
    warning: f64,
    defense: u32,
    feedback: u32,
    seed: u32,
) -> *const u8 {
    let json = turn_json(scenario, axiom, warning, defense, feedback, seed)
        .unwrap_or_else(|message| object([("error", quote(message))]));
    RESPONSE.with(|response| {
        response.replace(json);
        response.borrow().as_ptr()
    })
}

#[no_mangle]
pub extern "C" fn nexus_result_len() -> usize {
    RESPONSE.with(|response| response.borrow().len())
}

// Cargo's dependency-free core also runs as a standalone wasm32 module. Keep
// string escaping, non-finite number handling, and compound encoding in one place.
fn quote(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 2);
    out.push('"');
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\t' => out.push_str("\\t"),
            '\r' => out.push_str("\\r"),
            c if c.is_control() => write!(out, "\\u{:04x}", c as u32).unwrap(),
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn number(n: f64) -> String {
    if n.is_finite() {
        format!("{n:e}")
    } else {
        "null".into()
    }
}

fn array(values: impl IntoIterator<Item = String>) -> String {
    format!("[{}]", values.into_iter().collect::<Vec<_>>().join(","))
}

fn object<const N: usize>(fields: [(&str, String); N]) -> String {
    let contents = fields
        .into_iter()
        .map(|(key, value)| format!("{}:{value}", quote(key)))
        .collect::<Vec<_>>()
        .join(",");
    format!("{{{contents}}}")
}

fn event(ev: Event4) -> String {
    object([
        ("t", number(ev.t)),
        ("x", number(ev.x.0[0])),
        ("y", number(ev.x.0[1])),
    ])
}

fn marker(label: &str, kind: &str, ev: Event4) -> String {
    object([
        ("label", quote(label)),
        ("kind", quote(kind)),
        ("t", number(ev.t)),
        ("x", number(ev.x.0[0])),
        ("y", number(ev.x.0[1])),
    ])
}

fn faction(owner: Faction) -> &'static str {
    match owner {
        Faction::Solaris => "Solaris",
        Faction::Vesper => "Vesper",
        Faction::Neutral => "Neutral",
    }
}

/// Emit only the timelike segments actually flown. Drawing a line between
/// successive segments would draw a spurious ambient flight through a throat.
fn append_tracks(
    paths: &mut Vec<String>,
    segments: &[WorldlineSegment],
    label: &str,
    owner: Faction,
    kind: &str,
    cap: f64,
) {
    for leg in segments {
        let end = leg.tau_end.min(cap);
        if end < leg.tau_start {
            continue;
        }
        let points = [leg.ray.p0, leg.ray.event_at(end - leg.tau_start)];
        paths.push(object([
            ("label", quote(label)),
            ("owner", quote(faction(owner))),
            ("kind", quote(kind)),
            ("points", array(points.into_iter().map(event))),
        ]));
    }
}

fn static_line(label: String, pos: Vec3) -> PiecewiseWorldline {
    PiecewiseWorldline::inertial(label, Event4::new(0.0, pos), Vec3::ZERO, -3.0, 12.0)
}

/// Each station has separate arrival and departure mouths exactly one light-year
/// apart. Reverse labels and the associated phase together to exercise each
/// orientation of the *same physical ring*. A single gate is safe in isolation.
fn roman_ring(count: usize, reversed: u32) -> SpacetimeBattle {
    let mut battle = SpacetimeBattle::new(12.0);
    let stations: Vec<_> = (0..count)
        .map(|i| {
            let a = TAU * i as f64 / count as f64;
            Vec3::new(8.0 * a.cos(), 8.0 * a.sin(), 0.0)
        })
        .collect();
    let half_gap = Vec3::new(0.0, 0.5, 0.0);
    for i in 0..count {
        let start = stations[i].add(half_gap);
        let end = stations[(i + 1) % count].sub(half_gap);
        let reverse = reversed & (1 << (count - 1 - i)) != 0;
        let (a, b, offset) = if reverse {
            (end, start, 1.05)
        } else {
            (start, end, -1.05)
        };
        // The laboratory's two-gate pair has different radii. Every cell of the
        // ten-gate ring is identical so the reliability comparison is symmetric.
        let radius = if count == 2 && i == 1 { 40.0 } else { 100.0 };
        let owner = if i + 1 == count {
            Faction::Vesper
        } else {
            Faction::Solaris
        };
        let label = format!("Gate {}", i + 1);
        battle.add_gate(
            &label,
            owner,
            GateClass::CommGauge {
                throat_radius_m: radius,
            },
            1e17,
            offset,
            static_line(format!("{label} A"), a),
            static_line(format!("{label} B"), b),
        );
    }
    battle
}

/// Construct the incumbent for the final ring concession before that gate is
/// installed. All these laboratory mouths are at rest with t = tau.
fn ring_entry_window(battle: &SpacetimeBattle) -> Result<(EntryWindow, f64), &'static str> {
    let (entrant, incumbents) = battle.gates.split_last().ok_or("empty ring")?;
    let mut network = StaticNetwork::new();
    for g in incumbents {
        let a = network.add_mouth(
            &g.mouth_a.label,
            g.mouth_a.segments[0].ray.p0.x,
            0.0,
            0.0,
            None,
        );
        let b = network.add_mouth(
            &g.mouth_b.label,
            g.mouth_b.segments[0].ray.p0.x,
            0.0,
            0.0,
            None,
        );
        network.add_bidirectional_wormhole(a, b, g.proper_offset_a_to_b);
    }
    let window = compute_entry_window(
        &network,
        entrant.mouth_a.segments[0].ray.p0.x,
        entrant.mouth_b.segments[0].ray.p0.x,
        0.0,
        0.0,
    )?;
    Ok((window, entrant.proper_offset_a_to_b))
}

fn direction(id: usize) -> &'static str {
    if id % 2 == 0 {
        "A→B"
    } else {
        "B→A"
    }
}

fn entry_json(window: &EntryWindow, offset: f64) -> String {
    let describe = |path: &crate::griefing::IncumbentPath| {
        array(path.legs.iter().map(|leg| {
            let conveyance = match leg.throat_id {
                Some(id) => format!("Gate {} {}", id / 2 + 1, direction(id)),
                None => "Light".into(),
            };
            quote(&format!(
                "{conveyance} ({:.2}, {:.2}) to ({:.2}, {:.2}) · {:+.3} yr",
                leg.from.0[0], leg.from.0[1], leg.to.0[0], leg.to.0[1], leg.duration
            ))
        }))
    };
    let refusal = window.refusal(offset);
    object([
        ("lower", number(window.lower)),
        ("upper", number(window.upper)),
        ("forward", describe(&window.forward)),
        ("reverse", describe(&window.reverse)),
        ("forward_yr", number(window.forward.duration)),
        ("reverse_yr", number(window.reverse.duration)),
        ("offset", number(offset)),
        ("admitted", window.admits(offset).to_string()),
        (
            "refusal_weight_yr",
            refusal
                .as_ref()
                .map_or_else(|| "null".into(), |r| number(r.cycle_weight)),
        ),
        (
            "refused_direction",
            refusal.map_or_else(
                || "null".into(),
                |r| quote(if r.entrant_forward { "A→B" } else { "B→A" }),
            ),
        ),
    ])
}

fn cycle_json(battle: &SpacetimeBattle, report: &crate::game::ChronologyReport) -> String {
    use crate::game::ChronologyOutcome as Outcome;
    let mut histories = String::from("null");
    let mut probabilities = String::from("null");
    let mut selected = String::from("null");
    let mut entropy = String::from("null");
    let (kind, label) = match &report.outcome {
        Outcome::Disrupted { .. } => ("disrupted", "Material disruption"),
        Outcome::Latched { .. } => ("latched", "Imperial latch"),
        Outcome::PlanckReliabilityHorizonUnresolved => ("unresolved", "Planck reliability horizon"),
        Outcome::OpticalGeometryUnspecified => ("geometry", "Optical geometry unspecified"),
        Outcome::Novikov {
            histories: solutions,
            selected: record,
        } => {
            histories = array(solutions.iter().map(usize::to_string));
            if let Some(x) = record {
                selected = x.to_string();
            }
            let message = match solutions.len() {
                0 => "Novikov deadlock",
                1 => "Unique consistent history",
                _ => "Multiple consistent histories",
            };
            ("novikov", message)
        }
        Outcome::Deutsch {
            probabilities: distribution,
            entropy_nats,
            record,
        } => {
            probabilities = array(distribution.iter().copied().map(number));
            selected = record.to_string();
            entropy = number(*entropy_nats);
            ("deutsch", "Deutsch fixed point")
        }
    };
    let mut throats = Vec::new();
    if let Some(ring) = &report.optics {
        for (&id, optics) in report.cycle.iter().zip(&ring.throats) {
            throats.push(object([
                ("label", quote(&battle.gates[id / 2].label)),
                ("log10_amplitude", number(optics.log_sqrt_delta / LN_10)),
                (
                    "log10_disruption",
                    number(optics.log_disruption(ring.reliability_m) / LN_10),
                ),
                (
                    "log10_metric",
                    number(optics.log_metric_perturbation(ring.reliability_m) / LN_10),
                ),
                ("s_star_m", number(optics.log_s_star_m.exp())),
                ("log10_s_star_m", number(optics.log_s_star_m / LN_10)),
            ]));
        }
    }
    object([
        ("kind", quote(kind)),
        ("crossing_offset", number(report.crossing_offset)),
        ("outcome", quote(label)),
        (
            "orientation",
            array(
                report
                    .cycle
                    .iter()
                    .map(|&id| quote(&format!("{} {}", battle.gates[id / 2].label, direction(id)))),
            ),
        ),
        (
            "directed_throats",
            array(report.cycle.iter().map(usize::to_string)),
        ),
        (
            "mouth_a_years",
            array(report.mouth_a_times.iter().copied().map(number)),
        ),
        (
            "log10_critical_margin_m",
            report
                .log_critical_margin_m
                .map_or_else(|| "null".into(), |w| number(w / LN_10)),
        ),
        (
            "reliability_m",
            report
                .optics
                .as_ref()
                .map_or_else(|| "null".into(), |r| number(r.reliability_m)),
        ),
        ("throats", array(throats)),
        ("histories", histories),
        ("probabilities", probabilities),
        ("record", selected),
        ("entropy_nats", entropy),
    ])
}

#[derive(Default)]
struct Diagram {
    paths: Vec<String>,
    links: Vec<String>,
    events: Vec<String>,
}

impl Diagram {
    fn from_history(battle: &SpacetimeBattle) -> Self {
        let mut diagram = Self::default();
        for g in &battle.gates {
            let shift = g.operating_offset();
            let mut cap_a = g.unresolved_from.unwrap_or(g.mouth_a.tau_max());
            let mut cap_b = g.unresolved_from.map_or(g.mouth_b.tau_max(), |a| a + shift);
            if let Some(a) = g.unresolved_from.and_then(|a| g.mouth_a.event_at(a)) {
                diagram
                    .events
                    .push(marker(&format!("{} forecast ends", g.label), "boundary", a));
            }
            let pair = if let Some(c) = &g.collapse {
                let (label, kind) = match &c.reason {
                    CollapseReason::RadiationCascade { source_gate_id, .. } => (
                        format!("Cascade from {}", battle.gates[*source_gate_id].label),
                        "cascade",
                    ),
                    CollapseReason::ImperialLatch { .. } => ("Imperial latch".into(), "latch"),
                    CollapseReason::VisserHorizon { .. } => {
                        ("Support crossover".into(), "disruption")
                    }
                };
                cap_a = c.collapse_tau;
                cap_b = c.collapse_tau + shift;
                diagram
                    .events
                    .push(marker(&format!("{} A · {label}", g.label), kind, c.event_a));
                diagram
                    .events
                    .push(marker(&format!("{} B · {label}", g.label), kind, c.event_b));
                Some((c.event_a, c.event_b))
            } else {
                let ta = cap_a.min(cap_b - shift);
                g.mouth_a.event_at(ta).zip(g.mouth_b.event_at(ta + shift))
            };
            append_tracks(
                &mut diagram.paths,
                &g.mouth_a.segments,
                &g.mouth_a.label,
                g.owner,
                "mouth",
                cap_a,
            );
            append_tracks(
                &mut diagram.paths,
                &g.mouth_b.segments,
                &g.mouth_b.label,
                g.owner,
                "mouth",
                cap_b,
            );
            if let Some((a, b)) = pair {
                diagram.links.push(object([
                    ("label", quote(&g.label)),
                    ("owner", quote(faction(g.owner))),
                    ("a", event(a)),
                    ("b", event(b)),
                    ("closed", g.collapse.is_some().to_string()),
                ]));
            }
        }
        for vessel in &battle.vessels {
            append_tracks(
                &mut diagram.paths,
                &vessel.exterior_legs,
                &vessel.name,
                vessel.owner,
                "ship",
                f64::INFINITY,
            );
            if let Some(ev) = vessel.fate_event {
                use crate::game::VesselFate;
                match vessel.fate {
                    VesselFate::Active | VesselFate::UnknownBeyondHorizon { .. } => {}
                    VesselFate::PinchedInThroat { gate_id } => diagram.events.push(marker(
                        &format!("{} pinched in {}", vessel.name, battle.gates[gate_id].label),
                        "pinch",
                        ev,
                    )),
                    VesselFate::DestroyedInEngagement { by_vessel } => diagram.events.push(marker(
                        &format!(
                            "{} intercepted by {}",
                            vessel.name, battle.vessels[by_vessel].name
                        ),
                        "engagement",
                        ev,
                    )),
                }
            }
        }
        diagram
    }
}

fn add_sightings(observer: &str, view: &crate::game::EpistemicView, notes: &mut Vec<String>) {
    for (_, sighting) in &view.vessel_sightings {
        let channel = match sighting.channel {
            ObservationChannel::DirectLight { light_delay_yr } => {
                format!("direct light, {light_delay_yr:.2} yr old")
            }
            ObservationChannel::ViaWormhole {
                first_entry_gate_id,
                warning_lead_over_light_yr,
                ..
            } => format!(
                "gate {}, {warning_lead_over_light_yr:.2} yr ahead of direct light",
                first_entry_gate_id + 1
            ),
        };
        notes.push(quote(&format!(
            "{observer} saw {} at t = {:.2} yr via {channel}",
            sighting.label, sighting.latest_event.t
        )));
    }
    for s in &view.signals {
        notes.push(quote(&format!(
            "{observer} received {:?} at year {:.3}: warning {}, order {}.",
            s.action, s.event.t, s.received as u8, s.issued as u8
        )));
    }
    if view.vessel_sightings.is_empty() {
        notes.push(quote(&format!("{observer} received no vessel sightings.")));
    }
}

fn turn_json(
    scenario: u32,
    law: u32,
    warning: f64,
    defense: u32,
    feedback: u32,
    seed: u32,
) -> Result<String, &'static str> {
    use crate::griefing::AdversaryOrder;
    let axiom = match law {
        0 => CausalityAxiom::SemiclassicalVisser,
        1 => CausalityAxiom::ChronodynamicLatch,
        2 => CausalityAxiom::NovikovSelfConsistent,
        3 => CausalityAxiom::DeutschQuantumFixedPoint,
        _ => return Err("Unknown causality axiom"),
    };
    let order = match defense {
        0 => SolarisOrder::Hold,
        1 => SolarisOrder::DispatchInterceptor,
        _ => return Err("Unknown defense order"),
    };
    let feedback = match feedback {
        0 => FeedbackOrder::Flip,
        1 => FeedbackOrder::Copy,
        2 => FeedbackOrder::Warn,
        _ => return Err("Unknown feedback order"),
    };
    if !warning.is_finite() || !(0.0..=9.9).contains(&warning) {
        return Err("Warning lead must be between 0 and 9.9 years");
    }

    let mut window = String::from("null");
    let mut decision = String::from("null");
    let mut observations = Vec::new();
    let mut markers = Vec::new();
    let (battle, status) = if scenario == 0 {
        let turn = play_fortress(axiom, warning, order, feedback, seed)?;
        decision = quote(match turn.vesper_order {
            AdversaryOrder::DarkStrike => "Dark strike",
            AdversaryOrder::Feint => "Feint",
            AdversaryOrder::TowBridge { .. } => "Tow bridge",
        });
        if let (Some(w), Some(z)) = (&turn.entry_window, turn.bridge_offset) {
            window = entry_json(w, z);
        }
        add_sightings("Vesper yard", &turn.vesper_view, &mut observations);
        for gate in &turn.vesper_view.observed_gates {
            observations.push(quote(&format!(
                "Vesper received paired clocks for {} with offset {:+.2} yr.",
                turn.battle.gates[gate.gate_id].label, gate.offset_a_to_b,
            )));
        }
        add_sightings(
            "Solaris HQ",
            &turn.battle.observe_at(turn.hq_event),
            &mut observations,
        );
        markers.push(marker("Solaris HQ reception", "observer", turn.hq_event));
        markers.push(marker("Vesper decision", "decision", turn.vesper_event));
        (turn.battle, turn.verdict)
    } else {
        let mut battle = match scenario {
            1..=4 => roman_ring(2, scenario - 1),
            5 => roman_ring(3, 0),
            6 => crate::game::scenario_yard_cascade_vs_comm_shell(false),
            7 => roman_ring(10, 0),
            _ => return Err("Unknown scenario"),
        };
        battle.axiom = axiom;
        battle.feedback = feedback;
        battle.seed = seed;
        if scenario != 6 {
            let (w, z) = ring_entry_window(&battle)?;
            window = entry_json(&w, z);
        }
        battle.adjudicate_history();
        let closed = battle.gates.iter().filter(|g| g.collapse.is_some()).count();
        let reports = battle.reports.len();
        let status = if reports == 0 {
            String::from("The referee found no chronology transition.")
        } else {
            format!(
                "{closed} of {} gates closed. {reports} chronology {} recorded.",
                battle.gates.len(),
                if reports == 1 {
                    "transition"
                } else {
                    "transitions"
                }
            )
        };
        (battle, status)
    };
    let mut diagram = Diagram::from_history(&battle);
    diagram.events.extend(markers);
    Ok(object([
        ("scenario", scenario.to_string()),
        ("axiom", law.to_string()),
        ("warning", number(warning)),
        ("seed", seed.to_string()),
        ("decision", decision),
        ("status", quote(&status)),
        ("paths", array(diagram.paths)),
        ("links", array(diagram.links)),
        ("events", array(diagram.events)),
        ("observations", array(observations)),
        ("window", window),
        (
            "cycles",
            array(
                battle
                    .reports
                    .iter()
                    .map(|report| cycle_json(&battle, report)),
            ),
        ),
    ]))
}
