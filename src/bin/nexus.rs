//! `nexus` CLI: Orion's Arm Nexus audit, tactical spacetime scenarios, and interactive play.

use std::io::{self, Write};

use nexus::chronodynamics::CausalityAxiom;
use nexus::galaxy::{
    all_cycle_calibration, calibration_tolerance, catalog, router_census, secular_margins,
    CalibrationRouter, Cohort, SyncConvention, CLUSTER_RADIUS_LY, HELIOCENTRIC_FOLIATION,
    KM_S_PER_C, MIN_MOUTH_HOP_LY,
};
use nexus::game::{
    play_fortress, scenario_causal_fortress_intercept, scenario_offensive_roman_demolition,
    scenario_yard_cascade_vs_comm_shell, ChronologyOutcome, EpistemicView, FeedbackOrder,
    FortressTurn, ObservationChannel, SolarisOrder,
};
use nexus::griefing::{compute_entry_window, EntryWindow, IncumbentPath};
use nexus::nexus_canon::{
    analyze_one_sided_deployment_bottleneck, build_canon_126_super_relays,
    buy_time_machine_speedup, compute_secular_drift_audit, moving_trunk_schedule,
    relay_cluster_radii_ly, synthesize_bilateral_k126_schedule, verify_k126_foliation_fast,
    OA_MAX_LINELAYER_BETA, OA_WORMHOLE_ERA_YEARS,
};
use nexus::spacetime::{linelayer_shift_per_ly, Event4, Vec3, DAYS_PER_YEAR};
use nexus::static_net::StaticNetwork;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).map(String::as_str).unwrap_or("summary");

    match cmd {
        "audit" => run_audit(),
        "galaxy" => run_galaxy(),
        "scenarios" => run_scenarios(),
        "play" => run_interactive_game(),
        "can" => {
            let args: Vec<_> = args[2..].iter().map(String::as_str).collect();
            match check_concession(&args) {
                Ok(true) => {}
                Ok(false) => std::process::exit(1),
                Err(err) => {
                    eprintln!("{err}");
                    eprintln!("{CAN_HELP}");
                    std::process::exit(2);
                }
            }
        }
        "help" | "-h" | "--help" => print_help(),
        "summary" => {
            run_audit();
            println!();
            run_scenarios();
            println!();
            print_help();
        }
        unknown => {
            eprintln!("Unknown command {unknown:?}");
            print_help();
            std::process::exit(2);
        }
    }
}

fn run_audit() {
    println!("=== NEXUS CHRONOLOGY & ORION'S ARM CANON AUDIT ===");
    let nodes = build_canon_126_super_relays();
    let k74 = linelayer_shift_per_ly(OA_MAX_LINELAYER_BETA);
    let radial_psi: Vec<f64> = nodes.iter().map(|n| k74 * n.pos_ly.norm()).collect();
    let bottleneck = analyze_one_sided_deployment_bottleneck(&nodes, &radial_psi, 0.18);

    println!(
        "1. K_126 Super-Relay Mesh ({} nodes, {} trunk wormholes):",
        nodes.len(),
        bottleneck.num_links
    );
    println!(
        "   - Pure one-sided stationary-origin deployment against radial foliation:\n     \
         min cruise speed = {:.5}c, max completion = {:.0} yr ({} / {} links exceed 8,332 yr Wormhole Era)",
        bottleneck.min_required_beta,
        bottleneck.max_flight_years,
        bottleneck.links_exceeding_era,
        bottleneck.num_links
    );

    let sched = synthesize_bilateral_k126_schedule(&nodes, 0.90);
    let max_t = sched
        .iter()
        .map(|e| e.completion_time_yr)
        .fold(0.0_f64, f64::max);
    let kappa = verify_k126_foliation_fast(&nodes, &sched).expect("valid foliation");
    println!(
        "   - Bilateral central/midpoint Weylforge schedule (<= 0.74c):\n     \
         all 7,875 trunk wormholes complete in {:.1} yr (< 8,332 yr), certified foliation slope kappa = {:.2e}",
        max_t, kappa
    );

    let (r301, r301_typo) = relay_cluster_radii_ly(301, 1_382.0);
    let (r424, r424_typo) = relay_cluster_radii_ly(424, 1_382.0);
    println!(
        "2. Sphere-Packing Radius Check (r_excl = 691 AU):\n   \
         - Relay (301 mouths):       exact (N/k)^(1/3)r = {:.4} ly (canon: 0.08 ly) | printed (kN)^(1/3)r = {:.4} ly\n   \
         - Super-relay (424 mouths): exact (N/k)^(1/3)r = {:.4} ly (canon: 0.09 ly) | printed (kN)^(1/3)r = {:.4} ly",
        r301, r301_typo, r424, r424_typo
    );

    let drift = compute_secular_drift_audit();
    let btm_1 = buy_time_machine_speedup(1, 10.0 * (2.0_f64.sqrt() - 1.0), 10.0, 0.99).unwrap();
    let btm_3 = buy_time_machine_speedup(3, 4.08, 4.13, 0.99).unwrap();
    println!(
        "3. Gravitational Stratification & Buy Time Machine:\n   \
         - Solar photosphere redshift: {:.2} s/yr; intra-star Δ(GM/rc^2)=1e-6 router collapse in {:.1} days\n   \
         - Buy Time Machine (0.99c mote): single 0.707c link = {:.3}x (+{:.1}%), 3-gate Roman ring = {:.2}x",
        drift.solar_surface_redshift_sec_per_yr,
        drift.stellar_comms_collapse_days,
        btm_1,
        (btm_1 - 1.0) * 100.0,
        btm_3
    );

    let stars = catalog(Cohort::Terragen).expect("Terragen HYG/Gaia 6D catalog");
    let c_local = router_census(
        &stars,
        0.0,
        SyncConvention::LocalStarRest { forge_at_src: true },
        MIN_MOUTH_HOP_LY,
    )
    .unwrap();
    let c_pair = router_census(
        &stars,
        0.0,
        SyncConvention::LocalBarycentricPairMean,
        MIN_MOUTH_HOP_LY,
    )
    .unwrap();
    let f_local = c_local.first_ctc.as_ref().unwrap();
    let f_pair = c_pair.first_ctc.as_ref().unwrap();
    let tri_tol = calibration_tolerance(&stars, MIN_MOUTH_HOP_LY).unwrap();
    let sec = secular_margins(&stars, HELIOCENTRIC_FOLIATION, MIN_MOUTH_HOP_LY, &[0.0, 8_332.0]).unwrap();
    let vega = stars.iter().find(|s| s.name == "Vega").unwrap();
    let msched = moving_trunk_schedule(
        &stars,
        vega.pos_ly,
        Vec3::ZERO,
        OA_WORMHOLE_ERA_YEARS,
        OA_MAX_LINELAYER_BETA,
        MIN_MOUTH_HOP_LY,
    )
    .unwrap();
    let worst_beta = msched
        .iter()
        .max_by(|a, b| a.min_beta.total_cmp(&b.min_beta))
        .unwrap();
    let longest = msched
        .iter()
        .max_by(|a, b| a.chord_ly.total_cmp(&b.chord_ly))
        .unwrap();
    println!(
        "4. Real Moving-Galaxy K_126 (126 HYG v4.1 + Gaia DR3 6D stars to {:.1} ly):\n   \
         - Uncoordinated source-star rest frames close 1st 4-link CTC at m = {} relays ({:.2} ly; {} / 325,500 triangles violate)\n   \
         - Uncoordinated pairwise mean frames close 1st 4-link CTC at m = {} relays ({:.2} ly; {} / 325,500 triangles violate)\n   \
         - Shared-forge triangle frame tolerance (h = 1,382 AU/c): {:.5} km/s; passive Nexus margin 0..8,332 yr = {:+.6} -> {:+.6} yr\n   \
         - Vega-seeded 7,875-trunk schedule: max chord {:.2} ly, peak cruise {:.6}c (< 0.74c, headroom {:.5}c),\n     \
           longest-link slack: 2D {:.0} ly*yr, 4D prep {:.3e} ly^3*yr, 4D Vega-seeded {:.3e} ly^3*yr",
        stars.last().unwrap().pos_ly.norm(),
        f_local.relay_count,
        f_local.radius_ly,
        c_local.timelike_triangles,
        f_pair.relay_count,
        f_pair.radius_ly,
        c_pair.timelike_triangles,
        tri_tol.safe_beta * KM_S_PER_C,
        sec[0].passive_triangle_margin_yr,
        sec[1].passive_triangle_margin_yr,
        longest.chord_ly,
        worst_beta.min_beta,
        worst_beta.speed_headroom,
        longest.prepositioned_chord_area_ly_yr(),
        longest.prepositioned_spacetime_volume_ly3_yr(),
        longest.seeded_spacetime_volume_ly3_yr(),
    );
}

fn run_galaxy() {
    println!("=== MOVING-GALAXY NEXUS FOLIATION & ALL-CYCLE CALIBRATION ===");
    let stars = catalog(Cohort::Terragen).expect("Terragen HYG/Gaia 6D catalog");
    for (label, router) in [
        (
            "Constant 1,382 AU/c router",
            CalibrationRouter::Constant {
                hop_yr: MIN_MOUTH_HOP_LY,
            },
        ),
        (
            "Constant 0.09 yr router",
            CalibrationRouter::Constant {
                hop_yr: CLUSTER_RADIUS_LY,
            },
        ),
        (
            "Physical 125-port 0.09 ly golden shells",
            CalibrationRouter::GoldenShell {
                radius_ly: CLUSTER_RADIUS_LY,
            },
        ),
    ] {
        let cal = all_cycle_calibration(&stars, router).unwrap();
        let ind = cal.independent_witness.as_ref().unwrap();
        let forge = cal.forge_witness.as_ref().unwrap();
        println!("  [{label}]");
        println!(
            "    Independent per-trunk threshold : [{:.8}, {:.8}] km/s ({}-link witness {:?})",
            cal.independent_safe_beta * KM_S_PER_C,
            ind.beta * KM_S_PER_C,
            ind.cycle.len(),
            ind.cycle
        );
        println!(
            "    Shared per-forge all-length     : certified {:.8} km/s .. {}-link failure {:.8} km/s",
            cal.forge_safe_beta * KM_S_PER_C,
            forge.cycle.len(),
            forge.beta * KM_S_PER_C
        );
    }
}

fn run_scenarios() {
    println!("=== TACTICAL RELATIVISTIC SCENARIOS ===");
    let (battle, view_f, view_bare) = scenario_causal_fortress_intercept();
    println!("[Scenario 1 · Picket reception at Home]");
    println!(
        "  Direct starlight contacts {}",
        view_bare.vessel_sightings.len()
    );
    show_view(&view_f);
    let velocity = Vec3::new(-0.45, 0.30, -0.15);
    let mut boosted = battle.boost_history(velocity);
    boosted.adjudicate_history();
    let boosted_view = boosted.observe_at(view_f.viewpoint.boost(velocity));
    for (vessel_id, original) in &view_f.vessel_sightings {
        if let Some((_, transformed)) = boosted_view
            .vessel_sightings
            .iter()
            .find(|(id, _)| id == vessel_id)
        {
            println!(
                "  {} proper time in the Home and boosted frames · {:.6}, {:.6} yr",
                original.label, original.latest_proper_time, transformed.latest_proper_time
            );
        }
    }

    println!("[Scenario 2 · Rival concession]");
    for radius in [20.0, 200.0] {
        let battle = scenario_offensive_roman_demolition(radius);
        for report in &battle.reports {
            println!(
                "  Bridge radius {radius} m, cycle {:?} · {:?}",
                report.cycle, report.outcome
            );
        }
    }
    match play_fortress(
        CausalityAxiom::ChronodynamicLatch,
        9.0,
        SolarisOrder::Hold,
        FeedbackOrder::Flip,
        7,
    ) {
        Ok(turn) => print_debrief(&turn),
        Err(error) => println!("  Concession refused. {error}"),
    }

    println!("[Scenario 3 · Radiation across a stargate yard]");
    for (name, comm) in [("Traversable yard", false), ("Communication yard", true)] {
        let yard = scenario_yard_cascade_vs_comm_shell(comm);
        let closed = yard
            .gates
            .iter()
            .filter(|gate| gate.collapse.is_some())
            .count();
        println!("  {name}, {closed}/{} gates closed.", yard.gates.len());
        for gate in &yard.gates {
            if let Some(closure) = &gate.collapse {
                println!(
                    "    {} closed at mouth A, t = {:.3} days ({:?})",
                    gate.label,
                    closure.event_a.t * DAYS_PER_YEAR,
                    closure.reason
                );
            }
        }
    }
}

fn print_help() {
    println!("nexus play       Command Solaris in the Causal Fortress encounter");
    println!("nexus can --any  Inspect a proposed link and the paths that bind its offset");
    println!("nexus scenarios  Run the picket, rival concession and yard encounters");
    println!("nexus galaxy     Certify all-length moving-galaxy frame calibration tolerances");
    println!("nexus audit      Audit the canonical and HYG/Gaia moving-galaxy relay meshes");
}

const CAN_HELP: &str = "\
nexus can --any [--from X,Y --to X,Y] [--delay ETA_PLUS ETA_MINUS] [--offset Z]
                [--gate AX,AY BX,BY OFFSET]... [--empty]
Coordinates are light-years (X,Y,Z is also accepted). All times are years.
Default incumbent: Home (0,0) ↔ Picket (10,0), +4 yr from Home to Picket.
Default entrant: (0,0.25) → (10,0.25), instantaneous transit.
Each --gate supplies a link of your own incumbent network. --empty selects vacuum.
With --offset, exit status 1 means the proposed offset closes a causal loop.";

fn number(s: &str) -> Result<f64, String> {
    s.parse::<f64>()
        .ok()
        .filter(|x| x.is_finite())
        .ok_or_else(|| format!("Expected a finite number, received {s:?}"))
}

fn position(s: &str) -> Result<Vec3, String> {
    let coords: Vec<_> = s.split(',').map(number).collect::<Result<_, _>>()?;
    match &coords[..] {
        &[x, y] => Ok(Vec3::new(x, y, 0.0)),
        &[x, y, z] => Ok(Vec3::new(x, y, z)),
        _ => Err(format!("Expected X,Y or X,Y,Z, received {s:?}")),
    }
}

fn print_path(heading: &str, path: &IncumbentPath) {
    println!("  {heading} ({:+} yr)", path.duration);
    for leg in &path.legs {
        let via = leg
            .throat_id
            .map_or_else(|| "light".to_owned(), |id| format!("throat #{id}"));
        println!(
            "    {:?} → {:?}  {via}, {:+} yr",
            leg.from.0, leg.to.0, leg.duration
        );
    }
}

fn print_window(window: &EntryWindow, offset: Option<f64>) -> bool {
    println!(
        "Admissible offset (years)    {} < z < {}",
        window.lower, window.upper
    );
    print_path("Lower bound · incumbent v → u", &window.reverse);
    print_path("Upper bound · incumbent u → v", &window.forward);
    if let Some(z) = offset {
        if let Some(refusal) = window.refusal(z) {
            let entrant = if refusal.entrant_forward {
                "u → v"
            } else {
                "v → u"
            };
            println!(
                "Refused z = {z:+} yr. New {entrant} and incumbent return close a loop with W = {:+} yr.",
                refusal.cycle_weight
            );
            print_path("Binding return", refusal.return_path);
            return false;
        }
        println!("Admitted z = {z:+} yr.");
    }
    true
}

fn check_concession(args: &[&str]) -> Result<bool, String> {
    if matches!(args, ["--help"] | ["-h"] | ["--any", "--help"]) {
        println!("{CAN_HELP}");
        return Ok(true);
    }
    let Some(("--any", mut args)) = args.split_first().map(|(arg, rest)| (*arg, rest)) else {
        return Err("Use --any to request the admissible interval.".into());
    };
    let mut from = Vec3::new(0.0, 0.25, 0.0);
    let mut to = Vec3::new(10.0, 0.25, 0.0);
    let mut delays = (0.0, 0.0);
    let mut offset = None;
    let mut empty = false;
    let mut links = Vec::new();
    while !args.is_empty() {
        args = match args {
            ["--from", value, rest @ ..] => {
                from = position(value)?;
                rest
            }
            ["--to", value, rest @ ..] => {
                to = position(value)?;
                rest
            }
            ["--delay", plus, minus, rest @ ..] => {
                delays = (number(plus)?, number(minus)?);
                rest
            }
            ["--offset", value, rest @ ..] => {
                offset = Some(number(value)?);
                rest
            }
            ["--gate", a, b, shift, rest @ ..] => {
                links.push((position(a)?, position(b)?, number(shift)?));
                rest
            }
            ["--empty", rest @ ..] => {
                empty = true;
                rest
            }
            _ => return Err(format!("Unrecognized or incomplete option {:?}", args[0])),
        };
    }
    if links.is_empty() && !empty {
        links.push((Vec3::ZERO, Vec3::new(10.0, 0.0, 0.0), 4.0));
    } else if empty && !links.is_empty() {
        return Err("Choose either --empty or an incumbent specified with --gate.".into());
    }
    let mut net = StaticNetwork::new();
    for (i, (a, b, shift)) in links.into_iter().enumerate() {
        let u = net.add_mouth(format!("G{i}A"), a, 1.0, 1.0, None);
        let v = net.add_mouth(format!("G{i}B"), b, 1.0, 1.0, None);
        net.add_bidirectional_wormhole(u, v, shift);
    }
    let window = compute_entry_window(&net, from, to, delays.0, delays.1)?;
    Ok(print_window(&window, offset))
}

fn show_view(view: &EpistemicView) {
    let seen = view
        .gate_mouth_cutoffs
        .iter()
        .filter(|(a, b)| a.is_some() || b.is_some())
        .count();
    println!(
        "HQ clock {:.2} yr · {seen} observed gates",
        view.viewpoint.t
    );
    if let Some(margin) = view.known_subgraph_min_margin_yr {
        println!("  Known-network return margin {margin:+.5} yr");
    }
    for (id, close) in &view.observed_collapses {
        println!(
            "  Gate #{id} closure received, A-clock τ = {:.5} yr",
            close.collapse_tau
        );
    }
    for signal in &view.signals {
        println!(
            "  {:?} at t = {:.3} yr · recorded warning {} · issued {}",
            signal.action, signal.event.t, signal.received as u8, signal.issued as u8
        );
    }
    if view.vessel_sightings.is_empty() {
        println!("  No vessel reports have reached HQ.");
    }
    for (_, sight) in &view.vessel_sightings {
        print!(
            "  {} ({:?}) at t = {:.3} yr, x = {:?} ly",
            sight.label, sight.fate, sight.latest_event.t, sight.latest_event.x.0
        );
        match sight.channel {
            ObservationChannel::DirectLight { light_delay_yr } => println!(" · direct light, {light_delay_yr:.3} yr old"),
            ObservationChannel::ViaWormhole { first_entry_gate_id, warning_lead_over_light_yr, .. } =>
                println!(" · gate #{first_entry_gate_id}, {warning_lead_over_light_yr:.3} yr ahead of direct light"),
        }
    }
}

fn print_debrief(turn: &FortressTurn) {
    println!("  {}", turn.verdict);
    println!(
        "  Vesper order {:?} at t = {:.2} yr",
        turn.vesper_order, turn.vesper_event.t
    );
    if let Some(window) = &turn.entry_window {
        print_window(window, turn.bridge_offset);
    }
    for report in &turn.battle.reports {
        print!("  Circuit {:?} · ", report.cycle);
        match &report.outcome {
            ChronologyOutcome::Disrupted { gates } => println!("support threshold reached at gates {gates:?}"),
            ChronologyOutcome::Latched { gate } => println!("Exchange latched gate #{gate}"),
            ChronologyOutcome::PlanckReliabilityHorizonUnresolved => println!("subsequent evolution unresolved at the Planck reliability boundary"),
            ChronologyOutcome::OpticalGeometryUnspecified => println!("kinematic witness with unspecified throat optics"),
            ChronologyOutcome::Novikov { histories, selected } => println!(
                "{} consistent histories {histories:?}, recorded {selected:?}", histories.len()
            ),
            ChronologyOutcome::Deutsch { probabilities, entropy_nats, record } => println!(
                "fixed-state probabilities {probabilities:?}, entropy {entropy_nats:.6} nats, recorded {record}"
            ),
        }
        if let Some(log_margin) = report.log_critical_margin_m {
            println!(
                "    Critical return margin log10(W/m) = {:.4}",
                log_margin / std::f64::consts::LN_10
            );
        }
        if let Some(optics) = &report.optics {
            println!(
                "    Winding reliability boundary {:.4e} m",
                optics.reliability_m
            );
            for (tid, throat) in report.cycle.iter().zip(&optics.throats) {
                let log10 = std::f64::consts::LN_10;
                println!(
                    "    Throat #{tid}  log10 √Δ = {:.4}  log10(s*/m) = {:.4}  log10 D(s_rel) = {:.4}",
                    throat.log_sqrt_delta / log10,
                    throat.log_s_star_m / log10,
                    throat.log_disruption(optics.reliability_m) / log10
                );
            }
        }
    }
    for vessel in &turn.battle.vessels {
        println!("  {} · {:?}", vessel.name, vessel.fate);
    }
}

const PLAY_HELP: &str = "\
  warning YEARS                Set the picket lead, 0 to 9.9 years
  fleet hold|dispatch          Hold the interceptor in reserve or dispatch it
  feedback warn|copy|flip      Always launch, launch on a warning, or launch on silence
  axiom visser|latch|novikov|deutsch
  seed N                       Set the reproducible encounter draw
  orders                       Inspect the staged concession
  play                         Submit orders and begin at HQ year 1
  status                       Inspect signals received by the HQ clock
  wait YEARS                   Advance HQ observation in the committed history
  debrief                      Reveal the completed encounter and optical diagnostics
  help | quit";

fn run_interactive_game() {
    println!("CAUSAL FORTRESS · Solaris command");
    println!("Set the picket lead and stage orders. Vesper acts on its own received signals.");
    println!("{PLAY_HELP}");

    let mut axiom = CausalityAxiom::SemiclassicalVisser;
    let mut warning = 8.0;
    let mut fleet = SolarisOrder::Hold;
    let mut feedback = FeedbackOrder::Copy;
    let mut seed = 7;
    let mut last: Option<FortressTurn> = None;
    let mut hq = Event4::new(0.0, Vec3::ZERO);
    let stdin = io::stdin();
    loop {
        print!("Solaris > ");
        if io::stdout().flush().is_err() {
            break;
        }
        let mut line = String::new();
        if stdin.read_line(&mut line).unwrap_or(0) == 0 {
            break;
        }
        let words: Vec<_> = line.split_whitespace().collect();
        match words.as_slice() {
            [] => {}
            ["exit"] | ["quit"] => break,
            ["help"] => println!("{PLAY_HELP}"),
            ["orders"] => println!("{axiom:?} · lead {warning:.3} yr · {fleet:?} · feedback {feedback:?} · seed {seed}"),
            ["axiom", value] => {
                axiom = match *value {
                    "visser" => CausalityAxiom::SemiclassicalVisser,
                    "latch" => CausalityAxiom::ChronodynamicLatch,
                    "novikov" => CausalityAxiom::NovikovSelfConsistent,
                    "deutsch" => CausalityAxiom::DeutschQuantumFixedPoint,
                    _ => { println!("Choose visser, latch, novikov or deutsch."); continue; }
                };
            }
            ["fleet", "hold"] => fleet = SolarisOrder::Hold,
            ["fleet", "dispatch"] | ["intercept"] => fleet = SolarisOrder::DispatchInterceptor,
            ["feedback", "warn"] => feedback = FeedbackOrder::Warn,
            ["feedback", "copy"] => feedback = FeedbackOrder::Copy,
            ["feedback", "flip"] => feedback = FeedbackOrder::Flip,
            ["seed", n] => match n.parse::<u32>() {
                Ok(n) => seed = n,
                Err(_) => println!("Expected an unsigned 32-bit seed."),
            },
            ["warning", s] => match number(s) {
                Ok(n) if (0.0..=9.9).contains(&n) => warning = n,
                Ok(_) => println!("Lead must fall between 0 and 9.9 years."),
                Err(err) => println!("{err}"),
            },
            ["play"] => match play_fortress(axiom, warning, fleet, feedback, seed) {
                Ok(turn) => {
                    if turn.battle.reports.iter().any(|report| {
                        matches!(&report.outcome, ChronologyOutcome::Novikov { selected: None, .. })
                    }) {
                        println!("Order refused. The feedback circuit admits zero consistent histories. Revise the staged orders and submit again.");
                        continue;
                    }
                    hq = Event4::new(1.0, Vec3::ZERO);
                    show_view(&turn.battle.observe_at(hq));
                    last = Some(turn);
                }
                Err(err) => println!("Order refused. {err}"),
            },
            ["status"] | ["debrief"] | ["wait", _] => {
                let Some(turn) = &last else {
                    println!("Submit an encounter with 'play' first.");
                    continue;
                };
                match words.as_slice() {
                    ["debrief"] => print_debrief(turn),
                    ["wait", s] => match number(s) {
                        Ok(dt) if dt > 0.0 && (hq.t + dt).is_finite() => {
                            hq.t += dt;
                            show_view(&turn.battle.observe_at(hq));
                        }
                        _ => println!("Expected a positive waiting time in years."),
                    },
                    _ => show_view(&turn.battle.observe_at(hq)),
                }
            }
            _ => println!("Unknown order. Enter 'help' for commands."),
        }
    }
}
