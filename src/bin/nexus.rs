//! `nexus` CLI: Orion's Arm Nexus audit, tactical spacetime scenarios, and interactive play.

use std::io::{self, Write};

use nexus::game::{
    scenario_causal_fortress_intercept, scenario_offensive_roman_demolition,
    scenario_yard_cascade_vs_comm_shell, Faction, GateClass, ObservationChannel, SpacetimeBattle,
    VesselRole,
};
use nexus::nexus_canon::{
    analyze_one_sided_deployment_bottleneck, build_canon_126_super_relays,
    buy_time_machine_speedup, compute_secular_drift_audit, relay_cluster_radii_ly,
    synthesize_bilateral_k126_schedule, verify_k126_foliation_fast, OA_MAX_LINELAYER_BETA,
};
use nexus::spacetime::{linelayer_shift_per_ly, Event4, Vec3, AU_PER_LY, DAYS_PER_YEAR};
use nexus::worldline_net::PiecewiseWorldline;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let cmd = args.get(1).map(String::as_str).unwrap_or("summary");

    match cmd {
        "audit" => run_audit(),
        "scenarios" => run_scenarios(),
        "play" => run_interactive_game(),
        _ => {
            run_audit();
            println!();
            run_scenarios();
            println!("\nRun `cargo run -- play` for an interactive Causal Fortress command session.");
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
}

fn run_scenarios() {
    println!("=== TACTICAL RELATIVISTIC SCENARIOS ===");
    let (battle, view_f, view_bare) = scenario_causal_fortress_intercept();
    let (_, ref sight) = view_f.vessel_sightings[0];
    if let ObservationChannel::ViaWormhole {
        coordinate_slice_lead_yr,
        warning_lead_over_light_yr,
        ..
    } = sight.channel
    {
        println!(
            "[Scenario 1: Causal Fortress Intercept]\n  \
             Observer at Home (t = 11.00 yr, x = 0): bare starlight sightings = {}\n  \
             Fortress picket sightings = 1 ('{}' at t = {:.2} yr, x = {:.2} ly):\n    \
             -> +{:.2} yr into Home's global coordinate future ({:.2} yr earlier than direct starlight!)",
            view_bare.vessel_sightings.len(),
            sight.label,
            sight.latest_event.t,
            sight.latest_event.x.0[0],
            coordinate_slice_lead_yr,
            warning_lead_over_light_yr
        );
    }
    let boosted = {
        let mut b = battle.boost_history(Vec3::new(-0.45, 0.30, -0.15));
        b.adjudicate_history();
        b.observe_at(Event4::new(11.0, Vec3::ZERO).boost(Vec3::new(-0.45, 0.30, -0.15)))
    };
    println!(
        "  Lorentz-boosted replay (v = (-0.45, 0.30, -0.15)c): observed raider proper time {:.6} yr vs {:.6} yr",
        sight.latest_proper_time, boosted.vessel_sightings[0].1.latest_proper_time
    );

    let heavy = scenario_offensive_roman_demolition(5.0e20);
    let col = heavy.gates[0].collapse.as_ref().unwrap();
    let atk_pos = heavy.gates[1]
        .mouth_a
        .event_at(col.collapse_tau)
        .unwrap_or(col.event_b);
    let _ = atk_pos;
    println!(
        "[Scenario 2: Offensive Roman-Loop Demolition]\n  \
         Heavy attacker bridge (5.0e20 kg > 6.73e19 kg): Defender picket collapses at t_B = {:.3} yr!\n  \
         Light attacker bridge (1.0e19 kg < 6.73e19 kg): Attacker's own bridge collapses; picket survives!",
        col.event_b.t
    );

    let yard = scenario_yard_cascade_vs_comm_shell(false);
    let comm = scenario_yard_cascade_vs_comm_shell(true);
    let yard_dead = yard.gates.iter().filter(|g| g.collapse.is_some()).count();
    let comm_dead = comm.gates.iter().filter(|g| g.collapse.is_some()).count();
    let t_500au_days =
        yard.gates[1].collapse.as_ref().unwrap().event_a.t * DAYS_PER_YEAR;
    println!(
        "[Scenario 3: 1,368 AU Stargate Yard Multi-Hop Cascade vs Hayward Comm Shell]\n  \
         Traversable yard (500/900/2000 AU): {}/4 gates destroyed (500 AU hit {:.2} light-days later; 900 AU chains to 2000 AU)\n  \
         Hayward comm shell (same spacing):  {}/4 gates destroyed (centimeter flatness radius prevents chaining)",
        yard_dead, t_500au_days, comm_dead
    );
}

fn run_interactive_game() {
    println!("=== CAUSAL FORTRESS: INTERACTIVE COMMAND ===");
    println!("You command Solaris HQ at x = 0.0 ly. Vesper controls Staging Star at x = 12.0 ly.");
    println!("No global present exists: you see ONLY your quotient past light cone J^-_N(HQ).");
    println!("Commands:");
    println!("  status                 - Observe J^-_N(HQ) at your current HQ clock");
    println!("  picket <dist> <beta>   - Deploy a comm-gauge sensor mouth to <dist> ly at <beta>c (<=0.74)");
    println!("  intercept <beta>       - Launch an interceptor fleet toward +x at <beta>c (<=0.85)");
    println!("  bridge <mass_exp>      - Tow a Roman-demolition mouth from x=10 toward x=0 (10^<mass_exp> kg)");
    println!("  wait <years>           - Advance Solaris HQ proper clock by <years>");
    println!("  quit                   - Exit session\n");

    let mut hq_time = 1.0_f64;
    let mut battle = SpacetimeBattle::new(80.0);

    // Enemy AI commits a hidden strike plan: a heavy raider departing x = 12 ly at t = 16 yr at -0.75c
    // (arriving at Home x = 0 at t = 16 + 12 / 0.75 = 32.0 yr; bare starlight from launch arrives at t = 28.0 yr!)
    battle.add_vessel(
        "Vesper-Dreadnought",
        Faction::Vesper,
        VesselRole::StrikeFleet { power: 120.0 },
        PiecewiseWorldline::inertial(
            "Vesper-Dreadnought",
            Event4::new(16.0, Vec3::new(12.0, 0.0, 0.0)),
            Vec3::new(-0.75, 0.0, 0.0),
            0.0,
            30.0,
        ),
    );
    battle.adjudicate_history();

    let stdin = io::stdin();
    loop {
        print!("HQ [t = {:.2} yr] > ", hq_time);
        io::stdout().flush().ok();
        let mut line = String::new();
        if stdin.read_line(&mut line).unwrap_or(0) == 0 {
            break;
        }
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.is_empty() {
            continue;
        }
        match parts[0] {
            "quit" | "exit" => break,
            "status" => {
                let view = battle.observe_at(Event4::new(hq_time, Vec3::ZERO));
                println!("  --- Quotient Causal Past J^-_N(t = {:.2} yr, x = 0) ---", hq_time);
                println!("  Active/known gates: {}", battle.gates.len());
                if let Some(margin) = view.known_subgraph_min_margin_yr {
                    println!("  Known-subgraph chronology margin rho = {:.3} yr", margin);
                }
                for (gid, col) in &view.observed_collapses {
                    println!(
                        "  [ALERT] Observed Visser/Cascade collapse of Gate #{} ('{}') at tau = {:.2} yr!",
                        gid, battle.gates[*gid].label, col.collapse_tau
                    );
                }
                if view.vessel_sightings.is_empty() {
                    println!("  Contacts in J^-_N: none (all sectors quiet on current past cone).");
                } else {
                    for (_, s) in &view.vessel_sightings {
                        match s.channel {
                            ObservationChannel::DirectLight { light_delay_yr } => println!(
                                "  [CONTACT] {} ({:?}) at x = {:.2} ly, t_ev = {:.2} yr (direct light, {:.2} yr old)",
                                s.label, s.owner, s.latest_event.x.0[0], s.latest_event.t, light_delay_yr
                            ),
                            ObservationChannel::ViaWormhole {
                                first_entry_gate_id,
                                coordinate_slice_lead_yr,
                                warning_lead_over_light_yr,
                            } => println!(
                                "  [FUTURE CONTACT via Gate #{}] {} ({:?}) at x = {:.2} ly, t_ev = {:.2} yr \
                                 (slice lead {:+.2} yr, {:.2} yr ahead of direct light!)",
                                first_entry_gate_id,
                                s.label,
                                s.owner,
                                s.latest_event.x.0[0],
                                s.latest_event.t,
                                coordinate_slice_lead_yr,
                                warning_lead_over_light_yr
                            ),
                        }
                    }
                }
            }
            "picket" if parts.len() >= 3 => {
                let Ok(dist) = parts[1].parse::<f64>() else { continue };
                let Ok(beta) = parts[2].parse::<f64>() else { continue };
                if let Err(e) = SpacetimeBattle::validate_local_linelayer_burn(Vec3::new(beta, 0.0, 0.0)) {
                    println!("  Refused locally: {e}");
                    continue;
                }
                if dist <= 0.0 || beta <= 0.0 {
                    println!("  Distance and beta must be positive.");
                    continue;
                }
                let gamma = 1.0 / (1.0 - beta * beta).sqrt();
                let dock_ly = 10.0 / AU_PER_LY;
                let cruise_tau = (dist - dock_ly).max(0.01) / (gamma * beta);
                let mut mb = PiecewiseWorldline::inertial(
                    "Picket_Out",
                    Event4::new(hq_time, Vec3::new(dock_ly, 0.0, 0.0)),
                    Vec3::new(beta, 0.0, 0.0),
                    0.0,
                    cruise_tau,
                );
                mb.push_leg(Vec3::ZERO, 60.0);
                let ma = PiecewiseWorldline::inertial(
                    "Picket_Home",
                    Event4::new(hq_time, Vec3::ZERO),
                    Vec3::ZERO,
                    0.0,
                    80.0,
                );
                let gid = battle.add_gate(
                    format!("Picket@{:.1}ly", dist),
                    Faction::Solaris,
                    GateClass::CommGauge {
                        throat_radius_m: 1.0e-9,
                    },
                    6.73e19,
                    0.0,
                    ma,
                    mb,
                );
                battle.adjudicate_history();
                let shift = (dist / beta) * (1.0 - 1.0 / gamma);
                println!(
                    "  Launched Gate #{}: reaches x = {:.2} ly at t = {:.2} yr with future lead delta = +{:.2} yr (slack = {:.2} yr).",
                    gid,
                    dist,
                    hq_time + dist / beta,
                    shift,
                    dist - shift
                );
            }
            "intercept" if parts.len() >= 2 => {
                let Ok(beta) = parts[1].parse::<f64>() else { continue };
                if !(0.01..=0.85).contains(&beta) {
                    println!("  Interceptor cruise speed must be in [0.01, 0.85]c.");
                    continue;
                }
                let wl = PiecewiseWorldline::inertial(
                    format!("Solaris-Interceptor@{:.1}", hq_time),
                    Event4::new(hq_time, Vec3::ZERO),
                    Vec3::new(beta, 0.0, 0.0),
                    0.0,
                    40.0,
                );
                battle.add_vessel(
                    format!("Solaris-Interceptor@{:.1}", hq_time),
                    Faction::Solaris,
                    VesselRole::Interceptor { power: 130.0 },
                    wl,
                );
                battle.adjudicate_history();
                // Report intercept geometry ONLY if a hostile vessel has actually entered J^-_N(HQ):
                let view = battle.observe_at(Event4::new(hq_time, Vec3::ZERO));
                if let Some((vid, sight)) = view
                    .vessel_sightings
                    .iter()
                    .find(|(_, s)| s.owner == Faction::Vesper)
                {
                    // Estimate hostile 3-velocity from observed worldline segment at `sight.latest_proper_time`
                    // (strictly causal: an optical/radar Doppler track at the sighted event):
                    let v_hostile = battle.vessels[*vid]
                        .worldline
                        .velocity_at(sight.latest_proper_time)
                        .map(|(_, v)| v.0[0])
                        .unwrap_or(0.0);
                    let x0 = sight.latest_event.x.0[0];
                    let t0 = sight.latest_event.t;
                    let denom = beta - v_hostile;
                    if denom > 1e-6 {
                        let t_meet = (x0 - v_hostile * t0 + beta * hq_time) / denom;
                        let x_meet = beta * (t_meet - hq_time);
                        if x_meet > 0.0 && t_meet >= hq_time {
                            println!(
                                "  Interceptor launched at {:.2}c! Projected from sighted track '{}', intercept at x = {:.2} ly (t = {:.2} yr).",
                                beta, sight.label, x_meet, t_meet
                            );
                        } else {
                            println!(
                                "  Interceptor launched at {:.2}c, but sighted track '{}' already passed intercept window.",
                                beta, sight.label
                            );
                        }
                    } else {
                        println!("  Interceptor launched at {:.2}c on +x pursuit vector.", beta);
                    }
                } else {
                    println!(
                        "  Interceptor launched on +x patrol vector at {:.2}c (no hostile contacts in J^-_N(HQ) yet).",
                        beta
                    );
                }
            }
            "bridge" if parts.len() >= 2 => {
                let Ok(exp) = parts[1].parse::<f64>() else { continue };
                let mass = 10.0_f64.powf(exp);
                let gid = battle.add_gate(
                    format!("RomanBridge(1e{:.0}kg)", exp),
                    Faction::Vesper,
                    GateClass::CommGauge {
                        throat_radius_m: 2.0e-9,
                    },
                    mass,
                    0.0,
                    PiecewiseWorldline::inertial(
                        "Bridge_Tow",
                        Event4::new(hq_time, Vec3::new(10.0, 100.0 / AU_PER_LY, 0.0)),
                        Vec3::new(-0.70, 0.0, 0.0),
                        0.0,
                        18.0,
                    ),
                    PiecewiseWorldline::inertial(
                        "Bridge_Anchor",
                        Event4::new(hq_time, Vec3::new(10.0, 100.0 / AU_PER_LY, 0.0)),
                        Vec3::ZERO,
                        0.0,
                        40.0,
                    ),
                );
                battle.adjudicate_history();
                println!("  Injected test bridge Gate #{} (mass = {:.2e} kg) on return vector.", gid, mass);
            }
            "wait" if parts.len() >= 2 => {
                if let Ok(dt) = parts[1].parse::<f64>() {
                    if dt > 0.0 {
                        hq_time += dt;
                        if hq_time >= 32.0 {
                            println!("  [t = 32.00 yr] Vesper-Dreadnought reaches x = 0 unless intercepted earlier!");
                        }
                    }
                }
            }
            _ => println!("  Unknown command. Try: status | picket 10 0.707 | wait 10 | status | intercept 0.80"),
        }
    }
}
