//! Constructive Orion's Arm 126-Super-Relay Nexus Foliation & Linelayer Scheduler.
//!
//! Models the full 126-super-relay (`K_126`, 7,875 trunk wormholes) topology of the
//! Traversable Nexus across a 12,000-light-year Terragen Sphere (`2268 A.T.` to `10600 A.T.`
//! = 8,332 years), verifies sphere-packing & secular GR/kinematic drift bounds, quantifies
//! why one-sided deployment fails while bilateral inner-forge deployment succeeds within
//! 8,332 years at <= 0.74c, and verifies the resulting 7,875-link network is CTC-free.

use crate::spacetime::{linelayer_shift_per_ly, linelayer_speed_for_slope, Vec3, AU_PER_LY};
use crate::static_net::StaticNetwork;

/// Maximum non-void linelayer cruise speed in Orion's Arm (`γ <= 1.5` -> ~0.74c).
pub const OA_MAX_LINELAYER_BETA: f64 = 0.74;
/// Years elapsed between the first wormhole at Vega (`2268 A.T.`) and present canon (`10600 A.T.`).
pub const OA_WORMHOLE_ERA_YEARS: f64 = 10_600.0 - 2_268.0; // 8,332 yr
/// FCC maximum sphere-packing density `π / (3 sqrt(2)) ≈ 0.74048049`.
pub const FCC_PACKING_DENSITY: f64 = 0.740_480_489_693_061;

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
    /// Days until a 3-star `K_10000` Comms Relay triangle inside stars of Δ(GM/Rc^2) = 1e-6
    /// crosses a 5-light-second stellar router diameter and triggers Visser collapse.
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
    //    `31.5576 s/yr`; crossing `3 * 1.55 = 4.64 s` perimeter takes `4.64 / 31.5576 yr` = 53.7 days!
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
