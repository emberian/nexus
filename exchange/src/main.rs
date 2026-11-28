//! `nexus-exchange report [--relays N] [--no-fair]`: the tolerance exchange on the
//! HYG/Gaia Terragen cohort. Prints every number quoted in EXCHANGE.md.

use nexus::galaxy::{
    all_cycle_calibration, catalog, commissioned_offset, mesh_tables, port_star,
    CalibrationRouter, Cohort, Star, SyncConvention, CLUSTER_RADIUS_LY, KM_S_PER_C,
    MIN_MOUTH_HOP_LY,
};
use nexus_exchange::{
    allocate, blocking_coalition, calendar_fit, max_uniform, vcg, Cut, Mesh, Objective, Options,
    Oracle,
};
use std::fmt::Write as _;
use std::time::Instant;

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut relays = usize::MAX;
    let mut fair = true;
    let mut exact = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "report" => {}
            "--relays" => {
                i += 1;
                relays = args.get(i).and_then(|s| s.parse().ok()).ok_or("--relays N")?;
            }
            "--no-fair" => fair = false,
            // Separate with the matching oracle in every round (exact optimum), or only
            // scan triangles and quadrilaterals and let the oracle certify the final point.
            "--exact" => exact = Some(true),
            "--bracket" => exact = Some(false),
            other => return Err(format!("unknown argument {other}")),
        }
        i += 1;
    }
    let mut stars = catalog(Cohort::Terragen)?;
    stars.truncate(relays.min(stars.len()));
    let exact = exact.unwrap_or(stars.len() <= 40);
    println!(
        "Terragen cohort: {} relays, {} trunks, outermost {:.2} ly; separation: {}",
        stars.len(),
        stars.len() * (stars.len() - 1) / 2,
        stars.last().unwrap().pos_ly.norm(),
        if exact { "matching oracle every round" } else { "triangles and quadrilaterals, oracle certifies the final point" }
    );
    auction_examples(&stars)?;
    let stars = &stars;
    let jobs: Vec<(&str, CalibrationRouter, f64)> = vec![
        (
            "constant 1,382 AU/c turn",
            CalibrationRouter::Constant { hop_yr: MIN_MOUTH_HOP_LY },
            0.0,
        ),
        (
            "125-port golden-spiral shell, radius 0.09 ly",
            CalibrationRouter::GoldenShell { radius_ly: CLUSTER_RADIUS_LY },
            CLUSTER_RADIUS_LY,
        ),
    ];
    // Independent pieces run on their own threads; each returns its text.
    let sections: Vec<Vec<Result<String, String>>> = std::thread::scope(|scope| {
        let handles: Vec<Vec<_>> = jobs
            .iter()
            .map(|&(_, router, radius)| {
                let mut h = vec![scope.spawn(move || uniform_task(stars, router))];
                if fair {
                    h.push(scope.spawn(move || fair_task(stars, router, exact)));
                }
                for pair_mean in [false, true] {
                    h.push(scope.spawn(move || calendar_task(stars, router, radius, pair_mean, exact)));
                }
                h
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.into_iter().map(|t| t.join().unwrap()).collect())
            .collect()
    });
    for ((label, _, _), texts) in jobs.iter().zip(sections) {
        println!("\n=== {label} ===");
        for t in texts {
            match t {
                Ok(t) => print!("{t}"),
                Err(e) => println!("FAILED: {e}"),
            }
        }
    }
    Ok(())
}

fn names(stars: &[Star], c: &Cut) -> String {
    c.relays.iter().map(|&r| stars[r].name.as_str()).collect::<Vec<_>>().join(" > ")
}

fn quantile(sorted: &[f64], q: f64) -> f64 {
    sorted[((sorted.len() - 1) as f64 * q).round() as usize]
}

struct Setup {
    mesh: Mesh,
    tables: nexus::galaxy::MeshTables,
    length: Vec<f64>,
}

fn setup(stars: &[Star], router: CalibrationRouter) -> Result<Setup, String> {
    let n = stars.len();
    let tables = mesh_tables(stars, router, None)?;
    let mesh = Mesh::from_tables(&tables)?;
    let length = (0..mesh.trunks())
        .map(|e| {
            let (a, b) = mesh.ends(e);
            tables.length[a * n + b].max(tables.length[b * n + a])
        })
        .collect();
    Ok(Setup { mesh, tables, length })
}

fn velocity_stats(out: &mut String, label: &str, velocity: &[f64]) -> f64 {
    let mut v = velocity.to_vec();
    v.sort_by(f64::total_cmp);
    let geo = (v.iter().map(|x| x.ln()).sum::<f64>() / v.len() as f64).exp();
    let _ = writeln!(
        out,
        "  {label}: velocity tolerance km/s min {:.4}  q1 {:.4}  median {:.4}  q3 {:.4}  max {:.3}  geometric mean {:.4}",
        v[0],
        quantile(&v, 0.25),
        quantile(&v, 0.5),
        quantile(&v, 0.75),
        v[v.len() - 1],
        geo
    );
    geo
}

/// The largest common velocity error, exactly, against the walk relaxation of `galaxy`.
fn uniform_task(stars: &[Star], router: CalibrationRouter) -> Result<String, String> {
    let n = stars.len();
    let Setup { mesh, tables, length } = setup(stars, router)?;
    let m = mesh.trunks();
    let mut out = String::new();
    let turns: Vec<f64> = tables.turn.iter().copied().filter(|t| t.is_finite()).collect();
    let _ = writeln!(
        out,
        "turn times {:.6} .. {:.6} yr; direction asymmetry discarded by symmetrizing: {:.3e} relative",
        turns.iter().copied().fold(f64::INFINITY, f64::min),
        turns.iter().copied().fold(0.0, f64::max),
        mesh.turn_asymmetry
    );
    let clock = Instant::now();
    let (t, tight, calls) = max_uniform(&mesh, &length, 1e-12);
    let _ = writeln!(
        out,
        "uniform velocity standard (first order, exact over all closed trails): {:.9e} c = {:.6} km/s",
        t,
        t * KM_S_PER_C
    );
    let _ = writeln!(
        out,
        "  tight trail ({} trunks, slack {:.6} yr): {}",
        tight.trunks.len(),
        tight.slack,
        names(stars, &tight)
    );
    let _ = writeln!(out, "  {calls} matching-oracle calls, {:.1} s", clock.elapsed().as_secs_f64());
    let cal = all_cycle_calibration(stars, router)?;
    let _ = writeln!(
        out,
        "  galaxy::all_cycle_calibration independent_safe_beta: {:.9e} c = {:.6} km/s (walk relaxation); witness {:?} at {:.6} km/s",
        cal.independent_safe_beta,
        cal.independent_safe_beta * KM_S_PER_C,
        cal.independent_witness.as_ref().map(|w| w.cycle.clone()),
        cal.independent_witness.as_ref().map_or(f64::NAN, |w| w.beta * KM_S_PER_C),
    );
    // Bracket with the exact relativistic loss of galaxy::mesh_tables on both sides.
    let eta = 5e-4;
    let mut oracle = Oracle::new(&mesh);
    for (v, upper) in [(t * (1.0 - eta), true), (t * (1.0 + eta), false)] {
        let loss = mesh_tables(stars, router, Some(v))?.independent_loss.unwrap();
        let eps: Vec<f64> = (0..m)
            .map(|e| {
                let (a, b) = mesh.ends(e);
                let (f, r) = (loss[a * n + b], loss[b * n + a]);
                if upper { f.max(r) } else { f.min(r) }
            })
            .collect();
        let sep = oracle.separate(&eps, 0.0);
        let _ = writeln!(
            out,
            "  exact loss at {:.6} km/s ({} of the two directions): certified safe = {}, violated trails = {}",
            v * KM_S_PER_C,
            if upper { "larger" } else { "smaller" },
            sep.certified_safe,
            sep.cuts.len()
        );
    }
    let _ = writeln!(out, "allocations (velocity tolerance = time tolerance / chord):");
    let g0 = velocity_stats(&mut out, "uniform velocity standard", &vec![t * KM_S_PER_C; m]);
    if matches!(router, CalibrationRouter::Constant { .. }) {
        // Closed form by symmetry (EXCHANGE.md, Proposition 4): one turn each.
        let v: Vec<f64> = length.iter().map(|l| turns[0] / l * KM_S_PER_C).collect();
        let g = velocity_stats(&mut out, "proportional-fair (one turn each, closed form)", &v);
        let _ = writeln!(out, "  geometric-mean gain over the uniform standard: {:.3}x", g / g0);
    } else {
        let _ = writeln!(out, "  (geometric mean of the uniform standard: {g0:.4} km/s)");
    }
    Ok(out)
}

fn options(exact: bool) -> Options {
    if exact {
        Options { tol: 1e-3, shrink: 2e-3, oracle: true, verbose: true, ..Options::default() }
    } else {
        Options { tol: 1e-3, shrink: 1e-2, oracle: false, verbose: true, ..Options::default() }
    }
}

/// Proportional fairness on a mesh with unequal turns.
fn fair_task(stars: &[Star], router: CalibrationRouter, exact: bool) -> Result<String, String> {
    if matches!(router, CalibrationRouter::Constant { .. }) {
        return Ok(String::new());
    }
    let Setup { mesh, length, .. } = setup(stars, router)?;
    let m = mesh.trunks();
    let mut out = String::new();
    let clock = Instant::now();
    let weights = vec![1.0; m];
    let opt = options(exact);
    let a = allocate(&mesh, Objective::Log(&weights), opt)?;
    let v: Vec<f64> = (0..m).map(|e| a.eps[e] / length[e] * KM_S_PER_C).collect();
    velocity_stats(&mut out, "proportional-fair (cutting planes)", &v);
    // Scaling the polytope by f shifts the optimum of sum ln by m ln f exactly, so this
    // bounds the true optimum (over the trails separated: all of them with --exact).
    let bound = a.objective - m as f64 * (1.0 - opt.shrink).ln();
    let _ = writeln!(
        out,
        "  sum of ln(tolerance): returned point {:.4}, upper bound {:.4}; per-trunk geometric gap {:.4}%",
        a.objective,
        bound,
        100.0 * (((bound - a.objective) / m as f64).exp() - 1.0)
    );
    let mut days: Vec<f64> = a.eps.iter().map(|e| e * 365.25).collect();
    days.sort_by(f64::total_cmp);
    let _ = writeln!(
        out,
        "  time tolerance in days: min {:.3}  median {:.3}  max {:.3}",
        days[0],
        quantile(&days, 0.5),
        days[m - 1]
    );
    let top = a.price.iter().copied().fold(0.0, f64::max);
    let mut priced: Vec<(f64, &Cut)> = a
        .price
        .iter()
        .copied()
        .zip(&a.cuts)
        .filter(|p| p.0 > 1e-4 * top)
        .collect();
    priced.sort_by(|x, y| y.0.total_cmp(&x.0));
    let mut by_len = std::collections::BTreeMap::new();
    for (_, c) in &priced {
        *by_len.entry(c.trunks.len()).or_insert(0usize) += 1;
    }
    let _ = writeln!(
        out,
        "  {} rounds, {} trails generated, {} carry a price; by trunk count {:?}; returned point certified safe by the oracle = {}; {:.1} s",
        a.rounds,
        a.cuts.len(),
        priced.len(),
        by_len,
        a.certified_safe,
        clock.elapsed().as_secs_f64()
    );
    let rent: f64 = a.price.iter().zip(&a.cuts).map(|(p, c)| p * c.slack).sum();
    let _ = writeln!(out, "  slack rent sum(price * slack) = {rent:.2} (the number of trunks is {m})");
    for (p, c) in priced.iter().take(5) {
        let _ = writeln!(out, "  price {:.2}/yr on slack {:.6} yr: {}", p, c.slack, names(stars, c));
    }
    Ok(out)
}

/// What uncoordinated forges would have to re-time under each calendar.
fn calendar_task(
    stars: &[Star],
    router: CalibrationRouter,
    radius: f64,
    pair_mean: bool,
    exact: bool,
) -> Result<String, String> {
    let n = stars.len();
    let Setup { mesh, .. } = setup(stars, router)?;
    let m = mesh.trunks();
    let mut out = String::new();
    let (label, convention) = if pair_mean {
        ("pair-mean frame", SyncConvention::LocalBarycentricPairMean)
    } else {
        ("source-star rest frame", SyncConvention::LocalStarRest { forge_at_src: true })
    };
    let _ = writeln!(out, "calendar fits for forges that zero offsets in the {label} (re-timing in yr):");
    let z: Vec<f64> = (0..m)
        .map(|e| {
            let (a, b) = mesh.ends(e);
            if radius > 0.0 {
                commissioned_offset(
                    &port_star(&stars[a], b - 1, n - 1, radius),
                    &port_star(&stars[b], a, n - 1, radius),
                    0.0,
                    convention,
                )
            } else {
                commissioned_offset(&stars[a], &stars[b], 0.0, convention)
            }
        })
        .collect::<Result<_, _>>()?;
    let mut show = |what: &str, retime: &[f64]| {
        let total: f64 = retime.iter().sum();
        let worst = retime.iter().copied().fold(0.0, f64::max);
        let needing = retime.iter().filter(|&&r| r > 1e-7).count();
        let _ = writeln!(out, "  {what}: total {total:.3}, worst {worst:.4}, {needing} of {m} trunks need any");
    };
    let identity: Vec<Vec<f64>> = (0..n)
        .map(|i| (1..n).map(|c| if c == i { 1.0 } else { 0.0 }).collect())
        .collect();
    let frame: Vec<Vec<f64>> = stars.iter().map(|s| s.pos_ly.0.to_vec()).collect();
    show("heliocentric calendar, no tolerance", &z.iter().map(|v| v.abs()).collect::<Vec<_>>());
    let plain = Options::default();
    show("best single rest frame, no tolerance", &calendar_fit(&mesh, &z, &frame, false, plain)?.retime);
    show("best calendar (one potential per relay), no tolerance", &calendar_fit(&mesh, &z, &identity, false, plain)?.retime);
    let clock = Instant::now();
    let traded = calendar_fit(&mesh, &z, &identity, true, Options { verbose: false, ..options(exact) })?;
    show("best calendar with traded tolerance", &traded.retime);
    let step = (0..m)
        .map(|e| {
            let (a, b) = mesh.ends(e);
            (traded.psi[b] - traded.psi[a]).abs()
        })
        .fold(0.0, f64::max);
    let _ = writeln!(
        out,
        "    ({} rounds, {:.1} s; tolerances certified safe by the oracle = {:?}; largest calendar step between two relays {:.4} yr)",
        traded.rounds,
        clock.elapsed().as_secs_f64(),
        traded.certified_safe,
        step
    );
    Ok(out)
}

fn auction_examples(stars: &[Star]) -> Result<(), String> {
    let opt = Options::default();
    println!("\n=== VCG on K4 with unit turns (X on two triangles, Y and Z on one each) ===");
    let mesh = Mesh::uniform(4, 1.0)?;
    let (x, y, z) = (mesh.trunk(0, 1), mesh.trunk(1, 2), mesh.trunk(0, 3));
    let mut value = vec![0.0; 6];
    let mut cap = vec![0.0; 6];
    for (e, v) in [(x, 1.0), (y, 0.6), (z, 0.6)] {
        value[e] = v;
        cap[e] = 10.0;
    }
    let out = vcg(&mesh, &value, &cap, opt)?;
    println!(
        "welfare {:.4}; tolerances X {:.4} Y {:.4} Z {:.4}; payments X {:.4} Y {:.4} Z {:.4}; revenue {:.4}",
        out.welfare,
        out.eps[x],
        out.eps[y],
        out.eps[z],
        out.payment[x],
        out.payment[y],
        out.payment[z],
        out.payment.iter().sum::<f64>()
    );
    println!("blocking coalition with the seller: {:?}", blocking_coalition(&mesh, &value, &cap, &out, opt)?);

    let k = 5.min(stars.len());
    println!("\n=== VCG on the {k} nearest Terragen relays, shell ports, values 0.5..1.5 per year of tolerance ===");
    let tables = mesh_tables(
        &stars[..k],
        CalibrationRouter::GoldenShell { radius_ly: CLUSTER_RADIUS_LY },
        None,
    )?;
    let mesh = Mesh::from_tables(&tables)?;
    let m = mesh.trunks();
    let mut seed = 20261128u64;
    let value: Vec<f64> = (0..m)
        .map(|_| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            0.5 + ((seed >> 11) as f64) / ((1u64 << 53) as f64)
        })
        .collect();
    let cap = vec![10.0; m];
    let out = vcg(&mesh, &value, &cap, opt)?;
    let revenue: f64 = out.payment.iter().sum();
    let winners = out.eps.iter().filter(|&&e| e > 1e-6).count();
    println!(
        "welfare {:.5}; revenue {:.5} ({:.1}% of welfare); {winners} of {m} trunks hold tolerance",
        out.welfare,
        revenue,
        100.0 * revenue / out.welfare
    );
    match blocking_coalition(&mesh, &value, &cap, &out, opt)? {
        Some((members, gain)) => println!(
            "outside the core: the seller with trunks {:?} gains {:.5} ({:.2}% of welfare) by leaving",
            members.iter().map(|&e| mesh.ends(e)).collect::<Vec<_>>(),
            gain,
            100.0 * gain / out.welfare
        ),
        None => println!("in the core"),
    }
    Ok(())
}
