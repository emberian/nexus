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
use std::time::Instant;

fn main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut relays = usize::MAX;
    let mut fair = true;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "report" => {}
            "--relays" => {
                i += 1;
                relays = args.get(i).and_then(|s| s.parse().ok()).ok_or("--relays N")?;
            }
            "--no-fair" => fair = false,
            other => return Err(format!("unknown argument {other}")),
        }
        i += 1;
    }
    let mut stars = catalog(Cohort::Terragen)?;
    stars.truncate(relays.min(stars.len()));
    println!(
        "Terragen cohort: {} relays, {} trunks, outermost {:.2} ly",
        stars.len(),
        stars.len() * (stars.len() - 1) / 2,
        stars.last().unwrap().pos_ly.norm()
    );
    auction_examples(&stars)?;
    for (label, router, radius) in [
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
    ] {
        println!("\n=== {label} ===");
        report(&stars, router, radius, fair && radius > 0.0)?;
    }
    Ok(())
}

fn names(stars: &[Star], c: &Cut) -> String {
    c.relays.iter().map(|&r| stars[r].name.as_str()).collect::<Vec<_>>().join(" > ")
}

fn quantile(sorted: &[f64], q: f64) -> f64 {
    sorted[((sorted.len() - 1) as f64 * q).round() as usize]
}

fn report(stars: &[Star], router: CalibrationRouter, radius: f64, fair: bool) -> Result<(), String> {
    let n = stars.len();
    let tables = mesh_tables(stars, router, None)?;
    let mesh = Mesh::from_tables(&tables)?;
    let m = mesh.trunks();
    let length: Vec<f64> = (0..m)
        .map(|e| {
            let (a, b) = mesh.ends(e);
            tables.length[a * n + b].max(tables.length[b * n + a])
        })
        .collect();
    let turns: Vec<f64> = tables.turn.iter().copied().filter(|t| t.is_finite()).collect();
    println!(
        "turn times {:.6} .. {:.6} yr; direction asymmetry discarded by symmetrizing: {:.3e} relative",
        turns.iter().copied().fold(f64::INFINITY, f64::min),
        turns.iter().copied().fold(0.0, f64::max),
        mesh.turn_asymmetry
    );

    // 1. Uniform velocity standard: the largest common velocity error, exactly.
    let clock = Instant::now();
    let (t, tight, calls) = max_uniform(&mesh, &length, 1e-10);
    println!(
        "uniform velocity standard (first order, exact over all closed trails): {:.9e} c = {:.6} km/s",
        t,
        t * KM_S_PER_C
    );
    println!(
        "  tight trail ({} trunks, slack {:.6} yr): {}",
        tight.trunks.len(),
        tight.slack,
        names(stars, &tight)
    );
    println!("  {calls} matching-oracle calls, {:.1} s", clock.elapsed().as_secs_f64());
    let cal = all_cycle_calibration(stars, router)?;
    println!(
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
        let sep = oracle.separate(&eps, 1e-10);
        println!(
            "  exact loss at {:.6} km/s ({} of the two directions): certified safe = {}, violated trails = {}",
            v * KM_S_PER_C,
            if upper { "larger" } else { "smaller" },
            sep.certified_safe,
            sep.cuts.len()
        );
    }

    // 2. Proportional fairness against the uniform standard.
    let uniform_velocity: Vec<f64> = vec![t * KM_S_PER_C; m];
    let stats = |label: &str, velocity: &[f64]| {
        let mut v = velocity.to_vec();
        v.sort_by(f64::total_cmp);
        let geo = (v.iter().map(|x| x.ln()).sum::<f64>() / v.len() as f64).exp();
        println!(
            "  {label}: velocity tolerance km/s min {:.4}  q1 {:.4}  median {:.4}  q3 {:.4}  max {:.3}  geometric mean {:.4}",
            v[0],
            quantile(&v, 0.25),
            quantile(&v, 0.5),
            quantile(&v, 0.75),
            v[v.len() - 1],
            geo
        );
        geo
    };
    println!("allocations (velocity tolerance = time tolerance / chord):");
    let g0 = stats("uniform velocity standard", &uniform_velocity);
    if matches!(router, CalibrationRouter::Constant { .. }) {
        // Closed form by symmetry (EXCHANGE.md, Proposition 6): one turn each.
        let hop = turns[0];
        let v: Vec<f64> = length.iter().map(|l| hop / l * KM_S_PER_C).collect();
        let g = stats("proportional-fair (one turn each, closed form)", &v);
        println!("  geometric-mean gain over the uniform standard: {:.3}x", g / g0);
    } else if fair {
        let clock = Instant::now();
        let weights = vec![1.0; m];
        let a = allocate(
            &mesh,
            Objective::Log(&weights),
            Options { verbose: true, ..Options::default() },
        )?;
        let v: Vec<f64> = (0..m).map(|e| a.eps[e] / length[e] * KM_S_PER_C).collect();
        let g = stats("proportional-fair (cutting planes)", &v);
        println!("  geometric-mean gain over the uniform standard: {:.3}x", g / g0);
        let mut days: Vec<f64> = a.eps.iter().map(|e| e * 365.25).collect();
        days.sort_by(f64::total_cmp);
        println!(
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
            .filter(|p| p.0 > 1e-6 * top)
            .collect();
        priced.sort_by(|x, y| y.0.total_cmp(&x.0));
        let mut by_len = std::collections::BTreeMap::new();
        for (_, c) in &priced {
            *by_len.entry(c.trunks.len()).or_insert(0usize) += 1;
        }
        println!(
            "  {} rounds, {} trails generated, {} carry a price; by trunk count {:?}; certified safe = {}; {:.1} s",
            a.rounds,
            a.cuts.len(),
            priced.len(),
            by_len,
            a.certified_safe,
            clock.elapsed().as_secs_f64()
        );
        let rent: f64 = priced.iter().map(|(p, c)| p * c.slack).sum();
        println!("  slack rent sum(price * slack) = {:.3} (equals the number of trunks, {m}, at the optimum)", rent);
        for (p, c) in priced.iter().take(5) {
            println!("  price {:.2}/yr on slack {:.6} yr: {}", p, c.slack, names(stars, c));
        }
    }

    // 3. The calendar: what uncoordinated forges would have to re-time.
    println!("calendar fits (total re-timing in yr; trunks still needing any):");
    let ends = |e: usize| -> (Star, Star) {
        let (a, b) = mesh.ends(e);
        if radius > 0.0 {
            (
                port_star(&stars[a], b - 1, n - 1, radius),
                port_star(&stars[b], a, n - 1, radius),
            )
        } else {
            (stars[a].clone(), stars[b].clone())
        }
    };
    let identity: Vec<Vec<f64>> = (0..n)
        .map(|i| (1..n).map(|c| if c == i { 1.0 } else { 0.0 }).collect())
        .collect();
    let frame: Vec<Vec<f64>> = stars.iter().map(|s| s.pos_ly.0.to_vec()).collect();
    for (label, convention) in [
        ("source-star rest frame", SyncConvention::LocalStarRest { forge_at_src: true }),
        ("pair-mean frame", SyncConvention::LocalBarycentricPairMean),
    ] {
        let z: Vec<f64> = (0..m)
            .map(|e| {
                let (a, b) = ends(e);
                commissioned_offset(&a, &b, 0.0, convention)
            })
            .collect::<Result<_, _>>()?;
        let show = |what: &str, retime: &[f64]| {
            let total: f64 = retime.iter().sum();
            let worst = retime.iter().copied().fold(0.0, f64::max);
            let needing = retime.iter().filter(|&&r| r > 1e-7).count();
            println!("  {label}, {what}: total {total:.3} yr, worst {worst:.4} yr, {needing} of {m} trunks");
        };
        let imperial: Vec<f64> = z.iter().map(|v| v.abs()).collect();
        show("heliocentric calendar, no tolerance", &imperial);
        let opt = Options::default();
        let rigid = calendar_fit(&mesh, &z, &frame, false, opt)?;
        show("best single rest frame, no tolerance", &rigid.retime);
        let free = calendar_fit(&mesh, &z, &identity, false, opt)?;
        show("best calendar (one potential per relay), no tolerance", &free.retime);
        let clock = Instant::now();
        let traded = calendar_fit(&mesh, &z, &identity, true, opt)?;
        show("best calendar with traded tolerance", &traded.retime);
        println!(
            "    ({} rounds, {:.1} s; largest |calendar step| between two relays {:.4} yr)",
            traded.rounds,
            clock.elapsed().as_secs_f64(),
            (0..m)
                .map(|e| {
                    let (a, b) = mesh.ends(e);
                    (traded.psi[b] - traded.psi[a]).abs()
                })
                .fold(0.0, f64::max)
        );
    }
    Ok(())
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

    let k = 6.min(stars.len());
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
