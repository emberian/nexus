//! The Wormhole Exchange: allocation and pricing of chronology slack.
//!
//! Model (EXCHANGE.md has the statements and proofs). A routed mesh has relays
//! `0..n`, one trunk per unordered pair, and at relay `h` a port per trunk. A
//! traveller arriving from `a` and leaving toward `b` spends `turn(a,h,b)` of
//! proper time between the two ports. Every trunk is commissioned on a common
//! calendar; trunk `e` is allowed to miss its calendar offset by at most
//! `eps[e]` in either direction. The box of tolerances is safe when no choice
//! of misses inside it lets any itinerary return before it left.
//!
//! With turn times symmetric in the two neighbours, the box is safe exactly
//! when every closed trail C (distinct trunks) has
//! `sum_{e in C} eps[e] <= sum of the turns of C`. That is the statement that
//! the trunk pairing of ports is a minimum-weight perfect matching, so one
//! min-weight T-join (`fusion-blossom`) decides it and returns violated trails.

use std::collections::HashSet;

use clarabel::algebra::CscMatrix;
use clarabel::solver::{
    DefaultSettings, DefaultSolver, IPSolver, SolverStatus, SupportedConeT,
};
use fusion_blossom::mwpm_solver::{PrimalDualSolver, SolverSerial};
use fusion_blossom::util::{SolverInitializer, SyndromePattern, Weight};

/// Integer weight per year for the matching oracle (weights are doubled to stay even).
const SCALE: f64 = 1e11;

#[derive(Clone, Debug)]
pub struct Mesh {
    pub n: usize,
    turn: Vec<f64>,
    ends: Vec<(usize, usize)>,
    /// Largest relative difference between the two directions of one turn that
    /// symmetrization (taking the smaller) discarded.
    pub turn_asymmetry: f64,
}

/// A closed trail: `relays[i] -> relays[i+1]` are distinct trunks, closing to the first.
#[derive(Clone, Debug, PartialEq)]
pub struct Cut {
    pub relays: Vec<usize>,
    pub trunks: Vec<usize>,
    /// Sum of the turn times along the trail, in yr.
    pub slack: f64,
}

impl Mesh {
    pub fn new(n: usize, turn: impl Fn(usize, usize, usize) -> f64) -> Result<Self, String> {
        if n < 3 {
            return Err("a mesh needs at least three relays".into());
        }
        let mut sym = vec![f64::INFINITY; n * n * n];
        let mut asym = 0.0_f64;
        for a in 0..n {
            for h in 0..n {
                for b in 0..n {
                    if a == h || b == h || a == b {
                        continue;
                    }
                    let (f, r) = (turn(a, h, b), turn(b, h, a));
                    if !(f.is_finite() && r.is_finite() && f > 0.0 && r > 0.0) {
                        return Err("turn times must be positive and finite".into());
                    }
                    let lo = f.min(r);
                    asym = asym.max((f - r).abs() / lo);
                    sym[(a * n + h) * n + b] = lo;
                }
            }
        }
        let mut ends = Vec::with_capacity(n * (n - 1) / 2);
        for b in 1..n {
            for a in 0..b {
                ends.push((a, b));
            }
        }
        Ok(Self {
            n,
            turn: sym,
            ends,
            turn_asymmetry: asym,
        })
    }

    pub fn uniform(n: usize, hop: f64) -> Result<Self, String> {
        Self::new(n, |_, _, _| hop)
    }

    pub fn from_tables(t: &nexus::galaxy::MeshTables) -> Result<Self, String> {
        let n = t.n;
        Self::new(n, |a, h, b| t.turn[(a * n + h) * n + b])
    }

    pub fn trunks(&self) -> usize {
        self.ends.len()
    }

    pub fn trunk(&self, a: usize, b: usize) -> usize {
        let (lo, hi) = (a.min(b), a.max(b));
        hi * (hi - 1) / 2 + lo
    }

    pub fn ends(&self, e: usize) -> (usize, usize) {
        self.ends[e]
    }

    pub fn turn(&self, a: usize, h: usize, b: usize) -> f64 {
        self.turn[(a * self.n + h) * self.n + b]
    }

    /// Build the cut of a closed relay walk; `None` unless its trunks are distinct.
    pub fn cut(&self, relays: &[usize]) -> Option<Cut> {
        let k = relays.len();
        if k < 3 {
            return None;
        }
        let mut trunks = Vec::with_capacity(k);
        let mut slack = 0.0;
        for i in 0..k {
            let (a, h, b) = (relays[(i + k - 1) % k], relays[i], relays[(i + 1) % k]);
            if a == h || h == b || a == b {
                return None;
            }
            trunks.push(self.trunk(h, b));
            slack += self.turn(a, h, b);
        }
        let mut seen = trunks.clone();
        seen.sort_unstable();
        seen.dedup();
        (seen.len() == k).then_some(Cut {
            relays: relays.to_vec(),
            trunks,
            slack,
        })
    }

    /// Smallest triangle slack through each trunk: a valid cap on its tolerance.
    pub fn triangle_caps(&self) -> Vec<f64> {
        let mut cap = vec![f64::INFINITY; self.trunks()];
        self.for_triangles(|c| {
            for &e in &c.trunks {
                cap[e] = cap[e].min(c.slack);
            }
        });
        cap
    }

    fn for_triangles(&self, mut f: impl FnMut(Cut)) {
        let n = self.n;
        for a in 0..n {
            for b in a + 1..n {
                for c in b + 1..n {
                    f(self.cut(&[a, b, c]).unwrap());
                }
            }
        }
    }

    /// Violated triangles and quadrilaterals, most violated first (relative), at most `limit`.
    pub fn scan(&self, eps: &[f64], tol: f64, limit: usize) -> Vec<Cut> {
        let n = self.n;
        // Bounded pool: at a loose point almost every quadrilateral is violated.
        let mut found: Vec<(f64, [usize; 4], usize)> = Vec::new();
        let mut test = |relays: &[usize]| {
            let k = relays.len();
            let mut load = 0.0;
            let mut slack = 0.0;
            for i in 0..k {
                let (a, h, b) = (relays[(i + k - 1) % k], relays[i], relays[(i + 1) % k]);
                load += eps[self.trunk(h, b)];
                slack += self.turn(a, h, b);
            }
            if load > slack * (1.0 + tol) {
                let mut r = [0; 4];
                r[..k].copy_from_slice(relays);
                found.push(((load - slack) / slack, r, k));
                if found.len() >= 8 * limit.max(1) {
                    found.sort_by(|x, y| y.0.total_cmp(&x.0));
                    found.truncate(limit);
                }
            }
        };
        for a in 0..n {
            for b in a + 1..n {
                for c in b + 1..n {
                    test(&[a, b, c]);
                    for d in c + 1..n {
                        test(&[a, b, c, d]);
                        test(&[a, b, d, c]);
                        test(&[a, c, b, d]);
                    }
                }
            }
        }
        found.sort_by(|x, y| y.0.total_cmp(&x.0));
        found.truncate(limit);
        found
            .into_iter()
            .map(|(_, r, k)| self.cut(&r[..k]).unwrap())
            .collect()
    }

    /// Exhaustive search over closed trails with at most `max_len` trunks. Test oracle.
    pub fn brute_force(&self, eps: &[f64], tol: f64, max_len: usize) -> Option<Cut> {
        fn extend(
            m: &Mesh,
            eps: &[f64],
            tol: f64,
            max_len: usize,
            walk: &mut Vec<usize>,
            used: &mut HashSet<usize>,
            best: &mut Option<(f64, Cut)>,
        ) {
            let (first, last) = (walk[0], *walk.last().unwrap());
            if walk.len() >= 3 && last != first && !used.contains(&m.trunk(last, first)) {
                if let Some(c) = m.cut(walk) {
                    let v = c.trunks.iter().map(|&e| eps[e]).sum::<f64>() - c.slack;
                    if v > tol * c.slack && best.as_ref().is_none_or(|b| v > b.0) {
                        *best = Some((v, c));
                    }
                }
            }
            if walk.len() == max_len {
                return;
            }
            for next in 0..m.n {
                if next == last || next < first {
                    continue;
                }
                let e = m.trunk(last, next);
                if used.insert(e) {
                    walk.push(next);
                    extend(m, eps, tol, max_len, walk, used, best);
                    walk.pop();
                    used.remove(&e);
                }
            }
        }
        let mut best = None;
        for start in 0..self.n {
            extend(
                self,
                eps,
                tol,
                max_len,
                &mut vec![start],
                &mut HashSet::new(),
                &mut best,
            );
        }
        best.map(|(_, c)| c)
    }
}

/// Exact separation for the tolerance polytope by one minimum-weight T-join on the port graph.
pub struct Oracle<'a> {
    mesh: &'a Mesh,
    solver: SolverSerial,
    hops: Vec<(usize, usize, f64)>,
}

#[derive(Debug)]
pub struct Separation {
    /// True when, with tolerances rounded up and turns rounded down to the
    /// integer grid, the trunk pairing is a minimum-weight perfect matching.
    pub certified_safe: bool,
    pub cuts: Vec<Cut>,
}

fn port_of(n: usize, h: usize, b: usize) -> usize {
    h * (n - 1) + if b < h { b } else { b - 1 }
}

impl<'a> Oracle<'a> {
    fn port(&self, h: usize, b: usize) -> usize {
        port_of(self.mesh.n, h, b)
    }

    fn port_relays(&self, p: usize) -> (usize, usize) {
        let h = p / (self.mesh.n - 1);
        let r = p % (self.mesh.n - 1);
        (h, if r < h { r } else { r + 1 })
    }

    pub fn new(mesh: &'a Mesh) -> Self {
        let n = mesh.n;
        let m = mesh.trunks();
        let mut edges: Vec<(usize, usize, Weight)> = Vec::with_capacity(m + n * (n - 1) * (n - 2) / 2);
        let mut hops = Vec::new();
        for e in 0..m {
            let (a, b) = mesh.ends(e);
            edges.push((port_of(n, a, b), port_of(n, b, a), 2));
        }
        for h in 0..n {
            for a in 0..n {
                for b in a + 1..n {
                    if a == h || b == h {
                        continue;
                    }
                    let w = mesh.turn(a, h, b);
                    let (p, q) = (port_of(n, h, a), port_of(n, h, b));
                    edges.push((p, q, 2 * (w * SCALE).floor() as Weight));
                    hops.push((p, q, w));
                }
            }
        }
        Self {
            mesh,
            solver: SolverSerial::new(&SolverInitializer::new(n * (n - 1), edges, vec![])),
            hops,
        }
    }

    pub fn separate(&mut self, eps: &[f64], tol: f64) -> Separation {
        let mesh = self.mesh;
        let m = mesh.trunks();
        let ports = mesh.n * (mesh.n - 1);
        let weights: Vec<(usize, Weight)> = (0..m)
            .map(|e| (e, 2 * (eps[e].max(0.0) * SCALE).ceil() as Weight))
            .collect();
        let matching: Weight = weights.iter().map(|w| w.1).sum();
        self.solver.clear();
        self.solver
            .solve(&SyndromePattern::new_dynamic_weights(
                (0..ports).collect(),
                vec![],
                weights.clone(),
            ));
        let join = self.solver.subgraph();
        let mut join_weight: Weight = 0;
        let mut trunk_in = vec![false; m];
        // Symmetric difference of the trunk matching and the join: hops of the
        // join plus trunks outside it. Every port has even degree in it.
        let mut adj: Vec<Vec<(usize, f64, usize)>> = vec![Vec::new(); ports];
        for &i in &join {
            if i < m {
                trunk_in[i] = true;
                join_weight += weights[i].1;
            } else {
                let (p, q, w) = self.hops[i - m];
                join_weight += 2 * (w * SCALE).floor() as Weight;
                adj[p].push((q, w, usize::MAX));
                adj[q].push((p, w, usize::MAX));
            }
        }
        for e in 0..m {
            if !trunk_in[e] {
                let (a, b) = mesh.ends(e);
                let (p, q) = (self.port(a, b), self.port(b, a));
                adj[p].push((q, 0.0, e));
                adj[q].push((p, 0.0, e));
            }
        }
        let mut cuts = Vec::new();
        let mut used: Vec<Vec<bool>> = adj.iter().map(|a| vec![false; a.len()]).collect();
        let mut on_path = vec![usize::MAX; ports];
        for start in 0..ports {
            loop {
                // Peel simple cycles off a closed walk from `start`.
                let mut path: Vec<(usize, usize)> = vec![(start, usize::MAX)];
                on_path[start] = 0;
                let mut progressed = false;
                loop {
                    let (v, _) = *path.last().unwrap();
                    let Some(k) = (0..adj[v].len()).find(|&k| !used[v][k]) else {
                        break;
                    };
                    progressed = true;
                    used[v][k] = true;
                    let (to, _, trunk) = adj[v][k];
                    let back = (0..adj[to].len())
                        .find(|&j| !used[to][j] && adj[to][j].0 == v && adj[to][j].2 == trunk)
                        .unwrap();
                    used[to][back] = true;
                    if on_path[to] != usize::MAX {
                        let at = on_path[to];
                        let mut cycle: Vec<(usize, usize)> = path.drain(at + 1..).collect();
                        for &(p, _) in &cycle {
                            on_path[p] = usize::MAX;
                        }
                        // Entry (to, trunk) records the edge that closes the cycle at `to`.
                        cycle.push((to, trunk));
                        if let Some(c) = self.trail(&cycle) {
                            let load: f64 = c.trunks.iter().map(|&e| eps[e]).sum();
                            if load > c.slack * (1.0 + tol) {
                                cuts.push(c);
                            }
                        }
                    } else {
                        on_path[to] = path.len();
                        path.push((to, trunk));
                    }
                }
                for &(p, _) in &path {
                    on_path[p] = usize::MAX;
                }
                if !progressed {
                    break;
                }
            }
        }
        Separation {
            certified_safe: join_weight >= matching,
            cuts,
        }
    }

    /// Separate repeatedly, each time repairing the trails just found by scaling
    /// their trunks down, so one solve of the master problem yields many trails.
    /// The flag is the certificate for the tolerances as given.
    pub fn harvest(&mut self, eps: &[f64], tol: f64) -> (bool, Vec<Cut>) {
        let first = self.separate(eps, tol);
        let mut all = first.cuts.clone();
        let mut trial = eps.to_vec();
        let mut last = first.cuts;
        for _ in 0..6 {
            if last.is_empty() {
                break;
            }
            for c in &last {
                let load: f64 = c.trunks.iter().map(|&e| trial[e]).sum();
                if load > c.slack {
                    for &e in &c.trunks {
                        trial[e] *= c.slack / load * (1.0 - 1e-9);
                    }
                }
            }
            last = self.separate(&trial, tol).cuts;
            all.extend(last.iter().cloned());
        }
        (first.certified_safe, all)
    }

    /// `cycle[i] = (port, trunk used to arrive there, or MAX for a hop)`, cyclically.
    fn trail(&self, cycle: &[(usize, usize)]) -> Option<Cut> {
        let k = cycle.len();
        let first = (0..k).find(|&i| cycle[i].1 != usize::MAX)?;
        // Arriving at a port by trunk puts us at relay h having come from a.
        let relays: Vec<usize> = (0..k)
            .map(|i| cycle[(first + i) % k])
            .filter(|c| c.1 != usize::MAX)
            .map(|c| self.port_relays(c.0).0)
            .collect();
        self.mesh.cut(&relays)
    }
}

#[derive(Clone, Copy, Debug)]
pub enum Objective<'a> {
    /// Maximize `sum w[e] * ln eps[e]` (proportional fairness, Nash bargaining).
    Log(&'a [f64]),
    /// Maximize `sum value[e] * eps[e]` subject to `eps[e] <= cap[e]`.
    Linear { value: &'a [f64], cap: &'a [f64] },
}

#[derive(Clone, Debug)]
pub struct Allocation {
    pub eps: Vec<f64>,
    /// Objective of the returned point (an optimum of the scaled polytope up to `tol`).
    pub objective: f64,
    pub cuts: Vec<Cut>,
    /// Shadow price of each cut, per year of slack, in objective units.
    pub price: Vec<f64>,
    pub rounds: usize,
    pub certified_safe: bool,
}

#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Relative violation below which a trail counts as satisfied.
    pub tol: f64,
    /// The master problem is solved in the polytope scaled by `1 - shrink`, so the
    /// returned point is strictly inside; must exceed `tol`.
    pub shrink: f64,
    /// Use the exact matching oracle during separation (always used for the final certificate).
    pub oracle: bool,
    pub cuts_per_round: usize,
    pub max_rounds: usize,
    pub verbose: bool,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            tol: 1e-7,
            shrink: 1e-6,
            oracle: true,
            cuts_per_round: 6000,
            max_rounds: 200,
            verbose: false,
        }
    }
}

struct Lp {
    cols: usize,
    q: Vec<f64>,
    rows: Vec<(Vec<(usize, f64)>, f64)>,
    exp_rows: Vec<[(Option<(usize, f64)>, f64); 3]>,
}

impl Lp {
    fn new(cols: usize) -> Self {
        Self {
            cols,
            q: vec![0.0; cols],
            rows: Vec::new(),
            exp_rows: Vec::new(),
        }
    }

    /// `sum coef * x <= rhs`.
    fn le(&mut self, coef: Vec<(usize, f64)>, rhs: f64) -> usize {
        self.rows.push((coef, rhs));
        self.rows.len() - 1
    }

    /// `u <= ln x`.
    fn log(&mut self, u: usize, x: usize) {
        self.exp_rows.push([
            (Some((u, -1.0)), 0.0),
            (None, 1.0),
            (Some((x, -1.0)), 0.0),
        ]);
    }

    /// Minimize `q.x`. Returns `(x, row duals, objective)`.
    fn solve(&self) -> Result<(Vec<f64>, Vec<f64>, f64), String> {
        let m = self.rows.len() + 3 * self.exp_rows.len();
        let (mut i, mut j, mut v, mut b) = (Vec::new(), Vec::new(), Vec::new(), Vec::with_capacity(m));
        for (r, (coef, rhs)) in self.rows.iter().enumerate() {
            for &(c, a) in coef {
                i.push(r);
                j.push(c);
                v.push(a);
            }
            b.push(*rhs);
        }
        for (k, triple) in self.exp_rows.iter().enumerate() {
            for (t, (entry, rhs)) in triple.iter().enumerate() {
                if let Some((c, a)) = entry {
                    i.push(self.rows.len() + 3 * k + t);
                    j.push(*c);
                    v.push(*a);
                }
                b.push(*rhs);
            }
        }
        let a = CscMatrix::new_from_triplets(m, self.cols, i, j, v);
        let p = CscMatrix::zeros((self.cols, self.cols));
        let mut cones = vec![SupportedConeT::NonnegativeConeT(self.rows.len())];
        cones.extend(self.exp_rows.iter().map(|_| SupportedConeT::ExponentialConeT()));
        let settings = DefaultSettings {
            verbose: false,
            max_iter: 400,
            ..DefaultSettings::default()
        };
        let mut solver = DefaultSolver::new(&p, &self.q, &a, &b, &cones, settings)
            .map_err(|e| format!("solver setup: {e:?}"))?;
        solver.solve();
        let sol = &solver.solution;
        let stalled_close = matches!(sol.status, SolverStatus::InsufficientProgress)
            && sol.r_prim.abs() < 1e-7
            && sol.r_dual.abs() < 1e-7;
        if stalled_close {
            return Ok((sol.x.clone(), sol.z[..self.rows.len()].to_vec(), sol.obj_val));
        }
        match solver.solution.status {
            SolverStatus::Solved | SolverStatus::AlmostSolved => Ok((
                solver.solution.x.clone(),
                solver.solution.z[..self.rows.len()].to_vec(),
                solver.solution.obj_val,
            )),
            s => Err(format!("solver status {s:?}")),
        }
    }
}

fn add_cuts(pool: &mut Vec<Cut>, keys: &mut HashSet<Vec<usize>>, new: Vec<Cut>) -> usize {
    let mut added = 0;
    for c in new {
        let mut key = c.trunks.clone();
        key.sort_unstable();
        if keys.insert(key) {
            pool.push(c);
            added += 1;
        }
    }
    added
}

/// Cutting planes: solve on the known trails, separate (cheap scan first, then
/// the exact matching oracle), repeat until the oracle finds nothing.
pub fn allocate(mesh: &Mesh, objective: Objective, opt: Options) -> Result<Allocation, String> {
    let m = mesh.trunks();
    let caps = mesh.triangle_caps();
    let mut oracle = Oracle::new(mesh);
    let mut pool = Vec::new();
    let mut keys = HashSet::new();
    let mut eps: Vec<f64> = match objective {
        Objective::Log(_) => caps.clone(),
        Objective::Linear { cap, .. } => (0..m).map(|e| cap[e].min(caps[e])).collect(),
    };
    add_cuts(&mut pool, &mut keys, mesh.scan(&eps, opt.tol, opt.cuts_per_round));
    let mut rounds = 0;
    let inside = 1.0 - opt.shrink;
    loop {
        rounds += 1;
        if rounds > opt.max_rounds {
            return Err("cutting planes did not converge".into());
        }
        let log = matches!(objective, Objective::Log(_));
        let mut lp = Lp::new(if log { 2 * m } else { m });
        for c in &pool {
            lp.le(c.trunks.iter().map(|&e| (e, 1.0)).collect(), c.slack * inside);
        }
        for e in 0..m {
            let ub = match objective {
                Objective::Log(_) => caps[e],
                Objective::Linear { cap, .. } => cap[e].min(caps[e]),
            };
            lp.le(vec![(e, 1.0)], ub * inside);
            lp.le(vec![(e, -1.0)], 0.0);
            match objective {
                Objective::Log(w) => {
                    lp.q[m + e] = -w[e];
                    lp.log(m + e, e);
                }
                Objective::Linear { value, .. } => lp.q[e] = -value[e],
            }
        }
        let (x, z, obj) = lp.solve()?;
        eps = x[..m].iter().map(|v| v.max(0.0)).collect();
        // The master problem lives in the polytope scaled by `inside`; separate there.
        let scaled: Vec<f64> = eps.iter().map(|v| v / inside).collect();
        let mut new = mesh.scan(&scaled, opt.tol, opt.cuts_per_round);
        if new.is_empty() && opt.oracle {
            new = oracle.harvest(&scaled, opt.tol).1;
        }
        let found = new.len();
        let added = add_cuts(&mut pool, &mut keys, new);
        if found > 0 && added == 0 {
            return Err("separation returned only known trails: solver residual exceeds the shrink".into());
        }
        if opt.verbose {
            eprintln!(
                "round {rounds}: objective {:.9}, {} trails, {added} added",
                -obj,
                pool.len()
            );
        }
        if added == 0 {
            let certified_safe = oracle.separate(&eps, 0.0).certified_safe;
            return Ok(Allocation {
                eps,
                objective: -obj,
                price: z[..pool.len()].to_vec(),
                cuts: pool,
                rounds,
                certified_safe,
            });
        }
    }
}

/// Largest `t` with `eps = t * scale` safe, and a trail that is tight there
/// (Dinkelbach iteration on the exact oracle: `t = min slack(C) / scale(C)`).
pub fn max_uniform(mesh: &Mesh, scale: &[f64], tol: f64) -> (f64, Cut, usize) {
    let ratio = |c: &Cut| c.slack / c.trunks.iter().map(|&e| scale[e]).sum::<f64>();
    let mut best: Option<Cut> = None;
    mesh.for_triangles(|c| {
        if best.as_ref().is_none_or(|b| ratio(&c) < ratio(b)) {
            best = Some(c);
        }
    });
    let mut best = best.unwrap();
    let mut oracle = Oracle::new(mesh);
    let mut calls = 0;
    loop {
        let t = ratio(&best);
        let eps: Vec<f64> = scale.iter().map(|s| t * s).collect();
        let mut cuts = mesh.scan(&eps, tol, 64);
        if cuts.is_empty() {
            calls += 1;
            cuts = oracle.separate(&eps, tol).cuts;
        }
        let Some(next) = cuts.into_iter().min_by(|a, b| ratio(a).total_cmp(&ratio(b))) else {
            return (t, best, calls);
        };
        if ratio(&next) >= t {
            return (t, best, calls);
        }
        best = next;
    }
}

#[derive(Clone, Debug)]
pub struct Vcg {
    pub eps: Vec<f64>,
    pub welfare: f64,
    /// Welfare of the others when agent `e` is absent (its trunk held to zero tolerance).
    pub welfare_without: Vec<f64>,
    pub payment: Vec<f64>,
}

fn welfare(mesh: &Mesh, value: &[f64], cap: &[f64], opt: Options) -> Result<Allocation, String> {
    allocate(mesh, Objective::Linear { value, cap }, opt)
}

/// Clarke-pivot VCG for valuations `value[e] * min(eps, cap[e])`.
pub fn vcg(mesh: &Mesh, value: &[f64], cap: &[f64], opt: Options) -> Result<Vcg, String> {
    let m = mesh.trunks();
    let all = welfare(mesh, value, cap, opt)?;
    let mut welfare_without = vec![all.objective; m];
    let mut payment = vec![0.0; m];
    for e in 0..m {
        if value[e] <= 0.0 || cap[e] <= 0.0 {
            continue;
        }
        let mut c = cap.to_vec();
        c[e] = 0.0;
        welfare_without[e] = welfare(mesh, value, &c, opt)?.objective;
        payment[e] = welfare_without[e] - (all.objective - value[e] * all.eps[e]);
    }
    Ok(Vcg {
        eps: all.eps,
        welfare: all.objective,
        welfare_without,
        payment,
    })
}

/// The coalition (of agents with positive value, together with the seller) that most
/// prefers to leave the VCG outcome, with its gain; `None` when the outcome is in the core.
pub fn blocking_coalition(
    mesh: &Mesh,
    value: &[f64],
    cap: &[f64],
    outcome: &Vcg,
    opt: Options,
) -> Result<Option<(Vec<usize>, f64)>, String> {
    let agents: Vec<usize> = (0..mesh.trunks())
        .filter(|&e| value[e] > 0.0 && cap[e] > 0.0)
        .collect();
    if agents.len() > 16 {
        return Err("coalition enumeration is limited to 16 agents".into());
    }
    let revenue: f64 = outcome.payment.iter().sum();
    let mut worst: Option<(Vec<usize>, f64)> = None;
    for mask in 1u32..(1 << agents.len()) {
        let members: Vec<usize> = (0..agents.len())
            .filter(|i| mask >> i & 1 == 1)
            .map(|i| agents[i])
            .collect();
        let mut c = vec![0.0; cap.len()];
        let mut payoff = revenue;
        for &e in &members {
            c[e] = cap[e];
            payoff += value[e] * outcome.eps[e] - outcome.payment[e];
        }
        let alone = welfare(mesh, value, &c, opt)?.objective;
        let gain = alone - payoff;
        if gain > 1e-3 * outcome.welfare.abs().max(1.0)
            && worst.as_ref().is_none_or(|w| gain > w.1)
        {
            worst = Some((members, gain));
        }
    }
    Ok(worst)
}

#[derive(Clone, Debug)]
pub struct CalendarFit {
    /// Calendar potential per relay, yr.
    pub psi: Vec<f64>,
    /// Re-timing each trunk still needs, yr.
    pub retime: Vec<f64>,
    pub total: f64,
    pub eps: Option<Vec<f64>>,
    pub rounds: usize,
    /// Oracle certificate for `eps`, when tolerance was traded.
    pub certified_safe: Option<bool>,
}

/// Fit a calendar to natural offsets `z[e]` (clock of the higher-index relay minus
/// the lower, on trunk `e`). The calendar is `psi = basis * theta`; `basis[i]` is the
/// row of relay `i`. Minimizes the total re-timing `sum max(0, |z - dpsi| - eps)`,
/// with `eps = 0`, or with `eps` drawn from the safe tolerance polytope.
pub fn calendar_fit(
    mesh: &Mesh,
    z: &[f64],
    basis: &[Vec<f64>],
    with_tolerance: bool,
    opt: Options,
) -> Result<CalendarFit, String> {
    let m = mesh.trunks();
    let k = basis.first().map_or(0, Vec::len);
    let caps = mesh.triangle_caps();
    let mut pool: Vec<Cut> = Vec::new();
    let mut keys = HashSet::new();
    let mut oracle = with_tolerance.then(|| Oracle::new(mesh));
    let mut rounds = 0;
    let inside = 1.0 - opt.shrink;
    loop {
        rounds += 1;
        if rounds > opt.max_rounds {
            return Err("calendar cutting planes did not converge".into());
        }
        // Columns: theta (k), r (m), eps (m).
        let (r0, e0) = (k, k + m);
        let mut lp = Lp::new(k + if with_tolerance { 2 * m } else { m });
        for e in 0..m {
            lp.q[r0 + e] = 1.0;
            let (a, b) = mesh.ends(e);
            for sign in [1.0, -1.0] {
                // sign * (z - (psi_b - psi_a)) - eps - r <= 0
                let mut row: Vec<(usize, f64)> = (0..k)
                    .map(|c| (c, -sign * (basis[b][c] - basis[a][c])))
                    .filter(|t| t.1 != 0.0)
                    .collect();
                row.push((r0 + e, -1.0));
                if with_tolerance {
                    row.push((e0 + e, -1.0));
                }
                lp.le(row, -sign * z[e]);
            }
            lp.le(vec![(r0 + e, -1.0)], 0.0);
            if with_tolerance {
                lp.le(vec![(e0 + e, -1.0)], 0.0);
                lp.le(vec![(e0 + e, 1.0)], caps[e] * inside);
            }
        }
        for c in &pool {
            lp.le(c.trunks.iter().map(|&e| (e0 + e, 1.0)).collect(), c.slack * inside);
        }
        let (x, _, obj) = lp.solve()?;
        let psi: Vec<f64> = basis
            .iter()
            .map(|row| (0..k).map(|c| row[c] * x[c]).sum())
            .collect();
        let fit = |eps: Option<Vec<f64>>| {
            let retime: Vec<f64> = (0..m)
                .map(|e| {
                    let (a, b) = mesh.ends(e);
                    let miss = (z[e] - (psi[b] - psi[a])).abs();
                    (miss - eps.as_ref().map_or(0.0, |v| v[e])).max(0.0)
                })
                .collect();
            CalendarFit {
                psi: psi.clone(),
                total: retime.iter().sum(),
                retime,
                eps,
                rounds,
                certified_safe: None,
            }
        };
        let Some(oracle) = oracle.as_mut() else {
            return Ok(fit(None));
        };
        let eps: Vec<f64> = x[e0..e0 + m].iter().map(|v| v.max(0.0)).collect();
        let scaled: Vec<f64> = eps.iter().map(|v| v / inside).collect();
        let mut new = mesh.scan(&scaled, opt.tol, opt.cuts_per_round);
        if new.is_empty() && opt.oracle {
            new = oracle.harvest(&scaled, opt.tol).1;
        }
        let found = new.len();
        let added = add_cuts(&mut pool, &mut keys, new);
        if found > 0 && added == 0 {
            return Err("separation returned only known trails: solver residual exceeds the shrink".into());
        }
        if opt.verbose {
            eprintln!("calendar round {rounds}: total {obj:.6} yr, {} trails, {added} added", pool.len());
        }
        if added == 0 {
            let certified = oracle.separate(&eps, 0.0).certified_safe;
            let mut done = fit(Some(eps));
            done.certified_safe = Some(certified);
            return Ok(done);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rng(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*seed >> 11) as f64) / ((1u64 << 53) as f64)
    }

    /// Ports on a circle around each relay; a turn is the chord between two ports.
    fn ring_mesh(n: usize, seed: &mut u64) -> Mesh {
        let angle: Vec<Vec<f64>> = (0..n)
            .map(|_| (0..n).map(|_| rng(seed) * std::f64::consts::TAU).collect())
            .collect();
        Mesh::new(n, |a, h, b| {
            0.05 + (0.5 * (angle[h][a] - angle[h][b])).sin().abs()
        })
        .unwrap()
    }

    #[test]
    fn matching_oracle_agrees_with_exhaustive_trails() {
        let mut seed = 7;
        let mut unsafe_seen = 0;
        let mut safe_seen = 0;
        for trial in 0..60 {
            let n = 4 + trial % 3;
            let mesh = ring_mesh(n, &mut seed);
            let level = 0.2 + 0.9 * rng(&mut seed);
            let eps: Vec<f64> = (0..mesh.trunks()).map(|_| level * rng(&mut seed)).collect();
            let brute = mesh.brute_force(&eps, 1e-7, mesh.trunks());
            let sep = Oracle::new(&mesh).separate(&eps, 1e-7);
            assert_eq!(brute.is_some(), !sep.cuts.is_empty(), "trial {trial}");
            assert_eq!(brute.is_none(), sep.certified_safe, "trial {trial}");
            for c in &sep.cuts {
                let load: f64 = c.trunks.iter().map(|&e| eps[e]).sum();
                assert!(load > c.slack, "returned trail is not violated");
                assert_eq!(mesh.cut(&c.relays).as_ref(), Some(c));
            }
            if brute.is_some() {
                unsafe_seen += 1;
            } else {
                safe_seen += 1;
            }
        }
        assert!(unsafe_seen >= 10 && safe_seen >= 10, "{unsafe_seen} unsafe, {safe_seen} safe");
    }

    /// A violation that no triangle or quadrilateral shows: only the matching oracle finds it.
    #[test]
    fn long_trails_need_the_oracle() {
        let n = 7;
        let ring = |a: usize, b: usize| (a + 1) % n == b || (b + 1) % n == a;
        // Turns between two ring neighbours are short; every other turn is long.
        let mesh = Mesh::new(n, |a, h, b| if ring(a, h) && ring(h, b) { 1.0 } else { 10.0 }).unwrap();
        let eps: Vec<f64> = (0..mesh.trunks())
            .map(|e| {
                let (a, b) = mesh.ends(e);
                if ring(a, b) { 1.01 } else { 0.0 }
            })
            .collect();
        assert!(mesh.scan(&eps, 1e-9, 10).is_empty());
        let sep = Oracle::new(&mesh).separate(&eps, 1e-9);
        assert!(!sep.certified_safe);
        assert_eq!(sep.cuts.len(), 1);
        assert_eq!(sep.cuts[0].trunks.len(), 7);
        let (t, tight, _) = max_uniform(&mesh, &eps, 1e-9);
        assert!((t - 1.0 / 1.01).abs() < 1e-9 && tight.trunks.len() == 7);
    }

    #[test]
    fn uniform_mesh_fair_allocation_is_one_hop_each() {
        let mesh = Mesh::uniform(6, 0.02).unwrap();
        let w = vec![1.0; mesh.trunks()];
        let a = allocate(&mesh, Objective::Log(&w), Options::default()).unwrap();
        assert!(a.certified_safe);
        for &e in &a.eps {
            assert!((e - 0.02).abs() < 1e-6, "{e}");
        }
        // Stationarity: the prices on the trails through a trunk sum to w/eps.
        let mut through = vec![0.0; mesh.trunks()];
        for (c, p) in a.cuts.iter().zip(&a.price) {
            for &e in &c.trunks {
                through[e] += p;
            }
        }
        for &t in &through {
            assert!((t - 50.0).abs() < 0.02, "{t}");
        }
    }

    /// K4 with unit hops: X = {0,1} sits on two triangles, Y = {1,2} and Z = {0,3} on one each.
    fn k4() -> (Mesh, Vec<f64>, Vec<f64>, [usize; 3]) {
        let mesh = Mesh::uniform(4, 1.0).unwrap();
        let (x, y, z) = (mesh.trunk(0, 1), mesh.trunk(1, 2), mesh.trunk(0, 3));
        let mut value = vec![0.0; 6];
        let mut cap = vec![0.0; 6];
        for (e, v) in [(x, 1.0), (y, 0.6), (z, 0.6)] {
            value[e] = v;
            cap[e] = 10.0;
        }
        (mesh, value, cap, [x, y, z])
    }

    #[test]
    fn vcg_charges_externalities_and_leaves_the_core() {
        let (mesh, value, cap, [x, y, z]) = k4();
        let opt = Options::default();
        let out = vcg(&mesh, &value, &cap, opt).unwrap();
        let near = |a: f64, b: f64| (a - b).abs() < 2e-4;
        assert!(near(out.welfare, 3.2), "{}", out.welfare);
        assert!(near(out.eps[x], 2.0) && near(out.eps[y], 1.0) && near(out.eps[z], 1.0));
        assert!(near(out.payment[x], 1.2) && near(out.payment[y], 0.4) && near(out.payment[z], 0.4));
        // Individually rational, no deficit.
        for e in [x, y, z] {
            assert!(out.payment[e] >= -1e-4 && out.payment[e] <= value[e] * out.eps[e] + 1e-4);
        }
        // The seller and X together can do better than what VCG leaves them.
        let (members, gain) = blocking_coalition(&mesh, &value, &cap, &out, opt).unwrap().unwrap();
        assert_eq!(members, vec![x]);
        assert!(near(gain, 0.2), "{gain}");
    }

    #[test]
    fn truthful_reports_dominate_on_a_grid_of_misreports() {
        let (mesh, value, cap, agents) = k4();
        let opt = Options::default();
        let truth = vcg(&mesh, &value, &cap, opt).unwrap();
        for &e in &agents {
            let honest = value[e] * truth.eps[e] - truth.payment[e];
            for lie in [0.0, 0.3, 0.5, 0.7, 0.9, 1.1, 1.5, 3.0] {
                let mut reported = value.clone();
                reported[e] = lie;
                let out = vcg(&mesh, &reported, &cap, opt).unwrap();
                let utility = value[e] * out.eps[e] - out.payment[e];
                assert!(utility <= honest + 2e-4, "agent {e} gains by reporting {lie}");
            }
        }
    }

    /// One owner bidding as Y and Z separately pays less than as a single bidder for both.
    #[test]
    fn splitting_a_bid_lowers_the_payment() {
        let (mesh, value, cap, [_, y, z]) = k4();
        let opt = Options::default();
        let split = vcg(&mesh, &value, &cap, opt).unwrap();
        let mut c = cap.clone();
        c[y] = 0.0;
        c[z] = 0.0;
        let without_both = welfare(&mesh, &value, &c, opt).unwrap().objective;
        let merged_payment =
            without_both - (split.welfare - value[y] * split.eps[y] - value[z] * split.eps[z]);
        assert!((merged_payment - 1.0).abs() < 2e-4, "{merged_payment}");
        assert!((split.payment[y] + split.payment[z] - 0.8).abs() < 2e-4);
    }

    #[test]
    fn a_calendar_absorbs_gradient_offsets_and_tolerance_absorbs_small_curl() {
        let mesh = Mesh::uniform(5, 0.02).unwrap();
        let m = mesh.trunks();
        let phi = [0.0, 3.0, -1.0, 7.5, 2.0];
        let mut z: Vec<f64> = (0..m)
            .map(|e| {
                let (a, b) = mesh.ends(e);
                phi[b] - phi[a]
            })
            .collect();
        let basis: Vec<Vec<f64>> = (0..5)
            .map(|i| (1..5).map(|c| if c == i { 1.0 } else { 0.0 }).collect())
            .collect();
        let exact = calendar_fit(&mesh, &z, &basis, false, Options::default()).unwrap();
        assert!(exact.total < 1e-6, "{}", exact.total);
        // Offsets that are not a gradient: one trunk off by 0.015 < one hop.
        z[mesh.trunk(1, 3)] += 0.015;
        let rigid = calendar_fit(&mesh, &z, &basis, false, Options::default()).unwrap();
        assert!((rigid.total - 0.015).abs() < 1e-6, "{}", rigid.total);
        let traded = calendar_fit(&mesh, &z, &basis, true, Options::default()).unwrap();
        assert_eq!(traded.certified_safe, Some(true));
        assert!(traded.total < 1e-6, "{}", traded.total);
        let eps = traded.eps.unwrap();
        assert!(Oracle::new(&mesh).separate(&eps, 1e-9).certified_safe);
    }
}
