//! Stationary mouth networks in a common inertial frame (CHRONOLOGY.md §I.2 & Part II):
//! - Stationary CTC and chronology-horizon detection. `check_chronology_exact`
//!   classifies the stored binary coordinates and offsets as exact dyadics.
//! - Dual certification: outputs either an explicit closed itinerary witness or a certified
//!   κ-Lipschitz McShane-Whitney global spacelike foliation potential `ψ` (`κ* < 1`).
//! - Visser collapse & 1,368 AU energetic chain-collapse cascade simulator.

use crate::exact::{self, ExactChronology, ExactStationaryNetwork, RationalEdge};
use crate::spacetime::{Event4, Vec3, OA_CHAIN_COLLAPSE_EQUAL_MASS_LY};
use num_rational::BigRational;

#[derive(Clone, Debug)]
pub struct MouthStatic {
    pub id: usize,
    pub label: String,
    pub pos: Vec3,
    pub throat_radius_m: f64,
    pub mass_kg: f64,
    pub relay_id: Option<usize>,
    pub alive: bool,
}

#[derive(Clone, Debug)]
pub struct ThroatStatic {
    pub id: usize,
    pub wormhole_id: usize,
    pub src: usize,
    pub dst: usize,
    /// Coordinate-time jump `t_exit(dst) - t_entry(src)` in the network's rest frame.
    pub dt: f64,
    pub inverse: Option<usize>,
    pub alive: bool,
}

#[derive(Clone, Debug)]
pub struct ItineraryLeg {
    pub throat_id: usize,
    pub wormhole_id: usize,
    pub entry_mouth: usize,
    pub exit_mouth: usize,
    pub next_entry_mouth: usize,
    pub entry_time: f64,
    pub exit_time: f64,
    pub throat_dt: f64,
    pub ambient_light_dist: f64,
    pub next_entry_time: f64,
}

#[derive(Clone, Debug)]
pub struct CycleViolation {
    pub throat_cycle: Vec<usize>,
    pub total_throat_dt: f64,
    pub total_ambient_dist: f64,
    /// `W(C) = sum(dt + d_ambient)`. Strictly `< 0` for a CTC; `<= 0` on the chronology horizon.
    pub cycle_weight: f64,
    pub is_strict_ctc: bool,
    pub itinerary: Vec<ItineraryLeg>,
}

#[derive(Clone, Debug)]
pub struct FoliationCertificate {
    /// Potential values `ψ(m)` at each alive mouth `m` (`None` for collapsed mouths).
    pub mouth_potential: Vec<Option<f64>>,
    /// Certified Lipschitz slope `κ ∈ [0, 1)` such that `|ψ(w) - ψ(v)| <= κ ‖x_w - x_v‖`.
    pub kappa: f64,
    /// Minimum reduced simple cycle weight `W(C) > 0` lower bound implied by the certificate.
    pub certified_min_slack_ratio: f64,
}

#[derive(Clone, Debug)]
pub enum ChronologyReport {
    Safe(FoliationCertificate),
    Violated(CycleViolation),
}

#[derive(Clone, Debug)]
pub struct CollapseEvent {
    pub step: usize,
    pub wormhole_id: usize,
    pub cause: CollapseCause,
    pub mouth_a: usize,
    pub mouth_b: usize,
    pub radiated_mass_kg: f64,
}

#[derive(Clone, Debug)]
pub enum CollapseCause {
    RomanCycle {
        cycle_wormholes: Vec<usize>,
        cycle_weight: f64,
    },
    EnergeticCascade {
        trigger_wormhole_id: usize,
        trigger_mouth: usize,
        victim_mouth: usize,
        separation_ly: f64,
        kill_radius_ly: f64,
    },
}

#[derive(Clone, Debug, Default)]
pub struct StaticNetwork {
    pub mouths: Vec<MouthStatic>,
    pub throats: Vec<ThroatStatic>,
    pub num_wormholes: usize,
}

impl StaticNetwork {
    pub fn new() -> Self {
        Self::default()
    }

    // Compact active vertices, retaining original throat indices for witnesses.
    fn exact_snapshot(&self) -> Result<(ExactStationaryNetwork, Vec<usize>), &'static str> {
        let mut net = ExactStationaryNetwork::default();
        let mut index = vec![None; self.mouths.len()];
        for (id, m) in self.mouths.iter().enumerate().filter(|(_, m)| m.alive) {
            let [x, y, z] = m.pos.0;
            let rational = |v| BigRational::from_float(v).ok_or("nonfinite mouth coordinate");
            index[id] = Some(net.positions.len());
            net.positions
                .push([rational(x)?, rational(y)?, rational(z)?]);
        }
        let mut throat_ids = Vec::new();
        for (id, th) in self.throats.iter().enumerate().filter(|(_, th)| th.alive) {
            let (Some(src), Some(dst)) = (index.get(th.src), index.get(th.dst)) else {
                return Err("throat endpoint outside mouth set");
            };
            if let (Some(from), Some(to)) = (*src, *dst) {
                net.throats.push(RationalEdge {
                    from,
                    to,
                    weight: BigRational::from_float(th.dt).ok_or("nonfinite throat jump")?,
                });
                throat_ids.push(id);
            }
        }
        Ok((net, throat_ids))
    }

    /// Classifies the exact geometry represented by the active binary64 data.
    /// Returned witnesses use indices into `self.throats`. Use
    /// [`ExactStationaryNetwork`] directly for exact decimal or fraction inputs.
    pub fn check_chronology_exact(&self) -> Result<ExactChronology, &'static str> {
        let (net, throat_ids) = self.exact_snapshot()?;
        let mut result = net.classify_exact()?;
        if let ExactChronology::Violated { throat_cycle, .. } = &mut result {
            for id in throat_cycle {
                *id = throat_ids[*id];
            }
        }
        Ok(result)
    }

    /// Replays the throat sequence of a floating-point witness on the exact
    /// active geometry and checks its claimed classification.
    pub fn verify_cycle_violation_exact(
        &self,
        witness: &CycleViolation,
    ) -> Result<bool, &'static str> {
        let (net, throat_ids) = self.exact_snapshot()?;
        let cycle: Option<Vec<_>> = witness
            .throat_cycle
            .iter()
            .map(|id| throat_ids.binary_search(id).ok())
            .collect();
        let Some(cycle) = cycle else {
            return Ok(false);
        };
        if cycle.is_empty() {
            return Ok(false);
        }
        let expected = if witness.is_strict_ctc {
            exact::ExactViolation::Timelike
        } else {
            exact::ExactViolation::Null
        };
        Ok(exact::verify_cycle_violation_exact(&net, &cycle)? == Some(expected))
    }

    /// Checks every claimed bound on the exact binary64 inputs, including the
    /// reported slack fraction. A rounded proposal can fail exact verification.
    pub fn verify_certificate_exact(
        &self,
        cert: &FoliationCertificate,
    ) -> Result<bool, &'static str> {
        let (net, _) = self.exact_snapshot()?;
        if cert.mouth_potential.len() != self.mouths.len() {
            return Ok(false);
        }
        if self.mouths.iter().zip(&cert.mouth_potential)
            .any(|(m, p)| m.alive != p.is_some()) {
            return Ok(false);
        }
        let potential: Option<Vec<_>> = self
            .mouths
            .iter()
            .zip(&cert.mouth_potential)
            .filter(|(m, _)| m.alive)
            .map(|(_, p)| p.and_then(BigRational::from_float))
            .collect();
        let (Some(potential), Some(kappa), Some(slack)) = (
            potential,
            BigRational::from_float(cert.kappa),
            BigRational::from_float(cert.certified_min_slack_ratio),
        ) else {
            return Ok(false);
        };
        if slack < BigRational::from_integer(0.into())
            || &slack + &kappa > BigRational::from_integer(1.into())
        {
            return Ok(false);
        }
        exact::verify_foliation_exact(&net, &potential, &kappa)
    }

    pub fn add_mouth(
        &mut self,
        label: impl Into<String>,
        pos: Vec3,
        throat_radius_m: f64,
        mass_kg: f64,
        relay_id: Option<usize>,
    ) -> usize {
        let id = self.mouths.len();
        self.mouths.push(MouthStatic {
            id,
            label: label.into(),
            pos,
            throat_radius_m,
            mass_kg,
            relay_id,
            alive: true,
        });
        id
    }

    /// Adds a symmetric zero-delay bidirectional wormhole `{u, v}` where entering `u` at `t`
    /// exits `v` at `t + dt_u_to_v`, and entering `v` at `t'` exits `u` at `t' - dt_u_to_v`.
    pub fn add_bidirectional_wormhole(&mut self, u: usize, v: usize, dt_u_to_v: f64) -> usize {
        assert!(u != v, "wormhole mouths must be distinct");
        let wh_id = self.num_wormholes;
        self.num_wormholes += 1;
        let fwd_id = self.throats.len();
        let rev_id = fwd_id + 1;
        self.throats.push(ThroatStatic {
            id: fwd_id,
            wormhole_id: wh_id,
            src: u,
            dst: v,
            dt: dt_u_to_v,
            inverse: Some(rev_id),
            alive: true,
        });
        self.throats.push(ThroatStatic {
            id: rev_id,
            wormhole_id: wh_id,
            src: v,
            dst: u,
            dt: -dt_u_to_v,
            inverse: Some(fwd_id),
            alive: true,
        });
        wh_id
    }

    /// Evaluates the McShane-Whitney global spacelike foliation shift `Ψ(x)` at any point `x ∈ R^3`.
    pub fn eval_foliation_psi(&self, cert: &FoliationCertificate, x: Vec3) -> f64 {
        let mut best = f64::NEG_INFINITY;
        for (m, pot_opt) in self.mouths.iter().zip(cert.mouth_potential.iter()) {
            if let Some(psi_m) = *pot_opt {
                let val = psi_m - cert.kappa * x.dist(m.pos);
                if val > best {
                    best = val;
                }
            }
        }
        if best.is_finite() { best } else { 0.0 }
    }

    /// Evaluates the global Nexus Foliation time coordinate `T(t, x) = t - Ψ(x)`.
    pub fn eval_foliation_time(&self, cert: &FoliationCertificate, ev: Event4) -> f64 {
        ev.t - self.eval_foliation_psi(cert, ev.x)
    }

    /// Floating-point chronology check on the stationary mouth network.
    /// - When `forbid_null_horizon` is `false`, detects strict CTCs (`W(C) < -tol`).
    /// - When `forbid_null_horizon` is `true`, detects both CTCs and closed null curves
    ///   (`W(C) <= tol` on reduced non-backtracking cycles) AND synthesizes a certified
    ///   strictly spacelike (`κ < 1`) McShane-Whitney foliation when safe.
    pub fn check_chronology(&self, forbid_null_horizon: bool) -> ChronologyReport {
        const TOL: f64 = 1e-11;
        let active_throats: Vec<usize> = self
            .throats
            .iter()
            .filter(|t| t.alive && self.mouths[t.src].alive && self.mouths[t.dst].alive)
            .map(|t| t.id)
            .collect();

        if active_throats.is_empty() {
            let mouth_potential = self
                .mouths
                .iter()
                .map(|m| m.alive.then_some(0.0))
                .collect();
            return ChronologyReport::Safe(FoliationCertificate {
                mouth_potential,
                kappa: 0.0,
                certified_min_slack_ratio: 1.0,
            });
        }

        // Phase 1: Bellman-Ford over active directed throat states to catch negative (or <= 0)
        // reduced cycles `e_prev -> e_next` with transition weight `dt(e_prev) + d(dst(e_prev), src(e_next))`.
        if let Some(violation) = self.find_violating_throat_cycle(&active_throats, forbid_null_horizon, TOL) {
            return ChronologyReport::Violated(violation);
        }

        // Phase 2: No violating cycle exists! Compute the minimum feasible Lipschitz slope
        // κ* ∈ [0, 1) and potential ψ : M -> R via bisection + Bellman-Ford on mouths.
        if let Some(cert) = self.synthesize_foliation_certificate(TOL) {
            return ChronologyReport::Safe(cert);
        }

        // Fallback if mouth-potential system is infeasible only due to `κ* == 1.0` (exact null horizon
        // when `forbid_null_horizon == false`):
        if let Some((psi, kappa)) = self.solve_mouth_potential_for_kappa(1.0, TOL) {
            return ChronologyReport::Safe(FoliationCertificate {
                mouth_potential: psi,
                kappa,
                certified_min_slack_ratio: 0.0,
            });
        }

        // If `solve_mouth_potential_for_kappa(1.0)` failed, a cycle with W(C) <= 0 must exist:
        if let Some(violation) = self.find_violating_throat_cycle(&active_throats, true, 1e-9) {
            return ChronologyReport::Violated(violation);
        }
        unreachable!("LP duality: either a reduced cycle has W(C) <= 0 or a 1-Lipschitz potential exists");
    }

    fn find_violating_throat_cycle(
        &self,
        active_throats: &[usize],
        forbid_null_horizon: bool,
        tol: f64,
    ) -> Option<CycleViolation> {
        let k = active_throats.len();
        let mut dist = vec![0.0_f64; k];
        let mut parent: Vec<Option<usize>> = vec![None; k];

        let edge_weight = |i_idx: usize, j_idx: usize| -> Option<f64> {
            let e_i = &self.throats[active_throats[i_idx]];
            let e_j = &self.throats[active_throats[j_idx]];
            // Suppress homotopically trivial immediate reversal `u -> v -> u` when its round-trip dt <= 0:
            if e_i.inverse == Some(e_j.id) && (e_i.dt + e_j.dt).abs() <= tol {
                return None;
            }
            let d_amb = self.mouths[e_i.dst].pos.dist(self.mouths[e_j.src].pos);
            Some(e_i.dt + d_amb)
        };

        // Strict negative cycle pass first (`< -tol`):
        let mut last_updated = None;
        for round in 0..=k {
            last_updated = None;
            for i in 0..k {
                for j in 0..k {
                    if let Some(w) = edge_weight(i, j) {
                        if dist[i] + w < dist[j] - tol {
                            dist[j] = dist[i] + w;
                            parent[j] = Some(i);
                            last_updated = Some(j);
                        }
                    }
                }
            }
            if last_updated.is_none() {
                break;
            }
            if round == k {
                break;
            }
        }

        if let Some(seed) = last_updated {
            return Some(self.extract_cycle_violation(active_throats, &parent, seed, tol));
        }

        // If `forbid_null_horizon`, check if a zero-weight reduced cycle (`|W(C)| <= tol`) exists
        // using the tight Bellman-Ford potentials `dist` (`reduced_w(i, j) = dist[i] + w(i, j) - dist[j] >= -tol`):
        // a zero-weight cycle exists iff the subgraph of tight arcs (`reduced_w <= tol`) has a cycle!
        if forbid_null_horizon {
            if let Some(cycle_indices) = self.find_zero_reduced_cycle(k, &dist, &edge_weight, tol) {
                let throat_cycle: Vec<usize> =
                    cycle_indices.into_iter().map(|idx| active_throats[idx]).collect();
                return Some(self.build_violation_from_throat_cycle(throat_cycle, tol));
            }
        }

        None
    }

    fn find_zero_reduced_cycle<F>(
        &self,
        k: usize,
        pot: &[f64],
        edge_weight: &F,
        tol: f64,
    ) -> Option<Vec<usize>>
    where
        F: Fn(usize, usize) -> Option<f64>,
    {
        // Standard 3-color DFS (0 = unvisited, 1 = on stack, 2 = done) on tight edges:
        let mut color = vec![0_u8; k];
        let mut stack: Vec<usize> = Vec::new();

        fn dfs<F: Fn(usize, usize) -> Option<f64>>(
            u: usize,
            k: usize,
            pot: &[f64],
            edge_weight: &F,
            tol: f64,
            color: &mut [u8],
            stack: &mut Vec<usize>,
        ) -> Option<Vec<usize>> {
            color[u] = 1;
            stack.push(u);
            for v in 0..k {
                if let Some(w) = edge_weight(u, v) {
                    let red = pot[u] + w - pot[v];
                    if red <= tol {
                        if color[v] == 1 {
                            let pos = stack.iter().rposition(|&x| x == v).unwrap();
                            return Some(stack[pos..].to_vec());
                        } else if color[v] == 0 {
                            if let Some(cyc) = dfs(v, k, pot, edge_weight, tol, color, stack) {
                                return Some(cyc);
                            }
                        }
                    }
                }
            }
            stack.pop();
            color[u] = 2;
            None
        }

        for start in 0..k {
            if color[start] == 0 {
                if let Some(cyc) = dfs(start, k, pot, edge_weight, tol, &mut color, &mut stack) {
                    return Some(cyc);
                }
            }
        }
        None
    }

    fn extract_cycle_violation(
        &self,
        active_throats: &[usize],
        parent: &[Option<usize>],
        mut curr: usize,
        tol: f64,
    ) -> CycleViolation {
        let k = active_throats.len();
        for _ in 0..k {
            curr = parent[curr].expect("negative cycle predecessor");
        }
        let mut rev_indices = Vec::new();
        let start = curr;
        loop {
            rev_indices.push(curr);
            curr = parent[curr].expect("cycle predecessor");
            if curr == start {
                break;
            }
        }
        rev_indices.reverse();
        let throat_cycle: Vec<usize> = rev_indices
            .into_iter()
            .map(|idx| active_throats[idx])
            .collect();
        let reduced = self.reduce_to_simple_mouth_cycle(throat_cycle);
        self.build_violation_from_throat_cycle(reduced, tol)
    }

    /// Reduces any violating throat cycle to a simple cycle on entry mouths with `W(C') <= W(C)`.
    fn reduce_to_simple_mouth_cycle(&self, mut cyc: Vec<usize>) -> Vec<usize> {
        loop {
            let len = cyc.len();
            let mut shortened = None;
            'outer: for i in 0..len {
                for j in (i + 1)..len {
                    if self.throats[cyc[i]].src == self.throats[cyc[j]].src {
                        let inner = cyc[i..j].to_vec();
                        let mut outer = cyc[j..].to_vec();
                        outer.extend_from_slice(&cyc[..i]);
                        let w_in = self.cycle_weight(&inner);
                        let w_out = self.cycle_weight(&outer);
                        shortened = Some(if w_in <= w_out { inner } else { outer });
                        break 'outer;
                    }
                }
            }
            if let Some(next) = shortened {
                cyc = next;
            } else {
                break;
            }
        }
        cyc
    }

    pub fn cycle_weight(&self, throat_cycle: &[usize]) -> f64 {
        let len = throat_cycle.len();
        let mut sum = 0.0;
        for idx in 0..len {
            let e = &self.throats[throat_cycle[idx]];
            let e_next = &self.throats[throat_cycle[(idx + 1) % len]];
            let d = self.mouths[e.dst].pos.dist(self.mouths[e_next.src].pos);
            sum += e.dt + d;
        }
        sum
    }

    fn build_violation_from_throat_cycle(&self, throat_cycle: Vec<usize>, tol: f64) -> CycleViolation {
        let len = throat_cycle.len();
        let mut total_dt = 0.0;
        let mut total_dist = 0.0;
        for idx in 0..len {
            let e = &self.throats[throat_cycle[idx]];
            let e_next = &self.throats[throat_cycle[(idx + 1) % len]];
            total_dt += e.dt;
            total_dist += self.mouths[e.dst].pos.dist(self.mouths[e_next.src].pos);
        }
        let weight = total_dt + total_dist;
        let is_strict_ctc = weight < -tol;
        // Distribute any strict time surplus `-weight > 0` evenly across the `len` ambient legs so
        // every ambient leg is strictly timelike and the itinerary closes at `t = 0.0`:
        let extra_wait = if is_strict_ctc { -weight / (len as f64) } else { 0.0 };
        let mut t_curr = 0.0;
        let mut itinerary = Vec::with_capacity(len);
        for idx in 0..len {
            let e = &self.throats[throat_cycle[idx]];
            let e_next = &self.throats[throat_cycle[(idx + 1) % len]];
            let d_amb = self.mouths[e.dst].pos.dist(self.mouths[e_next.src].pos);
            let t_exit = t_curr + e.dt;
            let t_next = t_exit + d_amb + extra_wait;
            itinerary.push(ItineraryLeg {
                throat_id: e.id,
                wormhole_id: e.wormhole_id,
                entry_mouth: e.src,
                exit_mouth: e.dst,
                next_entry_mouth: e_next.src,
                entry_time: t_curr,
                exit_time: t_exit,
                throat_dt: e.dt,
                ambient_light_dist: d_amb,
                next_entry_time: t_next,
            });
            t_curr = t_next;
        }
        CycleViolation {
            throat_cycle,
            total_throat_dt: total_dt,
            total_ambient_dist: total_dist,
            cycle_weight: weight,
            is_strict_ctc,
            itinerary,
        }
    }

    fn synthesize_foliation_certificate(&self, tol: f64) -> Option<FoliationCertificate> {
        // Test κ = 0 first (common galactic rest frame with zero tilt needed):
        if let Some((psi, _)) = self.solve_mouth_potential_for_kappa(0.0, tol) {
            return Some(FoliationCertificate {
                mouth_potential: psi,
                kappa: 0.0,
                certified_min_slack_ratio: 1.0,
            });
        }

        // First verify a strictly < 1 slope exists at κ_hi = 1 - 1e-11; if not, check binary search:
        let mut hi = 1.0 - 1e-10;
        let mut best_psi = match self.solve_mouth_potential_for_kappa(hi, tol) {
            Some((psi, _)) => psi,
            None => return None,
        };
        let mut lo = 0.0_f64;
        for _ in 0..42 {
            let mid = 0.5 * (lo + hi);
            if let Some((psi, _)) = self.solve_mouth_potential_for_kappa(mid, tol) {
                hi = mid;
                best_psi = psi;
            } else {
                lo = mid;
            }
        }
        Some(FoliationCertificate {
            mouth_potential: best_psi,
            kappa: hi,
            certified_min_slack_ratio: 1.0 - hi,
        })
    }

    /// Solves the difference-constraint system for `ψ : M_alive -> R`:
    /// - `ψ(v) - ψ(u) <= dt(u -> v)` for every active throat `u -> v`
    /// - `ψ(v) - ψ(w) <= κ ‖x_w - x_v‖` for all active mouths `v, w`
    fn solve_mouth_potential_for_kappa(
        &self,
        kappa: f64,
        tol: f64,
    ) -> Option<(Vec<Option<f64>>, f64)> {
        let alive_mouths: Vec<usize> = self
            .mouths
            .iter()
            .filter(|m| m.alive)
            .map(|m| m.id)
            .collect();
        let m_count = alive_mouths.len();
        let mut local_idx = vec![None; self.mouths.len()];
        for (idx, &m_id) in alive_mouths.iter().enumerate() {
            local_idx[m_id] = Some(idx);
        }

        let mut psi = vec![0.0_f64; m_count];
        for round in 0..=m_count {
            let mut changed = false;
            // Throat inequalities `ψ[dst] <= ψ[src] + dt`:
            for th in &self.throats {
                if !th.alive {
                    continue;
                }
                if let (Some(u), Some(v)) = (local_idx[th.src], local_idx[th.dst]) {
                    if psi[u] + th.dt < psi[v] - tol {
                        psi[v] = psi[u] + th.dt;
                        changed = true;
                    }
                }
            }
            // Ambient Lipschitz inequalities `ψ[u] <= ψ[w] + κ ‖x_u - x_w‖`:
            for u in 0..m_count {
                let pos_u = self.mouths[alive_mouths[u]].pos;
                for w in 0..m_count {
                    if u == w {
                        continue;
                    }
                    let bound = psi[w] + kappa * pos_u.dist(self.mouths[alive_mouths[w]].pos);
                    if bound < psi[u] - tol {
                        psi[u] = bound;
                        changed = true;
                    }
                }
            }
            if !changed {
                let mut out = vec![None; self.mouths.len()];
                for (idx, &m_id) in alive_mouths.iter().enumerate() {
                    out[m_id] = Some(psi[idx]);
                }
                return Some((out, kappa));
            }
            if round == m_count {
                return None;
            }
        }
        None
    }

    /// Independently verifies a `FoliationCertificate` without trusting the solver.
    pub fn verify_certificate(&self, cert: &FoliationCertificate, tol: f64) -> bool {
        if !(0.0..1.0).contains(&cert.kappa) {
            return false;
        }
        for th in &self.throats {
            if !th.alive || !self.mouths[th.src].alive || !self.mouths[th.dst].alive {
                continue;
            }
            let (Some(pu), Some(pv)) = (cert.mouth_potential[th.src], cert.mouth_potential[th.dst]) else {
                return false;
            };
            if pv - pu > th.dt + tol {
                return false;
            }
        }
        for (i, mi) in self.mouths.iter().enumerate().filter(|(_, m)| m.alive) {
            let Some(pi) = cert.mouth_potential[i] else {
                return false;
            };
            for (j, mj) in self.mouths.iter().enumerate().filter(|(_, m)| m.alive) {
                if i == j {
                    continue;
                }
                let Some(pj) = cert.mouth_potential[j] else {
                    return false;
                };
                if (pi - pj).abs() > cert.kappa * mi.pos.dist(mj.pos) + tol {
                    return false;
                }
            }
        }
        true
    }

    /// Simulates Orion's Arm Chronodynamic Visser Collapse + 1,368 AU energetic cascade:
    /// repeatedly resolves `W(C) <= 0` by collapsing the least-massive wormhole on the cycle
    /// and propagating radiation-induced black-hole implosions to nearby mouths.
    pub fn simulate_visser_collapse(&mut self) -> Vec<CollapseEvent> {
        let mut events = Vec::new();
        let mut step = 0;

        while let ChronologyReport::Violated(v) = self.check_chronology(true) {
            // Find the weakest wormhole in `v.throat_cycle` (lowest mouth rest mass, then smallest radius):
            let weakest_wh = v
                .throat_cycle
                .iter()
                .map(|&tid| self.throats[tid].wormhole_id)
                .min_by(|&wh_a, &wh_b| {
                    let (ma, ra) = self.wormhole_mass_and_radius(wh_a);
                    let (mb, rb) = self.wormhole_mass_and_radius(wh_b);
                    ma.partial_cmp(&mb)
                        .unwrap()
                        .then_with(|| ra.partial_cmp(&rb).unwrap())
                        .then_with(|| wh_a.cmp(&wh_b))
                })
                .expect("non-empty violating cycle");

            let cycle_wormholes: Vec<usize> = v
                .throat_cycle
                .iter()
                .map(|&tid| self.throats[tid].wormhole_id)
                .collect();

            let mut queue = std::collections::VecDeque::new();
            queue.push_back((
                weakest_wh,
                CollapseCause::RomanCycle {
                    cycle_wormholes,
                    cycle_weight: v.cycle_weight,
                },
            ));

            while let Some((wh_id, cause)) = queue.pop_front() {
                if !self.is_wormhole_alive(wh_id) {
                    continue;
                }
                let (m_a, m_b) = self.wormhole_mouths(wh_id);
                let (mass_wh, _) = self.wormhole_mass_and_radius(wh_id);
                self.kill_wormhole(wh_id);
                events.push(CollapseEvent {
                    step,
                    wormhole_id: wh_id,
                    cause,
                    mouth_a: m_a,
                    mouth_b: m_b,
                    radiated_mass_kg: 0.70 * mass_wh,
                });
                step += 1;

                // Check energetic chain-collapse from both detonating mouths `m_a` and `m_b`:
                for &det_mouth in &[m_a, m_b] {
                    let det_pos = self.mouths[det_mouth].pos;
                    let m1 = self.mouths[det_mouth].mass_kg;
                    if m1 <= 0.0 {
                        continue;
                    }
                    for victim_wh in 0..self.num_wormholes {
                        if !self.is_wormhole_alive(victim_wh) {
                            continue;
                        }
                        let (va, vb) = self.wormhole_mouths(victim_wh);
                        for &vm in &[va, vb] {
                            let m2 = self.mouths[vm].mass_kg;
                            if m2 <= 0.0 {
                                continue;
                            }
                            let kill_r = OA_CHAIN_COLLAPSE_EQUAL_MASS_LY * (m1 / m2).sqrt();
                            let sep = det_pos.dist(self.mouths[vm].pos);
                            if sep < kill_r {
                                queue.push_back((
                                    victim_wh,
                                    CollapseCause::EnergeticCascade {
                                        trigger_wormhole_id: wh_id,
                                        trigger_mouth: det_mouth,
                                        victim_mouth: vm,
                                        separation_ly: sep,
                                        kill_radius_ly: kill_r,
                                    },
                                ));
                                break;
                            }
                        }
                    }
                }
            }
        }

        events
    }

    fn wormhole_mouths(&self, wh_id: usize) -> (usize, usize) {
        let th = self
            .throats
            .iter()
            .find(|t| t.wormhole_id == wh_id)
            .expect("wormhole exists");
        (th.src, th.dst)
    }

    fn wormhole_mass_and_radius(&self, wh_id: usize) -> (f64, f64) {
        let (a, b) = self.wormhole_mouths(wh_id);
        let mass = self.mouths[a].mass_kg.min(self.mouths[b].mass_kg);
        let rad = self.mouths[a]
            .throat_radius_m
            .min(self.mouths[b].throat_radius_m);
        (mass, rad)
    }

    fn is_wormhole_alive(&self, wh_id: usize) -> bool {
        self.throats
            .iter()
            .any(|t| t.wormhole_id == wh_id && t.alive)
    }

    fn kill_wormhole(&mut self, wh_id: usize) {
        let (a, b) = self.wormhole_mouths(wh_id);
        self.mouths[a].alive = false;
        self.mouths[b].alive = false;
        for t in &mut self.throats {
            if t.wormhole_id == wh_id {
                t.alive = false;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::spacetime::{linelayer_shift_per_ly, AU_PER_LY};

    #[test]
    fn getchell_outward_tree_counterexamples_refute_dag_sufficiency() {
        // Counterexample A: depth-1 outward star tree S0(0) -> S1(10), S0(0) -> S2(10.1)
        let mut net = StaticNetwork::new();
        let m0a = net.add_mouth("S0_a", Vec3::new(0.0, 0.0, 0.0), 100.0, 1e17, Some(0));
        let m1 = net.add_mouth("S1", Vec3::new(10.0, 0.0, 0.0), 100.0, 1e17, Some(1));
        let m0b = net.add_mouth("S0_b", Vec3::new(0.0, 0.001, 0.0), 100.0, 1e17, Some(0));
        let m2 = net.add_mouth("S2", Vec3::new(10.1, 0.0, 0.0), 100.0, 1e17, Some(2));

        let sigma1 = 10.0 * linelayer_shift_per_ly(0.05);
        let sigma2 = 10.1 * linelayer_shift_per_ly(0.70);
        net.add_bidirectional_wormhole(m0a, m1, sigma1);
        net.add_bidirectional_wormhole(m0b, m2, sigma2);

        match net.check_chronology(true) {
            ChronologyReport::Violated(v) => {
                assert!(v.is_strict_ctc);
                assert!((v.cycle_weight - (-3.7734)).abs() < 0.01, "got {}", v.cycle_weight);
            }
            ChronologyReport::Safe(_) => panic!("expected CTC in outward star tree"),
        }

        // Counterexample B: uniform 0.70c outward tree S0->S1->S2 vs S0->S3
        let mut net_b = StaticNetwork::new();
        let k70 = linelayer_shift_per_ly(0.70);
        let s0_1 = net_b.add_mouth("S0_1", Vec3::new(0.0, 0.0, 0.0), 100.0, 1e17, Some(0));
        let s1_in = net_b.add_mouth("S1_in", Vec3::new(6.0, 8.0, 0.0), 100.0, 1e17, Some(1));
        let s1_out = net_b.add_mouth("S1_out", Vec3::new(6.0, 8.001, 0.0), 100.0, 1e17, Some(1));
        let s2 = net_b.add_mouth("S2", Vec3::new(10.0, 0.2, 0.0), 100.0, 1e17, Some(2));
        let s0_3 = net_b.add_mouth("S0_3", Vec3::new(0.0, -0.001, 0.0), 100.0, 1e17, Some(0));
        let s3 = net_b.add_mouth("S3", Vec3::new(10.0, 0.0, 0.0), 100.0, 1e17, Some(3));

        let d01 = s1_in_dist(Vec3::ZERO, Vec3::new(6.0, 8.0, 0.0));
        let d12 = s1_in_dist(Vec3::new(6.0, 8.001, 0.0), Vec3::new(10.0, 0.2, 0.0));
        net_b.add_bidirectional_wormhole(s0_1, s1_in, k70 * d01);
        net_b.add_bidirectional_wormhole(s1_out, s2, k70 * d12);
        net_b.add_bidirectional_wormhole(s0_3, s3, k70 * 10.0);

        match net_b.check_chronology(true) {
            ChronologyReport::Violated(v) => {
                assert!(v.is_strict_ctc);
                assert!(v.cycle_weight < -3.3, "got {}", v.cycle_weight);
            }
            ChronologyReport::Safe(_) => panic!("expected CTC in uniform-speed dogleg tree"),
        }
    }

    fn s1_in_dist(a: Vec3, b: Vec3) -> f64 {
        a.dist(b)
    }

    #[test]
    fn visser_roman_ring_subcritical_certifies_foliation_and_supercritical_collapses_weakest() {
        // 4-wormhole Visser Roman ring on a square of side 10 ly with relay mouth spacing l = 1.0 ly:
        let build_ring = |shift_t: f64| -> StaticNetwork {
            let mut net = StaticNetwork::new();
            let corners = [
                Vec3::new(0.0, 0.0, 0.0),
                Vec3::new(10.0, 0.0, 0.0),
                Vec3::new(10.0, 0.0, 0.0),
            ];
            let _ = corners;
            // Place 4 wormholes around a big square: exit i is distance l = 1.0 ly from entry i+1
            let entries = [
                Vec3::new(0.5, 0.0, 0.0),
                Vec3::new(10.0, 0.5, 0.0),
                Vec3::new(9.5, 10.0, 0.0),
                Vec3::new(0.0, 9.5, 0.0),
            ];
            let exits = [
                Vec3::new(9.5, 0.0, 0.0),
                Vec3::new(10.0, 9.5, 0.0),
                Vec3::new(0.5, 10.0, 0.0),
                Vec3::new(0.0, 0.5, 0.0),
            ];
            // Ambient gap from exit[i] to entry[(i+1)%4] has length sqrt(0.5^2 + 0.5^2) = sqrt(0.5) = 0.70710678 ly!
            let masses = [5e17, 2e17, 1e17, 8e17]; // wormhole 2 is the smallest!
            for i in 0..4 {
                let u = net.add_mouth(format!("in_{i}"), entries[i], 100.0, masses[i], Some(i));
                let v = net.add_mouth(format!("out_{i}"), exits[i], 100.0, masses[i], Some((i + 1) % 4));
                // Traversal u -> v jumps backward by `-shift_t`:
                net.add_bidirectional_wormhole(u, v, -shift_t);
            }
            net
        };

        // Gap = sqrt(0.5) = 0.70710678 ly. Sub-critical T = 0.60 ly (κ* = 0.60 / 0.7071 = 0.8485 < 1):
        let net_safe = build_ring(0.60);
        match net_safe.check_chronology(true) {
            ChronologyReport::Safe(cert) => {
                assert!(net_safe.verify_certificate(&cert, 1e-9));
                let expected_kappa = 0.60 / 0.5_f64.sqrt();
                assert!((cert.kappa - expected_kappa).abs() < 1e-6, "kappa = {}", cert.kappa);
            }
            ChronologyReport::Violated(v) => panic!("expected safe ring, got {v:?}"),
        }

        // Super-critical T = 0.75 ly > 0.7071 ly: Visser collapse kills weakest wormhole (#2, mass 1e17)!
        let mut net_unsafe = build_ring(0.75);
        let collapses = net_unsafe.simulate_visser_collapse();
        assert_eq!(collapses.len(), 1);
        assert_eq!(collapses[0].wormhole_id, 2);
        assert!(matches!(net_unsafe.check_chronology(true), ChronologyReport::Safe(_)));
    }

    #[test]
    fn energetic_chain_collapse_triggers_within_1368_au() {
        let mut net = StaticNetwork::new();
        // Wormhole 0 is a CTC (distance 0.5 ly, shift 1.0 yr), mass 1e18 kg:
        let a0 = net.add_mouth("a0", Vec3::new(0.0, 0.0, 0.0), 100.0, 1e18, None);
        let b0 = net.add_mouth("b0", Vec3::new(0.5, 0.0, 0.0), 100.0, 1e18, None);
        net.add_bidirectional_wormhole(a0, b0, -1.0);

        // Wormhole 1 is completely chronology-safe (dt = 0, distance 20 ly), equal mass 1e18 kg,
        // but mouth a1 sits only 1000 AU (< 1368 AU!) from a0:
        let a1 = net.add_mouth("a1", Vec3::new(1000.0 / AU_PER_LY, 0.0, 0.0), 100.0, 1e18, None);
        let b1 = net.add_mouth("b1", Vec3::new(20.0, 0.0, 0.0), 100.0, 1e18, None);
        net.add_bidirectional_wormhole(a1, b1, 0.0);

        let events = net.simulate_visser_collapse();
        assert_eq!(events.len(), 2);
        assert_eq!(events[0].wormhole_id, 0);
        assert_eq!(events[1].wormhole_id, 1);
        assert!(matches!(events[1].cause, CollapseCause::EnergeticCascade { .. }));
    }
}
