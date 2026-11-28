//! Moving-mouth relativistic worldline network chronology engine (CHRONOLOGY.md §I.1 & Part II):
//! - Piecewise-inertial worldlines `γ_m(τ)` parameterized by proper time `τ`.
//! - Exact monotone light-cone arrival operator `T_{v -> u}(τ)` with binary search over segments
//!   and closed-form cancellation-free intersection inside the active segment.
//! - Certified continuous-interval branch-and-bound verifier (`F_C(τ_a) > τ_b` proves `F_C(τ) > τ`
//!   for all `τ ∈ [τ_a, τ_b]`) and Brent/bisection chronology-horizon root finder.

use crate::spacetime::{Event4, InertialRay, Vec3};

#[derive(Clone, Debug)]
pub struct WorldlineSegment {
    pub tau_start: f64,
    pub tau_end: f64,
    pub ray: InertialRay,
}

#[derive(Clone, Debug)]
pub struct PiecewiseWorldline {
    pub label: String,
    pub segments: Vec<WorldlineSegment>,
}

impl PiecewiseWorldline {
    /// Eternal inertial worldline `γ(τ) = p0 + (γ τ, γ v τ)` on `[tau_min, tau_max]`.
    pub fn inertial(
        label: impl Into<String>,
        p0: Event4,
        vel: Vec3,
        tau_min: f64,
        tau_max: f64,
    ) -> Self {
        assert!(tau_min < tau_max);
        let base_ray = InertialRay::new(p0, vel);
        let seg_ray = InertialRay::new(base_ray.event_at(tau_min), vel);
        Self {
            label: label.into(),
            segments: vec![WorldlineSegment {
                tau_start: tau_min,
                tau_end: tau_max,
                ray: seg_ray,
            }],
        }
    }

    /// Appends a contiguous inertial cruise leg of duration `delta_tau > 0` at 3-velocity `vel`.
    pub fn push_leg(&mut self, vel: Vec3, delta_tau: f64) {
        assert!(delta_tau > 0.0);
        let last = self.segments.last().expect("at least one initial segment");
        let tau_start = last.tau_end;
        let start_ev = last.ray.event_at(last.tau_end - last.tau_start);
        self.segments.push(WorldlineSegment {
            tau_start,
            tau_end: tau_start + delta_tau,
            ray: InertialRay::new(start_ev, vel),
        });
    }

    pub fn tau_min(&self) -> f64 {
        self.segments.first().unwrap().tau_start
    }

    pub fn tau_max(&self) -> f64 {
        self.segments.last().unwrap().tau_end
    }

    pub fn event_at(&self, tau: f64) -> Option<Event4> {
        if tau < self.tau_min() || tau > self.tau_max() {
            return None;
        }
        let idx = self
            .segments
            .partition_point(|s| s.tau_end < tau)
            .min(self.segments.len() - 1);
        let seg = &self.segments[idx];
        Some(seg.ray.event_at(tau - seg.tau_start))
    }

    /// Instantaneous 4-velocity `(gamma, vel)` on the segment active at proper time `tau`.
    pub fn velocity_at(&self, tau: f64) -> Option<(f64, Vec3)> {
        if tau < self.tau_min() || tau > self.tau_max() {
            return None;
        }
        let idx = self
            .segments
            .partition_point(|s| s.tau_end < tau)
            .min(self.segments.len() - 1);
        let seg = &self.segments[idx];
        Some((seg.ray.gamma, seg.ray.vel))
    }

    /// Exact earliest causal arrival proper time `T_u(src) ∈ [tau_min, tau_max]`:
    /// `inf { τ' ∈ [tau_min, tau_max] : t_u(τ') - src.t >= ‖x_u(τ') - src.x‖ }`.
    pub fn earliest_causal_arrival(&self, src: Event4) -> Option<f64> {
        let f_at = |ev: Event4| -> f64 { (ev.t - src.t) - ev.x.dist(src.x) };

        let first_ev = self.segments.first()?.ray.p0;
        if f_at(first_ev) >= 0.0 {
            // Entire worldline segment domain is already inside J^+(src)!
            return Some(self.tau_min());
        }

        let last = self.segments.last()?;
        let last_ev = last.ray.event_at(last.tau_end - last.tau_start);
        if f_at(last_ev) < 0.0 {
            return None;
        }

        // Monotonicity (Lemma 1(1)) lets us binary-search the unique segment crossing `f = 0`:
        let seg_idx = self.segments.partition_point(|seg| {
            let end_ev = seg.ray.event_at(seg.tau_end - seg.tau_start);
            f_at(end_ev) < 0.0
        });
        let seg = &self.segments[seg_idx];
        let local_tau = seg.ray.earliest_causal_arrival(src);
        let clamped = local_tau.clamp(0.0, seg.tau_end - seg.tau_start);
        Some(seg.tau_start + clamped)
    }

    /// Exact latest proper time `τ ∈ [tau_min, tau_max]` on this worldline lying in the
    /// ambient causal past `J^-(obs)` (`obs.t - t(τ) >= ‖obs.x - x(τ)‖`), or `None` if even
    /// the worldline's birth event at `tau_min` has not yet entered `J^-(obs)`.
    pub fn latest_causal_emission(&self, obs: Event4) -> Option<f64> {
        let g_at = |ev: Event4| -> f64 { (obs.t - ev.t) - obs.x.dist(ev.x) };

        let first_ev = self.segments.first()?.ray.p0;
        if g_at(first_ev) < 0.0 {
            return None;
        }

        let last = self.segments.last()?;
        let last_ev = last.ray.event_at(last.tau_end - last.tau_start);
        if g_at(last_ev) >= 0.0 {
            return Some(self.tau_max());
        }

        // `g_at(γ(τ))` is strictly decreasing in τ; find the unique segment where `g_at(end) < 0`:
        let seg_idx = self.segments.partition_point(|seg| {
            let end_ev = seg.ray.event_at(seg.tau_end - seg.tau_start);
            g_at(end_ev) >= 0.0
        });
        let seg = &self.segments[seg_idx];
        let local_tau = seg.ray.latest_causal_emission(obs);
        let clamped = local_tau.clamp(0.0, seg.tau_end - seg.tau_start);
        Some(seg.tau_start + clamped)
    }

    /// Boosts every segment of this piecewise-inertial worldline into a frame moving at `vel`,
    /// preserving all proper-time breakpoints `[tau_start, tau_end]` identically.
    pub fn boost(&self, vel: Vec3) -> Self {
        let segments = self
            .segments
            .iter()
            .map(|seg| {
                let dur = (seg.tau_end - seg.tau_start).max(1.0);
                let p0_b = seg.ray.p0.boost(vel);
                let p1_b = seg.ray.event_at(dur).boost(vel);
                let dt_b = p1_b.t - p0_b.t;
                let v_b = p1_b.x.sub(p0_b.x).scale(1.0 / dt_b);
                WorldlineSegment {
                    tau_start: seg.tau_start,
                    tau_end: seg.tau_end,
                    ray: InertialRay::new(p0_b, v_b),
                }
            })
            .collect();
        Self {
            label: self.label.clone(),
            segments,
        }
    }
}

#[derive(Clone, Debug)]
pub struct WorldlineThroat {
    pub id: usize,
    pub wormhole_id: usize,
    pub src: usize,
    pub dst: usize,
    /// `φ_e(τ) = τ + clock_offset + throat_delay`.
    pub clock_offset: f64,
    pub throat_delay: f64,
    pub inverse: Option<usize>,
}

impl WorldlineThroat {
    #[inline]
    pub fn transfer(&self, tau_in: f64) -> f64 {
        tau_in + self.clock_offset + self.throat_delay
    }
}

#[derive(Clone, Debug)]
pub struct MovingCycleScan {
    pub cycle: Vec<usize>,
    /// Minimum of `F_C(τ) - τ` over the scanned proper-time window.
    pub min_shift: f64,
    pub argmin_tau: f64,
    /// Earliest `τ_crit` where `F_C(τ_crit) <= τ_crit`, if a violation occurs.
    pub first_horizon_tau: Option<f64>,
    pub intervals_evaluated: usize,
}

#[derive(Clone, Debug, Default)]
pub struct WorldlineNetwork {
    pub mouths: Vec<PiecewiseWorldline>,
    pub throats: Vec<WorldlineThroat>,
    pub num_wormholes: usize,
}

impl WorldlineNetwork {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_mouth(&mut self, wl: PiecewiseWorldline) -> usize {
        let id = self.mouths.len();
        self.mouths.push(wl);
        id
    }

    /// Adds a bidirectional wormhole identifying proper time `τ` on `u` with `τ + clock_offset` on `v`
    /// (zero offset when both mouths' clocks are synchronized at creation at a Weylforge).
    pub fn add_bidirectional_wormhole(
        &mut self,
        u: usize,
        v: usize,
        clock_offset_u_to_v: f64,
        throat_delay: f64,
    ) -> usize {
        let wh_id = self.num_wormholes;
        self.num_wormholes += 1;
        let fwd = self.throats.len();
        let rev = fwd + 1;
        self.throats.push(WorldlineThroat {
            id: fwd,
            wormhole_id: wh_id,
            src: u,
            dst: v,
            clock_offset: clock_offset_u_to_v,
            throat_delay,
            inverse: Some(rev),
        });
        self.throats.push(WorldlineThroat {
            id: rev,
            wormhole_id: wh_id,
            src: v,
            dst: u,
            clock_offset: -clock_offset_u_to_v,
            throat_delay,
            inverse: Some(fwd),
        });
        wh_id
    }

    /// Evaluates the one-turn earliest-arrival map `F_C(τ_1)` around `cycle`.
    pub fn round_trip(&self, cycle: &[usize], tau_start: f64) -> Option<f64> {
        let first_src = self.throats[*cycle.first()?].src;
        if tau_start < self.mouths[first_src].tau_min()
            || tau_start > self.mouths[first_src].tau_max()
        {
            return None;
        }
        let mut tau = tau_start;
        for idx in 0..cycle.len() {
            let e = &self.throats[cycle[idx]];
            let e_next = &self.throats[cycle[(idx + 1) % cycle.len()]];
            let tau_exit = e.transfer(tau);
            let exit_ev = self.mouths[e.dst].event_at(tau_exit)?;
            tau = self.mouths[e_next.src].earliest_causal_arrival(exit_ev)?;
        }
        Some(tau)
    }

    /// Certifies `F_C(τ) > τ` across `[tau_lo, tau_hi]` using exact monotone interval pruning
    /// (`F_C(a) > b` certifies the entire continuous interval `[a, b]`, proven in `Chronology.lean`)
    /// or finds the earliest chronology-horizon crossing `F_C(τ_crit) = τ_crit` to tolerance `tol`.
    pub fn scan_cycle(
        &self,
        cycle: &[usize],
        tau_lo: f64,
        tau_hi: f64,
        tol: f64,
    ) -> MovingCycleScan {
        assert!(!cycle.is_empty() && tau_lo <= tau_hi && tol > 0.0);
        let mut min_shift = f64::INFINITY;
        let mut argmin_tau = tau_lo;
        let mut first_horizon_tau = None;
        let mut evals = 0usize;
        let viol_min_grid = ((tau_hi - tau_lo) * 1e-3).max(tol);

        // Explicit stack ordered right-to-left so popping visits left-to-right (chronological order!):
        let mut stack = vec![(tau_lo, tau_hi)];
        while let Some((a, b)) = stack.pop() {
            evals += 1;
            let Some(fa) = self.round_trip(cycle, a) else {
                if b - a > viol_min_grid {
                    let mid = 0.5 * (a + b);
                    stack.push((mid, b));
                    stack.push((a, mid));
                }
                continue;
            };
            let shift_a = fa - a;
            if shift_a < min_shift {
                min_shift = shift_a;
                argmin_tau = a;
            }

            if shift_a <= tol && first_horizon_tau.is_none() {
                first_horizon_tau = Some(a);
            }

            // Certified monotone pruning: since `F_C` is strictly increasing, `F_C(τ) >= F_C(a)`
            // for all `τ ∈ [a, b]`, so `F_C(τ) - τ >= F_C(a) - b` across `[a, b]`!
            let lower_bound_on_ab = fa - b;
            if lower_bound_on_ab > tol {
                // Entire interval [a, b] is mathematically certified CTC-free and horizon-free!
                continue;
            }

            // Once `first_horizon_tau` is already pinpointed to `tol`, do not subdivide below `viol_min_grid`:
            let stop_width = if first_horizon_tau.is_some() {
                viol_min_grid
            } else {
                tol
            };

            if b - a <= stop_width {
                if let Some(fb) = self.round_trip(cycle, b) {
                    let shift_b = fb - b;
                    if shift_b < min_shift {
                        min_shift = shift_b;
                        argmin_tau = b;
                    }
                    if shift_b <= tol && first_horizon_tau.is_none() {
                        first_horizon_tau = Some(b);
                    }
                }
                continue;
            }

            // Step to `fa - 2*tol` when inside `(a, b)` so `[a, split]` certifies immediately on pop:
            let target = fa - 2.0 * tol;
            let split = if target > a + 0.1 * (b - a) && target < b - 0.1 * (b - a) {
                target
            } else {
                0.5 * (a + b)
            };
            stack.push((split, b));
            stack.push((a, split));
        }

        MovingCycleScan {
            cycle: cycle.to_vec(),
            min_shift,
            argmin_tau,
            first_horizon_tau,
            intervals_evaluated: evals,
        }
    }

    /// Enumerates all reduced simple cycles (visiting pairwise-distinct entry mouths, Theorem 2)
    /// up to `max_hops` and scans each over `[tau_lo, tau_hi]`.
    pub fn scan_all_simple_cycles(
        &self,
        tau_lo: f64,
        tau_hi: f64,
        max_hops: usize,
        tol: f64,
    ) -> Vec<MovingCycleScan> {
        let max_len = max_hops.min(self.mouths.len()).max(1);
        let mut results = Vec::new();
        let mut path: Vec<usize> = Vec::new();
        let mut visited_mouths = vec![false; self.mouths.len()];

        fn dfs(
            net: &WorldlineNetwork,
            start_throat: usize,
            max_len: usize,
            tau_lo: f64,
            tau_hi: f64,
            tol: f64,
            path: &mut Vec<usize>,
            visited_mouths: &mut [bool],
            results: &mut Vec<MovingCycleScan>,
        ) {
            let last_t = *path.last().unwrap();
            let first_t = path[0];
            // Record canonical cycle (`first_t == min throat id in cycle`) if non-backtracking at closure:
            let non_backtracking_close = net.throats[last_t].inverse != Some(first_t)
                || (net.throats[last_t].throat_delay + net.throats[first_t].throat_delay) > tol;
            if non_backtracking_close {
                results.push(net.scan_cycle(path, tau_lo, tau_hi, tol));
            }
            if path.len() == max_len {
                return;
            }
            for next_t in (start_throat + 1)..net.throats.len() {
                if net.throats[last_t].inverse == Some(next_t)
                    && (net.throats[last_t].throat_delay + net.throats[next_t].throat_delay) <= tol
                {
                    continue;
                }
                let next_mouth = net.throats[next_t].src;
                if !visited_mouths[next_mouth] {
                    visited_mouths[next_mouth] = true;
                    path.push(next_t);
                    dfs(
                        net,
                        start_throat,
                        max_len,
                        tau_lo,
                        tau_hi,
                        tol,
                        path,
                        visited_mouths,
                        results,
                    );
                    path.pop();
                    visited_mouths[next_mouth] = false;
                }
            }
        }

        for start_t in 0..self.throats.len() {
            let m0 = self.throats[start_t].src;
            visited_mouths[m0] = true;
            path.push(start_t);
            dfs(
                self,
                start_t,
                max_len,
                tau_lo,
                tau_hi,
                tol,
                &mut path,
                &mut visited_mouths,
                &mut results,
            );
            path.pop();
            visited_mouths[m0] = false;
        }
        results
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn comoving_wormhole_at_0_8c_is_certified_safe_without_snapshot_false_positive() {
        // Rest-frame separation L' = 10 ly, synchronized in rest frame (clock_offset = 0).
        // Boosted to v = +0.8c (γ = 5/3):
        //   γ_A(τ) = (5/3 τ, 4/3 τ, 0, 0)
        //   γ_B(τ) = (5/3 (τ + 8), 5/3 (10 + 0.8 τ), 0, 0) = (5/3 τ + 40/3, 4/3 τ + 50/3, 0, 0)
        // Equal-t snapshot has d_snap = 6 ly and |Δt_wh| = 13.333 yr > 6 ly (false positive!),
        // whereas exact `WorldlineNetwork` proves F_C(τ) - τ = +10.0 ly everywhere!
        let v = 0.8_f64;
        let gamma = 1.0 / (1.0 - v * v).sqrt();
        let l_rest = 10.0;

        let mut net = WorldlineNetwork::new();
        let m_a = net.add_mouth(PiecewiseWorldline::inertial(
            "A",
            Event4::new(0.0, Vec3::ZERO),
            Vec3::new(v, 0.0, 0.0),
            -100.0,
            200.0,
        ));
        let m_b = net.add_mouth(PiecewiseWorldline::inertial(
            "B",
            Event4::new(gamma * v * l_rest, Vec3::new(gamma * l_rest, 0.0, 0.0)),
            Vec3::new(v, 0.0, 0.0),
            -100.0,
            200.0,
        ));
        net.add_bidirectional_wormhole(m_a, m_b, 0.0, 0.0);

        let scans = net.scan_all_simple_cycles(-50.0, 50.0, 2, 1e-9);
        assert_eq!(scans.len(), 2); // [A->B] and [B->A]
        for s in &scans {
            assert!(s.first_horizon_tau.is_none());
            assert!(
                (s.min_shift - l_rest).abs() < 1e-9,
                "expected exact Lorentz-invariant shift {l_rest}, got {}",
                s.min_shift
            );
            // Notice how few evaluations certified a 100-year continuous interval (= 10 causal steps!):
            assert!(s.intervals_evaluated <= 25, "evals = {}", s.intervals_evaluated);
        }
    }

    #[test]
    fn two_zero_offset_wormholes_in_relative_motion_form_ansible_ctc() {
        // CHRONOLOGY.md §I.1.4(2) & OA FTL FAQ Alice-Bob-Carol trilemma:
        // Wormhole 1 at rest in F: A1(0,0,0), B1(10,0,0), synchronized in F (clock_offset = 0).
        // Wormhole 2 moving at +0.6c in x, offset in y by 0.2 ly, synchronized in its OWN rest frame F'
        // with rest separation L' = 12.5 ly (so Lorentz-contracted separation in F is 12.5 / 1.25 = 10 ly!):
        // Neither wormhole has any clock offset in its own rest frame, yet passing near τ = 0 forms a CTC!
        let v = 0.6_f64;
        let gamma = 1.25_f64;
        let l_rest = 12.5_f64;

        let mut net = WorldlineNetwork::new();
        let a1 = net.add_mouth(PiecewiseWorldline::inertial(
            "A1",
            Event4::new(0.0, Vec3::new(0.0, 0.0, 0.0)),
            Vec3::ZERO,
            -50.0,
            100.0,
        ));
        let b1 = net.add_mouth(PiecewiseWorldline::inertial(
            "B1",
            Event4::new(0.0, Vec3::new(10.0, 0.0, 0.0)),
            Vec3::ZERO,
            -50.0,
            100.0,
        ));
        // In F, γ_A2(τ') = (γ τ', γ v τ', 0.2, 0), γ_B2(τ') = (γ(τ' + v L'), γ(L' + v τ'), 0.2, 0)
        // Wait: to step backward in F-time, B2 -> A2 jumps from t = γ(τ' + v L') down to t = γ τ'
        // (a jump of -γ v L' = -1.25 * 0.6 * 12.5 = -9.375 yr across 10 ly!).
        let a2 = net.add_mouth(PiecewiseWorldline::inertial(
            "A2",
            Event4::new(0.0, Vec3::new(0.0, 0.2, 0.0)),
            Vec3::new(v, 0.0, 0.0),
            -50.0,
            100.0,
        ));
        let b2 = net.add_mouth(PiecewiseWorldline::inertial(
            "B2",
            Event4::new(gamma * v * l_rest, Vec3::new(gamma * l_rest, 0.2, 0.0)),
            Vec3::new(v, 0.0, 0.0),
            -50.0,
            100.0,
        ));
        net.add_bidirectional_wormhole(a1, b1, 0.0, 0.0); // throat 0: A1->B1, throat 1: B1->A1
        net.add_bidirectional_wormhole(a2, b2, 0.0, 0.0); // throat 2: A2->B2, throat 3: B2->A2

        // Cycle: A1 -> B1 (throat 0) ~~> B2 -> A2 (throat 3) ~~> A1
        // Exact analytic minimum (at entry time h = J/2 = 4.6875 yr, where J = γ v L' = 9.375 yr):
        //   min(F_C(τ) - τ) = -J + 2 * sqrt(0.2^2 + (0.6 * J / 2)^2) = -3.73579528 yr < 0!
        let scan = net.scan_cycle(&[0, 3], -20.0, 20.0, 1e-7);
        assert!(scan.first_horizon_tau.is_some());
        let exact_min = -9.375 + 2.0 * (0.04_f64 + (0.6 * 4.6875_f64).powi(2)).sqrt();
        assert!(
            (scan.min_shift - exact_min).abs() < 1e-3,
            "expected analytic min_shift {exact_min}, got {}",
            scan.min_shift
        );
    }

    #[test]
    fn getchell_return_linelayer_hits_chronology_horizon_at_exact_5_799_ly() {
        // CHRONOLOGY.md Part III §2.5:
        // Wormhole 1 already deployed 10 ly at 0.7c: A1 at x=0, B1 at x=10, B1 lags A1 by σ1 = 4.083713 yr
        // (so entering B1 at proper time τ exits A1 at t = τ - σ1, or setting both mouths at rest with
        // clock_offset(B1 -> A1) = -σ1).
        // Wormhole 2 created at S1 (x=10) at t=0: B2 stays at x=10, A2 flies toward x=0 at -0.7c!
        let d = 10.0_f64;
        let beta = 0.7_f64;
        let gamma = 1.0 / (1.0 - beta * beta).sqrt();
        let sigma1 = (d / beta) * (1.0 - 1.0 / gamma);

        let mut net = WorldlineNetwork::new();
        let a1 = net.add_mouth(PiecewiseWorldline::inertial(
            "A1_home",
            Event4::new(0.0, Vec3::new(0.0, 0.0, 0.0)),
            Vec3::ZERO,
            -20.0,
            40.0,
        ));
        let b1 = net.add_mouth(PiecewiseWorldline::inertial(
            "B1_far",
            Event4::new(0.0, Vec3::new(d, 0.0, 0.0)),
            Vec3::ZERO,
            -20.0,
            40.0,
        ));
        let b2 = net.add_mouth(PiecewiseWorldline::inertial(
            "B2_far",
            Event4::new(0.0, Vec3::new(d, 0.0, 0.0)),
            Vec3::ZERO,
            0.0,
            40.0,
        ));
        let a2 = net.add_mouth(PiecewiseWorldline::inertial(
            "A2_linelayer",
            Event4::new(0.0, Vec3::new(d, 0.0, 0.0)),
            Vec3::new(-beta, 0.0, 0.0),
            0.0,
            20.0,
        ));

        net.add_bidirectional_wormhole(a1, b1, sigma1, 0.0); // throat 1 is B1 -> A1 (offset -sigma1)
        net.add_bidirectional_wormhole(a2, b2, 0.0, 0.0);    // throat 2 is A2 -> B2 (offset 0 in proper time!)

        // Cycle [2, 1]: enter moving A2(τ) -> exit B2(τ) ~~0~~> enter B1(τ) -> exit A1(τ - σ1) ~~light~~> A2(τ')
        let scan = net.scan_cycle(&[2, 1], 0.0, 10.2, 1e-9);
        let tau_crit = scan.first_horizon_tau.expect("horizon must form in flight");
        let ev_crit = net.mouths[a2].event_at(tau_crit).unwrap();
        let x_crit = ev_crit.x.0[0];
        let analytic_x = d * (2.0 * gamma - 2.0) / (gamma * (1.0 + beta) - 1.0);
        assert!((x_crit - analytic_x).abs() < 1e-7, "x_crit = {x_crit} vs {analytic_x}");
        assert!((x_crit - 5.79916).abs() < 1e-4, "x_crit = {x_crit}");
    }
}
