//! Moving mouths in Minkowski spacetime. [`WorldlineNetwork::scan_fifo`] bounds
//! nonempty reduced returns by layered FIFO propagation and interval subdivision.
//! The scalar trajectory methods and explicit cycle diagnostics provide floating
//! point estimates. Proper-time domains and mouth lifetimes are closed.

pub use crate::spacetime::WorldlineSegmentKind;
use crate::spacetime::{
    inertial_arrival_offset, Event4, InertialRay, Interval, IntervalEvent, Vec3,
};

#[derive(Clone, Debug)]
pub struct WorldlineSegment {
    pub(crate) tau_start: f64,
    pub(crate) tau_end: f64,
    /// Initial event and tangent, also used for the scalar trajectory.
    pub(crate) ray: InertialRay,
    kind: WorldlineSegmentKind,
    // Exact joins can fall between f64s. Keep the enclosure obtained from
    // the preceding segment, including in copies truncated by a caller.
    start_enclosure: IntervalEvent,
}

impl WorldlineSegment {
    pub fn proper_time_domain(&self) -> Interval {
        Interval::new(self.tau_start, self.tau_end)
    }
    pub fn initial_ray(&self) -> &InertialRay {
        &self.ray
    }
    pub fn kind(&self) -> WorldlineSegmentKind {
        self.kind
    }

    pub(crate) fn retarget_inertial(
        &mut self,
        p0: Event4,
        vel: Vec3,
        tau_start: f64,
        tau_end: f64,
    ) {
        self.tau_start = tau_start;
        self.tau_end = tau_end;
        self.ray = InertialRay::new(p0, vel);
        self.kind = WorldlineSegmentKind::Inertial;
        self.start_enclosure = IntervalEvent::from_event(p0);
    }

    fn event(&self, tau: f64) -> Event4 {
        let d = self.kind.displacement(self.ray.vel, tau - self.tau_start);
        Event4::new(self.ray.p0.t + d.t, self.ray.p0.x.add(d.x))
    }

    fn event_enclosure(&self, tau: f64) -> IntervalEvent {
        let dtau = Interval::point(tau) - Interval::point(self.tau_start);
        self.start_enclosure + self.kind.displacement_enclosure(self.ray.vel, dtau)
    }
}

#[derive(Clone, Debug)]
pub struct PiecewiseWorldline {
    pub label: String,
    pub(crate) segments: Vec<WorldlineSegment>,
}

impl PiecewiseWorldline {
    /// Segment geometry is read-only to preserve the enclosed joins.
    pub fn segments(&self) -> &[WorldlineSegment] {
        &self.segments
    }

    /// Inertial worldline with event `p0` at proper time zero.
    pub fn inertial(
        label: impl Into<String>,
        p0: Event4,
        vel: Vec3,
        tau_min: f64,
        tau_max: f64,
    ) -> Self {
        assert!(p0.t.is_finite() && p0.x.0.into_iter().all(f64::is_finite));
        assert!(tau_min.is_finite() && tau_max.is_finite() && tau_min < tau_max);
        let kind = WorldlineSegmentKind::Inertial;
        assert!(kind.is_valid(vel));
        let base = InertialRay::new(p0, vel);
        Self {
            label: label.into(),
            segments: vec![WorldlineSegment {
                tau_start: tau_min,
                tau_end: tau_max,
                ray: InertialRay::new(base.event_at(tau_min), vel),
                kind,
                start_enclosure: IntervalEvent::from_event(p0)
                    + kind.displacement_enclosure(vel, Interval::point(tau_min)),
            }],
        }
    }

    /// Appends an inertial cruise with the supplied velocity.
    pub fn push_leg(&mut self, vel: Vec3, delta_tau: f64) {
        self.push_segment(WorldlineSegmentKind::Inertial, vel, delta_tau);
    }

    /// Accelerates for `delta_tau` years from the terminal velocity rounded to f64.
    /// The direction is measured in the instantaneous initial rest frame and
    /// the proper acceleration in light-years per year squared.
    pub fn push_rindler(&mut self, proper_accel: f64, rest_direction: Vec3, delta_tau: f64) {
        let (_, vel) = self.velocity_at(self.tau_max()).unwrap();
        self.push_segment(
            WorldlineSegmentKind::Rindler {
                proper_accel,
                rest_direction,
            },
            vel,
            delta_tau,
        );
    }

    fn push_segment(&mut self, kind: WorldlineSegmentKind, vel: Vec3, delta_tau: f64) {
        assert!(kind.is_valid(vel) && delta_tau.is_finite() && delta_tau > 0.0);
        let last = self.segments.last().expect("at least one initial segment");
        let tau_start = last.tau_end;
        let tau_end = tau_start + delta_tau;
        assert!(tau_end.is_finite() && tau_start < tau_end);
        self.segments.push(WorldlineSegment {
            tau_start,
            tau_end,
            ray: InertialRay::new(last.event(tau_start), vel),
            kind,
            start_enclosure: last.event_enclosure(tau_start),
        });
    }

    pub fn tau_min(&self) -> f64 {
        self.segments.first().unwrap().tau_start
    }

    pub fn tau_max(&self) -> f64 {
        self.segments.last().unwrap().tau_end
    }

    fn segment_at(&self, tau: f64) -> Option<&WorldlineSegment> {
        if !(self.tau_min()..=self.tau_max()).contains(&tau) {
            return None;
        }
        self.segments
            .get(self.segments.partition_point(|s| s.tau_end < tau))
    }

    pub fn event_at(&self, tau: f64) -> Option<Event4> {
        self.segment_at(tau).map(|seg| seg.event(tau))
    }

    /// Instantaneous Lorentz factor and coordinate velocity.
    pub fn velocity_at(&self, tau: f64) -> Option<(f64, Vec3)> {
        let seg = self.segment_at(tau)?;
        Some(seg.kind.velocity_at(seg.ray.vel, tau - seg.tau_start))
    }

    /// Scalar estimate of the earliest future light-cone hit on the closed lifetime.
    pub fn earliest_causal_arrival(&self, src: Event4) -> Option<f64> {
        let margin = |ev: Event4| (ev.t - src.t) - ev.x.dist(src.x);
        if margin(self.segments.first()?.ray.p0) >= 0.0 {
            return Some(self.tau_min());
        }
        let idx = self
            .segments
            .partition_point(|s| margin(s.event(s.tau_end)) < 0.0);
        let seg = self.segments.get(idx)?;
        match seg.kind {
            WorldlineSegmentKind::Inertial => Some(
                (seg.tau_start + seg.ray.earliest_causal_arrival(src))
                    .clamp(seg.tau_start, seg.tau_end),
            ),
            WorldlineSegmentKind::Rindler { .. } => Some(
                monotone_cut(seg.tau_start, seg.tau_end, |tau| {
                    margin(seg.event(tau)) < 0.0
                })
                .1,
            ),
        }
    }

    /// Scalar estimate of the latest emission in the causal past of `obs`.
    pub fn latest_causal_emission(&self, obs: Event4) -> Option<f64> {
        let margin = |ev: Event4| (obs.t - ev.t) - obs.x.dist(ev.x);
        if margin(self.segments.first()?.ray.p0) < 0.0 {
            return None;
        }
        let idx = self
            .segments
            .partition_point(|s| margin(s.event(s.tau_end)) >= 0.0);
        let Some(seg) = self.segments.get(idx) else {
            return Some(self.tau_max());
        };
        match seg.kind {
            WorldlineSegmentKind::Inertial => Some(
                (seg.tau_start + seg.ray.latest_causal_emission(obs))
                    .clamp(seg.tau_start, seg.tau_end),
            ),
            WorldlineSegmentKind::Rindler { .. } => Some(
                monotone_cut(seg.tau_start, seg.tau_end, |tau| {
                    margin(seg.event(tau)) >= 0.0
                })
                .0,
            ),
        }
    }

    /// Interval for the earliest arrival, with `+infinity` for a missed lifetime.
    /// Bounds include all source events in the supplied box. Each successful
    /// segment can reduce the upper bound even if an earlier segment is ambiguous.
    pub fn arrival_enclosure(&self, source: IntervalEvent) -> Interval {
        let mut earliest = unreachable();
        for seg in &self.segments {
            let start = seg.tau_start;
            let end = seg.tau_end;
            let hit = match seg.kind {
                WorldlineSegmentKind::Inertial => {
                    let root = Interval::point(start)
                        + inertial_arrival_offset(seg.ray.vel, seg.start_enclosure, source);
                    if root.lo > end {
                        continue;
                    }
                    Interval::new(
                        root.lo.max(start),
                        if root.hi <= end {
                            root.hi.max(start)
                        } else {
                            f64::INFINITY
                        },
                    )
                }
                WorldlineSegmentKind::Rindler { .. } => {
                    let margin = |tau| seg.event_enclosure(tau).cone_margin_from(source);
                    let last = margin(end);
                    if last.hi < 0.0 {
                        continue;
                    }
                    let first = margin(start);
                    let lower = if first.hi >= 0.0 {
                        start
                    } else {
                        monotone_cut(start, end, |tau| margin(tau).hi < 0.0).0
                    };
                    let upper = if first.lo >= 0.0 {
                        start
                    } else if last.lo >= 0.0 {
                        monotone_cut(start, end, |tau| margin(tau).lo < 0.0).1
                    } else {
                        f64::INFINITY
                    };
                    Interval::new(lower, upper)
                }
            };
            earliest = min_bounds(earliest, hit);
            if earliest.hi.is_finite() {
                break;
            }
        }
        earliest
    }

    /// Boosts the trajectory, rounding the new frame's initial data to f64.
    pub fn boost(&self, vel: Vec3) -> Self {
        let mut pieces: Vec<WorldlineSegment> = Vec::with_capacity(self.segments.len());
        for seg in &self.segments {
            let u = Event4::new(seg.ray.gamma, seg.ray.vel.scale(seg.ray.gamma)).boost(vel);
            let speed = u.x.scale(1.0 / u.t);
            let p0 = pieces
                .last()
                .map_or_else(|| seg.ray.p0.boost(vel), |s| s.event(s.tau_end));
            let enclosure = pieces.last().map_or_else(
                || IntervalEvent::from_event(p0),
                |s| s.event_enclosure(s.tau_end),
            );
            pieces.push(WorldlineSegment {
                tau_start: seg.tau_start,
                tau_end: seg.tau_end,
                ray: InertialRay::new(p0, speed),
                kind: seg.kind.boosted(seg.ray.vel, vel),
                start_enclosure: enclosure,
            });
        }
        Self {
            label: self.label.clone(),
            segments: pieces,
        }
    }
}

// Only endpoints selected by certified predicates become geometric bounds.
// The iteration count controls sharpness and never asserts a sign.
fn monotone_cut(mut lo: f64, mut hi: f64, below: impl Fn(f64) -> bool) -> (f64, f64) {
    for _ in 0..64 {
        let mid = lo.midpoint(hi);
        if mid <= lo || mid >= hi {
            break;
        }
        if below(mid) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    (lo, hi)
}

fn unreachable() -> Interval {
    Interval::point(f64::INFINITY)
}

fn min_bounds(a: Interval, b: Interval) -> Interval {
    Interval::new(a.lo.min(b.lo), a.hi.min(b.hi))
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
    fn shifted(&self, mut value: Interval, reverse: bool) -> Interval {
        for shift in [self.clock_offset, self.throat_delay] {
            if shift != 0.0 {
                value = if reverse {
                    value - Interval::point(shift)
                } else {
                    value + Interval::point(shift)
                };
            }
        }
        value
    }

    #[inline]
    pub fn transfer(&self, tau_in: f64) -> f64 {
        tau_in + self.clock_offset + self.throat_delay
    }
}

#[derive(Clone, Debug)]
pub struct MovingCycleScan {
    /// Certified network result for this starting throat, including unresolved windows.
    /// Named-cycle scalar diagnostics leave this field empty.
    pub network_scan: Option<FifoHorizonScan>,
    pub cycle: Vec<usize>,
    /// Smallest sampled `F_C(τ) - τ` in the diagnostic.
    pub min_shift: f64,
    pub argmin_tau: f64,
    /// Validated witness time in a network row; tolerance-based estimate in a scalar cycle scan.
    pub first_horizon_tau: Option<f64>,
    pub intervals_evaluated: usize,
}

/// Validated cyclically reduced return through the starting mouth at `departure`.
/// The first traversal occurs at that seed. Intermediate throats can wait for opening.
#[derive(Clone, Debug)]
pub struct FifoWitness {
    pub departure: f64,
    pub throats: Vec<usize>,
    /// Certified feasible upper bound on the return time for this itinerary.
    pub arrival_upper: f64,
    /// When present every ambient leg is strictly timelike at these entry times.
    /// A finite-lifetime bottleneck can force a null leg even with spare time at return.
    pub timelike_entries: Option<Vec<f64>>,
}

/// Validated search of one closed proper-time window on every mouth.
#[derive(Clone, Debug, Default)]
pub struct FifoHorizonScan {
    /// `None` covers all starting throats. Compatibility rows each select one.
    pub starting_throat: Option<usize>,
    /// Unresolved windows up to the first witnessed departure. Adjacent windows are merged.
    /// A smooth isolated null tangency can remain here at any finite precision.
    pub unresolved: Vec<Interval>,
    pub witness: Option<FifoWitness>,
    pub windows_evaluated: usize,
}

impl FifoHorizonScan {
    /// All reduced returns of one through `|mouths|` traversals have positive slack
    /// (or are unavailable) at every seed in the window.
    pub fn certified_clear(&self) -> bool {
        self.witness.is_none() && self.unresolved.is_empty()
    }

    /// When a return was witnessed, enclose the first seed with a nonpositive return.
    pub fn first_horizon_bracket(&self) -> Option<Interval> {
        let hit = self.witness.as_ref()?.departure;
        Some(Interval::new(
            self.unresolved.first().map_or(hit, |i| i.lo.min(hit)),
            hit,
        ))
    }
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
        assert!(u < self.mouths.len() && v < self.mouths.len() && u != v);
        assert!(clock_offset_u_to_v.is_finite() && throat_delay.is_finite() && throat_delay >= 0.0);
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

    /// Earliest transfer after arrival on the source. Waiting at the source may
    /// bring an otherwise premature exit up to the destination's birth.
    fn exit_enclosure(&self, e: &WorldlineThroat, entry: Interval) -> Interval {
        if entry.lo == f64::INFINITY {
            return unreachable();
        }
        let src = &self.mouths[e.src];
        let dst = &self.mouths[e.dst];
        let transfer = |tau| e.shifted(Interval::point(tau), false);
        let last = transfer(src.tau_max());
        let viable = |tau: f64, upper: bool| {
            if tau > src.tau_max() {
                return f64::INFINITY;
            }
            let exit = transfer(tau.max(src.tau_min()));
            let bound = if upper { exit.hi } else { exit.lo };
            // The entry clock constraint is already enforced above. For
            // waiting until birth, also check that birth is reachable by death.
            let attainable_end = if upper { last.lo } else { last.hi };
            if dst.tau_min() > attainable_end || bound > dst.tau_max() {
                f64::INFINITY
            } else {
                bound.max(dst.tau_min())
            }
        };
        Interval::new(viable(entry.lo, false), viable(entry.hi, true))
    }

    /// FIFO lets the two endpoint source times bound the whole interval, even
    /// across segment changes; an unreachable upper endpoint stays infinite.
    pub fn ambient_arrival_enclosure(
        &self,
        from: usize,
        to: usize,
        departure: Interval,
    ) -> Interval {
        let emitter = &self.mouths[from];
        let Some(domain) = departure.intersect(Interval::new(emitter.tau_min(), emitter.tau_max()))
        else {
            return unreachable();
        };
        if from == to {
            return Interval::new(
                domain.lo,
                if domain == departure {
                    domain.hi
                } else {
                    f64::INFINITY
                },
            );
        }
        let at = |tau| {
            let event = emitter.segment_at(tau).unwrap().event_enclosure(tau);
            self.mouths[to].arrival_enclosure(event)
        };
        let first = at(domain.lo);
        let last = if domain != departure {
            f64::INFINITY
        } else if domain.hi == domain.lo {
            first.hi
        } else {
            at(domain.hi).hi
        };
        Interval::new(first.lo, last)
    }

    fn reduced_transition(&self, before: usize, after: usize) -> bool {
        let e = &self.throats[before];
        let f = &self.throats[after];
        !(e.inverse == Some(after)
            && f.inverse == Some(before)
            && e.throat_delay == 0.0
            && f.throat_delay == 0.0
            && e.src == f.dst
            && e.dst == f.src
            && e.clock_offset == -f.clock_offset)
    }

    fn strict_schedule(&self, cycle: &[usize], seed: f64) -> Option<Vec<f64>> {
        let mut entries = Vec::with_capacity(cycle.len());
        let mut tau = seed;
        for (i, &tid) in cycle.iter().enumerate() {
            let e = &self.throats[tid];
            let dst = &self.mouths[e.dst];
            let src = &self.mouths[e.src];
            // The first throat is pinned. Intermediate entries can wait for opening.
            if i != 0 {
                tau = tau.max(e.shifted(Interval::point(dst.tau_min()), true).hi);
            }
            if !(src.tau_min()..=src.tau_max()).contains(&tau) {
                return None;
            }
            entries.push(tau);
            let exit = e.shifted(Interval::point(tau), false);
            if exit.lo < dst.tau_min() || exit.hi > dst.tau_max() {
                return None;
            }
            let next = &self.throats[cycle[(i + 1) % cycle.len()]];
            let upper = self.ambient_arrival_enclosure(e.dst, next.src, exit).hi;
            if i + 1 == cycle.len() {
                if upper < seed {
                    return Some(entries);
                }
                // At a receiver birth, even a timelike leg can have earliest
                // arrival exactly equal to the seed. Check the actual events.
                let latest_exit = dst.segment_at(exit.hi)?.event_enclosure(exit.hi);
                let arrival = self.mouths[next.src]
                    .segment_at(seed)?
                    .event_enclosure(seed);
                return (arrival.cone_margin_from(latest_exit).lo > 0.0).then_some(entries);
            }
            // A point strictly later along a timelike receiver is strictly in
            // the future of the emission, including at a birth-clamped hit.
            tau = upper.next_up();
            if !tau.is_finite() {
                return None;
            }
        }
        None
    }

    /// Parallel inertial clocks have a constant free-space proper-time shift.
    /// Compute it once on the complete lines; births, deaths and operating
    /// constraints can only delay or remove a route.
    fn coasting_shifts(&self) -> Vec<Vec<Option<Interval>>> {
        self.mouths
            .iter()
            .enumerate()
            .map(|(i, from)| {
                self.mouths
                    .iter()
                    .enumerate()
                    .map(|(j, to)| {
                        if i == j {
                            return Some(Interval::point(0.0));
                        }
                        let ([a], [b]) = (from.segments(), to.segments()) else {
                            return None;
                        };
                        if a.kind != WorldlineSegmentKind::Inertial
                            || b.kind != WorldlineSegmentKind::Inertial
                            || a.ray.vel != b.ray.vel
                        {
                            return None;
                        }
                        Some(
                            Interval::point(b.tau_start)
                                + inertial_arrival_offset(
                                    b.ray.vel,
                                    b.start_enclosure,
                                    a.start_enclosure,
                                )
                                - Interval::point(a.tau_start),
                        )
                    })
                    .collect()
            })
            .collect()
    }

    fn fifo_hop(
        &self,
        from: usize,
        to: usize,
        exit: Interval,
        shifts: &[Vec<Option<Interval>>],
    ) -> Interval {
        if from == to {
            return exit;
        }
        let Some(shift) = shifts[from][to] else {
            return self.ambient_arrival_enclosure(from, to, exit);
        };
        let receiver = &self.mouths[to];
        let clip = |t: f64| {
            if t > receiver.tau_max() {
                f64::INFINITY
            } else {
                t.max(receiver.tau_min())
            }
        };
        let lo = (Interval::point(exit.lo) + shift).lo;
        let hi = if exit.hi.is_finite() {
            (Interval::point(exit.hi) + shift).hi
        } else {
            f64::INFINITY
        };
        Interval::new(clip(lo), clip(hi))
    }

    /// Sufficient global lower bound for every seed when all physical hops are
    /// translations. This lets arbitrarily small positive clearances prune a
    /// coasting network in one window, regardless of the query duration.
    fn coasting_safe_starts(&self, shifts: &[Vec<Option<Interval>>]) -> Vec<bool> {
        let n = self.throats.len();
        let mut clear = vec![false; n];
        if shifts.iter().flatten().any(Option::is_none) {
            return clear;
        }
        let weights: Vec<Vec<f64>> = self
            .throats
            .iter()
            .enumerate()
            .map(|(i, e)| {
                self.throats
                    .iter()
                    .enumerate()
                    .map(|(j, f)| {
                        if self.reduced_transition(i, j) {
                            e.shifted(shifts[e.dst][f.src].unwrap(), false).lo
                        } else {
                            f64::INFINITY
                        }
                    })
                    .collect()
            })
            .collect();
        for first in 0..n {
            let mut labels = vec![f64::INFINITY; n];
            labels[first] = 0.0;
            let mut best = f64::INFINITY;
            for _ in 0..self.mouths.len() {
                let mut next = vec![f64::INFINITY; n];
                for (row, &l) in weights.iter().zip(&labels) {
                    if l == f64::INFINITY {
                        continue;
                    }
                    for (value, &weight) in next.iter_mut().zip(row) {
                        if weight.is_finite() && l.is_finite() {
                            *value = value.min((l + weight).next_down());
                        } else if weight != f64::INFINITY {
                            *value = f64::NEG_INFINITY;
                        }
                    }
                }
                best = best.min(next[first]);
                if best <= 0.0 {
                    break;
                }
                labels = next;
            }
            clear[first] = best > 0.0;
        }
        clear
    }

    /// Layer h represents arrival at a prospective next throat after exactly h
    /// traversals. Lower and upper minima may come from different paths. Store
    /// the upper predecessor only: it supplies an achievable witness at seed.hi.
    fn fifo_from(
        &self,
        first: usize,
        seed: Interval,
        shifts: &[Vec<Option<Interval>>],
    ) -> (Interval, Vec<usize>) {
        let count = self.throats.len();
        let mut labels = vec![unreachable(); count];
        labels[first] = seed;
        let mut history = Vec::new();
        let mut best = unreachable();
        let mut best_hops = 0;
        for h in 1..=self.mouths.len() {
            let mut next = vec![unreachable(); count];
            let mut pred = vec![usize::MAX; count];
            for (i, e) in self.throats.iter().enumerate() {
                let exit = self.exit_enclosure(e, labels[i]);
                if !exit.lo.is_finite() {
                    continue;
                }
                for (j, f) in self.throats.iter().enumerate() {
                    if !self.reduced_transition(i, j) {
                        continue;
                    }
                    let hit = self.fifo_hop(e.dst, f.src, exit, shifts);
                    if hit.hi < next[j].hi {
                        pred[j] = i;
                    }
                    next[j] = min_bounds(next[j], hit);
                }
            }
            if next[first].hi < best.hi {
                best_hops = h;
            }
            best = min_bounds(best, next[first]);
            history.push(pred);
            if next.iter().all(|x| !x.lo.is_finite()) {
                break;
            }
            labels = next;
        }
        let mut path = Vec::with_capacity(best_hops);
        let mut last = first;
        for h in (0..best_hops).rev() {
            last = history[h][last];
            path.push(last);
        }
        path.reverse();
        (best, path)
    }

    /// Search all starting throats and all reduced returns with 1..=|mouths|
    /// traversals. A layer is a synchronous Bellman–Ford pass over throat
    /// transitions. Negative offsets require no label-setting assumption.
    /// `resolution` bounds the departure-window width at which unresolved
    /// leaves are retained. The procedure stops at its earliest validated
    /// witness, keeping every preceding ambiguous window. A window is safe
    /// only when every feasible nonempty return has lower arrival > its right
    /// endpoint. This is a causal-return test under closed lifetime semantics;
    /// a timelike schedule, when verified, is carried separately.
    pub fn scan_fifo(&self, tau_lo: f64, tau_hi: f64, resolution: f64) -> FifoHorizonScan {
        let (shifts, safe) = self.prepare_fifo(tau_lo, tau_hi, resolution);
        self.scan_fifo_with_shifts(tau_lo, tau_hi, resolution, &shifts, &safe, None)
    }

    fn prepare_fifo(
        &self,
        tau_lo: f64,
        tau_hi: f64,
        resolution: f64,
    ) -> (Vec<Vec<Option<Interval>>>, Vec<bool>) {
        assert!(tau_lo.is_finite() && tau_hi.is_finite() && tau_lo <= tau_hi);
        assert!(resolution.is_finite() && resolution > 0.0);
        assert!(self.throats.iter().all(|e| e.src < self.mouths.len()
            && e.dst < self.mouths.len()
            && e.src != e.dst
            && e.clock_offset.is_finite()
            && e.throat_delay.is_finite()
            && e.throat_delay >= 0.0));
        let shifts = self.coasting_shifts();
        let safe = self.coasting_safe_starts(&shifts);
        (shifts, safe)
    }

    fn scan_fifo_with_shifts(
        &self,
        tau_lo: f64,
        tau_hi: f64,
        resolution: f64,
        shifts: &[Vec<Option<Interval>>],
        safe: &[bool],
        starting_throat: Option<usize>,
    ) -> FifoHorizonScan {
        let starts = starting_throat.map_or(0..self.throats.len(), |i| i..i + 1);
        let mut result = FifoHorizonScan {
            starting_throat,
            ..FifoHorizonScan::default()
        };
        let mut stack = vec![Interval::new(tau_lo, tau_hi)];
        while let Some(window) = stack.pop() {
            result.windows_evaluated += 1;
            let mut all_clear = true;
            let mut witness: Option<FifoWitness> = None;
            for i in starts.clone() {
                let e = &self.throats[i];
                if safe[i] {
                    continue;
                }
                let mouth = &self.mouths[e.src];
                let dst = &self.mouths[e.dst];
                let exit_domain = Interval::new(dst.tau_min(), dst.tau_max());
                let Some(seed) = window
                    .intersect(Interval::new(mouth.tau_min(), mouth.tau_max()))
                    .and_then(|w| w.intersect(e.shifted(exit_domain, true)))
                else {
                    continue;
                };
                let (arrival, path) = self.fifo_from(i, seed, shifts);
                if arrival.lo > seed.hi {
                    continue;
                }
                all_clear = false;
                if arrival.hi <= seed.hi {
                    // The inverse shift encloses the true operating window.
                    // Only certify a departure known to be inside it: waiting
                    // at the first throat would change the requested seed.
                    let is_open = |tau| {
                        let exit = e.shifted(Interval::point(tau), false);
                        exit.lo >= exit_domain.lo && exit.hi <= exit_domain.hi
                    };
                    let departure = if arrival.hi <= seed.lo && is_open(seed.lo) {
                        seed.lo
                    } else if is_open(seed.hi) {
                        seed.hi
                    } else {
                        continue;
                    };
                    if witness.as_ref().is_none_or(|w| departure < w.departure) {
                        witness = Some(FifoWitness {
                            departure,
                            arrival_upper: arrival.hi,
                            timelike_entries: self.strict_schedule(&path, departure),
                            throats: path,
                        });
                    }
                }
            }
            if all_clear {
                continue;
            }
            if witness.as_ref().is_some_and(|w| w.departure == window.lo) {
                result.witness = witness;
                break;
            }
            let mid = window.lo.midpoint(window.hi);
            if window.hi - window.lo <= resolution || mid == window.lo || mid == window.hi {
                let bound = Interval::new(
                    window.lo,
                    witness.as_ref().map_or(window.hi, |w| w.departure),
                );
                if let Some(last) = result.unresolved.last_mut().filter(|i| i.hi == bound.lo) {
                    last.hi = bound.hi;
                } else {
                    result.unresolved.push(bound);
                }
                if witness.is_some() {
                    result.witness = witness;
                    break;
                }
            } else {
                stack.push(Interval::new(mid, window.hi));
                stack.push(Interval::new(window.lo, mid));
            }
        }
        result
    }

    /// Evaluates the one-turn earliest-arrival map `F_C(τ_1)` around `cycle`.
    pub fn round_trip(&self, cycle: &[usize], tau_start: f64) -> Option<f64> {
        self.follow_cycle(cycle, tau_start, |_| {})
    }

    /// Replays a named cycle in binary64, returning each throat's actual entry
    /// clock, including waits for its destination to be born. The first clock
    /// is pinned. These scalar predictions can be used for event displays;
    /// the interval solver supplies the return certificate.
    pub fn cycle_entry_times(&self, cycle: &[usize], tau_start: f64) -> Option<Vec<f64>> {
        let mut entries = Vec::with_capacity(cycle.len());
        self.follow_cycle(cycle, tau_start, |tau| entries.push(tau))?;
        Some(entries)
    }

    fn follow_cycle(
        &self,
        cycle: &[usize],
        tau_start: f64,
        mut enter: impl FnMut(f64),
    ) -> Option<f64> {
        let first_src = self.throats.get(*cycle.first()?)?.src;
        if tau_start < self.mouths[first_src].tau_min()
            || tau_start > self.mouths[first_src].tau_max()
        {
            return None;
        }
        let mut tau = tau_start;
        for idx in 0..cycle.len() {
            let e = self.throats.get(cycle[idx])?;
            let e_next = self.throats.get(cycle[(idx + 1) % cycle.len()])?;
            let dst = &self.mouths[e.dst];
            let earliest = e.transfer(tau);
            let tau_exit = if earliest < dst.tau_min() {
                let last = self.mouths[e.src].tau_max();
                if idx == 0 || e.transfer(last) < dst.tau_min() {
                    return None;
                }
                let opening = (dst.tau_min() - e.throat_delay) - e.clock_offset;
                enter(opening.clamp(tau, last));
                dst.tau_min()
            } else {
                enter(tau);
                earliest
            };
            let exit_ev = self.mouths[e.dst].event_at(tau_exit)?;
            tau = self.mouths[e_next.src].earliest_causal_arrival(exit_ev)?;
        }
        Some(tau)
    }

    /// Approximate diagnostic for one named cycle. Use [`Self::scan_fifo`] for validated bounds.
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
                // The scalar monotonicity estimate skips this interval in the diagnostic.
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
            network_scan: None,
            cycle: cycle.to_vec(),
            min_shift,
            argmin_tau,
            first_horizon_tau,
            intervals_evaluated: evals,
        }
    }

    /// Compatibility entry point returning one representative diagnostic per
    /// starting throat. The historical hop parameter has no effect. Every
    /// search uses the mouth-count bound. Only a verified network witness
    /// receives a horizon time; unresolved windows live in `network_scan`.
    /// The diagnostic margin is the smallest sampled shift for its displayed
    /// itinerary. Call [`Self::scan_cycle`] to inspect a particular other cycle.
    pub fn scan_all_simple_cycles(
        &self,
        tau_lo: f64,
        tau_hi: f64,
        _max_hops: usize,
        tol: f64,
    ) -> Vec<MovingCycleScan> {
        let (shifts, safe) = self.prepare_fifo(tau_lo, tau_hi, tol);
        self.throats
            .iter()
            .enumerate()
            .map(|(first, e)| {
                let report =
                    self.scan_fifo_with_shifts(tau_lo, tau_hi, tol, &shifts, &safe, Some(first));
                let hit = report.witness.as_ref();
                let mut row = MovingCycleScan {
                    network_scan: None,
                    cycle: hit.map_or_else(|| vec![first], |w| w.throats.clone()),
                    min_shift: f64::INFINITY,
                    argmin_tau: tau_lo,
                    first_horizon_tau: hit.map(|w| w.departure),
                    intervals_evaluated: 0,
                };
                let src = &self.mouths[e.src];
                let dst = &self.mouths[e.dst];
                let extent = Interval::new(tau_lo, tau_hi)
                    .intersect(Interval::new(src.tau_min(), src.tau_max()))
                    .and_then(|w| {
                        w.intersect(e.shifted(Interval::new(dst.tau_min(), dst.tau_max()), true))
                    });
                if let Some(w) = extent {
                    for tau in [w.lo, w.lo.midpoint(w.hi), w.hi]
                        .into_iter()
                        .chain(hit.map(|h| h.departure))
                    {
                        let path = if hit.is_some() {
                            row.cycle.clone()
                        } else {
                            self.fifo_from(first, Interval::point(tau), &shifts).1
                        };
                        row.intervals_evaluated += 1;
                        if let Some(t) = self.round_trip(&path, tau) {
                            if t - tau < row.min_shift {
                                row.min_shift = t - tau;
                                row.argmin_tau = tau;
                                row.cycle = path;
                            }
                        }
                    }
                }
                row.network_scan = Some(report);
                row
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn flyby(time_shift: f64) -> WorldlineNetwork {
        let mut n = WorldlineNetwork::new();
        let a = n.add_mouth(PiecewiseWorldline::inertial(
            "A",
            Event4::new(0.0, Vec3::new(0.0, 1.0, 0.0)),
            Vec3::new(0.5, 0.0, 0.0),
            -8.0,
            8.0,
        ));
        let b = n.add_mouth(PiecewiseWorldline::inertial(
            "B",
            Event4::new(time_shift, Vec3::ZERO),
            Vec3::new(-0.5, 0.0, 0.0),
            -8.0,
            8.0,
        ));
        n.add_bidirectional_wormhole(a, b, 0.0, 0.0);
        n
    }

    #[test]
    fn fifo_interior_flyby_tangency_and_signed_perturbations() {
        // At equal proper time the time separation is one, while the spatial
        // separation is sqrt(1 + 4 gamma² v² tau²). Only tau=0 is null.
        let net = flyby(-1.0);
        assert!(net.round_trip(&[0], -0.125).unwrap() > -0.125);
        assert!(net.round_trip(&[0], 0.125).unwrap() > 0.125);
        assert!(net.round_trip(&[0], 0.0).unwrap().abs() < 1e-13);
        let tangent = net.scan_fifo(-0.25, 0.25, 0.001);
        assert!(!tangent.certified_clear());
        assert!(
            tangent.unresolved.iter().any(|w| w.contains(0.0))
                || tangent.witness.as_ref().is_some_and(|w| w.departure == 0.0)
        );
        let safe = flyby(-0.875).scan_fifo(-0.25, 0.25, 0.001);
        assert!(safe.certified_clear());
        let earlier = flyby(-1.125);
        let hit = earlier.scan_fifo(-1.0, 1.0, 0.001);
        let w = hit.witness.as_ref().unwrap();
        let first_root = -((1.125_f64.powi(2) - 1.0) * 0.75).sqrt();
        assert!(hit.first_horizon_bracket().unwrap().contains(first_root));
        assert!(earlier.round_trip(&w.throats, w.departure).unwrap() <= w.departure);
        assert!(w.timelike_entries.is_some());
    }

    #[test]
    fn fifo_uncapped_seven_throat_return() {
        let mut net = WorldlineNetwork::new();
        for i in 0..7 {
            let station = |x| {
                PiecewiseWorldline::inertial(
                    "",
                    Event4::new(0.0, Vec3::new(x, 0.0, 0.0)),
                    Vec3::ZERO,
                    -50.0,
                    500.0,
                )
            };
            let src = net.add_mouth(station(20.0 * i as f64));
            let dst = net.add_mouth(station(20.0 * ((i + 1) % 7) as f64 + 1.0));
            net.throats.push(WorldlineThroat {
                id: i,
                wormhole_id: i,
                src,
                dst,
                clock_offset: -1.25,
                throat_delay: 0.0,
                inverse: None,
            });
        }
        let result = net.scan_fifo(0.0, 0.0, 1e-9);
        let witness = result.witness.unwrap();
        assert!(witness.throats.len() >= 7 && witness.throats.len() <= net.mouths.len());
        assert!(witness.timelike_entries.is_some() && witness.arrival_upper < 0.0);
        assert!(net.round_trip(&witness.throats, witness.departure).unwrap() < 0.0);
        let legacy = net.scan_all_simple_cycles(0.0, 0.0, 4, 1e-9);
        assert!(legacy
            .iter()
            .any(|row| row.first_horizon_tau == Some(0.0) && row.cycle.len() >= 7));
    }

    #[test]
    fn fifo_independent_simultaneous_horizons_in_legacy_rows() {
        let mut n = WorldlineNetwork::new();
        for origin in [0.0, 1000.0] {
            let mut fixed = |x| {
                n.add_mouth(PiecewiseWorldline::inertial(
                    "",
                    Event4::new(0.0, Vec3::new(x, 0.0, 0.0)),
                    Vec3::ZERO,
                    -10.0,
                    10.0,
                ))
            };
            let a = fixed(origin);
            let b = fixed(origin + 1.0);
            n.add_bidirectional_wormhole(a, b, -2.0, 0.0);
        }
        let rows = n.scan_all_simple_cycles(0.0, 0.0, 1, 0.001);
        for i in [0, 2] {
            assert_eq!(rows[i].first_horizon_tau, Some(0.0));
            assert_eq!(
                rows[i].network_scan.as_ref().unwrap().starting_throat,
                Some(i)
            );
        }
    }

    #[test]
    fn fifo_closed_lifetime_wait_and_missed_receiver() {
        let mut net = WorldlineNetwork::new();
        let fixed = |clock, x, b, d| {
            PiecewiseWorldline::inertial(
                "",
                Event4::new(clock, Vec3::new(x, 0.0, 0.0)),
                Vec3::ZERO,
                b,
                d,
            )
        };
        let a = net.add_mouth(fixed(10.0, 0.0, 0.0, 10.0));
        let b = net.add_mouth(fixed(0.0, 1.0, 3.0, 6.0));
        net.add_bidirectional_wormhole(a, b, 0.0, 0.0);
        // Waiting here would perform the first traversal outside the query.
        assert_eq!(net.round_trip(&[0], 0.0), None);
        assert!(net.scan_fifo(0.0, 0.0, 1e-6).certified_clear());
        assert_eq!(
            net.ambient_arrival_enclosure(a, b, Interval::point(0.0)).lo,
            f64::INFINITY
        );

        let mut net = WorldlineNetwork::new();
        let a = net.add_mouth(fixed(10.0, 0.0, 0.0, 10.0));
        let b = net.add_mouth(fixed(0.0, 100.0, 0.0, 10.0));
        let c = net.add_mouth(fixed(0.0, 100.0, 0.0, 10.0));
        let d = net.add_mouth(fixed(0.0, 1.0, 3.0, 6.0));
        net.add_bidirectional_wormhole(a, b, 0.0, 0.0);
        net.add_bidirectional_wormhole(c, d, 0.0, 0.0);
        // From A(0) reach C(0), then wait for D's birth before C -> D.
        assert_eq!(net.round_trip(&[0, 2], 0.0), Some(0.0));
        assert_eq!(net.cycle_entry_times(&[0, 2], 0.0), Some(vec![0.0, 3.0]));
        let w = net.scan_fifo(0.0, 0.0, 1e-6).witness.unwrap();
        assert_eq!(w.throats, [0, 2]);
        assert_eq!(w.timelike_entries.unwrap(), [0.0, 3.0]);
    }

    #[test]
    fn fifo_null_bottleneck_does_not_certify_all_timelike() {
        let mut n = WorldlineNetwork::new();
        let mut fixed = |x, b, d| {
            n.add_mouth(PiecewiseWorldline::inertial(
                "",
                Event4::new(0.0, Vec3::new(x, 0.0, 0.0)),
                Vec3::ZERO,
                b,
                d,
            ))
        };
        let a = fixed(0.0, 10.0, 11.0);
        let b = fixed(100.0, 0.0, 1.0);
        let c = fixed(101.0, 0.0, 1.0);
        let d = fixed(1.0, 0.0, 1.0);
        n.add_bidirectional_wormhole(a, b, -10.0, 0.0);
        n.add_bidirectional_wormhole(c, d, 0.0, 0.0);
        // The only B-to-C opportunity is the null leg from B(0) to C(1).
        assert!(n.strict_schedule(&[0, 2], 10.0).is_none());
        let r = n.scan_fifo(10.0, 10.0, 1e-6);
        assert!(!r.certified_clear());
        if let Some(w) = r.witness {
            assert!(w.timelike_entries.is_none());
        }
    }

    #[test]
    fn fifo_rindler_receives_then_crosses_segment_join() {
        // Start at x=t=0 and accelerate right after tau=0. For an emission
        // from rest at x=-1, t=-1/4, the hit satisfies 1-exp(-s) = 3/4.
        let mut receiver =
            PiecewiseWorldline::inertial("R", Event4::new(0.0, Vec3::ZERO), Vec3::ZERO, -1.0, 0.0);
        receiver.push_rindler(1.0, Vec3::new(1.0, 0.0, 0.0), 2.0);
        receiver.push_leg(Vec3::ZERO, 4.0);
        let emission = Event4::new(-0.25, Vec3::new(-1.0, 0.0, 0.0));
        let hit = receiver.arrival_enclosure(IntervalEvent::from_event(emission));
        assert!(
            hit.contains(4.0_f64.ln()) && hit.hi - hit.lo < 1e-10,
            "{hit:?}"
        );
        assert!((receiver.earliest_causal_arrival(emission).unwrap() - 4.0_f64.ln()).abs() < 1e-12);
        let mut n = WorldlineNetwork::new();
        let r = n.add_mouth(receiver);
        let emitter = n.add_mouth(PiecewiseWorldline::inertial(
            "S",
            Event4::new(0.0, Vec3::new(-1.0, 0.0, 0.0)),
            Vec3::ZERO,
            -2.0,
            4.0,
        ));
        n.add_bidirectional_wormhole(r, emitter, 0.0, 0.0);
        let across = n.ambient_arrival_enclosure(emitter, r, Interval::new(-0.25, 0.2));
        assert!(across.contains(4.0_f64.ln()) && across.hi > 2.0);
        assert!(n.scan_fifo(-0.2, 0.1, 0.01).certified_clear());
    }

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
            assert!(
                s.intervals_evaluated <= 25,
                "evals = {}",
                s.intervals_evaluated
            );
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
        net.add_bidirectional_wormhole(a2, b2, 0.0, 0.0); // throat 2 is A2 -> B2 (offset 0 in proper time!)

        // Cycle [2, 1]: enter moving A2(τ) -> exit B2(τ) ~~0~~> enter B1(τ) -> exit A1(τ - σ1) ~~light~~> A2(τ')
        let scan = net.scan_cycle(&[2, 1], 0.0, 10.2, 1e-9);
        let tau_crit = scan.first_horizon_tau.expect("horizon must form in flight");
        let ev_crit = net.mouths[a2].event_at(tau_crit).unwrap();
        let x_crit = ev_crit.x.0[0];
        let analytic_x = d * (2.0 * gamma - 2.0) / (gamma * (1.0 + beta) - 1.0);
        assert!(
            (x_crit - analytic_x).abs() < 1e-7,
            "x_crit = {x_crit} vs {analytic_x}"
        );
        assert!((x_crit - 5.79916).abs() < 1e-4, "x_crit = {x_crit}");
    }
}
