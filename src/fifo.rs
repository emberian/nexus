//! Exact FIFO calculations in one space dimension. Times, Doppler factors,
//! and null coordinates are rational. The full envelope algebra is useful
//! for building individual hops; the graph solver only probes scalar labels.

pub use crate::spacetime::{Interval, IntervalEvent, WorldlineSegmentKind};
pub use crate::worldline_net::{FifoHorizonScan, FifoWitness, WorldlineNetwork};

use num_bigint::BigInt;
use num_rational::BigRational as Q;
use num_traits::{One, Zero};
use std::collections::BTreeSet;

/// A continuous, strictly increasing, piecewise-affine bijection of the real line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PwlMap {
    knots: Vec<Q>,
    images: Vec<Q>,
    slopes: Vec<Q>,
    intercepts: Vec<Q>,
}

impl PwlMap {
    /// Specify the value at zero, the slope on the first ray, and the new
    /// right-hand slope at each successive kink. Both end rays are unbounded.
    pub fn new(at_zero: Q, first_slope: Q, changes: Vec<(Q, Q)>) -> Result<Self, &'static str> {
        if first_slope <= Q::zero() || changes.iter().any(|(_, m)| m <= &Q::zero()) {
            return Err("arrival slopes must be strictly positive");
        }
        if changes.windows(2).any(|pair| pair[0].0 >= pair[1].0) {
            return Err("kinks must have strictly increasing proper times");
        }
        let mut map = Self {
            knots: Vec::new(),
            images: Vec::new(),
            slopes: vec![first_slope],
            intercepts: vec![Q::zero()],
        };
        for (x, m) in changes {
            let last = map.slopes.len() - 1;
            if map.slopes[last] == m {
                continue;
            }
            let y = &map.slopes[last] * &x + &map.intercepts[last];
            map.intercepts.push(&y - &m * &x);
            map.knots.push(x);
            map.images.push(y);
            map.slopes.push(m);
        }
        let shift = at_zero - map.eval(&Q::zero());
        for value in map.images.iter_mut().chain(&mut map.intercepts) {
            *value += &shift;
        }
        Ok(map)
    }

    pub fn translation(delta: Q) -> Self {
        Self::new(delta, Q::one(), vec![]).unwrap()
    }

    pub fn breakpoints(&self) -> &[Q] {
        &self.knots
    }

    fn piece(&self, x: &Q) -> usize {
        self.knots.partition_point(|p| p <= x)
    }

    pub fn eval(&self, x: &Q) -> Q {
        let i = self.piece(x);
        &self.slopes[i] * x + &self.intercepts[i]
    }

    pub fn preimage(&self, y: &Q) -> Q {
        let i = self.images.partition_point(|p| p <= y);
        (y - &self.intercepts[i]) / &self.slopes[i]
    }

    pub fn inverse(&self) -> Self {
        let changes = self
            .images
            .iter()
            .cloned()
            .zip(self.slopes[1..].iter().map(Q::recip))
            .collect();
        Self::new(self.preimage(&Q::zero()), self.slopes[0].recip(), changes).unwrap()
    }

    /// self(inner(t))
    pub fn compose(&self, inner: &Self) -> Self {
        let cuts: BTreeSet<_> = inner
            .knots
            .iter()
            .cloned()
            .chain(self.knots.iter().map(|b| inner.preimage(b)))
            .collect();
        let changes = cuts
            .into_iter()
            .map(|x| {
                let slope =
                    &inner.slopes[inner.piece(&x)] * &self.slopes[self.piece(&inner.eval(&x))];
                (x, slope)
            })
            .collect();
        Self::new(
            self.eval(&inner.eval(&Q::zero())),
            &self.slopes[0] * &inner.slopes[0],
            changes,
        )
        .unwrap()
    }

    fn envelope(&self, other: &Self, maximum: bool) -> Self {
        let knots: BTreeSet<_> = self.knots.iter().chain(&other.knots).cloned().collect();
        let mut cuts = knots.clone();
        let mut left = None;
        for right in knots.iter().map(Some).chain(std::iter::once(None)) {
            let i = left.map_or(0, |x| self.piece(x));
            let j = left.map_or(0, |x| other.piece(x));
            if self.slopes[i] != other.slopes[j] {
                let cross = (&other.intercepts[j] - &self.intercepts[i])
                    / (&self.slopes[i] - &other.slopes[j]);
                if left.is_none_or(|x| x < &cross) && right.is_none_or(|x| &cross < x) {
                    cuts.insert(cross);
                }
            }
            left = right;
        }
        let select = |a: Q, b: Q| if maximum { a.max(b) } else { a.min(b) };
        let first = if maximum {
            self.slopes[0].clone().min(other.slopes[0].clone())
        } else {
            self.slopes[0].clone().max(other.slopes[0].clone())
        };
        let changes = cuts
            .into_iter()
            .map(|x| {
                let (a, b) = (self.eval(&x), other.eval(&x));
                let (ma, mb) = (&self.slopes[self.piece(&x)], &other.slopes[other.piece(&x)]);
                let slope = if a == b {
                    select(ma.clone(), mb.clone())
                } else if (a > b) == maximum {
                    ma.clone()
                } else {
                    mb.clone()
                };
                (x, slope)
            })
            .collect();
        Self::new(
            select(self.eval(&Q::zero()), other.eval(&Q::zero())),
            first,
            changes,
        )
        .unwrap()
    }

    pub fn pointwise_min(&self, other: &Self) -> Self {
        self.envelope(other, false)
    }
    pub fn pointwise_max(&self, other: &Self) -> Self {
        self.envelope(other, true)
    }
}

/// Min/composition semiring including the unreachable (+infinity) function.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ArrivalMap {
    Never,
    Finite(PwlMap),
}

impl ArrivalMap {
    pub fn identity() -> Self {
        Self::Finite(PwlMap::translation(Q::zero()))
    }

    pub fn compose(&self, inner: &Self) -> Self {
        match (self, inner) {
            (Self::Finite(f), Self::Finite(g)) => Self::Finite(f.compose(g)),
            _ => Self::Never,
        }
    }

    pub fn pointwise_min(&self, other: &Self) -> Self {
        match (self, other) {
            (Self::Finite(f), Self::Finite(g)) => Self::Finite(f.pointwise_min(g)),
            (Self::Never, f) | (f, Self::Never) => f.clone(),
        }
    }
}

/// Proper-time null charts u=t-x and v=t+x, including inertial tails.
#[derive(Clone, Debug)]
pub struct NullWorldline {
    u: PwlMap,
    v: PwlMap,
}

impl NullWorldline {
    /// Doppler factors are exp(rapidity) = dv/dτ; du/dτ is their reciprocal.
    pub fn new(
        t_zero: Q,
        x_zero: Q,
        doppler: Q,
        changes: Vec<(Q, Q)>,
    ) -> Result<Self, &'static str> {
        let v = PwlMap::new(&t_zero + &x_zero, doppler.clone(), changes.clone())?;
        let u = PwlMap::new(
            t_zero - x_zero,
            doppler.recip(),
            changes.into_iter().map(|(x, d)| (x, d.recip())).collect(),
        )?;
        Ok(Self { u, v })
    }

    /// Earliest light-cone arrival is when *both* receiver null coordinates
    /// have reached their emitted values. Taking the maximum allows crossings.
    pub fn arrival_at(&self, receiver: &Self) -> PwlMap {
        receiver
            .u
            .inverse()
            .compose(&self.u)
            .pointwise_max(&receiver.v.inverse().compose(&self.v))
    }
}

/// Closed proper-time operating window. Absent endpoints are infinite.
#[derive(Clone, Debug, Default)]
pub struct ClockWindow {
    open: Option<Q>,
    close: Option<Q>,
}

impl ClockWindow {
    pub fn new(open: Option<Q>, close: Option<Q>) -> Result<Self, &'static str> {
        if open
            .as_ref()
            .zip(close.as_ref())
            .is_some_and(|(a, b)| a > b)
        {
            return Err("reversed operating window");
        }
        Ok(Self { open, close })
    }

    // Intersections can be empty even when both input lifetimes are valid.
    fn intersect(&self, other: &Self) -> Self {
        Self {
            open: self.open.iter().chain(&other.open).max().cloned(),
            close: self.close.iter().chain(&other.close).min().cloned(),
        }
    }

    fn preimage_of_translation(&self, offset: &Q) -> Self {
        Self {
            open: self.open.as_ref().map(|t| t - offset),
            close: self.close.as_ref().map(|t| t - offset),
        }
    }

    fn is_empty(&self) -> bool {
        self.open
            .as_ref()
            .zip(self.close.as_ref())
            .is_some_and(|(a, b)| a > b)
    }
}

/// Directed throat with an operating window in entry proper time. Mouth
/// lifetimes can be supplied to `from_worldlines_with_lifetimes`.
#[derive(Clone, Debug)]
pub struct ExactThroat {
    pub from: usize,
    pub to: usize,
    pub offset: Q,
    pub window: ClockWindow,
    /// Partner whose immediately cancelling traversal is to be omitted.
    pub zero_delay_inverse: Option<usize>,
}

#[derive(Clone, Debug)]
struct Edge {
    from: usize,
    to: usize,
    raw: PwlMap,
    bounds: Option<TransitionBounds>,
}

#[derive(Clone, Debug)]
struct TransitionBounds {
    floor_input: Option<Q>,
    deadline: Option<Q>,
}

impl TransitionBounds {
    fn new(raw: &PwlMap, src: &ClockWindow, dst: &ClockWindow) -> Option<Self> {
        if src.is_empty() || dst.is_empty() {
            return None;
        }
        let deadline = src
            .close
            .iter()
            .cloned()
            .chain(dst.close.iter().map(|t| raw.preimage(t)))
            .min();
        if src
            .open
            .as_ref()
            .zip(deadline.as_ref())
            .is_some_and(|(a, b)| a > b)
        {
            return None;
        }
        let floor_input = src
            .open
            .iter()
            .cloned()
            .chain(dst.open.iter().map(|t| raw.preimage(t)))
            .max();
        Some(Self {
            floor_input,
            deadline,
        })
    }
}

impl Edge {
    fn new(from: usize, to: usize, raw: PwlMap, windows: &[ClockWindow]) -> Option<Self> {
        let bounds = Some(TransitionBounds::new(&raw, &windows[from], &windows[to])?);
        Some(Self {
            from,
            to,
            raw,
            bounds,
        })
    }

    fn arrive(&self, t: &Q) -> Option<Q> {
        let bounds = self.bounds.as_ref()?;
        if bounds.deadline.as_ref().is_some_and(|end| t > end) {
            return None;
        }
        Some(
            self.raw
                .eval(bounds.floor_input.as_ref().map_or(t, |x| x.max(t))),
        )
    }

    fn latest(&self, y: &Q) -> Option<Q> {
        let bounds = self.bounds.as_ref()?;
        let x = self.raw.preimage(y);
        if bounds.floor_input.as_ref().is_some_and(|floor| &x < floor) {
            return None;
        }
        Some(
            bounds
                .deadline
                .as_ref()
                .map_or(x.clone(), |end| end.min(&x).clone()),
        )
    }

    fn cuts(&self) -> impl Iterator<Item = &Q> {
        self.bounds.iter().flat_map(|b| {
            self.raw
                .knots
                .iter()
                .chain(&b.floor_input)
                .chain(&b.deadline)
        })
    }
}

/// A time and replayable walk achieving a particular bounded return.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExactReturn {
    pub departure: Q,
    pub arrival: Q,
    /// Directed transition indices in insertion order.
    pub edges: Vec<usize>,
    /// Actual entry time at the tail of each listed transition, including
    /// waits for openings and any margin used by the strict decision.
    pub entry_times: Vec<Q>,
}

impl ExactReturn {
    pub fn slack(&self) -> Q {
        &self.arrival - &self.departure
    }
}

#[derive(Clone, Debug, Default)]
pub struct ExactHorizon {
    pub minimum: Option<ExactReturn>,
    pub first_nonpositive: Option<ExactReturn>,
}

/// Global classification over all proper times. Each causal witness is a
/// nonempty walk in the supplied (physically reduced, when applicable) graph.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ExactChronology {
    Clear,
    CausalOnly(ExactReturn),
    Timelike(ExactReturn),
}

/// Bounded-walk earliest returns. Each edge consumes one physical traversal.
/// The physical constructor uses one state per directed throat so immediate
/// inverse cancellation is handled at the seam of the return as well.
#[derive(Clone, Debug)]
pub struct ExactFifoNetwork {
    windows: Vec<ClockWindow>,
    edges: Vec<Edge>,
    hop_bound: usize,
}

impl ExactFifoNetwork {
    pub fn new(windows: Vec<ClockWindow>) -> Self {
        Self {
            hop_bound: windows.len(),
            windows,
            edges: vec![],
        }
    }

    /// Adds a raw (before waiting) arrival map. Returns None if the two
    /// operating windows make the transition impossible for every departure.
    pub fn add_edge(
        &mut self,
        from: usize,
        to: usize,
        raw: PwlMap,
    ) -> Result<Option<usize>, &'static str> {
        if from >= self.windows.len() || to >= self.windows.len() {
            return Err("unknown FIFO state");
        }
        Ok(Edge::new(from, to, raw, &self.windows).map(|edge| {
            let index = self.edges.len();
            self.edges.push(edge);
            index
        }))
    }

    pub fn from_worldlines(
        mouths: &[NullWorldline],
        throats: &[ExactThroat],
    ) -> Result<Self, &'static str> {
        for (id, t) in throats.iter().enumerate() {
            if t.from >= mouths.len() || t.to >= mouths.len() || t.from == t.to {
                return Err("invalid throat endpoints");
            }
            if let Some(inv) = t.zero_delay_inverse {
                let other = throats.get(inv).ok_or("unknown inverse throat")?;
                if other.zero_delay_inverse != Some(id)
                    || other.from != t.to
                    || other.to != t.from
                    || !(&other.offset + &t.offset).is_zero()
                {
                    return Err("inconsistent zero-delay reciprocal identification");
                }
            }
        }
        let mut net = Self::new(throats.iter().map(|e| e.window.clone()).collect());
        net.hop_bound = mouths.len().min(throats.len());
        for (i, throat) in throats.iter().enumerate() {
            for (j, next) in throats.iter().enumerate() {
                if throat.zero_delay_inverse != Some(j) {
                    let hop = mouths[throat.to]
                        .arrival_at(&mouths[next.from])
                        .compose(&PwlMap::translation(throat.offset.clone()));
                    net.add_edge(i, j, hop)?;
                }
            }
        }
        Ok(net)
    }

    /// Construct the physical graph with one closed proper-time lifetime per
    /// mouth. A throat with transfer `τ + δ` is open on the intersection of
    /// its own window, the source lifetime, and the exit lifetime shifted by
    /// `−δ`. Unusable states and transitions retain their original indices.
    pub fn from_worldlines_with_lifetimes(
        mouths: &[NullWorldline],
        lifetimes: &[ClockWindow],
        throats: &[ExactThroat],
    ) -> Result<Self, &'static str> {
        if lifetimes.len() != mouths.len() {
            return Err("expected one proper-time lifetime per mouth");
        }
        let mut net = Self::from_worldlines(mouths, throats)?;
        for (window, throat) in net.windows.iter_mut().zip(throats) {
            *window = window
                .intersect(&lifetimes[throat.from])
                .intersect(&lifetimes[throat.to].preimage_of_translation(&throat.offset));
        }
        for edge in &mut net.edges {
            edge.bounds =
                TransitionBounds::new(&edge.raw, &net.windows[edge.from], &net.windows[edge.to]);
        }
        Ok(net)
    }

    /// (Source state, target state) for replaying a returned transition.
    pub fn endpoints(&self, edge: usize) -> Option<(usize, usize)> {
        self.edges.get(edge).map(|e| (e.from, e.to))
    }

    /// Minimum nonempty return in at most H transitions by synchronous
    /// relaxation. Carrying a zero-hop prefix must never count as a return.
    fn probe(
        &self,
        source: usize,
        destination: usize,
        t: &Q,
        witness: bool,
    ) -> Option<ExactReturn> {
        let mut labels = vec![None; self.windows.len()];
        labels[source] = Some(t.clone());
        let mut parents = Vec::new();
        let mut best: Option<(Q, usize, usize)> = None;
        for layer in 0..self.hop_bound {
            let mut next = labels.clone();
            let mut incoming = if witness {
                vec![None; labels.len()]
            } else {
                Vec::new()
            };
            for (id, e) in self.edges.iter().enumerate() {
                let Some(y) = labels[e.from].as_ref().and_then(|x| e.arrive(x)) else {
                    continue;
                };
                if e.to == destination && best.as_ref().is_none_or(|(v, _, _)| &y < v) {
                    best = Some((y.clone(), layer, id));
                }
                if next[e.to].as_ref().is_none_or(|v| &y < v) {
                    next[e.to] = Some(y);
                    if witness {
                        incoming[e.to] = Some(id);
                    }
                }
            }
            if next == labels {
                break;
            }
            if witness {
                parents.push(incoming);
            }
            labels = next;
        }
        let (arrival, depth, last) = best?;
        let mut edges = vec![];
        if witness {
            edges.push(last);
            let mut state = self.edges[last].from;
            for p in parents[..depth].iter().rev() {
                if let Some(edge) = p[state] {
                    edges.push(edge);
                    state = self.edges[edge].from;
                }
            }
            edges.reverse();
        }
        let mut entry_times = Vec::with_capacity(edges.len());
        let mut time = t.clone();
        for &id in &edges {
            entry_times.push(time.clone());
            time = self.edges[id]
                .arrive(&time)
                .expect("replay of optimal FIFO prefix");
        }
        Some(ExactReturn {
            departure: t.clone(),
            arrival,
            edges,
            entry_times,
        })
    }

    fn candidate_times(&self, source: usize, lo: &Q, hi: &Q) -> BTreeSet<Q> {
        let mut times = BTreeSet::from([lo.clone(), hi.clone()]);
        let levels: BTreeSet<_> = self
            .edges
            .iter()
            .flat_map(|e| e.cuts().map(move |cut| (e.from, cut)))
            .collect();
        for (tail, cut) in levels {
            let mut latest = vec![None; self.windows.len()];
            latest[tail] = Some(cut.clone());
            for _ in 0..self.hop_bound {
                if let Some(x) = &latest[source] {
                    if lo < x && x < hi {
                        times.insert(x.clone());
                    }
                }
                let mut next = latest.clone();
                for e in &self.edges {
                    if let Some(x) = latest[e.to].as_ref().and_then(|y| e.latest(y)) {
                        if next[e.from].as_ref().is_none_or(|v| &x > v) {
                            next[e.from] = Some(x);
                        }
                    }
                }
                if next == latest {
                    break;
                }
                latest = next;
            }
        }
        times
    }

    /// Earliest entry at the destination using one through the hop bound
    /// transitions. When source equals destination this requires a nonempty
    /// return and excludes the zero-hop identity path.
    pub fn earliest_arrival(
        &self,
        source: usize,
        destination: usize,
        t: &Q,
    ) -> Result<Option<ExactReturn>, &'static str> {
        let window = self.windows.get(source).ok_or("unknown source state")?;
        if destination >= self.windows.len() {
            return Err("unknown destination state");
        }
        if window.open.as_ref().is_some_and(|b| t < b)
            || window.close.as_ref().is_some_and(|b| t > b)
        {
            return Ok(None);
        }
        Ok(self.probe(source, destination, t, true))
    }

    // On a fixed sequence of affine pieces a feasible return is a rational
    // polytope in the entry times (and optionally one uniform proper-time
    // margin). Each row has at most three rational coefficients/constants
    // other than 0 or ±1. Clearing denominators and applying Hadamard bounds
    // every vertex denominator by 2^bit_bound.
    fn determinant_bits(&self, lo: &Q, hi: &Q) -> u64 {
        let coefficients = self
            .edges
            .iter()
            .flat_map(|e| {
                e.raw
                    .slopes
                    .iter()
                    .chain(&e.raw.intercepts)
                    .chain(&e.raw.knots)
            })
            .chain(
                self.windows
                    .iter()
                    .flat_map(|w| w.open.iter().chain(&w.close)),
            )
            .chain([lo, hi]);
        let bits = coefficients
            .map(|q| q.numer().bits().max(q.denom().bits()))
            .max()
            .unwrap_or(1);
        // Include both the strict margin and the auxiliary infinity norm used
        // to select a finite witness on an unbounded domain.
        let d = self.hop_bound as u64 + 2;
        d * (4 * bits + 2 + u64::from(d.ilog2()))
    }

    /// First zero on a primitive-free closed interval with positive slack
    /// at the left and nonpositive slack at the right. Concavity in the
    /// interior, closed deadlines and left continuity make violation a suffix.
    fn first_crossing(&self, source: usize, mut left: ExactReturn, mut right: ExactReturn) -> Q {
        if right.slack().is_zero() {
            return right.departure;
        }
        // The chord often identifies the exact answer in one probe.
        let secant = &left.departure
            + (&right.departure - &left.departure) * left.slack() / (left.slack() - right.slack());
        let mid = self.probe(source, source, &secant, false).unwrap();
        if mid.slack().is_zero() {
            return secant;
        }
        if mid.slack() > Q::zero() {
            left = mid;
        } else {
            right = mid;
        }
        let bits = self.determinant_bits(&left.departure, &right.departure);
        let separation = Q::new(BigInt::one(), BigInt::one() << (2 * bits));
        while &right.departure - &left.departure >= separation {
            let t = (&left.departure + &right.departure) / BigInt::from(2);
            let mid = self.probe(source, source, &t, false).unwrap();
            if mid.slack().is_zero() {
                return t;
            }
            if mid.slack() > Q::zero() {
                left = mid;
            } else {
                right = mid;
            }
        }
        // The bracket contains one rational with denominator <= 2^bits.
        simplest_rational(left.departure, right.departure)
    }

    /// Minimum nonempty bounded-return slack and earliest nonpositive return
    /// on a closed interval of *this state's* proper clock. Positive minimum
    /// excludes every return up to the physical mouth bound. In an already
    /// violating network repeated vertices can reduce the reported minimum.
    pub fn horizon(&self, source: usize, lo: &Q, hi: &Q) -> Result<ExactHorizon, &'static str> {
        if lo > hi {
            return Err("reversed departure interval");
        }
        let window = self.windows.get(source).ok_or("unknown source state")?;
        let lo = window.open.as_ref().map_or(lo, |a| a.max(lo));
        let hi = window.close.as_ref().map_or(hi, |b| b.min(hi));
        let mut result = ExactHorizon::default();
        if lo > hi {
            return Ok(result);
        }
        let mut previous = None;
        let mut minimum: Option<ExactReturn> = None;
        let mut first = None;
        for t in self.candidate_times(source, lo, hi) {
            // A missed deadline precludes all later departures.
            let Some(now) = self.probe(source, source, &t, false) else {
                break;
            };
            if minimum.as_ref().is_none_or(|m| now.slack() < m.slack()) {
                minimum = Some(now.clone());
            }
            if first.is_none() && now.slack() <= Q::zero() {
                first = Some(match previous.take() {
                    None => t,
                    Some(prev) => self.first_crossing(source, prev, now.clone()),
                });
            }
            previous = Some(now);
        }
        if let Some(now) = minimum {
            result.minimum = self.probe(source, source, &now.departure, true);
        }
        if let Some(t) = first {
            result.first_nonpositive = self.probe(source, source, &t, true);
        }
        Ok(result)
    }

    /// Scan every starting throat using the same numerical proper-time bounds.
    /// Epochs may differ physically, so the first departure is compared in
    /// the supplied proper-clock coordinates.
    pub fn global_horizon(&self, lo: &Q, hi: &Q) -> Result<ExactHorizon, &'static str> {
        if lo > hi {
            return Err("reversed departure interval");
        }
        let mut result = ExactHorizon::default();
        for source in 0..self.windows.len() {
            let report = self.horizon(source, lo, hi)?;
            if let Some(r) = report.minimum {
                if result
                    .minimum
                    .as_ref()
                    .is_none_or(|m| r.slack() < m.slack())
                {
                    result.minimum = Some(r);
                }
            }
            if let Some(r) = report.first_nonpositive {
                if result
                    .first_nonpositive
                    .as_ref()
                    .is_none_or(|m| r.departure < m.departure)
                {
                    result.first_nonpositive = Some(r);
                }
            }
        }
        Ok(result)
    }

    /// Decide existence anywhere, including networks with eternal clocks.
    /// For a feasible affine walk polyhedron introduce r >= |τ_i|, maximize
    /// the common margin in [0,1], then minimize r. This yields an optimal
    /// vertex even for translation-invariant itineraries. Cramer's numerator
    /// bound encloses a witness of each attainable kind in the finite box.
    pub fn chronology_anywhere(&self) -> ExactChronology {
        let bits = self.determinant_bits(&Q::zero(), &Q::one());
        let bound = Q::from_integer(BigInt::one() << bits);
        let lo = -&bound;
        let hi = &bound;
        let Some(weak) = self.any_nonpositive(&lo, hi) else {
            return ExactChronology::Clear;
        };
        match self.strict_with_precision(&lo, hi, bits) {
            Some(strict) => ExactChronology::Timelike(strict),
            None => ExactChronology::CausalOnly(weak),
        }
    }

    /// Decide the stronger finite-window condition: every ambient leg must
    /// be strictly timelike. A negative causal return alone can have an
    /// intermediate arrival pinned exactly to its throat's shutdown time.
    /// The returned arrival includes a common positive margin on every leg.
    pub fn strictly_timelike_return(
        &self,
        lo: &Q,
        hi: &Q,
    ) -> Result<Option<ExactReturn>, &'static str> {
        if lo > hi {
            return Err("reversed departure interval");
        }
        Ok(self.strict_with_precision(lo, hi, self.determinant_bits(lo, hi)))
    }

    fn strict_with_precision(&self, lo: &Q, hi: &Q, bits: u64) -> Option<ExactReturn> {
        let epsilon = Q::new(BigInt::one(), BigInt::one() << bits);
        let margin = PwlMap::translation(epsilon);
        let mut strict = Self::new(self.windows.clone());
        strict.hop_bound = self.hop_bound;
        let mut original_indices = Vec::new();
        for (index, edge) in self.edges.iter().enumerate() {
            if let Some(new) = Edge::new(
                edge.from,
                edge.to,
                margin.compose(&edge.raw),
                &strict.windows,
            ) {
                strict.edges.push(new);
                original_indices.push(index);
            }
        }
        let mut witness = strict.any_nonpositive(lo, hi)?;
        for edge in &mut witness.edges {
            *edge = original_indices[*edge];
        }
        Some(witness)
    }

    // A primitive endpoint suffices to decide existence, without isolating a
    // first crossing on the perturbed network.
    fn any_nonpositive(&self, lo: &Q, hi: &Q) -> Option<ExactReturn> {
        for (source, window) in self.windows.iter().enumerate() {
            let lo = window.open.as_ref().map_or(lo, |a| a.max(lo));
            let hi = window.close.as_ref().map_or(hi, |b| b.min(hi));
            if lo > hi {
                continue;
            }
            for t in self.candidate_times(source, lo, hi) {
                if self
                    .probe(source, source, &t, false)
                    .is_some_and(|r| r.arrival <= t)
                {
                    return self.probe(source, source, &t, true);
                }
            }
        }
        None
    }
}

// Rational of smallest denominator in the closed interval. Strip the common
// continued-fraction prefix; reciprocal reverses the interval at each step.
fn simplest_rational(mut lo: Q, mut hi: Q) -> Q {
    let mut prefix = Vec::new();
    let mut result = loop {
        let next_integer = lo.ceil();
        if next_integer <= hi {
            break next_integer;
        }
        let whole = lo.floor();
        let next_lo = (hi - &whole).recip();
        hi = (lo - &whole).recip();
        lo = next_lo;
        prefix.push(whole);
    };
    for whole in prefix.into_iter().rev() {
        result = whole + result.recip();
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(n: i64) -> Q {
        Q::from_integer(n.into())
    }
    fn frac(n: i64, d: i64) -> Q {
        Q::new(n.into(), d.into())
    }

    #[test]
    fn fifo_map_semiring_and_signed_null_rays() {
        let f = PwlMap::new(q(1), frac(1, 2), vec![(q(2), q(3))]).unwrap();
        let g = PwlMap::new(q(-3), q(2), vec![(q(1), frac(1, 3))]).unwrap();
        let h = PwlMap::translation(q(5));
        assert_eq!(
            h.compose(&f.pointwise_min(&g)),
            h.compose(&f).pointwise_min(&h.compose(&g))
        );
        assert_eq!(
            f.pointwise_min(&g).compose(&h),
            f.compose(&h).pointwise_min(&g.compose(&h))
        );
        assert_eq!(f.compose(&f.inverse()), PwlMap::translation(q(0)));
        let arrival = ArrivalMap::Finite(f);
        assert_eq!(arrival.compose(&ArrivalMap::identity()), arrival);
        assert_eq!(arrival.compose(&ArrivalMap::Never), ArrivalMap::Never);
        assert_eq!(arrival.pointwise_min(&ArrivalMap::Never), arrival);

        let mover = NullWorldline::new(q(0), q(0), q(2), vec![]).unwrap();
        let observer = NullWorldline::new(q(0), q(0), q(1), vec![]).unwrap();
        let hop = mover.arrival_at(&observer);
        assert_eq!(hop.breakpoints(), &[q(0)]);
        assert_eq!(hop.eval(&q(-4)), q(-2)); // emitter left of receiver: t-x
        assert_eq!(hop.eval(&q(4)), q(8)); // emitter right of receiver: t+x
        let piecewise = NullWorldline::new(q(7), q(4), q(2), vec![(q(-1), frac(1, 2))]).unwrap();
        assert_eq!(piecewise.u.eval(&q(0)), q(3));
        assert_eq!(piecewise.v.eval(&q(0)), q(11));
        assert!(NullWorldline::new(q(0), q(0), q(0), vec![]).is_err());
        assert!(NullWorldline::new(q(0), q(0), q(1), vec![(q(0), q(0))]).is_err());
    }

    #[test]
    fn fifo_inverse_projection_finds_isolated_equality_after_negative_transfer() {
        let mut net = ExactFifoNetwork::new(vec![ClockWindow::default(); 2]);
        net.add_edge(0, 1, PwlMap::translation(q(-4))).unwrap();
        // At the kink x=-3, return time = 1. Source preimage is t=1.
        net.add_edge(
            1,
            0,
            PwlMap::new(q(7), frac(1, 2), vec![(q(-3), q(2))]).unwrap(),
        )
        .unwrap();
        let scan = net.horizon(0, &q(-5), &q(6)).unwrap();
        let first = scan.first_nonpositive.unwrap();
        assert_eq!(
            (first.departure, first.arrival, first.edges),
            (q(1), q(1), vec![0, 1])
        );
        assert_eq!(scan.minimum.unwrap().slack(), q(0));
        assert!(net
            .strictly_timelike_return(&q(-5), &q(6))
            .unwrap()
            .is_none());
    }

    #[test]
    fn fifo_lattice_composition_and_per_layer_primitive_images() {
        let a = NullWorldline::new(q(0), q(-2), frac(1, 2), vec![(q(1), q(4))]).unwrap();
        let b = NullWorldline::new(q(1), q(3), q(2), vec![(q(7), frac(1, 4))]).unwrap();
        let chart = a.arrival_at(&b);
        assert!(chart.breakpoints().len() >= 2);
        let lattice: Vec<_> = (-4..=4)
            .map(|k: i32| if k < 0 { frac(1, 1 << -k) } else { q(1 << k) })
            .collect();
        assert!(chart.slopes.iter().all(|s| lattice.contains(s)));

        // A negative self-loop shifts the *same* primitive at zero to
        // departure 1 when it occurs one layer later. The nominal and shifted
        // images cannot be represented by a single unlayered inverse probe.
        let mut net = ExactFifoNetwork::new(vec![ClockWindow::default(); 3]);
        net.add_edge(0, 0, PwlMap::translation(q(-1))).unwrap();
        net.add_edge(
            0,
            1,
            PwlMap::new(q(-4), frac(1, 2), vec![(q(0), q(2))]).unwrap(),
        )
        .unwrap();
        net.add_edge(1, 0, PwlMap::translation(q(0))).unwrap();
        let scan = net.horizon(0, &frac(1, 2), &frac(3, 2)).unwrap();
        let best = scan.minimum.unwrap();
        assert_eq!(best.departure, q(1));
        assert_eq!(best.slack(), q(-5));
        assert_eq!(best.edges, vec![0, 1, 2]);
    }

    #[test]
    fn fifo_minimization_corner_and_interior_rational_first_horizon() {
        let mut net = ExactFifoNetwork::new(vec![ClockWindow::default()]);
        net.add_edge(0, 0, PwlMap::new(q(1), frac(1, 4), vec![]).unwrap())
            .unwrap();
        net.add_edge(0, 0, PwlMap::new(q(2), frac(1, 10), vec![]).unwrap())
            .unwrap();
        let scan = net.horizon(0, &q(-4), &q(10)).unwrap();
        let first = scan.first_nonpositive.unwrap();
        assert_eq!(first.departure, frac(4, 3));
        assert_eq!(first.arrival, first.departure);
        assert_eq!(scan.minimum.unwrap().slack(), q(-7));
    }

    #[test]
    fn fifo_deadline_wait_and_strict_ambient_distinction() {
        let mut net = ExactFifoNetwork::new(vec![
            ClockWindow::new(Some(q(10)), Some(q(11))).unwrap(),
            ClockWindow::new(Some(q(0)), Some(q(1))).unwrap(),
        ]);
        // A,B,C,D at rest at 0,100,101,1. Throat A->B shifts by -10,
        // C->D has zero shift. B->C can arrive at shutdown but never earlier.
        net.add_edge(0, 1, PwlMap::translation(q(-9))).unwrap();
        net.add_edge(1, 0, PwlMap::translation(q(1))).unwrap();
        assert_eq!(
            net.horizon(0, &q(10), &q(11))
                .unwrap()
                .first_nonpositive
                .unwrap()
                .departure,
            q(10)
        );
        assert!(net
            .strictly_timelike_return(&q(0), &q(11))
            .unwrap()
            .is_none());

        // A third pair gives *negative* return slack even after clamping the
        // final entry to its opening. Every negative circuit still needs A->C,
        // which arrives exactly at C's deadline.
        let positions = [0, 100, 101, 200, 201, 1];
        let mouths: Vec<_> = positions
            .into_iter()
            .map(|x| NullWorldline::new(q(0), q(x), q(1), vec![]).unwrap())
            .collect();
        let throats: Vec<_> = [
            (
                0,
                1,
                -10,
                ClockWindow::new(Some(q(10)), Some(q(11))).unwrap(),
            ),
            (2, 3, 0, ClockWindow::new(Some(q(0)), Some(q(1))).unwrap()),
            (4, 5, 0, ClockWindow::default()),
        ]
        .into_iter()
        .map(|(from, to, offset, window)| ExactThroat {
            from,
            to,
            offset: q(offset),
            window,
            zero_delay_inverse: None,
        })
        .collect();
        let physical = ExactFifoNetwork::from_worldlines(&mouths, &throats).unwrap();
        let w = physical.earliest_arrival(2, 2, &q(9)).unwrap().unwrap();
        assert_eq!(w.slack(), q(-7));
        assert_eq!(w.entry_times, vec![q(9), q(10), q(1)]);
        assert!(matches!(
            physical.chronology_anywhere(),
            ExactChronology::CausalOnly(_)
        ));

        let mut opened = ExactFifoNetwork::new(vec![
            ClockWindow::default(),
            ClockWindow::new(Some(q(10)), Some(q(12))).unwrap(),
        ]);
        opened.add_edge(0, 1, PwlMap::translation(q(0))).unwrap();
        opened.add_edge(1, 0, PwlMap::translation(q(-5))).unwrap();
        let scan = opened.horizon(0, &q(0), &q(20)).unwrap();
        assert_eq!(scan.first_nonpositive.unwrap().departure, q(5));
        assert_eq!(scan.minimum.unwrap().slack(), q(-5));
        assert!(opened
            .strictly_timelike_return(&q(0), &q(20))
            .unwrap()
            .is_some());
    }

    #[test]
    fn fifo_dense_twenty_two_moving_mouths_find_eleven_gate_return() {
        // Eleven boosted station clusters on the line. Traversing gate i exits
        // one light-year from the next entry. Every unintended inter-cluster
        // leg costs at least 99 years in the common moving rest frame.
        let n = 11usize;
        let cruising =
            |x: i64| NullWorldline::new(frac(3 * x, 4), frac(5 * x, 4), q(2), vec![]).unwrap();
        let mut mouths = vec![];
        let mut throats = vec![];
        for i in 0..n {
            mouths.push(cruising(100 * i as i64));
            mouths.push(cruising(100 * ((i + 1) % n) as i64 + 1));
            let j = 2 * i;
            throats.push(ExactThroat {
                from: j,
                to: j + 1,
                offset: q(-2),
                window: ClockWindow::default(),
                zero_delay_inverse: Some(j + 1),
            });
            throats.push(ExactThroat {
                from: j + 1,
                to: j,
                offset: q(2),
                window: ClockWindow::default(),
                zero_delay_inverse: Some(j),
            });
        }
        let net = ExactFifoNetwork::from_worldlines(&mouths, &throats).unwrap();
        assert_eq!(net.edges.len(), 22 * 21);
        let report = net.horizon(0, &q(0), &q(4)).unwrap();
        let best = report.minimum.unwrap();
        assert_eq!(best.slack(), q(-22)); // Two laps within the physical bound.
        assert_eq!(best.edges.len(), 22);
        let entries: Vec<_> = best
            .edges
            .iter()
            .map(|e| net.endpoints(*e).unwrap().0)
            .collect();
        assert_eq!(entries[..n], (0..n).map(|i| 2 * i).collect::<Vec<_>>());
        assert_eq!(report.first_nonpositive.unwrap().departure, q(0));
    }

    #[test]
    fn fifo_anywhere_classifies_eternal_and_pinned_returns() {
        let mut net = ExactFifoNetwork::new(vec![ClockWindow::default()]);
        net.add_edge(0, 0, PwlMap::translation(q(1))).unwrap();
        assert_eq!(net.chronology_anywhere(), ExactChronology::Clear);
        net.add_edge(0, 0, PwlMap::translation(q(0))).unwrap();
        assert!(matches!(
            net.chronology_anywhere(),
            ExactChronology::CausalOnly(_)
        ));
        net.add_edge(0, 0, PwlMap::new(q(1000000), frac(1, 2), vec![]).unwrap())
            .unwrap();
        let ExactChronology::Timelike(w) = net.chronology_anywhere() else {
            panic!("strict return at late seed")
        };
        assert!(w.departure > q(2000000));
        assert_eq!(w.entry_times, vec![w.departure]);
    }

    #[test]
    fn fifo_finite_mouth_lifetimes_clip_signed_transfers_and_preserve_ids() {
        let finite = |a, b| ClockWindow::new(Some(q(a)), Some(q(b))).unwrap();
        let mouths: Vec<_> = (0..6)
            .map(|x| NullWorldline::new(q(0), q(x), q(1), vec![]).unwrap())
            .collect();
        let throats: Vec<_> = [
            (0, 1, -4, finite(11, 14)),
            (2, 3, 3, ClockWindow::default()),
            (4, 5, 4, ClockWindow::default()),
        ]
        .into_iter()
        .map(|(from, to, offset, window)| ExactThroat {
            from,
            to,
            offset: q(offset),
            window,
            zero_delay_inverse: None,
        })
        .collect();
        let lifetimes = [
            finite(0, 15),
            finite(6, 8),
            finite(0, 1),
            finite(20, 21),
            finite(1, 3),
            finite(-2, 6),
        ];
        let original = ExactFifoNetwork::from_worldlines(&mouths, &throats).unwrap();
        let mut clipped =
            ExactFifoNetwork::from_worldlines_with_lifetimes(&mouths, &lifetimes, &throats)
                .unwrap();
        assert!(ExactFifoNetwork::from_worldlines_with_lifetimes(
            &mouths,
            &lifetimes[..5],
            &throats
        )
        .is_err());
        for index in 0..9 {
            assert_eq!(clipped.endpoints(index), original.endpoints(index));
        }
        // Offset -4 pulls [6,8] back to [10,12], intersecting J at [11,12].
        assert!(clipped.earliest_arrival(0, 0, &q(10)).unwrap().is_none());
        assert_eq!(
            clipped
                .earliest_arrival(0, 0, &q(12))
                .unwrap()
                .unwrap()
                .arrival,
            q(11)
        );
        assert!(clipped.earliest_arrival(0, 0, &q(13)).unwrap().is_none());
        // Offset +4 limits the last throat to [1,2]; a departure at 1 waits
        // for the destination throat to open at 11 using original edge 6.
        let hit = clipped.earliest_arrival(2, 0, &q(1)).unwrap().unwrap();
        assert_eq!((hit.arrival, hit.edges), (q(11), vec![6]));
        assert!(clipped.earliest_arrival(2, 0, &q(3)).unwrap().is_none());
        // The middle throat's effective clock is empty in both directions.
        assert!(clipped
            .horizon(1, &q(-100), &q(100))
            .unwrap()
            .minimum
            .is_none());
        assert!(clipped.earliest_arrival(2, 1, &q(1)).unwrap().is_none());
        assert!(clipped
            .add_edge(1, 0, PwlMap::translation(q(0)))
            .unwrap()
            .is_none());
    }

    #[test]
    fn fifo_unreachable_and_domain_validation() {
        let net = ExactFifoNetwork::new(vec![ClockWindow::default()]);
        assert!(net.global_horizon(&q(0), &q(1)).unwrap().minimum.is_none());
        assert!(net.horizon(1, &q(0), &q(1)).is_err());
        assert!(net.horizon(0, &q(1), &q(0)).is_err());
        let wl = NullWorldline::new(q(0), q(0), q(1), vec![]).unwrap();
        let bogus = ExactThroat {
            from: 0,
            to: 1,
            offset: q(0),
            window: ClockWindow::default(),
            zero_delay_inverse: Some(0),
        };
        assert!(ExactFifoNetwork::from_worldlines(&[wl.clone(), wl], &[bogus]).is_err());
    }
}
