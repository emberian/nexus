//! Exact stationary chronology in units c = 1. Inputs are rationals from the
//! model, including all three spatial coordinates and the signed throat jumps.
//! A null itinerary must contain a nonconstant ambient leg. In particular the
//! instantaneous traversal of a reciprocal identification and its inverse is
//! constant in the quotient. Throat indices in witnesses are in traversal order.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Zero};
use std::cmp::Ordering;

pub type ExactPoint = [BigRational; 3];

/// Also a difference constraint `potential[to] <= potential[from] + weight`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RationalEdge {
    pub from: usize,
    pub to: usize,
    pub weight: BigRational,
}

#[derive(Clone, Debug, Default)]
pub struct ExactStationaryNetwork {
    pub positions: Vec<ExactPoint>,
    /// Directed throat jumps. A reciprocal pair has opposite weights.
    pub throats: Vec<RationalEdge>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ExactBellmanFord {
    Potential(Vec<BigRational>),
    /// Indices into the supplied edge list, preserving parallel edge identities.
    NegativeCycle(Vec<usize>),
}

/// All-source Bellman–Ford on rational weights. At convergence every edge
/// inequality holds. An improvement in pass V proves a negative cycle.
/// O(V E) rational relaxations and O(V) working labels.
pub fn bellman_ford_exact(
    vertices: usize,
    edges: &[RationalEdge],
) -> Result<ExactBellmanFord, &'static str> {
    if edges.iter().any(|e| e.from >= vertices || e.to >= vertices) {
        return Err("edge endpoint outside vertex set");
    }
    let mut distance = vec![BigRational::zero(); vertices];
    let mut pred = vec![None; vertices];
    for pass in 0..vertices {
        let mut last = None;
        for (id, e) in edges.iter().enumerate() {
            let candidate = &distance[e.from] + &e.weight;
            if candidate < distance[e.to] {
                distance[e.to] = candidate;
                pred[e.to] = Some(id);
                last = Some(e.to);
            }
        }
        let Some(mut v) = last else { break };
        if pass + 1 == vertices {
            for _ in 0..vertices {
                v = edges[pred[v].expect("updated path contains a cycle")].from;
            }
            let start = v;
            let mut cycle = Vec::new();
            loop {
                let edge = pred[v].expect("cycle predecessor");
                cycle.push(edge);
                v = edges[edge].from;
                if v == start {
                    break;
                }
            }
            cycle.reverse();
            return Ok(ExactBellmanFord::NegativeCycle(cycle));
        }
    }
    Ok(ExactBellmanFord::Potential(distance))
}

fn distance_squared(a: &ExactPoint, b: &ExactPoint) -> BigRational {
    a.iter()
        .zip(b)
        .map(|(x, y)| {
            let d = x - y;
            &d * &d
        })
        .sum()
}

/// Compares |p-q| with kappa * ||x-y|| by squaring and cross-multiplying.
/// `Less` is strict even when the Euclidean chord is irrational.
pub fn compare_chord_exact(
    x: &ExactPoint,
    y: &ExactPoint,
    p: &BigRational,
    q: &BigRational,
    kappa: &BigRational,
) -> Result<Ordering, &'static str> {
    if kappa < &BigRational::zero() {
        return Err("negative Lipschitz bound");
    }
    let scaled = (p - q) * kappa.denom();
    let lhs = &scaled * &scaled;
    let rhs = distance_squared(x, y) * (kappa.numer() * kappa.numer());
    Ok(lhs.cmp(&rhs))
}

/// Checks a spacelike certificate with claimed 0 <= kappa < 1. A slope may
/// attain that claimed bound. Co-located mouths must have equal potentials.
/// Reciprocal directed inequalities force exact throat equalities.
pub fn verify_foliation_exact(
    net: &ExactStationaryNetwork,
    potential: &[BigRational],
    kappa: &BigRational,
) -> Result<bool, &'static str> {
    net.validate()?;
    if potential.len() != net.positions.len()
        || kappa < &BigRational::zero()
        || kappa >= &BigRational::one()
    {
        return Ok(false);
    }
    for e in &net.throats {
        if &potential[e.to] - &potential[e.from] > e.weight {
            return Ok(false);
        }
    }
    for (i, x) in net.positions.iter().enumerate() {
        for (j, y) in net.positions[..i].iter().enumerate() {
            if compare_chord_exact(x, y, &potential[i], &potential[j], kappa)? == Ordering::Greater
            {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ExactViolation {
    Timelike,
    Null,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ExactChronology {
    Safe,
    Violated {
        kind: ExactViolation,
        throat_cycle: Vec<usize>,
    },
}

/// Rational square roots are returned exactly, including non-dyadic roots.
/// Otherwise floor(sqrt(s) * 2^bits) is an integer square root after clearing
/// the denominator. Both bounds are then strict.
fn sqrt_bounds(s: &BigRational, bits: usize) -> Result<(BigRational, BigRational), &'static str> {
    let n = s.numer().sqrt();
    let d = s.denom().sqrt();
    if &n * &n == *s.numer() && &d * &d == *s.denom() {
        let root = BigRational::new(n, d);
        return Ok((root.clone(), root));
    }
    let shift = bits
        .checked_mul(2)
        .ok_or("sqrt precision exceeds address space")?;
    let scale = BigInt::one() << bits;
    let floor = ((s.numer() << shift) / s.denom()).sqrt();
    Ok((
        BigRational::new(floor.clone(), scale.clone()),
        BigRational::new(floor + 1, scale),
    ))
}

/// Signed stationary slack represented as a rational jump total plus the sum
/// of the nonnegative square roots of the squared ambient leg lengths.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExactCycleSlack {
    throat_jumps: BigRational,
    squared_legs: Vec<BigRational>,
}

impl ExactCycleSlack {
    /// Exact lower and upper rational bounds, equal whenever the slack is
    /// rational. Each irrational leg contributes at most 2^(-bits) of width.
    pub fn bounds(&self, bits: usize) -> Result<(BigRational, BigRational), &'static str> {
        let (mut lo, mut hi) = (self.throat_jumps.clone(), self.throat_jumps.clone());
        for s in &self.squared_legs {
            let (a, b) = sqrt_bounds(s, bits)?;
            lo += a;
            hi += b;
        }
        Ok((lo, hi))
    }
}

/// Constructs the exact signed slack of a nonempty cyclic sequence of throats.
pub fn cycle_slack_exact(
    net: &ExactStationaryNetwork,
    cycle: &[usize],
) -> Result<ExactCycleSlack, &'static str> {
    net.validate()?;
    if cycle.is_empty() || cycle.iter().any(|id| *id >= net.throats.len()) {
        return Err("invalid throat cycle");
    }
    let jumps: BigRational = cycle.iter().map(|&i| &net.throats[i].weight).sum();
    let squares: Vec<_> = cycle
        .iter()
        .zip(cycle.iter().cycle().skip(1))
        .map(|(&i, &j)| {
            distance_squared(
                &net.positions[net.throats[i].to],
                &net.positions[net.throats[j].from],
            )
        })
        .collect();
    Ok(ExactCycleSlack {
        throat_jumps: jumps,
        squared_legs: squares,
    })
}

/// Recomputes the closed itinerary's signed slack from its throat indices.
/// A constant zero-slack itinerary proves no violation. Rational leg lengths
/// need one pass. For other chords the precision is doubled until the sign is
/// certified (see `ExactStationaryNetwork::classify_exact`).
pub fn verify_cycle_violation_exact(
    net: &ExactStationaryNetwork,
    cycle: &[usize],
) -> Result<Option<ExactViolation>, &'static str> {
    let slack = cycle_slack_exact(net, cycle)?;
    let mut bits = 16usize;
    loop {
        let (lo, hi) = slack.bounds(bits)?;
        if hi < BigRational::zero() {
            return Ok(Some(ExactViolation::Timelike));
        }
        if lo == hi && lo.is_zero() && slack.squared_legs.iter().any(|s| !s.is_zero()) {
            return Ok(Some(ExactViolation::Null));
        }
        // For a non-singleton enclosure at least one lower endpoint is strict.
        if lo >= BigRational::zero() {
            return Ok(None);
        }
        bits = bits
            .checked_mul(2)
            .ok_or("sqrt precision exceeds address space")?;
    }
}

impl ExactStationaryNetwork {
    fn validate(&self) -> Result<(), &'static str> {
        let n = self.positions.len();
        if self
            .throats
            .iter()
            .any(|e| e.from >= n || e.to >= n || e.from == e.to)
        {
            return Err("invalid throat endpoints");
        }
        Ok(())
    }

    /// Uses supplied nonnegative rational chord bounds. The callback receives
    /// (i, j, squared distance) once for each j < i. Every enclosure is checked
    /// against the coordinates. `None` means the bounds did not decide the sign.
    /// Uses O(M (M²+H)) rational operations and O(M²+H) edges per call.
    pub fn classify_with_bounds<F>(
        &self,
        mut bounds: F,
    ) -> Result<Option<ExactChronology>, &'static str>
    where
        F: FnMut(usize, usize, &BigRational) -> Result<(BigRational, BigRational), &'static str>,
    {
        self.validate()?;
        let n = self.positions.len();
        let h = self.throats.len();
        let mut lower = self.throats.clone();
        let mut upper = self.throats.clone();
        // Some(true) marks an attained lower bound on a nonconstant ambient
        // leg. Some(false) marks other attained edges (including throats).
        let mut attained_positive = vec![Some(false); h];
        for (i, x) in self.positions.iter().enumerate() {
            for (j, y) in self.positions[..i].iter().enumerate() {
                let s = distance_squared(x, y);
                let (lo, hi) = bounds(i, j, &s)?;
                let lo2 = &lo * &lo;
                if lo < BigRational::zero() || hi < lo || lo2 > s || &hi * &hi < s {
                    return Err("invalid rational chord enclosure");
                }
                for (from, to) in [(i, j), (j, i)] {
                    lower.push(RationalEdge {
                        from,
                        to,
                        weight: lo.clone(),
                    });
                    upper.push(RationalEdge {
                        from,
                        to,
                        weight: hi.clone(),
                    });
                    attained_positive.push((lo2 == s).then_some(!s.is_zero()));
                }
            }
        }
        let throat_ids = |cycle: Vec<usize>| cycle.into_iter().filter(|id| *id < h).collect();
        let potential = match bellman_ford_exact(n, &lower)? {
            ExactBellmanFord::NegativeCycle(_) => {
                return match bellman_ford_exact(n, &upper)? {
                    ExactBellmanFord::Potential(_) => Ok(None),
                    ExactBellmanFord::NegativeCycle(c) => Ok(Some(ExactChronology::Violated {
                        kind: ExactViolation::Timelike,
                        throat_cycle: throat_ids(c),
                    })),
                };
            }
            ExactBellmanFord::Potential(p) => p,
        };
        // All true reduced costs are nonnegative. A true zero cycle uses only
        // tight, attained arcs. Mark positive-length ambient legs with -1 so
        // a negative cycle here means a nonconstant zero-slack itinerary.
        let mut tight = Vec::new();
        let mut original = Vec::new();
        for (id, e) in lower.iter().enumerate() {
            if let Some(positive) = attained_positive[id] {
                if &potential[e.from] + &e.weight == potential[e.to] {
                    tight.push(RationalEdge {
                        from: e.from,
                        to: e.to,
                        weight: if positive {
                            -BigRational::one()
                        } else {
                            BigRational::zero()
                        },
                    });
                    original.push(id);
                }
            }
        }
        Ok(Some(match bellman_ford_exact(n, &tight)? {
            ExactBellmanFord::Potential(_) => ExactChronology::Safe,
            ExactBellmanFord::NegativeCycle(c) => ExactChronology::Violated {
                kind: ExactViolation::Null,
                throat_cycle: throat_ids(c.into_iter().map(|i| original[i]).collect()),
            },
        }))
    }

    /// Classifies the represented stationary geometry exactly. A finite number
    /// of simple cycles suffices. A positive sum of square roots of rationals
    /// is rational only if every summand is rational: in the multiquadratic
    /// splitting field any automorphism that flips at least one positive root
    /// strictly reduces the sum. Thus genuine zero cycles have exact bounds;
    /// successive refinements eventually resolve all nonzero cycle signs.
    /// The refinement count for sums of radicals has no polynomial guarantee.
    pub fn classify_exact(&self) -> Result<ExactChronology, &'static str> {
        let mut bits = 16usize;
        loop {
            if let Some(report) = self.classify_with_bounds(|_, _, s| sqrt_bounds(s, bits))? {
                return Ok(report);
            }
            bits = bits
                .checked_mul(2)
                .ok_or("sqrt precision exceeds address space")?;
        }
    }
}

#[cfg(test)]
mod fifo_exact_tests {
    use super::*;

    fn q(i: i64) -> BigRational {
        BigRational::from_integer(i.into())
    }
    fn point(x: i64, y: i64, z: i64) -> ExactPoint {
        [q(x), q(y), q(z)]
    }
    fn edge(from: usize, to: usize, weight: BigRational) -> RationalEdge {
        RationalEdge { from, to, weight }
    }
    fn pair(pos: ExactPoint, shift: BigRational) -> ExactStationaryNetwork {
        ExactStationaryNetwork {
            positions: vec![point(0, 0, 0), pos],
            throats: vec![edge(0, 1, -&shift), edge(1, 0, shift)],
        }
    }

    #[test]
    fn arbitrarily_close_to_luminal_boundary() {
        let eps = BigRational::new(1.into(), BigInt::from(10).pow(30));
        for (shift, kind) in [
            (q(1) - &eps, None),
            (q(1), Some(ExactViolation::Null)),
            (q(1) + &eps, Some(ExactViolation::Timelike)),
        ] {
            let net = pair(point(1, 0, 0), shift.clone());
            let slack = q(1) - &shift;
            assert_eq!(
                cycle_slack_exact(&net, &[0]).unwrap().bounds(0).unwrap(),
                (slack.clone(), slack)
            );
            assert_eq!(verify_cycle_violation_exact(&net, &[0]).unwrap(), kind);
            assert_eq!(verify_cycle_violation_exact(&net, &[0, 1]).unwrap(), None);
            assert_eq!(
                net.classify_exact().unwrap(),
                kind.map_or(ExactChronology::Safe, |kind| ExactChronology::Violated {
                    kind,
                    throat_cycle: vec![0]
                })
            );
            assert_eq!(
                verify_foliation_exact(&net, &[q(0), -&shift], &shift).unwrap(),
                kind.is_none()
            );
        }
    }

    #[test]
    fn exact_squared_foliation_and_degenerate_certificates() {
        let net = pair(point(1, 1, 1), q(1));
        let potential = [q(1), q(0)];
        let kappa = BigRational::new(3.into(), 5.into());
        assert_eq!(
            compare_chord_exact(
                &net.positions[0],
                &net.positions[1],
                &potential[0],
                &potential[1],
                &kappa
            )
            .unwrap(),
            Ordering::Less
        );
        assert!(verify_foliation_exact(&net, &potential, &kappa).unwrap());
        assert!(!verify_foliation_exact(&net, &[q(1), q(1)], &kappa).unwrap());
        assert!(!verify_foliation_exact(&net, &potential, &(q(1) / q(2))).unwrap());
        assert!(!verify_foliation_exact(&net, &potential[..1], &kappa).unwrap());
        assert!(!verify_foliation_exact(&net, &potential, &q(-1)).unwrap());
        let coincident = pair(point(0, 0, 0), q(0));
        assert!(verify_foliation_exact(&coincident, &[q(7), q(7)], &q(0)).unwrap());
        assert!(!verify_foliation_exact(&coincident, &[q(7), q(8)], &kappa).unwrap());
        assert_eq!(coincident.classify_exact().unwrap(), ExactChronology::Safe);
        assert_eq!(
            verify_cycle_violation_exact(&coincident, &[0]).unwrap(),
            None
        );
        assert!(verify_cycle_violation_exact(&net, &[]).is_err());
        assert!(verify_cycle_violation_exact(&net, &[999]).is_err());
    }

    #[test]
    fn refine_radical_bounds_and_refuse_false_certificates() {
        // sqrt(2) is strictly between these two adjacent decimal rationals.
        let lo = BigRational::new(
            1_414_213_562_373_095_048_i64.into(),
            BigInt::from(10).pow(18),
        );
        let hi = &lo + BigRational::new(1.into(), BigInt::from(10).pow(18));
        for (shift, kind) in [(lo, None), (hi, Some(ExactViolation::Timelike))] {
            let net = pair(point(1, 1, 0), shift);
            assert_eq!(
                net.classify_with_bounds(|_, _, _| Ok((q(1), q(2))))
                    .unwrap(),
                None
            );
            assert!(net
                .classify_with_bounds(|_, _, _| Ok((q(0), q(1))))
                .is_err());
            assert!(net
                .classify_with_bounds(|_, _, _| Ok((q(-1), q(2))))
                .is_err());
            assert_eq!(verify_cycle_violation_exact(&net, &[0]).unwrap(), kind);
            assert_eq!(
                net.classify_exact().unwrap(),
                kind.map_or(ExactChronology::Safe, |kind| ExactChronology::Violated {
                    kind,
                    throat_cycle: vec![0]
                })
            );
        }
        let net = pair([q(1) / q(3), q(0), q(0)], q(1) / q(3));
        assert!(matches!(
            net.classify_exact().unwrap(),
            ExactChronology::Violated {
                kind: ExactViolation::Null,
                ..
            }
        ));
        // A loose upper endpoint must not mask an attained lower equality.
        assert_eq!(
            net.classify_with_bounds(|_, _, _| Ok((q(1) / q(3), q(2))))
                .unwrap()
                .unwrap(),
            net.classify_exact().unwrap()
        );
    }

    #[test]
    fn several_throats_needed_and_parallel_edges_replay() {
        // Each shift has magnitude six over a baseline of ten. Across the two
        // gates a ten-unit ambient chord is replaced by a one-unit connection.
        let net = ExactStationaryNetwork {
            positions: vec![
                point(0, 0, 0),
                point(10, 0, 0),
                point(10, 1, 0),
                point(0, 1, 0),
            ],
            throats: vec![edge(0, 1, q(6)), edge(0, 1, q(-6)), edge(2, 3, q(-6))],
        };
        let ExactChronology::Violated { kind, throat_cycle } = net.classify_exact().unwrap() else {
            panic!("expected Roman ring")
        };
        assert_eq!(kind, ExactViolation::Timelike);
        assert_eq!(throat_cycle.len(), 2);
        assert!(throat_cycle.contains(&1) && throat_cycle.contains(&2));
        assert_eq!(
            verify_cycle_violation_exact(&net, &throat_cycle).unwrap(),
            Some(kind)
        );
        let edges = [edge(2, 3, q(-3)), edge(3, 2, q(3)), edge(0, 1, q(-9))];
        let ExactBellmanFord::Potential(p) = bellman_ford_exact(4, &edges).unwrap() else {
            panic!()
        };
        assert!(edges.iter().all(|e| &p[e.to] - &p[e.from] <= e.weight));
        assert!(bellman_ford_exact(3, &edges).is_err());
        assert_eq!(
            bellman_ford_exact(0, &[]).unwrap(),
            ExactBellmanFord::Potential(vec![])
        );
    }

    #[test]
    fn strict_violation_wins_over_null_in_another_pair() {
        let mut net = pair(point(1, 0, 0), q(1));
        net.positions.extend([point(100, 0, 0), point(101, 1, 0)]);
        let p = BigRational::new(1_414_213_563.into(), 1_000_000_000.into());
        net.throats.extend([edge(2, 3, -&p), edge(3, 2, p)]);
        let ExactChronology::Violated { kind, throat_cycle } = net.classify_exact().unwrap() else {
            panic!("expected strict violation");
        };
        assert_eq!(kind, ExactViolation::Timelike);
        assert_eq!(
            verify_cycle_violation_exact(&net, &throat_cycle).unwrap(),
            Some(kind)
        );
        // A safe irrational pair coexists with the exact rational null ring.
        net.throats[2].weight = q(-1);
        net.throats[3].weight = q(1);
        assert_eq!(
            net.classify_exact().unwrap(),
            ExactChronology::Violated {
                kind: ExactViolation::Null,
                throat_cycle: vec![0],
            }
        );
    }

    #[test]
    fn static_adapter_preserves_indices_and_checks_claimed_margin() {
        use crate::spacetime::Vec3;
        use crate::static_net::{FoliationCertificate, StaticNetwork};
        let mut net = StaticNetwork::new();
        for x in [-1.0, 0.0, 1.0] {
            net.add_mouth("", Vec3::new(x, 0.0, 0.0), 0.0, 0.0, None);
        }
        net.add_bidirectional_wormhole(0, 1, 0.0);
        net.add_bidirectional_wormhole(1, 2, -1.0);
        net.mouths[0].alive = false;
        assert_eq!(
            net.check_chronology_exact().unwrap(),
            ExactChronology::Violated {
                kind: ExactViolation::Null,
                throat_cycle: vec![2]
            }
        );
        let crate::static_net::ChronologyReport::Violated(mut proposal) =
            net.check_chronology(true)
        else {
            panic!("expected a boundary witness")
        };
        assert!(net.verify_cycle_violation_exact(&proposal).unwrap());
        proposal.is_strict_ctc = true;
        assert!(!net.verify_cycle_violation_exact(&proposal).unwrap());
        net.throats[2].dt = -0.5;
        net.throats[3].dt = 0.5;
        assert_eq!(net.check_chronology_exact().unwrap(), ExactChronology::Safe);
        let mut cert = FoliationCertificate {
            mouth_potential: vec![None, Some(0.0), Some(-0.5)],
            kappa: 0.5,
            certified_min_slack_ratio: 0.5,
        };
        assert!(net.verify_certificate_exact(&cert).unwrap());
        cert.mouth_potential[0] = Some(1.0);
        assert!(!net.verify_certificate_exact(&cert).unwrap());
        cert.mouth_potential[0] = None;
        cert.certified_min_slack_ratio = 0.5_f64.next_up();
        assert!(!net.verify_certificate_exact(&cert).unwrap());
        net.mouths[1].pos = Vec3::new(f64::NAN, 0.0, 0.0);
        assert!(net.check_chronology_exact().is_err());
    }
}
