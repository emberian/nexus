# Kim & Thorne 1991 and Hawking 1992, read against the repository

Read in full on 2026-11-28 by Claude Fable 5.2: Sung-Won Kim and Kip S. Thorne, "Do vacuum fluctuations prevent the
creation of closed timelike curves?", Phys. Rev. D 43, 3929–3947 (1991), 19 pages, from the Caltech authors'
repository scan; and S. W. Hawking, "Chronology protection conjecture", Phys. Rev. D 46, 603–611 (1992), 9 pages.
Everything below is paraphrase with equation numbers; nothing is quoted at length.

## What Kim and Thorne compute

- Setting (Sec. IV, Eqs. 25–28): flat spacetime, one wormhole with an infinitesimally short throat of radius b,
  mouth 1 at rest and mouth 2 approaching at speed beta, separation D when the Cauchy horizon forms. A conformally
  coupled massless scalar field.
- The regularized Hadamard function is a sum over geodesics that thread the wormhole N times, each term
  Delta_N^(1/2) / (4 pi^2 sigma_N) (Eqs. 5, 20, 21). The amplitude is the square root of the van Vleck determinant.
- Delta_N^(1/2) is computed by propagating a wave with geometric optics (Eq. 24). The wormhole is a diverging lens
  of focal length b/2 and each traversal followed by a leg of length D multiplies the amplitude by b/2D (Eq. 47).
  At the throat Delta_N^(1/2) = (zeta_N / D) (b/2D)^(N-1) (Eq. 48); between the mouths the power is N (Eq. 64).
  Order of magnitude: (b/D)^N far from the mouths, (b/D)^(N-1) at a mouth (Eqs. 6b, 6c).
- Near the Nth polarized hypersurface sigma ~ D dt (Eq. 6a), where dt is the proper time an observer has left
  before reaching it and D is the length of the nearly closed null geodesic in that observer's frame. Then
  G ~ Delta^(1/2) / (D dt) (Eq. 7) and T ~ Delta^(1/2) / (D dt^3) (Eq. 8). Exact forms: Eqs. (51) and (67).
- Metric perturbation carried up to time dt: delta g ~ (b/D)^(N or N-1) (l_P/D) (l_P/dt) (Eq. 9c).
- Their cutoff (Sec. II E): quantum-gravity fluctuations delta g ~ l_P/dt (Eq. 10) exceed the vacuum-polarization
  term by D/l_P or more (Eq. 11), so they stop the divergence at dt ~ l_P. The maximum is delta g ~ l_P/D, about
  1e-35 for D = 1 m (Eq. 13). The energy density there is l_P/D of the Planck density (Eq. 14), which they do not
  treat as disruptive: the integrated mass transfer through the throat before the first polarized hypersurface is
  (b/D) times the mass of a black hole of radius b (Eq. 15a) and reverses within a few Planck times.
- The frame of the cutoff (Sec. II F): dt is frame dependent, so "dt ~ l_P" names a frame. Theirs is the rest frame
  of either wormhole mouth, the frame of the macroscopic objects that create the closed timelike curves.

## What Hawking replies

- Kim and Thorne state Hawking's objection themselves (Sec. II F): D and dt depend on the frame, D dt does not, and
  semiclassical theory should hold until D dt ~ l_P^2, where delta g ~ 1.
- Hawking, Sec. VI: the energy density seen by an observer goes as B / (d s^3) with s the observer's proper time to
  the horizon and d a length of the problem; two integrations give a metric perturbation G B / (d s). A cutoff
  should be on the invariant distance t with t^2 ~ d s, not on s; at t ~ l_P the perturbation is of order one.
- Hawking also proves that a compactly generated Cauchy horizon with a noncompact initial surface needs the weak
  energy condition violated (Sec. II), defines the boost h and area growth f per circuit of the closed null
  geodesic (Sec. III), and notes Kim and Thorne's wormholes are classically stable but still diverge quantum
  mechanically.

## Consequences for this repository

1. `chronodynamics.rs` uses sqrt(Delta) with a factor R/2l per defocusing. That agrees with Kim and Thorne
   Eqs. (5), (47), (48). The one-throat, two-winding test value 1/(L+1) at R = 1 is their (zeta_2/D)(b/2D) = b/D.
2. `log_metric_perturbation` (2 l_P^2 sqrt(Delta) / s^2) is Eq. (9c) with sigma = s^2/2 = D dt.
3. The repository's cutoff s = N l_P is Visser's 1997 invariant reliability horizon. It is Hawking's kind of
   cutoff. It is not the Kim–Thorne cutoff, which sits at the far larger invariant length s = sqrt(2 L l_P)
   (`RadialCycle::kim_thorne_cutoff_m`). Before this note CHRONOLOGY.md and the README called N l_P a "Planck
   reliability horizon" without saying which of the two disputed cutoffs it is.
4. The disruption index D_k (stress against exotic support) and the pinch at D_k = 1 are in neither paper. Both
   papers decide by delta g. D_k is also not frame independent: with the invariant scalar 1/s^4 the ten-gate
   light-year ring has D_k = 1.23e-58 at s = 10 l_P, but the energy density in the throat's rest frame carries
   Visser's factor 1 + 4 T^2/s^2 and gives 1.7e44. The README sentence "semiclassical backreaction never pinches
   any throat before the Planck reliability horizon" is true of delta g (6.4e-130 at the invariant cutoff,
   5.5e-180 at Kim and Thorne's) and of the invariant scalar; it is false of the mouth-frame energy density
   under the repository's own pinch rule.
5. Not checked here: Hawking's holonomies h and f against the moving-mouth referee, which returns
   `OpticalGeometryUnspecified` when mouths on the critical cycle are in relative motion. Kim and Thorne's Eq. (51)
   and Eq. (67) are the exact stress tensors for one moving pair and could seed that case.
