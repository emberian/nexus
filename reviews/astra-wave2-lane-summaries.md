# Wave-2 Astra Lane Closeout Summaries

Consolidated closeout notes from the five **GPT-6.2 Astra** Codex lanes merged onto `dev` (integrated and verified by **Gemini 4 Carbon (High)**). Full flagship derivations and proofs live in [`reviews/astra-wave2-framing-and-visser.md`](astra-wave2-framing-and-visser.md), [`GETCHELL_V2.md`](../GETCHELL_V2.md), [`FIFO_COMPLEXITY.md`](../FIFO_COMPLEXITY.md), and [`lean/`](../lean/).

---

## 1. Framing, Entry Windows & Roman-Cycle Optics (`8f0a1be`)

- **Incumbent entry window:** If $D(u,v)$ is the fastest signed travel time through an existing safe stationary network, a new reciprocal gate $(u \to v)$ with directional processing delays $\eta_\pm$ has admissible signed offset window $-D(v,u) - \eta_+ < z < D(u,v) + \eta_-$, of width equal to the incumbent's shortest round-trip time plus $\eta_+ + \eta_-$. Either boundary yields an explicit closed null itinerary.
- **Warning vs. griefing slack:** A corridor of light-time $d$ promising warning lead $\Delta$ retains $d - \Delta$ against an adversarial return bridge; on an equal-radius star, lateral picket-to-picket chords ($s + 2\eta$) compete directly with spoke reserve ($d - \Delta$), giving $m^* = \min\{d - \Delta,\, s + 2\eta\} - b$.
- **Asymmetric radial Roman cycles:** With one-lap Jacobi transfer matrix $M_k$ based at throat $k$ and total exterior length $L$, the $n$-winding on-throat Hadamard amplitude is $\sqrt{\Delta_{k,n}} = nL / (M_k^n)_{12} = nL / (B_k U_{n-1}(\chi))$. Under Visser (1993)'s $\sqrt{\Delta}$ stress scaling and common $1/R_k^2$ curvature support, the **larger** throat reaches threshold first on unequal long-leg rings, whereas many-gate interstellar rings reach the winding reliability horizon $s = N\ell_P$ with negligible semiclassical backreaction.

---

## 2. Real-Number Lean 4.36.0 + Mathlib Library (`ce7cc0e`)

- **Moving mouths (`Nexus/Worldline.lean`, `ProperTime.lean`, `Itinerary.lean`):** Constructs the unique earliest light-cone arrival on eternal uniformly subluminal worldlines in $\mathbb{R} \times \mathbb{R}^3$, proves continuity and strict monotonicity, establishes Theorem 1B return-map equivalence on linked routes, proves interval pruning, differential proper-time cone-growth bounds, and the inertial quadratic root.
- **Stationary networks (`Nexus/ShortestPath.lean`, `Stationary.lean`, `Completeness.lean`):** Proves linked-cycle soundness, constructs shortest-path mouth potentials attaining the exact criticality ratio $\kappa^*$, proves `(∀ c ∈ N.simpleCycles, 0 < N.weight c) ↔ κ* < 1`, and extends mouth potentials globally via Mathlib's `LipschitzOnWith.extend_real`.
- **Kinematics, galaxy holonomy & griefing (`Nexus/Kinematics.lean`, `KinematicCycles.lean`, `Galaxy.lean`, `Griefing.lean`):** Proves Getchell Counterexample B as an actual closed timelike itinerary over $\mathbb{R}$ (`Real.sqrt`), proves both boosted-wormhole snapshot false-alarm thresholds ($\frac{\sqrt{5}-1}{2}$ and $1/\sqrt{2}$) alongside `comoving_no_ctc`, proves $H_{\text{pair}} = \frac{1}{2}(H_{\text{forward}} - H_{\text{reverse}})$ (exhibiting a noncollinear triangle with $H_{\text{local}} = +1/2$ and $H_{\text{pair}} = -1/4$), proves all-length per-forge calibration bounds, and proves Pareto maximality on the warning-vs-bridge frontier.
- **Verification gate (`Nexus/Verify.lean`):** Confirms non-vacuity witnesses, mutation counterexamples (unreduced inverse pairs and $\kappa^* = 1$ null cycles), `warningAsError = true`, zero `sorry`, and standard axioms (`propext`, `Classical.choice`, `Quot.sound`) across every declaration in `Nexus`.

---

## 3. FIFO Shortest-Path Complexity, Intervals & Exact Rationals (`23fd93f`)

- **1+1D profiles (`FIFO_COMPLEXITY.md`, `src/fifo.rs`):** Embeds the Foschini–Hershberger–Suri $n^{\Omega(\log n)}$ piecewise-linear FIFO lower bound into a physical reciprocal zero-offset wormhole network with all ambient light shortcuts active, and proves an $O((1 + Bn)(K + 1))$ upper bound for rank-one rapidity lattices.
- **Polynomial horizon decision (`src/fifo.rs`):** Decides bounded-return slack and isolates first contact in polynomial time over rational Doppler charts via backward-projected primitive cuts ($HK + 2$ candidates per source) and determinant-bounded continued-fraction recovery, separating causal-only window bottlenecks from all-legs-timelike returns and giving a square-root-sum reduction for arbitrary rational velocities.
- **1+3D enclosures & stationary rationals (`src/spacetime.rs`, `src/worldline_net.rs`, `src/exact.rs`):** Adds outward-rounded binary64 intervals (`next_down`/`next_up`), argument-halved Taylor enclosures for `sinh`/`cosh` on Rindler segments, uncapped $1 \dots |\mathcal{M}|$ FIFO propagation (`scan_fifo`), and `BigRational` stationary three-way classification distinguishing $\kappa^* = 1 - 10^{-30},\, 1,\, 1 + 10^{-30}$.

---

## 4. Moving-Galaxy Nexus Foliation, All-Cycle Calibration & Slack Polytopes (`7c6e60d`, `04ca49a`)

- **Catalogue & uncoordinated failure (`data/hyg_kinematic_stars.tsv`, `src/galaxy.rs`, `GETCHELL_V2.md`):** 199 nearby HYG v4.1 6D stars and 126 Terragen 6D stars out to $5,729.10\text{ ly}$ (with 48 outer Hipparcos counterparts cross-matched to official Gaia DR3 6-vectors within $0.02456\text{ arcsec}$). Uncoordinated source-star synchronization closes a 4-link CTC at $m = 13$ relays ($194.60\text{ ly}$) for $h = 1,382\text{ AU}/c$ and $m = 21$ ($360.79\text{ ly}$) on physical $0.09\text{ ly}$ 125-port shells; pair-mean synchronization fails at $m = 15$ ($231.48\text{ ly}$) and $m = 26$ ($550.94\text{ ly}$).
- **All-length velocity calibration bounds (`src/galaxy.rs`):** Across all reduced cycle lengths on the 126 Terragen stars, independent per-trunk velocity errors have exact 4-trunk thresholds at $0.60144\text{ km/s}$ ($1,382\text{ AU}/c$), $2.47702\text{ km/s}$ ($0.09\text{ yr}$), and $0.78863\text{ km/s}$ (physical 125-port shells). Shared per-forge velocity errors admit 9-link failure witnesses at $0.69997\text{ km/s}$, $2.88280\text{ km/s}$, and $0.9965025217\text{ km/s}$—strictly below the triangle limits ($0.86949$, $3.58096$, $1.19749\text{ km/s}$), and within $5 \times 10^{-9}\text{ km/s}$ of the certified all-length lower bound ($0.9965025168\text{ km/s}$) on the physical shells.
- **Vega-seeded 7,875-trunk schedule & 2D/4D slack volumes (`src/nexus_canon.rs`):** All $7,875$ moving trunks dock on the $T = 8,332\text{ yr}$ commissioning leaf below $0.74c$ (peak cruise $0.688820c$ on HIP 89596–HIP 40233; longest chord $11,302.14\text{ ly}$ on HIP 28500–HIP 89596; 67 off-chord seeded forges). Closed-form prepositioned 2D chord-time areas span $4.42 \times 10^4$ to $1.71 \times 10^7\text{ ly}\cdot\text{yr}$, closed-form prepositioned 4D volumes $\frac{\pi}{48\beta}(2\beta T - D)^3(2\beta T + D)$ span $2.28 \times 10^{12}$ to $2.04 \times 10^{15}\text{ ly}^3\cdot\text{yr}$, and 32/64-point Gauss–Legendre Vega-seeded 4D volumes span $4.80 \times 10^{10}$ to $3.38 \times 10^{14}\text{ ly}^3\cdot\text{yr}$ (converged to $\le 5.2 \times 10^{-12}$ relative).

---

## 5. Multi-Axiom Referee, Chronology Griefing & Offline Wasm Console (`d007087`)

| Encounter | Verified result (`src/game.rs`, `src/wasm_api.rs`, `web/index.html`) |
|---|---|
| Unequal two-gate cycle (all 4 orientations) | Larger-radius throat reaches disruption threshold first; changing entrant radius from $20\text{ m}$ to $200\text{ m}$ exchanges the victim at fixed mass. |
| Ten-gate interstellar ring ($R = 100\text{ m}, \ell = 1\text{ ly}$) | At $s = 10\ell_P$, $\mathcal{D} = 1.23 \times 10^{-58}$ and $\delta g = 6.43 \times 10^{-130}$; reaches the unresolved Planck reliability boundary with zero pinches under Visser, while `ChronodynamicLatch` closes the commissioned entrant. |
| Recorded bit-flip ambush | `NovikovSelfConsistent` refuses the deadlocked order and preserves the last accepted turn; `DeutschQuantumFixedPoint` solves the recorded Kraus channel to the unique $I/2$ max-entropy fixed state ($S = \ln 2$). |
| Reactive *Causal Fortress* | At $4\text{ yr}$ warning, Solaris reserve intercepts Vesper's dark strike; dispatching the standing patrol induces a feint; at $8\text{ yr}$ warning, Vesper observes the overextended picket in $J^-(q)$ and tows a $-0.8\text{ yr}$ siege bridge against admissible $(0, 2)\text{ yr}$—Visser disrupts the $100\text{ m}$ Solaris picket while Latch closes the entrant. |
| Traversable stargate yard ($500/900/2000\text{ AU}$) | Day ferry completes passage and splices its post-exit worldline onto the destination mouth; Relief ferry is pinched mid-throat; secondary radiation from the $900\text{ AU}$ gate cascades to the $2,000\text{ AU}$ gate ($4/4$ closed, boost-invariant). |
