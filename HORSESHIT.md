# HORSESHIT.md — What Here Is Still Duplicated, Approximate, or Unbuilt

A blunt audit of every place where `nexus` currently relies on a hand-rolled twin, floating-point tolerances, bounded exponential search, instantaneous velocity kinks, or a non-reactive solo dummy—and what replaces each at the root.

---

## 1. `web/index.html` Runs a Drifted JavaScript Physics Clone Instead of `src/`

- **What it does now:** `web/index.html` re-implements a 1+1D/1+2D subset of Minkowski kinematics and Chronodynamic loop detection by hand in JavaScript (`adjudicateChronodynamics`), completely separate from the Rust library in `src/`.
- **Why that's horseshit:**
  1. **Missing cycle orientation:** `adjudicateChronodynamics` hardcodes only **3 of the 4** directed orientations of a two-wormhole Roman cycle (`[B->A, A->B]`, `[A->B, B->A]`, `[B->A, B->A]`), omitting `[A->B, A->B]`. Two gates configured with opposite-sign `offsetAB` can close a closed timelike curve through `[A->B, A->B]` while `web/index.html` reports the network safe.
  2. **Fixed grid instead of certified pruning:** Rather than running `WorldlineNetwork::scan_cycle`'s monotone interval test (`F_C(a) > b`), the JS loop steps `tau` on a raw `0.05 yr` / `0.10 yr` grid with `1e-4` slack, which can step clean across a brief grazing horizon.
  3. **Wrong victim rule and missing blast cascades:** Line 406 selects the Visser victim by bare `g1.massKg <= g2.massKg` instead of $\Lambda = \sigma \mu$ (ignoring the $1\%$ Hayward comm-gauge vs. $100\%$ shielded stargate factor), and omits the $1,368\text{ AU}$ light-speed energetic cascade pass altogether.
  4. **"Fog of light cone" is a client checkbox:** The entire 4D `state` sits in browser memory (`state.godEye`), so hiding spacelike-separated enemy launches is a UI convention rather than an epistemic boundary.
- **How to make it real:** Compile `nexus` directly to `wasm32-unknown-unknown` and drive `web/index.html` from the single Rust engine, deleting the JS physics loop; move two-player state behind a blinded referee endpoint that returns only `observe_at(p)` projections over the wire.

---

## 2. Lean 4 and Rust Are Unlinked, Completeness Is Only on Paper, and Rust Uses `f64` Tolerances

- **What it does now:** `proofs/Chronology.lean` (`Init` only, 606 lines) proves simple-cycle reduction, monotone interval pruning, McShane–Whitney Lipschitz interpolation, foliation soundness (`(c) ⇒ (a)`), and integer counterexamples. Meanwhile, `src/static_net.rs` and `src/worldline_net.rs` run IEEE-754 `f64` with `TOL = 1e-11` / `1e-7`.
- **Why that's horseshit:**
  1. **Soundness without completeness in Lean:** `Chronology.lean` proves that a $\kappa < 1$ mouth potential forbids `W(C) <= 0` cycles (`closed_foliated_cycle_strictly_positive`), not the Farkas / Bellman–Ford converse (`(a) ⇒ (c)`) that every cycle-positive stationary network admits such a potential. That direction lives only in prose in `CHRONOLOGY.md`.
  2. **Zero executable link:** Nothing in `cargo test` calls Lean, exports a verified Lean checker over C FFI (`@[export]`), or checks Rust's emitted `FoliationCertificate` / `CycleViolation` in exact arithmetic. Nor does `proofs/` carry automated mutation checks verifying that dropping immediate-inverse suppression (`next != prev.inverse`) or weakening strict `<` breaks the theorems.
  3. **`f64` boundary ambiguity and tangential null grazing:** Near $\kappa^* = 1$, IEEE-754 rounding in Euclidean norms `x.dist(y)` and Bellman–Ford relaxations (`TOL = 1e-11`) can misclassify a marginal null ring versus a $10^{-12}$-subcritical mesh. In `WorldlineNetwork::scan_cycle`, once a first horizon is found or when `b - a <= stop_width`, subdivision stops at `viol_min_grid = (tau_hi - tau_lo) * 1e-3`; an isolated tangential null graze ($F_C(\tau^*) = \tau^*$ with $F_C(\tau) > \tau$ for $\tau \ne \tau^*$) smaller than `tol` has no sign change and can slip past floating-point point evaluations without outward-rounded interval arithmetic.
- **How to make it real:** Formalize Bellman–Ford / Farkas completeness `(a) ↔ (c)` in Lean 4; export a verified rational (`BigRational`) certificate checker from Lean over C FFI (or check squared distances in exact rationals / algebraic bounds in Rust); and evaluate moving-mouth return maps over IEEE-1788 outward-rounded intervals so tangential horizons are enclosed rather than sampled.

---

## 3. Broken Boost Invariance in Blast Cascades, Oracle Leak in CLI `intercept`, and Dead Ship Dynamics

- **What it does now:** `SpacetimeBattle::adjudicate_history` (`src/game.rs`) resolves Visser horizons and $70\%$-mass blast shells, and `src/bin/nexus.rs` exposes an interactive `nexus play` CLI.
- **Why that's horseshit:**
  1. **Frame-dependent cascade kill distance (`src/game.rs:395, 422`):** When a collapsed mouth's light-speed blast shell hits another mouth at `hit_ev` from `det_ev`, `adjudicate_history` computes `let sep = hit_ev.t - det_ev.t` and tests `sep <= kill_r`. On a null ray, `hit_ev.t - det_ev.t` is the spatial distance *in the evaluation coordinate frame*, not in the collapsing mouth's rest frame (`-η(u_src, hit_ev - det_ev)`), and ignores relativistic Doppler/beaming on a moving target mouth. Our Lorentz-boost invariance unit test (`game.rs`) passed only because Scenario 1 has zero collapses; boosting Scenario 3 by `vel != 0` scales `hit_ev.t - det_ev.t` by a Doppler factor and changes whether neighbor gates survive!
  2. **Spacelike oracle leak in `nexus play`'s `intercept` print (`src/bin/nexus.rs:311`):** While `observe_at` and `validate_local_linelayer_burn` carefully avoid reading outside `J^-_N(HQ)`, the CLI handler for `intercept <beta>` computes `t_meet = (12.0 + 0.75 * 16.0 + beta * hq_time) / (beta + 0.75)` using `Vesper-Dreadnought`'s hardcoded launch (`t = 16, x = 12, v = -0.75c`) and prints the exact intercept point even at `t = 1.0 yr`—fifteen years before Vesper launches and 27 years before its starlight reaches HQ.
  3. **Half-wired vessel mechanics (`src/game.rs:148, 482`):** `VesselFate::DestroyedInEngagement` is defined on the enum and never constructed anywhere in `adjudicate_history`; `booked_transits` checks whether a ship is pinched mid-throat (`tau_entry <= tau_c <= tau_exit`) without splicing the ship's post-exit `PiecewiseWorldline` onto the destination mouth; and `Vesper-Dreadnought` in `nexus play` is a static rail that never observes its own `J^-_N` or maneuvers.
- **How to make it real:** Measure blast-shell flux covariantly in the collapsing mouth's rest 4-velocity $u_{\text{src}}$ (and target mouth's rest frame) and add a boosted Scenario 3 regression test; delete the hardcoded `t_meet` oracle print in `nexus.rs` and resolve ship-vs-ship engagements covariantly along worldline proximity in `adjudicate_history`; splice vessel worldlines across `booked_transits`; and drive Vesper from an opponent policy that takes ONLY `observe_at(q)` as input.

---

## 4. Exponential Cycle-DFS and Velocity-Kink Worldlines in `src/worldline_net.rs`

- **What it does now:** `PiecewiseWorldline` chains constant-velocity segments with instantaneous velocity jumps at breakpoints, and `WorldlineNetwork::scan_all_simple_cycles` enumerates simple cycles via depth-first search capped at `max_hops` (`min(|M|, 6)` in `game.rs:337`, `4` in `observe_at` at `game.rs:725`).
- **Why that's horseshit:**
  1. **Combinatorial blowup vs. missed long cycles:** Simple cycles in a dense $N$-mouth graph grow as $O(N!)$. Capping `max_hops` at `6` (or `4` in `observe_at`) makes small skirmishes fast at the cost of silently ignoring 7-gate Roman rings, while uncapping it blows up long before $K_{126}$. Yet Theorem 2 + Lemma 1's monotonicity of earliest causal arrival means finding the earliest chronology horizon $\inf \{ \tau_c : \exists C,\, F_C(\tau_c) \le \tau_c \}$ does *not* require enumerating all simple cycles upfront—it reduces to monotone earliest-arrival propagation over active throat events.
  2. **Infinite proper acceleration at kinks:** `push_leg` teleports 3-velocity from $\mathbf{v}_1$ to $\mathbf{v}_2$ in zero proper time. Real Orion's Arm linelayers tow mouths at $2.3g$ and fleets sprint at $10g$ along hyperbolic Rindler worldlines ($t(\tau) = t_0 + \frac{1}{a}\sinh(a\tau)$, $x(\tau) = x_0 + \frac{1}{a}(\cosh(a\tau) - 1)$), or park mouths in bound Keplerian orbits around a relay star.
- **How to make it real:** Add exact Rindler constant-proper-acceleration segments (and validated interval ODE enclosures for orbital curves) to `WorldlineSegment`, and replace `scan_all_simple_cycles` with an event-driven / time-expanded monotone label-setting horizon finder with no `max_hops = 6` cap.

---

## 5. Synthetic $K_{126}$ Coordinates and Unbuilt Institutional Games from `sources/`

- **What it does now:** `src/nexus_canon.rs` places 126 super-relays on concentric hexagonal rings (`z = 450 sin(φ id)`) and checks central/midpoint bilateral schedules; tactical play covers only military *Causal Fortress* skirmishes.
- **Why that's horseshit:**
  1. **Synthetic galactography and non-optimal forge siting:** Orion's Arm names real solar-neighborhood stars alongside outer sectors, whereas `build_canon_126_super_relays` uses a formulaic spiral, and `synthesize_bilateral_k126_schedule` evaluates fixed central or $0.90c$-seeded midpoint forges rather than solving the joint min-max Weylforge facility-location and variable-speed cruise optimization problem.
  2. **Two of the sharpest games in `sources/` have zero code yet:**
     - **The Wormhole Exchange (`sources/14-astra-sf.md`):** pricing and allocating scarce foliation potential $\psi(u)$ across competing linelayer syndicates, where adding one high-$\Delta t$ link consumes the safety slack of every cycle through that sector, and leasing *Buy Time Machine* void-mote loops trades setup time against $1.70\times$–$1.79\times$ interior compute.
     - **The Commonwealth With No Galactic Present (`sources/12-astra-hn.md`):** multi-system governance, treaties, and double-entry credit where charters, repeals, and settlements take effect strictly upon causal receipt in $J^-_{\mathcal{N}}(p)$ without any privileged server clock.
- **How to make it real:** Bundle a compact real 3D star catalog (HYG / Gaia nearby stars) for inner-sphere relays, solve optimal Weylforge siting via LP/parametric shortest paths, and build the Exchange + Commonwealth layer directly on top of `StaticNetwork`'s foliation potentials and `SpacetimeBattle`'s causal receipt cones.
