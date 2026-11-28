# HORSESHIT.md — What Was Replaced at the Root, and What Still Remains Approximate or Unbuilt

Wave 1 wrote this file to call out five places where `nexus` relied on a drifted JavaScript twin, `Init`-only integer Lean stubs, `f64` point sampling, an invented $\Lambda = \sigma \mu$ collapse index, capped 6-hop DFS, and static synthetic coordinates. Wave 2 replaced those five foundations; this updated audit records both what closed and **what genuinely remains unlinked, approximate, or unbuilt right now**.

---

## Closed in Wave 2

1. **Deleted the JavaScript physics clone in [`web/index.html`](web/index.html):** [`scripts/build-wasm.sh`](scripts/build-wasm.sh) compiles the Rust library (`src/`) to `wasm32-unknown-unknown` and embeds it directly into `web/index.html` via [`src/wasm_api.rs`](src/wasm_api.rs), exercising all four two-gate Roman orientations, yard radiation cascades, 10-gate Planck horizons, entry windows, and all four causality axioms from one engine.
2. **Real-number Lean `4.36.0` + Mathlib library in [`lean/`](lean/):** Proves continuous Minkowski light-cone arrivals (`Nexus.Worldline`), differential proper-time bounds and closed-form quadratic roots (`Nexus.ProperTime`), Theorem 1B return-map equivalence on linked routes (`Nexus.Itinerary`), stationary linked-cycle soundness + Karp/Bellman–Ford completeness `(a) ↔ (c)` + `LipschitzOnWith.extend_real` (`Nexus.Stationary`, `Nexus.Completeness`), `Real.sqrt` Lorentz thresholds and Getchell B (`Nexus.Kinematics`, `Nexus.KinematicCycles`), moving-galaxy holonomy (`Nexus.Galaxy`), and Pareto griefing (`Nexus.Griefing`), gated by `Nexus.Verify` (`warningAsError = true`, zero `sorry`, standard axioms only).
3. **Exact `BigRational` stationary classifier, outward-rounded `Interval`/Rindler enclosures, and uncapped FIFO propagation:** [`src/exact.rs`](src/exact.rs) classifies stationary networks and verifies certificates in arbitrary-precision rationals; [`src/fifo.rs`](src/fifo.rs) and [`FIFO_COMPLEXITY.md`](FIFO_COMPLEXITY.md) prove the $n^{\Omega(\log n)}$ 1+1D profile lower bound and decide rational-Doppler horizons in polynomial time; [`src/spacetime.rs`](src/spacetime.rs) and [`src/worldline_net.rs`](src/worldline_net.rs) enclose inertial and Rindler worldlines with IEEE-754 `next_down`/`next_up` rounding and replace the 6-hop DFS cap with `scan_fifo`.
4. **Replaced invented $\Lambda = \sigma \mu$ with Jacobi/Chebyshev throat optics, Novikov/Deutsch solvers, spliced transits, and reactive griefing:** [`src/chronodynamics.rs`](src/chronodynamics.rs), [`src/griefing.rs`](src/griefing.rs), and [`src/game.rs`](src/game.rs) implement log-space radial thin-shell van Vleck amplitudes, Planck reliability cutoffs ($s = N\ell_P$), Novikov consistent histories, Deutsch maximum-entropy CPTP fixed states, target-frame Doppler beaming on radiation cascades, covariant `booked_transits` splicing, `VesselFate::DestroyedInEngagement`, and a reactive `AdversaryPolicy` acting strictly on `observe_at(q)`.
5. **Real 6D HYG v4.1 + Gaia DR3 moving-galaxy relays, all-cycle frame tolerances, 2D/4D slack polytopes, and [`GETCHELL_V2.md`](GETCHELL_V2.md):** [`data/hyg_kinematic_stars.tsv`](data/hyg_kinematic_stars.tsv), [`src/galaxy.rs`](src/galaxy.rs), and [`src/nexus_canon.rs`](src/nexus_canon.rs) compute real moving-star holonomies, 4-link independent and 9-link shared-forge velocity calibration bounds, Keplerian port drift, and closed-form/Gauss–Legendre 2D (`ly·yr`) and 4D (`ly³·yr`) deployment slack volumes across all 7,875 trunks.

---

## What Still Remains Unlinked, Approximate, or Unbuilt

### 1. `lean/` and `src/` Still Have Zero Executable FFI or Proof-Producing Bridge

- **Current state:** [`lean/`](lean/) proves the real-number theorems in Mathlib, and [`src/exact.rs`](src/exact.rs) checks stationary networks and certificates in Rust `BigRational`, while [`proofs/Chronology.lean`](proofs/Chronology.lean) still sits alongside `lean/` as the older `Init`-only discrete file.
- **Why that's incomplete:** `cargo test` never invokes a Lean-compiled binary or `@[export]` C ABI, and Rust's `ExactStationaryNetwork` / `ExactFifoNetwork` witnesses are not exported back into Lean for kernel-checked replay. A bug in Rust's indexing or graph construction could still diverge from `Nexus.StationaryNetwork`'s Lean definitions without failing `lake build`.

### 2. Fixed-Precision `f64` Outward Rounding on Smooth Grazing, and No Orbital ODE Segments in `WorldlineSegment`

- **Current state:** [`src/spacetime.rs`](src/spacetime.rs) implements outward-rounded `Interval` over `f64` (`next_down` / `next_up`) rather than pulling in `inari` (which links native C `GMP`/`MPFR` via `gmp-mpfr-sys` and cannot compile into the standalone `wasm32-unknown-unknown` browser referee).
- **Why that's a real limit:**
  1. **Unresolved grazing leaves:** At fixed 53-bit precision, a smooth 1+3D transverse flyby near an isolated null tangency ($F_C(\tau^*) = \tau^*$, $F'_C(\tau^*) = 1$, $F''_C(\tau^*) > 0$) or a sub-ULP positive clearance stays in `FifoHorizonScan::unresolved` rather than being decided to arbitrary precision.
  2. **Keplerian/Schwarzschild orbits live outside `WorldlineSegment`:** `WorldlineSegmentKind` supports `Inertial` and `Rindler` (constant proper acceleration), whereas circular stellar orbits (`galaxy::KeplerianPort`) and curved Schwarzschild lapse live in `src/galaxy.rs` rather than as validated Picard–Lie flowpipe segments inside `WorldlineNetwork::scan_fifo`.
  3. **`f64` shortest-path solver in `griefing.rs`:** `griefing::compute_entry_window` runs Floyd–Warshall in `f64` rather than routing through `exact::ExactStationaryNetwork`'s `BigRational` radical refiner.

### 3. Quasistatic Co-Resting Thin-Shell Optics in `chronodynamics.rs`

- **Current state:** [`src/chronodynamics.rs`](src/chronodynamics.rs) computes exact $2\times 2$ Jacobi monodromies and Chebyshev winding amplitudes for spherical thin-shell throats with normal-incidence ambient rays parked in a common rest frame.
- **Why that's a model assumption, not full GR:**
  1. **Moving/aberrated throats have unspecified optics:** When mouths on a critical cycle move relative to one another (`rest_cycle` returns `None`), `SpacetimeBattle` honestly returns `ChronologyOutcome::OpticalGeometryUnspecified` under `SemiclassicalVisser` rather than integrating full 4D null-screen optical tidal tensors, aberration, and parallel-transported matching tetrads along moving mouths.
  2. **Constitutive pinch rule:** Even when $\mathcal{D}_k(s)$ crosses $1$ outside $s = N\ell_P$, equating $\mathcal{D}_k = 1$ with instantaneous pinch-off is a constitutive material model rather than a coupled semiclassical Einstein–exotic-matter PDE evolution; and the $70\%$-mass isotropic-plus-Doppler yard blast shell remains an Orion's Arm scenario rule rather than a general-relativistic waveform from Shinkai & Hayward (`gr-qc/0205041`).

### 4. Browser Referee Runs In-Page (Solo vs. Policy), Not Behind a Network-Isolated Two-Player Host

- **Current state:** [`web/index.html`](web/index.html) runs the compiled `wasm32` Rust referee locally with zero JS physics duplication, and Vesper's AI (`AdversaryPolicy::choose`) receives only `battle.observe_at(q)`.
- **Why that's not yet multiplayer fog of war:** In a two-human match over a network, running `SpacetimeBattle` inside a client tab would still hold the full 4D worldline history inside Wasm linear memory. Enforcing light-cone epistemic blinding between two untrusted human clients requires hosting the referee in an isolated server/process (`minidregg` `grain-runtime`) that serializes only `observe_at(p)` over the wire.

### 5. Multi-Party Wormhole Exchange Auction and No-Present Commonwealth Remain Unbuilt

- **Current state:** We now have the exact mathematical and algorithmic primitives from `sources/12` and `sources/14`: Nicoll's entry-window admission checker with constructive cycle refusals (`griefing::compute_entry_window`, `nexus can --any`), moving-galaxy frame calibration budgets (`galaxy::all_cycle_calibration`), and per-trunk 4D spacetime slack volumes (`MovingTrunkWindow::seeded_spacetime_volume_ly3_yr`).
- **What is still unbuilt:** Neither a multi-syndicate **Wormhole Exchange** market (bidding for scarce foliation potential $\psi$ and 4D deployment slack across competing linelayer concessions) nor a **Commonwealth With No Galactic Present** ledger (treaties, charters, and double-entry credit settling strictly on $J^-_{\mathcal{N}}(p)$ receipt cones) has been built as a playable economic/institutional game on top of those primitives.
