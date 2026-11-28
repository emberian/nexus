# HORSESHIT.md: what was wrong, what was fixed, what is still approximate

Wave 1 wrote this file about five foundations (a JavaScript twin of the physics, integer Lean stubs, `f64` point
sampling, an invented collapse index, a capped search on synthetic coordinates). Wave 2 replaced them. Wave 3
audited wave 2's claims against the files. This is the record of that audit; the open problems are in
[`OPEN.md`](OPEN.md).

## Found and fixed in wave 3

1. **README item 1 claimed more than Lean proved.** The stationary criterion was a statement about sums over
   lists (`weight`), never connected to itineraries, and the reduction of a moving-mouth witness to a simple
   cycle had no Lean behind it at all. Now proved: `StationaryNetwork.no_closed_causal_iff` and
   `no_closed_causal_iff_foliation` (over the actual `MovingNetwork.Route` type, via `Bridge.lean`), and
   `MovingNetwork.violation_iff_simple` (`SimpleCycle.lean`). `CHRONOLOGY.md` cited `proofs/Chronology.lean` as
   machine-checking Theorem 2; that file only covers an abstract precedence relation, and the pointer is
   corrected.
2. **What the Lean theorems are, with the names stripped.** Each file now says so at the top. The stationary
   duality is the potential theorem for difference constraints with a ratio parameter (textbook; the
   reduced-cycle bridge to itineraries is the part that is not). `Galaxy.lean` is identities and Cauchy–Schwarz
   on `⟨u, Δx⟩`, exact for event displacement and first order through its use of catalogue displacement.
   `Griefing.lean` is linear arithmetic on one inequality; README item 5's formula
   `m* = min{d − Δ, s + 2η} − b` is computed in `src/griefing.rs` and is not proved in Lean.
3. **Hand-rolled interval arithmetic.** `spacetime::Interval` now delegates to `maryada` (IEEE 1788.1, tightest
   `+ − × ÷ sqrt`, pure Rust, one engine for native and wasm). `inari` does not build for wasm and `inari_wasm`
   rounds to nearest, which is unsound. A test checks 4,000 cases against exact rationals and goes red under
   two planted mutations. Caveat for the owner: `maryada` 0.3.0 was published two days before this audit by a
   single author; its rounding core was read, the rest was not.
4. **Kim–Thorne 1991 and Hawking 1992 were cited unread.** Both are now read in full
   ([`sources/48-kim-thorne-hawking.md`](sources/48-kim-thorne-hawking.md)). The "Planck reliability horizon"
   `s = N ℓ_P` is Visser's invariant cutoff, which is Hawking's kind, not Kim–Thorne's mouth-frame cutoff. The
   disruption index `𝒟_k` and its pinch rule are in neither paper and are frame dependent: `1.23e-58` for the
   invariant scalar and `1.7e44` for mouth-frame energy density on the same ring. The README no longer says
   that back-reaction "never pinches any throat".
5. **The second galaxy pass.** Re-run and recomputed in a separate Python program from the catalogue
   ([`reviews/galaxy-wave3-recheck.md`](reviews/galaxy-wave3-recheck.md)). The 13-relay loop, the triangle
   counts, the 0.601 km/s independent tolerance (exact: certificate and failing circuit meet to ten digits),
   the 0.6888c peak cruise, the 67 off-chord links and the catalogue provenance all reproduce. One claim was
   wrong: the "9-link circuit at 0.700 km/s" was the end of a local search; an 11-link circuit fails at
   0.69604 km/s, and the true shared-forge threshold lies in [0.69085, 0.69604] km/s (the branch and bound
   meant to close it was stopped unfinished). `T = 8,332 yr` is an input, not a result. The "slack volumes" are
   forge position × launch time per trunk, not chronology margins, and no trunk's volume depends on another;
   the Exchange is therefore built on tolerances, not on them. The lane that did this recheck stopped on a
   usage limit; its last changes were committed by the supervisor after the filtered galaxy tests (20) passed
   on the merged tree.
6. **The dregg paragraph** described a turn order and used nothing from that project. It is cut.
7. **The Exchange and the Commonwealth were listed as unbuilt.** The Exchange is built
   ([`EXCHANGE.md`](EXCHANGE.md), [`exchange/`](exchange/)); the Commonwealth is stated with its two linking
   propositions proved and nothing implemented.

## Still unlinked, approximate or unbuilt

- **Lean and Rust are separate programs.** Nothing exported from Lean runs in the Rust and no Rust witness is
  replayed in Lean (OPEN 5). `proofs/Chronology.lean` is the superseded `Init`-only prototype.
- **Fixed-precision intervals.** Grazing null tangencies stay in `FifoHorizonScan::unresolved`; Keplerian and
  Schwarzschild worldlines are not segments of the validated propagator; `griefing::compute_entry_window` runs
  Floyd–Warshall in `f64` (an exact version needs radicals and was not a clean change).
- **Throat optics.** Co-resting thin-shell throats at normal incidence only; moving critical cycles return
  `OpticalGeometryUnspecified`; `𝒟_k = 1` as pinch-off is a constitutive rule of this repository (OPEN 6).
- **The browser referee** runs in one page against a policy. Fog of war between two people needs the referee
  on a host that sends each side only `observe_at`.
- **The Exchange** is exact on stationary, calendar-aligned meshes; on real stars it uses first-order loss and
  symmetrized turns, and the full 126-relay mesh was not computed and the fair allocation on unequal turns did not converge even at 30 relays (OPEN 1–3).
- **The Commonwealth** has no code (OPEN 4).
