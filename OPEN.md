# Open

The hard things that remain. A milestone counts only if it closes or narrows one of these.

1. **Tolerances around a tilted incumbent.** `robust_iff` and the matching oracle assume zero base offsets
   (a calendar constant on each relay), so the two directions of a leg cost the same. Around an incumbent whose
   trunks carry large offsets the reduced leg costs are `d(a, b) ∓ (ψ(b) − ψ(a))` and each trunk may still be
   used once in either direction: a negative-cycle problem on a graph with direction-dependent costs. Is
   deciding the safety of a tolerance box then co-NP-hard, or does the gradient structure of the asymmetry
   leave it polynomial? Either answer changes what an Exchange can promise to a network that was not built on
   one calendar.

2. **Moving mouths in the Exchange.** Theorem 1 of `EXCHANGE.md` is stationary. The real-star mesh uses the
   first-order loss (velocity error times chord) and discards a turn asymmetry of order `1e-4`. A statement
   and proof for uniformly moving relays, with the exact loss `δ·D / (1 − δ·v)`, is missing; so is any
   treatment of tolerance that drifts (orbiting ports, HORSESHIT §2).

3. **The Exchange at full scale.** The matching oracle is exact, but `fusion-blossom` on the dense port graph
   of 126 relays (15,750 ports, 984,375 edges) did not return within a session, and the cutting-plane
   proportional-fair allocation on unequal turns had not converged after 37 rounds at 30 relays. Needed: a
   dense minimum-weight perfect-matching code or a sparse pricing of the port graph, and a master problem that
   converges (bundle or analytic-centre cuts). The Edmonds dual (moats) is not extracted, so a safe allocation
   is certified by re-running the oracle, not by a certificate someone else can check quickly. Related: the
   shared-forge velocity threshold is only bracketed, [0.69085, 0.69604] km/s.

4. **Proposition 9 and the ledger.** The finality bound `w_u + w_v ≥ D(u, v) + D(v, u)` is proved on paper for
   two jurisdictions on a stationary network. Open: the n-party version (is the bound the slack of the tightest
   cycle through all of them?), the version on moving worldlines, a Lean proof, and an implementation: a
   statute book and double-entry ledger on the referee's `observe_at`, with equivocation as the adversary.

5. **Lean and Rust are still separate.** `lean/` proves the criteria; `src/` and `exchange/` compute with them.
   Nothing exported from Lean runs in the Rust, and no Rust witness (a potential, a violated trail, a matching)
   is replayed in the Lean kernel. The cheapest real link is a certificate checker: Rust emits rational
   potentials or a violated trail, Lean checks them against `no_closed_causal_iff` and `robust_iff`.

6. **Chronology protection on moving cycles.** The referee returns `OpticalGeometryUnspecified` when the mouths
   of a critical cycle are in relative motion. Kim–Thorne's and Hawking's cutoffs disagree by fifty orders of
   magnitude in `δg` on the ten-gate ring (`sources/48-kim-thorne-hawking.md`) and the repository's own pinch
   rule is frame dependent. Which throat fails first on a moving cycle, if any does, is not known here.

7. **The grazing case.** A smooth transverse flyby with `F_C(τ*) = τ*`, `F_C'(τ*) = 1` is left unresolved by
   fixed-precision intervals (`FifoHorizonScan::unresolved`), and orbital worldlines are not segments of the
   validated propagator.
