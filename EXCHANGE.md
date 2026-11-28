# The Wormhole Exchange and the Commonwealth with no shared present

Two institutions a loop-free wormhole network needs. The Exchange is worked out and implemented
([`exchange/`](exchange/), `lean/Nexus/Tolerance.lean`); the Commonwealth is stated, with the two propositions
that tie it to the Exchange proved here on paper. Every number below was printed by
`cargo run --release -p nexus-exchange -- report`; the full output is
[`reviews/exchange-report.txt`](reviews/exchange-report.txt).

## 0. Where the question comes from

The 2002 rec.arts.sf.science thread "YARSQ: laying wormhole communication nets" (read in full, eight messages in
the Internet Archive mbox of the group) contains three claims this document answers.

- Wim Lewis (12 Oct 2002): launching both mouths from the midpoint leaves "no time debt in Earth's frame", and a
  planner would have to price "limitations in future network topology due to uneven aging of endpoints". He also
  asks whether "illegal wormholes" could be used to knock out links.
- James Nicoll (12 Oct 2002): "if one badly placed wormhole can take down a large part of the net it gives the
  Galactic Phone Company grounds to claim a natural monopoly", and the troublesome link "doesn't have to be
  anywhere near the network".
- Nicoll, same message: if the offending link is the one that fries, "if you're gung ho about building new links
  you can force the Imperial Frame on people who are quite far away."

Section 2 says exactly what "limitations in future topology" are (a polytope), Section 3 prices them without a
monopoly, and Section 5 says what "forcing the Imperial Frame" is (Proposition 8: every link pins every
admissible present).

## 1. Model

Mouths are paired into trunks. All mouths are at rest in one frame; `d(a, b)` is the light time between mouths
`a` and `b`. A *calendar* is a potential `ψ` on mouths with `|ψ(a) − ψ(b)| < d(a, b)`; a trunk from `a` to `b`
is *aligned* when its clock offset is `ψ(b) − ψ(a)`. Subtracting the calendar, an aligned network has offset
zero on every trunk, and by the foliation theorem (`Nexus.StationaryNetwork.no_closed_causal_iff`) it has no
closed causal itinerary.

No forge hits its calendar offset exactly. Trunk `e` *misses* by `δ_e`: traversed one way it adds `δ_e`, the
other way `−δ_e`. A **tolerance** is a vector `ε ≥ 0`, one entry per trunk. The box `B(ε) = {δ : |δ_e| ≤ ε_e}`
is **safe** when for every `δ` in it every reduced closed itinerary returns strictly after it left.

The tolerance is the good the Exchange allocates. It is what a forge buys when it buys the right to be sloppy,
and it is exactly what an adversary may use: inside its own box an owner can choose its miss with any sign and
any size at any time, and the network stays safe. Griefing by misalignment is therefore not possible inside a
safe allocation; what remains for a griefer is to outbid (Proposition 5).

Assumption used from Section 2 on: the calendar is constant on each relay, so the reduced turn times inside a
relay are the same in both directions. On the real-star mesh the two directions of a turn differ by at most
6.7e-4 relative (stellar motion); the implementation takes the smaller, which is sound and loses that
much. The tilted case is open (Section 6).

## 2. What can be allocated

**Theorem 1 (trail form; machine-checked).** `B(ε)` is safe iff every reduced cycle that uses each trunk at
most once (in either direction) has

    sum of ε over its trunks  <  sum of d over its exterior legs.

Lean: `Nexus.StationaryNetwork.robust_iff` in `lean/Nexus/Tolerance.lean`, over any metric space, with both
directions and strict inequalities as stated. Forward: put the worst miss on the trunks of the cycle. Converse:
a cycle that uses a trunk in both directions gets nothing from it (the two misses cancel) and splits at that
trunk into two shorter cycles whose sums add to at most the original by the triangle inequality. The cheaper
criterion that counts a trunk twice when it is used in both directions is strictly stronger and rejects safe
boxes (`Verify.tolerance_mutation`, three trunks on a line).

**Theorem 2 (matching form).** Let `w(a, b) = d(a, b)` for two mouths of different trunks and
`w(a, a') = min(ε_e, d(a, a'))` for the two mouths of trunk `e`. Then `B(ε)` is safe in the closed sense
(`≤` in Theorem 1) iff pairing every mouth with its own mate is a minimum-weight perfect matching of the mouths
under `w`.

*Proof.* If some cycle of Theorem 1 has tolerance sum above its leg sum, exchange along it: unpair its trunks
and pair the mouths across its legs. Its mouths are distinct, so this is a perfect matching, and it is cheaper.
Conversely the symmetric difference of the mate pairing with a cheaper perfect matching is a disjoint union of
alternating cycles, one of which must be cheaper on its non-mate edges; that cycle violates Theorem 1 (a trunk
with `ε_e > d(a, a')` is the one-trunk cycle). ∎

This is the alternating-cycle optimality criterion for matchings, applied to mouths. Its use is that it turns
"safe against every miss on every cycle of every length" into one polynomial computation with a certificate:

- *Oracle.* One minimum-weight perfect matching decides safety and, when unsafe, returns violated trails. On a
  routed mesh the legs are the turns inside relays and the computation is a minimum-weight T-join on the port
  graph (15,750 ports and 984,375 edges for 126 relays). `exchange::Oracle` does this with `fusion-blossom`;
  the test `matching_oracle_agrees_with_exhaustive_trails` checks it against exhaustive enumeration of closed
  trails on 60 random meshes, and `long_trails_need_the_oracle` is a seven-trunk violation that no triangle or
  quadrilateral shows.
- *Certificate (moats).* By Edmonds' theorem the pairing is optimal iff there are numbers `y_a` on mouths and
  `Y_S ≥ 0` on odd sets `S` that exactly one trunk leaves, with `y_a + y_b + Σ_{S separating a, b} Y_S ≤ w(a, b)`
  for all pairs and equality on trunks. With no `Y` this is the rule of exclusion spheres: give each mouth a
  clearance radius `y_a` with `y_a + y_b ≤ d(a, b)`; then trunk `e = {a, a'}` may be granted `ε_e = y_a + y_{a'}`.
  The sphere rule is sound and is what the canon's 1,382 AU spacing amounts to; it is not complete, and the
  odd-set terms are exactly what it misses. (We use the oracle, not the dual; extracting `Y` from the solver is
  not implemented.)

**The polytope.** `P = {ε ≥ 0 : ε(C) ≤ d(C) for every closed trail C}` is convex and down-closed. It is the set
of trunk weights for which the mate pairing is optimal (a normal cone of the perfect-matching polytope).
Wim Lewis's "limitations in future topology" are the faces of `P`.

**Corollary 3 (entry window with tolerances).** A new trunk between fresh mouths `u`, `v` with tolerance `ε₀`
can be added to a safe box iff `ε₀ < ` the least `d(C) − ε(C)` over alternating paths `C` from `v` to `u`
through the existing trunks. With `ε = 0` on a general stationary network this is Nicoll's entry window
`−D(v, u) < z < D(u, v)` (`griefing::compute_entry_window`; in Lean, `addLink_admissible_iff`). An aligned
newcomer with zero tolerance takes nothing from anyone: slack is consumed by sloppiness, not by links.

## 3. The allocation problem and its prices

Each trunk owner `e` has a value `V_e(ε_e)` for tolerance, concave and increasing (a looser tolerance is a
cheaper forge, a wider launch window, a slower seed). The allocation problem is

    maximize  Σ_e V_e(ε_e)   over ε in P.

It is a concave program over a polytope with an exact polynomial separation oracle, hence solvable; `allocate`
does it by cutting planes (clarabel for the master problem, a scan of triangles and quadrilaterals and then the
matching oracle for separation, a final certificate from the oracle on the returned point).

Its dual puts a price `λ_C ≥ 0` on every closed trail, zero unless the trail is tight. The stationarity
condition is `V_e'(ε_e) = Σ_{C ∋ e} λ_C`: the marginal value of a trunk's tolerance equals the sum of the prices
of the trails through it. That is "a price for the slack each link consumes from every cycle through it", and
although there are exponentially many trails only the tight ones carry a price. At these prices each owner,
taking prices as given, demands its efficient tolerance (the prices are a competitive equilibrium), and the
Exchange's revenue is the slack rent `Σ_C λ_C d(C)`.

**Proposition 4 (uniform turns).** If every turn takes the same time `ℓ`, the proportional-fair allocation
(`V_e = ln ε_e`, the Nash bargaining solution) is `ε_e = ℓ` for every trunk. *Proof:* the constraints
`ε(C) ≤ |C| ℓ` and the objective are invariant under every permutation of relays, the maximizer is unique by
strict concavity, so it is constant on trunks, and the triangles make the constant `ℓ`. ∎

So with ideal routers every trunk gets one turn of clock tolerance, and its *velocity* tolerance is `ℓ / L_e`:
inversely proportional to its length. A single velocity standard for all trunks is set by the longest loops and
wastes almost all of the slack of the short ones (numbers in Section 4).

## 4. Mechanisms: what can and cannot be done

The facts in this section are textbook mechanism design applied to `P`. What is specific to wormholes is `P`
itself and the examples.

**Proposition 5 (what VCG does).** Because `P` is down-closed and contains 0, the Clarke-pivot VCG mechanism on
reported `V_e` is efficient, truthful in dominant strategies, individually rational, and every payment lies
between 0 and the payer's reported value. An owner who has no use for tolerance and bids only to deny it to
others pays exactly the welfare it removes from them: under VCG a griefer destroys at most what it pays for.
(Under first-come admission, which is Nicoll's "the offending link fries" taken as a property rule, the first
forge can claim the whole of `P` along its trails for nothing; the ratio of welfare lost to price paid is
unbounded.)

*Proof.* Standard. Non-negativity: removing an owner leaves the others' allocation feasible because setting one
coordinate to 0 stays in `P`. The griefer's payment is the Clarke pivot. ∎
Tests: `vcg_charges_externalities_and_leaves_the_core`, `truthful_reports_dominate_on_a_grid_of_misreports`.

**What it cannot do.**

1. *No other efficient truthful prices.* The valuation domain is convex, so by Holmström's theorem every
   efficient dominant-strategy mechanism is a Groves mechanism. In particular charging the equilibrium trail
   prices of Section 3 is not truthful: an owner's report moves its own price.
2. *VCG leaves the core, and splitting a bid pays.* On four relays with unit turns let X = {0,1}, Y = {1,2},
   Z = {0,3} have values 1, 0.6, 0.6 per unit and the other trunks none. The efficient tolerances are (2, 1, 1),
   welfare 3.2; VCG charges (1.2, 0.4, 0.4), revenue 2.0; the seller and X together could have had 3.0 and are
   left with 2.8. One owner bidding as Y and Z separately pays 0.8; bidding as one it pays 1.0. X is a
   long-haul trunk that threads two triangles and Y, Z are locals on one each: the same shape appears on real
   stars: on the five nearest Terragen relays with shell ports and random values, VCG revenue is 16.1% of welfare and the seller with four of the ten trunks gains 16.4% of welfare by leaving.
3. *No budget-balanced resale.* Once tolerance is owned, moving it between two owners who share one tight
   trail is bilateral trade of a divisible good with private linear values. By Myerson–Satterthwaite no
   mechanism is efficient, incentive compatible, individually rational and budget balanced there. A forge that
   was sloppy first cannot later be bought out efficiently without a subsidy.
4. *No local admission rule.* Whether a tolerance fits depends on trails of every length; the binding ones on
   the real mesh are not triangles (Section 5). A rule that inspects only a trunk's own relays is either
   unsafe or wasteful.

Nicoll's argument for a monopoly is that one bad link takes down much of the net. The answer here is that the
externality is a polytope with a polynomial oracle, so it can be priced; what cannot be had is pricing that is
at once efficient, truthful and split-proof (2) or efficient resale without subsidy (3). Those are the standard
reasons for a single auctioneer, not for a single builder.

## 5. The real-star mesh

The 30 nearest of the 126 HYG/Gaia Terragen relays (435 trunks, out to 585.56 ly), first-order clock loss `ε_e = (velocity error) × (chord)`, routers
as in `galaxy::all_cycle_calibration`.

**The full 126-relay mesh was not completed.** The matching oracle on its 15,750-port graph did not return within
the session (OPEN 3), so every number here is for the 30-relay prefix, and the proportional-fair allocation on
unequal (shell) turns did not converge even there: after 37 rounds the upper bound on `Σ ln ε` was still falling
by about 0.006 per round. What did complete:

| Quantity (30 relays) | Constant 1,382 AU/c turn | 0.09 ly port shells |
|---|---:|---:|
| Uniform velocity standard, exact over all closed trails | 6.245687 km/s | 17.072240 km/s |
| Same from `galaxy::all_cycle_calibration` (walk relaxation) | 6.245687 km/s | 17.072688 km/s |
| Tight trail | 4 trunks | 4 trunks |
| Oracle on exact relativistic loss, 0.05% below / above | safe / 1 violated trail | safe / 1 violated trail |

The two computations of the uniform standard share only the turn table: one is Bellman–Ford on arrival states
over walks, the other a minimum-weight T-join over trails. They agree to nine digits with constant turns; on
shells they differ by 2.6e-5 relative, inside the 6.7e-4 turn asymmetry that symmetrizing discards.

With constant turns the proportional-fair allocation is one turn of clock tolerance per trunk (Proposition 4).
As velocity tolerances that is 6.05 km/s at worst, 15.2 km/s at the median and 1,245 km/s for the shortest
trunk, a geometric mean 3.05 times the uniform standard: one standard for everyone is priced by the longest
loops.

Calendar fits (constant turns). Forges that zero offsets in their own frame leave offsets that are not a
gradient; the table is the total re-timing, in years, needed to make the mesh safe.

| Calendar | Source-star frames | Pair-mean frames |
|---|---:|---:|
| Heliocentric, no tolerance | 10.653 (435 of 435 trunks) | 7.575 (435) |
| Best single rest frame, no tolerance | 8.803 (432) | 5.735 (432) |
| Best calendar, one potential per relay, no tolerance | 8.607 (417) | 4.538 (414) |
| Best calendar with tolerance drawn from the safe polytope | 3.130 (135) | 0.623 (52) |

Choosing the calendar well saves a fifth to two fifths; trading tolerance saves most of the rest, and under
pair-mean forging 383 of 435 trunks need no re-timing at all. This is the Exchange's product on real stars.
The two right-hand calendar rows are cutting-plane results with a relative tolerance of 1e-7.

## 6. The Commonwealth with no shared present

**Setting.** A chronology-safe stationary network `N`. An *admissible present* is a function `T(t, x) = t − Ψ(x)`
with `Lip Ψ < 1` that every throat preserves; its level sets are spacelike and no signal goes from a later level
to an earlier one. `N` has at least one iff it is safe (`no_closed_causal_iff_foliation`), and in general many.
Write `D(u, v)` for the least signed travel time from site `u` to site `v` through space and throats.

**Proposition 7 (the width of the present; the Exchange and the Commonwealth trade in the same thing).** For
two sites `u`, `v`, the values `Ψ(v) − Ψ(u)` over all admissible presents fill exactly the open interval
`(−D(v, u), D(u, v))`, and this is exactly the set of offsets with which a new link from `u` to `v` may be
admitted. Lean: `addLink_admissible_iff` (the set of admissible offsets equals the set of values `Ψ(v) − Ψ(u)`);
the interval form is the entry window. Consequently an event at `v` is later than an event at `u` in every
admissible present iff a signal can go from the first to the second; all other pairs are ordered one way by
some presents and the other way by others. The length `D(u, v) + D(v, u)` of that interval is the slack of the
best cycle through `u` and `v`: what a link consumes, and what a tolerance on such a link is carved out of.

**Proposition 8 (a link is a statute of simultaneity).** Every admissible present of the enlarged network has
`Ψ(v) − Ψ(u) = z` exactly (`link_pins`). Building a link between two worlds removes all freedom in which of
their moments are simultaneous. This is Nicoll's "force the Imperial Frame on people who are quite far away",
and it is why the calendar of Section 1 is a political object: the first links choose it for everyone on their
cycles.

**The institutions.** An *act* is an event on some worldline with content (a statute, an election, a repeal, a
debit, a credit). A rule assigns validity to acts.

- *Receipt rules.* A rule is a receipt rule if the validity of an act is a function of the acts in its network
  causal past. Every receipt rule is presentless (no verdict depends on a choice of `T`), final (the verdict is
  known at the act and never revised) and convergent (two observers who have both received an act agree on it).
  Conversely a rule phrased with a present ("valid unless repealed earlier") is well defined across all
  admissible presents only if it never uses the order of a pair that Proposition 7 leaves open. The colony that
  lawfully elects a council under a charter another planet has "already" repealed is the normal case of a
  receipt rule, not a paradox: repeal takes effect on receipt.
- *Credit.* An account lives on a worldline, which orders its own debits; a transfer is a debit event and a
  credit event with the first in the causal past of the second. For every admissible present and every level,
  balances plus transfers in transit at that level sum to the amount issued: which transfers are in transit
  depends on the present, the total does not. No account is overdrawn and no agreement on a present is needed.

**Proposition 9 (exclusion costs the width of the present).** Suppose jurisdictions at `u` and `v` can each issue
an act that conflicts with the other's (two grants of one right, two draws on one joint credit limit), and a
rule is presentless, declares an unopposed act valid, never declares two conflicting acts both valid, and fixes
the verdict on an act at `u` (at `v`) within delay `w_u` (`w_v`) of it using only what has been received. Then

    w_u + w_v  ≥  D(u, v) + D(v, u),

and the bound is attained by giving one side precedence. *Proof.* Let `a` be issued at `u` at time `t` and `b`
at `v` at time `s`. If `s + D(v, u) > t + w_u` and `t + D(u, v) > s + w_v`, neither verdict can depend on the
other act, each is the verdict of an unopposed act, and both are valid. Such an `s` exists iff
`w_u + w_v < D(u, v) + D(v, u)`. For tightness let acts at `u` always be valid at once and let `u` refrain after
receiving `b`; `v` waits `D(v, u) + D(u, v)`. ∎

So along any cycle: tolerances sold ≤ slack = width of the present ≤ total finality delay of rivals on it. A
link that narrows the present speeds up exclusive law and credit and leaves less tolerance to sell; a griefer
who pushes a cycle toward criticality is also, legally, forcing a shared present on it. The adversary of the
Commonwealth is equivocation (one worldline telling two audiences different things), detected after one round
trip by the same bound.

Not built: a ledger and statute book running on the referee's `observe_at`, and Proposition 9 in Lean.

## 7. Open

See [`OPEN.md`](OPEN.md). The two that belong here: the tilted case (tolerances around an incumbent whose
trunks carry large offsets, where the two directions of a leg differ and the matching reduction fails; is the
safety of a box then co-NP-hard?), and moving mouths (Theorem 1 is stationary; on the real mesh the stars move
`1e-4 c` and the loss is handled to first order).
