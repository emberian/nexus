# Wave 3 recheck of the moving-galaxy numbers

The second galaxy pass (commit `04ca49a`) was committed by its supervisor after the worker stopped on a
usage limit. This note records a re-run of that code and a recomputation that shares no code with `src/`.

- Re-run: `cargo test --release --lib galaxy` (20 passed), `nexus galaxy`, `nexus summary`.
- Independent: [`scripts/galaxy_recheck.py`](../scripts/galaxy_recheck.py) (numpy/scipy, written from the
  definitions in `GETCHELL_V2.md`), output in [`galaxy-recheck-output.txt`](galaxy-recheck-output.txt).
- Provenance: [`scripts/galaxy_provenance.py`](../scripts/galaxy_provenance.py), output in
  [`galaxy-provenance-output.txt`](galaxy-provenance-output.txt).
- Shared-forge search: [`scripts/galaxy_shared_forge_bnb.py`](../scripts/galaxy_shared_forge_bnb.py),
  partial output in [`galaxy-shared-forge-bnb-output.txt`](galaxy-shared-forge-bnb-output.txt) (stopped unfinished).

## Numbers

| Quantity | Wave 2 | Rust re-run | Independent | Method of the independent value |
|---|---:|---:|---:|---|
| First failing prefix, source-star frames, 1,382 AU/c router | 13 relays, 194.60 ly, 4 links | same | 13, 194.60 ly, 4 links, −0.001023 yr | scipy Bellman–Ford per prefix; brute-force shortest violating cycle |
| Violating triangles, same model | 268,465 of 325,500 | same | 268,465 | direct enumeration |
| First failing prefix, pair-mean frames | 15 relays, 231.48 ly | same | 15, 231.48 ly, 4 links | as above |
| First failing prefix on 0.09 ly port shells | 21 (pair-mean 26) | same | 21 (26) | Bellman–Ford on arrival states with physical port turns |
| Violating triangles on shells | 129,416 (81,176) | same | 129,416 (81,176) | direct enumeration |
| Independent per-trunk tolerance, router | 0.60144487 km/s | same | 0.60144487 km/s | brute-force 4-link circuits, then potentials on all 15,750 arrival states just below it |
| Independent per-trunk tolerance, shells | 0.78862905 km/s | same | 0.78862905 km/s | same |
| Shared-forge triangle limit | 0.86949 / 1.19749 km/s | same | 0.869493 / 1.197489 km/s | direct enumeration |
| Shared-forge all-length lower bound, router | 0.69084966 km/s | same | 0.69084966 km/s | turn-pairing relaxation, separate implementation |
| Shared-forge failing circuit, router | 9 links, 0.69997340 km/s | **11 links, 0.69604014 km/s** | 0.69604014 km/s on the same 11 links | exact replay; first found by the branch and bound |
| Shared-forge bound and circuit, shells | 0.99650252 / 0.99650252 km/s | same | 0.99650252 / 0.99650252 km/s | relaxation and exact replay |
| Peak cruise speed, 0.90c seeds from Vega, T = 8,332 yr | 0.68881968c on HIP 89596–40233 | same | 0.68881968c, same link, same forge site | Nelder–Mead then Powell on the forge position in 3D |
| Links with no feasible forge on their chord | 67 | 67 | 67 | scan of 20,001 chord fractions |
| Longest docking chord | 11,302.14 ly | same | 11,302.140 ly | — |
| Seeded forge-position × launch-time volume, longest chord | 4.798×10¹⁰ ly³·yr | same | (4.818 ± 0.013)×10¹⁰ | Monte Carlo, 4×10⁷ points |
| Same, largest (shortest chord, Sirius–Procyon) | 3.3769×10¹⁴ | same | (3.3787 ± 0.0032)×10¹⁴ | Monte Carlo |
| Closest ports on a shell | 1,573.41 AU | same | 1,573.41 AU | direct |

One number was wrong as a claim. The nine-link circuit at 0.700 km/s was the end point of a local search
(insert, delete, replace or reverse one relay), reported as where shared-forge errors "fail". Two relays
inserted together give an eleven-link circuit that fails at 0.69604 km/s. `improve_forge_cycle` now tries
pair insertions and finds it. The test had pinned the nine-link value and its length; it now requires a
replayed failure within 1% of the certified bound and pins nothing about which circuit the search returns.
The true shared-forge threshold for the fixed-latency router lies in [0.69085, 0.69604] km/s. The
first-order optimum is attained on a relay-simple circuit (argument in `GETCHELL_V2.md`); a branch and bound
built on that reduction did not finish.

Everything else reproduced to the printed digits.

## What the sentences mean

- **"Tolerance"** is a worst case over adversarial frame errors of bounded norm, about the heliocentric
  frame at epoch zero, for a network whose relay-internal transfer always takes 1,382 AU/c (or for the
  golden-spiral shell layout). The independent-trunk value is exact: a certificate for every reduced closed
  walk and a failing circuit meet to ten digits. It is essentially (hop time)/(mean chord of the widest
  four-star ring), so it belongs to this 126-star sample and its 11,300 ly span.
- **The safe endpoints are now checked as certificates.** `potential_certifies` verifies the potential on
  each of the 1.9 million turns, independently of the search that produced it, and the test requires the
  same check to refuse the witness speed.
- **"All 7,875 trunks complete at T = 8,332 yr below 0.74c".** T is an input, not a result: every mouth is
  delivered to one commissioning slice at year 8,332, the last year of the era, and no trunk is open before
  it. The result is the speed that requires, 0.6888c at worst. The construction assumes 7,875 seeds in
  flight at once, no forge build time, instantaneous velocity changes and throats that stay closed in
  transit. Stars are moved along their catalogue velocities for the 8,332 years; the limiting pair's forge
  launches in year 73.5.
- **After docking** the mesh is safe by the repo's own criterion: proper age since docking is preserved by
  every throat and increases on every exterior hop, by at least 0.02485 yr, which is the light time across
  the closest pair of ports (1,573 AU) divided by the receiver's Doppler factor. Each trunk may carry a
  reciprocal offset anywhere in (−h, h) with h that per-relay gain. This box is sufficient, not the full
  feasible set of offsets.
- **The "slack volumes"** measure where and when a forge may launch (forge position × launch time), one
  trunk at a time. They are not chronology margins, and in this model no trunk's volume depends on any
  other trunk.

## Catalogue

All 277 rows marked as HYG copies equal `hygdata_v41.csv` (SHA-256 as stated in the catalogue header)
component for component. Vega, HIP 28500, 89596, 40233 and ten random rows were rebuilt from catalogue
observables: HYG rows agree to rounding of the published coordinates; the Gaia rows reproduce from a live
DR3 query to 10⁻¹¹ pc and 10⁻⁸ km/s, with the Hipparcos association confirmed by Gaia's own cross-match.
So "HYG v4.1 + Gaia DR3" is accurate: 78 six-vectors are HYG's and 48 are Gaia's.

The 126 are a geometric sample (six bright nearby stars, 72 angularly spread HYG stars to 970 pc, 48 outer
Hipparcos stars with good Gaia parallaxes to 1,800 pc), not Orion's Arm relay sites, which the setting
places around Vega. For the outer 48 the Gaia distance is between 1.07 and 15.5 times the HYG distance.
Velocities are heliocentric with no correction for solar motion; the fastest star moves at 388.6 km/s and
the median at 31.9 km/s.

## Not checked

The bound that direct light paths between different stars cannot shorten the first failing shell circuits;
the Keplerian-port drift example; the 199-star nearby cohort; the triangle-level secular table beyond
seeing the test print it; uncertainty propagation from catalogue errors (none exists in the code).
