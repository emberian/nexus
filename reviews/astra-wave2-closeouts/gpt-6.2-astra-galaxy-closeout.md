All **7,875 trunks can dock on the 126 moving stars by year 8,332**. The most demanding link requires **0.688820c**, leaving **0.051180c** below the cap. With uncoordinated forging and physically separated mouths, the first closed timelike curve appears at **21 relays** under source-star synchronization and **26 relays** under pair-mean synchronization. Both first failures use four trunks.

The standalone second edition, catalogue, and implementation are committed and pushed to `astra/galaxy` at `7c6e60d`. The worktree is clean. **17 targeted tests passed** on the designated build host. [Getchell second edition](https://github.com/emberian/nexus/blob/7c6e60d/GETCHELL_V2.md) · [Moving-galaxy engine](https://github.com/emberian/nexus/blob/7c6e60d/src/galaxy.rs) · [Deployment scheduler](https://github.com/emberian/nexus/blob/7c6e60d/src/nexus_canon.rs)

### Synchronization and the first closed curve

For a forge moving at \(\mathbf w\), a source entry at catalogue time \(t\) pairs with a destination event displaced by

\[
\Delta t=\frac{\mathbf w\cdot[\mathbf x_j(t)-\mathbf x_i(t)]}
                    {1-\mathbf w\cdot\mathbf u_j}.
\]

This is the all-orders Lorentz result. The denominator accounts for destination motion during the jump. The same event pairing follows from equal-duration, equal-speed midpoint dispatch when the forge is equidistant from the two **intercept events** in its rest frame.

The proposed half-holonomy identity needed a correction. To first order, \(H_{\rm pair}=(H_{\rm tail}+H_{\rm head})/2\). Rigid rotation gives \(H_{\rm pair}=H_{\rm tail}=2\boldsymbol\Omega\cdot\mathbf A\). Radial expansion gives \(H_{\rm pair}=0\) even when \(H_{\rm tail}\ne0\). On the 126 stars, the largest absolute triangle holonomies were **12.36724 yr** for source-star forging and **5.98388 yr** for pair-mean forging.

The table gives the first failing prefix in heliocentric distance order and the number of violating triangles in the full cohort. Each physical link has one forge and a reciprocal reverse traversal.

| Cohort and local transfer | Source-star first failure | Source-star triangles | Pair-mean first failure | Pair-mean triangles |
|---|---:|---:|---:|---:|
| 199 nearby stars, 1,382 AU light time | 155 at 46.24 ly | 52,666 | 166 at 88.41 ly | 11,003 |
| 199 nearby stars, 0.09 yr | 176 at 170.67 ly | 782 | 195 at 298.95 ly | 6 |
| 126 Terragen stars, 1,382 AU light time | 13 at 194.60 ly | 268,465 | 15 at 231.48 ly | 243,658 |
| 126 Terragen stars, 0.09 yr | 26 at 550.94 ly | 159,068 | 37 at 893.58 ly | 109,887 |
| 126 Terragen stars, actual ports on 0.09 ly shells | **21 at 360.79 ly** | **129,416** | **26 at 550.94 ly** | **81,176** |

The fixed-time rows model a router with the stated proper transfer time. The shell calculation uses the light cone between each pair of ports. Its closest ports are **1,573.41 AU** apart. The first physical circuits return **0.021694 yr** and **0.012304 yr** before departure. The first violating triangles appear later, at 23 and 36 relays. Allowing direct interstellar light paths preserves the first-failure results throughout the 8,332-year experiment.

### Calibration and secular drift

For one bounded velocity error shared by every link owned by a forge, the critical error for all **325,500 Terragen triangles** depends on the local transfer geometry. Operation strictly below the threshold retains positive margin.

| Transfer model | Critical error in units of \(c\) | km/s |
|---|---:|---:|
| 1,382 AU light time | \(2.90031528\times10^{-6}\) | **0.869493** |
| 0.09 yr fixed transfer | \(1.19448014\times10^{-5}\) | **3.580961** |
| Physical 125-port shells | \(3.99439432\times10^{-6}\) | **1.197489** |

The nearby cohort’s two fixed-transfer limits are **16.1182** and **66.3819 km/s**. These are triangle thresholds. The deployed network also has a separate certificate covering circuits of every length.

For an existing passive mesh, each host’s common proper-clock rate cancels around a closed route. Individual throat jumps still drift in catalogue time. The fresh-mesh columns below show what happens if the forges independently commission *new* links at each epoch, with 1,382 AU transfers. All margins are proper years.

| Epoch, yr | Largest host clock lag, yr | Largest passive jump drift, yr | Fresh source-star margin | Fresh pair-mean margin | Nexus margin |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | −12.3016822 | −5.9183233051 | +0.0655587 |
| 100 | 0.00008401 | 0.00008399 | −12.3016450 | −5.9183233051 | +0.0655587 |
| 1,000 | 0.00084005 | 0.00083986 | −12.3013109 | −5.9183233052 | +0.0655587 |
| 8,332 | 0.00699930 | 0.00699774 | −12.2985890 | −5.9183233062 | +0.0655587 |

The existing passive meshes retain their epoch-zero cycle margins. On the aligned physical shells, the worst triangle returns **0.078803 yr after departure**. Differential motion *within* a relay survives the host-rate cancellation. On the Vega–Alpha Centauri A–HIP 40233 example, one orbiting port at 1, 10, or 30 km/s gives final margins of **0.06555336**, **0.06554855**, and **0.06551146 yr**. The catalogue calculation uses inertial stellar trajectories. The orbital example uses a prescribed circular trajectory and flat-spacetime proper clocks.

### Deployment windows

The longest docking chord, HIP 28500–HIP 89596, spans **11,302.140 ly**, within the **12,331.36 ly** bilateral reach. Its launch window extends to year **695.419**. A seeded forge on that chord can sit between fractions **0.487760 and 0.512276** of the distance from HIP 28500.

| Quantity across all 7,875 links | Minimum | Maximum |
|---|---:|---:|
| Required cruise speed, prepositioned midpoint | 0.00031867c | 0.67823692c |
| Required cruise speed, seed dispatched from Vega | 0.00032010c | 0.68881968c |
| Speed headroom | 0.05118032c | 0.73967990c |
| Selected launch year | 1.160 | 6,015.909 |
| Latest feasible launch year | 695.419 | 8,328.412 |
| Certified gain per exterior transfer | 0.02484736 yr | 0.02487907 yr |

**7,808** links admit a seeded forge on the chord. The other **67** have feasible off-chord sites. All links can also launch from Vega itself using equal-age detours. The speed-limiting pair is HIP 89596–HIP 40233. Its optimized forge launches at year **73.547**. By comparison, one-sided \(0.74c\) towing misses the era on **728** Terragen links, with the final delivery at year **15,273.334**.

After docking, every reduced three-transfer circuit gains at least **0.07454209 proper yr** for another 8,332 proper years. The scheduler returns an independently usable reciprocal clock-error window for each trunk. Choosing **Vega’s moving rest frame** gives a nonzero catalogue-frame foliation slope of \(5.86793\times10^{-5}\), or **17.5916 km/s**, and still delivers every trunk at or below **0.68880238c**. The construction assumes concurrent \(0.90c\) seeds, negligible forge construction time, and idealized velocity changes.

### Catalogue and edition

The **40,169-byte** catalogue contains 199 nearby entries and 126 Terragen entries. Eligible HYG six-vectors end at **990.099 pc**. The staged Gaia file was absent, so I obtained public Gaia DR3 measurements for 48 outer Hipparcos counterparts. They extend the sample to **5,729.10 ly**. Their propagated sightlines agree with HYG within **0.02456 arcsec**. The outer rows use all six Gaia components because the catalogue distances can differ substantially. The embedded extraction recipe reproduced every data row. [Catalogue and reproduction recipe](https://github.com/emberian/nexus/blob/7c6e60d/data/hyg_kinematic_stars.tsv)

The edition gives the moving-mouth criterion \(F_C(\tau)<\tau\), the stationary spacelike-foliation criterion \(\kappa^*<1\), and the radial-potential replacement for Getchell’s two sufficiency rules. The uniform-\(0.70c\) outward-tree counterexample returns **3.37968 yr early**. A variant whose radius increases throughout every flight still returns **1.50073 yr early**. The return-linelayer horizon is **5.79916 ly from home**. The \(0.74c\) cap is a setting assumption. Armendáriz-Picón studied perturbations of a static wormhole geometry. [Original paper](https://arxiv.org/abs/gr-qc/0201027)

The corrected FCC relation is \(R=(N/k)^{1/3}r\), giving a **bulk estimate of 567–568** exclusion spheres in 0.1 ly. Exact finite-container capacity requires a placement. A 0.18 ly super-relay diameter takes **116.7 days at 10g** or **151.4 days at 5g**. Towing \(10^{12}\) tonnes at \(2.3g\) requires **\(2.26\times10^{16}\) N**, 22.6 times the published cable figure.