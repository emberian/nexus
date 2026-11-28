# 5. Wormhole networks

*Second edition of the network section of Adam Getchell's* Wormhole Engineering in Orion's Arm. *Revised text and calculations by GPT-6.2 Astra.*

At a super-relay, arriving through one mouth and departing through another takes time. A light signal sets the shortest possible transfer. If a circuit of throats takes a traveller further into the past than those transfers take them into the future, they can return to their departure mouth before they left. Even a circuit made entirely of individually safe gates can do this. The Nexus Foliation governs which distant events a gate may join. It applies to communications and passenger traffic together, since a traveller can use one network to send a message back through the other. [Getchell's 2006 overview](https://www.orionsarm.com/fm_store/Wormhole_Engineering_Overview.pdf) · [The Wormhole Nexus](https://www.orionsarm.com/eg-article/48fba16bdae54)

## The clock that receives its own signal

Use light-years and Julian years, with $c=1$. Approximate the exterior by Minkowski space. Let $X_m(\tau)$ be the event at proper time $\tau$ on mouth $m$. A directed throat $e:u\to v$ has a continuous, strictly increasing transfer law $\phi_e$. Enter at $X_u(\tau)$ and emerge at $X_v(\phi_e(\tau))$. This specifies a physical pairing of events, including any transit delay. Changing coordinate systems preserves the pairing. Setting two clocks on display to the same reading cannot alter it.

Starting at the exit event $p$, the earliest a light signal can reach the next mouth $w$ is the proper time $s$ at which

$$t_w(s)-t_p=|\mathbf x_w(s)-\mathbf x_p|,\qquad t_w(s)\ge t_p.$$

Call this time $L_w(p)$. For an inertial mouth $X_w(s)=X_0+V s$, with $V\cdot V=-1$ in the $(-+++)$ metric and $d=p-X_0$, the future solution is $s=-V\cdot d+\sqrt{(V\cdot d)^2+d\cdot d}$. For a mouth that changes velocity, use the solution lying on the appropriate worldline segment. Follow an entire circuit $C$ by alternating these light-cone intersections with the specified throat transfers. The result $F_C(\tau)$ is an arrival reading on the *same clock* used to start.

**Return criterion.** On complete, uniformly subluminal worldlines with continuously open throats, $C$ admits a closed timelike itinerary through its starting event precisely when $F_C(\tau)<\tau$. Every exterior arrival later than the light-cone intersection is reachable by a timelike leg. Strict inequality therefore leaves time to make all legs timelike and to wait until departure. Conversely, taking the earliest connections beats every timelike itinerary. Equality on a nontrivial reduced circuit gives the closed lightlike boundary. Crossing a throat and immediately undoing it at the same event represents a single identification. With finite opening hours one must propagate actual permitted entry times, including waits for opening and whether an endpoint is included. A formal return through a gate before commissioning has no physical meaning.

A shortest witness to the existence of a timelike loop has distinct entry mouths. If a route visits a mouth twice, its two visits are ordered along a single timelike worldline. One of the two arcs already returns early enough to close by waiting there. This rules out the need for repeated laps to establish *existence*. A shortest witness may still involve four or more mouths. In the setting, incipient closed light circuits can trigger Visser collapse. Semiclassical theory leaves the dynamics of that last step open, particularly for a many-gate Roman ring. [Visser, *Traversable wormholes: the Roman ring*](https://arxiv.org/abs/gr-qc/9702043)

## The stationary foliation theorem

Suppose the mouths are at distinct, fixed positions in one inertial frame. Each belongs to one reciprocal, zero-delay pair, open indefinitely. Write $s_e$ for exit time minus entry time, so $s_{\bar e}=-s_e$. The earliest return on a reduced circuit advances the clock by $W(C)=\sum_e s_e+D_C$, where $D_C$ sums the exterior distances from each exit to the next entry. A negative $W$ gives a timelike loop. A positive $W$ for every circuit excludes closed light signals too.

Define $\kappa^*=\max_C(-\sum_e s_e)/D_C$ over simple reduced circuits including both orientations. There is a spacelike Nexus foliation precisely when $\kappa^*<1$. At $\kappa^*=1$ some circuit returns exactly on the light cone. At $\kappa^*>1$ some circuit runs into the past.

To construct the slices, solve for mouth values $\psi_m$ with $\psi_v-\psi_u=s_e$ on every throat, and $|\psi_w-\psi_v|\le\kappa|\mathbf x_w-\mathbf x_v|$ on every exterior pair. These are difference inequalities. Summing them round a circuit gives $-\sum s_e\le\kappa D_C$. Conversely, impose the throat equalities by directed edges of weights $\pm s_e$ and the exterior inequalities by edges of weights $\kappa d$. The circuit bounds exclude negative cycles, so shortest-path labels from a common source solve all the inequalities. One can take $\kappa=\kappa^*$. The extension $\Psi(\mathbf x)=\max_m(\psi_m-\kappa|\mathbf x-\mathbf x_m|)$ interpolates the mouth values. Then $S=t-\Psi(\mathbf x)$ is constant through a throat and strictly increases on every nonzero future exterior causal leg if $\kappa<1$. Its level surfaces are spacelike. If smooth surfaces are wanted, smooth the extension and correct the finitely many mouth values with disjoint local bumps, using any slope allowance between $\kappa^*$ and one.

A connected ideal mesh of 126 point switches has 7,875 undirected links. Its 125 independent station-potential differences determine all aligned jumps, leaving 7,750 independent conditions on the other links. Finite mouth spacing gives some latitude in these equations. The allowable residual depends on the exterior route between the actual mouths.

## What an outward line can do

Create the two mouths together. Leave one at rest and carry the other a straight distance $D$ at constant speed $\beta$, stopping it beside its destination. The moving clock accumulates $D\sqrt{1-\beta^2}/\beta$, while the home clock accumulates $D/\beta$. The resulting jump in the direction of deployment is $+qD$, where

$$q=\frac{1-\sqrt{1-\beta^2}}{\beta}
=\frac{\beta}{1+\sqrt{1-\beta^2}}.$$

Getchell proposed that drawing an acyclic graph of deployment arrows, or always deploying towards the exterior, was sufficient. A traveller can traverse a throat in reverse and make an exterior crossing between branches. Both proposed conditions can hold in the presence of a timelike loop. [Getchell, pp. 11–12](https://www.orionsarm.com/fm_store/Wormhole_Engineering_Overview.pdf)

* **A. Two radial lines.** Fly from the origin to 10 ly at $0.05c$ and to 10.1 ly at $0.70c$ along the same ray. Take the first gate out, send light the last 0.1 ly, and take the second gate home. The elapsed home time is $0.25016+0.1-4.12451=-3.77435$ yr.
* **B. One speed throughout.** In a plane, send gates along $(0,0)\to(6,8)\to(10,0.2)$ and a separate gate directly to $(10,0)$, all at $0.70c$. The successive stations lie at increasing radii. The bent branch is 18.76584 ly long and advances time by 7.66336 yr. Take the direct gate out, cross 0.2 ly and return through the bent branch. The result is $4.08367+0.2-7.66336=-3.37968$ yr. Even requiring the radius to increase *throughout each flight* admits a counterexample. Use $(0,0)\to(6,0)\to(6,8)$ and the direct branch to $(6,8.1)$. Both flights along the bent branch increase radius. The return margin is $0.1+q(\sqrt{6^2+8.1^2}-14)=-1.50073$ yr.

The replacement for an outward tree is simple. Integrate its signed jumps from the root to obtain station lags $P_i$. With ideal colocated switches the physical test between distinct stations is $|P_i-P_j|<|\mathbf x_i-\mathbf x_j|$. Failure supplies a witness using the tree path and an exterior return. Straight radial deployment at a single speed from a common core satisfies it because $P_i=q|\mathbf x_i-\mathbf x_0|$ and $q<1$. The reverse triangle inequality bounds every lag difference. Any additional gates preserving this same potential can join the tree.

**The returning linelayer.** For $D=10$ ly at $0.70c$ the outward cruise takes 14.2857 coordinate years and 10.2020 ship years. Leave the arrived mouth at $D$. Start a *second* active pair there and tow one of its mouths towards home at $-\beta$. After return-ship proper time $s$ its position is $x=D-\gamma\beta s$. Enter the returning mouth, emerge at $D$, then take the first gate home. The time gained relative to the moving entry is $qD+(\gamma-1)s$. The horizon occurs when a light ray from home can just reach that entry, or $x=qD+(\gamma-1)s$. Thus

$$s_{\rm crit}=D(\beta^{-1}-1),\qquad
x_{\rm crit}=D\left(1-\sqrt{\frac{1-\beta}{1+\beta}}\right).$$

The horizon is **5.79916 ly from home**, after 4.28571 yr on the return ship. The 2006 estimate of about 5 ly placed it 0.80 ly too close to home. The calculation neglects acceleration phases and assumes in-flight traversal. When mouths remain compact and unusable until expanded, the first possible itinerary must respect the opening event. [Getchell, p. 11](https://www.orionsarm.com/fm_store/Wormhole_Engineering_Overview.pdf) · [Weylforge](https://www.orionsarm.com/eg-article/4a5dd245a6820)

For deployment calculations take $0.74c$ as the S3 engineering cap. Getchell's assumed $\gamma\le1.5$ would give $\beta\le\sqrt5/3=0.74536$. His cited paper analyzes radial perturbations of a static ghost-scalar geometry. It supplies no transport limit from Lorentz contraction. A common boost is a change of coordinates, while acceleration and differential stress change the physical state. Subsequent analysis found a growing radial mode in the static solutions themselves. [Armendáriz-Picón (2002)](https://arxiv.org/abs/gr-qc/0201027) · [González, Guzmán & Sarbach (2008)](https://arxiv.org/abs/0806.0608) · [Linelayer](https://www.orionsarm.com/eg-article/4b1645da51e3d)

## The moving-galaxy Nexus Foliation

Let $\mathbf b_i$ and $\mathbf u_i$ be the position at epoch zero and the velocity of star $i$ in one inertial catalogue frame. A forge using velocity $\mathbf w$ to assign simultaneity joins events with $\Delta t'=\gamma_w(\Delta t-\mathbf w\cdot\Delta\mathbf x)=0$. Emit at catalogue time $t_i$ and solve for the arrival at the *moving destination*. The all-orders result is

$$ t_j-t_i=\frac{\mathbf w\cdot[\mathbf x_j(t_i)-\mathbf x_i(t_i)]}
                         {1-\mathbf w\cdot\mathbf u_j},\qquad
 t_j=\frac{(1-\mathbf w\cdot\mathbf u_i)t_i+
             \mathbf w\cdot(\mathbf b_j-\mathbf b_i)}
            {1-\mathbf w\cdot\mathbf u_j}. $$

The Lorentz factor cancels. The denominator accounts for receiver motion during the jump. The inverse uses the same $\mathbf w$ and exchanges $i,j$. A symmetric dispatch implements this simultaneity at handover when the forge event is equidistant in its rest frame from the two *intercept* events and the equal-duration flights have identical speed histories. Moving targets generally require aiming ahead. Maintaining this simultaneity later requires commissioning the appropriate throat transfer rates.

A forge tied to star $i$ chooses $\mathbf w=\mathbf u_i$. A pairwise standard chooses $\mathbf w=(\mathbf u_i+\mathbf u_j)/2$, the prescribed coordinate mean in the catalogue frame. A relativistic centre of momentum would require the masses and four-momenta. Neither local prescription obliges the next forge to use the same hyperplane. Wim Lewis proposed simultaneous dispatch at the midpoint in 2002, explicitly discussing a time debt measured in Earth's frame. That last qualification matters across the Galaxy. [Lewis and Nicoll, *Laying wormhole communication nets*](https://archive.org/download/usenet-rec/rec.arts.sf.science.mbox.zip)

One-sided towing has a different clock law. In the source rest frame at departure, let the target have simultaneous separation $\mathbf r$ and velocity $\mathbf v$. The first positive solution of $|\mathbf r+\mathbf v t'|=\beta t'$ gives the intercept. The carried mouth ages by $t'\sqrt{1-\beta^2}$. At docking the proper-clock translation from home to destination is therefore the destination reading at intercept minus the home reading at launch minus that carried age. Its reverse is the negative of the same translation. The static formula $qD$ follows when both hosts are at rest in this frame.

**The factor of one half.** To first order in stellar speeds, set $d_{ij}=\mathbf x_j-\mathbf x_i$ at a common epoch. For the oriented triangle $1\to2\to3\to1$, let $H_t=\sum\mathbf u_i\cdot d_{ij}$ use the velocity at each tail, and $H_h=\sum\mathbf u_j\cdot d_{ij}$ the velocity at each head. Expanding all six terms yields

$$ H_{\rm pair}=\tfrac12(H_t+H_h)=\tfrac12\left[
 (\mathbf u_1-\mathbf u_3)\cdot\mathbf x_2+
 (\mathbf u_2-\mathbf u_1)\cdot\mathbf x_3+
 (\mathbf u_3-\mathbf u_2)\cdot\mathbf x_1\right]. $$

This is half the antisymmetric circulation (forward-tail sum minus reverse-tail sum). Its ratio to either one-sided sum varies. For a rigid velocity field $\mathbf u=\boldsymbol\Omega\times\mathbf x$, the two endpoint velocities have the same projection on each chord. Both one-sided sums and the pair sum then equal $2\boldsymbol\Omega\cdot\mathbf A$, with $\mathbf A$ the oriented triangle area. For the radial field $\mathbf u=\lambda\mathbf x$, the pair term is $\lambda(|\mathbf x_j|^2-|\mathbf x_i|^2)/2$ on each edge and the pair sum vanishes, although $H_t=-\lambda\sum|d_{ij}|^2/2$. At finite velocities the exact circuit is a composition of the affine maps above and the exterior transfers, evaluated at their actual event times.

Choose instead a *single* foliation, for example $S=t'-\mathbf p\cdot\mathbf x'$ in a Nexus inertial frame moving with $\mathbf U$, where $|\mathbf p|<1$. Its constant-$S$ surfaces are spacelike. The uniform choice $\mathbf p=0$ is sufficient. Every aligned throat preserves $S$ and any future transfer increases it. A common error in the intended inertial frame can leave the whole network aligned to another valid foliation. Independent errors can give a nonzero loop sum. An error of $1~{\rm km/s}$ along a 10,000 ly chord produces 0.03336 yr of shift, already larger than the 0.02185 yr minimum mouth-to-mouth crossing. Only relative calibration, projected on the network's actual chords and compared with its transfer margins, sets a tolerance.

### Two stellar meshes

Consider two concrete alternatives to the ideal concentric sectors. The nearby sample A contains Sol, the 150 nearest eligible HYG primaries and 48 additional stars sampled in distance shells to 100 pc. Sample B uses six bright stars including Vega, 72 HYG stars in shells out to 970 pc and 48 outer stars with Gaia DR3 astrometry and radial velocities. Its outermost relay lies 5,729 ly from the Sun. Its six inner stars stand in for the core. In the canonical Nexus all six Aksijaha super-relays are clustered together. [HYG v4.1](https://github.com/astronexus/HYG-Database/tree/main/hyg/CURRENT) · [ESA Gaia DR3](https://www.cosmos.esa.int/web/gaia/dr3) · [The Wormhole Nexus](https://www.orionsarm.com/eg-article/48fba16bdae54)

Except for the solar reference, every star has a nonzero catalogue radial velocity and measured proper motion. The eligible HYG sample ends at 990.099 pc. The 48 Gaia stars all have a Hipparcos counterpart, $G<8.2$ and parallax signal-to-noise above 15. Their Gaia positions propagated to J2000 agree with the HYG sightlines to within 0.025 arcsecond. Their distances can differ substantially, so all six components for each outer star come from Gaia. Adopt $1\,{\rm pc}=3.261563777$ ly and $c=299\,792.458$ km/s. Uncertainties in the observed six-vectors and alternate selections can change the following thresholds. [Catalogue, measurement comparison and selection recipe](data/hyg_kinematic_stars.tsv)

To recover the outer six-vectors, resolve the velocity into the line of sight, increasing right ascension and increasing declination. In this orthonormal equatorial triad the components in km/s are $v_r,\ 4.740470463\,d\mu_{\alpha *},\ 4.740470463\,d\mu_\delta$, with distance $d$ in pc and proper motions in arcseconds per year. The catalogue uses the Gaia position propagated back from J2016 by sixteen years of that measured motion. [Johnson & Soderblom (1987)](https://doi.org/10.1086/114370)

Grow each complete graph in order of increasing heliocentric radius. Assign each link's forge to its lower-index endpoint in the local-star experiment. At source time zero the commissioning offset on the proper clocks is $c_{ij}=a_j\mathbf w\cdot d_{ij}/(1-\mathbf w\cdot\mathbf u_j)$ with $a_j=\sqrt{1-|\mathbf u_j|^2}$. Thereafter the throat maps $\tau_j=\tau_i+c_{ij}$, with $c_{ji}=-c_{ij}$. For a uniform local router with proper transfer time $h$, the exact clock return is $F_C(\tau)-\tau=\sum_C c_{ij}+|C|h$. An all-length negative-cycle search finds the first failed prefix. Each triangle is also counted once if either orientation returns early. These counts cover journeys through the specified router at each turn. The two values of $h$ describe distinct designs. In particular, a cluster's radius alone does not fix its transfer time.

| Sample | Transfer $h$ (yr) | Forge frame | First failed relay count | Radius (ly) | Timelike triangles in full sample | Worst triangle return (yr) |
|---|---:|---|---:|---:|---:|---:|
| A · 199 | 0.021853 | Source star | 155 | 46.24 | 52,666 | −0.60237 |
| A | 0.021853 | Pair mean | 166 | 88.41 | 11,003 | −0.28757 |
| A | 0.090000 | Source star | 176 | 170.67 | 782 | −0.39793 |
| A | 0.090000 | Pair mean | 195 | 298.95 | 6 | −0.08313 |
| B · 126 | 0.021853 | Source star | **13** | **194.60** | **268,465** | −12.30168 |
| B | 0.021853 | Pair mean | **15** | **231.48** | **243,658** | −5.91832 |
| B | 0.090000 | Source star | 26 | 550.94 | 159,068 | −12.09724 |
| B | 0.090000 | Pair mean | 37 | 893.58 | 109,887 | −5.71388 |

The first witnesses found in all four B cases traverse four links. At the smaller spacing, HIP 142 → Alpha Centauri A → HIP 96725 → HIP 108473 → HIP 142 returns 0.0010235 yr early with source-star commissioning. With pair-mean commissioning, HIP 22145 → HIP 96725 → HIP 108473 → 64 Ari → HIP 22145 returns 0.0018076 yr early. A common heliocentric commissioning gives zero violating triangles and no failed prefix in either sample or router design. Its worst triangle returns $3h$ after entry, 0.065559 or 0.270000 yr later.

For comparison, give each lower-index host its own forge at epoch zero and tow the other mouth at $0.74c$ in the source rest frame. The last delivery takes 824.002 yr in A and 15,273.334 yr in B, using the later of the two docking events in catalogue time. In B, 728 chords miss the era. Once all the gates have opened, the minimum-latency routers admit 1,290,627 and 325,415 timelike triangles respectively. The first failing prefixes contain four and three relays. The source-rest holonomies in the preceding table also reflect the observed velocity range in B. The median speed is 31.94 km/s, while HIP 104613 moves at 388.59 km/s.

The physical ports provide a second way to measure that result. Put a distinct port for each of the other 125 stations on a golden spiral of rest radius 0.09 ly, in order of peer index. The closest pair is 0.024880 ly apart (1,573 AU). For a transfer between comoving ports, let $\mathbf d$ be their simultaneous catalogue-frame displacement and $\mathbf v$ their common velocity. The proper-time advance between port clocks zeroed at catalogue epoch zero is $\sqrt{|\mathbf d|^2+(\gamma\mathbf v\cdot\mathbf d)^2}+\gamma\mathbf v\cdot\mathbf d$, from the future light-cone intersection. The result depends on the *direction* through the relay.

| B with physical ports | First failed routed prefix | Radius (ly) | First timelike triangle prefix | Timelike triangles of 325,500 | Worst triangle return (yr) |
|---|---:|---:|---:|---:|---:|
| Source star | 21 | 360.79 | 23 | 129,416 | −11.999535 |
| Pair mean | 26 | 550.94 | 36 | 81,176 | −5.599734 |
| Common Nexus frame | None | — | None | 0 | +0.078803 |

At the first physical failures the four-link source and pair circuits return 0.021694 and 0.012304 yr early, respectively. Allowing direct exterior flights between different stars leaves these first failures unchanged during the 8,332 yr experiment. At the preceding prefixes the port potential spans less than 0.154 yr (20 source-star relays) and 0.118 yr (25 pair-mean relays). A cross-host light signal gains over 4.92 yr in the proper-clock label corrected by that potential, using the minimum centre clearance of 5.262 ly and both port radii. Such a flight cannot complete an earlier loop.

**Frame tolerance.** Suppose each forge has one unknown velocity error $\boldsymbol\delta_i$ in the heliocentric frame, shared by all its outgoing commissions, with $|\boldsymbol\delta_i|\le\epsilon$. For a triple $i<j<k$, set $\mathbf D_{ij}=a_jd_{ij}$. Its leading error is $\boldsymbol\delta_i\cdot(\mathbf D_{ij}-\mathbf D_{ik})+\boldsymbol\delta_j\cdot\mathbf D_{jk}$. The sharp linear maximum is $\epsilon(|\mathbf D_{ij}-\mathbf D_{ik}|+|\mathbf D_{jk}|)$. Each exact denominator contributes a nonlinear remainder bounded by $|\mathbf D_{ij}|\epsilon^2 v_{\max}/(1-\epsilon v_{\max})$. Bound every triangle this way, then aim the two errors along the worst linear directions and evaluate their exact jumps to obtain an opposing failure witness.

For all 325,500 triangles in B, at $h=1,382\,{\rm AU}/c$, the limiting $\epsilon$ is bracketed by $2.9003152711$ and $2.9003152847$ in units of $10^{-6}c$, or **0.86949 km/s**. Use a strictly smaller allowance to retain positive margin. At $h=0.09$ yr the bracket is $[1.1944801234,1.1944801465]\times10^{-5}c$ (**3.58096 km/s**). Sample A admits approximately 16.1182 and 66.3819 km/s at the corresponding transfer times. These are worst-case *triangle* limits for bounded errors shared by source forge. For the physical 125-port shells, use each triangle’s three actual null hops and include their directional terms in its nominal margin. The corresponding threshold lies in $[3.99439430,3.99439434]\times10^{-6}c$, or **1.19749 km/s**.

**All reduced circuits in B.** Keep the epoch-zero heliocentric commissioning and the same port slots. A graph state records the leg just traversed, $(a,h)$. Its successors are $(h,b)$ with $b\ne a,h$. This excludes immediate throat inverses and retains the incoming port needed to price a physical turn. Write $H_C$ for the sum of nominal turn times around a walk. Bellman–Ford tests all lengths at once. At a safe trial error its arrival-state potentials certify nonnegative reduced costs on every turn. A negative cycle supplies a candidate for replay with actual forge settings.

For a trunk $i<j$, let $d$ be $+\mathbf D_{ij}$ in the forward direction and $-\mathbf D_{ij}$ in reverse. Both traversals use the same $\delta$ and the same destination velocity $\mathbf u_j$ in the commissioning denominator. The maximum loss $q$ on one directed use obeys

$$
\min_{|\delta|\le\epsilon}\frac{\delta\cdot d}{1-\delta\cdot\mathbf u_j}=-q,
\qquad q=\epsilon\,|d-q\mathbf u_j|.
$$

Indeed, a lower bound $-q$ requires $q+\delta\cdot(d-q\mathbf u_j)\ge0$ throughout the ball. At equality the adversary points opposite $d-q\mathbf u_j$. Bisection with turn cost $h_{ahb}-q_{hb}$ bounds every reciprocal assignment. Opposite uses of a repeated trunk cancel in the actual clock sum and could demand incompatible directed extrema. In B each limiting witness uses four **distinct undirected trunks**, so all four extremizers can be set simultaneously. This closes the exact independent-trunk threshold to the numerical brackets below.

For a shared forge, the linear loss is at most $\epsilon\sum_C |d_e|$. The all-length perimeter ratio $\rho=\min_C H_C/\sum_C |d_e|$ follows from the same search with turn cost $h_{ahb}-\epsilon|d_{hb}|$. The exact denominator gives a sufficient budget $\rho/(1+\rho v_{\max})$, with $\rho$ and $v_{\max}$ in units of $c$ before conversion. The table gives speeds in km/s. Safe endpoints are rounded down and failure endpoints up. Positive return margins hold strictly below a safe endpoint. [Linear calibration inequality](https://github.com/emberian/nexus/blob/ce7cc0ec8b691936110850e5d9d4d44465d60cb6/lean/Nexus/Galaxy.lean#L79)

| B router | Linear perimeter ratio $\rho$ | Perimeter budget, exact jumps | Independent-trunk all-length threshold |
|---|---:|---:|---:|
| $1{,}382$ AU/$c$ | 0.6014448690 | 0.6014448674 | [0.6014448690, 0.6014448691] |
| 0.09 yr | 2.4770202020 | 2.4770201754 | [2.4770202019, 2.4770202020] |
| Physical 125-port shells | 0.7886290541 | 0.7886290514 | [0.7886290541, 0.7886290542] |

The four-trunk witness for both constant routers traverses HIP 40233 → 99504 → 37089 → 98661 and closes to 40233. The shell witness runs HIP 28500 → 88876 → 40233 → 94730 and closes to 28500.

A stronger all-length certificate uses common ownership at each turn. When $h<a,b$, replace $|d_{ah}|+|d_{hb}|$ in the linear loss by $|d_{ah}+d_{hb}|$. Each owned edge participates in at most one such pairing per traversal. Summing the per-edge nonlinear remainders above covers the exact jumps even if a walk revisits a forge. For an opposing witness, sum the signed chords *over the whole walk* for each owner, aim its single error against that sum, then evaluate both orientations with the exact denominators. All 30,027,375 unoriented simple four-link rings were scored by their linear threshold using both turn directions. Improving multi-hop candidates by relay insertion, replacement, deletion and segment reversal produced the following exact replays. [All-length calibration and witness vectors](src/galaxy.rs)

| B router | Shared budget certified for every length (km/s) | Shared triangle limit (km/s) | Four-link failure witness (km/s) | Best failure witness found (km/s) |
|---|---:|---:|---:|---:|
| $1{,}382$ AU/$c$ | 0.69084965 | 0.86949 | 0.93298243 | **0.69604015** (11 links) |
| 0.09 yr | 2.84522925 | 3.58096 | 3.84244082 | **2.86660606** (11 links) |
| Physical 125-port shells | 0.9965025168 | 1.19749 | 1.24678094 | **0.9965025217** (9 links) |

For the two constant routers the eleven-link circuit is HIP 40233 → 89596 → 28500 → 94730 → 37089 → 98661 → 94402 → 36666 → 109586 → 42257 → 99504 → 40233. On the shells the nine-link circuit is HIP 37089 → 99504 → 53300 → 26599 → 98661 → 28500 → 89596 → 40233 → 94730 → 37089. The shared-forge critical speed lies between the first and last numerical columns. The remaining gap is about 0.75% for the constant routers and below $5\times10^{-9}$ km/s for the shells.

The last column is a search result and has already moved once. Single insertions, deletions, replacements and reversals stop at the nine-link circuit HIP 37089 → 98661 → 94402 → 36666 → 99504 → 40233 → 89596 → 28500 → 94730 → 37089, which fails at 0.69997341 km/s. Inserting HIP 109586 and HIP 42257 *together* between 36666 and 99504 lowers the failure speed to 0.69604015 km/s, although either insertion alone raises it. An independent branch-and-bound over forbidden trunk directions found the same eleven-link circuit and no better one before it was stopped unfinished, so the eleven-link value is not proved optimal. [Independent recomputation](scripts/galaxy_recheck.py) · [its output](reviews/galaxy-recheck-output.txt)

The gap for a constant router comes only from walks that revisit a relay. To first order a closed walk $W$ with $k$ turns fails at $kh/\sum_i|\mathbf S_i(W)|$, where $\mathbf S_i(W)$ sums the signed chords of the trunks of $W$ owned by forge $i$. An out-and-back spur leaves every $\mathbf S_i$ unchanged and costs two turns. A reduced walk that passes twice through one relay splits there into two closed walks with $k=k_1+k_2$ and $\mathbf S_i(W)=\mathbf S_i(W_1)+\mathbf S_i(W_2)$, so by the triangle inequality its failure speed is at least the smaller of theirs. The first-order critical speed is therefore attained on a circuit that visits no relay twice, and on such a circuit the turn-pairing bound above is an equality. The all-length certificate is loose only because Bellman–Ford also admits walks that use one trunk in both directions and counts its loss twice: just above 0.69085 km/s its negative walk runs HIP 42257 → 98661 → 37089 → 89596 → 28500 → 94730 → 37089 → 98661 → 42257 → Alpha Centauri A → 109586 → 42257, crossing 98661–37089 and 42257–98661 both ways. Closing the gap needs a search over relay-simple circuits.

### Which clocks drift?

An inertial mouth on star $i$ reads $\tau_i(t)=b_i+t\sqrt{1-|\mathbf u_i|^2}$. Along a changing trajectory the corresponding expression is $b_i+\int_0^t\sqrt{1-|\mathbf u_i(s)|^2}\,ds$. If a throat continues to match elapsed proper ages after a single commissioning, a clock at its far end generally slips in *coordinate* time. Write $a_i=d\tau_i/dt$ for the rate shared by all mouths in station $i$. The equal-age map has slope $a_i/a_j$ from station $i$ to $j$. Around a closed sequence these factors multiply to one. More generally, using the same increasing clock function at every port in a station makes the station-to-station conversions telescope by composition. Any initial mismatches must still be included. An old, misaligned gate stays misaligned even when the secular rates cancel.

The cancellation can fail if the incoming and outgoing mouths at a station inhabit different orbits or gravitational potentials. In weak gravity $d\tau/dt\simeq1+\Phi/c^2-v^2/(2c^2)$. A common solar photospheric rate differs from a distant clock by about 67 s/yr. A *within-station* differential rate of $10^{-6}$ accumulates 31.56 s/yr and uses a 4.64-light-second margin in 53.7 days if the other legs do not compensate.

For mouths in circular Kepler orbits around a spherical star, put $v=r\,d\phi/dt=\sqrt{GM/r}$, with $r$ the areal radius and $t$ the Schwarzschild time at infinity. Substitution into the metric gives $d\tau/dt=\sqrt{1-3v^2/c^2}$. Speeds of 1, 10 and 30 km/s produce total clock lags of 4.39, 438.84 and 3,949.53 seconds over 8,332 yr, including gravitational and kinetic effects. Ports on the same shell share this rate. Their orbital phases still determine the positions where light can reach them. The catalogue experiment below propagates the measured stellar six-vectors inertially. Assigning physical orbits to its ports would also require orbital radii, planes and phases. [Räsänen, *The Schwarzschild solution*, circular orbits](https://www.mv.helsinki.fi/home/syrasane/gr2024/gr_lectures_5_2024.pdf)

For sample B at $h=0.021852885$ yr, the clock lag and change in jump describe an *existing* passive mesh. The fresh margins describe a new mesh commissioned at each epoch on the then-current stellar positions. A margin is the least return proper time minus departure proper time among the 325,500 triangles. All entries are in years except counts.

| Epoch | Largest stellar clock lag | Largest change of one passive coordinate jump | Fresh source-star margin (violations) | Fresh pair-mean margin (violations) | Nexus margin |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | −12.3016822 (268,465) | −5.9183233051 (243,658) | +0.0655587 |
| 100 | 0.00008401 | 0.00008399 | −12.3016450 (268,464) | −5.9183233051 (243,658) | +0.0655587 |
| 1,000 | 0.00084005 | 0.00083986 | −12.3013109 (268,462) | −5.9183233052 (243,658) | +0.0655587 |
| 8,332 | 0.00699930 | 0.00699774 | −12.2985890 (268,456) | −5.9183233062 (243,658) | +0.0655587 |

For the *existing* meshes, all three proper margins stay exactly at their epoch-zero values throughout inertial operation with constant local router times. At $h=0.09$ yr add 0.2044413 yr to each margin. The small change for freshly commissioned pair-mean links has an algebraic explanation. At leading order the secular derivative of a pair term is $(\mathbf u_i+\mathbf u_j)\cdot(\mathbf u_j-\mathbf u_i)/2$, a difference of squared speeds that telescopes. The initial pairwise circulation itself can still be several years.

A differential-orbit example isolates the kinetic clock effect. Use Vega, Alpha Centauri A and HIP 40233. In Vega's rest frame place one port on a circle of radius $r=GM_\odot/v^2$ in the $xy$ plane and hold its partner switch port at $z=\sqrt{h^2-r^2}$ on the axis. Each null transfer then covers the same $h=1,382$ AU at every orbital phase. At each of the other two stars the ports are fixed a distance $h$ apart. Pair the clocks at heliocentric epoch zero and let them run freely. The minimum of the two oriented triangle returns, measured in proper years on the held Vega port, is

| Epoch (yr) | 1 km/s | 10 km/s | 30 km/s |
|---:|---:|---:|---:|
| 0 | 0.06555341 | 0.06555318 | 0.06555318 |
| 100 | 0.06555341 | 0.06555313 | 0.06555268 |
| 1,000 | 0.06555340 | 0.06555263 | 0.06554817 |
| 8,332 | 0.06555336 | 0.06554855 | 0.06551146 |

This example propagates flat-space proper times along prescribed circular trajectories. The unequal port rates produce the measured secular change. The Schwarzschild estimate above gives the additional physics needed for clocks in an actual stellar well.

### Dispatch and the slack of each trunk

For a straight one-sided tow to a moving star, work in the launch star's rest frame. If the target at launch is at $\mathbf r$ and moves at $\mathbf v$, the first nonnegative solution of $|\mathbf r+\mathbf v t'|=\beta t'$ gives the intercept. The home mouth ages by $t'$, its twin by $t'\sqrt{1-\beta^2}$. At docking the exterior clock of the destination can be compared at that actual intercept event. This procedure extends the radial $qD$ construction to peculiar velocities but supplies a separate, generally incompatible offset on each chord.

Bilateral dispatch gives control of the pairing. Choose a commissioning leaf, enter the inertial frame normal to it, and intersect the worldline of *each port* with that leaf. Let its time be $T=8,332$ yr and let $A,B$ denote the two resulting positions for one link. Set the origin to Vega's position at epoch zero, with a forge there and seeds ready to depart at speed $s=0.90$. The mouth speed cap is $\beta_{\max}=0.74$ in this frame. Seeds may fly concurrently. This construction uses ideal instantaneous velocity changes and negligible forge construction time. Gates open only after docking. [Linelayer](https://www.orionsarm.com/eg-article/4b1645da51e3d) · [The Wormhole Nexus, expansion](https://www.orionsarm.com/eg-article/48fba16bdae54)

At forge position $F$ a launch at time $t$ is possible if and only if

$$ |F|/s\ \le t\ \le T-\max(|F-A|,|F-B|)/\beta_{\max}. $$

Let $L=\max(|F-A|,|F-B|)$. Fly both mouths at $L/(T-t)$. On the shorter arm of length $d$, fly $(L-d)/2$ beyond the dock and return. Both then travel distance $L$ and accumulate precisely $(T-t)\sqrt{1-[L/(T-t)]^2}$ of proper time. Both reach the same commissioning leaf with equal ages.

For a prepositioned forge at fraction $f$ of the chord of length $D$, the inequalities $fD\le\beta_{\max}(T-t)$ and $(1-f)D\le\beta_{\max}(T-t)$ cut out a polygon in $(f,t)$ within $[0,1]\times[0,T]$. Its fastest completion is at the midpoint. If a seed must first fly from Vega, also require $|A+f(B-A)|\le st$ in the coordinates above. That additional constraint gives a convex set with a generally curved boundary. Across all possible forge positions the minimum required cruise speed and the speed headroom are

$$ \beta_{\min}=\min_{|F|<sT}\frac{\max(|F-A|,|F-B|)}{T-|F|/s},
\qquad \beta_{\max}-\beta_{\min}. $$

When $\beta_{\min}<s$, moving towards the more distant port improves any off-bisector solution until the two arms are equal. On the bisector, projecting $F$ onto the line from the chord midpoint towards the projected origin reduces both arm length and seed travel. This leaves a one-dimensional minimization. To recover the full launch window, intersect the seed ball of radius $st$ with the two port-centred balls of radius $\beta_{\max}(T-t)$. The feasible times form an interval by convexity.

To measure deployment slack, count each feasible forge location for the full time it remains available for launch. On the chord use distance $x$ in ly. At time $t$ its available width is $\min(D,\max(0,2\beta(T-t)-D))$, where $\beta=\beta_{\max}$. Put $X=2\beta T-D$. Integrating that width gives the chord area in ly·yr,

$$
A_{xt}=\begin{cases}
0 & X\le0,\\
X^2/(4\beta) & 0<X\le D,\\
DT-3D^2/(4\beta) & X>D .
\end{cases}
$$

In three spatial dimensions the slice is a lens of radius $R=\beta(T-t)$ about each port. For $X>0$, substitute $u=2R-D$ in its time integral to get

$$
V_{Ft}=\frac{\pi}{24\beta}\int_0^X (2u+3D)u^2\,du
=\frac{\pi}{48\beta}(2\beta T-D)^3(2\beta T+D)\quad {\rm ly}^3{\cdot}{\rm yr}.
$$

The volume vanishes for $X\le0$. Coincident ports give zero chord area and the shrinking-ball volume $\pi\beta^3T^4/3$.

For a seed from Vega, place the chord midpoint at axial coordinate $z=0$. The delivery lens cuts each perpendicular plane in a disk of squared radius $R^2-(|z|+D/2)^2$. If Vega has axial coordinate $p$ and distance $q$ from the chord line, the seed ball cuts the same plane in a disk of squared radius $(st)^2-(z-p)^2$, with centres separated by $q$. A negative squared radius gives an empty slice. Integrate their circle-intersection area over $z$ and the feasible launch interval, splitting at tangencies and at the lens midplane. A Cartesian midpoint grid independently integrates the allowed time at each location. Across all 7,875 trunks, doubling Gauss–Legendre order from 32 to 64 changed the seeded volumes by at most $5.2\times10^{-12}$ relative. [Per-trunk volume calculations](src/nexus_canon.rs)

On a 10,000 ly chord, one mouth travelling the whole way at $0.74c$ takes 13,514 yr. Two mouths from a prepositioned midpoint need 6,757 yr. For sample B the longest docking chord is **11,302.14 ly**, from HIP 28500 to HIP 89596. Every chord fits the $2\beta_{\max}T=12,331.36$ ly reach of a prepositioned forge. Even with all seeds beginning at Vega, all **7,875 links** can open together at year 8,332. All could also be launched from Vega itself with equal-path detours. On 67 links the seed cannot reach any point *on the chord* in time to launch both mouths from there. Their off-chord solutions show why including the seed trip changes the geometry of the permitted forge zone.

| Quantity over the 7,875 trunks | Minimum | Maximum |
|---|---:|---:|
| Docking chord (ly) | 5.31037 | 11,302.14008 |
| Minimum cruise $\beta$, midpoint forge prepositioned | 0.00031867 | 0.67823692 |
| Minimum cruise $\beta$, seed from Vega | 0.00032010 | 0.68881968 |
| Speed headroom below $0.74c$ (fraction of $c$) | 0.05118032 | 0.73967990 |
| Selected launch time (yr after seed departure) | 1.16024 | 6,015.90916 |
| Earliest feasible launch (yr, any forge) | 0 | 0 |
| Latest feasible launch (yr, any forge) | 695.41886 | 8,328.41191 |
| Admissible chord fraction width at year zero, prepositioned | 0.091064 | 1.000000 |
| Prepositioned chord × launch-time area (ly·yr) | 44,217.44 | 17,124,148.55 |
| Prepositioned forge-space × launch-time volume (ly³·yr) | $2.27892225\times10^{12}$ | $2.04336812\times10^{15}$ |
| Vega-seeded forge-space × launch-time volume (ly³·yr) | $4.79807021\times10^{10}$ | $3.37692479\times10^{14}$ |
| Certified post-docking proper-time gain per exterior transfer (yr) | 0.02484736 | 0.02487907 |

The longest link allows a launch between years 0 and 695.419 at the cap. With a forge on its chord, the seed must reach a fraction between 0.487760 and 0.512276 of the way from HIP 28500. The most demanding seeded link joins HIP 89596 and HIP 40233, 9,865.334 ly apart at commissioning. Its launch window is $[0,1263.368]$ yr over all forge positions. Launch both mouths at year 73.547 from $(-31.422,\ 36.406,\ -45.482)$ ly relative to the seed origin in catalogue axes. Equal cruises at $0.68881968c$ deliver both at the deadline.

| Trunk (HIP) | Prepositioned chord area (ly·yr) | Prepositioned volume (ly³·yr) | Vega-seeded volume (ly³·yr) |
|---|---:|---:|---:|
| 28500 – 89596 | 357,869.47 | $2.27892225\times10^{12}$ | $4.79807021\times10^{10}$ |
| 89596 – 40233 | 2,054,488.32 | $2.94413885\times10^{13}$ | $6.75527712\times10^{10}$ |

The longest chord has the smallest seeded four-volume. Requiring a Vega seed leaves 2.11% of its prepositioned volume. On HIP 89596 – 40233 the surviving fraction is 0.229%, all of it off the chord. Every trunk has a positive seeded four-volume within its prepositioned allowance.

A common standard can move. Choosing Vega's measured velocity and zero potential gradient in its own frame gives $|\nabla\Psi|=5.86793\times10^{-5}$ in the catalogue frame (17.5916 km/s). Recomputing all intercepts on that commissioning leaf requires at most $0.68880238c$ and gives a post-docking lower bound of 0.02484664 yr per exterior transfer. The choice of standard and the precision with which different forges realize it are separate design parameters.

**Operating margin.** Use proper age since docking as a label at every port. Each passive throat preserves that label. For a nontrivial exterior flight let $D$ and $\Delta t$ be spatial distance and time difference to the receiving port evaluated at *equal age*. Its extra proper age $h'$ before intercept obeys $(\gamma_j+|\gamma_j\mathbf u_j|)h'\ge D-\Delta t$ while $D>\Delta t$. This follows by applying the future-cone inequality and the reverse triangle inequality to the receiver displacement. For ports in one relay, test their actual separations. For distinct relays, minimize the distance between their linearly moving equal-age centres over the operating period, subtract the two port radii, and bound the time skew by $T|\gamma_j-\gamma_i|$. This includes direct interstellar light paths as well as local transfers.

For another 8,332 yr of proper age after opening, these bounds give each trunk $e$ a positive allowance $h_e$ from the smaller of its two exit allowances. At zero residual, every three-transfer circuit gains at least **0.07454209 yr**. Each link may independently acquire a reciprocal calibration offset in the open interval $(-h_e,h_e)$ in proper years. Summing the remaining positive gains still certifies *every reduced circuit* over that operating period. These sufficient per-link allowances measure clock offsets in proper years. The frame-tolerance budgets above measure velocity errors at commissioning in km/s.

## Relay engineering

The standard 1,382 AU centre spacing corresponds to 0.021853 ly. In the setting's isotropic, equal-mass geometric estimate, a 327 AU transition region intercepts a fraction $327^2/(4d^2)$ at separation $d$ in AU. A released fraction 0.70 and an incident threshold 0.01 give $d=327\sqrt{70}/2\simeq1,368$ AU. Rounding the threshold sky fraction to 0.014 gives 1,382 AU. These parameters belong to the Nexus design. Simulations of a perturbed Ellis solution report a final black-hole mass in units of its throat scale, which has a different meaning from a universal radiated fraction of a transported mouth's rest energy. [The Wormhole Nexus, design notes](https://www.orionsarm.com/eg-article/48fba16bdae54) · [Shinkai & Hayward (2002)](https://arxiv.org/abs/gr-qc/0205041)

**Finite relays and Footnote [2].** Give each mouth an exclusion sphere of radius $r=691$ AU. With bulk FCC packing fraction $k=\pi/(3\sqrt2)$, the equation $N(4\pi r^3/3)=k(4\pi R^3/3)$ gives $R=(N/k)^{1/3}r$. For 301 mouths this is 0.08094 ly. For 425 mouths (300 feeder gates plus 125 trunks) it is 0.09080 ly. In a sphere of radius 0.1 ly the raw volume ratio is 766.6, often rounded to 768. Applying the bulk fraction gives about **567–568 exclusion spheres**. A finite spherical boundary cuts lattice cells, so the bulk estimate alone cannot certify a placement of that many complete spheres. [The Wormhole Nexus, Footnote 2](https://www.orionsarm.com/eg-article/48fba16bdae54)

**Transfer time.** A rest-to-rest flight over distance $d$, accelerating at constant proper magnitude $a$ and reversing the thrust at halfway, takes exterior time $\sqrt{d^2+4d/a}$ in units $c=1$. The mean distance of two independent points uniformly distributed in a ball is $36R/35$ and the maximum is $2R$. The table evaluates travel time *at those distances*. An average over times would also have to average the nonlinear travel-time function. Actual mouth layouts and traffic weights determine the operational mean.

| Cluster radius | Distance | At $10g$ | At $5g$ |
|---|---:|---:|---:|
| 0.08 ly | 0.08229 ly (mean distance) | 71.8 d | 97.0 d |
| 0.08 ly | 0.16000 ly (diameter) | 108.1 d | 141.3 d |
| 0.09 ly | 0.09257 ly (mean distance) | 77.0 d | 103.5 d |
| 0.09 ly | 0.18000 ly (diameter) | 116.7 d | 151.4 d |

The 141-day value sometimes given for the $5g$ super-relay diameter belongs to the smaller 0.08 ly sphere. The 65-day $10g$ transfer corresponds to a chord of approximately 4,400 AU, as in *The High Road*. For a linelayer towing $10^{12}$ metric tonnes, the load in the instantaneous rest frame at $2.3g$ is $10^{15}\times2.3\times9.80665=2.26\times10^{16}$ N, about 22.6 times the published $10^{15}$ N figure for the tow cable. [The High Road](https://www.orionsarm.com/eg-article/58b55a11cbb93) · [Linelayer](https://www.orionsarm.com/eg-article/4b1645da51e3d)
