# Chronology Conditions for Relativistic Wormhole Networks

This document solves the first problem in [`START.md`](START.md):

> *State the condition exactly: for a graph of mouths with clock offsets and separations, when is there a closed timelike path. Then check both Orion's Arm claims against it.*

We do not shrink the problem to mouths at rest in one inertial frame. Part I states and proves the exact conditions for moving and accelerating mouth worldlines in $(1+3)$-dimensional Minkowski space—covering both finite mouth lifetimes and eternal worldlines—proves that every closed timelike path reduces to a simple cycle on the set of mouths without assuming staticity or additive weights, demonstrates why instantaneous equal-time snapshots fail in both directions under Lorentz boosts, and specializes to stationary networks where linear-programming duality and Lipschitz extension characterize the existence of a global spacelike foliation (*Nexus Foliation*). Part II gives concrete data structures, algorithmic complexities, and numerical/physical failure modes. Part III audits both Orion's Arm claims and their supporting quantitative claims against primary sources.

Core continuous real-valued Minkowski worldline, return-map, stationary soundness + Bellman–Ford/Karp completeness (`LipschitzOnWith.extend_real`), Lorentz threshold, Getchell counterexample, moving-galaxy holonomy, and griefing theorems are machine-checked in Lean `4.36.0` + Mathlib in [`lean/`](lean/) (with the earlier `Init`-only discrete prototype retained in [`proofs/Chronology.lean`](proofs/Chronology.lean)), accompanied by [`GETCHELL_V2.md`](GETCHELL_V2.md), [`FIFO_COMPLEXITY.md`](FIFO_COMPLEXITY.md), cross-family derivations in [`reviews/`](reviews/), and executable solvers in [`src/`](src/).

---

## Part I. Exact Conditions for Closed Timelike and Causal Paths

Work in $(1+3)$-dimensional Minkowski spacetime $\mathbb{R}^{1,3} = \{(t, \mathbf{x}) : t \in \mathbb{R},\, \mathbf{x} \in \mathbb{R}^3\}$ with units $c = 1$ and metric signature $(-, +, +, +)$:
$$\eta(u, v) = -u^0 v^0 + \mathbf{u} \cdot \mathbf{v}.$$
For events $p = (p^0, \mathbf{p})$ and $q = (q^0, \mathbf{q})$ in $\mathbb{R}^{1,3}$:
- **Chronological precedence** ($p \ll q$, connected by a smooth future-directed timelike curve in $\mathbb{R}^{1,3}$):
  $$q^0 - p^0 > \|\mathbf{q} - \mathbf{p}\|.$$
- **Causal precedence** ($p \prec q$, connected by a smooth future-directed non-constant causal curve in $\mathbb{R}^{1,3}$):
  $$q^0 - p^0 \ge \|\mathbf{q} - \mathbf{p}\| \quad \text{and} \quad q \ne p$$
  (write $p \preceq q$ when $p \prec q$ or $p = q$).
Both relations are transitive and invariant under the orthochronous Poincaré group $\mathrm{ISO}^+(1,3)$, and $\ll$ is open in $\mathbb{R}^{1,3} \times \mathbb{R}^{1,3}$.

### 1. General Network of Moving Mouths (Worldline Formulation)

A **wormhole network** $\mathcal{N} = (\mathcal{M}, \{\gamma_m, I_m\}_{m \in \mathcal{M}}, E_{\mathrm{wh}}, \{J_e, \phi_e\}_{e \in E_{\mathrm{wh}}})$ in Minkowski space consists of:

1. A finite set $\mathcal{M}$ of **mouths**. Each mouth $m \in \mathcal{M}$ traces a smooth future-directed timelike worldline $\gamma_m : I_m \to \mathbb{R}^{1,3}$ parameterized by its internal proper time $\tau \in I_m \subseteq \mathbb{R}$ ($I_m$ an interval):
   $$\eta(\dot{\gamma}_m(\tau), \dot{\gamma}_m(\tau)) = -1, \qquad \dot{\gamma}_m^0(\tau) > 0.$$
   When $I_m = \mathbb{R}$ and $\sup_{\tau \in \mathbb{R}} \|\dot{\mathbf{x}}_m(\tau)\| / \dot{t}_m(\tau) \le v_{\max} < 1$, we say $\gamma_m$ is **complete and uniformly subluminal** (this excludes hyperbolic Rindler trajectories $x = \sqrt{1 + t^2}$ whose asymptotic speed approaches $1$ and whose past misses future light cones). Physical mouths of positive radius have disjoint worldlines separated by positive clearance ($\inf_{\tau, \tau'} \|\gamma_u(\tau) - \gamma_v(\tau')\|_{\mathbb{R}^4} > 0$ for $u \ne v$); co-located idealized point-station limits are addressed explicitly below.

2. A finite set $E_{\mathrm{wh}}$ of **directed traversable throats**, each with source mouth $\mathrm{src}(e) = u \in \mathcal{M}$, target mouth $\mathrm{dst}(e) = v \in \mathcal{M}$ ($u \ne v$), an **operating proper-time window** $J_e \subseteq I_u$, and a smooth strictly increasing **proper-time transfer map** $\phi_e : J_e \to I_v$: entering $u$ at $\tau \in J_e$ exits $v$ at event $\gamma_v(\phi_e(\tau))$.
   - For a reciprocal bidirectional wormhole pairing $\{u, v\}$ with internal proper-clock offset $\delta_{u \to v} = -\delta_{v \to u} \in \mathbb{R}$ ($\delta = 0$ if synchronized at joint creation) and minimum proper throat transit delay $\eta_e \ge 0$:
     $$\phi_{u \to v}(\tau) = \tau + \delta_{u \to v} + \eta_{u \to v}, \qquad \phi_{v \to u}(\tau) = \tau - \delta_{u \to v} + \eta_{v \to u}.$$

Because ambient $\mathbb{R}^{1,3}$ is stably causal ($t$ strictly increases along every future-directed causal curve in $\mathbb{R}^{1,3}$), no closed causal curve lies wholly in ambient space. Every closed timelike or causal itinerary in the network alternates $k \ge 1$ throat traversals $e_1, \dots, e_k \in E_{\mathrm{wh}}$ with $k$ future-directed ambient legs in $\mathbb{R}^{1,3}$.

#### 1.1 Exact Finite-Lifetime Condition vs. Earliest-Arrival Operator Equivalence

When mouths have **bounded lifetimes** or finite operating windows $J_e \subsetneq \mathbb{R}$ (for instance, created at a Weylforge at $\tau = 0$ or collapsed at $\tau_{\mathrm{end}}$), the infimum of arrival times on a target mouth can hit an excluded birth endpoint where $\phi_{\text{next}}$ is undefined even when a later interior wait closes a genuine timelike loop. The exact condition at full generality quantifies over **actual entry proper times**:

**Theorem 1A (Exact Condition for General Lifetimes and Operating Windows).**
1. **Closed Timelike Itinerary (CTC):** *A closed timelike itinerary exists in $\mathcal{N}$ if and only if there exist $k \ge 1$, directed throats $e_1 = (u_1 \to v_1), \dots, e_k = (u_k \to v_k) \in E_{\mathrm{wh}}$, and entry proper times $\tau_i \in J_{e_i}$ ($1 \le i \le k$, with $\tau_{k+1} := \tau_1$, $u_{k+1} := u_1$) such that*
   $$\gamma_{v_i}(\phi_{e_i}(\tau_i)) \ll \gamma_{u_{i+1}}(\tau_{i+1}) \qquad \forall i \in \{1, \dots, k\}.$$
2. **Closed Causal Itinerary:** *Replacing $\ll$ by $\preceq$, a nontrivial closed causal itinerary exists if and only if there exist $(e_i, \tau_i)_{i=1}^k$ with $\gamma_{v_i}(\phi_{e_i}(\tau_i)) \preceq \gamma_{u_{i+1}}(\tau_{i+1})$ for all $i$ that does not collapse to a constant point in the spacetime quotient (in particular, for a matching of reciprocal zero-delay wormholes at pairwise disjoint worldlines, iff there exists a **cyclically reduced** sequence—no $e_{i+1} = e_i^{-1}$—satisfying $\preceq$ on every leg).*

> **Algorithmic realization on bounded windows (Interval Propagation):** Because $\gamma_m$ and $\phi_e$ are strictly causal-monotone, the set of attainable arrival proper times on $J_{e_{i+1}}$ from a single seed $(e_1, \tau_1)$ is always an **upper sub-interval** of $J_{e_{i+1}}$ (if $J_e$ is an interval), represented solely by its lower cut $(a_{i+1}, \text{open/closed})$. Propagating that lower cut (clamped upward into $J_{e_{i+1}}$ whenever an arrival precedes throat opening!) decides reachability from $\tau_1$ exactly without losing interior-wait witnesses.

When every mouth worldline is **complete and uniformly subluminal** ($I_m = J_e = \mathbb{R}$, $|\mathbf{v}_m| \le v_{\max} < 1$), the upper intervals never clip against endpoints, and the problem reduces to a point-to-point monotone operator:
$$T_u(p) := \inf \{ \tau' \in \mathbb{R} : t_u(\tau') - p^0 \ge \|\mathbf{x}_u(\tau') - \mathbf{p}\| \}.$$

**Lemma 1 (Uniqueness, Continuity, Causal Monotonicity, and Closed Form of $T_u$).**
*Let $\gamma_u : \mathbb{R} \to \mathbb{R}^{1,3}$ be complete and uniformly subluminal ($|\mathbf{v}_u| \le v_{\max} < 1$), and put $h := \sqrt{(1 - v_{\max})/(1 + v_{\max})} > 0$. Then:*

1. *For every $p \in \mathbb{R}^{1,3}$ and every $a < b$, the function $f_p(\tau') := (t_u(\tau') - p^0) - \|\mathbf{x}_u(\tau') - \mathbf{p}\|$ satisfies the reverse-triangle-inequality growth bound*
   $$f_p(b) - f_p(a) \ge \int_a^b \big(\dot{t}_u(s) - \|\dot{\mathbf{x}}_u(s)\|\big)\, ds \ge h (b - a) > 0.$$
   *Hence $f_p$ is continuous, strictly increasing, coercive ($\lim_{\tau' \to \pm\infty} f_p(\tau') = \pm\infty$), and has a **unique** zero $\tau'_* = T_u(p) \in \mathbb{R}$.*
2. *For all $\tau' \in \mathbb{R}$: $p \ll \gamma_u(\tau') \iff \tau' > T_u(p)$, and $p \preceq \gamma_u(\tau') \iff \tau' \ge T_u(p)$.*
3. *$T_u : \mathbb{R}^{1,3} \to \mathbb{R}$ is Lipschitz-continuous ($|T_u(p) - T_u(q)| \le (|p^0 - q^0| + \|\mathbf{p} - \mathbf{q}\|) / h$) and causally monotone ($p \ll q \implies T_u(p) < T_u(q)$; $p \preceq q \implies T_u(p) \le T_u(q)$). In particular, $T_{v \to u}(\tau) := T_u(\gamma_v(\tau))$ is continuous and strictly increasing in $\tau$.*
4. *If $\gamma_u(\tau') = p_{u,0} + w_u \tau'$ is **inertial** with 4-velocity $w_u = (\gamma_u, \gamma_u \mathbf{v}_u)$ ($\eta(w_u, w_u) = -1$), let $\Delta := p - p_{u,0}$. Then $D := \eta(w_u, \Delta)^2 + \eta(\Delta, \Delta) \ge 0$ for all $\Delta \in \mathbb{R}^{1,3}$, and*
   $$T_u(p) = -\eta(w_u, \Delta) + \sqrt{\eta(w_u, \Delta)^2 + \eta(\Delta, \Delta)}.$$

**Theorem 1B (Return-Map Equivalence for Complete Uniformly Subluminal Worldlines).**
*Assume $I_m = J_e = \mathbb{R}$ and $|\mathbf{v}_m| \le v_{\max} < 1$ for all $m, e$. For a cycle $C = (e_1, \dots, e_k)$, set $F_C := T_{v_k \to u_1} \circ \phi_{e_k} \circ \cdots \circ T_{v_1 \to u_2} \circ \phi_{e_1}$.*
1. *A closed timelike itinerary exists on $C$ starting at $\tau_1$ if and only if $F_C(\tau_1) < \tau_1$.*
2. *For a reciprocal zero-delay matching of disjoint mouths, a nontrivial closed causal itinerary exists on a cyclically reduced cycle $C$ starting at $\tau_1$ if and only if $F_C(\tau_1) \le \tau_1$ (with equality **attained** at $\tau_1$; note that $\inf_{\tau_1} (F_C(\tau_1) - \tau_1) = 0$ without attainment—e.g. $\phi(s) = s - 1 + (1 + e^s)^{-1}$ across unit distance—has $F_C(s) > s$ everywhere and contains no closed causal curve).*

#### 1.2 Universal Simple-Cycle Reduction for Moving Mouths

Around moving mouths, transit durations are nonlinear functions of arrival proper time rather than additive constants. Nevertheless, minimal CTC witnesses **never** wind multiple times around any mouth, even with bounded mouth lifetimes:

**Theorem 2 (Simple-Cycle Reduction Without Staticity — machine-checked in [`proofs/Chronology.lean`](proofs/Chronology.lean)).**
*In any wormhole network $\mathcal{N}$ (with arbitrary subluminal worldlines and arbitrary operating windows $J_e \subseteq I_u$), a closed timelike itinerary exists if and only if there exists a **simple** closed timelike itinerary visiting **pairwise-distinct** entry mouths $u_1, \dots, u_k \in \mathcal{M}$ ($1 \le k \le |\mathcal{M}|$, $u_i \ne u_j$ for $i \ne j$).*

*Proof.* Take a closed timelike itinerary $(e_1, \tau_1), \dots, (e_k, \tau_k)$ of minimal length $k \ge 1$. Suppose $u_i = u_j =: m$ for some $1 \le i < j \le k$. Both $\tau_i, \tau_j \in I_m$ exist on $\gamma_m$:
- If $\tau_j \le \tau_i$: the step preceding $j$ satisfies $p_{j-1} = \gamma_{v_{j-1}}(\phi_{e_{j-1}}(\tau_{j-1})) \ll \gamma_m(\tau_j) \preceq \gamma_m(\tau_i)$, so $p_{j-1} \ll \gamma_m(\tau_i)$ by transitivity of $\ll$ against $\preceq$, and the inner sub-loop $(e_i, \tau_i), \dots, (e_{j-1}, \tau_{j-1})$ of length $j - i < k$ is already a valid closed timelike itinerary in $J_e \subseteq I$.
- If $\tau_i < \tau_j$: symmetrically, $p_{i-1} \ll \gamma_m(\tau_i) \ll \gamma_m(\tau_j)$, so the complementary arc $(e_j, \tau_j), \dots, (e_k, \tau_k), (e_1, \tau_1), \dots, (e_{i-1}, \tau_{i-1})$ of length $k - (j - i) < k$ closes at $(m, \tau_j)$.
Both cases contradict minimality of $k$; hence all entry mouths are distinct and $k \le |\mathcal{M}|$. $\square$

> **Remark on fixed seeds vs. global existence:** Theorem 2 bounds the global witness length by $|\mathcal{M}|$ at *some* seed $\tau^*$ on the reduced loop. If one instead pins a fixed starting event at $x = 0$ far from a remote 1-throat time machine at $x \in [100, 101]$ with shift $-2$ (net $-1$ per lap), commuting $x = 0 \rightsquigarrow 101$ and back costs $\approx 200$ while each lap at $[100, 101]$ gains $1$, so a closed timelike trip **through $(0, 0)$** must traverse the remote gate $> 200 \gg |\mathcal{M}|$ times—even though the remote gate itself already witnesses $F_C(\tau^*) < \tau^*$ in $k = 1 \le |\mathcal{M}|$ hop!

#### 1.3 Why Equal-Time Snapshots Fail Under Lorentz Boosts

Evaluating $|\Delta t| < \|\mathbf{x}_v(t) - \mathbf{x}_u(t)\|$ on a single coordinate-time slice $t = \text{const}$ fails in **both** directions when mouths move:

1. **False Positive on a Single Safe Comoving Wormhole (`lean/Nexus/Kinematics.lean: snapshot_thresholds` & `KinematicCycles.lean: comoving_no_ctc` prove the general $\beta \in (0,1)$ thresholds and absence of CTCs; `Chronology.lean` checks $\beta = 4/5$):**
   Let mouths $A, B$ sit at rest in $\mathcal{F}'$ at $\mathbf{0}$ and $(L', 0, 0)$ with $\Delta t' = 0$ ($F_C(\tau) = \tau + L' > \tau$, completely CTC-free). Boost to frame $\mathcal{F}$ where both move at $+v \hat{\mathbf{x}}$ ($\gamma = (1 - v^2)^{-1/2}$):
   $$\gamma_A(\tau) = (\gamma \tau,\, \gamma v \tau, 0, 0), \qquad \gamma_B(\tau) = (\gamma(\tau + v L'),\, \gamma(L' + v \tau), 0, 0).$$
   At fixed $t$ in $\mathcal{F}$, the Lorentz-contracted mouth separation is $d_{\mathrm{snap}} = L' / \gamma$. Meanwhile:
   - The equal-$\tau$ coordinate-time jump $|\Delta t_{\mathrm{wh}}| = \gamma v L'$ exceeds $d_{\mathrm{snap}}$ whenever $\gamma^2 v > 1 \iff v > \frac{\sqrt{5}-1}{2} \approx 0.6180c$.
   - Even the equal-$t$ clock-reading difference $|\tau_B(t) - \tau_A(t)| = v L'$ exceeds $d_{\mathrm{snap}}$ whenever $\gamma v > 1 \iff v > 1/\sqrt{2} \approx 0.7071c$.
   Exact light-cone pursuit gives $(\tau' - \tau)\gamma(1 - v) = \gamma L'(1 - v) \implies \tau' - \tau = L' > 0$ for all $|v| < 1$.

2. **False Negative on Two Zero-Offset Wormholes in Relative Motion (Relativistic Roman Ring / Ansible Trilemma):**
   Place static mouths $A_1(0, 0), B_1(L, 0)$ in $\mathcal{F}$ with $\Delta t_1 = 0$ in $\mathcal{F}$, and moving mouths $A_2(vt, \ell), B_2(L + vt, \ell)$ (so rest separation in $\mathcal{F}'$ is $L' = \gamma L$) synchronized to $\Delta t'_2 = 0$ in their **own** comoving frame $\mathcal{F}'$. Neither pair ever underwent twin-paradox differential aging; each has zero clock offset in its own rest frame. Yet in $\mathcal{F}$, $B_2 \to A_2$ jumps backward in $t$ by $J = \gamma^2 v L$. Entering $B_2$ at coordinate time $t = h$, the 2-throat circuit $A_1 \to B_1 \rightsquigarrow B_2 \to A_2 \rightsquigarrow A_1$ has minimum elapsed coordinate time
   $$-J + \sqrt{\ell^2 + v^2 h^2} + \sqrt{\ell^2 + v^2(h - J)^2},$$
   minimized at $h = J/2$ with value $-\gamma^2 v L + 2\sqrt{\ell^2 + \frac{1}{4}\gamma^4 v^4 L^2} < 0 \iff \mathbf{\gamma v L > 2\ell}$.

---

### 2. Stationary Mouths in a Common Inertial Frame & Foliation Duality

Suppose all mouths $m \in \mathcal{M}$ are eternal ($I_m = \mathbb{R}$) and stationary at $\mathbf{x}_m \in \mathbb{R}^3$ in a common inertial frame $\mathcal{F}$ with clock zero-points $t_m(\tau) = \tau + b_m$, so each throat $e = (u \to v) \in E_{\mathrm{wh}}$ produces a constant coordinate-time jump
$$\Delta t(e) := t_v(\phi_e(\tau)) - t_u(\tau) = (b_v - b_u) + \delta_{u \to v} + \eta_e.$$
Here $F_C(t_1) = t_1 + W(C)$ with additive cycle weight
$$W(C) := \sum_{i=1}^k \Big( \Delta t(u_i \to v_i) + \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\| \Big) \qquad (u_{k+1} := u_1).$$

**Theorem 3 (Static CTC, Null-Cycle Boundary, and Nexus Foliation Equivalence).**
*Let $\mathcal{N}$ be a finite eternal stationary wormhole network in $\mathcal{F}$.*

1. **Closed Timelike Curve Condition:** *Suppose every reciprocal pair satisfies $\Delta t(u \to v) + \Delta t(v \to u) \ge 0$. A closed timelike itinerary exists if and only if there is a simple cycle $C = (e_1, \dots, e_k)$ ($1 \le k \le |\mathcal{M}|$) with*
   $$W(C) < 0.$$

2. **Nexus Foliation Equivalence (Reciprocal Zero-Delay Matching at Distinct Sites):**
   *Assume $|\mathcal{M}| \ge 2$, distinct mouths occupy distinct points ($\mathbf{x}_u \ne \mathbf{x}_v$ for $u \ne v$), and $E_{\mathrm{wh}}$ is a matching of reciprocal zero-delay pairs ($\Delta t(v \to u) = -\Delta t(u \to v)$, each mouth incident to one wormhole). Call a cycle $C = (e_1, \dots, e_k)$ **reduced** if $e_{i+1} \ne e_i^{-1}$ for all $i \pmod k$. Then the following four conditions are equivalent:*
   - *(a) Neither closed timelike curves nor nontrivial closed null itineraries exist: $W(C) > 0$ for every reduced non-empty cycle $C$.*
   - *(b) Every simple reduced cycle ($1 \le k \le |\mathcal{M}|$) satisfies $W(C) > 0$.*
   - *(c) Define the **criticality ratio***
     $$\kappa^* := \max_{C \text{ reduced simple}} \frac{\sum_{i=1}^k (-\Delta t(u_i \to v_i))}{\sum_{i=1}^k \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\|} \in [0, \infty).$$
     *Then $\kappa^* < 1$, and there exist mouth potentials $\psi : \mathcal{M} \to \mathbb{R}$ achieving the exact Lipschitz constant $\kappa^*$:*
     $$\psi(v) - \psi(u) = \Delta t(u \to v) \quad \forall (u \to v) \in E_{\mathrm{wh}}, \qquad |\psi(w) - \psi(v)| \le \kappa^* \|\mathbf{x}_w - \mathbf{x}_v\| \quad \forall v, w \in \mathcal{M}.$$
   - *(d) For every $\kappa \in (\kappa^*, 1)$, there exists a smooth ($C^\infty$) **everywhere-spacelike global time function** $T(t, \mathbf{x}) = t - \Psi(\mathbf{x})$ on $\mathbb{R}^{1,3}$ with $\|\nabla \Psi\|_\infty \le \kappa < 1$ such that every wormhole preserves $T$:*
     $$T(t + \Delta t(u \to v),\, \mathbf{x}_v) = T(t,\, \mathbf{x}_u) \qquad \forall (u \to v) \in E_{\mathrm{wh}},\, \forall t \in \mathbb{R}.$$

> **Sharpness at $\kappa^*$ (Lipschitz minimum vs. $C^1$ infimum):** The McShane–Whitney extension $\Psi_0(\mathbf{x}) := \max_{m \in \mathcal{M}} (\psi(m) - \kappa^* \|\mathbf{x} - \mathbf{x}_m\|)$ attains the exact Lipschitz constant $\kappa^*$ globally (`Chronology.lean: mcshane_interpolates`, `mcshane_lipschitz`). However, **no differentiable ($C^1$) exact interpolant need attain $\kappa^*$** (save when $\kappa^* = 0$): on the unit square $A(0,0), B(1,0), C(1,1), D(0,1)$ with throats $A \to B$ and $C \to D$ both of shift $s \in (0, 1)$, the unique slope-$s$ values are $\psi = (0, s, 0, s)$, forcing directional slopes $+s$ along both $+\hat{\mathbf{x}}$ and $+\hat{\mathbf{y}}$ at $A$ so $\|\nabla \Psi(A)\| \ge \sqrt{2}\, s > s = \kappa^*$ for every $C^1$ interpolant! Convolving $\Psi_0$ with a smooth mollifier $\rho_\varepsilon$ ($\|\Psi_\varepsilon - \Psi_0\|_\infty \le \kappa^* \varepsilon$, $\|\nabla \Psi_\varepsilon\|_\infty \le \kappa^*$) and adding disjoint scalar bump corrections $\sum_m (\psi(m) - \Psi_\varepsilon(\mathbf{x}_m)) \chi((\mathbf{x} - \mathbf{x}_m)/R)$ ($R = \frac{1}{3}\min_{u \ne v}\|\mathbf{x}_u - \mathbf{x}_v\|$) achieves $\|\nabla \Psi\|_\infty \le \kappa^* + C_\chi \kappa^* \varepsilon / R < \kappa$ for every $\kappa \in (\kappa^*, 1)$, proving $\inf_{\Psi \in C^\infty} \|\nabla \Psi\|_\infty = \kappa^*$. At $\kappa^* = 1$ a closed null itinerary exists ($W(C) = 0$) while no CTC exists; at $\kappa^* > 1$ a strict CTC exists.

---

## Part II. Data Structures, Algorithmic Costs, and Failure Modes

1. **Stationary Mouth & Relay Solvers ([`src/static_net.rs`](src/static_net.rs)):**
   - **Representation:** Contiguous `Vec<MouthStatic>` ($M$ mouths; ~48–64 bytes/mouth, $\sim 5\text{ MB}$ at $M = 10^5$) and `Vec<ThroatStatic>` ($E$ directed throats), computing Euclidean distances $\|\mathbf{x}_{u'} - \mathbf{x}_v\|$ on demand instead of materializing $O(M^2)$ ambient edges.
   - **CTC & Null-Cycle Detection:** On the $E$-state throat-transition digraph (entry-time labels `dist[e]` with transition cost $\Delta t(e) + \|\mathbf{x}_{u'} - \mathbf{x}_v\|$, omitting zero-delay immediate inverses $e' = e^{-1}$), each dense Bellman–Ford pass performs $O(E^2)$ evaluations ($O(E^3)$ worst-case over $E$ passes; early-exit on convergence). Once strict negative cycles are ruled out, feasible potentials `dist` give non-negative reduced costs $\tilde{w}(e, e') = \mathrm{dist}[e] + w(e, e') - \mathrm{dist}[e'] \ge 0$, and 3-color DFS on the tight subgraph ($\tilde{w} \le \text{tol}$) detects genuine $W(C) = 0$ null cycles in $O(E^2)$ time.
   - **Foliation Synthesis & Verification:** Binary search on $\kappa \in [0, 1)$ ($b$ bits $\implies O(b \cdot M^3)$ via $M$-vertex difference constraints) outputs a `FoliationCertificate { mouth_potential, kappa }`, independently checkable in $O(M^2)$ time. On relay-clustered topologies ($R$ centers, $7,875$ links on $K_{126}$), tree-potential integration checks all $E - R + 1 = 7,750$ fundamental-cycle holonomies plus $\binom{R}{2}$ chord slopes in $O(E + R^2)$ ($\approx 1.6 \times 10^4$ operations, $< 1\text{ ms}$), subject to explicit two-sided intra-relay mouth bounds $s_r \le d_{\text{local}} \le 2\rho_r$.

2. **Moving-Mouth Worldline & FIFO Scanners ([`src/worldline_net.rs`](src/worldline_net.rs), [`src/fifo.rs`](src/fifo.rs), [`FIFO_COMPLEXITY.md`](FIFO_COMPLEXITY.md)):**
   - **Representation & Rindler Enclosures:** Each mouth stores sorted `Vec<WorldlineSegment>` supporting both inertial cruises and constant-proper-acceleration Rindler hyperbolas enclosed in IEEE Std 1788.1 intervals (`Interval`, `IntervalEvent`; arithmetic from the `maryada` crate, tightest for $+,-,\times,\div,\sqrt{\ }$ on native and `wasm32` alike); `WorldlineNetwork::scan_fifo` propagates arrival intervals across $1 \dots |\mathcal{M}|$ layers without any hop-count cap, distinguishing certified clearance, witnessed returns, and unresolved grazing windows.
   - **1+1D FIFO Semiring & Certified Monotone Pruning:** In 1+1D null coordinates ($u = t-x, v = t+x$), inertial mouths induce piecewise-affine arrival bijections whose compositions can have $n^{\Omega(\log n)}$ path-switch breakpoints even on physical reciprocal zero-offset networks ([`FIFO_COMPLEXITY.md`](FIFO_COMPLEXITY.md) Theorem A), yet concavity between reverse-projected primitive cuts decides bounded-hop horizons in polynomial time without constructing the profile ([`src/fifo.rs`](src/fifo.rs)). On individual cycles in 1+3D, strict monotonicity gives $\min_{\tau \in [a, b]} (F_C(\tau) - \tau) \ge F_C(a) - b$ (`Nexus.MovingNetwork.Route.prune_interval`).

3. **Numerical Failure Modes Near the Light Cone ([`src/spacetime.rs`](src/spacetime.rs)):**
   - The rest-frame squared distance $D = \eta(w_u, \Delta)^2 + \eta(\Delta, \Delta)$ satisfies the exact vector sum-of-squares identity
     $$D = \|\mathbf{r}\|^2 + \gamma_u^2 (\mathbf{v}_u \cdot \mathbf{r})^2, \qquad \mathbf{r} := \Delta \mathbf{x} - \mathbf{v}_u \Delta t,$$
     guaranteeing $D \ge 0$ in IEEE-754 arithmetic (whereas naive $\gamma_u^2(\Delta t - \mathbf{v}_u \cdot \Delta\mathbf{x})^2 - \Delta t^2 + \|\Delta\mathbf{x}\|^2$ can round to $< 0$ and `NaN` at null events!). Note that input subtraction inside $\mathbf{r} = \Delta\mathbf{x} - \mathbf{v}_u \Delta t$ is still conditioned on the accuracy of $(\Delta t, \Delta\mathbf{x})$ (e.g., if $\Delta\mathbf{x} = (2^{29}, 1, 0)$, computing $\|\Delta\mathbf{x}\|$ via unsplit squares loses the $+1$ before subtraction; pairing $\Delta t$ against $\max_k |\Delta x_k|$ via $(|\Delta x_k| - \Delta t)(|\Delta x_k| + \Delta t) + \sum_{j \ne k} \Delta x_j^2$ preserves transverse offsets in the outer rationalization $\eta(\Delta, \Delta) / (\sqrt{D} - A)$ when $A = -\eta(w_u, \Delta) < 0$).

4. **Physical Failure Modes — Asymmetric Jacobi/Chebyshev Suppression vs. Chronodynamic Collapse ([`src/chronodynamics.rs`](src/chronodynamics.rs), [`reviews/`](reviews/)):**
   - Generalizing Visser (1993, `hep-th/9303023` Eq. 16) and Visser (1997, `gr-qc/9702043` & `gr-qc/9702041`) to an arbitrary $N$-throat radial cycle with leg lengths $\ell_i$ and spherical thin-shell throat radii $R_i$ ($M_k = K_k P_{k-1} \cdots K_{k+1} P_k$, $B_k = (M_k)_{12}$, $\chi = \frac{1}{2}\operatorname{tr} M_k$) yields the exact $n$-winding Hadamard amplitude $\sqrt{\Delta_{k,n}} = \frac{n L}{B_k U_{n-1}(\chi)} \sim \frac{L \prod_{j \ne k} R_j}{2^{N-1} \prod_{i=1}^N \ell_i}$ ($n = 1$, $\ell_i \gg R_j$). Because pass 1 omits the pinned throat's own lens $R_k$ while exotic curvature support scales as $T_{\text{support},k} \sim \hbar / (\ell_P^2 R_k^2)$, the Hadamard stress-to-support ratio scales linearly with $+R_k$ (**larger** throats reach that stress crossover first on the same long-leg cycle). The amplitude is $\sqrt{\Delta}$ with one factor $R/2\ell$ per defocusing: Kim & Thorne (1991) Eqs. (5), (24), (48), (64) and Visser 1993 Eq. 16 agree, where Visser 1997 prints $\Delta$ in Eqs. 1 and 8–10.
   - **What the papers decide and what this repository adds.** Kim & Thorne and Hawking both judge back-reaction by the integrated metric perturbation, $\delta g \sim \sqrt{\Delta}\,\ell_P^2/(D\,\Delta t)$ (Kim & Thorne Eq. 9c; $\sigma = s^2/2 \sim D\,\Delta t$ by Eq. 6a), and differ only on where the divergence stops. Kim & Thorne stop at $\Delta t \sim \ell_P$ *in the rest frame of a mouth* (Sec. II E–F), giving $\delta g \sim \sqrt{\Delta}\,\ell_P/D$ ($10^{-35}$ for one wormhole with $D = 1\text{ m}$, their Eq. 13). Hawking (1992, Sec. VI) replies that the cutoff must be invariant, $D\,\Delta t \sim \ell_P^2$, giving $\delta g \sim \sqrt{\Delta}$, which is of order one for a single wormhole. The cutoff used here, $s = N\ell_P$, is Visser's (1997) invariant reliability horizon $\sqrt{\ell^2 - T^2} = \ell_P$ per cell: it is of Hawking's kind, not Kim & Thorne's. The index $\mathcal{D}_k = K\sqrt{\Delta_k}\,\ell_P^2 R_k^2/s^4$ (stress scalar against exotic support) and the rule that $\mathcal{D}_k = 1$ pinches the throat appear in none of these papers; they are this repository's constitutive model, and $\mathcal{D}_k$ depends on which component of Visser's tensor $\eta^{\mu\nu} - 4t^\mu t^\nu$ is compared. On the macroscopic interstellar ring ($N = 10$, $R = 100\text{ m}$, $\ell = 1\text{ ly}$; `interstellar_ring_reaches_winding_boundary_with_weak_backreaction` pins every entry):

     | cutoff | $s$ | $\delta g$ | $\mathcal{D}_k$, invariant scalar | $\mathcal{D}_k$, mouth-frame energy density |
     |---|---|---|---|---|
     | Kim & Thorne, $\Delta t = \ell_P$ at the mouth | $\sqrt{2L\ell_P} = 1.75 \times 10^{-9}\text{ m}$ | $5.5 \times 10^{-180}$ | $\sim 10^{-158}$ | $< 10^{-100}$ |
     | Visser / Hawking, invariant $s = N\ell_P$ | $1.6 \times 10^{-34}\text{ m}$ | $6.4 \times 10^{-130}$ | $1.23 \times 10^{-58}$ | $1.7 \times 10^{44}$ |

     So the metric perturbation stays negligible down to either cutoff, and the ring reaches the reliability horizon without semiclassical back-reaction in the sense both papers use. The local stress comparison does not give one answer: the invariant scalar stays $10^{58}$ below the support, while the energy density seen by the throat's own support (larger by $1 + 4T^2/s^2$, the frame dependence Kim & Thorne's Eq. 8 shows as $1/(D\,\Delta t^3)$) passes it at $s \approx 4 \times 10^{-27}\text{ m}$, inside the invariantly reliable region and far beyond Kim & Thorne's cutoff. Kim & Thorne meet the same situation for one wormhole (energy density $\ell_P/D$ of the Planck density, Eq. 14) and argue from the integrated mass transfer $\Delta M \sim (b/D)\,b/G$ (Eq. 15a) that it does not seal the throat. `SemiclassicalVisser` in the referee applies the invariant-scalar rule with $K = 1$. Orion's Arm's immediate pinch at $W(C) \to 0^+$ (`ChronodynamicLatch`) is an added quantum-gravity / regulatory postulate, implemented alongside `SemiclassicalVisser`, `NovikovSelfConsistent`, and `DeutschQuantumFixedPoint` in [`src/chronodynamics.rs`](src/chronodynamics.rs).
   - Under Orion's Arm's $70\%$-radiation / $1\%$-perturbation model across Transition disks of radius $a = 327\text{ AU}$, a collapsing gate of mass $M_1$ triggers black-hole collapse of a neighbor of mass $M_2$ within $d_{\mathrm{kill}} = \frac{a}{2}\sqrt{70 M_1 / M_2} \approx 1,367.9\text{ AU}\sqrt{M_1/M_2}$ ($1,377.8\text{ AU}$ using exact spherical solid angle; $1,381.8\text{ AU}$ when rounding $1/70 \to 0.014$). Because MTK mass scales as $M \propto r_0^2$, a $100\text{ km}$ gate outmasses a $100\text{ m}$ gate by $10^6$ and would destabilize an unshielded $100\text{ m}$ gate at $21.6\text{ ly}$—consistent with Jones's separation of super-relays (large trunk/feeder gates) from local stargate leaves!

---

## Part III. Audit of Orion's Arm Claims Against Primary Sources

### 1. Source Record

**Read in full in this session:**
- **Physics papers:**
  1. Adam Getchell, *"Wormhole Engineering in Orion's Arm: An Overview"*, UC Davis, v1 2005-09-09, v2 2006-01-14 (`Wormhole_Engineering_Overview.pdf`, 16 pp.).
  2. Matt Visser, *"From wormhole to time machine: Comments on Hawking's Chronology Protection Conjecture"*, Phys. Rev. D 47, 554–565 (1993), `arXiv:hep-th/9202090v2` (37 pp.).
  3. Matt Visser, *"Traversable wormholes: the Roman ring"*, Phys. Rev. D 55, 5212–5214 (1997), `arXiv:gr-qc/9702043v1` (4 pp.).
  4. Cristian Armendáriz-Picón, *"On a class of stable, traversable Lorentzian wormholes in classical general relativity"*, Phys. Rev. D 65, 104010 (2002), `arXiv:gr-qc/0201027v2` (23 pp.).
  5. Hisa-aki Shinkai & Sean A. Hayward, *"Fate of the first traversible wormhole: black-hole collapse or inflationary expansion"*, Phys. Rev. D 66, 044005 (2002), `arXiv:gr-qc/0205041v2` (10 pp.).
  6. Peter K. F. Kuhfittig, *"Wormholes supported by small amounts of exotic matter: some corrections"*, `arXiv:gr-qc/0508060v1` (2005, 6 pp.).
  7. Stephen W. Hawking, *"Chronology protection conjecture"*, Phys. Rev. D 46, 603–611 (1992) (9 pp.).
  8. Kip S. Thorne, *"Closed timelike curves"*, in *GR13: Proceedings of the 13th International Conference on General Relativity and Gravitation* (Córdoba, 1992), pp. 295–315 (21 pp.).
  9. Matt Visser, *"Hawking's chronology protection conjecture: singularity structure of the quantum stress-energy tensor"*, Nucl. Phys. B 416, 895–906 (1994), `arXiv:hep-th/9303023v1` (13 pp.).
  10. Matt Visser, *"The reliability horizon for semi-classical quantum gravity: Metric fluctuations are often more important than back-reaction"*, Phys. Lett. B 415, 8–14 (1997), `arXiv:gr-qc/9702041v2` (6 pp.).
  11. Matt Visser, *"The quantum physics of chronology protection"*, in *The Future of Theoretical Physics and Cosmology* (Cambridge, 2002), `arXiv:gr-qc/0204022v2` (18 pp.).
  12. Adam Getchell, *"Traversable Lorentzian Wormholes: An Overview"*, UC Davis PHY 260, 2003-12-08 (`TraversableLorenzianWormholes-Overview.pdf`, 10 pp.).
  13. Luca Foschini, John Hershberger & Subhash Suri, *"On the Complexity of Time-Dependent Shortest Paths"*, SODA 2011 / Algorithmica 68(4), 1075–1097 (2014) (17 pp.).
  14. Sung-Won Kim & Kip S. Thorne, *"Do vacuum fluctuations prevent the creation of closed timelike curves?"*, Phys. Rev. D 43, 3929–3947 (1991) (19 pp., read in wave 3; notes in [`sources/48-kim-thorne-hawking.md`](sources/48-kim-thorne-hawking.md)).
- **Orion's Arm primary articles** (`orionsarm.com`, fetched 2026-11-27):
  *"Wormholes"* (`48545a0f6352a`), *"Wormhole Nexus, The"* (`48fba16bdae54`, complete rewrite by Liam Jones, 2026-06-25), *"Causal Fortress"* (`60d39bb88d473`), *"Buy Time Machine, The"* (`5b3d223e77fbd`), *"High Road, The"* (`58b55a11cbb93`), *"FTL in OA"* (`oa-faq`), *"Weylforge"* (`4a5dd245a6820`), *"Linelayer"* (`4b1645da51e3d`, rewritten by Liam Jones, Aug 2026), *"Visser Effect"* (`4754be03eb3bc`), *"CTC Wormhole"* (`4eab73ed65edc`), *"Wormholes and Causality"* (`/page/322`, Jim Wisniewski), *"Why No Time Travel in OA"* (`gen_whynotimetravel`, Bowers), and *"Grazer Wormhole"* (`480d45f717577`, Getchell).
- **Forum & citation records:**
  Hacker News `31508817` (`shpx`) & `31503201` (`jharohit`), 2022-05-25; `rec.arts.sf.science` *"YARSQ: laying wormhole communication nets"* (7 messages, 2002-10-11 to 2002-10-16: Thomas Koenig `ao75um$l3v$1@news.online.de`, Wim Lewis `ao8jhu$qrv$0@216.39.137.108` on midpoint equal-velocity deployment and chronology sabotage, James Nicoll `ao9tgj$eqc$1@panix2.panix.com` on natural monopoly and *"forcing the Imperial Frame"*, Kyle Jones, Erik Max Francis, John Schilling, Dwight Thieme); `rec.arts.sf.science` *"FTL in Non-Relativistic Universes"* (8 messages, 1994-11-10 to 1994-11-11: Bruce Baugh, Neelakantan Krishnaswami, Tony Buckland, et al.); OpenAlex `W2041366262` (36 citing works). Direct curl received HTTP 418 on `diyhpl.us` for Mitchell Porter's 1997-01-24 Extropians post and HTTP 403 on gated mirrors for Kim & Thorne (1991, *Phys. Rev. D* 43:3929; summarized directly by Thorne in item 8 above and Visser in item 9); print-only references (Visser 1995 *Lorentzian Wormholes*, Morris & Thorne 1988 *Am. J. Phys.* 56:395, Morris–Thorne–Yurtsever 1988 *PRL* 61:1446) were not read directly.

---

### 2. Audit of Claim 1: Getchell's 2005/2006 Acyclicity & Outward-Deployment Criteria

Getchell (2006, pp. 11–13) correctly states the static single-pair rule ($|\Delta t| < d$) and the oriented 2-wormhole Roman inequality, and later notes midpoint equal-velocity deployment and synchronization devices for cross-links. However, on p. 11 (lines 466–470; repeated in *"Wormholes"*) he claims:

> *"To avoid Roman time machines in general, one of two criteria are sufficient:*
> - *The wormhole network consists only of directed, acyclic graphs*
> - *Wormhole linelayers carry wormhole mouths from core systems to exterior systems only; no 'backtracking' networks allowed."*

#### Verdict: **Both Proposed Sufficiency Criteria Fail (Even Simultaneously on a Tree at One Speed!)**

1. **Why they fail (`Chronology.lean: getchell_counterexample_A` & `B` check precomputed milli-year integer instances):** Recording a wormhole as a single arrow along its deployment / time-shift direction omits its **reverse traversal** ($\Delta t(v \to u) = -\Delta t(u \to v)$) composed with **exterior flat-space flight**.
   - **Counterexample A (Depth-1 Star Tree, Variable Speeds $\le 0.70c$):** From core $S_0(0,0,0)$, deploy $W_1$ to $S_1(10, 0, 0)\text{ ly}$ at $\beta_1 = 0.05c$ ($\sigma_1 = 0.2502\text{ yr}$) and $W_2$ to $S_2(10.1, 0, 0)\text{ ly}$ at $\beta_2 = 0.70c$ ($\sigma_2 = 4.1245\text{ yr}$). Both links radiate strictly outward from the core and form a 2-edge tree, yet $S_0 \xrightarrow{W_1} S_1 \rightsquigarrow S_2 \xrightarrow{W_2^{-1}} S_0$ has $W(C) = 0.2502 + 0.1000 - 4.1245 = \mathbf{-3.7744\text{ yr} < 0}$.
   - **Counterexample B (Outward Tree at Uniform Speed $\beta = 0.70c$):** Even at one fixed cruise speed $\beta = 0.70c$ ($q(0.70) = 0.40837\text{ yr/ly}$), deploy $S_0(0,0) \to S_1(6,8) \to S_2(10, 0.2)\text{ ly}$ ($\|S_0\| = 0 < \|S_1\| = 10 < \|S_2\| = 10.002\text{ ly}$, cumulative path $18.7658\text{ ly} \implies \sigma = 7.6634\text{ yr}$) alongside direct radial branch $S_0(0,0) \to S_3(10,0)\text{ ly}$ ($\sigma = 4.0837\text{ yr}$). The $0.2\text{ ly}$ ambient hop $S_3 \rightsquigarrow S_2$ closes a loop of weight $4.0837 + 0.2000 - 7.6634 = \mathbf{-3.3797\text{ yr} < 0}$.
   - **Exact Tree Criterion & Valid Radial Replacement:** On a tree of co-located stations, integrating edge shifts from the root defines unique station lags $P_i$, and safety holds iff $|P_i - P_j| < \|\mathbf{x}_i - \mathbf{x}_j\|$ for all $i \ne j$. Straight-line radial delivery directly from a single core $\mathbf{x}_0$ at one uniform speed $\beta$ achieves $P_i = q(\beta)\|\mathbf{x}_i - \mathbf{x}_0\|$ ($q(\beta) = \frac{\beta}{1 + \sqrt{1-\beta^2}} < 1$), which satisfies $|P_i - P_j| \le q(\beta)\|\mathbf{x}_i - \mathbf{x}_j\|$ by the reverse triangle inequality—making not just trees, but *complete graphs* safe! (Also note p. 12 line 520's slip: Bellman–Ford detects negative cycles in *general* directed graphs; a DAG has no cycles at all.)

2. **Supporting Numbers in Getchell (2006):**
   - **Return-linelayer horizon (p. 11):** $1g$ reaches $0.7c$ in $\frac{c}{g}\operatorname{artanh}(0.7) = 10.08\text{ months}$ ship proper time ($11.39\text{ months}$ home time), and a $10\text{ ly}$ cruise at $0.7c$ takes $14.29\text{ yr}$ coordinate / $10.20\text{ yr}$ proper ($\sigma_1 = 4.0837\text{ yr}$). A second active wormhole mouth carried back from $x = D = 10\text{ ly}$ at $-\beta = -0.7c$ hits the exact worldline chronology horizon at proper time $s_{\mathrm{crit}} = D(\beta^{-1} - 1) = 4.2857\text{ yr}$, at home distance
     $$x_{\mathrm{crit}} = D\left(1 - \sqrt{\frac{1 - \beta}{1 + \beta}}\right) = \mathbf{5.7992\text{ ly}}$$
     ($5.8579\text{ ly}$ at $\beta = 1/\sqrt{2}$), $0.80\text{ ly}$ *before* Getchell's rough "~5 ly" figure. (Note also that *Weylforge* line 83 describes compacted mouths in transit as untraversable until expanded on arrival, which would suppress active throat traversal during flight.)
   - **Speed cap $< 0.74c$ (p. 10, citing Armendáriz-Picón 2002 `gr-qc/0201027`):** `gr-qc/0201027` analyzes linear stability of *static* ($v = 0$) zero-mass Ellis ghost-scalar wormholes and never mentions Lorentz contraction, moving mouths, $\gamma \le 1.5$, or $0.74c$ ($\gamma \le 1.5 \iff \beta \le \sqrt{5}/3 \approx 0.7454c$ is Getchell's own rule; moreover, González, Guzmán & Sarbach 2008, `arXiv:0806.0608`, later found an unstable radial mode even for the static Ellis wormhole).
   - **Transit times (`103 d` at `1g`, `32 d` at `10g`, pp. 4 & 9) & Kuhfittig radius (`327 AU`, p. 3):** Kuhfittig (`gr-qc/0508060`, pp. 4–5) obtains coordinate distance $0.00497\text{ ly} = 314.3\text{ AU}$ and proper distance $0.00520\text{ ly} = 328.9\text{ AU}$ ($\approx 327\text{ AU}$). Crucially, `103.35 d` ($1g$) and `32.63 d` ($10g$) match $2 \times 327\text{ AU}$ **because Getchell specifies decelerating to zero velocity at the throat** (two $327\text{ AU}$ rest-to-rest legs; a single continuous $654\text{ AU}$ flip without stopping at the throat would take $73.1\text{ d}$ at $1g$ and $23.0\text{ d}$ at $10g$, violating the throat tidal speed bound $v \le r_0\sqrt{4g/l} = 442\text{ m/s}$!).
   - **Shinkai–Hayward collapse (`0.30a`, p. 9) & Hayward comm-gauge mass/bandwidth (pp. 13–14):** Shinkai & Hayward (`gr-qc/0205041`, Eqs. 3.6–3.7) find $M_{\mathrm{BH}} \sim 0.30 a_{\mathrm{Ellis}}$ for an Ellis wormhole of zero Bondi mass and throat Misner–Sharp energy $0.50 a_{\mathrm{Ellis}}$ (so $70\%$ radiated is an OA convention, not a theorem of `gr-qc/0205041`). On p. 13, Getchell's printed Hayward mass formula $M \approx \frac{c^2 a r_0}{2G}$ dropped a square root: his numbers (`6.73e30 kg` at $r_0 = 100\text{ m}$ and `6.73e19 kg` at $r_0 = 1\text{ nm}$ with $a = 10^4 r_0$) match $M = \frac{c^2 \sqrt{a r_0}}{2G} = \frac{50 c^2 r_0}{G}$ exactly, and his `1 nm`, `1 MW` photon-channel capacity `4.048e21 bit/s` matches p. 14's formula with spherical area $A = 4\pi r_0^2$.

---

### 3. Audit of Claim 2: The 2026 $K_{126}$ Mesh, Nexus Foliation, and Buy Time Machine

In *"Wormhole Nexus, The"* (rewritten 2026-06-25 by Liam Jones), the ideal Traversable Nexus links $126$ super-relays in a complete graph $K_{126}$ ($\binom{126}{2} = 7,875$ trunk wormholes; $7,875 - 126 + 1 = 7,750$ independent cycle-basis alignment equations) with all shifts aligned to the **Nexus Foliation**.

#### Verdict: **Consistent with Theorem 3(2), With Provable Constraints on Deployment History and Quantitative Corrections**

1. **$K_{126}$ Is Chronology-Safe Under Any Sub-Critical Foliation:**
   There is no contradiction between special relativity and a complete graph on $126$ (or $10,000$) relays: setting $\Delta t(u \to v) = \psi(v) - \psi(u)$ for any $\kappa$-Lipschitz potential $\psi$ with $\kappa < 1$ (e.g., $\psi \equiv 0$, synchronized to a single galactic inertial frame) makes every reduced cycle satisfy $W(C) > 0$. Note also that when both Traversable and Comms Nexi link the same star systems, **both** meshes must share a **single common foliation** $\psi$: two individually safe meshes aligned to different foliations $\psi_{\mathrm{trav}} \ne \psi_{\mathrm{comms}}$ form mixed Roman loops wherever $|(\psi_{\mathrm{trav}}(v) - \psi_{\mathrm{trav}}(u)) - (\psi_{\mathrm{comms}}(v) - \psi_{\mathrm{comms}}(u))|$ exceeds local intra-system transfer light-times!

2. **Exact Flight-Time Theorem for Stationary-Origin One-Sided Deployment vs. Bilateral Forging:**
   Jones notes that the outer mesh is still incomplete while describing links up to $10,000\text{ ly}$ and interior Weylforges continuously launching linelayers outward (`2268 A.T.` Vega first gate to `10600 A.T.` present = $8,332\text{ yr}$).
   - **Antipodal Sign-Change Bound (Pure One-Sided Stationary-Origin Delivery):** On an ideal completed regular $36$-gon outer ring of diameter $D = 10,000\text{ ly}$ (adjacent chord $d = D\sin(\pi/36) = 871.6\text{ ly}$) with co-located switches, let $g_j := P_j - P_{j+18}$. Since $g_{j+18} = -g_j$ and $|g_{j+1} - g_j| \le 2 d$ by subluminality alone, some antipodal pair satisfies $|g_{j^*}| \le D\sin(\pi/36)$. If its origin mouth stays stationary from creation ($\sigma = T - \tau \ge T - \sqrt{T^2 - D^2}$), **every subluminal trajectory** for the moving mouth requires
     $$T_{\mathrm{flight}} \ge \frac{D^2 + \sigma^2}{2\sigma} \ge \mathbf{57,804\text{ years}}$$
     (and under straight cruises capped at $0.74c$, $|g_{j^*}| \le q(0.74) d \implies \beta \le 0.0770c \implies T_{\mathrm{flight}} \ge \mathbf{129,862\text{ years}}$).
   - **How Canon Finishes $10,000\text{ ly}$ Chords Within $8,332\text{ Years}$ — and Why Moving Stars Force a Shared Galactic Frame ([`src/nexus_canon.rs`](src/nexus_canon.rs), [`src/galaxy.rs`](src/galaxy.rs), [`GETCHELL_V2.md`](GETCHELL_V2.md)):** A one-way $10,000\text{ ly}$ flight at $0.74c$ takes $13,514\text{ yr}$, whereas Jones's stated mechanism—interior Weylforges launching linelayers outward symmetrically—halves the flight time from a central forge to an ideal $5,000\text{ ly}$ ring to $5,000 / 0.74 = \mathbf{6,757\text{ yr}} < 8,332\text{ yr}$ (`7,987.8 yr` on synthetic hex rings). On **126 real HYG v4.1 + Gaia DR3 6D moving stars** out to $5,729.1\text{ ly}$ ([`data/hyg_kinematic_stars.tsv`](data/hyg_kinematic_stars.tsv)), Vega-seeded bilateral dispatch completes all $7,875$ moving trunks at $T = 8,332\text{ yr}$ with peak cruise **$0.68882c < 0.74c$** (longest docking chord $11,302.14\text{ ly}$, Vega-seeded 4D slack volume $4.80 \times 10^{10}$ to $3.38 \times 10^{14}\text{ ly}^3\cdot\text{yr}$). Crucially, stellar peculiar velocities and Galactic shear explain why $\psi \equiv 0$ is not "free": uncoordinated source-star rest frames close a 4-link CTC at **$m = 13$ relays ($194.60\text{ ly}$)**, pairwise mean frames fail at **$m = 15$ relays ($231.48\text{ ly}$)**, independent per-trunk velocity calibration must stay within **$0.601\text{ km/s}$** ($0.789\text{ km/s}$ on physical 125-port shells), and shared per-forge errors fail on 9-link circuits at **$0.700\text{ km/s}$** ($0.9965\text{ km/s}$ on physical shells).

3. **Clock-Rate Telescoping vs. Intra-Relay Stratification in Stellar Comms Relays:**
   At a solar photosphere, $G M_\odot / (R_\odot c^2) = 2.12 \times 10^{-6}$ ($67.0\text{ s/yr}$). Crucially, if all $10,000$ comm mouths at star $r$ sit on a **single common isochronous shell** $\tau_r(t) = a_r t + b_r$, then equal-$\tau$ transfers compose around any station cycle as $\prod_{i=1}^k (a_{r_i} / a_{r_{i+1}}) = 1$: **inter-star gravitational redshift differences cancel around closed loops** (accumulating only slowly against interstellar light-years on single links). By contrast, **intra-star stratification**—placing two comm mouths *within the same star's plasma processor* at depths differing by $\Delta(GM/rc^2 + v^2/2c^2) \sim 10^{-6}$ ($31.6\text{ s/yr}$)—produces a non-cancelling loop gain across a $\sim 5\text{ light-second}$ stellar router, exhausting the margin in **$< 2\text{ months}$** unless mouths at each star share a common local rate $a_r$.

4. **Internal Quantitative Corrections in *Wormhole Nexus, The* and *Linelayer*:**
   - **Inverted Packing Formula & `768` Volume-Ratio Overcount (Footnote [2]):** Bulk sphere packing gives $R = (N / k)^{1/3} r$, **dividing** by $k = \pi/(3\sqrt{2}) \approx 0.7405$, whereas Footnote [2] prints $R = (k N)^{1/3} r$. Using $r = 691\text{ AU}$, $(N/k)^{1/3} r$ reproduces the article's `0.0809 ly` ($N=301$), `0.0907 ly` ($N=424$), `0.1497 ly` (Aksijaha $N=1,906$), and `0.2100 ly` ($N=5,260$), whereas $(kN)^{1/3} r$ gives `0.066`, `0.074`, `0.123`, `0.172 ly`. Conversely, a $0.1\text{ ly}$ ($6,324\text{ AU}$) sphere has raw volume ratio $(6,324 / 691)^3 = 766.6 \approx 768$ to one exclusion sphere, which is a $100\%$-volume ratio rather than a realizable count of disjoint spheres: multiplying by the article's own FCC packing fraction $k \approx 0.7405$ gives **$\approx 567$ disjoint exclusion spheres** (still comfortably above $100$ or $425$, while refuting "768 safe volumes" simultaneously packed).
   - **Counts & Numbering:** Full super-relay degree is $300 + 125 = \mathbf{425}$ (printed `424`; for $4,960$ super-relays, $300 + 4,959 = \mathbf{5,259}$, printed `5,260`). Six full sectors hold $6 \times 90,000 = \mathbf{540,000}$ systems (printed `270,000` for Aksijaha). Rings 1–5 hold $90$ nodes, and `91–122` lists $32$ ($= 122$), omitting **`123` and `124`** before Carina's `125c, 126c` despite stating `124` hexagonal super-relays.
   - **Intra-Relay Travel Table & Linelayer Cable Tension:** Expected chord $\frac{36}{35} R$ for $R = 0.09\text{ ly}$ is $0.0926\text{ ly}$, giving `77.0 d` at $10g$ (matching `77 d`), while $2R = 0.18\text{ ly}$ gives `116.7 d` at $10g$ (`118 d`) and **`151.4 d`** at $5g$ (printed `141 d`; relay `65 d / 88 d` corresponds to $0.069\text{ ly}$ rather than $0.08\text{ ly}$, matching Drashner's *High Road* `65.15 d` external / `58.33 d` ship across $4,401\text{ AU}$). In *Linelayer* (Aug 2026, lines 50–54), towing $10^{12}\text{ tonnes} = 10^{15}\text{ kg}$ at $2.3g = 22.55\text{ m/s}^2$ requires **$2.26 \times 10^{16}\text{ N}$**, $22.6\times$ the printed `$10^{15}\text{ N}$` cable tension.

5. ***The Buy Time Machine* — Straight Single-Link Ceiling vs. Doglegs and Roman Rings:**
   Ryan B's $10\text{ ly}$ at $0.707c$ example ($\sigma = 4.14\text{ yr}$, $5.86\text{ yr}$ slack, $0.99c$ void-mote gain $G = \frac{10/0.99}{10/0.99 - 4.14} = 1.695 \approx +70\%$) is arithmetically sound for **straight one-sided deployment**. That $+70\%$ ceiling is already broken by a single mouth carried along a $2 \times 5\text{ ly}$ dogleg at $0.70c$ returning to chord $4.084 + \varepsilon\text{ ly}$ (arbitrarily high gain as $u \to 1, \varepsilon \downarrow 0$). The distinctive advantage of an **$N$-wormhole Roman-ring BTM** ($N \ge 3$ long gates of jump $L = 10\text{ ly}, \sigma = 4.08\text{ yr}$ arranged around a cyclic polygon with local exterior transfers $\ell = 4.13\text{ ly} \implies G = 82.6\times$ as $u \to 1$, $45.5\times$ at $u = 0.99$) is that **every proper subset of gates stays far from criticality** ($L \gg \sigma$) while the composite ring approaches critical gain!
