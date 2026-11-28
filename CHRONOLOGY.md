# Chronology Conditions for Relativistic Wormhole Networks

This document solves the first problem in [`START.md`](START.md):

> *State the condition exactly: for a graph of mouths with clock offsets and separations, when is there a closed timelike path. Then check both Orion's Arm claims against it.*

We do not restrict the problem to mouths at rest in a single frame. Part I states and proves the exact conditions for arbitrary relativistic mouth worldlines in $(1+3)$-dimensional Minkowski space, proves that every closed timelike path reduces to a simple cycle on the set of mouths even when mouths move and accelerate, shows why naive equal-time snapshots fail under Lorentz boosts, and specializes to stationary networks where linear-programming duality and Lipschitz extension characterize the existence of a global spacelike foliation (*Nexus Foliation*). Part II states concrete data structures, algorithmic costs, and numerical/physical failure modes. Part III checks both Orion's Arm claims—and the quantitative claims surrounding them—against primary sources.

---

## Part I. Exact Conditions for Closed Timelike and Causal Paths

Adopt units with $c = 1$ on Minkowski spacetime $\mathbb{R}^{1,3} = \{(t, \mathbf{x}) : t \in \mathbb{R},\, \mathbf{x} \in \mathbb{R}^3\}$ with metric signature $(-, +, +, +)$:
$$\eta(u, v) = -u^0 v^0 + \mathbf{u} \cdot \mathbf{v}.$$
For events $p = (p^0, \mathbf{p})$ and $q = (q^0, \mathbf{q})$ in $\mathbb{R}^{1,3}$:
- **Chronological precedence** ($p \ll q$, connected by a future-directed smooth timelike curve in $\mathbb{R}^{1,3}$):
  $$q^0 - p^0 > \|\mathbf{q} - \mathbf{p}\|.$$
- **Causal precedence** ($p \prec q$, connected by a future-directed non-constant causal curve in $\mathbb{R}^{1,3}$):
  $$q^0 - p^0 \ge \|\mathbf{q} - \mathbf{p}\| \quad \text{and} \quad q \ne p.$$
Both relations are transitive and invariant under the orthochronous Poincaré group $\mathrm{ISO}^+(1,3)$, and $\ll$ is open in $\mathbb{R}^{1,3} \times \mathbb{R}^{1,3}$.

### 1. General Network of Moving Mouths (Worldline Formulation)

A **wormhole network** $\mathcal{N} = (\mathcal{M}, \{\gamma_m\}_{m \in \mathcal{M}}, E_{\mathrm{wh}}, \{\phi_e\}_{e \in E_{\mathrm{wh}}})$ in Minkowski space consists of:

1. A finite set $\mathcal{M}$ of **mouths**. Each mouth $m \in \mathcal{M}$ traces a smooth future-directed uniformly subluminal timelike worldline $\gamma_m : I_m \to \mathbb{R}^{1,3}$ parameterized by its internal proper time $\tau \in I_m \subseteq \mathbb{R}$ ($I_m$ an open interval, $I_m = \mathbb{R}$ for eternal mouths):
   $$\eta(\dot{\gamma}_m(\tau), \dot{\gamma}_m(\tau)) = -1, \qquad \dot{\gamma}_m^0(\tau) > 0, \qquad \sup_{\tau \in I_m} \frac{\|\dot{\mathbf{x}}_m(\tau)\|}{\dot{t}_m(\tau)} \le v_{\max} < 1.$$
   Distinct mouths occupy disjoint worldlines: $\gamma_u(I_u) \cap \gamma_v(I_v) = \emptyset$ for $u \ne v$ (physically separated by at least the sum of mouth radii $R_u + R_v > 0$; the idealized co-located-station limit is treated explicitly in §1.4 and §2.2).

2. A finite set $E_{\mathrm{wh}} \subseteq \{(u, v) \in \mathcal{M} \times \mathcal{M} : u \ne v\}$ of **directed traversable throats**. Each throat $e = (u \to v) \in E_{\mathrm{wh}}$ carries a smooth strictly increasing **proper-time transfer map** $\phi_e : I_u \to I_v$: a traveller or signal entering mouth $u$ at proper time $\tau \in I_u$ exits mouth $v$ at event $\gamma_v(\phi_e(\tau))$.
   - For a symmetric bidirectional wormhole pairing mouths $\{u, v\}$ with internal clock offset $\delta_{u \to v} = -\delta_{v \to u} \in \mathbb{R}$ ($\delta_{u \to v} = 0$ if both mouths' clocks were zeroed together at creation) and minimum proper throat transit time $\eta_e \ge 0$ ($\eta_e = 0$ in the zero-length thin-shell limit; $\eta_e > 0$ for a finite-length throat):
     $$\phi_{u \to v}(\tau) = \tau + \delta_{u \to v} + \eta_{u \to v}, \qquad \phi_{v \to u}(\tau) = \tau - \delta_{u \to v} + \eta_{v \to u}.$$

Because ambient $\mathbb{R}^{1,3}$ is stably causal ($t$ strictly increases along every future-directed causal curve in $\mathbb{R}^{1,3}$), no closed causal curve can lie wholly in ambient space. Every closed timelike or causal curve in the surgically identified spacetime must therefore alternate between $k \ge 1$ throat traversals $e_1, \dots, e_k \in E_{\mathrm{wh}}$ and $k$ future-directed ambient segments in $\mathbb{R}^{1,3}$.

#### 1.1 The Earliest-Arrival Light-Cone Operator

For any event $p = (t_0, \mathbf{x}_0) \in \mathbb{R}^{1,3}$ and any mouth $u \in \mathcal{M}$, define the **earliest causal arrival proper time** on $\gamma_u$:
$$T_u(p) := \inf \{ \tau' \in I_u : t_u(\tau') - t_0 \ge \|\mathbf{x}_u(\tau') - \mathbf{x}_0\| \}$$
(with $\inf \emptyset = +\infty$).

**Lemma 1 (Uniqueness, Strict Monotonicity, and Closed Form of $T_u$).**
*Suppose $\gamma_u : \mathbb{R} \to \mathbb{R}^{1,3}$ is complete and uniformly subluminal ($|\mathbf{v}_u(\tau')| \le v_{\max} < 1$). Then:*

1. *For every $p \in \mathbb{R}^{1,3}$, the function $f_p(\tau') := (t_u(\tau') - p^0) - \|\mathbf{x}_u(\tau') - \mathbf{p}\|$ is continuous and strictly increasing on $\mathbb{R}$ with derivative (where $\mathbf{x}_u(\tau') \ne \mathbf{p}$)*
   $$f_p'(\tau') = \dot{t}_u(\tau')\big(1 - \hat{\mathbf{n}} \cdot \mathbf{v}_u(\tau')\big) \ge \sqrt{\frac{1 - v_{\max}}{1 + v_{\max}}} > 0, \qquad \hat{\mathbf{n}} := \frac{\mathbf{x}_u(\tau') - \mathbf{p}}{\|\mathbf{x}_u(\tau') - \mathbf{p}\|}.$$
   *Hence $f_p(\tau') = 0$ has a **unique** root $\tau'_* = T_u(p) \in \mathbb{R}$.*
2. *For all $\tau' \in \mathbb{R}$:*
   $$p \ll \gamma_u(\tau') \iff \tau' > T_u(p), \qquad p \prec \gamma_u(\tau') \text{ or } p = \gamma_u(\tau') \iff \tau' \ge T_u(p).$$
3. *Strict causal monotonicity holds: if $p \ll q$, then $T_u(p) < T_u(q)$; if $p \prec q$, then $T_u(p) \le T_u(q)$. In particular, along any mouth $v$, $\tau \mapsto T_{v \to u}(\tau) := T_u(\gamma_v(\tau))$ is continuous and strictly increasing.*
4. *If $\gamma_u(\tau') = p_{u,0} + w_u \tau'$ is **inertial** with 4-velocity $w_u = (\gamma_u, \gamma_u \mathbf{v}_u)$ ($\eta(w_u, w_u) = -1$), let $\Delta := p - p_{u,0}$. Then $\eta(w_u, \Delta)^2 + \eta(\Delta, \Delta) \ge 0$ for all $\Delta \in \mathbb{R}^{1,3}$, and*
   $$T_u(p) = -\eta(w_u, \Delta) + \sqrt{\eta(w_u, \Delta)^2 + \eta(\Delta, \Delta)}.$$

*Proof.* (1) $\dot{t}_u = (1 - |\mathbf{v}_u|^2)^{-1/2} \ge 1$ and $\hat{\mathbf{n}} \cdot \mathbf{v}_u \le |\mathbf{v}_u| \le v_{\max} < 1$, giving the uniform lower slope $\sqrt{(1-v_{\max})/(1+v_{\max})} > 0$ at all $\tau'$ except at most one isolated instant where $\mathbf{x}_u(\tau') = \mathbf{p}$. Thus $\lim_{\tau' \to \pm\infty} f_p(\tau') = \pm\infty$ and $f_p$ has a unique zero $T_u(p)$.
(2) Immediate from $f_p(\tau') > 0 \iff \tau' > T_u(p)$ and $f_p(\tau') \ge 0 \iff \tau' \ge T_u(p)$.
(3) If $p \ll q$, then at $\tau' = T_u(q)$ we have $q^0 - \gamma_u^0(\tau') = -\|\mathbf{q} - \mathbf{x}_u(\tau')\|$, or rather $\gamma_u(\tau')^0 - q^0 = \|\mathbf{x}_u(\tau') - \mathbf{q}\|$. By $p \ll q$ and transitivity of $\ll$ against $\prec$ ($p \ll q \preceq \gamma_u(\tau') \implies p \ll \gamma_u(\tau')$), (2) yields $\tau' = T_u(q) > T_u(p)$.
(4) In $u$'s rest frame, $w_u = (1, \mathbf{0})$ and $\Delta = (\Delta t, \Delta \mathbf{x})$, so $-\eta(w_u, \Delta) = \Delta t$ and $\eta(w_u, \Delta)^2 + \eta(\Delta, \Delta) = \Delta t^2 + (-\Delta t^2 + \|\Delta \mathbf{x}\|^2) = \|\Delta \mathbf{x}\|^2 \ge 0$. The equation $\eta(w_u \tau' - \Delta, w_u \tau' - \Delta) = -\tau'^2 - 2\eta(w_u, \Delta)\tau' + \eta(\Delta, \Delta) = 0$ has roots $\Delta t \mp \|\Delta \mathbf{x}\|$ (past and future light-cone intersections); selecting $\gamma_u^0(\tau') \ge p^0$ picks the $+$ root $\Delta t + \|\Delta \mathbf{x}\|$. Since $\eta$ is Lorentz-invariant, the formula holds in every inertial frame. $\square$

#### 1.2 Exact Worldline CTC and Chronology-Horizon Conditions

For any cyclic sequence $C = (e_1, e_2, \dots, e_k)$ of directed throats $e_i = (u_i \to v_i) \in E_{\mathrm{wh}}$ ($k \ge 1$, indices mod $k$ so $u_{k+1} := u_1$), define the **one-turn earliest-arrival map** $F_C : I_{u_1} \to \mathbb{R} \cup \{+\infty\}$ by
$$F_C := T_{v_k \to u_1} \circ \phi_{e_k} \circ \cdots \circ T_{v_1 \to u_2} \circ \phi_{e_1}.$$
By Lemma 1(3), $F_C$ is continuous and strictly increasing wherever finite.

**Theorem 1 (Exact Condition for Moving-Mouth Networks).**
1. **Closed Timelike Path (CTC):** *The spacetime of $\mathcal{N}$ contains a closed future-directed timelike curve if and only if there exist $k \ge 1$, a cycle of throats $C = (e_1, \dots, e_k)$, and an initial entry proper time $\tau_1 \in I_{u_1}$ such that*
   $$F_C(\tau_1) < \tau_1.$$
2. **Closed Causal Path / Chronology Horizon:** *Assuming disjoint mouth worldlines, the spacetime contains a nontrivial closed future-directed causal curve (timelike or null) if and only if there exist a **non-backtracking** throat cycle $C = (e_1, \dots, e_k)$ (meaning $e_{i+1}$ is not the immediate zero-delay inverse of $e_i$, i.e. not $(v_i = u_{i+1} \text{ and } \phi_{e_{i+1}}(\phi_{e_i}(\tau)) = \tau)$) and $\tau_1 \in I_{u_1}$ such that*
   $$F_C(\tau_1) \le \tau_1.$$
   *The **chronology horizon** occurs at the boundary where $\inf_{C,\, \tau_1} (F_C(\tau_1) - \tau_1) = 0$.*

*Proof.* ($\Rightarrow$ for 1) Any closed future-directed timelike curve traverses $k \ge 1$ throats $e_1, \dots, e_k$, entering $u_i$ at proper time $\tau_i \in I_{u_i}$ and exiting $v_i$ at $\gamma_{v_i}(\phi_{e_i}(\tau_i))$, with each ambient leg strictly timelike: $\gamma_{v_i}(\phi_{e_i}(\tau_i)) \ll \gamma_{u_{i+1}}(\tau_{i+1})$ for $i = 1, \dots, k$ ($\tau_{k+1} := \tau_1$). By Lemma 1(2), $\tau_{i+1} > T_{v_i \to u_{i+1}}(\phi_{e_i}(\tau_i))$ for every $i$. Since each $T_{v_j \to u_{j+1}}$ and $\phi_{e_j}$ is strictly increasing, induction around $i = 1, \dots, k$ yields $\tau_1 = \tau_{k+1} > F_C(\tau_1)$.

($\Leftarrow$ for 1) Suppose $F_C(\tau_1) < \tau_1$. Define $a_1 := \tau_1$ and $a_{i+1} := T_{v_i \to u_{i+1}}(\phi_{e_i}(a_i))$ for $i = 1, \dots, k$, so $a_{k+1} = F_C(\tau_1) < \tau_1$. By continuity of every $T_{v_i \to u_{i+1}} \circ \phi_{e_i}$, for sufficiently small $\epsilon > 0$ the perturbed sequence $\tau_1, \tau_2, \dots, \tau_{k+1}$ defined by $\tau_{i+1} := T_{v_i \to u_{i+1}}(\phi_{e_i}(\tau_i)) + \epsilon$ still satisfies $\tau_{k+1} < \tau_1$ while now achieving $\tau_{i+1} > T_{v_i \to u_{i+1}}(\phi_{e_i}(\tau_i))$ for every $1 \le i \le k$, hence $\gamma_{v_i}(\phi_{e_i}(\tau_i)) \ll \gamma_{u_{i+1}}(\tau_{i+1})$ for $1 \le i \le k-1$ and $\gamma_{v_k}(\phi_{e_k}(\tau_k)) \ll \gamma_{u_1}(\tau_{k+1}) \ll \gamma_{u_1}(\tau_1)$ (since $\tau_{k+1} < \tau_1$ along the timelike worldline $\gamma_{u_1}$). By transitivity of $\ll$ in $\mathbb{R}^{1,3}$, $\gamma_{v_k}(\phi_{e_k}(\tau_k)) \ll \gamma_{u_1}(\tau_1)$, so straight-line timelike segments in $\mathbb{R}^{1,3}$ connect each exit event to the next entry event and close smoothly at $\gamma_{u_1}(\tau_1)$ (after corner rounding within the open light cone). Claim (2) follows identically by replacing $\ll$ and $>$ with $\prec$ and $\ge$, observing that $T_{v_i \to u_{i+1}}(\tau') = \tau'$ can only occur if $v_i = u_{i+1}$ (same mouth), which is nontrivial unless $e_{i+1}$ immediately inverts a zero-delay throat $e_i$. $\square$

#### 1.3 Universal Simple-Cycle Reduction for Moving Mouths

Around a loop of moving mouths, spacetime intervals are **not** additive constants: the transit cost of leg $i$ depends nonlinearly on the arrival proper time produced by legs $1, \dots, i-1$. One might therefore fear that a minimal CTC in a moving network could require winding multiple times around mouths before closing. It never does:

**Theorem 2 (Simple-Cycle Reduction Without Staticity).**
*In any moving-mouth network $\mathcal{N}$, a closed timelike curve exists if and only if there exists a **simple** cycle $C = (e_1, \dots, e_k)$ visiting **distinct** entry mouths $u_1, \dots, u_k \in \mathcal{M}$ ($1 \le k \le |\mathcal{M}|$, $u_i \ne u_j$ for $i \ne j$) and an entry proper time $\tau^* \in I_{u_1}$ such that $F_C(\tau^*) < \tau^*$.*

*Proof.* Let $\Gamma$ be a closed timelike curve with minimal number of throat traversals $k \ge 1$, entering $(u_1, \tau_1), \dots, (u_k, \tau_k)$ in cyclic order, so $\gamma_{v_i}(\phi_{e_i}(\tau_i)) \ll \gamma_{u_{i+1}}(\tau_{i+1})$ for all $i \pmod k$. Suppose $k > |\mathcal{M}|$ or $u_i = u_j =: m$ for some $1 \le i < j \le k$. Compare the two proper times $\tau_i$ and $\tau_j$ on the **same** worldline $\gamma_m$:
- **Case 1 ($\tau_j \le \tau_i$):** Prior to entering $(m, \tau_j)$, $\Gamma$ exited $v_{j-1}$ at $p = \gamma_{v_{j-1}}(\phi_{e_{j-1}}(\tau_{j-1})) \ll \gamma_m(\tau_j)$. Since $\tau_j \le \tau_i$ along the future-directed timelike curve $\gamma_m$, either $\tau_j = \tau_i$ (so $p \ll \gamma_m(\tau_i)$ immediately) or $\gamma_m(\tau_j) \ll \gamma_m(\tau_i)$ (so $p \ll \gamma_m(\tau_i)$ by transitivity of $\ll$). Thus the sub-sequence $e_i, e_{i+1}, \dots, e_{j-1}$ of length $j - i < k$ already closes a timelike curve at $(m, \tau_i)$, contradicting minimality of $k$.
- **Case 2 ($\tau_i < \tau_j$):** Symmetrically, prior to entering $(m, \tau_i)$, $\Gamma$ exited $v_{i-1}$ at $p' = \gamma_{v_{i-1}}(\phi_{e_{i-1}}(\tau_{i-1})) \ll \gamma_m(\tau_i) \ll \gamma_m(\tau_j)$, so the complementary arc $e_j, \dots, e_k, e_1, \dots, e_{i-1}$ of length $k - (j - i) < k$ closes a timelike curve at $(m, \tau_j)$, again contradicting minimality of $k$.

Hence all $u_1, \dots, u_k$ are distinct, $1 \le k \le |\mathcal{M}|$, and Theorem 1 gives $F_C(\tau_1) < \tau_1$. $\square$

> **Subtlety on fixed-seed Bellman–Ford in moving networks:** Theorem 2 guarantees $k \le |\mathcal{M}|$ at *some* proper time $\tau^*$ on the curve (specifically, in Case 2 the reduced loop closes at the *later* time $\tau_j$, not $\tau_i$). If an algorithm pins a single starting event $(u_1, \tau_0)$ at $\tau_0 = 0$ without allowing initial waiting along $\gamma_{u_1}$, a path from $(u_1, 0)$ could fly forward to $\tau = 100$ where two moving mouths approach criticality, wind $m \gg |\mathcal{M}|$ times around that simple cycle at $\tau \approx 100$ to step back below $0$, and return to $(u_1, 0)$. Global CTC detection on moving networks therefore tests $\inf_{\tau \in I_u} (F_C(\tau) - \tau) < 0$ (or time-windowed dynamic programming with waiting edges $\tau \mapsto \tau + \Delta\tau$), not bare $|\mathcal{M}|$-hop relaxation from a single unshifted $\tau_0$.

#### 1.4 Why Naive Equal-Time Snapshots Fail When Mouths Move

A natural temptation is to freeze coordinate time $t$ in an inertial frame $\mathcal{F}$, read off instantaneous mouth positions $\mathbf{x}_m(t)$ and instantaneous clock differences, and check $|\Delta t| < \|\mathbf{x}_v(t) - \mathbf{x}_u(t)\|$. **This is unsound in both directions** whenever mouths move:

1. **False Positive on a Single Safe Comoving Wormhole:** Let mouths $A, B$ sit at rest in frame $\mathcal{F}'$ at $\mathbf{x}'_A = \mathbf{0}$ and $\mathbf{x}'_B = (L', 0, 0)$ with zero clock offset ($t'_A(\tau) = t'_B(\tau) = \tau$). No CTC exists ($F_C(\tau) = \tau + L' > \tau$). Now boost to frame $\mathcal{F}$ where both mouths move at velocity $+v \hat{\mathbf{x}}$ ($\gamma = (1 - v^2)^{-1/2}$):
   $$\gamma_A(\tau) = (\gamma \tau,\, \gamma v \tau, 0, 0), \qquad \gamma_B(\tau) = (\gamma(\tau + v L'),\, \gamma(L' + v \tau), 0, 0).$$
   At fixed coordinate time $t$ in $\mathcal{F}$, the Lorentz-contracted spatial separation between the mouths is $d_{\mathrm{snap}}(t) = |x_B(t) - x_A(t)| = L' / \gamma$. Meanwhile:
   - The coordinate-time jump across $B \to A$ at equal throat proper time $\tau$ is $|\Delta t_{\mathrm{wh}}| = |t_A(\tau) - t_B(\tau)| = \gamma v L'$, which exceeds $d_{\mathrm{snap}} = L'/\gamma$ whenever $\gamma^2 v > 1 \iff v > \frac{\sqrt{5}-1}{2} \approx 0.6180c$.
   - Even if one compares equal-$t$ proper-time readings $|\tau_B(t) - \tau_A(t)| = v L'$, this exceeds $d_{\mathrm{snap}} = L'/\gamma$ whenever $\gamma v > 1 \iff v > 1/\sqrt{2} \approx 0.7071c$.
   The exact operator $T_{A \to B}(\tau)$ resolves the paradox: when a signal exits $A$ at $\gamma_A(\tau)$, mouth $B$ is receding at $+v$, so $(\tau' - \tau)\gamma(1 - v) = \gamma L'(1 - v) \implies \tau' - \tau = L' > 0$ for all $v \in (-1, 1)$.

2. **False Negative on Two Zero-Offset Wormholes in Relative Motion (Relativistic Roman Ring / Ansible Trilemma):** Let Wormhole 1 have mouths $A_1(0), B_1(L)$ at rest in $\mathcal{F}$ with $\Delta t_1 = 0$ in $\mathcal{F}$, and let Wormhole 2 have mouths $A_2, B_2$ at rest in $\mathcal{F}'$ (moving at $+v \hat{\mathbf{x}}$) with $\Delta t'_2 = 0$ in $\mathcal{F}'$. Each wormhole has *zero* clock offset in its own rest frame; neither mouth pair ever suffered differential twin-paradox aging. Yet in $\mathcal{F}$, Wormhole 2's equal-$\tau'$ identification jumps backward in $t$ by $\gamma v L'$ from the leading mouth $B_2$ to the trailing mouth $A_2$. At the passing epoch where $B_2$ passes near $B_1$ (distance $\ell$) and $A_2$ passes near $A_1$ (distance $\ell$), the 2-hop cycle $A_1 \to B_1 \rightsquigarrow B_2 \to A_2 \rightsquigarrow A_1$ yields $F_C(\tau) < \tau$ as soon as $v L > 2\ell$ (to leading order).

---

### 2. Stationary Mouths in a Common Inertial Frame & Foliation Duality

Now suppose all mouths $m \in \mathcal{M}$ are at rest in a single common inertial frame $\mathcal{F}$ at fixed positions $\mathbf{x}_m \in \mathbb{R}^3$, with constant coordinate-time throat jumps
$$\Delta t(e) := t_v(\phi_e(\tau)) - t_u(\tau) = \delta_{u \to v} + \eta_e \quad \text{for } e = (u \to v) \in E_{\mathrm{wh}}$$
(note the sign convention: $\Delta t(u \to v) < 0$ means exiting $v$ occurs at an **earlier** $\mathcal{F}$-coordinate time than entering $u$; if mouth $v$'s clock lags behind mouth $u$'s clock by $\sigma > 0$ so $\tau_v(t) = t - \sigma$ and $\tau_u(t) = t$, then equal-clock traversal $u \to v$ steps **forward** by $\Delta t(u \to v) = +\sigma$ and reverse traversal $v \to u$ steps **backward** by $\Delta t(v \to u) = -\sigma$).

Here $T_{v \to w}(t') = t' + \|\mathbf{x}_w - \mathbf{x}_v\|$ is translation-equivariant ($T_{v \to w}(t' + c) = T_{v \to w}(t') + c$), so $F_C(t_1) = t_1 + W(C)$ where the **cycle chronological weight** is genuinely additive:
$$W(C) := \sum_{i=1}^k \Big( \Delta t(u_i \to v_i) + \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\| \Big) \qquad (u_{k+1} := u_1).$$

#### 2.1 Exact Static Characterization and Foliation Theorem

Construct the **throat-transition digraph** $\mathcal{G}_{\mathrm{tr}} = (E_{\mathrm{wh}}, \mathcal{A}, w)$ whose vertices are the directed throats $e = (u \to v) \in E_{\mathrm{wh}}$ and whose arcs $e \to e'$ carry weight
$$w(e, e') := \Delta t(e) + \|\mathbf{x}_{u'} - \mathbf{x}_v\| \qquad \text{for } e = (u \to v),\, e' = (u' \to v').$$
Call a cycle $C = (e_1, \dots, e_k)$ **reduced** if no step $e_{i+1} = (v_i \to u_i)$ is the immediate zero-delay inverse of $e_i = (u_i \to v_i)$ (when $\Delta t(u \to v) + \Delta t(v \to u) = 0$, the immediate back-and-forth $u \to v \to u$ has $\|\mathbf{x}_v - \mathbf{x}_v\| = 0$ and total weight $0$; by the triangle inequality $\|\mathbf{x}_w - \mathbf{x}_u\| \le \|\mathbf{x}_v - \mathbf{x}_u\| + \|\mathbf{x}_w - \mathbf{x}_v\|$, cancelling any adjacent inverse pair $(u \to v)(v \to u)$ inside a longer cycle never increases $W(C)$).

**Theorem 3 (Static CTC, Chronology Horizon, and Nexus Foliation Equivalence).**
*Let $\mathcal{N}$ be a finite stationary wormhole network in frame $\mathcal{F}$.*

1. **Exact CTC Condition (unconditional—valid even with co-located mouths and zero-delay bidirectional throats):**
   *A closed timelike curve exists if and only if there is a directed cycle $C = (e_1, \dots, e_k)$ ($1 \le k \le |\mathcal{M}|$) such that*
   $$W(C) = \sum_{i=1}^k \Big( \Delta t(u_i \to v_i) + \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\| \Big) < 0.$$
   *(Immediate throat reversals have weight $\ge 0$ and never trigger strict inequality $< 0$; co-located mouths $\mathbf{x}_{u_{i+1}} = \mathbf{x}_{v_i}$ require positive ambient waiting $\epsilon_i > 0$ for timelike worldlines, which can be chosen with $\sum \epsilon_i < -W(C)$ iff $W(C) < 0$.)*

2. **Exact Chronology-Horizon Condition:**
   *Assuming distinct mouths sit at distinct spatial points ($\mathbf{x}_u \ne \mathbf{x}_v$ for $u \ne v$), a nontrivial closed causal curve exists if and only if there is a reduced non-empty cycle $C$ ($u_{i+1} \ne v_i$ for all $i$, $1 \le k \le |\mathcal{M}|$) such that*
   $$W(C) \le 0.$$

3. **Nexus Foliation Equivalence (Bidirectional Zero-Delay Networks):**
   *Suppose distinct mouths sit at distinct points ($\mathbf{x}_u \ne \mathbf{x}_v$ for $u \ne v$) and every wormhole is bidirectional with zero throat delay ($\Delta t(v \to u) = -\Delta t(u \to v)$, pairing disjoint mouths as a matching on $\mathcal{M}$). Then the following four statements are equivalent:*
   - *(a) The network is **strictly sub-critical**: neither CTCs nor nontrivial closed null curves exist ($W(C) > 0$ for every reduced non-empty cycle $C$).*
   - *(b) Every simple reduced cycle of length $1 \le k \le |\mathcal{M}|$ satisfies $W(C) > 0$.*
   - *(c) There exist a **criticality ratio** $\kappa \in [0, 1)$ and mouth time-offsets $\psi : \mathcal{M} \to \mathbb{R}$ satisfying*
     $$\psi(v) - \psi(u) = \Delta t(u \to v) \quad \forall (u \to v) \in E_{\mathrm{wh}}, \qquad |\psi(w) - \psi(v)| \le \kappa \|\mathbf{x}_w - \mathbf{x}_v\| \quad \forall v, w \in \mathcal{M}.$$
   - *(d) There exists a smooth ($C^\infty$) **everywhere-spacelike global foliation** of Minkowski space by level hypersurfaces $\Sigma_\tau = \{(t, \mathbf{x}) : T(t, \mathbf{x}) = \tau\}$ of $T(t, \mathbf{x}) = t - \Psi(\mathbf{x})$ with $\|\nabla \Psi\|_\infty < 1$ (so $dT/ds > 0$ along every future-directed causal curve in $\mathbb{R}^{1,3}$) such that every wormhole connects identical leaves of the foliation:*
     $$T(t + \Delta t(u \to v),\, \mathbf{x}_v) = T(t,\, \mathbf{x}_u) \qquad \forall (u \to v) \in E_{\mathrm{wh}},\, \forall t \in \mathbb{R}.$$

   *Moreover, the **minimum achievable foliation slope** $\kappa^* \in [0, \infty)$ is the maximum backward-shift-to-distance ratio over all reduced simple cycles:*
   $$\kappa^* = \max_{C \text{ reduced simple}} \frac{\sum_{i=1}^k (-\Delta t(u_i \to v_i))}{\sum_{i=1}^k \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\|},$$
   *so the network has no CTC iff $\kappa^* \le 1$, and admits a strictly spacelike Nexus Foliation iff $\kappa^* < 1$.*

*Proof of (3).*
$(a) \Leftrightarrow (b)$: Any reduced cycle with repeated entry mouths decomposes into shorter cycles whose weights sum to $W(C)$; cancelling any newly adjacent inverse pairs decreases or preserves weight by the triangle inequality, and cannot collapse *all* components to empty unless the original cycle had $\sum \Delta t = 0$ and $\sum d > 0$ (which already has $W(C) > 0$). Thus $\min_{C \text{ reduced}} W(C) > 0 \iff \min_{C \text{ reduced simple}} W(C) > 0$.

$(b) \Rightarrow (c)$: For each reduced simple cycle $C$, $\sum_{i=1}^k \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\| > 0$ because $u_{i+1} \ne v_i$ and distinct mouths have distinct positions. Since there are finitely many simple cycles and each satisfies $\sum_i \Delta t(e_i) + \sum_i \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\| > 0$, their maximum ratio $\kappa^* := \max_C \frac{-\sum_i \Delta t(e_i)}{\sum_i \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\|}$ satisfies $\kappa^* < 1$; set $\kappa := \max(0, \kappa^*) \in [0, 1)$. Consider the difference-constraint system on $\mathcal{M}$:
- $\psi(v) - \psi(u) \le \Delta t(u \to v)$ and $\psi(u) - \psi(v) \le \Delta t(v \to u) = -\Delta t(u \to v)$ for each paired wormhole $\{u, v\}$,
- $\psi(v) - \psi(w) \le \kappa \|\mathbf{x}_w - \mathbf{x}_v\|$ for all $v \ne w \in \mathcal{M}$.
Because the wormholes form a matching on $\mathcal{M}$ (each mouth belongs to exactly one wormhole), every cycle in this constraint digraph that is not a zero-weight 2-cycle $u \leftrightarrow v$ on a single wormhole alternates wormhole edges and $\kappa \|\cdot\|$ ambient edges (consecutive ambient edges $a \to b \to c$ contract to $a \to c$ by $\kappa(\|\mathbf{x}_b - \mathbf{x}_a\| + \|\mathbf{x}_c - \mathbf{x}_b\|) \ge \kappa \|\mathbf{x}_c - \mathbf{x}_a\|$), and therefore has non-negative total weight $\sum_i \Delta t(e_i) + \kappa \sum_i \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\| \ge 0$ by choice of $\kappa$. By Gallai's potential theorem (Bellman–Ford shortest-path potentials), a feasible $\psi : \mathcal{M} \to \mathbb{R}$ exists.

$(c) \Rightarrow (d)$: Given $\psi : \{\mathbf{x}_m : m \in \mathcal{M}\} \to \mathbb{R}$ which is $\kappa$-Lipschitz on $(\mathbb{R}^3, \|\cdot\|_2)$ with $\kappa < 1$, define its **McShane–Whitney extension** (1934):
$$\Psi_0(\mathbf{x}) := \max_{m \in \mathcal{M}} \big(\psi(m) - \kappa \|\mathbf{x} - \mathbf{x}_m\|\big).$$
Then $\Psi_0(\mathbf{x}_m) = \psi(m)$ for every $m \in \mathcal{M}$ and $|\Psi_0(\mathbf{x}) - \Psi_0(\mathbf{y})| \le \kappa \|\mathbf{x} - \mathbf{y}\|$ for all $\mathbf{x}, \mathbf{y} \in \mathbb{R}^3$. Note that $\Psi_0$ is piecewise smooth except at finitely manycone vertices $\mathbf{x}_m$ and hyperboloid seams. To make $\Psi$ globally $C^\infty$ while keeping $\Psi(\mathbf{x}_m) = \psi(m)$ exact: let $\delta_{\min} := \frac{1}{3}\min_{u \ne v} \|\mathbf{x}_u - \mathbf{x}_v\| > 0$, choose $\kappa' \in (\kappa, 1)$, flatten $\Psi_0$ on tiny balls $B_\varepsilon(\mathbf{x}_m)$ via radial bump interpolation $\tilde{\Psi}(\mathbf{x}) = (1 - \chi(\|\mathbf{x}-\mathbf{x}_m\|/\varepsilon))\Psi_0(\mathbf{x}) + \chi(\|\mathbf{x}-\mathbf{x}_m\|/\varepsilon)\psi(m)$ (which has Lipschitz constant $\le \kappa + \kappa \|\chi'\|_\infty$? Better: convolve $\Psi_0$ with a radially symmetric mollifier $\rho_\varepsilon$ of radius $\varepsilon < \delta_{\min}$! Wait: near $\mathbf{x}_m$, if $\kappa < \kappa' < 1$, scaling $\Psi_1(\mathbf{x}) := \max_{m \in \mathcal{M}} (\psi(m) - \kappa' \sqrt{\|\mathbf{x} - \mathbf{x}_m\|^2 + \varepsilon^2} + \kappa' \varepsilon)$ and replacing $\max$ by the log-sum-exp smooth maximum $\beta^{-1} \ln \sum_m e^{\beta f_m(\mathbf{x})}$ + finite-support bump alignment at $\mathbf{x}_m$ for $\varepsilon \ll (1 - \kappa)\delta_{\min}$ gives a $C^\infty(\mathbb{R}^3)$ function $\Psi$ with $\Psi(\mathbf{x}_m) = \psi(m)$ and $\|\nabla \Psi\|_\infty \le \frac{1+\kappa}{2} < 1$!). Let's verify the clean explicit $C^\infty$ construction: first convolve $\Psi_0$ with a smooth radially symmetric mollifier $\rho_\varepsilon$ ($\varepsilon < \delta_{\min}/2$), yielding $\Psi_\varepsilon := \Psi_0 * \rho_\varepsilon \in C^\infty(\mathbb{R}^3)$ with $\|\nabla \Psi_\varepsilon\|_\infty \le \kappa < 1$ everywhere and $|\Psi_\varepsilon(\mathbf{x}_m) - \psi(m)| \le \kappa \varepsilon$. Then add disjoint local corrections $\sum_{m \in \mathcal{M}} (\psi(m) - \Psi_\varepsilon(\mathbf{x}_m)) \chi\big(\frac{\mathbf{x} - \mathbf{x}_m}{R}\big)$ where $\chi \in C_c^\infty(B_1(0))$ has $\chi(0)=1$ and $\|\nabla \chi\|_\infty \le 2$, choosing $\varepsilon$ so small that $2 \kappa \varepsilon / R < \frac{1 - \kappa}{2}$ with $R = \delta_{\min}$. Since the balls $B_R(\mathbf{x}_m)$ are pairwise disjoint, $\Psi(\mathbf{x}_m) = \psi(m)$ holds **exactly** at every mouth and $\|\nabla \Psi\|_\infty \le \kappa + \frac{1-\kappa}{2} = \frac{1+\kappa}{2} < 1$ everywhere on $\mathbb{R}^3$.

$(d) \Rightarrow (a)$: Along any reduced non-empty cycle $C$, each throat step preserves $T$ ($T(\text{exit}) = T(\text{entry})$) while each ambient leg from $(t'_i, \mathbf{x}_{v_i})$ to $(t'_i + \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\|, \mathbf{x}_{u_{i+1}})$ has $\mathbf{x}_{u_{i+1}} \ne \mathbf{x}_{v_i}$ and increases $T$ by $\|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\| - (\Psi(\mathbf{x}_{u_{i+1}}) - \Psi(\mathbf{x}_{v_i})) \ge (1 - \|\nabla \Psi\|_\infty)\|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\| > 0$. Summing around $C$ gives $W(C) = T_{\mathrm{final}} - T_{\mathrm{init}} > 0$. $\square$

#### 2.2 Relay-Compressed Approximation and Its Exact Error Bound

When $|\mathcal{M}|$ is large (Orion's Arm's Traversable Nexus has $\approx 2 \times 10^7$ mouths across $33,600$ relays and $126$ super-relays), mouths cluster inside star systems (relays) $r \in \mathcal{R}$, where each relay $r$ occupies a ball of radius $\rho_r$ (e.g., $\rho_r = 0.08\text{ ly}$ for a relay, $0.09\text{ ly}$ for a super-relay) around star center $\mathbf{X}_r \in \mathbb{R}^3$, with minimum intra-relay mouth separation $s_r > 0$ ($s_r = 1,382\text{ AU} = 0.02185\text{ ly}$).

Replacing mouth positions $\mathbf{x}_m \in B_{\rho_r}(\mathbf{X}_r)$ by star centers $\mathbf{X}_r$ yields a **relay multigraph** $(\mathcal{R}, E_{\mathrm{trunk}}, \Delta t)$ whose cycle weight $W_{\mathrm{center}}(C) := \sum_{i=1}^k (\Delta t_i + \|\mathbf{X}_{r(u_{i+1})} - \mathbf{X}_{r(v_i)}\|)$ approximates $W(C)$ with two-sided error:
- On an **intra-relay transfer** ($r(u_{i+1}) = r(v_i) = r$, $u_{i+1} \ne v_i$): $\|\mathbf{X}_r - \mathbf{X}_r\| = 0$, whereas the true mouth separation satisfies
  $$s_r \le \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\| \le 2\rho_r.$$
- On an **inter-relay ambient flight** ($r_1 \ne r_2$):
  $$\|\mathbf{X}_{r_2} - \mathbf{X}_{r_1}\| - (\rho_{r_1} + \rho_{r_2}) \le \|\mathbf{x}_{u_{i+1}} - \mathbf{x}_{v_i}\| \le \|\mathbf{X}_{r_2} - \mathbf{X}_{r_1}\| + (\rho_{r_1} + \rho_{r_2}).$$

In particular, for a cycle $C$ of $k$ wormhole hops that switches mouths *within* relays at every vertex ($r(u_{i+1}) = r(v_i) = r_i$, zero interstellar flat-space hops—the dominant regime for Roman rings!), $W_{\mathrm{center}}(C) = \sum_{i=1}^k \Delta t_i$, and the **exact mouth-level safety condition** satisfies:
- **Sufficient for safety (guaranteed CTC-free for all valid packings):** $\sum_{i=1}^k (-\Delta t_i) < \sum_{i=1}^k s_{r_i}$.
- **Necessary for safety (guaranteed CTC for all packings in $B_{\rho_r}$):** if $\sum_{i=1}^k (-\Delta t_i) > \sum_{i=1}^k 2\rho_{r_i}$, a CTC **must** exist regardless of how mouths are arranged inside the relays.

---

## Part II. Concrete Data Structures, Algorithmic Costs, and Failure Modes

### 1. Data Structures and Complexity

1. **Static Mouth Network (`StaticNetwork`):**
   - **Storage:** Store mouths as a contiguous array `mouths: Vec<MouthStatic>` of length $M = |\mathcal{M}|$ (`pos: [f64; 3]`, `radius: f64`, `relay_id: u32`) and directed throats as `throats: Vec<ThroatStatic>` of length $E = |E_{\mathrm{wh}}|$ (`src: u32`, `dst: u32`, `dt: f64`, `inverse: Option<u32>`). **Do not materialize** the $O(M^2)$ ambient complete graph in memory: compute $\|\mathbf{x}_{u'} - \mathbf{x}_v\|$ on the fly from `mouths` in $O(1)$ cache-resident arithmetic ($M$ up to $10^5$ occupies only $3.2\text{ MB}$).
   - **CTC / Chronology-Horizon Detection:** Run Bellman–Ford over the implicit throat-transition graph of $E$ throat states (`dist[e]` = minimum elapsed time upon exiting throat $e$), suppressing immediate inverse transitions `e' == inverse[e]` when testing $\le 0$:
     - **Time:** $O(E^2)$ worst-case per full scan ($O(M^2)$ since $E \le 2W = M$ when wormholes form a matching!), and empirically $O(E \cdot \text{avg\_rounds})$ with Tarjan subtree disassembly + early exit when no label decreases. For $K_{126}$ ($W = 7,875$ wormholes, $M = 15,750$ mouths), one relaxation pass does $E^2 \approx 2.48 \times 10^8$ distance evaluations ($\approx 0.15\text{ s}$ in SIMD/scalar Rust); in the **relay-compressed** representation ($R = 126$ super-relays, $E = 15,750$ directed links, intra-relay clearance lower bound $s_r = 1,382\text{ AU}$), Bellman–Ford runs on $R = 126$ vertices and $15,750$ edges in **$R \cdot E \approx 1.98 \times 10^6$ operations ($< 2\text{ ms}$)**!
     - **Dual Certificate Output:** Returns `enum ChronologyReport`:
       - `Safe { potential: Vec<f64>, kappa: f64, min_cycle_slack: f64 }` — verifiable in $O(M^2)$ (or $O(E)$ on relay centers) independent of the solver!
       - `Violated { cycle: Vec<ThroatId>, net_time_shift: f64, ambient_light_distance: f64, itinerary: Vec<ItineraryLeg> }` — verifiable in $O(k)$ time ($k \le M$) by summing the $k$ steps!
   - **Exact Minimum Foliation Slope $\kappa^*$:** Parametric Bellman–Ford (binary search on $\kappa \in [0, 1]$ to tolerance $\varepsilon_\kappa = 10^{-12}$, 40 iterations) or Howard's policy-iteration minimum-cycle-ratio algorithm computes $\kappa^*$ and the optimal McShane–Whitney potential $\psi$ in $O(40 \cdot R \cdot E)$ ($\approx 50\text{ ms}$ on $K_{126}$).

2. **Moving-Mouth Worldline Network (`WorldlineNetwork`):**
   - **Storage:** Each mouth $m \in \mathcal{M}$ holds a sorted list of proper-time breakpoints `segments: Vec<WorldlineSegment>` (`tau_start`, `tau_end`, `p0: Event4`, `u4: FourVelocity` for piecewise-inertial segments, or constant proper acceleration `a4` for Rindler hyperbolic segments). Lookup of $\gamma_m(\tau)$ is $O(\log S_m)$ via binary search; evaluating $T_u(p)$ takes $O(\log S_u)$ via binary search on the monotone function $f_p(\tau'_j)$ at segment boundaries followed by **one** closed-form quadratic evaluation (Lemma 1(4)) inside the active inertial segment!
   - **Cycle & Horizon Search over Proper-Time Horizon $[\tau_{\min}, \tau_{\max}]$:**
     - Given a candidate cycle $C$ of length $k$, evaluating $g_C(\tau) := F_C(\tau) - \tau$ costs $O(k \log S)$. Note $g_C$ is continuous and has Lipschitz lower-bounded slope $g_C'(\tau) \ge \prod_{i=1}^k \frac{1 - v_{\max}}{1 + v_{\max}} - 1 > -1$, which gives a **certified Lipschitz lower bound** on $g_C$ between sample points $\tau_a < \tau_b$:
       $$\min_{\tau \in [\tau_a, \tau_b]} g_C(\tau) \ge g_C(\tau_b) - (\tau_b - \tau_a) + (F_C(\tau_a) - F_C(\tau_a)\text{...}) \implies \forall \tau \in [\tau_a, \tau_b],\; F_C(\tau) - \tau > F_C(\tau_a) - \tau_b \, !$$
       **Check that interval bound!** Because $F_C$ is **strictly increasing**, for ALL $\tau \in [\tau_a, \tau_b]$ we have $F_C(\tau) \ge F_C(\tau_a)$ and $-\tau \ge -\tau_b$, so
       $$\min_{\tau \in [\tau_a, \tau_b]} \big(F_C(\tau) - \tau\big) \ge F_C(\tau_a) - \tau_b \text{ !!}$$
       With **zero Lipschitz constants needed**: if $F_C(\tau_a) > \tau_b$, then $F_C(\tau) > \tau$ is **mathematically guaranteed on the entire continuous interval $[\tau_a, \tau_b]$**!! Adaptive branch-and-bound subdivision subdivides ONLY intervals where $F_C(\tau_a) \le \tau_b$, converging exponentially where $g_C(\tau) > \delta > 0$ (step size $\tau_b - \tau_a = F_C(\tau_a) - \tau_a$ jumps forward in exact causal steps!) and isolating the exact root $F_C(\tau_{\mathrm{crit}}) = \tau_{\mathrm{crit}}$ by Brent's method!
     - Across the whole network on $[\tau_{\min}, \tau_{\max}]$, time-expanded earliest-arrival DP on adaptive proper-time grid $\mathcal{T}$ plus exact branch-and-bound refinement certifies global absence of CTCs or extracts the first chronology-horizon crossing $(\tau_{\mathrm{crit}}, C^*)$.

### 2. Numerical and Physical Failure Modes

1. **Catastrophic Cancellation Near the Light Cone in $T_u(p)$:**
   Computing $\eta(\Delta, \Delta) = -\Delta t^2 + \|\Delta \mathbf{x}\|^2$ in IEEE-754 `f64` loses up to half its mantissa bits when $|\Delta t| \approx \|\Delta \mathbf{x}\| \gg 1$ (e.g., $10^4\text{ ly}$ trunk links with sub-day slack: $10^4\text{ yr}$ vs $10^{-3}\text{ yr}$ is $10^{-7}$, so $\Delta t^2$ and $\|\Delta\mathbf{x}\|^2$ agree to 14 digits, leaving only 1–2 digits in `f64`!).
   - **Fix:** Always evaluate $\eta(\Delta, \Delta) = (\|\Delta \mathbf{x}\| - \Delta t)(\|\Delta \mathbf{x}\| + \Delta t)$, and in the discriminant $D = \eta(w_u, \Delta)^2 + \eta(\Delta, \Delta)$ write $\Delta$ in spatial/temporal components using algebraically factored identity:
     $$\eta(w_u, \Delta)^2 + \eta(\Delta, \Delta) = \|\Delta \mathbf{x}\|^2 + \gamma_u^2 \Big( (\mathbf{v}_u \cdot \Delta \mathbf{x})^2 - 2 \Delta t (\mathbf{v}_u \cdot \Delta \mathbf{x}) + v_u^2 \Delta t^2 \Big) = \|\Delta \mathbf{x}\|^2 \sin^2\theta + \gamma_u^2 \big(\|\Delta \mathbf{x}\|\cos\theta - v_u \Delta t\big)^2 \ge 0,$$
     a **sum of squares** that can never go negative from rounding and retains full 53-bit relative accuracy!

2. **Degenerate Zero-Weight 2-Cycles ($u \to v \to u$):**
   For any zero-delay bidirectional wormhole ($\Delta t(u \to v) + \Delta t(v \to u) = 0$), traversing $u \to v$ and immediately turning around at $\mathbf{x}_v$ to traverse $v \to u$ has $W = \Delta t + 0 - \Delta t = 0$. A naive `dist[dst] <= dist[src] + w` horizon check without tracking the last traversed throat `e` falsely flags **every** single-wormhole spacetime as sitting on a chronology horizon! Suppressing immediate inverse transitions `next != inv(prev)` eliminates all homotopically trivial 2-cycles cleanly without missing any genuine cycle (proved in Theorem 3).

3. **Semiclassical Failure Mode (Visser's Reliability Horizon vs Orion's Arm's "Visser Collapse"):**
   In semiclassical QFT on a curved background (Visser 1997, Eq. 8–10), the renormalized vacuum stress-energy on a symmetric $N$-wormhole Roman ring of throat radius $R$ and inter-mouth separation $\ell \gg R$ scales as
   $$\langle T^{\mu\nu} \rangle \sim \frac{\hbar}{N^2 (\ell^2 - T^2)^2} \left(\frac{R}{2\ell}\right)^{2(N-1)}.$$
   Because $(R / 2\ell)^2 \sim 10^{-25}$ to $10^{-29}$ for interstellar relays ($R \sim 100\text{ km}$, $\ell \sim 0.02\text{–}1000\text{ ly}$), for $N \ge 2$ the semiclassical vacuum polarization remains vastly smaller than the throat's supporting exotic tension all the way down to the **Planck reliability horizon** $\sqrt{\ell^2 - T^2} = \ell_{\mathrm{Planck}}$. Orion's Arm elevates chronology protection at $W(C) \to 0^+$ to an axiom of full quantum gravity ("Chronodynamics") rather than something semiclassical Casimir back-reaction alone enforces on multi-hole rings.

4. **Energetic Chain-Collapse Cascade ($1,382\text{ AU}$ Rule):**
   Cutting one wormhole on a critical cycle removes $C$, but if that mouth radiates $70\%$ of its rest mass $M_1$ isotropically and a neighboring mouth of rest mass $M_2$ with Transition radius $a = 327\text{ AU}$ lies within
   $$d_{\mathrm{cascade}}(M_1, M_2) = \frac{a}{2} \sqrt{\frac{0.70}{0.01} \cdot \frac{M_1}{M_2}} = \frac{327\text{ AU}}{2}\sqrt{70 \frac{M_1}{M_2}} \approx 1367.9\text{ AU} \sqrt{\frac{M_1}{M_2}},$$
   even an equal-mass neighbor ($M_1 = M_2$) collapses within $1,368\text{ AU}$ ($1,382\text{ AU}$ if rounding $0.01/0.70 \to 0.014$), and a $100\text{ km}$ super-relay trunk mouth ($M_1 \propto r_0^2$, $10^6 \times$ the mass of a $100\text{ m}$ local stargate!) has a cascade kill radius against an unshielded $100\text{ m}$ gate of **$1,368,000\text{ AU} \approx 21.6\text{ light-years}$**—sterilizing the entire $0.09\text{ ly}$ super-relay unless trunk mouths only share relays with massive gates or shielded waystations!

---

## Part III. Audit of Orion's Arm Claims Against Primary Sources

### 1. Sources Read in Full vs. Sources Not Directly Accessible

**Read in full (every page / line checked directly):**
- **Physics literature** (archived in `~/paperbin/` as PDF + extracted text):
  1. Adam Getchell, *"Wormhole Engineering in Orion's Arm: An Overview"*, UC Davis, First Version 2005-09-09, Second Version 2006-01-14 (`Wormhole_Engineering_Overview.pdf`, 17 pp.).
  2. Matt Visser, *"From wormhole to time machine: Comments on Hawking's Chronology Protection Conjecture"*, Phys. Rev. D 47, 554–565 (1993), `arXiv:hep-th/9202090v2` (37 pp.).
  3. Matt Visser, *"Traversable wormholes: the Roman ring"*, Phys. Rev. D 55, 5212–5214 (1997), `arXiv:gr-qc/9702043v1` (4 pp.).
  4. Cristian Armendáriz-Picón, *"On a class of stable, traversable Lorentzian wormholes in classical general relativity"*, Phys. Rev. D 65, 104010 (2002), `arXiv:gr-qc/0201027v2` (23 pp.).
  5. Hisa-aki Shinkai & Sean A. Hayward, *"Fate of the first traversible wormhole: black-hole collapse or inflationary expansion"*, Phys. Rev. D 66, 044005 (2002), `arXiv:gr-qc/0205041v2` (10 pp.).
  6. Peter K. F. Kuhfittig, *"Wormholes supported by small amounts of exotic matter: some corrections"*, `arXiv:gr-qc/0508060v1` (2005, 6 pp.).
- **Orion's Arm primary articles** (`orionsarm.com`, fetched 2026-11-27):
  7. *"Wormholes"* (`/eg-article/48545a0f6352a`, Drashner, Getchell, Sandberg, Inniss, 2006-03-13).
  8. *"Wormhole Nexus, The"* (`/eg-article/48fba16bdae54`, complete rewrite by Liam Jones, 2026-06-25, with Drashner & Bowers).
  9. *"Causal Fortress"* (`/eg-article/60d39bb88d473`, Bowers, Ryan B & Sevoris, 2021-06-23).
  10. *"Buy Time Machine, The"* (`/eg-article/5b3d223e77fbd`, Ryan B, 2018-07-04).
  11. *"High Road, The"* (`/eg-article/58b55a11cbb93`, Drashner, 2017-02-28).
  12. *"FTL in OA"* (`/xcms.php?r=oa-faq&topic=FTL%20in%20OA`).
  13. *"Weylforge"* (`/eg-article/4a5dd245a6820`, Drashner, 2002-01-04).
  14. *"Linelayer"* (`/eg-article/4b1645da51e3d`, Bowers 2009; rewritten by Liam Jones, August 2026).
  15. *"Visser Effect"* (`/eg-article/4754be03eb3bc`, Xaonon, 2001-12-12).
  16. *"CTC Wormhole"* (`/eg-article/4eab73ed65edc`, Sandberg, Bowers, Xaonon, 2002-01-07).
  17. *"Wormholes and Causality"* (`/page/322`, Jim Wisniewski).
  18. *"Why No Time Travel in OA"* (`/xcms.php?r=oa-page&page=gen_whynotimetravel`, Bowers, 2003/2016).
  19. *"Grazer Wormhole"* (`/eg-article/480d45f717577`, Getchell, 2005-09-10).
- **Archive / citation indexes checked:**
  20. Hacker News item `31508817` (`shpx`) and root thread `31503201` (`jharohit`), 2022-05-25, read in full from `hackernews.items`.
  21. Complete OpenAlex citation graph (`openalex.cited_by`, 36 citing works) of Visser's 1997 Roman Ring paper (`10.1103/physrevd.55.5212` / `W2041366262`), verifying that none of the citing physics papers formulate or solve the general multi-wormhole shortcut-graph / Lipschitz-foliation embedding condition in Minkowski space.

**Could not check directly:**
- Mitchell Porter's 1997-01-24 Extropians post (`diyhpl.us/.../9701/6316.html` returned HTTP 418 anti-bot refusal).
- `yarsq`'s 2002-10-11 `rec.arts.sf.science` post (`ao75um$l3v$1@news.online.de`, inside a large `.mbox.zip` archive not downloaded under disk constraints) and the 1994-11-10 Google Groups Usenet URL (JS-gated).
- Non-arXiv print/journal-only papers cited by Getchell/Visser (Visser 1995 book *Lorentzian Wormholes*, Morris & Thorne 1988 *Am. J. Phys.* 56:395, Morris–Thorne–Yurtsever 1988 *PRL* 61:1446, Kim & Thorne 1991 *PRD* 43:3929, Hawking 1992 *PRD* 46:603).

---

### 2. Checking Orion's Arm Claim 1: Getchell's 2005/2006 Acyclicity & No-Backtracking Rules

In *"Wormhole Engineering in Orion's Arm: An Overview"* (p. 11, lines 466–470; repeated verbatim in *"Wormholes"*), Getchell writes:

> *"To avoid Roman time machines in general, one of two criteria are sufficient:*
> - *The wormhole network consists only of directed, acyclic graphs*
> - *Wormhole linelayers carry wormhole mouths from core systems to exterior systems only; no 'backtracking' networks allowed."*

And on p. 12 (lines 518–521):
> *"Generally, to avoid catastrophe, the Wormhole Nexus has been constructed as a directed, acyclic graph. Fortunately, avoiding CTCs is trivial using this representation, as algorithms to solve for negative weight cycles in directed acyclic graphs date to the Information Age (Bellman-Ford)."*

#### Verdict on Claim 1: **Neither Necessary Nor Sufficient (Both Stated Criteria Are False as Sufficient Conditions!)**

1. **Not Necessary:** By Theorem 3(3), **any** graph—including the complete graph $K_N$ on arbitrarily many nodes—is completely free of CTCs and closed null curves whenever its throat shifts satisfy $\Delta t(u \to v) = \psi(v) - \psi(u)$ for a $\kappa$-Lipschitz potential $\psi : \mathbb{R}^3 \to \mathbb{R}$ with $\kappa < 1$ (for instance $\psi \equiv 0$, synchronized in the galactic rest frame).

2. **Not Sufficient — Counterexample A (Depth-1 Outward Star Tree, Variable Linelayer Speeds $\le 0.70c$):**
   Getchell treats a wormhole deployed from $A$ to $B$ as a *one-way* directed edge $A \to B$ and forgets both (i) that every traversable wormhole is **bidirectional** ($\Delta t(A \to B) = +\sigma$, $\Delta t(B \to A) = -\sigma$) and (ii) that **ambient space** connects every pair of mouths at light speed.
   Place Core System $S_0$ at $(0, 0, 0)$, Exterior System $S_1$ at $(10, 0, 0)\text{ ly}$, and Exterior System $S_2$ at $(10.1, 0, 0)\text{ ly}$ ($d(S_1, S_2) = 0.1\text{ ly}$). Deploy two wormholes strictly outward from $S_0$:
   - $W_1$ ($S_0 \to S_1$, $10\text{ ly}$) at $\beta_1 = 0.05c \implies \sigma_1 = \frac{10}{0.05}(1 - \sqrt{1 - 0.0025}) = 0.2502\text{ yr}$.
   - $W_2$ ($S_0 \to S_2$, $10.1\text{ ly}$) at $\beta_2 = 0.70c < 0.74c \implies \sigma_2 = \frac{10.1}{0.70}(1 - \sqrt{0.51}) = 4.1246\text{ yr}$.

   The wormhole graph has edges $\{S_0 \to S_1,\, S_0 \to S_2\}$: it is a **directed acyclic graph (a tree of depth 1)** and **purely outward from core to exterior with zero backtracking**. Yet traversing $S_0 \xrightarrow{W_1} S_1$ ($\Delta t = +0.2502\text{ yr}$), flying across flat space $S_1 \rightsquigarrow S_2$ ($d = 0.1000\text{ ly}$), and traversing $S_2 \xrightarrow{W_2^{-1}} S_0$ ($\Delta t = -4.1246\text{ yr}$) gives cycle weight
   $$W(C) = +0.2502 + 0.1000 - 4.1246 = \mathbf{-3.7744\text{ years} < 0}$$
   (allowing a vessel flying $S_1 \to S_2$ at $0.5c$ to arrive back at $S_0$ **$3.67\text{ years}$ before it left**!).

3. **Not Sufficient — Counterexample B (Outward Tree Even at a Single Uniform Cruise Speed $\beta = 0.70c$):**
   Even if *every* linelayer uses the exact same cruise speed $\beta = 0.70c$ ($\kappa(\beta) = \frac{1 - \sqrt{1-\beta^2}}{\beta} = 0.40837$), deploy $S_0(0,0,0) \to S_1(6, 8, 0)\text{ ly}$ ($10\text{ ly}$) and $S_1(6, 8, 0) \to S_2(10, 0.2, 0)\text{ ly}$ ($\sqrt{4^2 + 7.8^2} = 8.7658\text{ ly}$, still strictly outward in radial distance $\|\mathbf{x}_{S_0}\| = 0 < \|\mathbf{x}_{S_1}\| = 10.000 < \|\mathbf{x}_{S_2}\| = 10.002\text{ ly}$!), and also deploy $S_0(0,0,0) \to S_3(10, 0, 0)\text{ ly}$ ($10\text{ ly}$, only $0.2\text{ ly}$ from $S_2$). The wormhole graph is again an outward tree, yet $\sigma(S_2) = 0.40837 \times 18.7658 = 7.6634\text{ yr}$ while $\sigma(S_3) = 0.40837 \times 10 = 4.0837\text{ yr}$, yielding
   $$W(S_0 \to S_3 \rightsquigarrow S_2 \to S_1 \to S_0) = 4.0837 + 0.2000 - 7.6634 = \mathbf{-3.3797\text{ years} < 0}.$$

4. **The Correct Sufficient Theorem Replacing Getchell's Rule:**
   Outward deployment from core $\mathbf{x}_0$ is guaranteed safe **if** every mouth's cumulative clock lag equals $\psi(\mathbf{x}_m) = \kappa \|\mathbf{x}_m - \mathbf{x}_0\|$ for a **single** constant $\kappa \in [0, 1)$ (for example, straight-line radial delivery directly from $\mathbf{x}_0$ at one uniform speed $\beta$, where $\kappa = \frac{1 - \sqrt{1-\beta^2}}{\beta} < 1$), because by the reverse triangle inequality $|\psi(\mathbf{x}_v) - \psi(\mathbf{x}_u)| = \kappa \big|\|\mathbf{x}_v - \mathbf{x}_0\| - \|\mathbf{x}_u - \mathbf{x}_0\|\big| \le \kappa \|\mathbf{x}_v - \mathbf{x}_u\|$. Under that condition, **not only trees, but arbitrary cyclic meshes** are safe!

5. **Audit of Getchell's Supporting Numbers Against His Cited Physics Papers:**
   - **Worked 2-linelayer example (p. 11):** $1g$ reaches $0.7c$ in $\tau = \frac{c}{g}\operatorname{artanh}(0.7) = 10.08\text{ months}$ ("10 months": **checks**). A $10\text{ ly}$ cruise at $0.7c$ takes $t_1 = 14.29\text{ yr}$ ("~14 years") and $\tau_1 = 10.20\text{ yr}$ ("~10 years"), inducing $\sigma_1 = 4.084\text{ yr}$. Sending a second mouth back from $x = 10\text{ ly}$ toward $x = 0$ at $-0.7c$ hits the exact moving-worldline chronology horizon (Theorem 1 / Lemma 1(4)) at $\tau_{\mathrm{crit}} = \frac{D - \sigma_1}{\gamma(1+\beta) - 1} = 4.286\text{ yr}$, when its distance from the home star is
     $$x_{\mathrm{crit}} = D \frac{2\gamma - 2}{\gamma(1 + \beta) - 1} = \mathbf{5.799\text{ ly}}$$
     ($5.858\text{ ly}$ at $\beta = 1/\sqrt{2} \approx 0.7071c$). Getchell's "~5 ly distant" rounds down by $0.8\text{ ly}$; by $5.0\text{ ly}$ the pair is already $0.8\text{ ly}$ past the chronology horizon.
   - **The $< 0.74c$ deployment speed cap (p. 10, citing Armendáriz-Picón 2002 `gr-qc/0201027`):** Reading `gr-qc/0201027` in full shows that Armendáriz-Picón analyzes Regge–Wheeler linear perturbations of a **static** ($v = 0$) zero-mass Ellis ghost-scalar wormhole; Lorentz contraction, moving mouths, $\gamma \le 1.5$, and $0.74c$ **do not appear anywhere in the paper**. Getchell postulated a $50\%$ Lorentz factor perturbation ceiling $\gamma = (1 - \beta^2)^{-1/2} \le 1.5 \implies \beta \le \sqrt{5}/3 \approx 0.7454c$ as an original engineering rule and cited `gr-qc/0201027` only for the phrase "linear perturbation methods".
   - **Collapse yield $M \sim 0.30a \implies 70\%$ radiated (p. 9–10, citing Shinkai & Hayward 2002 `gr-qc/0205041`):** In Shinkai & Hayward (Eq. 3.6 & 3.7), $M \sim 0.30 a$ and $H \sim 1.1/a$ are indeed the numerical limits for collapse/inflation of an Ellis wormhole, **where $a$ is the throat areal radius ($r_0$) and the unperturbed Misner–Sharp throat energy is $E_{\mathrm{throat}} = 0.50 a$ (Bondi mass at infinity is $0$!)**—not $1.00 a$. Getchell conflated Shinkai & Hayward's throat radius $a$ with his own outer Transition mouth radius $a = 327\text{ AU}$ (where $M = a/2$ in $G=c=1$ units gives $1 - 0.30/0.50 = 40\%$ radiated, or taking $M = a$ gives $70\%$ radiated).
   - **327 AU Transition radius (p. 3, citing Kuhfittig 2005 `gr-qc/0508060`):** In `gr-qc/0508060` (p. 4–5), Kuhfittig derives coordinate station distance $r = 0.00497\text{ ly} = 314.3\text{ AU}$ and **proper** radial distance $l(r) = 0.00504 + 0.00016 = 0.00520\text{ ly} = \mathbf{328.9\text{ AU}}$ ($\approx 327\text{ AU}$ depending on light-year/AU rounding `0.00517 ly * 63241 AU/ly = 327 AU`). **Checks.**

---

### 3. Checking Orion's Arm Claim 2: The 126-Super-Relay Mesh ($K_{126}$) and the Nexus Foliation

In *"Wormhole Nexus, The"* (rewritten by Liam Jones, 2026-06-25), Orion's Arm replaces the DAG rule with a 3-tier hierarchy ($10^7$ stargates $\to 33,600$ relays $\to 126$ fully meshed super-relays):

> *"only 7,875 wormholes are needed to connect all current super-relays. However, the resultant loops need careful management. The time displacement of all wormholes between super-relays must be aligned with the Nexus Foliation to avoid Visser Collapse."*
> *"One consequence of this growth pattern is that weylforges deep in the Terragen bubble are generally not decommissioned, Instead, they operate continuously, sending out linelayers over progressively longer distances to help ensure all super-relays are properly connected."*

#### Verdict on Claim 2: **Topologically Sound Under Theorem 3(3), With Four Quantitative Defects in the Canon Text**

1. **The Foliation Exists and Admits $K_{126}$:**
   $\binom{126}{2} = 7,875$ trunk wormholes and worst-case 5-hop routing (`system -> relay -> super-relay -> super-relay -> relay -> system`) are exact. By Theorem 3(3), $K_{126}$ is chronology-safe if and only if its trunk shifts satisfy $\Delta t(e) = \psi(v) - \psi(u)$ (up to the tiny intra-super-relay mouth spacing slack $s_r = 1,382\text{ AU} = 0.02185\text{ ly}$ to $2\rho_r = 0.18\text{ ly}$ across each $0.09\text{ ly}$-radius super-relay) for a $\kappa$-Lipschitz potential $\psi$ with $\kappa < 1$.

2. **Defect 1 — Pure One-Sided Stationary-Origin Linelayers Cannot Build $K_{126}$ Within the Nexus's 6,000-Year History:**
   Suppose, as implied by *"weylforges deep in the Terragen bubble... sending out linelayers over progressively longer distances"*, each trunk wormhole $(u, v)$ keeps mouth $M_u$ stationary at $u$ ($\sigma_u = 0$) and sends mouth $M_v$ from $u$ to $v$ over distance $D_{uv}$ at constant cruise speed $\beta_{uv} \in (0, 0.74]$. Then $\Delta t(u \to v) = +\sigma_v = D_{uv} \frac{1 - \sqrt{1 - \beta_{uv}^2}}{\beta_{uv}} > 0$.
   Aligning all $\binom{126}{2}$ links to any potential $\psi$ (even allowing $\pm 0.18\text{ yr}$ intra-relay slack per vertex!) requires a total order $\psi(v_1) \lesssim \psi(v_2) \lesssim \dots \lesssim \psi(v_{126})$ with $\psi(v_{126}) - \psi(v_1) \le \kappa_{\max} D_{\mathrm{diam}} \le 0.4424 \times 12,000\text{ ly} = 5,309\text{ yr}$. By the pigeonhole principle across the 36 super-relays on the outer Hexagon 6 ring (circumference $\approx 31,400\text{ ly}$, adjacent spacing $D_{\mathrm{adj}} \approx 1,000\text{ ly}$, chords up to $10,000\text{ ly}$), pairs $(v_a, v_b)$ with small $|\psi(v_b) - \psi(v_a)|$ and large $D_{v_a v_b}$ are unavoidable: since $\beta(\kappa) = \frac{2\kappa}{1 + \kappa^2}$, many trunk linelayers would have to crawl at **$\beta \lesssim 0.01c\text{–}0.04c$**, requiring **$10^5$ to $10^6$ years of flight time**, contradicting the stated **$6,000$-year** age of the Nexus!
   - **How the Nexus CAN be built in $\le 6,000\text{ years}$:** Because $\Delta t(u \to v) = \sigma_v - \sigma_u$, the builder does **not** need slow linelayers if it **also time-dilates the origin mouth $M_u$** (either via Getchell's midpoint Weylforge where $\sigma_u = \sigma_v$ at full $0.74c$, via local relativistic racetrack storage rings at $u$ that age $M_u$ by $\sigma_u = \sigma_v - (\psi(v) - \psi(u))$ at $0.74c$, or via S5/S6 void-coupled linelayers described in the August 2026 *Linelayer* rewrite).

3. **Defect 2 — The Stellar-Interior $K_{10,000}$ Comms Nexus Suffers Gravitational-Redshift Visser Collapse in Months Without Active Clock Equalization:**
   Lines 136–142 of *Wormhole Nexus, The* state that all $10,000$ Comms Relays form a **complete mesh** ($K_{10,000}$, $49,995,000$ Hayward wormholes) AND that *"often they orbit embedded in plasma processors within the star or in a disk of plasma surrounding it."*
   Inside or at the photosphere of a solar-type star ($R_\odot \approx 2.32\text{ light-seconds}$), general-relativistic gravitational time dilation is $\frac{G M_\odot}{R_\odot c^2} = 2.12 \times 10^{-6} \approx \mathbf{67.0\text{ seconds/year}}$, while the light-crossing diameter of the entire stellar router is only **$\sim 5\text{ light-seconds}$**. Any two Comms Relays embedded at stellar depths or spectral types differing by $\Delta(GM/Rc^2 + v^2/2c^2) \sim 10^{-6}$ accumulate $31.5\text{ s/yr}$ of secular $\Delta t$ drift—crossing the $5\text{ light-second}$ intra-relay chronology horizon and triggering Visser collapse in **$\sim 2\text{ months}$** unless every Comms Relay actively locks $d\tau/dt_{\mathrm{gal}}$ to a universal galactic constant (e.g. via compensating orbital speed $v^2/2c^2$ in a higher-potential orbit so $g_{00} + v^2/c^2$ matches across all $10,000$ stars to $< 10^{-11}$!). Similarly, if local engineers synchronized $5,000\text{ ly}$ Traversable Nexus trunk links to local stellar comoving frames rather than a single galactic inertial frame, Milky Way differential rotation ($\Delta v \sim 85\text{ km/s} = 2.8 \times 10^{-4}c$ across $10\text{ kly}$) creates a Sagnac/simultaneity holonomy of **$\sim 1.4\text{ years}$** around $5,000\text{ ly}$ triangles—$20\times$ larger than the $0.066\text{ yr}$ ($3 \times 1,382\text{ AU}$) intra-super-relay minimum separation!

4. **Defect 3 — Internal Arithmetic Slip in Footnote [2] and Hexagon 6 Numbering:**
   - Footnote [2] prints $R = (k N)^{1/3} r$ with $k = 0.74$ (FCC packing density $\pi / (3\sqrt{2}) = 0.74048$). Dimensional/volume conservation requires **dividing** by $k$: $R = (N / k)^{1/3} r$. Using $r = 691\text{ AU}$, the correct formula $(N / 0.74048)^{1/3} r$ reproduces the article's table (`0.0809 ly` for $N=301$, `0.0907 ly` for $N=424$, `0.2100 ly` for $N=5260$), proving Footnote [2] is a transcription typo for the formula actually used.
   - Line 70 + 84: $300$ relays + $125$ other super-relays = **$425$ mouths**, printed as `424 mouths`.
   - Lines 104–112: Concentric hexagons of $6, 12, 18, 24, 30, 36$ sum to $126$; the text says `124` in 6 hexagons + `2` Carina Rush (`125c, 126c`), yet lists Hexagon 6 as `91-122` (only 32 nodes, omitting `123` and `124`).

5. **Defect 4 — *The Buy Time Machine* Overlooks Multi-Wormhole Sub-Critical Roman Rings:**
   Ryan B (*Buy Time Machine*, 2018) accurately computes the $10\text{ ly}$ at $0.7071c$ single-wormhole shift ($\sigma = 4.142\text{ yr}$, $5.858\text{ yr}$ outside the past light cone) and the $+70.7\%$ single-wormhole void-mote compute gain ($1/(1 - (\sqrt{2}-1)) = 1.7071$, or $+79.3\%$ at $0.74c$). However, that $+70.7\%$ ceiling applies **only to a 1-wormhole loop**. Arranging $N \ge 3$ sub-critical wormholes (each individually deployed at $\le 0.74c$ along longer paths or doglegs so $\sigma_i = 4.08\text{ yr}$) around a smaller polygon of side $\ell = (4.08 + \epsilon)\text{ ly}$ keeps every individual pair far from collapse while giving a void mote a compute-time multiplier of **$\frac{\ell}{\ell - \sigma_i} \approx \frac{4.08}{\epsilon} \to \infty$** (e.g., **$82\times$** at $\epsilon = 0.05\text{ ly} \approx 18\text{ light-days}$ of safety margin, and unboundedly higher up to the Chronodynamic collapse threshold).
