> **Provenance:** Blinded cross-family derivation by **Kimi** from primary papers only (Hawking 1992, Thorne 1992, Visser 1993, Visser 1997a `gr-qc/9702043`, Visser 1997b `gr-qc/9702041`), with zero access to the `nexus` repository or prior notes. Note: in Eq. (2.4) below, the asymptotic denominator omits the basepoint segment length `l_k`; see `reviews/astra-wave2-framing-and-visser.md` §3 and `reviews/devin-blind-visser-cycles.md` Eq. (9) for the exact all-legs denominator `prod_{i=1}^N l_i`.

# Multi-wormhole Roman cycles: asymmetric van Vleck factors, disruption, and the reliability horizon

## 0. Conventions, scope, and main conclusion

I use \(c=1\), signature \((-+++)\), and
\[
 \ell_P^2=G\hbar,\qquad \sigma_\gamma=\frac{s_\gamma^2}{2}
\]
for a spacelike geodesic. Thus \(s_\gamma=\sqrt{2\sigma_\gamma}\). Indices on the cycle are modulo \(N\): wormhole \(j\) runs from \(A_j\) to \(B_j\), and leg \(j\) runs externally from \(B_j\) to \(A_{j+1}\) and has length \(\ell_j\).

The calculation below is the thin-throat, paraxial (diverging-lens) generalization of Visser's Roman-ring estimate. It is not an exact evaluation of the van Vleck determinant for an arbitrary metric. For a genuinely arbitrary asymmetric, moving cycle, the scalar data \(R_j,\ell_j,h\) do not determine the determinant: its exact value requires the two-dimensional transverse Jacobi matrices, including directions, rotations, individual mouth Lorentz transformations, and possible caustics. I therefore keep the geometric coefficients explicit and state both the approximate asymmetric formula and the exact criterion in terms of the actual determinant.

The main conclusions are:

* A one-circuit geodesic pinned at throat \(k\) has **\(N-1\)** interior defocusings, not \(N\). An \(n\)-circuit geodesic has **\(nN-1\)**. The last traversal at the pinned endpoint does not defocus the pencil before the endpoint measurement.
* In the asymmetric ring the one-circuit determinant generally **does depend on \(k\)**: the lens factor belonging to the home throat is omitted.
* With \(A_k\equiv\Delta_{\gamma_1}^{1/2}(x_k,x_k)\), the leading scalar disruption parameter is
  \[
  \mathcal D_k(s)\simeq C_kA_k\frac{\ell_P^2R_k^2}{s^4},
  \]
  where \(C_k\) is an order-one structure-tensor coefficient in the quasi-static case. Consequently the first extrapolated victim maximizes \(C_kA_kR_k^2\), and its crossing satisfies \(s^4=C_kA_k\ell_P^2R_k^2\).
* In the paraxial asymmetric estimate, varying only the home radius gives \(\mathcal D_k\propto R_k^2\): **the larger \(R_k\) reaches equality at larger \(s\)**, even though its supporting exotic density is smaller. A thin-shell mass ratio \(\Delta M_k/|M_{{\rm exotic},k}|\) has the same leading scaling.
* The metric-integrated criterion is different:
  \[
  \delta g_k\sim A_k\frac{\ell_P^2}{s^2},
  \]
  with no explicit factor of \(R_k^2/s^2\). For macroscopic throats, \(\mathcal D_k=1\) normally occurs while \(\delta g_k\) is still small.
* If no criterion is reached before the invariant reliability boundary, the supported outcome is **“no semiclassically resolved victim; full quantum gravity required,”** not “the smallest throat collapses” and not “time travel is allowed.” Visser's Roman ring exists precisely to exhibit this possibility.

## 1. Hadamard input and what must be generalized

Visser 1993, Eqs. (5), (13), (16), gives the singular part of a conformally coupled massless scalar Green function and stress tensor as
\[
 G(x,y)\sim \sum_\gamma\frac{\Delta_\gamma^{1/2}(x,y)}{4\pi^2\sigma_\gamma(x,y)}
\]
and
\[
 \langle T_{\mu\nu}(x)\rangle_{\rm sing}
 \simeq \sum_{\gamma\neq\gamma_0}'
 \frac{\hbar\,\Delta_\gamma^{1/2}(x,x)}{\pi^2s_\gamma^4(x,x)}
 \,t_{\mu\nu}(x;\gamma).                         \tag{1}
\]
Here \(\gamma_0\) is the trivial geodesic, \(t_{\mu\nu}\) is dimensionless, and the prime omits the local Minkowski subtraction. Visser 1997a (the Roman ring), Eqs. (1), (5), uses the same scaling with order-one numerical factors absorbed into \(t_{\mu\nu}\).

For one geodesic, Visser 1993 Eq. (18) gives
\[
 F_\gamma^2\equiv t_{\mu\nu}t^{\mu\nu}
 =\frac13-\frac43q+\frac23q^2,
 \qquad q\equiv t_1\!\cdot t_2 .                  \tag{2}
\]
(Different displayed approximations in Visser 1993 and the symmetric Roman ring change only the order-one coefficient.) Hence
\[
 T_{{\rm vac},\gamma}\equiv
 \sqrt{\langle T_{\mu\nu}\rangle\langle T^{\mu\nu}\rangle}
 \simeq \frac{\hbar}{\pi^2}
 \frac{\Delta_\gamma^{1/2}F_\gamma}{s_\gamma^4}.   \tag{3}
\]
This is the invariant \(s^{-4}\) divergence. It is not optional to replace it by an observer-dependent \((\delta\tau)^{-4}\) law.

## 2. Asymmetric-cycle van Vleck determinant

### 2.1 Lens counting and the quasi-static estimate

For a thin spherical throat followed by an external leg of length \(\ell_j\gg R_j\), geometric optics gives a two-dimensional area increase of order \((2\ell_j/R_j)^2\). The amplitude, and therefore \(\Delta^{1/2}\), acquires a factor
\[
 r_j\equiv \frac{R_j}{2\ell_j}\ll1.                \tag{4}
\]
The association \(r_j\leftrightarrow\ell_j\) is a convention fixed by orienting the cycle as above: lens \(j\) is followed by leg \(j\).

Define
\[
 Q\equiv\prod_{j=1}^{N}r_j,\qquad
 Q_k\equiv\prod_{j\ne k}r_j=\frac{Q}{r_k},\qquad Q_k=1\ \text{if }N=1. \tag{5}
\]
Then the asymmetric generalization of Visser 1997a Eqs. (6)–(7) is
\[
 \boxed{\;
 \Delta_{\gamma_1}^{1/2}(x_k,x_k)\equiv A_k
 \simeq N Q_k
 =N\prod_{j\ne k}\frac{R_j}{2\ell_j},
 \qquad
 \Delta_{\gamma_1}\simeq N^2Q_k^2 . \;}
 \tag{6}
\]
For \(R_j=R\) and \(\ell_j=\ell\), this reduces exactly at the level of the estimate to
\[
 \Delta_{\gamma_1}\simeq N^2
 \left(\frac{R}{2\ell}\right)^{2(N-1)},             \tag{7}
\]
which is Visser 1997a Eq. (7). The factor \(N\) in \(A_k\) is the endpoint/normalization factor of the symmetric calculation; it is inessential to the defocusing suppression.

For \(n\) complete circuits, there are \(nN\) wormhole passages and \(nN-1\) interior defocusings. Starting at \(k\), the first circuit contributes \(Q_k\), and each additional complete circuit contributes \(Q\). Thus, for fixed \(n\) and moderate velocities,
\[
 \boxed{\;
 A_{k,n}\equiv\Delta_{\gamma_n}^{1/2}(x_k,x_k)
 \simeq nN\,Q_kQ^{n-1}
 =nN\left(\prod_{j\ne k}r_j\right)
            \left(\prod_{j=1}^{N}r_j\right)^{n-1}. \;}
 \tag{8}
\]
Equivalently, \(A_{k,n}\simeq nN\,Q^n/r_k\). The factor \(n\) is an order-one endpoint factor for fixed \(n\); Thorne's fixed-\(n\) estimate omits it.

Checks against the two necessary special cases are:

* **One wormhole, \(N=1\):** \(Q_k=1\), so \(A_{1,n}\simeq n r_1^{n-1}\). Thus \(\Delta_{\gamma_1}=1\), and for fixed \(n\), \(\Delta_{\gamma_n}^{1/2}\sim(R/2\ell)^{n-1}\). This is Thorne 1992 Eq. (7) and Visser 1993's statement that the single-pass thin-walled determinant is unity.
* **Two wormholes, \(N=2\):** \(A_{k,n}\sim r_{j}Q^{n-1}\), where \(j\ne k\). The exponent of the symmetric lens factor is \(2n-1\), as on Thorne 1992 p. 311. In particular, the first circuit already contains one defocusing at the *other* wormhole. It is incorrect to use \(N-1\) defocusings for every multi-circuit pass, and equally incorrect to use \(N\) for the first circuit.

### 2.2 Dependence on the observation throat and adjacent legs

For \(N\ge2\), Eq. (6) is not cyclic-invariant in an asymmetric ring:
\[
 \frac{A_k}{A_j}=\frac{r_j}{r_k},
 \qquad
 \frac{\Delta_{\gamma_1}(x_k,x_k)}
      {\Delta_{\gamma_1}(x_j,x_j)}
 =\left(\frac{r_j}{r_k}\right)^2.                 \tag{9}
\]
The symmetric ring hides this dependence because every \(Q_k\) is then the same.

In the convention of Eq. (4), \(A_k\) contains \(\ell_{k-1}\), through the lens at throat \(k-1\), but does **not** contain \(\ell_k\), because the final home-throat/leg-\(k\) lens event is not an interior defocusing. Pinning instead on the opposite mouth, or reversing the orientation, interchanges which adjacent leg is omitted. This is why there is no orientation-independent folk rule assigning a particular adjacent leg to “the throat's own determinant.” For \(n\ge2\), the extra factor \(Q^{n-1}\) contains **both** adjacent legs, but is strongly suppressed when \(Q\ll1\).

### 2.3 Nonzero mouth velocities and boost holonomy

For a moving asymmetric cycle, the defocusing factors become transverse \(2\times2\) Jacobi matrices rather than universal scalars \(r_j\). If \(J_{k,n}\) is the transverse endpoint Jacobi matrix, the exact geometric statement is schematically
\[
 A_{k,n}=|{\det}_{\perp}J_{k,n}|^{-1/2},           \tag{10}
\]
with the appropriate normalization by affine lengths. Equation (8) is obtained when every internal lens/propagation matrix is diagonal and has amplitude eigenvalue \(r_j\). Relative motion changes those matrices; rotations and noncommuting boosts cannot be reconstructed from the single total boost \(e^h\).

The total round-trip boost does, however, have a universal role in the tangent structure and in the relation between \(\sigma\) and proper time. Near a compactly generated fountain, Visser 1993 Eqs. (27)–(34) give
\[
 \sigma_{\gamma_n}(x_k,x_k)
 \simeq \delta\tau_k\,\zeta_{n,k}(e^{nh}-1),         \tag{11}
\]
or
\[
 s_{k,n}^2\simeq2\delta\tau_k\,\zeta_{n,k}(e^{nh}-1). \tag{12}
\]
Here \(\delta\tau_k\) is the proper time of a geodesic observer at throat \(k\) before reaching the fountain and \(\zeta_{n,k}\) is the corresponding canonical affine lapse. The outgoing and returning tangents differ by factors of \(e^{nh}\), so \(F_{k,n}\) in Eq. (2) can grow like \(e^{nh}\) for large boost. The lens product and the boost factor must not be conflated.

## 3. Scalar invariant and throat-frame energy density

Including all winding classes, the invariant is
\[
 \boxed{\;
 T_{{\rm vac}}(x_k)\simeq \frac{\hbar}{\pi^2}
 \sum_{n\ge1}'\frac{A_{k,n}F_{k,n}}{s_{k,n}^4}. \;}
 \tag{13}
\]
In the strongly defocused thin-ring regime \(Q\ll1\), the \(n=1\) term dominates for moderate \(h\), and with \(s\equiv s_{k,1}\),
\[
 \boxed{\;
 T_{{\rm vac}}(x_k)\simeq
 C_k\frac{\hbar A_k}{\pi^2s^4}
 \simeq C_k\frac{\hbar}{\pi^2s^4}
 N\prod_{j\ne k}\frac{R_j}{2\ell_j}. \;}
 \tag{14}
\]
Here \(C_k\) absorbs \(F_k\) and the order-one difference between scalar/ring conventions. Strong boosts or near-cancellation can require the full sum in Eq. (13); \(n=1\) dominance is not a theorem for arbitrary motion.

For a quasi-static observer for which the pinned geodesic remains non-null, the local energy density has the same \(s^{-4}\) scaling with a different angular coefficient:
\[
 \langle T_{\hat0\hat0}(x_k)\rangle
 \simeq \frac{\hbar A_{k,1}\mathcal E_{k,1}}{\pi^2s^4},
 \qquad \mathcal E_{k,1}=O(1).                    \tag{15}
\]

Very close to a boosted null fountain, however, the local components scale as \(\delta\tau_k^{-3}\). With \(l^\mu V_\mu=-1\), Visser 1993 Eq. (34) gives the magnitude
\[
 \boxed{\;
 |\langle T_{\hat0\hat0}(x_k)\rangle_n|
 \simeq
 \frac{\hbar A_{k,n}}{24\pi^2\zeta_{n,k}}
 \frac{1+4e^{nh}+e^{2nh}}{(e^{nh}-1)^3}
 \frac{1}{\delta\tau_k^3}. \;}
 \tag{16}
\]
The overall sign is state/field dependent; Hawking's Misner-space conformal scalar has negative energy density in the stated natural state. For \(0<nh\ll1\), Eq. (16) becomes
\[
 |\langle T_{\hat0\hat0}\rangle_n|
 \simeq \frac{\hbar A_{k,n}}
 {4\pi^2\zeta_{n,k}n^3h^3\,\delta\tau_k^3}.       \tag{17}
\]
Equations (12), (13), and (16) are compatible: \(T_{\rm vac}\sim s^{-4}\sim\delta\tau^{-2}\), while a null \(l_\mu l_\nu\) component seen by a fixed throat observer scales as \(\delta\tau^{-3}\). As Visser 1993 explicitly warns, one must not compute the scalar invariant by squaring only the leading pure-null tensor, whose square vanishes; use the spacelike pinned-geodesic expression (2) instead.

## 4. Relative vulnerability

### 4.1 Stress-energy disruption criterion

Visser 1993 Eqs. (19)–(20) gives the supporting invariant scale
\[
 T_{{\rm throat},k}\sim\frac{\hbar}{\ell_P^2R_k^2}. \tag{18}
\]
Therefore, for the leading circuit,
\[
 \boxed{\;
 \mathcal D_k(s)\equiv\frac{T_{{\rm vac}}(x_k)}{T_{{\rm throat},k}}
 \simeq C_kA_k\frac{\ell_P^2R_k^2}{s^4}. \;}
 \tag{19}
\]
Order-one factors, including \(\pi^{-2}\), are absorbed into \(C_k\). Define the extrapolated crossing \(s_{*,k}\) by \(\mathcal D_k(s_{*,k})=1\):
\[
 \boxed{\;
 s_{*,k}^4=C_kA_k\ell_P^2R_k^2,
 \qquad
 s_{*,k}^2=\ell_PR_k\sqrt{C_kA_k},
 \qquad
 s_{*,k}=(C_kA_k)^{1/4}\sqrt{\ell_PR_k}. \;}
 \tag{20}
\]
For \(N=1\), \(A_1=1\), recovering Visser 1993 Eqs. (23), (35): \(s_*^2\sim\ell_PR\), up to order-one coefficients.

Since \(s\) decreases as the horizon is approached, the first extrapolated victim is
\[
 \boxed{\;
 k_*=\arg\max_k s_{*,k}
 =\arg\max_k\left(C_kA_kR_k^2\right). \;}
 \tag{21}
\]
In the paraxial estimate this becomes
\[
 k_*=\arg\max_k\left[
 C_kN R_k^2\prod_{j\ne k}\frac{R_j}{2\ell_j}\right]. \tag{22}
\]
A symmetric cycle leaves a tie. The formulas then give a common leading divergence, not a physical dynamical selection of one throat; solving the back-reacted equations would be required to break that tie.

**Radius scaling.** Because \(A_k=Q_k\) omits \(R_k\), changing \(R_k\) while holding the other lens factors fixed gives
\[
 \mathcal D_k\propto R_k^2,\qquad s_{*,k}\propto R_k^{1/2}. \tag{23}
\]
Thus a **larger** home throat reaches \(\mathcal D_k=1\) earlier (at larger \(s\)), not a smaller one. In a symmetric ring with all radii scaled together,
\[
 \mathcal D(s)\simeq C N\frac{\ell_P^2}{s^4}
 \frac{R^{N+1}}{(2\ell)^{N-1}},                  \tag{24}
\]
so the dependence is \(R^{N+1}\). The greater supporting density of a small throat does not compensate for the explicit \(R_k^2\) factor and the omission of its own lens from \(A_k\).

**Leg scaling.** Increasing \(\ell_{k-1}\) decreases \(A_k\) in the orientation of Eq. (4); changing \(\ell_k\) does not affect the one-circuit \(A_k\), though it affects the other throats and all higher circuits. Consequently “shortest adjacent leg destroys its adjacent throat” is not a valid general rule either.

### 4.2 Thin-shell exotic-mass perturbation

For a spherical thin shell,
\[
 |\sigma_k|\sim\frac{1}{8\pi GR_k},\qquad
 |M_{{\rm exotic},k}|\sim4\pi R_k^2|\sigma_k|
 \sim\frac{R_k}{2G}                              \tag{25}
\]
in \(c=1\) mass units. The vacuum energy deposited in a throat-scale volume gives, parametrically,
\[
 \Delta M_k\sim T_{{\rm vac}}(x_k)R_k^3
 \sim \hbar\,C_kA_k\frac{R_k^3}{s^4}.             \tag{26}
\]
Using \(G\hbar=\ell_P^2\),
\[
 \boxed{\;
 \frac{\Delta M_k}{|M_{{\rm exotic},k}|}
 \sim C_kA_k\frac{G\hbar R_k^2}{s^4}
 =C_kA_k\frac{\ell_P^2R_k^2}{s^4}
 \sim\mathcal D_k(s). \;}
 \tag{27}
\]
Thus the local thin-shell mass criterion gives the same crossing (20), the same victim rule (21), and the same larger-\(R_k\) scaling. It is not equivalent to the integrated metric criterion below.

### 4.3 Kim–Thorne/Hawking metric perturbation

Thorne 1992 Eqs. (6)–(7), with \(\sigma\sim D\Delta t\), give
\[
 \boxed{\;
 \mathcal H_k(s)\equiv\delta g_k(s)
 \sim \frac{\ell_P^2A_k}{\sigma}
 =\frac{2\ell_P^2A_k}{s^2}, \;}
 \tag{28}
\]
again up to order-one tensor/geometry factors. The corresponding formal crossing is
\[
 s_{g,k}^2\sim\ell_P^2A_k.                       \tag{29}
\]
Unlike \(\mathcal D_k\), this criterion has no explicit \(R_k\); the first location to reach it maximizes the appropriately normalized \(A_k\).

Comparing Eqs. (19) and (28),
\[
 \mathcal D_k\sim \mathcal H_k\frac{R_k^2}{s^2}. \tag{30}
\]
At \(\mathcal D_k=1\),
\[
 \mathcal H_k(s_{*,k})\sim\frac{\ell_P}{R_k}\sqrt{A_k}
 \ll1                                            \tag{31}
\]
for macroscopic \(R_k\) and a suppressed ring determinant. For one wormhole, \(A_1=1\), this is \(\mathcal H_1(s_*)\sim\ell_P/R\). Hence “the local vacuum stress overwhelms the exotic throat” and “the integrated vacuum-produced metric perturbation is order one” are not interchangeable predicates.

Hawking 1992's crucial objection to cutting off at an observer's Planck proper time also applies here: \(\delta\tau_k\) is observer dependent, whereas \(\sigma\) is invariant. A cutoff at \(\delta\tau_k\sim t_P\) can spuriously make \(\delta g\) tiny; an invariant Planck cutoff in \(\sigma\) need not.

## 5. Reliability horizon and the exact threshold condition

Visser 1997b Definition 2 assigns winding number \(w\) to a nontrivial self-connecting geodesic and defines
\[
 \Omega_w(\ell_P^2)=
 \{x:\exists\gamma\in\Gamma_w\ \sigma_\gamma(x,x)
 \le w^2\ell_P^2\}.                               \tag{32}
\]
The unreliable region includes the union over \(w\), and Definition 3 also excludes regions with Planck-scale curvature invariants. For one circuit around an \(N\)-wormhole cycle, \(w=N\). With the present convention \(s=\sqrt{2\sigma}\), the literal boundary is
\[
 s\le \sqrt2\,N\ell_P;                            \tag{33}
\]
at the order-of-unity precision of the definition this is usually written \(s\lesssim N\ell_P\). A conservative common reliability cutoff for all throats is \(s_P=\ell_P\). The user-requested numerical table uses \(s_P=\ell_P\); I also state the change for \(s_P=N\ell_P\).

Let \(s_P\) denote whichever invariant reliability cutoff is adopted. Since \(\mathcal D_k\propto s^{-4}\) in the reliable approach, equality occurs before entering the unreliable region precisely when
\[
 s_{*,k}>s_P
 \iff
 \boxed{\;C_kA_kR_k^2>\frac{s_P^4}{\ell_P^2}\;}.   \tag{34}
\]
Equivalently,
\[
 \mathcal D_k(s_P)=C_kA_k\frac{\ell_P^2R_k^2}{s_P^4}>1. \tag{35}
\]
For \(s_P=\ell_P\), this is simply
\[
 \boxed{\;C_kA_k(R_k/\ell_P)^2>1.\;}              \tag{36}
\]
For a quasi-static symmetric ring,
\[
 \mathcal D(\ell_P)\simeq C N
 \left(\frac{R}{2\ell}\right)^{N-1}
 \left(\frac{R}{\ell_P}\right)^2.                 \tag{37}
\]
Thus a semiclassically reliable local crossing exists if
\[
 \boxed{\;
 C N\frac{R^{N+1}}{(2\ell)^{N-1}\ell_P^2}>1
 \quad(s_P=\ell_P). \;}
 \tag{38}
\]
At the literal order-of-magnitude ring cutoff \(s_P=N\ell_P\), the condition is instead
\[
 C\frac{R^2}{\ell_P^2}
 \frac{(R/2\ell)^{N-1}}{N^3}>1,                   \tag{39}
\]
because \(\mathcal D(N\ell_P)=\mathcal D(\ell_P)/N^4\).

If Eq. (34) fails for every \(k\), then \(\mathcal D_k(s)<1\) throughout \(s>s_P\). If in addition all \(\mathcal D_k(s_P)\ll1\) and \(\mathcal H_k(s_P)\ll1\), back-reaction is negligible all the way to reliability. No throat can honestly be declared to collapse within reliable semiclassical gravity. Metric fluctuations associated with trans-Planckian winding modes invalidate the approximation before a mean back-reaction victim appears. This is precisely the Roman-ring/reliability-horizon conclusion, not a proof of successful chronology violation.

For the symmetric metric criterion at \(s=\ell_P\),
\[
 \mathcal H(\ell_P)\sim N(R/2\ell)^{N-1}=A.       \tag{40}
\]
For one wormhole this is order one at the invariant Planck boundary, consistent with Hawking. For a strongly defocused ring it can be arbitrarily small.

## 6. Numerical evaluation

Take
\[
 \ell_P=1.616255\times10^{-35}\ {\rm m},\quad
 \ell_{10{\rm AU}}=1.495978707\times10^{12}\ {\rm m},
\]
\[
 \ell_{1{\rm ly}}=9.460730472\times10^{15}\ {\rm m},\quad
 \ell_{1000{\rm ly}}=9.460730472\times10^{18}\ {\rm m}.
\]
Assume a symmetric cycle and set the order-one coefficient \(C=1\). Each entry below is
\[
 \mathcal D(\ell_P)=N(R/2\ell)^{N-1}(R/\ell_P)^2. \tag{41}
\]
An entry \(>1\) means that formal equality \(\mathcal D=1\) occurs at \(s_*>\ell_P\); an entry \(\ll1\) means no local semiclassical disruption before the conservative reliability boundary.

| \(N\) | \(R\) (m) | \(\ell=10\) AU | \(\ell=1\) ly | \(\ell=1000\) ly |
|---:|---:|---:|---:|---:|
| 1 | \(10^{-9}\) | \(3.83\times10^{51}\) | \(3.83\times10^{51}\) | \(3.83\times10^{51}\) |
| 1 | \(100\) | \(3.83\times10^{73}\) | \(3.83\times10^{73}\) | \(3.83\times10^{73}\) |
| 1 | \(10^5\) | \(3.83\times10^{79}\) | \(3.83\times10^{79}\) | \(3.83\times10^{79}\) |
| 2 | \(10^{-9}\) | \(2.56\times10^{30}\) | \(4.05\times10^{26}\) | \(4.05\times10^{23}\) |
| 2 | \(100\) | \(2.56\times10^{63}\) | \(4.05\times10^{59}\) | \(4.05\times10^{56}\) |
| 2 | \(10^5\) | \(2.56\times10^{72}\) | \(4.05\times10^{68}\) | \(4.05\times10^{65}\) |
| 3 | \(10^{-9}\) | \(1.28\times10^{9}\) | \(32.1\) | \(3.21\times10^{-5}\) |
| 3 | \(100\) | \(1.28\times10^{53}\) | \(3.21\times10^{45}\) | \(3.21\times10^{39}\) |
| 3 | \(10^5\) | \(1.28\times10^{65}\) | \(3.21\times10^{57}\) | \(3.21\times10^{51}\) |
| 10 | \(10^{-9}\) | \(1.99\times10^{-141}\) | \(1.23\times10^{-175}\) | \(1.23\times10^{-202}\) |
| 10 | \(100\) | \(1.99\times10^{-20}\) | \(1.23\times10^{-54}\) | \(1.23\times10^{-81}\) |
| 10 | \(10^5\) | \(1.99\times10^{13}\) | \(1.23\times10^{-21}\) | \(1.23\times10^{-48}\) |

Therefore:

* All listed \(N=1\) and \(N=2\) cases cross before \(s=\ell_P\).
* For \(N=3\), all do except \(R=10^{-9}\,\mathrm m,\ell=1000\,\mathrm{ly}\).
* For \(N=10\), only \(R=10^5\,\mathrm m,\ell=10\,\mathrm{AU}\) crosses before \(s=\ell_P\); every other listed case has \(\mathcal D(\ell_P)\ll1\).

Examples of the actual crossing scale, from \(s_*/\ell_P=A^{1/4}\sqrt{R/\ell_P}\), are
\[
 \frac{s_*}{\ell_P}\simeq2.38
 \quad(N=3,R=10^{-9}\mathrm m,\ell=1\mathrm{ly}),  \tag{42}
\]
\[
 \frac{s_*}{\ell_P}\simeq0.0753
 \quad(N=3,R=10^{-9}\mathrm m,\ell=1000\mathrm{ly}), \tag{43}
\]
and
\[
 \frac{s_*}{\ell_P}\simeq2.11\times10^3
 \quad(N=10,R=10^5\mathrm m,\ell=10\mathrm{AU}).  \tag{44}
\]
Using \(s_P=N\ell_P\) instead divides every entry in the table by \(N^4\). This changes one classification: \(N=3,R=10^{-9}\mathrm m,\ell=1\mathrm{ly}\) becomes \(\mathcal D(3\ell_P)=0.396\), so it no longer crosses before that less conservative boundary. The other classifications listed above remain unchanged.

The metric values at \(s=\ell_P\) are just \(\mathcal H\sim A=N(R/2\ell)^{N-1}\). For \(N=1\), \(\mathcal H\sim1\). For every listed \(N\ge2\) case, \(\mathcal H(\ell_P)\ll1\); the largest values for each \(N\) are
\[
 A_{N=2}^{\max}=6.69\times10^{-8},\qquad
 A_{N=3}^{\max}=3.35\times10^{-15},\qquad
 A_{N=10}^{\max}=5.21\times10^{-67}.             \tag{45}
\]
Thus many cases with an early *local throat-stress* crossing still have a tiny integrated metric perturbation at that crossing, and the strongly defocused no-victim cases have both kinds of mean back-reaction negligible at reliability.

## 7. Recommended simulator predicate and outcome law

A faithful simulator should implement two separate concepts: **loss of semiclassical reliability** and **mean-field back-reaction**. It should not turn Hawking's conjecture into an unjustified deterministic “smallest throat collapses” rule.

### 7.1 Reliability predicate

For every event \(x\), enumerate nontrivial self-connecting geodesics by winding \(w\), including multi-circuit classes. Stop trusting mean-field evolution when
\[
 \boxed{\;
 \mathsf{Unreliable}(x)\iff
 \left[\exists w\ge1,\ \gamma\in\Gamma_w:
 \sigma_\gamma(x,x)\le w^2\ell_P^2\right]
 \ \lor\
 \left[R_{\mu\nu\rho\lambda}R^{\mu\nu\rho\lambda}
 \gtrsim\ell_P^{-4}\right]. \;}
 \tag{46}
\]
This is the invariant reliability rule. Do not use only an observer's remaining proper time \(\delta\tau\). For the active cycle, \(w=nN\); the one-circuit class normally reaches the boundary first.

### 7.2 Back-reaction predicate and victim

While the event is reliable, compute the actual \(A_{k,n}\) and tensor coefficients, or the thin-throat approximation when valid. Set
\[
 \mathsf{LocalBackreact}(k,n)\iff
 s_{k,n}>s_{P,n}\quad\land\quad
 C_{k,n}A_{k,n}\frac{\ell_P^2R_k^2}{s_{k,n}^4}\ge1. \tag{47}
\]
For the usual \(n=1\)-dominated ring, the earliest victim is
\[
 \boxed{\;
 k_*=\arg\max_k(C_kA_kR_k^2)
 \simeq\arg\max_k\left(C_kNR_k^2
 \prod_{j\ne k}\frac{R_j}{2\ell_j}\right). \;}
 \tag{48}
\]
The crossing location and time are given by Eq. (20). Equivalently, the local thin-shell mass ratio reaches order one at the same location. If several throats tie, report a tie; do not invent a unique victim.

Independently check
\[
 \mathsf{MetricBackreact}(k,n)\iff
 s_{k,n}>s_{P,n}\quad\land\quad
 \delta g_{k,n}\sim A_{k,n}\ell_P^2/s_{k,n}^2\gtrsim1. \tag{49}
\]
This can select a different location because it lacks the factor \(R_k^2\). It signals large metric back-reaction, not automatically the collapse of a particular shell.

### 7.3 Outcome law

The supported outcome law is:

1. **A reliable crossing exists:** flag the earliest \(k_*\) as the location where the semiclassical vacuum stress first overwhelms the throat support (or where \(\delta g\sim1\), if that happens first). Continue only with back-reacted semiclassical equations. This is evidence for disruption/chronology protection, **not a theorem that the throat must collapse**.
2. **No reliable crossing exists, and reliability is reached with all \(\mathcal D_k,\mathcal H_k\ll1\):** output
   \[
   \boxed{\textsf{NO\_SEMICLASSICAL\_VICTIM; FULL\_QUANTUM\_GRAVITY\_REQUIRED}.}
   \]
   Do not destroy a throat and do not assert that a traversable CTC region forms.
3. **Reliability is reached:** evolution beyond it is unknown within these five papers. Chronology protection remains physically motivated by Hawking, but its final enforcement mechanism cannot be decided by the mean semiclassical stress tensor.

If a caustic makes the simple determinant vanish or diverge, switch to the full Green-function/Jacobi treatment (Airy uniformization near conjugate points, as noted by Visser 1993); the scalar lens estimate is not valid there.

## 8. What the five papers do and do not establish

* **Hawking 1992:** compactly generated horizons generically have closed null fountains, boost and area holonomies, and vacuum stress divergences. Invariant, rather than observer-dependent, Planck cutoffs can produce order-one metric disturbance. Negative vacuum energy can resist horizon formation; positive energy can produce a singularity. Either supports chronology protection, but neither gives an arbitrary-ring victim algorithm.
* **Thorne 1992:** wormhole defocusing removes the classical instability, but not the Hadamard vacuum polarization. Equation (7) gives \(n-1\) defocusings for one wormhole; p. 311 gives \(2n-1\) for two. Hawking's invariant-cutoff criticism is essential.
* **Visser 1993:** the generic pinned-geodesic invariant diverges as \(\Delta^{1/2}s^{-4}\), while throat-frame components near a boosted fountain diverge as \(\delta\tau^{-3}\). For one wormhole, vacuum stress dominates support at \(s^2\sim\ell_PR\), which can be well before \(s\sim\ell_P\).
* **Visser 1997a:** a symmetric \(N\)-wormhole ring has \(\Delta\simeq N^2(R/2\ell)^{2(N-1)}\); enough defocusing can make mean vacuum polarization arbitrarily small at reliability.
* **Visser 1997b:** winding-dependent trans-Planckian geodesics and Planck curvature define a reliability horizon. Large metric fluctuations often invalidate semiclassical gravity before large expectation-value back-reaction. Consequently no chronology-protection theorem based solely on reliable mean-field back-reaction can cover every Roman ring.

The exact asymmetric generalization therefore consists of Eqs. (10), (13), and (47) evaluated with the actual geometry. Equations (6), (8), and (48) are their explicit thin-throat paraxial form. Anything stronger—especially a universal “smallest radius fails first” law or a guaranteed semiclassical collapse for every cycle—is not supported by these papers.
