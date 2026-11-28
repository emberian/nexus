> **Provenance:** Blinded cross-family derivation by **Devin** from primary papers only (Hawking 1992, Thorne 1992, Visser 1993, Visser 1997a `gr-qc/9702043`, Visser 1997b `gr-qc/9702041`), with zero access to the `nexus` repository or prior notes. (A local tool-hook frame check interrupted appending after §2.4; Devin's terminal summary conclusions are appended at the bottom verbatim.)

# Multi-wormhole Roman cycles and chronology protection

## Executive answer and conventions

**The given data do not determine a first-failing throat, or establish that none fails in the semiclassical domain.** Radii and ambient distances do not specify optical tidal matrices, mouth identifications, quantum fields/state, approach rate, or supporting-matter dynamics. A vacuum correction exceeding supporting stress is a fixed-background breakdown diagnostic, not a calculation of collapse.

I read all five supplied papers in full, including conclusions and references. No external sources were consulted. References below use printed equations/pages. A conditional derivation is possible with additional flat-exterior, zero-length, spherical thin-shell, normal-incidence assumptions; it must not be advertised as an arbitrary-wormhole theorem.

Two preliminary corrections matter quantitatively:

1. Define A_gamma=sqrt(Delta_gamma). Visser 1993 Eqs. (5), (11), (16), (21) use **A_gamma** as the Hadamard/stress amplitude. Thorne 1992 also uses the square root. Roman-ring Eqs. (1), (5), (8)–(10) instead write **Delta_gamma** multiplying stress, while Eq. (6) explicitly gives the determinant as a square. These written formulas disagree parametrically under strong defocusing, not merely by an order-one coefficient. I use the 1993 Hadamard amplitude for the primary calculation, and separately preserve the literal ring estimate.
2. Visser 1993 uses Synge sigma=s²/2; the reliability paper defines sigma_rel=s² without the half. Its Definition 2 says sigma_rel<=w² l_P², or **s<=w l_P**. In the question's convention this is sigma<=w² l_P²/2. For a primitive N-throat circuit this means s<=N l_P. The unrefined Definition 1 instead gives s<=l_P. They are alternative rules, not equivalent equalities.

Use signature (-+++), c=1 and G=l_P²/hbar. Restore hbar*c for stress expressions in SI. All thresholds below are estimates rather than exact instability thresholds.

## 1. Missing geometry and dynamics

A general spherical throat has independent shape and redshift functions; its minimum radius and supporting-stress scale do not fix their integrated optical tidal effects. A finite-length throat need not have the optical power of a cut-and-paste shell. Asymptotic flatness does not require flat propagation between mouths. Incidence, rotations, transverse shear and identification maps add independent data.

The invariant definition is

Delta(x,y)=-det[-nabla_a nabla_b' sigma(x,y)]/sqrt(|g(x)||g(y)|),

with Lorentzian sign chosen to give Delta=1 in Minkowski space. It requires neighboring geodesics, not just endpoint separations. Compute it using the Jacobi equation in a parallel frame. Away from conjugate points a non-null transverse Jacobi map J, initialized by J(0)=0,J'(0)=I, gives Delta=det(s I_3/J(s)). Its null-screen limit is Delta=zeta²/det(J_perp), in consistent affine normalization. Caustics need the refinements mentioned in Visser 1993 §2.2.

Changing the throat metric while preserving its radius and support scale changes these maps. Quantum-state and supporting-matter choices can independently change the resulting evolution. These freedoms suffice to rule out a unique answer from (N,{R_i},{ell_i}) alone.

## 2. Conditional asymmetric thin-shell optics

### 2.1 Transfer construction

Add flat exteriors, negligible throat length, normal/radial incidence, spherical cut-and-paste shells, no transverse shear, and static identifications matching the chosen ray directions. Let d_i be actual exterior optical distances between shell surfaces. If ell_i denote centers, d_i=ell_i+O(R_i+R_(i+1)); interchange them only to wide-separation accuracy. Define

L=sum_i d_i, Theta=sum_i T_i, s²=L²-Theta²>0.                 (1)

The T_i are time advances in length units, additional input. This generalizes static ring kinematics, not arbitrary moving-mouth kinematics.

In each transverse direction use free propagation and defocusing matrices

P(d)=[[1,d],[0,1]], F_i=[[1,0],[q_i,1]], q_i=2/R_i.          (2)

The particular power 2/R_i is a thin-shell normal-incidence assumption, not a theorem from throat radius alone.

Start a point-source pencil on throat k at transverse position b=0,slope v=1. Propagate along d_k, apply F_(k+1), propagate along d_(k+1), and continue to the final propagation along d_(k-1). At every propagation set b<-b+d_i v; at every INTERIOR throat j set v<-v+q_j b. Stop at the final endpoint without a lens. Let B_k be the resulting b, the ordered product's 12 entry. Then

A_k=L/B_k, Delta_k=(L/B_k)².                               (3)

The temporal/longitudinal factor cancels in this static model; two equal transverse factors give the square. Time advances cancel out of this determinant.

### 2.2 First versus repeated circuits

A primitive circuit threads N wormholes but has **N-1 interior defocusings**. A source lens sees zero pencil width; a final lens has no propagation distance left on which to change endpoint displacement. An n-circuit smooth repeat has nN-1 interior encounters: each other throat n times and throat k only n-1 times.

For a static smooth-repeat ray,

s_n=ns, A_(n,k)=nL/B_(n,k), Delta_(n,k)=A_(n,k)²,            (4)

where B_(n,k) uses that repeated sequence. Generally a pinned geodesic can kink at its pin. Concatenating copies then is NOT a geodesic at intermediate pins. One must find the actual geodesic in each repeated homotopy class; s_n=ns is not universal. The encounter count describes the intended threading itinerary when such rays exist.

Checks against the papers:

* N=1,n=1: no interior lens, Delta=1. At n passes there are n-1 suppressions, precisely Thorne's explanation on p. 311 and Visser 1993 §3.3.
* N=2: one suppression on the first circuit, 2n-1 on the nth, matching Thorne pp. 311–312.
* Equal d_i=d,R_i=R, with m=nN, give

B_n=d U_(m-1)(1+d/R), A_n=m/U_(m-1)(1+d/R),
Delta_n=[m/U_(m-1)(1+d/R)]².                               (5)

At n=1 this is Roman-ring Eq. (6). For d>>R,

A_n~m(R/(2d))^(m-1), Delta_n~m²(R/(2d))^(2(m-1)).           (6)

Thorne quotes parametric suppressions rather than all winding prefactors. The crucial issue is the amplitude versus its square.

### 2.3 Basepoint dependence and asymmetry

At N=2,

B_1=d_1+d_2+2d_1d_2/R_2,
B_2=d_1+d_2+2d_1d_2/R_1.                                  (7)

Thus Delta generally DEPENDS on the pinned throat. Cyclic permutation preserves a full monodromy spectrum, not its point-source boundary-value entry B.

At N=3, set a=d_k,b=d_(k+1),c=d_(k+2). Then

B_k=L+q_(k+1)a(b+c)+q_(k+2)c(a+b)+q_(k+1)q_(k+2)abc.       (8)

For fixed N the leading strong-separation result is

B_k~(product_i d_i)(product_(j!=k) 2/R_j).

Writing Q=L/[2^(N-1) product_i d_i], Rprod=product_i R_i,

**A_k~Q product_(j!=k)R_j=Q Rprod/R_k**, Delta_k=A_k².       (9)

For N=1 this correctly gives A_1=1. Use the exact recurrence for finite ratios or sufficiently many accumulated corrections. A product of only R_j/(2d_j) for j!=k misses an endpoint factor: ALL legs enter the denominator and L enters the numerator. At N=2,

A_k~(R_other/2)(1/d_(k-1)+1/d_k).                          (10)

This explicitly checks adjacent-leg dependence. Larger cycles have no universal criterion based only on k's adjacent legs.

### 2.4 Velocities and boost holonomy

For moving mouths integrate the geodesic/Jacobi equations and linearized identification maps, including affine lengths, individual Doppler factors, aberration, screen maps and optical tidal tensors or shell jumps. Apply point-source endpoint conditions and evaluate the world-function determinant or normalized null-screen limit.

A total e^h describes tangent rescaling on a closed null generator, not the transverse Jacobi map. Hawking separately defines area expansion f and shear/distortion as well as h, with classical stability f>2h. Individual boosts can be redistributed at fixed total h, changing affine lengths and local energies. There is no universal multiplication of (9) by e^(+/-h), nor a determinant fixed by ({R_i},{ell_i},h).

CONTINUED


---

### Terminal summary (recorded at exit)

- The supplied radii and separations **do not determine a collapsing throat**. Optical geometry, quantum state, and supporting-matter dynamics are missing.
- A throat-pinned circuit has **$N-1$** interior defocusings; its $n$-circuit repeat has **$nN-1$**, under the smooth-repeat assumptions.
- Visser 1993 uses **$\sqrt{\Delta}$** in the stress formula, whereas the 1997 ring paper writes **$\Delta$**. This changes suppression and radius rankings.
- In the conditional thin-shell model, the 1993 amplitude makes **larger throats reach the stress/support diagnostic first**; the literal ring estimate gives a leading-order tie. Neither predicts collapse.
- Definition 2 places the primitive cycle's reliability boundary at **$s = N\ell_P$**, not $s = \ell_P$.
- A faithful simulator should distinguish **large backreaction** from **loss of semiclassical reliability**, and should not assign a universal victim throat.
