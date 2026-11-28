module
public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Module
public import Nexus.Kinematics

/-!
# Synchronization shifts of moving stars

`simultaneous_iff` and `boost_shift` are the exact Lorentz statement: two events
simultaneous in the frame of velocity `u` differ in lab time by `⟪u, Δx⟫`, with
`Δx` the lab displacement between the two events. `localRest` applies that with
`Δx` replaced by the catalogue displacement of the two stars at one lab time,
which ignores their motion during the shift (relative error of order `|u|²`).
Everything after that is algebra on these inner products: triangle identities,
one explicit triangle, and Cauchy–Schwarz around a closed chain
(`calibration_bound`). The theorems here are not stated over `Nexus.Worldline`.
-/

public section
namespace Nexus.Galaxy
open scoped RealInnerProductSpace BigOperators

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

structure Star (E : Type*) where
  x : E
  u : E

def localRest (a b : Star E) : ℝ := ⟪a.u, b.x - a.x⟫
noncomputable def midpoint (a b : Star E) : ℝ := ⟪a.u + b.u, b.x - a.x⟫ / 2

/-- Time coordinate of the inertial frame with velocity `u`, divided by its
Lorentz factor. Its level sets are that frame's simultaneity hyperplanes. -/
def frameTime (u : E) (p : ℝ × E) : ℝ := p.1 - ⟪u, p.2⟫

/-- Events simultaneous in the frame of velocity `u` differ in lab time by
exactly `⟪u, Δx⟫`, where `Δx` is their lab displacement. -/
theorem simultaneous_iff (u : E) (p q : ℝ × E) :
    frameTime u p = frameTime u q ↔ q.1 - p.1 = ⟪u, q.2 - p.2⟫ := by
  unfold frameTime
  rw [inner_sub_right]
  constructor <;> intro <;> linarith

theorem localRest_exact (a b : Star E) (t s : ℝ) :
    frameTime a.u (t, a.x) = frameTime a.u (s, b.x) ↔ s - t = localRest a b :=
  simultaneous_iff a.u (t, a.x) (s, b.x)

/-- The same relation read off the 1+1 Lorentz boost of `Nexus.Kinematics`:
two events at equal rest-frame time `τ` differ in lab time by `β` times their
lab displacement. -/
theorem boost_shift (β τ x y : ℝ) :
    (Kinematics.boost β τ y).1 - (Kinematics.boost β τ x).1 =
      β * ((Kinematics.boost β τ y).2 - (Kinematics.boost β τ x).2) := by
  simp only [Kinematics.boost]
  ring

def triangle (shift : Star E → Star E → ℝ) (a b c : Star E) : ℝ :=
  shift a b + shift b c + shift c a

theorem midpoint_edge (a b : Star E) :
    midpoint a b = (localRest a b - localRest b a) / 2 := by
  simp [midpoint, localRest, inner_add_left, inner_sub_right]
  ring

theorem midpoint_triangle (a b c : Star E) :
    triangle midpoint a b c = (triangle localRest a b c - triangle localRest a c b) / 2 := by
  simp only [triangle, midpoint_edge]
  ring

theorem half_iff_reverse_zero (a b c : Star E) :
    triangle midpoint a b c = triangle localRest a b c / 2 ↔ triangle localRest a c b = 0 := by
  rw [midpoint_triangle]
  constructor <;> intro <;> linarith

private theorem horizontal (u x y z w : ℝ) :
    ⟪(!₂[u,0] : EuclideanSpace ℝ (Fin 2)), !₂[x,y] - !₂[z,w]⟫ = u*(x-z) := by
  simp [PiLp.inner_apply, Fin.sum_univ_two, mul_comm]

/-- A noncollinear triangle with subluminal velocities and opposite signs
for the two forward synchronization sums. -/
theorem half_counterexample :
    let a : Star (EuclideanSpace ℝ (Fin 2)) := ⟨!₂[0,0], !₂[1/2,0]⟩
    let b : Star (EuclideanSpace ℝ (Fin 2)) := ⟨!₂[1,0], !₂[0,0]⟩
    let c : Star (EuclideanSpace ℝ (Fin 2)) := ⟨!₂[2,1], !₂[0,0]⟩
    triangle localRest a b c = 1/2 ∧ triangle midpoint a b c = -(1/4) := by
  norm_num only [triangle, midpoint_edge, localRest, horizontal, and_self]

/-- Real entry times on all three legs exist exactly at negative total weight.
The unused time can be divided equally among the three exterior flights. -/
theorem triangle_itinerary (a b c ℓ : ℝ) :
    (∃ t s : ℝ, a + ℓ < t ∧ t + b + ℓ < s ∧ s + c + ℓ < 0) ↔ a+b+c+3*ℓ < 0 := by
  constructor
  · rintro ⟨t, s, h₁, h₂, h₃⟩
    linarith
  · intro h
    let wait := -(a+b+c+3*ℓ)/3
    refine ⟨a+ℓ+wait, a+ℓ+b+ℓ+2*wait, ?_, ?_, ?_⟩ <;> dsimp [wait] <;> linarith

/-- A noncollinear triangle for L > 0. The two moving stars have velocity difference
(v,0). Each of their speeds has magnitude |v|/2. -/
theorem three_star_loop (v L ℓ : ℝ) (hℓ : 0 ≤ ℓ) (h : 3 * ℓ < v * L) :
    let a : Star (EuclideanSpace ℝ (Fin 2)) := ⟨!₂[0,0], !₂[0,0]⟩
    let b : Star (EuclideanSpace ℝ (Fin 2)) := ⟨!₂[4*L/3,L], !₂[-v/2,0]⟩
    let c : Star (EuclideanSpace ℝ (Fin 2)) := ⟨!₂[8*L/3,0], !₂[v/2,0]⟩
    triangle localRest a b c = -2*(v*L) ∧ triangle midpoint a b c = -(v*L) ∧
    (∃ t s : ℝ, localRest a b + ℓ < t ∧ t + localRest b c + ℓ < s ∧ s + localRest c a + ℓ < 0) ∧
    (∃ t s : ℝ, midpoint a b + ℓ < t ∧ t + midpoint b c + ℓ < s ∧ s + midpoint c a + ℓ < 0) := by
  dsimp only
  rw [triangle_itinerary, triangle_itinerary]
  change _ ∧ _ ∧ triangle localRest _ _ _ + 3*ℓ < 0 ∧ triangle midpoint _ _ _ + 3*ℓ < 0
  simp only [triangle, midpoint_edge, localRest, horizontal]
  exact ⟨by ring, by ring, by linarith, by linarith⟩

/-- A successor permutation links each exit to the next entry. Summing a
constant frame's increments along it gives exactly zero. -/
theorem calibration_bound {I : Type*} [Fintype I] (next : Equiv.Perm I)
    (x v : I → E) (U : E) (ε : ℝ) (h : ∀ i, ‖v i - U‖ ≤ ε) :
    |∑ i, ⟪v i, x (next i) - x i⟫| ≤ ε * ∑ i, ‖x (next i) - x i‖ := by
  have hz : ∑ i, ⟪U, x (next i) - x i⟫ = 0 := by
    simp_rw [inner_sub_right]
    rw [Finset.sum_sub_distrib, Equiv.sum_comp next (fun i => ⟪U, x i⟫), sub_self]
  have he : ∑ i, ⟪v i - U, x (next i) - x i⟫ = ∑ i, ⟪v i, x (next i) - x i⟫ := by
    simp only [inner_sub_left, Finset.sum_sub_distrib, hz, sub_zero]
  rw [← he, Finset.mul_sum]
  exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ =>
    (abs_real_inner_le_norm ..).trans (mul_le_mul_of_nonneg_right (h i) (norm_nonneg _)))

theorem midpoint_calibration_bound {I : Type*} [Fintype I] (next : Equiv.Perm I)
    (x v : I → E) (U : E) (ε : ℝ) (h : ∀ i, ‖v i - U‖ ≤ ε) :
    |∑ i, midpoint ⟨x i, v i⟩ ⟨x (next i), v (next i)⟩| ≤ ε * ∑ i, ‖x (next i) - x i‖ := by
  let avg i := (1/2 : ℝ) • (v i + v (next i))
  have havg (i : I) : ‖avg i - U‖ ≤ ε := by
    have he : avg i - U = (1/2 : ℝ) • ((v i - U) + (v (next i) - U)) := by
      dsimp [avg]
      module
    rw [he, norm_smul]
    norm_num
    linarith [norm_add_le (v i-U) (v (next i)-U), h i, h (next i)]
  simpa only [avg, midpoint, real_inner_smul_left, div_eq_inv_mul, mul_one] using calibration_bound next x avg U ε havg

end Nexus.Galaxy
end
