module
public import Mathlib.Analysis.InnerProductSpace.Basic
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Module

public section
namespace Nexus.Galaxy
open scoped RealInnerProductSpace BigOperators

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

structure Star (E : Type*) where
  x : E
  u : E

def localRest (a b : Star E) : ℝ := ⟪a.u, b.x - a.x⟫
noncomputable def midpoint (a b : Star E) : ℝ := ⟪a.u + b.u, b.x - a.x⟫ / 2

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

theorem half_counterexample :
    let a : Star ℝ := ⟨0, 1/2⟩
    let b : Star ℝ := ⟨1, 0⟩
    let c : Star ℝ := ⟨2, 0⟩
    triangle localRest a b c = 1/2 ∧ triangle midpoint a b c = -(1/4) := by
  norm_num [triangle, localRest, midpoint, Real.inner_apply]

/-- Three separated stations with velocity contrast parameter v. Each exterior
transfer costs ℓ. The opposite orientation contributes zero local-rest shift. -/
theorem three_star_loop (v L ℓ : ℝ) (hℓ : 0 ≤ ℓ) (h : 3 * ℓ < v * L) :
    let a : Star ℝ := ⟨0, 0⟩
    let b : Star ℝ := ⟨L, -2*v/3⟩
    let c : Star ℝ := ⟨2*L, 2*v/3⟩
    triangle localRest a b c = -2*(v*L) ∧ triangle midpoint a b c = -(v*L) ∧
    triangle localRest a b c + 3*ℓ < 0 ∧ triangle midpoint a b c + 3*ℓ < 0 := by
  simp [triangle, localRest, midpoint]
  constructor
  · ring
  constructor
  · ring
  · constructor <;> linarith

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
