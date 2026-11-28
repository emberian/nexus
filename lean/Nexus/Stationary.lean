module
public import Nexus.ShortestPath
public import Mathlib.Topology.MetricSpace.Lipschitz
public import Mathlib.Tactic.Ring

/-!
# Stationary networks: cycle sums and potentials

Stripped of names this is the easy half of the potential theorem for difference
constraints: a vertex potential that matches each throat shift and is `k`-Lipschitz
between sites with `k < 1` bounds every reduced cycle sum below by a positive
number (`soundness`), and McShane–Whitney extension (`LipschitzOnWith.extend_real`)
extends it to the ambient metric space (`global_foliation`). The cycle sums here
are combinatorial; `Nexus.Bridge` identifies them with return maps of routes.
-/

@[expose] public section
namespace Nexus
open scoped NNReal
variable {M X : Type*} [MetricSpace X]

/-- Along each nonconstant future causal segment the calibrated time increases,
even when the segment is lightlike. -/
theorem foliation_time_strict {k : ℝ≥0} {Ψ : X → ℝ} (hk : k < 1) (hΨ : LipschitzWith k Ψ)
    {p q : ℝ × X} (hne : p ≠ q) (h : dist p.2 q.2 ≤ q.1 - p.1) :
    p.1 - Ψ p.2 < q.1 - Ψ q.2 := by
  by_cases he : p.2 = q.2
  · rw [he, dist_self] at h
    have ht : p.1 ≠ q.1 := fun ht => hne (Prod.ext ht he)
    rw [he]
    linarith [lt_of_le_of_ne (by linarith : p.1 ≤ q.1) ht]
  · have hl := (hΨ.dist_le_mul p.2 q.2).trans_lt (mul_lt_of_lt_one_left (dist_pos.mpr he) hk)
    rw [Real.dist_eq, abs_sub_comm] at hl
    linarith [le_abs_self (Ψ q.2 - Ψ p.2)]

/-- The entry mouth indexes the oriented throat. Its mate indexes the inverse. -/
structure StationaryNetwork (M X : Type*) [MetricSpace X] where
  site : M → X
  distinct : Function.Injective site
  mate : M → M
  reciprocal : Function.Involutive mate
  disjoint : ∀ i, mate i ≠ i
  shift : M → ℝ
  reverse_shift : ∀ i, shift (mate i) = -shift i

namespace StationaryNetwork
variable (N : StationaryNetwork M X)

def exterior (i j : M) := dist (N.site (N.mate i)) (N.site j)
def reduced (i j : M) := N.mate i ≠ j
def arc (k : ℝ) (i j : M) := N.shift i + k * N.exterior i j

/-- Read the intermediate entries in reverse chronological order. Closing back
to the base is structural and includes the last-to-first exterior leg. -/
abbrev Cycle (M : Type*) := M × List M
def integral (f : M → M → ℝ) (c : Cycle M) := Walk.cost f c.1 (c.2 ++ [c.1])
def perimeter (c : Cycle M) := integral N.exterior c
def jump (c : Cycle M) := integral (fun i _ => N.shift i) c
def weight (c : Cycle M) := N.jump c + N.perimeter c
def Reduced (c : Cycle M) := Walk.valid N.reduced c.1 (c.2 ++ [c.1])
def Simple (c : Cycle M) := (c.2 ++ [c.1]).Nodup

theorem scaled_integral (k : ℝ) (c : Cycle M) :
    integral (N.arc k) c = N.jump c + k * N.perimeter c := by
  suffices h : ∀ (j : M) (p : List M), Walk.cost (N.arc k) j p =
      Walk.cost (fun i _ => N.shift i) j p + k * Walk.cost N.exterior j p from h ..
  intro j p
  induction p generalizing j with
  | nil => simp [Walk.cost]
  | cons i p ih => simp only [Walk.cost, ih, arc]; ring

theorem perimeter_pos (c : Cycle M) (h : N.Reduced c) : 0 < N.perimeter c := by
  have aux (j : M) (p : List M) (hp : p ≠ []) (hv : Walk.valid N.reduced j p) :
      0 < Walk.cost N.exterior j p := by
    induction p generalizing j with
    | nil => contradiction
    | cons i p ih =>
      have hpos : 0 < N.exterior i j := dist_pos.mpr (N.distinct.ne hv.1)
      cases p with
      | nil => simpa [Walk.cost] using hpos
      | cons a p => exact add_pos (ih i (by simp) hv.2) hpos
  exact aux _ _ (by simp) h

private def origin (j : M) : List M → M
  | [] => j
  | i :: p => origin i p

private theorem origin_close (j b : M) (p : List M) : origin j (p ++ [b]) = b := by
  induction p generalizing j with
  | nil => rfl
  | cons _ _ ih => exact ih _

theorem telescopes (ψ : M → ℝ) (c : Cycle M) :
    integral (fun i j => ψ j - ψ i) c = 0 := by
  have sum (j : M) (p : List M) :
      Walk.cost (fun i j => ψ j - ψ i) j p = ψ j - ψ (origin j p) := by
    induction p generalizing j with
    | nil => simp [Walk.cost, origin]
    | cons i p ih => simp only [Walk.cost, origin, ih]; ring
  simp [integral, sum, origin_close]

def Potential (k : ℝ) (ψ : M → ℝ) : Prop :=
  (∀ i, ψ (N.mate i) - ψ i = N.shift i) ∧
  ∀ i j, |ψ j - ψ i| ≤ k * dist (N.site i) (N.site j)

theorem potential_cycle_bound {k : ℝ} {ψ : M → ℝ} (h : N.Potential k ψ) (c : Cycle M) :
    0 ≤ N.jump c + k * N.perimeter c := by
  have step (i j : M) : ψ j - ψ i ≤ N.arc k i j := by
    dsimp [arc, exterior]
    linarith [h.1 i, (le_abs_self _).trans (h.2 (N.mate i) j)]
  have sum (j : M) (p : List M) :
      Walk.cost (fun i j => ψ j - ψ i) j p ≤ Walk.cost (N.arc k) j p := by
    induction p generalizing j with
    | nil => rfl
    | cons i p ih => exact add_le_add (ih i) (step i j)
  rw [← N.scaled_integral, ← telescopes ψ c]
  exact sum ..

theorem soundness {k : ℝ} {ψ : M → ℝ} (hk : k < 1) (h : N.Potential k ψ)
    (c : Cycle M) (hc : N.Reduced c) : 0 < N.weight c := by
  unfold weight
  linarith [N.potential_cycle_bound h c, mul_pos (sub_pos.mpr hk) (N.perimeter_pos c hc)]

/-- McShane–Whitney extension interpolates each mouth at the same constant.
Every graph t = a + Ψ(x) is spacelike and every throat preserves t - Ψ(x). -/
theorem global_foliation {k : ℝ≥0} {ψ : M → ℝ} (hk : k < 1) (h : N.Potential k ψ) :
    ∃ Ψ : X → ℝ, LipschitzWith k Ψ ∧ (∀ i, Ψ (N.site i) = ψ i) ∧
      (∀ t i, (t + N.shift i) - Ψ (N.site (N.mate i)) = t - Ψ (N.site i)) ∧
      (∀ a, ∀ x y : X, x ≠ y → |(a + Ψ x) - (a + Ψ y)| < dist x y) := by
  let f := Function.extend N.site ψ (fun _ => 0)
  have hf (i : M) : f (N.site i) = ψ i := N.distinct.extend_apply ..
  have hl : LipschitzOnWith k f (Set.range N.site) := by
    apply LipschitzOnWith.of_dist_le_mul
    rintro _ ⟨i, rfl⟩ _ ⟨j, rfl⟩
    rw [Real.dist_eq, hf, hf, abs_sub_comm]
    exact h.2 i j
  obtain ⟨Ψ, hΨ, he⟩ := hl.extend_real
  have hi (i : M) : Ψ (N.site i) = ψ i := (he (Set.mem_range_self i)).symm.trans (hf i)
  refine ⟨Ψ, hΨ, hi, ?_, ?_⟩
  · intro t i
    rw [hi, hi, ← h.1 i]
    ring
  · intro a x y hxy
    rw [add_sub_add_left_eq_sub, ← Real.dist_eq]
    exact (hΨ.dist_le_mul x y).trans_lt (mul_lt_of_lt_one_left (dist_pos.mpr hxy) hk)

end StationaryNetwork
end Nexus
end
