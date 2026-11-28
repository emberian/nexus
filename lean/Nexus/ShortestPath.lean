module
public import Mathlib.Data.Set.Finite.List
public import Mathlib.Data.Fintype.Card
public import Mathlib.Order.ConditionallyCompleteLattice.Finset
public import Mathlib.Algebra.Order.Archimedean.Real.Basic
public import Mathlib.Tactic.Linarith

/-!
# Shortest simple-path labels

The standard fact behind Bellman–Ford: if every simple cycle has nonnegative
cost, the minimum cost over simple paths ending at each vertex satisfies the
triangle inequality along every edge (`relax`).
-/

@[expose] public section
namespace Nexus.Walk
variable {V : Type*}

/-- A walk ending at j, stored with the most recent predecessor first. -/
def cost (w : V → V → ℝ) : V → List V → ℝ
  | _, [] => 0
  | j, i :: p => cost w i p + w i j

def valid (edge : V → V → Prop) : V → List V → Prop
  | _, [] => True
  | j, i :: p => edge i j ∧ valid edge i p

/-- Cutting at the indicated occurrence of b separates two linked walks. -/
theorem cost_cut (w : V → V → ℝ) (j b : V) (p q : List V) :
    cost w j (p ++ b :: q) = cost w j (p ++ [b]) + cost w b q := by
  induction p generalizing j with
  | nil => simp [cost, add_comm]
  | cons i p ih => simp only [List.cons_append, cost, ih]; linarith

theorem valid_cut (edge : V → V → Prop) (j b : V) (p q : List V) :
    valid edge j (p ++ b :: q) ↔ valid edge j (p ++ [b]) ∧ valid edge b q := by
  induction p generalizing j with
  | nil => simp [valid]
  | cons i p ih => simp [valid, ih, and_assoc]

theorem cost_nonneg {w : V → V → ℝ} (h : ∀ i j, 0 ≤ w i j) (j : V) (p : List V) :
    0 ≤ cost w j p := by
  induction p generalizing j with
  | nil => exact le_rfl
  | cons i p ih => exact add_nonneg (ih i) (h i j)

variable (edge : V → V → Prop) (w : V → V → ℝ)

/-- Simple paths from a virtual zero-cost source that can start at any vertex. -/
def pathCosts (j : V) : Set ℝ :=
  (cost w j) '' {p | (j :: p).Nodup ∧ valid edge j p}

theorem pathCosts_finite [Fintype V] (j : V) : (pathCosts edge w j).Finite := by
  apply Set.Finite.image
  apply (List.finite_length_le V (Fintype.card V)).subset
  intro p hp
  exact (List.nodup_cons.mp hp.1).2.length_le_card

theorem zero_mem (j : V) : 0 ∈ pathCosts edge w j :=
  ⟨[], by simp [valid], rfl⟩

noncomputable def label (j : V) := sInf (pathCosts edge w j)

theorem shortest [Fintype V] (j : V) : IsLeast (pathCosts edge w j) (label edge w j) :=
  (Set.nonempty_of_mem (zero_mem edge w j)).isLeast_csInf (pathCosts_finite edge w j)

def SimpleNonnegative := ∀ (j : V) (p : List V), (p ++ [j]).Nodup →
  valid edge j (p ++ [j]) → 0 ≤ cost w j (p ++ [j])

/-- The Bellman inequalities follow by appending one edge to a shortest simple
path. A repeated endpoint cuts off a simple nonnegative cycle. -/
theorem relax [Fintype V] (h : SimpleNonnegative edge w) {i j : V} (e : edge i j) :
    label edge w j ≤ label edge w i + w i j := by
  obtain ⟨p, ⟨hn, hv⟩, he⟩ := (shortest edge w i).1
  rw [← he]
  change label edge w j ≤ cost w j (i :: p)
  have hvalid : valid edge j (i :: p) := ⟨e, hv⟩
  by_cases hj : j ∈ i :: p
  · obtain ⟨a, b, hab⟩ := List.mem_iff_append.mp hj
    rw [hab] at hn hvalid ⊢
    obtain ⟨hcycle, hb⟩ := (valid_cut edge j j a b).mp hvalid
    have hn' : ((a ++ [j]) ++ b).Nodup := by simpa using hn
    have hz := h j a (List.Nodup.of_append_left hn') hcycle
    have htail : (j :: b).Nodup := List.Nodup.of_append_right hn
    have hle := (shortest edge w j).2 (show cost w j b ∈ pathCosts edge w j from
      ⟨b, ⟨htail, hb⟩, rfl⟩)
    rw [cost_cut]
    linarith
  · exact (shortest edge w j).2 ⟨i :: p, ⟨List.nodup_cons.mpr ⟨hj, hn⟩, hvalid⟩, rfl⟩

end Nexus.Walk
end
