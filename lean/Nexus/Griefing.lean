module
public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Linarith

/-!
# One picket and one bridge

Linear arithmetic on the single inequality
`0 ≤ (d - lead) + s₁ + s₂ - shift`: where it is strict, where it is tight, and
that tight points are exactly its Pareto-maximal `(lead, shift)` pairs. The
star-network reserve `min {d - Δ, s + 2η} - b` computed in `src/griefing.rs` is
not stated or proved here.
-/

public section
namespace Nexus.Griefing

/-- The picket alone returns after its light crossing minus the warning lead. -/
def picketMargin (d lead : ℝ) : ℝ := d - lead

/-- Traverse the picket, cross to the bridge, traverse it, and cross back. -/
def cycleSlack (d lead s₁ s₂ shift : ℝ) : ℝ :=
  picketMargin d lead + s₁ - shift + s₂

theorem slack_eq (d lead s₁ s₂ shift : ℝ) :
    cycleSlack d lead s₁ s₂ shift = (d - lead) + (s₁ + s₂) - shift := by
  unfold cycleSlack picketMargin
  linarith

theorem warning_frontier {d lead s₁ s₂ : ℝ} (h : lead ∈ Set.Ico 0 d) :
    0 < picketMargin d lead ∧
    (∀ shift, 0 < cycleSlack d lead s₁ s₂ shift ↔ shift < d + s₁ + s₂ - lead) ∧
    cycleSlack d lead s₁ s₂ (d + s₁ + s₂ - lead) = 0 ∧
    (∀ shift, cycleSlack d lead s₁ s₂ shift < 0 ↔ d + s₁ + s₂ - lead < shift) := by
  obtain ⟨_, hd⟩ := h
  unfold cycleSlack picketMargin
  exact ⟨by linarith, fun _ => by constructor <;> intro <;> linarith,
    by linarith, fun _ => by constructor <;> intro <;> linarith⟩

theorem lead_margin_conservation (d a b s₁ s₂ shift : ℝ) :
    cycleSlack d a s₁ s₂ shift - cycleSlack d b s₁ s₂ shift = b - a := by
  unfold cycleSlack picketMargin
  linarith

/-- Among all warnings and nonnegative-slack bridges at fixed geometry,
the null bridge at each allowable lead is Pareto maximal. Conversely any
strictly positive slack allows a larger bridge at that same lead. -/
theorem pareto_iff {d lead s₁ s₂ shift : ℝ} (valid : lead ∈ Set.Ico 0 d)
    (safe : 0 ≤ cycleSlack d lead s₁ s₂ shift) :
    (∀ a ∈ Set.Ico 0 d, ∀ b, lead ≤ a → shift ≤ b → 0 ≤ cycleSlack d a s₁ s₂ b →
      a = lead ∧ b = shift) ↔ shift = d+s₁+s₂-lead := by
  simp only [slack_eq] at safe ⊢
  constructor
  · intro maximal
    exact (maximal lead valid (d+s₁+s₂-lead) le_rfl (by linarith) (by linarith)).2.symm
  · intro h a _ b ha hb hs
    exact ⟨by linarith, by linarith⟩

end Nexus.Griefing
end
