module
public import Mathlib.Basic.Real.Basic
public import Mathlib.Tactic.Linarith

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

end Nexus.Griefing
end
