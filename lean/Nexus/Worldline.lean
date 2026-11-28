module
public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Topology.MetricSpace.Lipschitz
public import Mathlib.Topology.Order.IntermediateValue
public import Mathlib.Tactic.Linarith

/-!
# Earliest light-cone arrival on a subluminal worldline

A worldline is a `speed`-Lipschitz curve in `ℝ³` with `speed < 1` and an increasing
reparametrization. Stripped of names: for a Lipschitz-(<1) curve `x`, the function
`t ↦ t - t₀ - dist x₀ (x t)` is continuous and strictly increasing, so it has a unique
zero (intermediate value theorem), and that zero is the least parameter causally
after `(t₀, x₀)`. `causal_iff`, `timelike_iff` and `transfer_regular` are the facts
used downstream.
-/

@[expose] public section
namespace Nexus
open scoped NNReal

abbrev Space := EuclideanSpace ℝ (Fin 3)
abbrev Event := ℝ × Space

def Causal (p q : Event) := dist p.2 q.2 ≤ q.1 - p.1
def Timelike (p q : Event) := dist p.2 q.2 < q.1 - p.1

/-- An eternal spatial trajectory in coordinate time, with an increasing clock
parametrization. A proper-time clock can be used without differentiating the path. -/
structure Worldline where
  pos : ℝ → Space
  clock : ℝ ≃o ℝ
  speed : ℝ≥0
  subluminal : speed < 1
  motion : LipschitzWith speed pos

namespace Worldline
variable (u : Worldline)

def event (τ : ℝ) : Event := (u.clock τ, u.pos (u.clock τ))
noncomputable def gap (p : Event) (t : ℝ) : ℝ := t - p.1 - dist p.2 (u.pos t)

theorem gap_growth (p : Event) {a b : ℝ} (hab : a ≤ b) :
    (1 - (u.speed : ℝ)) * (b-a) ≤ u.gap p b - u.gap p a := by
  have hs := u.motion.dist_le_mul b a
  rw [Real.dist_eq, abs_of_nonneg (sub_nonneg.mpr hab)] at hs
  have ht := dist_triangle p.2 (u.pos a) (u.pos b)
  rw [dist_comm (u.pos a) (u.pos b)] at ht
  unfold gap
  linarith

theorem gap_strictMono (p : Event) : StrictMono (u.gap p) := by
  intro a b hab
  have hs : (u.speed : ℝ) < 1 := u.subluminal
  linarith [u.gap_growth p hab.le, mul_pos (sub_pos.mpr hs) (sub_pos.mpr hab)]

theorem exists_null (p : Event) : ∃ t, u.gap p t = 0 := by
  let d := dist p.2 (u.pos p.1)
  have hs : 0 < 1 - (u.speed : ℝ) := sub_pos.mpr u.subluminal
  let b := p.1 + d / (1 - (u.speed : ℝ))
  have hab : p.1 ≤ b := le_add_of_nonneg_right (div_nonneg dist_nonneg hs.le)
  have ha : u.gap p p.1 = -d := by simp [gap, d]
  have hlen : (1 - (u.speed : ℝ)) * (b - p.1) = d := by
    dsimp [b]
    field_simp
    ring
  have hg := u.gap_growth p hab
  rw [hlen, ha] at hg
  have hc : Continuous (u.gap p) :=
    (continuous_id.sub continuous_const).sub (continuous_const.dist u.motion.continuous)
  obtain ⟨t, _, ht⟩ := intermediate_value_Icc hab hc.continuousOn
    (show (0 : ℝ) ∈ Set.Icc (u.gap p p.1) (u.gap p b) from
      ⟨by rw [ha]; exact neg_nonpos.mpr dist_nonneg, by linarith⟩)
  exact ⟨t, ht⟩

noncomputable def hit (p : Event) : ℝ := (u.exists_null p).choose

theorem gap_hit (p : Event) : u.gap p (u.hit p) = 0 := (u.exists_null p).choose_spec

noncomputable def arrival (p : Event) : ℝ := u.clock.symm (u.hit p)

theorem causal_iff (p : Event) (τ : ℝ) : Causal p (u.event τ) ↔ u.arrival p ≤ τ := by
  change dist p.2 (u.pos (u.clock τ)) ≤ u.clock τ - p.1 ↔ _
  rw [← sub_nonneg]
  change 0 ≤ u.gap p (u.clock τ) ↔ _
  rw [← u.gap_hit p,
    (u.gap_strictMono p).le_iff_le]
  exact u.clock.symm_apply_le.symm

theorem timelike_iff (p : Event) (τ : ℝ) : Timelike p (u.event τ) ↔ u.arrival p < τ := by
  change dist p.2 (u.pos (u.clock τ)) < u.clock τ - p.1 ↔ _
  rw [← sub_pos]
  change 0 < u.gap p (u.clock τ) ↔ _
  rw [← u.gap_hit p,
    (u.gap_strictMono p).lt_iff_lt]
  exact u.clock.symm_apply_lt.symm

theorem arrival_isLeast (p : Event) : IsLeast {τ | Causal p (u.event τ)} (u.arrival p) :=
  ⟨(u.causal_iff ..).2 le_rfl, fun _ h => (u.causal_iff ..).1 h⟩

theorem arrival_eq_sInf (p : Event) :
    u.arrival p = sInf {τ | Causal p (u.event τ)} := (u.arrival_isLeast p).csInf_eq.symm

theorem hit_bound (p q : Event) :
    (1 - (u.speed : ℝ)) * |u.hit p - u.hit q| ≤ |p.1 - q.1| + dist p.2 q.2 := by
  wlog h : u.hit q ≤ u.hit p generalizing p q
  · simpa only [abs_sub_comm (u.hit q), abs_sub_comm q.1, dist_comm q.2] using
      this q p (le_of_not_ge h)
  rw [abs_of_nonneg (sub_nonneg.mpr h)]
  have hg := u.gap_growth q h
  rw [u.gap_hit q] at hg
  have hz := u.gap_hit p
  unfold gap at hg hz
  linarith [dist_triangle p.2 q.2 (u.pos (u.hit p)), le_abs_self (p.1 - q.1)]

theorem arrival_continuous : Continuous u.arrival := by
  have hs : 0 < 1 - (u.speed : ℝ) := sub_pos.mpr u.subluminal
  have hl : LipschitzWith ⟨2 / (1 - (u.speed : ℝ)), by positivity⟩ u.hit := by
    apply LipschitzWith.of_dist_le_mul
    intro p q
    rw [Real.dist_eq, Prod.dist_eq, Real.dist_eq]
    change _ ≤ 2 / (1 - (u.speed : ℝ)) * _
    rw [div_mul_eq_mul_div, le_div_iff₀ hs]
    linarith [u.hit_bound p q, le_max_left |p.1-q.1| (dist p.2 q.2),
      le_max_right |p.1-q.1| (dist p.2 q.2)]
  exact u.clock.symm.continuous.comp hl.continuous

theorem event_timelike {a b : ℝ} (h : a < b) : Timelike (u.event a) (u.event b) := by
  have hc := u.clock.strictMono h
  have hv := u.motion.dist_le_mul (u.clock b) (u.clock a)
  rw [Real.dist_eq, abs_of_nonneg (sub_nonneg.mpr hc.le), dist_comm] at hv
  exact hv.trans_lt ((mul_lt_mul_of_pos_right (show (u.speed : ℝ) < 1 from u.subluminal)
    (sub_pos.mpr hc)).trans_eq (one_mul _))

theorem arrival_mono_causal {p q : Event} (h : Causal p q) : u.arrival p ≤ u.arrival q := by
  apply (u.causal_iff ..).1
  have hq := (u.arrival_isLeast q).1
  change Causal q (u.event (u.arrival q)) at hq
  unfold Causal at *
  linarith [dist_triangle p.2 q.2 (u.event (u.arrival q)).2]

theorem arrival_strict_timelike {p q : Event} (h : Timelike p q) : u.arrival p < u.arrival q := by
  apply (u.timelike_iff ..).1
  have hq := (u.arrival_isLeast q).1
  change Causal q (u.event (u.arrival q)) at hq
  unfold Timelike at *
  unfold Causal at hq
  linarith [dist_triangle p.2 q.2 (u.event (u.arrival q)).2]

noncomputable def transfer (v : Worldline) (τ : ℝ) := u.arrival (v.event τ)

theorem transfer_regular (v : Worldline) :
    Continuous (u.transfer v) ∧ StrictMono (u.transfer v) :=
  ⟨u.arrival_continuous.comp (v.clock.continuous.prodMk (v.motion.continuous.comp v.clock.continuous)),
   fun _ _ h => u.arrival_strict_timelike (v.event_timelike h)⟩

end Worldline
end Nexus
end
