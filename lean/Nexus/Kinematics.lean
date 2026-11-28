module
public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Tactic.Linarith

/-!
# Concrete kinematic instances

`getchell_B` is one explicit four-site planar tree at cruise speed `7/10` whose
deployment lags give a negative cycle sum. `boosted_causal_iff` is Lorentz
invariance of the causal relation in 1+1 dimensions, and `snapshot_thresholds`
solves two inequalities in `β` (golden ratio and `1/√2`).
-/

@[expose] public section
namespace Nexus.Kinematics
open Real

noncomputable def sigma (D β : ℝ) := D / β * (1 - √(1 - β^2))

theorem sigma_rationalized {β : ℝ} (hβ : 0 < β) (h₁ : β < 1) (D : ℝ) :
    sigma D β = D * (β / (1 + √(1 - β^2))) := by
  have hs := Real.sq_sqrt (show 0 ≤ 1 - β^2 by nlinarith [mul_pos hβ (sub_pos.mpr h₁)])
  unfold sigma
  field_simp
  nlinarith [congrArg (D * ·) hs]

theorem single_gate {D β : ℝ} (hD : 0 < D) (hb : 0 < β) (h₁ : β < 1) :
    |sigma D β| < D := by
  rw [sigma_rationalized hb h₁, abs_of_pos (by positivity)]
  apply mul_lt_of_lt_one_right hD
  apply (div_lt_one (by positivity)).2
  linarith [Real.sqrt_nonneg (1-β^2)]

abbrev Plane := EuclideanSpace ℝ (Fin 2)
noncomputable def S₀ : Plane := !₂[0, 0]
noncomputable def S₁ : Plane := !₂[6, 8]
noncomputable def S₂ : Plane := !₂[10, 1/5]
noncomputable def S₃ : Plane := !₂[10, 0]

/-- Deploy 0→3, cross 3→2 by light, then traverse 2→1→0 in reverse. -/
theorem getchell_B :
    let β : ℝ := 7/10
    let lag := fun a b : Plane => sigma (dist a b) β
    ‖S₀‖ < ‖S₁‖ ∧ ‖S₁‖ < ‖S₂‖ ∧ ‖S₀‖ < ‖S₃‖ ∧
    |lag S₀ S₁| < dist S₀ S₁ ∧ |lag S₁ S₂| < dist S₁ S₂ ∧ |lag S₀ S₃| < dist S₀ S₃ ∧
    lag S₀ S₃ + dist S₃ S₂ - lag S₁ S₂ - lag S₀ S₁ < 0 := by
  dsimp only
  have radii (x y : ℝ) : ‖(!₂[x,y] : Plane)‖ ^ 2 = x^2 + y^2 := by
    simp [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_two]
  have chord (a b x y : ℝ) :
      dist (!₂[a,b] : Plane) !₂[x,y] ^ 2 = (a-x)^2 + (b-y)^2 := by
    simp [EuclideanSpace.dist_sq_eq, Fin.sum_univ_two, Real.dist_eq]
  have r0 := radii 0 0
  have r1 := radii 6 8
  have r2 := radii 10 (1/5)
  have r3 := radii 10 0
  change ‖S₀‖ ^ 2 = _ at r0
  change ‖S₁‖ ^ 2 = _ at r1
  change ‖S₂‖ ^ 2 = _ at r2
  change ‖S₃‖ ^ 2 = _ at r3
  have d01 := chord 0 0 6 8
  have d03 := chord 0 0 10 0
  have d12 := chord 6 8 10 (1/5)
  have d32 := chord 10 0 10 (1/5)
  change dist S₀ S₁ ^ 2 = _ at d01
  change dist S₀ S₃ ^ 2 = _ at d03
  change dist S₁ S₂ ^ 2 = _ at d12
  change dist S₃ S₂ ^ 2 = _ at d32
  have h01 : dist S₀ S₁ = 10 := by nlinarith [dist_nonneg (x := S₀) (y := S₁)]
  have h03 : dist S₀ S₃ = 10 := by nlinarith [dist_nonneg (x := S₀) (y := S₃)]
  have h12 : 4 < dist S₁ S₂ := by nlinarith [dist_nonneg (x := S₁) (y := S₂)]
  have h32 : dist S₃ S₂ = 1/5 := by nlinarith [dist_nonneg (x := S₃) (y := S₂)]
  refine ⟨?_, ?_, ?_, single_gate (by linarith) (by norm_num) (by norm_num),
    single_gate (by linarith) (by norm_num) (by norm_num),
    single_gate (by linarith) (by norm_num) (by norm_num), ?_⟩
  · nlinarith [norm_nonneg S₁]
  · nlinarith [norm_nonneg S₂]
  · nlinarith [norm_nonneg S₃]
  · rw [h01, h03, h32, sigma_rationalized (by norm_num) (by norm_num) (dist S₁ S₂)]
    have hs := Real.sq_sqrt (show (0:ℝ) ≤ 1 - (7/10:ℝ)^2 by norm_num)
    have hq : (1/4 : ℝ) < (7/10) / (1 + √(1-(7/10:ℝ)^2)) := by
      apply (lt_div_iff₀ (by positivity)).2
      nlinarith
    linarith [mul_lt_mul_of_pos_left hq (show 0 < dist S₁ S₂ by linarith)]

noncomputable def gamma (β : ℝ) := 1 / √(1 - β^2)

/-- Boost an event from the common rest frame of the two mouths. -/
noncomputable def boost (β τ x : ℝ) : ℝ × ℝ :=
  (gamma β * (τ + β*x), gamma β * (x + β*τ))

private theorem sqrt_pos_of_speed {β : ℝ} (hb : 0 < β) (h₁ : β < 1) : 0 < √(1-β^2) :=
  Real.sqrt_pos.2 (by nlinarith [mul_pos hb (sub_pos.mpr h₁)])

theorem boosted_causal_iff {β : ℝ} (hb : 0 < β) (h₁ : β < 1) (τ s x y : ℝ) :
    |(boost β s y).2 - (boost β τ x).2| ≤ (boost β s y).1 - (boost β τ x).1 ↔
    |y - x| ≤ s - τ := by
  have hg : 0 < gamma β := one_div_pos.mpr (sqrt_pos_of_speed hb h₁)
  have hp := mul_pos hg (show 0 < 1 + β by linarith)
  have hm := mul_pos hg (sub_pos.mpr h₁)
  simp only [boost, abs_le]
  constructor
  · rintro ⟨h, h'⟩
    constructor
    · by_contra! bad
      nlinarith [mul_pos hp (sub_pos.mpr bad)]
    · by_contra! bad
      nlinarith [mul_pos hm (sub_pos.mpr bad)]
  · rintro ⟨h, h'⟩
    constructor
    · nlinarith [mul_nonneg hp.le (sub_nonneg.mpr h)]
    · nlinarith [mul_nonneg hm.le (sub_nonneg.mpr h')]

/-- Either orientation of a zero-offset throat exits at the same rest-clock
reading. The earliest causal return is a light ray, exactly L later. -/
theorem boosted_arrival {β L : ℝ} (hb : 0 < β) (h₁ : β < 1) (hL : 0 < L)
    (τ x y : ℝ) (hxy : |y-x| = L) :
    IsLeast {s | |(boost β s y).2 - (boost β τ x).2| ≤
      (boost β s y).1 - (boost β τ x).1} (τ + L) ∧ τ < τ + L := by
  simp only [boosted_causal_iff hb h₁, hxy, IsLeast, Set.mem_ofPred_eq, lowerBounds]
  exact ⟨⟨by linarith, fun _ h => by linarith⟩, by linarith⟩

/-- An equal-clock crossing moves in lab time. To compare on one lab-time
slice, the far clock must instead be read at τ - βL. -/
theorem snapshot_geometry {β L : ℝ} (hb : 0 < β) (h₁ : β < 1) (τ : ℝ) :
    (boost β τ L).1 - (boost β τ 0).1 = gamma β * β * L ∧
    (boost β (τ-β*L) L).1 = (boost β τ 0).1 ∧
    τ - (τ-β*L) = β*L ∧
    (boost β (τ-β*L) L).2 - (boost β τ 0).2 = L / gamma β := by
  have hr := sqrt_pos_of_speed hb h₁
  simp only [boost, mul_zero, add_zero, zero_add]
  refine ⟨by ring, by ring, by ring, ?_⟩
  unfold gamma
  field_simp
  nlinarith [congrArg (L * ·) (Real.sq_sqrt (show 0 ≤ 1-β^2 by nlinarith [mul_pos hb (sub_pos.mpr h₁)]))]

theorem snapshot_thresholds {β L : ℝ} (hb : 0 < β) (h₁ : β < 1) (hL : 0 < L) :
    (L / gamma β < gamma β * β * L ↔ (√5 - 1)/2 < β) ∧
    (L / gamma β < β*L ↔ 1/√2 < β) := by
  let r := √(1-β^2)
  have hr : 0 < r := sqrt_pos_of_speed hb h₁
  have hrs : r^2 = 1-β^2 := Real.sq_sqrt (by nlinarith [mul_pos hb (sub_pos.mpr h₁)])
  have h5 := Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num)
  have h2 := Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)
  have h2p : 0 < √(2:ℝ) := by positivity
  change (L / (1/r) < 1/r*β*L ↔ _) ∧ (L / (1/r) < β*L ↔ _)
  rw [div_div_eq_mul_div, div_one, one_div_mul_eq_div, div_mul_eq_mul_div, lt_div_iff₀ hr]
  have hfirst : L*r*r < β*L ↔ 1-β^2 < β := by
    rw [mul_assoc, ← sq, hrs, mul_comm β, mul_lt_mul_iff_right₀ hL]
  rw [hfirst, mul_comm L, mul_lt_mul_iff_left₀ hL, div_lt_iff₀ h2p]
  constructor
  · constructor <;> intro h <;> by_contra! bad
    · nlinarith [sq_nonneg (√5 - (2*β+1)), mul_nonneg (by linarith : 0 ≤ √5-(2*β+1))
        (show 0 ≤ √5+(2*β+1) by positivity)]
    · nlinarith [mul_pos (by linarith : 0 < (2*β+1)-√5)
        (show 0 < (2*β+1)+√5 by positivity)]
  · constructor <;> intro h <;> by_contra! bad
    · nlinarith [mul_pos (sub_pos.mpr h) (show 0 < β+r by positivity),
        mul_nonneg (sub_nonneg.mpr bad) (show 0 ≤ 1+β*√2 by positivity),
        congrArg (β^2 * ·) h2]
    · nlinarith [mul_nonneg (sub_nonneg.mpr bad) (show 0 ≤ r+β by positivity),
        mul_pos (sub_pos.mpr h) (show 0 < β*√2+1 by positivity), congrArg (β^2 * ·) h2]

end Nexus.Kinematics
end
