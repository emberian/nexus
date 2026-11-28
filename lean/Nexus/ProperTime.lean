module
public import Nexus.Worldline
public import Mathlib.Analysis.Calculus.MeanValue

/-!
# Proper-time bounds and the inertial arrival formula

`proper_gap_growth` is a mean-value estimate for a unit-normalized four-velocity
with bounded speed. `inertial_arrival` is the future root of the null quadratic
for a straight worldline. Neither is used by the network theorems.
-/

@[expose] public section
namespace Nexus.Worldline
open scoped RealInnerProductSpace
variable {u : Worldline}

/-- Differential normalization of the mouth clock and its future four-velocity. -/
structure ProperMotion (u : Worldline) where
  rate : ℝ → ℝ
  velocity : ℝ → Space
  time_deriv : ∀ τ, HasDerivAt (fun s => u.clock s) (rate τ) τ
  space_deriv : ∀ τ, HasDerivAt (fun s => (u.event s).2) (velocity τ) τ
  future : ∀ τ, 0 < rate τ
  unit : ∀ τ, (rate τ)^2 - ‖velocity τ‖^2 = 1
  speed_bound : ∀ τ, ‖velocity τ‖ ≤ (u.speed : ℝ) * rate τ

noncomputable def coneRate (u : Worldline) := Real.sqrt ((1 - (u.speed : ℝ)) / (1 + u.speed))

theorem coneRate_pos (u : Worldline) : 0 < coneRate u :=
  Real.sqrt_pos.2 (div_pos (sub_pos.mpr u.subluminal) (by positivity))

theorem velocity_gap (m : ProperMotion u) (τ : ℝ) : coneRate u ≤ m.rate τ - ‖m.velocity τ‖ := by
  let A := m.rate τ
  let n := ‖m.velocity τ‖
  let v : ℝ := u.speed
  have hn : n ≤ v*A := m.speed_bound τ
  have ha : 0 < A := m.future τ
  have hv : v < 1 := u.subluminal
  have hd : 0 < A-n := by linarith [mul_lt_of_lt_one_left ha hv]
  have hunit : (A-n)*(A+n) = 1 := by nlinarith [m.unit τ]
  have hh : (1-v)*(A+n) ≤ (1+v)*(A-n) := by linarith
  have hp : 0 < 1+v := by dsimp [v]; positivity
  apply (Real.sqrt_le_left hd.le).2
  apply (div_le_iff₀ hp).2
  nlinarith only [mul_le_mul_of_nonneg_right hh hd.le, congrArg ((1-v) * ·) hunit]

theorem proper_gap_growth (m : ProperMotion u) (p : Event) {a b : ℝ} (hab : a ≤ b) :
    coneRate u * (b-a) ≤ u.gap p (u.clock b) - u.gap p (u.clock a) := by
  let f t := (u.event t).2 - (u.event a).2
  let B t := u.clock t - u.clock a - coneRate u * (t-a)
  have df t : HasDerivAt f (m.velocity t) t := (m.space_deriv t).sub_const _
  have dB t : HasDerivAt B (m.rate t - coneRate u) t := by
    simpa [B, Pi.sub_def] using ((m.time_deriv t).sub_const (u.clock a)).sub
      (((hasDerivAt_id t).sub_const a).const_mul (coneRate u))
  have bound := image_norm_le_of_norm_deriv_right_le_deriv_boundary
    (f := f) (B := B) (a := a) (b := b)
    (fun t _ => (df t).continuousAt.continuousWithinAt)
    (fun t _ => (df t).hasDerivWithinAt) (by simp [f, B]) dB
    (fun t _ => by linarith [velocity_gap m t]) (Set.right_mem_Icc.mpr hab)
  change ‖u.pos (u.clock b) - u.pos (u.clock a)‖ ≤
    u.clock b - u.clock a - coneRate u * (b-a) at bound
  have ht := dist_triangle p.2 (u.pos (u.clock a)) (u.pos (u.clock b))
  rw [dist_comm (u.pos (u.clock a)), dist_eq_norm (u.pos (u.clock b)) (u.pos (u.clock a))] at ht
  unfold gap
  linarith

theorem proper_arrival_bound (m : ProperMotion u) (p q : Event) :
    |u.arrival p - u.arrival q| ≤ (|p.1-q.1| + dist p.2 q.2) / coneRate u := by
  wlog h : u.arrival q ≤ u.arrival p generalizing p q
  · simpa only [abs_sub_comm (u.arrival q), abs_sub_comm q.1, dist_comm q.2] using
      this q p (le_of_not_ge h)
  rw [abs_of_nonneg (sub_nonneg.mpr h), le_div_iff₀ (coneRate_pos u)]
  have hg := proper_gap_growth m q h
  simp only [arrival, OrderIso.apply_symm_apply, gap_hit, sub_zero] at hg
  have hz := u.gap_hit p
  unfold gap at hg hz
  unfold arrival
  linarith [dist_triangle p.2 q.2 (u.pos (u.hit p)), le_abs_self (p.1 - q.1)]

/-- Future root of the null quadratic for an inertial proper-time worldline,
including the coincident-event case. -/
theorem inertial_arrival (p o : Event) (w : Space) (A : ℝ) (hA : 0 < A)
    (hunit : A^2 - ‖w‖^2 = 1)
    (line : ∀ τ, u.event τ = (o.1 + A*τ, o.2 + τ • w)) :
    let dt := p.1-o.1
    let dx := p.2-o.2
    let η := -A*dt + ⟪w,dx⟫
    u.arrival p = -η + Real.sqrt (η^2 + ‖dx‖^2 - dt^2) := by
  let s := u.arrival p
  let dt := p.1-o.1
  let dx := p.2-o.2
  let η := -A*dt + ⟪w,dx⟫
  change s = -η + Real.sqrt (η^2 + ‖dx‖^2 - dt^2)
  have null : (u.event s).1 - p.1 = dist (u.event s).2 p.2 := by
    have hz := u.gap_hit p
    simpa [s, arrival, event, gap, sub_eq_zero, dist_comm] using hz
  rw [line, dist_eq_norm] at null
  change o.1 + A*s - p.1 = ‖o.2 + s • w - p.2‖ at null
  have hv : o.2 + s • w - p.2 = s • w - dx := by dsimp [dx]; abel
  rw [hv] at null
  have ht : A*s-dt = ‖s • w - dx‖ := by dsimp [dt]; linarith
  have hnorm := norm_sub_sq_real (s • w) dx
  rw [← ht, norm_smul, real_inner_smul_left, Real.norm_eq_abs, mul_pow, sq_abs] at hnorm
  have hsquare : η^2 + ‖dx‖^2 - dt^2 = (s+η)^2 := by
    dsimp [η]
    nlinarith only [hnorm, congrArg (s^2 * ·) hunit]
  have hw : ‖w‖ ≤ A := by nlinarith [norm_nonneg w]
  have hcs := real_inner_le_norm w (s • w - dx)
  rw [inner_sub_right, real_inner_smul_right, real_inner_self_eq_norm_sq, ← ht] at hcs
  have hpos : 0 ≤ s+η := by
    dsimp [η]
    nlinarith only [hcs, mul_le_mul_of_nonneg_right hw (ht ▸ norm_nonneg _),
      congrArg (s * ·) hunit]
  rw [hsquare, Real.sqrt_sq hpos]
  ring

end Nexus.Worldline
end
