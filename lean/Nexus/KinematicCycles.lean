module
public import Nexus.Kinematics
public import Nexus.Itinerary
public import Mathlib.Algebra.Order.GroupWithZero.OrderIso

/-!
# The kinematic instances as moving networks

`getchell_timelike` runs the `getchell_B` tree through `MovingNetwork.Route`, so
the negative cycle sum is a closed timelike itinerary in the sense of
`Nexus.Itinerary`. `comoving_no_ctc` shows a boosted zero-offset pair has none.
-/

@[expose] public section
namespace Nexus.Kinematics

noncomputable def planeInSpace (p : Plane) : Space := !₂[p 0, p 1, 0]

theorem plane_dist (p q : Plane) : dist (planeInSpace p) (planeInSpace q) = dist p q := by
  simp [EuclideanSpace.dist_eq, planeInSpace, Fin.sum_univ_succ]

def rest (x : Space) : Worldline where
  pos := fun _ => x
  clock := OrderIso.refl _
  speed := 0
  subluminal := zero_lt_one
  motion := LipschitzWith.const _

theorem rest_arrival (x : Space) (p : Event) : (rest x).arrival p = p.1 + dist p.2 x := by
  have h := (rest x).gap_hit p
  change (rest x).hit p - p.1 - dist p.2 x = 0 at h
  change (rest x).hit p = _
  linarith

/-- Directed orientations of the three deployed tree edges. -/
inductive Gate | outward01 | inward10 | outward12 | inward21 | outward03 | inward30

noncomputable def Gate.endpoints : Gate → Plane × Plane
  | .outward01 => (S₀,S₁)
  | .inward10 => (S₁,S₀)
  | .outward12 => (S₁,S₂)
  | .inward21 => (S₂,S₁)
  | .outward03 => (S₀,S₃)
  | .inward30 => (S₃,S₀)

noncomputable def Gate.offset (g : Gate) : ℝ :=
  let lag := sigma (dist g.endpoints.1 g.endpoints.2) (7/10)
  match g with
  | .outward01 | .outward12 | .outward03 => lag
  | .inward10 | .inward21 | .inward30 => -lag

noncomputable def tree : MovingNetwork Plane Gate where
  line p := rest (planeInSpace p)
  src g := g.endpoints.1
  dst g := g.endpoints.2
  throat g t := t + g.offset
  continuous_throat _ := continuous_id.add continuous_const
  strict_throat _ := fun _ _ h => add_lt_add_left h _

noncomputable def treeCycle : tree.Route S₀ S₀ :=
  .cons (N := tree) Gate.outward03 (.cons (N := tree) Gate.inward21 (.last (N := tree) Gate.inward10 S₀))

theorem tree_step (g : Gate) (j : Plane) (τ : ℝ) :
    tree.step g j τ = τ + g.offset + dist g.endpoints.2 j := by
  change (rest (planeInSpace j)).arrival ((rest (planeInSpace g.endpoints.2)).event (τ+g.offset)) = _
  rw [rest_arrival]
  change τ + g.offset + dist (planeInSpace g.endpoints.2) (planeInSpace j) = _
  rw [plane_dist]

theorem getchell_timelike (τ : ℝ) : treeCycle.itinerary τ τ := by
  apply (treeCycle.closed_timelike_iff τ).1
  have hw := getchell_B.2.2.2.2.2.2
  change tree.step .inward10 S₀ (tree.step .inward21 S₁ (tree.step .outward03 S₂ τ)) < τ
  simp only [tree_step, Gate.offset, Gate.endpoints, dist_self, add_zero, dist_comm S₂ S₁, dist_comm S₁ S₀]
  linarith

noncomputable def axis (x : ℝ) : Space := !₂[x,0,0]

theorem axis_dist (x y : ℝ) : dist (axis x) (axis y) = |x-y| := by
  simp [axis, EuclideanSpace.dist_eq, Fin.sum_univ_succ, Real.dist_eq, Real.sqrt_sq_eq_abs]

variable {β : ℝ} (hb : 0 < β) (h₁ : β < 1)

include hb h₁ in
theorem gamma_pos : 0 < gamma β := by
  apply one_div_pos.mpr
  apply Real.sqrt_pos.2
  nlinarith [mul_pos hb (sub_pos.mpr h₁)]

/-- The boosted fixed rest-coordinate mouth, expressed as x(t) = βt + x'/γ. -/
noncomputable def comovingLine (x : ℝ) : Worldline where
  pos t := axis (β*t + x/gamma β)
  clock := (OrderIso.addRight (β*x)).trans (OrderIso.mulLeft₀ _ (gamma_pos hb h₁))
  speed := ⟨β, hb.le⟩
  subluminal := h₁
  motion := by
    apply LipschitzWith.of_dist_le_mul
    intro t s
    rw [axis_dist, add_sub_add_right_eq_sub, ← mul_sub, abs_mul, abs_of_pos hb, Real.dist_eq]
    rfl

theorem comoving_event (x τ : ℝ) : (comovingLine hb h₁ x).event τ =
    ((boost β τ x).1, axis (boost β τ x).2) := by
  have h := (snapshot_geometry (L := x) hb h₁ (τ+β*x)).2.2.2
  simp only [add_sub_cancel_right, boost, mul_zero, zero_add] at h
  apply Prod.ext
  · rfl
  · apply congrArg axis
    change β*(gamma β*(τ+β*x)) + x/gamma β = gamma β*(x+β*τ)
    linarith

theorem comoving_transfer (x y τ : ℝ) :
    (comovingLine hb h₁ y).transfer (comovingLine hb h₁ x) τ = τ + |y-x| := by
  let u := comovingLine hb h₁ y
  let p := (comovingLine hb h₁ x).event τ
  apply (u.arrival_isLeast p).unique
  have reach (s : ℝ) : Causal p (u.event s) ↔ |y-x| ≤ s-τ := by
    dsimp only [p, u, Causal]
    rw [comoving_event, comoving_event]
    simp only [axis_dist, abs_sub_comm (boost β τ x).2]
    exact boosted_causal_iff hb h₁ τ s x y
  exact ⟨(reach _).2 (by linarith), fun s h => by linarith [(reach s).1 h]⟩

noncomputable def comovingPair (L : ℝ) : MovingNetwork Bool Bool where
  line i := comovingLine hb h₁ (if i then L else 0)
  src i := i
  dst i := !i
  throat _ := id
  continuous_throat _ := continuous_id
  strict_throat _ := strictMono_id

theorem comoving_no_ctc (L : ℝ) {i : Bool} (c : (comovingPair hb h₁ L).Route i i) (τ : ℝ) :
    ¬ c.itinerary τ τ := by
  have step (e j : Bool) (t : ℝ) : t ≤ (comovingPair hb h₁ L).step e j t := by
    simp [MovingNetwork.step, comovingPair, comoving_transfer]
  have forward {a b : Bool} (r : (comovingPair hb h₁ L).Route a b) (t : ℝ) : t ≤ r.earliest t := by
    induction r generalizing t with
    | last e j => exact step e j t
    | @cons e j k tail ih => exact (step e j t).trans (ih _)
  exact fun h => (forward c τ).not_gt ((c.itinerary_iff τ τ).1 h)

end Nexus.Kinematics
end
