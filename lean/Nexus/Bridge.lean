module
public import Nexus.Completeness
public import Nexus.KinematicCycles
public import Nexus.SimpleCycle

/-!
# Stationary networks as moving networks

`StationaryNetwork` states chronology as a sign condition on combinatorial cycle
sums. This file realizes such a network over `Space` as a `MovingNetwork` of rest
worldlines, matches closed routes with cycles, and restates the potential theorem
of `Nexus.Completeness` about actual causal itineraries.
-/

@[expose] public section
namespace Nexus.StationaryNetwork
open scoped NNReal
open Kinematics (rest rest_arrival)
variable {M : Type*} (N : StationaryNetwork M Space)

/-- Each mouth rests at its site. The throat entered at mouth `i` exits at
`mate i` with the clock advanced by `shift i`. -/
noncomputable def toMoving : MovingNetwork M M where
  line i := rest (N.site i)
  src i := i
  dst i := N.mate i
  throat i t := t + N.shift i
  continuous_throat _ := continuous_id.add continuous_const
  strict_throat _ := fun _ _ h => add_lt_add_left h _

theorem toMoving_step (e j : M) (t : ℝ) : N.toMoving.step e j t = t + N.arc 1 e j := by
  change (rest (N.site j)).arrival ((rest (N.site (N.mate e))).event (t + N.shift e)) = _
  rw [rest_arrival]
  change t + N.shift e + dist (N.site (N.mate e)) (N.site j) = _
  unfold arc exterior
  ring

/-- No throat is followed at once by its own inverse, including at the closing leg. -/
def RouteReduced : {i j : M} → N.toMoving.Route i j → Prop
  | _, j, .last e _ => N.mate e ≠ j
  | _, _, .cons e (j := m) tail => N.mate e ≠ m ∧ RouteReduced tail

/-- A route realizes a walk, listed most recent entry first. -/
def Realizes {i j : M} (r : N.toMoving.Route i j) (p : List M) : Prop :=
  (∀ t, r.earliest t = t + Walk.cost (N.arc 1) j p) ∧
  (N.RouteReduced r ↔ Walk.valid N.reduced j p)

theorem realizes_last (e j : M) : N.Realizes (.last (N := N.toMoving) e j) [e] := by
  refine ⟨fun t => ?_, ?_⟩
  · change N.toMoving.step e j t = _
    rw [toMoving_step]
    simp [Walk.cost]
  · change N.mate e ≠ j ↔ _
    simp [Walk.valid, reduced]

theorem realizes_cons (e : M) {m k : M} {tail : N.toMoving.Route m k} {q : List M}
    (h : N.Realizes tail (q ++ [m])) :
    N.Realizes (.cons (N := N.toMoving) e tail) (q ++ [m] ++ [e]) := by
  have hl : q ++ [m] ++ [e] = q ++ m :: [e] := by simp
  rw [hl]
  refine ⟨fun t => ?_, ?_⟩
  · change tail.earliest (N.toMoving.step e m t) = _
    rw [h.1, toMoving_step, Walk.cost_cut (N.arc 1) k m q [e]]
    simp only [Walk.cost]
    ring
  · change (N.mate e ≠ m ∧ N.RouteReduced tail) ↔ _
    rw [h.2, Walk.valid_cut N.reduced k m q [e]]
    simp only [Walk.valid, and_true]
    exact and_comm

theorem route_walk {i j : M} (r : N.toMoving.Route i j) :
    ∃ q : List M, N.Realizes r (q ++ [i]) := by
  induction r with
  | last e j => exact ⟨[], N.realizes_last e j⟩
  | @cons e m k tail ih =>
    obtain ⟨q, h⟩ := ih
    exact ⟨q ++ [m], N.realizes_cons e h⟩

theorem walk_route (j : M) (q : List M) :
    ∀ i : M, ∃ r : N.toMoving.Route i j, N.Realizes r (q ++ [i]) := by
  induction q using List.reverseRecOn with
  | nil => exact fun i => ⟨.last (N := N.toMoving) i j, N.realizes_last i j⟩
  | append_singleton q m ih =>
    intro i
    obtain ⟨tail, h⟩ := ih m
    exact ⟨.cons (N := N.toMoving) i tail, N.realizes_cons i h⟩

theorem weight_eq_cost (c : Cycle M) :
    N.weight c = Walk.cost (N.arc 1) c.1 (c.2 ++ [c.1]) := by
  have h := N.scaled_integral 1 c
  rw [one_mul] at h
  exact h.symm

/-- Every closed route is a cycle with return map `τ ↦ τ + weight`. -/
theorem route_to_cycle {i : M} (r : N.toMoving.Route i i) :
    ∃ c : Cycle M, c.1 = i ∧ (N.RouteReduced r ↔ N.Reduced c) ∧
      ∀ τ, r.earliest τ = τ + N.weight c := by
  obtain ⟨q, he, hv⟩ := N.route_walk r
  exact ⟨(i, q), rfl, hv, fun τ => by rw [he, weight_eq_cost]⟩

/-- Every cycle is traversed by a closed route with return map `τ ↦ τ + weight`. -/
theorem cycle_to_route (c : Cycle M) :
    ∃ r : N.toMoving.Route c.1 c.1, (N.RouteReduced r ↔ N.Reduced c) ∧
      ∀ τ, r.earliest τ = τ + N.weight c := by
  obtain ⟨r, he, hv⟩ := N.walk_route c.1 c.2 c.1
  exact ⟨r, hv, fun τ => by rw [he, weight_eq_cost]⟩

/-- A stationary reciprocal matching at distinct sites of `ℝ³` has no closed
causal itinerary (timelike or null) along any reduced route iff its critical
ratio is below one. -/
theorem no_closed_causal_iff [Fintype M] :
    (∀ (i : M) (r : N.toMoving.Route i i), N.RouteReduced r →
      ∀ τ : ℝ, ¬ r.causalItinerary τ τ) ↔ N.critical < 1 := by
  constructor
  · intro h
    apply N.critical_lt_one
    intro c hc
    obtain ⟨r, hr, he⟩ := N.cycle_to_route c
    have hn := h c.1 r (hr.2 hc.2) 0
    rw [r.causal_itinerary_iff, he] at hn
    linarith
  · intro hk i r hr τ
    obtain ⟨c, -, hc, he⟩ := N.route_to_cycle r
    have hw := (N.critical_lt_one_iff.1 hk) c (hc.1 hr)
    rw [r.causal_itinerary_iff, he]
    linarith

/-- The same condition is the existence of a time function `t - Ψ x` with
spacelike leaves that every throat preserves. -/
theorem no_closed_causal_iff_foliation [Fintype M] :
    (∀ (i : M) (r : N.toMoving.Route i i), N.RouteReduced r →
      ∀ τ : ℝ, ¬ r.causalItinerary τ τ) ↔
    ∃ (k : ℝ≥0) (Ψ : Space → ℝ), k < 1 ∧ LipschitzWith k Ψ ∧
      ∀ t i, t + N.shift i - Ψ (N.site (N.mate i)) = t - Ψ (N.site i) :=
  N.no_closed_causal_iff.trans N.critical_lt_one_iff_foliation

/-- Below the critical ratio no route at all, reduced or not, is a closed
timelike itinerary. Unreduced routes can still close on the null boundary. -/
theorem no_closed_timelike [Fintype M] (hk : N.critical < 1) {i : M}
    (r : N.toMoving.Route i i) (τ : ℝ) : ¬ r.itinerary τ τ := by
  obtain ⟨ψ, hp⟩ := N.critical_potential
  obtain ⟨c, -, -, he⟩ := N.route_to_cycle r
  have hb := N.potential_cycle_bound hp c
  have hper : 0 ≤ N.perimeter c := Walk.cost_nonneg (fun _ _ => dist_nonneg) _ _
  rw [← r.closed_timelike_iff, he]
  intro h
  unfold weight at h
  nlinarith [mul_nonneg (sub_nonneg.mpr hk.le) hper]

end Nexus.StationaryNetwork
end
