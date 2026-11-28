module
public import Nexus.Itinerary
public import Nexus.Completeness
public import Nexus.Galaxy
public import Nexus.Griefing
public import Nexus.KinematicCycles
public import Nexus.ProperTime
public import Nexus.Bridge
public import Nexus.Tolerance
meta import Lean.Util.CollectAxioms

@[expose] public section
namespace Nexus.Verify
open scoped NNReal

def point : Bool → ℝ
  | false => 0
  | true => 1

def pair (k : ℝ) : StationaryNetwork Bool ℝ where
  site := point
  distinct := by intro a b; cases a <;> cases b <;> norm_num [point]
  mate := (! ·)
  reciprocal := Bool.not_not
  disjoint := by decide
  shift i := k * point (!i) - k * point i
  reverse_shift i := by simp

theorem pair_potential {k : ℝ} (hk : 0 ≤ k) : (pair k).Potential k (fun i => k*point i) := by
  refine ⟨fun _ => rfl, ?_⟩
  intro i j
  cases i <;> cases j <;> simp [pair, point, Real.dist_eq, abs_of_nonneg hk]

theorem pair_single (k : ℝ) : (true, []) ∈ (pair k).simpleCycles ∧
    (pair k).weight (true, []) = 1-k ∧ (pair k).ratio (true, []) = k := by
  refine ⟨⟨by simp [StationaryNetwork.Simple], ⟨(by decide : false ≠ true), trivial⟩⟩, ?_, ?_⟩ <;>
    simp [StationaryNetwork.weight, StationaryNetwork.ratio, StationaryNetwork.jump,
      StationaryNetwork.perimeter, StationaryNetwork.integral, Walk.cost,
      StationaryNetwork.exterior, pair, point, Real.dist_eq]
  ring

theorem pair_critical {k : ℝ} (hk : 0 ≤ k) : (pair k).critical = k :=
  le_antisymm ((pair k).critical_minimal hk (pair_potential hk))
    (by simpa only [(pair_single k).2.2] using (pair k).ratio_le (pair_single k).1)

theorem safe_pair :
    (pair (1/2)).critical = 1/2 ∧
    (∀ c ∈ (pair (1/2)).simpleCycles, 0 < (pair (1/2)).weight c) :=
  ⟨pair_critical (by norm_num), fun c hc =>
    (pair _).soundness (by norm_num : (1/2:ℝ) < 1) (pair_potential (by norm_num)) c hc.2⟩

/-- Allowing an immediate inverse introduces an unreduced zero-weight return
even for a strictly spacelike global calibration. -/
theorem inverse_mutation :
    (pair (1/2)).critical < 1 ∧ ¬(pair (1/2)).Reduced (false, [true]) ∧
      (pair (1/2)).weight (false, [true]) = 0 := by
  refine ⟨by rw [safe_pair.1]; norm_num, fun h => h.1 rfl, ?_⟩
  norm_num [StationaryNetwork.weight, StationaryNetwork.jump, StationaryNetwork.perimeter,
    StationaryNetwork.integral, Walk.cost, StationaryNetwork.exterior, pair, point, Real.dist_eq]

/-- At exactly one, a reduced simple cycle is null. -/
theorem strictness_mutation :
    (pair 1).Potential 1 (fun i => 1*point i) ∧ (pair 1).critical = 1 ∧
    (true, []) ∈ (pair 1).simpleCycles ∧ (pair 1).weight (true, []) = 0 :=
  ⟨pair_potential zero_le_one, pair_critical zero_le_one, (pair_single 1).1,
    by rw [(pair_single 1).2.1]; norm_num⟩

open Kinematics (rest rest_arrival)

def rest_proper (x : Space) : (rest x).ProperMotion where
  rate := fun _ => 1
  velocity := fun _ => 0
  time_deriv := hasDerivAt_id
  space_deriv t := hasDerivAt_const t x
  future _ := zero_lt_one
  unit _ := by simp
  speed_bound _ := by simp [rest]

noncomputable def endSite : Space := !₂[1,0,0]

theorem endSite_norm : ‖endSite‖ = 1 := by
  have h := EuclideanSpace.real_norm_sq_eq endSite
  norm_num [Fin.sum_univ_succ, endSite] at h
  change ‖endSite‖ = 1 ∨ ‖endSite‖ = -1 at h
  rcases h with h | h
  · exact h
  · linarith [norm_nonneg endSite]

noncomputable def movingExample (shift : ℝ) : MovingNetwork Bool Unit where
  line i := rest (if i then endSite else 0)
  src _ := false
  dst _ := true
  throat _ τ := τ + shift
  continuous_throat _ := continuous_id.add continuous_const
  strict_throat _ := fun _ _ h => add_lt_add_left h _

noncomputable def lap (shift : ℝ) : (movingExample shift).Route false false := .last (N := movingExample shift) () false

theorem lap_earliest (shift τ : ℝ) : (lap shift).earliest τ = τ + shift + 1 := by
  change (rest 0).arrival ((rest endSite).event (τ + shift)) = _
  rw [rest_arrival]
  change τ + shift + dist endSite 0 = _
  rw [dist_zero_right, endSite_norm]

noncomputable def spaceSite (i : Bool) : Space := if i then endSite else 0

theorem spaceSite_dist (i j : Bool) : dist (spaceSite i) (spaceSite j) = |point i - point j| := by
  cases i <;> cases j <;> simp [spaceSite, point, endSite_norm]

/-- The two-mouth pair of `pair`, placed in `ℝ³`. -/
noncomputable def spair (k : ℝ) : StationaryNetwork Bool Space where
  site := spaceSite
  distinct := by
    intro a b h
    have hd := spaceSite_dist a b
    rw [h, dist_self] at hd
    cases a <;> cases b <;> simp_all [point]
  mate := (! ·)
  reciprocal := Bool.not_not
  disjoint := by decide
  shift i := k * point (!i) - k * point i
  reverse_shift i := by simp

theorem spair_potential {k : ℝ} (hk : 0 ≤ k) : (spair k).Potential k (fun i => k*point i) := by
  refine ⟨fun _ => rfl, fun i j => ?_⟩
  have h : |k*point j - k*point i| = k * dist (spaceSite i) (spaceSite j) := by
    rw [spaceSite_dist, ← mul_sub, abs_mul, abs_of_nonneg hk, abs_sub_comm]
  exact h.le

/-- The safe pair has no closed causal itinerary on reduced routes and no closed
timelike itinerary on any route. -/
theorem bridge_witness :
    (∀ (i : Bool) (r : (spair (1/2)).toMoving.Route i i), (spair (1/2)).RouteReduced r →
      ∀ τ : ℝ, ¬ r.causalItinerary τ τ) ∧
    (∀ (i : Bool) (r : (spair (1/2)).toMoving.Route i i) (τ : ℝ), ¬ r.itinerary τ τ) := by
  have hk : (spair (1/2)).critical < 1 :=
    ((spair (1/2)).critical_minimal (by norm_num) (spair_potential (by norm_num))).trans_lt
      (by norm_num)
  exact ⟨(spair (1/2)).no_closed_causal_iff.2 hk,
    fun _ r τ => (spair (1/2)).no_closed_timelike hk r τ⟩

noncomputable def backtrack (k : ℝ) : (spair k).toMoving.Route false false :=
  .cons (N := (spair k).toMoving) false (.last (N := (spair k).toMoving) true false)

/-- Without reducedness the equivalence fails: a throat followed by its own
inverse returns on the null boundary below the critical ratio. -/
theorem reduced_route_mutation :
    (spair (1/2)).critical < 1 ∧ ¬ (spair (1/2)).RouteReduced (backtrack (1/2)) ∧
      ∀ τ : ℝ, (backtrack (1/2)).causalItinerary τ τ := by
  refine ⟨((spair (1/2)).critical_minimal (by norm_num) (spair_potential (by norm_num))).trans_lt
    (by norm_num), fun h => h.1 rfl, fun τ => ?_⟩
  apply ((backtrack (1/2)).causal_itinerary_iff τ τ).2
  change (spair (1/2)).toMoving.step true false ((spair (1/2)).toMoving.step false true τ) ≤ τ
  rw [StationaryNetwork.toMoving_step, StationaryNetwork.toMoving_step]
  norm_num [StationaryNetwork.arc, StationaryNetwork.exterior, spair, spaceSite, point]

noncomputable def nullLap : (spair 1).toMoving.Route true true :=
  .last (N := (spair 1).toMoving) true true

/-- At ratio one a reduced route closes on the null boundary. -/
theorem strict_route_mutation :
    (spair 1).RouteReduced nullLap ∧ (∀ τ : ℝ, nullLap.causalItinerary τ τ) ∧
      ¬ (spair 1).critical < 1 := by
  have hr : (spair 1).RouteReduced nullLap := (by decide : (!true) ≠ true)
  have hc (τ : ℝ) : nullLap.causalItinerary τ τ := by
    apply (nullLap.causal_itinerary_iff τ τ).2
    change (spair 1).toMoving.step true true τ ≤ τ
    rw [StationaryNetwork.toMoving_step]
    norm_num [StationaryNetwork.arc, StationaryNetwork.exterior, spair, spaceSite, point,
      endSite_norm]
  exact ⟨hr, hc, fun hk => (spair 1).no_closed_causal_iff.2 hk true nullLap hr 0 (hc 0)⟩

noncomputable def doubleLap : (movingExample (-2)).Route false false :=
  .cons (N := movingExample (-2)) () (lap (-2))

/-- A twice-wound closed timelike route repeats its entry mouth. The reduction
returns a witness with distinct entry mouths. -/
theorem simple_cycle_witness :
    doubleLap.itinerary 0 0 ∧ ¬ doubleLap.sources.Nodup ∧
    ∃ (k : Bool) (c : (movingExample (-2)).Route k k) (σ : ℝ),
      c.sources.Nodup ∧ c.throats.length ≤ 2 ∧ c.itinerary σ σ := by
  have h : doubleLap.itinerary 0 0 := by
    apply (doubleLap.closed_timelike_iff 0).mp
    change (lap (-2)).earliest ((lap (-2)).earliest 0) < 0
    rw [lap_earliest, lap_earliest]
    norm_num
  refine ⟨h, ?_, ?_⟩
  · simp [doubleLap, lap, MovingNetwork.Route.sources, MovingNetwork.Route.throats]
  · obtain ⟨k, c, σ, hn, _, hc⟩ := doubleLap.exists_simple_timelike h
    exact ⟨k, c, σ, hn, by simpa using c.simple_length_le hn, hc⟩

/-- Three trunks on a line: `i–i'` from 0 to 10, `j–j'` around its far end,
`k–k'` around its near end. -/
inductive Six | i | i' | j | j' | k | k'
  deriving DecidableEq

instance : Fintype Six :=
  ⟨{.i, .i', .j, .j', .k, .k'}, by intro a; cases a <;> simp⟩

def sixPos : Six → ℝ
  | .i => 0 | .i' => 10 | .j => 9 | .j' => 11 | .k => -1 | .k' => 1

def sixMate : Six → Six
  | .i => .i' | .i' => .i | .j => .j' | .j' => .j | .k => .k' | .k' => .k

def sixInd : Six → ℝ
  | .i => 0 | .i' => 1 | .j => 1 | .j' => 1 | .k => 0 | .k' => 0

/-- Tolerance `e` on the long trunk and `f` on the trunk `j–j'`. -/
def sixTol (e f : ℝ) : Six → ℝ
  | .i => e | .i' => e | .j => f | .j' => f | _ => 0

def six : StationaryNetwork Six ℝ where
  site := sixPos
  distinct := by
    intro a b h
    cases a <;> cases b <;> first | rfl | (norm_num [sixPos] at h)
  mate := sixMate
  reciprocal := by intro a; cases a <;> rfl
  disjoint := by intro a; cases a <;> decide
  shift := fun _ => 0
  reverse_shift := by intro; simp

theorem six_safe (δ : Six → ℝ) (hδ : ∀ a, δ (six.mate a) = -δ a)
    (hb : ∀ a, |δ a| ≤ sixTol 5 0 a) :
    ∀ c, (six.withShift δ hδ).Reduced c → 0 < (six.withShift δ hδ).weight c := by
  have hi : |δ .i| ≤ 5 := hb .i
  have hi' : δ .i' = -δ .i := hδ .i
  have hj : δ .j = 0 := abs_nonpos_iff.1 (hb .j)
  have hj' : δ .j' = 0 := abs_nonpos_iff.1 (hb .j')
  have hk : δ .k = 0 := abs_nonpos_iff.1 (hb .k)
  have hk' : δ .k' = 0 := abs_nonpos_iff.1 (hb .k')
  have hp : (six.withShift δ hδ).Potential (5/8) (fun a => δ .i * sixInd a) := by
    refine ⟨fun a => ?_, fun a b => ?_⟩
    · cases a <;>
        simp [StationaryNetwork.withShift, six, sixMate, sixInd, hi', hj, hj', hk, hk']
    · have hind : |sixInd b - sixInd a| ≤ (1/8) * dist (sixPos a) (sixPos b) := by
        cases a <;> cases b <;> norm_num [sixInd, sixPos, Real.dist_eq]
      change |δ .i * sixInd b - δ .i * sixInd a| ≤ 5/8 * dist (sixPos a) (sixPos b)
      rw [← mul_sub, abs_mul]
      have := mul_le_mul_of_nonneg_right hi (abs_nonneg (sixInd b - sixInd a))
      linarith
  exact fun c hc => (six.withShift δ hδ).soundness (by norm_num) hp c hc

/-- Enter `i`, then `j`, then `i'`, then `k`: no mouth twice, the long trunk
in both directions. -/
def sixCycle : StationaryNetwork.Cycle Six := (.i, [.k, .i', .j])

/-- The box of half-width 5 on the long trunk is safe, so the criterion over
cycles using each trunk at most once holds. Counting tolerances over all
cycles with distinct entry mouths would reject it: `sixCycle` has perimeter 4
and tolerance sum 10. -/
theorem tolerance_mutation :
    (∀ (δ : Six → ℝ) (hδ : ∀ a, δ (six.mate a) = -δ a), (∀ a, |δ a| ≤ sixTol 5 0 a) →
      ∀ c, (six.withShift δ hδ).Reduced c → 0 < (six.withShift δ hδ).weight c) ∧
    (∀ c, six.Reduced c → six.TrunkSimple c →
      ((StationaryNetwork.entries c).map (sixTol 5 0)).sum < six.perimeter c) ∧
    six.Reduced sixCycle ∧ StationaryNetwork.Simple sixCycle ∧ ¬ six.TrunkSimple sixCycle ∧
    six.perimeter sixCycle < ((StationaryNetwork.entries sixCycle).map (sixTol 5 0)).sum := by
  have hε : ∀ a, 0 ≤ sixTol 5 0 a := by intro a; cases a <;> norm_num [sixTol]
  have hsym : ∀ a, sixTol 5 0 (six.mate a) = sixTol 5 0 a := by intro a; cases a <;> rfl
  refine ⟨six_safe, (six.robust_iff _ hε hsym).1 six_safe, ?_, ?_, ?_, ?_⟩
  · simp [StationaryNetwork.Reduced, sixCycle, Walk.valid, StationaryNetwork.reduced, six, sixMate]
  · simp [StationaryNetwork.Simple, sixCycle]
  · simp [StationaryNetwork.TrunkSimple, StationaryNetwork.entries, sixCycle, six, sixMate]
  · norm_num [StationaryNetwork.perimeter, StationaryNetwork.integral, Walk.cost,
      StationaryNetwork.exterior, StationaryNetwork.entries, sixCycle, six, sixPos, sixMate,
      sixTol, Real.dist_eq]

/-- With tolerances 9 and 1 the two-trunk cycle `i`, `j'` is tight, and the box
is not safe. -/
theorem tolerance_tight :
    six.Reduced (.i, [.j']) ∧ six.TrunkSimple (.i, [.j']) ∧
    ((StationaryNetwork.entries (Six.i, [Six.j'])).map (sixTol 9 1)).sum =
      six.perimeter (.i, [.j']) ∧
    ¬ ∀ (δ : Six → ℝ) (hδ : ∀ a, δ (six.mate a) = -δ a), (∀ a, |δ a| ≤ sixTol 9 1 a) →
      ∀ c, (six.withShift δ hδ).Reduced c → 0 < (six.withShift δ hδ).weight c := by
  have hε : ∀ a, 0 ≤ sixTol 9 1 a := by intro a; cases a <;> norm_num [sixTol]
  have hsym : ∀ a, sixTol 9 1 (six.mate a) = sixTol 9 1 a := by intro a; cases a <;> rfl
  have hr : six.Reduced (.i, [.j']) := by
    simp [StationaryNetwork.Reduced, Walk.valid, StationaryNetwork.reduced, six, sixMate]
  have ht : six.TrunkSimple (.i, [.j']) := by
    simp [StationaryNetwork.TrunkSimple, StationaryNetwork.entries, six, sixMate]
  have he : ((StationaryNetwork.entries (Six.i, [Six.j'])).map (sixTol 9 1)).sum =
      six.perimeter (.i, [.j']) := by
    norm_num [StationaryNetwork.perimeter, StationaryNetwork.integral, Walk.cost,
      StationaryNetwork.exterior, StationaryNetwork.entries, six, sixPos, sixMate,
      sixTol, Real.dist_eq]
  refine ⟨hr, ht, he, fun h => ?_⟩
  have hlt := (six.robust_iff _ hε hsym).1 h (.i, [.j']) hr ht
  rw [he] at hlt
  exact lt_irrefl _ hlt

theorem pair_ne_two (i : Bool) : (pair (1/2)).site i ≠ 2 := by
  cases i <;> norm_num [pair, point]

theorem pair_ne_three (i : Bool) : (pair (1/2)).site i ≠ 3 := by
  cases i <;> norm_num [pair, point]

theorem two_ne_three : (2:ℝ) ≠ 3 := by norm_num

/-- A link from 2 to 3 beside the safe pair: shift `1/2` is admissible, shift
`1` is not. -/
theorem link_window :
    (∀ c ∈ ((pair (1/2)).addLink 2 3 (1/2) pair_ne_two pair_ne_three two_ne_three).simpleCycles,
      0 < ((pair (1/2)).addLink 2 3 (1/2) pair_ne_two pair_ne_three two_ne_three).weight c) ∧
    ¬ (∀ c ∈ ((pair (1/2)).addLink 2 3 1 pair_ne_two pair_ne_three two_ne_three).simpleCycles,
      0 < ((pair (1/2)).addLink 2 3 1 pair_ne_two pair_ne_three two_ne_three).weight c) := by
  constructor
  · rw [StationaryNetwork.addLink_admissible_iff]
    refine ⟨⟨1/2, by norm_num⟩, fun x => x/2, ?_, ?_, ?_, ?_⟩
    · exact NNReal.coe_lt_coe.1 (by rw [NNReal.coe_one]; change (1/2:ℝ) < 1; norm_num)
    · apply LipschitzWith.of_dist_le_mul
      intro x y
      rw [Real.dist_eq, Real.dist_eq]
      have h : |x/2 - y/2| = 1/2 * |x - y| := by
        rw [← sub_div, abs_div, abs_of_pos (by norm_num : (0:ℝ) < 2)]
        ring
      exact h.le
    · intro i
      cases i <;> norm_num [pair, point]
    · norm_num
  · intro h
    obtain ⟨k, Ψ, hk, hΨ, -, hz⟩ := (StationaryNetwork.addLink_admissible_iff _ _ _ _ _ _ _).1 h
    have hd := hΨ.dist_le_mul 3 2
    rw [Real.dist_eq, Real.dist_eq, hz] at hd
    norm_num at hd
    exact absurd hk (not_lt.2 hd)

theorem moving_and_pruning_witness :
    (lap (-2)).itinerary 0 0 ∧ ∀ t ∈ Set.Icc (0:ℝ) (1/2), t < (lap 0).earliest t := by
  constructor
  · apply ((lap (-2)).closed_timelike_iff 0).mp
    norm_num [lap_earliest]
  · apply (lap 0).prune_interval
    norm_num [lap_earliest]

/-- Both snapshot alarms fire for the same safe one-light-year pair. -/
theorem false_alarms_witness :
    let β : ℝ := 4/5
    1 / Kinematics.gamma β < Kinematics.gamma β * β * 1 ∧
    1 / Kinematics.gamma β < β*1 ∧
    (∀ τ, (Kinematics.comovingLine (β := β) (by norm_num) (by norm_num) 1).transfer
      (Kinematics.comovingLine (β := β) (by norm_num) (by norm_num) 0) τ = τ+1) ∧
    (∀ i (c : (Kinematics.comovingPair (β := β) (by norm_num) (by norm_num) 1).Route i i) τ,
      ¬ c.itinerary τ τ) := by
  dsimp only
  have h := Kinematics.snapshot_thresholds (β := 4/5) (L := 1) (by norm_num) (by norm_num) (by norm_num)
  refine ⟨h.1.mpr ?_, h.2.mpr ?_, ?_, fun _ c τ => Kinematics.comoving_no_ctc (by norm_num) (by norm_num) 1 c τ⟩
  · nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 5 by norm_num)]
  · apply (div_lt_iff₀ (by positivity)).mpr
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num), Real.sqrt_nonneg 2]
  · intro τ
    rw [Kinematics.comoving_transfer]
    norm_num

theorem galaxy_witness :
    ∃ a b c : Galaxy.Star (EuclideanSpace ℝ (Fin 2)),
      Galaxy.triangle Galaxy.localRest a b c = -8 ∧ Galaxy.triangle Galaxy.midpoint a b c = -4 ∧
      (∃ t s : ℝ, Galaxy.midpoint a b + 1 < t ∧ t + Galaxy.midpoint b c + 1 < s ∧
        s + Galaxy.midpoint c a + 1 < 0) := by
  obtain ⟨h₁, h₂, _, times⟩ := Galaxy.three_star_loop (1/2) 8 1 (by norm_num) (by norm_num)
  exact ⟨_, _, _, h₁.trans (by norm_num), h₂.trans (by norm_num), times⟩

open scoped RealInnerProductSpace in
theorem calibration_witness :
    let v := fun i : Bool => if i then (-1/4 : ℝ) else 1/4
    (∀ i, ‖v i - 0‖ ≤ 1/4) ∧
    |∑ i : Bool, ⟪v i, point (!i) - point i⟫| = (1/4) * ∑ i : Bool, ‖point (!i) - point i‖ := by
  constructor
  · intro i
    cases i <;> norm_num
  · norm_num [Fintype.sum_bool, point, Real.inner_apply]

theorem griefing_witness :
    (2:ℝ) ∈ Set.Ico 0 5 ∧ Griefing.cycleSlack 5 2 1 2 6 = 0 ∧
    (∀ a ∈ Set.Ico (0:ℝ) 5, ∀ b, 2 ≤ a → 6 ≤ b → 0 ≤ Griefing.cycleSlack 5 a 1 2 b →
      a = 2 ∧ b = 6) := by
  have h : (2:ℝ) ∈ Set.Ico 0 5 := by norm_num
  have hz : Griefing.cycleSlack 5 2 1 2 6 = 0 := by norm_num [Griefing.slack_eq]
  exact ⟨h, hz, (Griefing.pareto_iff h hz.ge).2 (by norm_num)⟩

end Nexus.Verify
end

open Lean Elab Command in
/- Check the transitive axiom dependencies of every public declaration in this library. -/
run_cmd do
  let env ← getEnv
  for (decl, _) in env.constants.toList do
    if (`Nexus).isPrefixOf decl then
      for ax in ← Lean.collectAxioms decl do
        unless #[``propext, ``Classical.choice, ``Quot.sound].contains ax do
          throwError "{decl} depends on unexpected axiom {ax}"

#print axioms Nexus.Worldline.proper_gap_growth
#print axioms Nexus.Worldline.inertial_arrival
#print axioms Nexus.MovingNetwork.Route.closed_timelike_iff
#print axioms Nexus.MovingNetwork.Route.prune_interval
#print axioms Nexus.StationaryNetwork.soundness
#print axioms Nexus.StationaryNetwork.completeness
#print axioms Nexus.StationaryNetwork.positive_cycles_global
#print axioms Nexus.StationaryNetwork.no_closed_causal_iff
#print axioms Nexus.StationaryNetwork.no_closed_causal_iff_foliation
#print axioms Nexus.StationaryNetwork.no_closed_timelike
#print axioms Nexus.StationaryNetwork.critical_lt_one_iff_foliation
#print axioms Nexus.MovingNetwork.violation_iff_simple
#print axioms Nexus.MovingNetwork.Route.exists_simple_causal
#print axioms Nexus.Verify.reduced_route_mutation
#print axioms Nexus.Verify.strict_route_mutation
#print axioms Nexus.Verify.simple_cycle_witness
#print axioms Nexus.StationaryNetwork.robust_iff
#print axioms Nexus.StationaryNetwork.addLink_admissible_iff
#print axioms Nexus.StationaryNetwork.link_pins
#print axioms Nexus.Verify.tolerance_mutation
#print axioms Nexus.Verify.tolerance_tight
#print axioms Nexus.Verify.link_window
#print axioms Nexus.Kinematics.getchell_timelike
#print axioms Nexus.Kinematics.comoving_no_ctc
#print axioms Nexus.Kinematics.getchell_B
#print axioms Nexus.Kinematics.boosted_arrival
#print axioms Nexus.Kinematics.snapshot_thresholds
#print axioms Nexus.Galaxy.simultaneous_iff
#print axioms Nexus.Galaxy.boost_shift
#print axioms Nexus.Galaxy.midpoint_triangle
#print axioms Nexus.Galaxy.three_star_loop
#print axioms Nexus.Galaxy.midpoint_calibration_bound
#print axioms Nexus.Griefing.pareto_iff
#print axioms Nexus.Griefing.warning_frontier
#print axioms Nexus.Verify.inverse_mutation
#print axioms Nexus.Verify.strictness_mutation
