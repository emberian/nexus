module
public import Nexus.Stationary

/-!
# The critical ratio and the converse potential theorem

The converse half of the potential theorem for difference constraints, with a
ratio parameter: `critical` is the maximum of `-jump / perimeter` over reduced
simple cycles (a maximum cycle ratio), and shortest simple-path labels at that
ratio give a potential (`critical_potential`). Hence positivity of all reduced
cycle sums, of the reduced simple ones, `critical < 1`, and existence of a
Lipschitz-(<1) time function preserved by the throats are equivalent
(`critical_lt_one_iff`, `all_cycles_iff_simple`, `critical_lt_one_iff_foliation`).
The reduction to reduced cycles on a reciprocal matching is the part that is not
in a textbook.
-/

@[expose] public section
namespace Nexus.StationaryNetwork
open scoped NNReal

variable {M X : Type*} [MetricSpace X] [Fintype M] (N : StationaryNetwork M X)

def simpleCycles : Set (Cycle M) := {c | Simple c ∧ N.Reduced c}

theorem simpleCycles_finite : N.simpleCycles.Finite := by
  apply ((Set.finite_univ : (Set.univ : Set M).Finite).prod
    (List.finite_length_le M (Fintype.card M))).subset
  intro c hc
  exact ⟨Set.mem_univ _, (List.Nodup.of_append_left hc.1).length_le_card⟩

noncomputable def ratio (c : Cycle M) := -N.jump c / N.perimeter c

/-- Include zero to give the empty network its sharp constant as well. -/
noncomputable def critical := sSup (insert 0 (N.ratio '' N.simpleCycles))

private theorem ratios_finite : (insert 0 (N.ratio '' N.simpleCycles)).Finite :=
  (N.simpleCycles_finite.image _).insert _

theorem critical_nonneg : 0 ≤ N.critical := le_csSup N.ratios_finite.bddAbove (Set.mem_insert ..)

theorem ratio_le {c : Cycle M} (hc : c ∈ N.simpleCycles) : N.ratio c ≤ N.critical :=
  le_csSup N.ratios_finite.bddAbove (Set.mem_insert_of_mem _ ⟨c, hc, rfl⟩)

/-- For a nonempty matching the maximum comes from an actual reduced
simple cycle. One of the two single-throat orientations has nonnegative ratio. -/
theorem critical_attained [Nonempty M] : ∃ c ∈ N.simpleCycles, N.ratio c = N.critical := by
  let i : M := Classical.ofNonempty
  have single (j : M) : (j, []) ∈ N.simpleCycles :=
    ⟨by simp [Simple], N.disjoint j, trivial⟩
  have exists_nonneg : ∃ c ∈ N.simpleCycles, 0 ≤ N.ratio c := by
    obtain ⟨j, hj⟩ : ∃ j, N.shift j ≤ 0 := by
      by_cases h : N.shift i ≤ 0
      · exact ⟨i, h⟩
      · exact ⟨N.mate i, by rw [N.reverse_shift]; linarith⟩
    refine ⟨(j, []), single j, div_nonneg ?_ (N.perimeter_pos _ (single j).2).le⟩
    simpa [jump, integral, Walk.cost] using hj
  have hm := (Set.insert_nonempty 0 (N.ratio '' N.simpleCycles)).csSup_mem N.ratios_finite
  change N.critical ∈ insert 0 (N.ratio '' N.simpleCycles) at hm
  rcases hm with hz | hm
  · obtain ⟨c, hc, h⟩ := exists_nonneg
    exact ⟨c, hc, le_antisymm (N.ratio_le hc) (hz ▸ h)⟩
  · exact hm

theorem critical_lt_one (h : ∀ c ∈ N.simpleCycles, 0 < N.weight c) : N.critical < 1 := by
  apply (N.ratios_finite.csSup_lt_iff (Set.insert_nonempty ..)).2
  rintro _ (rfl | ⟨c, hc, rfl⟩)
  · norm_num
  · apply (div_lt_iff₀ (N.perimeter_pos c hc.2)).2
    have hw := h c hc
    unfold weight at hw
    linarith

private theorem scaled_nonnegative : Walk.SimpleNonnegative N.reduced (N.arc N.critical) := by
  intro j p hs hv
  let c : Cycle M := (j, p)
  have hc : c ∈ N.simpleCycles := ⟨hs, hv⟩
  have h := (div_le_iff₀ (N.perimeter_pos c hv)).mp (N.ratio_le hc)
  change 0 ≤ integral (N.arc N.critical) c
  rw [N.scaled_integral]
  linarith

/-- Close the reduced shortest-path labels under a final zero-cost inverse.
The minimum enforces both throat equalities. Its ambient Lipschitz estimate
uses the triangle inequality on the last exterior leg of a shortest path. -/
theorem critical_potential : ∃ ψ, N.Potential N.critical ψ := by
  let k := N.critical
  let p := Walk.label N.reduced (N.arc k)
  let ψ i := min (p i) (p (N.mate i) + N.shift (N.mate i))
  have hk : 0 ≤ k := N.critical_nonneg
  have hp (i : M) : p i ≤ 0 := (Walk.shortest ..).2 (Walk.zero_mem ..)
  have last (a j : M) : ψ j ≤ p a + N.arc k a j := by
    by_cases h : N.mate a = j
    · subst j
      simp [ψ, arc, exterior, N.reciprocal a]
    · exact (min_le_left ..).trans (Walk.relax _ _ N.scaled_nonnegative h)
  have ambient (i j : M) : ψ j ≤ p i + k * dist (N.site i) (N.site j) := by
    obtain ⟨q, ⟨hn, hv⟩, he⟩ := (Walk.shortest N.reduced (N.arc k) i).1
    change Walk.cost _ _ q = p i at he
    cases q with
    | nil =>
      have hz : p i = 0 := he.symm
      rw [hz, zero_add]
      exact ((min_le_left ..).trans (hp j)).trans (mul_nonneg hk dist_nonneg)
    | cons a q =>
      have hq : p a ≤ Walk.cost (N.arc k) a q := (Walk.shortest ..).2
        ⟨q, ⟨(List.nodup_cons.mp hn).2, hv.2⟩, rfl⟩
      have ht := mul_le_mul_of_nonneg_left (dist_triangle (N.site (N.mate a)) (N.site i) (N.site j)) hk
      have hj := last a j
      change Walk.cost (N.arc k) a q + N.arc k a i = p i at he
      unfold arc exterior at he hj hq
      linarith
  have lip (i j : M) : ψ j - ψ i ≤ k * dist (N.site i) (N.site j) := by
    have h₁ := ambient i j
    have h₂ := last (N.mate i) j
    simp only [arc, exterior, N.reciprocal i] at h₂
    unfold ψ
    rcases le_total (p i) (p (N.mate i) + N.shift (N.mate i)) with h | h
    · rw [min_eq_left h]
      linarith
    · rw [min_eq_right h]
      linarith
  refine ⟨ψ, ?_, ?_⟩
  · intro i
    dsimp [ψ]
    rw [N.reciprocal i, N.reverse_shift, sub_eq_iff_eq_add, add_comm (N.shift i), ← min_add_add_right]
    simp [min_comm]
  · intro i j
    have hr := lip j i
    rw [dist_comm] at hr
    change |ψ j - ψ i| ≤ k * _
    exact abs_le.mpr ⟨by linarith, lip i j⟩

theorem completeness (h : ∀ c ∈ N.simpleCycles, 0 < N.weight c) :
    N.critical < 1 ∧ ∃ ψ, N.Potential N.critical ψ := ⟨N.critical_lt_one h, N.critical_potential⟩

omit [Fintype M] in
theorem critical_minimal {k : ℝ} {ψ : M → ℝ} (hk : 0 ≤ k) (h : N.Potential k ψ) :
    N.critical ≤ k := by
  apply csSup_le (Set.insert_nonempty ..)
  rintro _ (rfl | ⟨c, hc, rfl⟩)
  · exact hk
  · apply (div_le_iff₀ (N.perimeter_pos c hc.2)).2
    linarith [N.potential_cycle_bound h c]

theorem foliation_iff : (∀ c ∈ N.simpleCycles, 0 < N.weight c) ↔
    ∃ k : ℝ, 0 ≤ k ∧ k < 1 ∧ ∃ ψ, N.Potential k ψ := by
  constructor
  · intro h
    exact ⟨_, N.critical_nonneg, N.completeness h⟩
  · rintro ⟨_, _, hk, ψ, hp⟩ c hc
    exact N.soundness hk hp c hc.2

theorem all_cycles_iff_simple :
    (∀ c, N.Reduced c → 0 < N.weight c) ↔ ∀ c ∈ N.simpleCycles, 0 < N.weight c := by
  refine ⟨fun h c hc => h c hc.2, ?_⟩
  intro h
  obtain ⟨hk, ψ, hp⟩ := N.completeness h
  exact N.soundness hk hp

theorem critical_lt_one_iff : N.critical < 1 ↔ ∀ c, N.Reduced c → 0 < N.weight c :=
  ⟨fun hk => let ⟨_, hp⟩ := N.critical_potential; N.soundness hk hp,
    fun h => N.critical_lt_one fun c hc => h c hc.2⟩

theorem positive_cycles_global (h : ∀ c ∈ N.simpleCycles, 0 < N.weight c) :
    ∃ Ψ : X → ℝ, LipschitzWith ⟨N.critical, N.critical_nonneg⟩ Ψ ∧
      (∀ t i, t + N.shift i - Ψ (N.site (N.mate i)) = t - Ψ (N.site i)) ∧
      (∀ a, ∀ x y : X, x ≠ y → |(a + Ψ x) - (a + Ψ y)| < dist x y) := by
  obtain ⟨hk, ψ, hp⟩ := N.completeness h
  obtain ⟨Ψ, hΨ, _, gates, leaves⟩ := N.global_foliation
    (k := ⟨N.critical, N.critical_nonneg⟩) hk hp
  exact ⟨Ψ, hΨ, gates, leaves⟩

/-- The critical ratio is below one iff some time function `t - Ψ x` with
Lipschitz constant below one is preserved by every throat. -/
theorem critical_lt_one_iff_foliation : N.critical < 1 ↔
    ∃ (k : ℝ≥0) (Ψ : X → ℝ), k < 1 ∧ LipschitzWith k Ψ ∧
      ∀ t i, t + N.shift i - Ψ (N.site (N.mate i)) = t - Ψ (N.site i) := by
  constructor
  · intro hk
    obtain ⟨Ψ, hΨ, gates, _⟩ := N.positive_cycles_global
      (fun c hc => (N.critical_lt_one_iff.1 hk) c hc.2)
    exact ⟨⟨N.critical, N.critical_nonneg⟩, Ψ, NNReal.coe_lt_coe.1 (by rw [NNReal.coe_one]; exact hk), hΨ, gates⟩
  · rintro ⟨k, Ψ, hk, hΨ, gates⟩
    have hp : N.Potential k (fun i => Ψ (N.site i)) := by
      refine ⟨fun i => by linarith [gates 0 i], fun i j => ?_⟩
      have h := hΨ.dist_le_mul (N.site j) (N.site i)
      rw [Real.dist_eq, dist_comm] at h
      exact h
    exact N.critical_lt_one fun c hc => N.soundness (NNReal.coe_lt_coe.2 hk) hp c hc.2

end Nexus.StationaryNetwork
end
