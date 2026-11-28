module
public import Nexus.Completeness
public import Mathlib.Data.Fintype.Sum

/-!
# Tolerance boxes and added links

Two statements about a stationary reciprocal matching.

`robust_iff`: with zero base shift, every antisymmetric deviation inside a
symmetric box `|δ i| ≤ ε i` keeps all reduced cycle sums positive iff every
reduced cycle that uses each trunk at most once has perimeter greater than the
sum of its tolerances. The forward direction puts the worst deviation on such a
cycle. The converse cuts a cycle at a trunk it uses in both directions into two
shorter cycles whose sums add to at most the original (triangle inequality, and
the two deviations cancel).

`addLink_admissible_iff`: a new reciprocal pair at two fresh points with shift
`z` keeps all cycle sums positive iff some Lipschitz-(<1) time function preserved
by the existing throats already differs by exactly `z` between the two points.
-/

@[expose] public section
namespace Nexus
namespace Walk
variable {V : Type*}

theorem cost_add (a e : V → V → ℝ) (j : V) (p : List V) :
    cost (fun i k => a i k + e i k) j p = cost a j p + cost e j p := by
  induction p generalizing j with
  | nil => simp [cost]
  | cons i p ih => simp only [cost, ih]; ring

theorem cost_source (δ : V → ℝ) (j : V) (p : List V) :
    cost (fun i _ => δ i) j p = (p.map δ).sum := by
  induction p generalizing j with
  | nil => simp [cost]
  | cons i p ih => simp only [cost, ih, List.map_cons, List.sum_cons]; ring

/-- Moving the base of a closed walk to another of its vertices. -/
theorem cost_rotate (f : V → V → ℝ) (b x : V) (P Q : List V) :
    cost f b ((P ++ x :: Q) ++ [b]) = cost f x ((Q ++ b :: P) ++ [x]) := by
  have h1 : (P ++ x :: Q) ++ [b] = P ++ x :: (Q ++ [b]) := by simp
  have h2 : (Q ++ b :: P) ++ [x] = Q ++ b :: (P ++ [x]) := by simp
  rw [h1, h2, cost_cut f b x P (Q ++ [b]), cost_cut f x b Q (P ++ [x])]
  exact add_comm _ _

theorem valid_rotate (r : V → V → Prop) (b x : V) (P Q : List V) :
    valid r b ((P ++ x :: Q) ++ [b]) ↔ valid r x ((Q ++ b :: P) ++ [x]) := by
  have h1 : (P ++ x :: Q) ++ [b] = P ++ x :: (Q ++ [b]) := by simp
  have h2 : (Q ++ b :: P) ++ [x] = Q ++ b :: (P ++ [x]) := by simp
  rw [h1, h2, valid_cut r b x P (Q ++ [b]), valid_cut r x b Q (P ++ [x])]
  exact and_comm

/-- All steps of the closed walk based at `b` except the closing one. -/
def Inner (r : V → V → Prop) (b : V) : List V → Prop
  | [] => True
  | h :: p => valid r h (p ++ [b])

theorem inner_of_valid (r : V → V → Prop) (z c : V) (P : List V)
    (h : valid r z (P ++ [c])) : Inner r c P := by
  cases P with
  | nil => trivial
  | cons a P => exact h.2

theorem exists_concat (l : List V) : l = [] ∨ ∃ l' a, l = l' ++ [a] := by
  induction l using List.reverseRecOn with
  | nil => exact .inl rfl
  | append_singleton l a _ => exact .inr ⟨l, a, rfl⟩

/-- Rebase a closed walk at `y` so that a second vertex `y₂` is displayed. -/
theorem exists_based (f : V → V → ℝ) (r : V → V → Prop) {b : V} {p : List V} {y y₂ : V}
    (hy : y ∈ b :: p) (hy₂ : y₂ ∈ b :: p) (hne : y₂ ≠ y) (hnd : (b :: p).Nodup) :
    ∃ A B, (A ++ y₂ :: B).length = p.length ∧ (y :: (A ++ y₂ :: B)).Nodup ∧
      cost f b (p ++ [b]) = cost f y ((A ++ y₂ :: B) ++ [y]) ∧
      (valid r b (p ++ [b]) ↔ valid r y ((A ++ y₂ :: B) ++ [y])) := by
  rcases List.mem_cons.1 hy with hyb | hyp
  · subst hyb
    rcases List.mem_cons.1 hy₂ with h | h
    · exact absurd h hne
    · obtain ⟨A, B, rfl⟩ := List.append_of_mem h
      exact ⟨A, B, rfl, hnd, rfl, Iff.rfl⟩
  · obtain ⟨P, Q, rfl⟩ := List.append_of_mem hyp
    have hmem : y₂ ∈ Q ++ b :: P := by
      simp only [List.mem_cons, List.mem_append] at hy₂ ⊢
      tauto
    obtain ⟨A, B, hAB⟩ := List.append_of_mem hmem
    refine ⟨A, B, ?_, ?_, ?_, ?_⟩
    · rw [← hAB]
      simp only [List.length_append, List.length_cons]
      omega
    · rw [← hAB]
      exact (List.perm_append_comm (l₁ := y :: Q) (l₂ := b :: P)).nodup_iff.2 hnd
    · rw [← hAB]
      exact cost_rotate f b y P Q
    · rw [← hAB]
      exact valid_rotate r b y P Q

end Walk

namespace StationaryNetwork
open scoped NNReal
variable {M X : Type*} [MetricSpace X] (N : StationaryNetwork M X)

/-- The same sites and matching with a different antisymmetric shift. -/
def withShift (δ : M → ℝ) (hδ : ∀ i, δ (N.mate i) = -δ i) : StationaryNetwork M X :=
  { N with shift := δ, reverse_shift := hδ }

/-- The entry mouths of a cycle. -/
def entries (c : Cycle M) : List M := c.1 :: c.2

/-- No mouth is entered twice and no trunk is traversed in both directions. -/
def TrunkSimple (c : Cycle M) : Prop := (entries c ++ (entries c).map N.mate).Nodup

/-- One throat crossing followed by the exterior leg to the next entry. -/
def leg (δ : M → ℝ) (i j : M) : ℝ := δ i + N.exterior i j

theorem withShift_weight (δ : M → ℝ) (hδ : ∀ i, δ (N.mate i) = -δ i) (c : Cycle M) :
    (N.withShift δ hδ).weight c = Walk.cost (N.leg δ) c.1 (c.2 ++ [c.1]) :=
  (Walk.cost_add (fun i _ => δ i) N.exterior c.1 (c.2 ++ [c.1])).symm

theorem weight_entries (δ : M → ℝ) (hδ : ∀ i, δ (N.mate i) = -δ i) (c : Cycle M) :
    (N.withShift δ hδ).weight c = ((entries c).map δ).sum + N.perimeter c := by
  change Walk.cost (fun i _ => δ i) c.1 (c.2 ++ [c.1]) + N.perimeter c = _
  rw [Walk.cost_source]
  simp only [entries, List.map_append, List.sum_append, List.map_cons, List.map_nil,
    List.sum_cons, List.sum_nil]
  ring

theorem cost_leg_le (δ : M → ℝ) (z c : M) (P : List M) :
    Walk.cost (N.leg δ) c P ≤ Walk.cost (N.leg δ) z P + dist (N.site z) (N.site c) := by
  cases P with
  | nil => simp [Walk.cost]
  | cons a P =>
    simp only [Walk.cost, leg, exterior]
    linarith [dist_triangle (N.site (N.mate a)) (N.site z) (N.site c)]

theorem sum_neg_le {ε δ : M → ℝ} (h : ∀ i, |δ i| ≤ ε i) (l : List M) :
    -(l.map ε).sum ≤ (l.map δ).sum := by
  induction l with
  | nil => simp
  | cons a l ih =>
    simp only [List.map_cons, List.sum_cons]
    linarith [neg_abs_le (δ a), h a]

theorem sum_eq_neg {ε δ : M → ℝ} (l : List M) (h : ∀ i ∈ l, δ i = -ε i) :
    (l.map δ).sum = -(l.map ε).sum := by
  induction l with
  | nil => simp
  | cons a l ih =>
    simp only [List.map_cons, List.sum_cons]
    rw [ih fun i hi => h i (List.mem_cons_of_mem _ hi), h a List.mem_cons_self]
    ring

/-- Cut a reduced closed walk based at `y` at the entry `mate y` into the two
closed walks between them. -/
theorem cut_bound (δ : M → ℝ) (hδ : ∀ i, δ (N.mate i) = -δ i) (y : M) (A B : List M)
    (hv : Walk.valid N.reduced y ((A ++ N.mate y :: B) ++ [y])) :
    ∃ (a : M) (A' : List M) (c : M) (B' : List M), A = A' ++ [a] ∧ B = B' ++ [c] ∧
      Walk.Inner N.reduced a A' ∧ Walk.Inner N.reduced c B' ∧
      Walk.cost (N.leg δ) a (A' ++ [a]) + Walk.cost (N.leg δ) c (B' ++ [c]) ≤
        Walk.cost (N.leg δ) y ((A ++ N.mate y :: B) ++ [y]) := by
  have h1 : (A ++ N.mate y :: B) ++ [y] = A ++ N.mate y :: (B ++ [y]) := by simp
  rw [h1] at hv ⊢
  rw [Walk.valid_cut N.reduced y (N.mate y) A (B ++ [y])] at hv
  obtain ⟨hvA, hvB⟩ := hv
  rcases Walk.exists_concat A with rfl | ⟨A', a, rfl⟩
  · exact absurd (N.reciprocal y) hvA.1
  rcases Walk.exists_concat B with rfl | ⟨B', c, rfl⟩
  · exact absurd rfl hvB.1
  have eA : A' ++ [a] ++ [N.mate y] = A' ++ a :: [N.mate y] := by simp
  have eB : B' ++ [c] ++ [y] = B' ++ c :: [y] := by simp
  refine ⟨a, A', c, B', rfl, rfl, ?_, ?_, ?_⟩
  · rw [eA, Walk.valid_cut N.reduced y a A' [N.mate y]] at hvA
    exact Walk.inner_of_valid _ y a A' hvA.1
  · rw [eB, Walk.valid_cut N.reduced (N.mate y) c B' [y]] at hvB
    exact Walk.inner_of_valid _ (N.mate y) c B' hvB.1
  · rw [Walk.cost_cut (N.leg δ) y (N.mate y) (A' ++ [a]) (B' ++ [c] ++ [y]), eA, eB,
      Walk.cost_cut (N.leg δ) y a A' [N.mate y],
      Walk.cost_cut (N.leg δ) (N.mate y) c B' [y]]
    have t₁ := N.cost_leg_le δ y a (A' ++ [a])
    have t₂ := N.cost_leg_le δ (N.mate y) c (B' ++ [c])
    simp only [Walk.cost, leg, exterior, N.reciprocal y, hδ y, zero_add] at t₁ t₂ ⊢
    linarith

/-- If cycles that use each trunk at most once have positive sum, so does every
closed walk with distinct entries whose steps, except possibly the closing one,
are reduced. -/
theorem inner_positive (δ : M → ℝ) (hδ : ∀ i, δ (N.mate i) = -δ i)
    (HT : ∀ c, N.Reduced c → N.TrunkSimple c →
      0 < Walk.cost (N.leg δ) c.1 (c.2 ++ [c.1])) :
    ∀ (n : ℕ) (b : M) (p : List M), p.length = n → (b :: p).Nodup →
      Walk.Inner N.reduced b p → 0 < Walk.cost (N.leg δ) b (p ++ [b]) := by
  intro n
  induction n using Nat.strong_induction_on with
  | _ n ih =>
  intro b p hlen hnd hin
  by_cases hred : Walk.valid N.reduced b (p ++ [b])
  · by_cases hts : N.TrunkSimple (b, p)
    · exact HT (b, p) hred hts
    · obtain ⟨y, hy, hy'⟩ : ∃ y ∈ b :: p, N.mate y ∈ b :: p := by
        by_contra hne
        apply hts
        exact List.Nodup.append hnd (hnd.map N.reciprocal.injective) (fun a ha ha' => by
          obtain ⟨y, hy, rfl⟩ := List.mem_map.1 ha'
          exact hne ⟨y, hy, ha⟩)
      obtain ⟨A, B, hl, hnd', hcost, hval⟩ :=
        Walk.exists_based (N.leg δ) N.reduced hy hy' (N.disjoint y) hnd
      obtain ⟨a, A', c, B', rfl, rfl, hiA, hiB, hle⟩ := N.cut_bound δ hδ y A B (hval.1 hred)
      have hlen' : A'.length + B'.length + 3 = n := by
        rw [← hlen, ← hl]
        simp only [List.length_append, List.length_cons, List.length_nil]
        omega
      have pa := ih A'.length (by omega) a A' rfl
        ((List.perm_append_singleton a A').nodup_iff.1 hnd'.of_cons.of_append_left) hiA
      have pb := ih B'.length (by omega) c B' rfl
        ((List.perm_append_singleton c B').nodup_iff.1 hnd'.of_cons.of_append_right.of_cons) hiB
      rw [hcost]
      linarith
  · cases p with
    | nil => exact absurd ⟨N.disjoint b, trivial⟩ hred
    | cons h p' =>
      have hmb : N.mate h = b := by
        by_contra hc
        exact hred ⟨hc, hin⟩
      subst hmb
      rcases Walk.exists_concat p' with rfl | ⟨p'', c, rfl⟩
      · exact absurd (N.reciprocal h) hin.1
      · have e : p'' ++ [c] ++ [N.mate h] = p'' ++ c :: [N.mate h] := by simp
        change Walk.valid N.reduced h (p'' ++ [c] ++ [N.mate h]) at hin
        rw [e, Walk.valid_cut N.reduced h c p'' [N.mate h]] at hin
        have hpos := ih p''.length (by rw [← hlen]; simp) c p'' rfl
          ((List.perm_append_singleton c p'').nodup_iff.1 hnd.of_cons.of_cons)
          (Walk.inner_of_valid _ h c p'' hin.1)
        change 0 < Walk.cost (N.leg δ) h (p'' ++ [c] ++ [N.mate h]) + N.leg δ h (N.mate h)
        rw [e, Walk.cost_cut (N.leg δ) h c p'' [N.mate h]]
        have t := N.cost_leg_le δ h c (p'' ++ [c])
        simp only [Walk.cost, leg, exterior, N.reciprocal h, hδ h, zero_add, dist_self] at t ⊢
        linarith

/-- **Tolerance boxes.** Every deviation in the box keeps every reduced cycle
sum positive iff each reduced cycle using every trunk at most once has
perimeter greater than the sum of the tolerances of its entries. -/
theorem robust_iff [Fintype M] (ε : M → ℝ) (hε : ∀ i, 0 ≤ ε i)
    (hsym : ∀ i, ε (N.mate i) = ε i) :
    (∀ (δ : M → ℝ) (hδ : ∀ i, δ (N.mate i) = -δ i), (∀ i, |δ i| ≤ ε i) →
      ∀ c, (N.withShift δ hδ).Reduced c → 0 < (N.withShift δ hδ).weight c) ↔
    ∀ c, N.Reduced c → N.TrunkSimple c → ((entries c).map ε).sum < N.perimeter c := by
  constructor
  · intro h c hc hts
    classical
    have hdisj : ∀ i ∈ entries c, N.mate i ∉ entries c := fun i hi hmi =>
      List.disjoint_of_nodup_append hts hmi (List.mem_map.2 ⟨i, hi, rfl⟩)
    let δ : M → ℝ := fun i =>
      if i ∈ entries c then -ε i else if N.mate i ∈ entries c then ε i else 0
    have hδ : ∀ i, δ (N.mate i) = -δ i := by
      intro i
      by_cases hi : i ∈ entries c
      · simp [δ, hi, hdisj i hi, N.reciprocal i, hsym]
      · by_cases hmi : N.mate i ∈ entries c
        · simp [δ, hi, hmi, hsym]
        · simp [δ, hi, hmi, N.reciprocal i]
    have hb : ∀ i, |δ i| ≤ ε i := by
      intro i
      by_cases hi : i ∈ entries c
      · simp [δ, hi, abs_of_nonneg (hε i)]
      · by_cases hmi : N.mate i ∈ entries c
        · simp [δ, hi, hmi, abs_of_nonneg (hε i)]
        · simp [δ, hi, hmi, hε i]
    have hw := h δ hδ hb c hc
    rw [N.weight_entries] at hw
    have hs : ((entries c).map δ).sum = -((entries c).map ε).sum :=
      sum_eq_neg _ fun i hi => by simp [δ, hi]
    linarith
  · intro H δ hδ hb
    have HT : ∀ c, N.Reduced c → N.TrunkSimple c →
        0 < Walk.cost (N.leg δ) c.1 (c.2 ++ [c.1]) := by
      intro c hc hts
      rw [← N.withShift_weight δ hδ, N.weight_entries]
      linarith [H c hc hts, sum_neg_le hb (entries c)]
    apply ((N.withShift δ hδ).all_cycles_iff_simple).2
    rintro ⟨b, p⟩ ⟨hs, hr⟩
    rw [N.withShift_weight]
    exact N.inner_positive δ hδ HT p.length b p rfl
      ((List.perm_append_singleton b p).nodup_iff.1 hs) (Walk.inner_of_valid _ b b p hr)

/-- The two ends of a new link. -/
def linkSite (u v : X) : Bool → X
  | false => u
  | true => v

def linkShift (z : ℝ) : Bool → ℝ
  | false => z
  | true => -z

/-- Add one reciprocal pair at fresh distinct points `u`, `v`. Entering at `u`
advances the clock by `z`. -/
def addLink (u v : X) (z : ℝ) (hu : ∀ i, N.site i ≠ u) (hv : ∀ i, N.site i ≠ v)
    (huv : u ≠ v) : StationaryNetwork (M ⊕ Bool) X where
  site := Sum.elim N.site (linkSite u v)
  distinct := by
    rintro (i | b) (j | b') h
    · exact congrArg Sum.inl (N.distinct h)
    · cases b'
      · exact absurd h (hu i)
      · exact absurd h (hv i)
    · cases b
      · exact absurd h.symm (hu j)
      · exact absurd h.symm (hv j)
    · cases b <;> cases b'
      · rfl
      · exact absurd h huv
      · exact absurd h.symm huv
      · rfl
  mate := Sum.map N.mate not
  reciprocal := by
    rintro (i | b)
    · exact congrArg Sum.inl (N.reciprocal i)
    · exact congrArg Sum.inr (Bool.not_not b)
  disjoint := by
    rintro (i | b) h
    · exact N.disjoint i (Sum.inl.inj h)
    · cases b <;> exact absurd (Sum.inr.inj h) (by decide)
  shift := Sum.elim N.shift (linkShift z)
  reverse_shift := by
    rintro (i | b)
    · exact N.reverse_shift i
    · cases b
      · rfl
      · exact (neg_neg z).symm

/-- **A link is a pinned present.** The network with the new link has all
simple reduced cycle sums positive iff some Lipschitz-(<1) time function
preserved by every existing throat puts `v` exactly `z` later than `u`. -/
theorem addLink_admissible_iff [Fintype M] (u v : X) (z : ℝ) (hu : ∀ i, N.site i ≠ u)
    (hv : ∀ i, N.site i ≠ v) (huv : u ≠ v) :
    (∀ c ∈ (N.addLink u v z hu hv huv).simpleCycles, 0 < (N.addLink u v z hu hv huv).weight c) ↔
    ∃ (k : ℝ≥0) (Ψ : X → ℝ), k < 1 ∧ LipschitzWith k Ψ ∧
      (∀ i, Ψ (N.site (N.mate i)) - Ψ (N.site i) = N.shift i) ∧ Ψ v - Ψ u = z := by
  constructor
  · intro h
    obtain ⟨k, Ψ, hk, hΨ, g⟩ := (N.addLink u v z hu hv huv).critical_lt_one_iff_foliation.1
      ((N.addLink u v z hu hv huv).critical_lt_one h)
    refine ⟨k, Ψ, hk, hΨ, fun i => ?_, ?_⟩
    · have hi := g 0 (Sum.inl i)
      change 0 + N.shift i - Ψ (N.site (N.mate i)) = 0 - Ψ (N.site i) at hi
      linarith
    · have hi := g 0 (Sum.inr false)
      change 0 + z - Ψ v = 0 - Ψ u at hi
      linarith
  · rintro ⟨k, Ψ, hk, hΨ, hg, hz⟩
    have hlt : (N.addLink u v z hu hv huv).critical < 1 := by
      refine (N.addLink u v z hu hv huv).critical_lt_one_iff_foliation.2 ⟨k, Ψ, hk, hΨ, ?_⟩
      rintro t (i | b)
      · change t + N.shift i - Ψ (N.site (N.mate i)) = t - Ψ (N.site i)
        linarith [hg i]
      · cases b
        · change t + z - Ψ v = t - Ψ u
          linarith
        · change t + -z - Ψ u = t - Ψ v
          linarith
    exact fun c hc => ((N.addLink u v z hu hv huv).critical_lt_one_iff.1 hlt) c hc.2

/-- Every time function preserved by the throats of a network containing the
link differs by exactly `z` across it. -/
theorem link_pins (u v : X) (z : ℝ) (hu : ∀ i, N.site i ≠ u) (hv : ∀ i, N.site i ≠ v)
    (huv : u ≠ v) (Ψ : X → ℝ)
    (h : ∀ t i, t + (N.addLink u v z hu hv huv).shift i -
        Ψ ((N.addLink u v z hu hv huv).site ((N.addLink u v z hu hv huv).mate i)) =
      t - Ψ ((N.addLink u v z hu hv huv).site i)) :
    Ψ v - Ψ u = z := by
  have hi := h 0 (Sum.inr false)
  change 0 + z - Ψ v = 0 - Ψ u at hi
  linarith

end StationaryNetwork
end Nexus
end
