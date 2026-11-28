/-
  Chronology.lean — Machine-checked core theorems for relativistic wormhole networks.
  Zero external dependencies (Lean 4 core `Init` only).

  Proves (in Lean 4 core `Init` only, over `Int` and polymorphic `Time`):
  1. Universal Simple-Cycle Reduction (CHRONOLOGY.md Theorem 2):
     In any spacetime with transitive chronological precedence respected along mouth
     worldlines, every closed timelike walk through wormhole throats reduces
     constructively to a simple cycle visiting pairwise-distinct entry mouths
     (hence of length at most |M|), without assuming staticity or additive weights.
  2. Monotone Interval Pruning (`monotone_interval_no_ctc`):
     For any monotone operator `F : Int → Int`, `τ_b < F(τ_a)` certifies `τ < F(τ)`
     across all `τ ∈ [τ_a, τ_b]` (the discrete order step used in branch-and-bound;
     continuous real-valued Lemma 1 & Theorem 1B live in the Mathlib formalization).
  3. Integer-Scaled McShane-Whitney Extension & Telescoping Sum Bound:
     Any (num/den)-Lipschitz integer potential on a finite mouth list extends to an
     integer-valued metric `dist : Space → Space → Int` preserving the Lipschitz bound
     and interpolating every mouth, and any list of `CycleLeg` records whose potential
     differences telescope to zero satisfies `0 < den * cycleWeight` when `num < den`
     and `0 < cyclePerimeter`.
  4. Arithmetic Counterexample Instances:
     - Integer-scaled milli-year arithmetic checks for two outward-tree counterexample
       fixtures against Getchell's sufficiency claims (using precomputed integer lags).
     - Exact rational instance at β = 4/5 (γ = 5/3, L' = 15) where naive equal-t snapshot
       tests report `|Δt| > d_snap` while the 1+1D null ray arrives at `τ' = L' > 0`.
-/

namespace Nexus.Chronology

/-! ## 1. Universal Simple-Cycle Reduction for Arbitrary Moving Worldlines -/

section WorldlineReduction

variable {Event Throat Mouth Time : Type}

/-- Abstract causal axioms required for simple-cycle reduction on moving mouths:
    transitivity of `chrono` (`p ≪ q`), strict worldline monotonicity along each mouth,
    and totality/transitivity of proper time `<` on `Time`. -/
structure RelativisticNetwork
    (chrono : Event → Event → Prop)
    (worldline : Mouth → Time → Event)
    (src dst : Throat → Mouth)
    (phi : Throat → Time → Time)
    (lt : Time → Time → Prop) : Prop where
  chrono_trans : ∀ {a b c}, chrono a b → chrono b c → chrono a c
  worldline_mono : ∀ m {t₁ t₂}, lt t₁ t₂ → chrono (worldline m t₁) (worldline m t₂)
  lt_trichotomy : ∀ t₁ t₂, lt t₁ t₂ ∨ t₁ = t₂ ∨ lt t₂ t₁

/-- One throat traversal entered at proper time `tau` on `src throat`. -/
structure Hop (Throat Time : Type) where
  throat : Throat
  tau : Time

def entryEvent (worldline : Mouth → Time → Event) (src : Throat → Mouth)
    (h : Hop Throat Time) : Event :=
  worldline (src h.throat) h.tau

def exitEvent (worldline : Mouth → Time → Event) (dst : Throat → Mouth)
    (phi : Throat → Time → Time) (h : Hop Throat Time) : Event :=
  worldline (dst h.throat) (phi h.throat h.tau)

/-- `ValidChain ... hops target` asserts that each hop in `hops` chronologically reaches
    the next hop's entry event, and the final hop reaches `target`'s entry event. -/
def ValidChain
    (chrono : Event → Event → Prop)
    (worldline : Mouth → Time → Event)
    (src dst : Throat → Mouth)
    (phi : Throat → Time → Time) :
    List (Hop Throat Time) → Hop Throat Time → Prop
  | [], _ => False
  | [h], target =>
      chrono (exitEvent worldline dst phi h) (entryEvent worldline src target)
  | h₁ :: h₂ :: rest, target =>
      chrono (exitEvent worldline dst phi h₁) (entryEvent worldline src h₂) ∧
      ValidChain chrono worldline src dst phi (h₂ :: rest) target

/-- A non-empty list of throat hops forms a closed timelike curve (CTC) when it
    chains back to its own initial hop. -/
def IsCTC
    (chrono : Event → Event → Prop)
    (worldline : Mouth → Time → Event)
    (src dst : Throat → Mouth)
    (phi : Throat → Time → Time)
    (hops : List (Hop Throat Time)) : Prop :=
  match hops with
  | [] => False
  | h :: _ => ValidChain chrono worldline src dst phi hops h

theorem validChain_retarget
    {chrono : Event → Event → Prop}
    {worldline : Mouth → Time → Event}
    {src dst : Throat → Mouth}
    {phi : Throat → Time → Time}
    (htrans : ∀ {a b c}, chrono a b → chrono b c → chrono a c)
    {hops : List (Hop Throat Time)} {t₁ t₂ : Hop Throat Time}
    (hc : ValidChain chrono worldline src dst phi hops t₁)
    (hstep : chrono (entryEvent worldline src t₁) (entryEvent worldline src t₂)) :
    ValidChain chrono worldline src dst phi hops t₂ := by
  induction hops with
  | nil => cases hc
  | cons h rest ih =>
    cases rest with
    | nil =>
      exact htrans hc hstep
    | cons h₂ tail =>
      exact ⟨hc.1, ih hc.2⟩

theorem validChain_append
    {chrono : Event → Event → Prop}
    {worldline : Mouth → Time → Event}
    {src dst : Throat → Mouth}
    {phi : Throat → Time → Time}
    {xs : List (Hop Throat Time)} {b : Hop Throat Time} {ys : List (Hop Throat Time)}
    {target : Hop Throat Time}
    (hne : xs ≠ [])
    (h₁ : ValidChain chrono worldline src dst phi xs b)
    (h₂ : ValidChain chrono worldline src dst phi (b :: ys) target) :
    ValidChain chrono worldline src dst phi (xs ++ b :: ys) target := by
  induction xs with
  | nil => contradiction
  | cons x rest ih =>
    cases rest with
    | nil =>
      exact ⟨h₁, h₂⟩
    | cons x₂ tail =>
      exact ⟨h₁.1, ih (by simp) h₁.2⟩

theorem validChain_split
    {chrono : Event → Event → Prop}
    {worldline : Mouth → Time → Event}
    {src dst : Throat → Mouth}
    {phi : Throat → Time → Time}
    {xs : List (Hop Throat Time)} {b : Hop Throat Time} {ys : List (Hop Throat Time)}
    {target : Hop Throat Time}
    (hne : xs ≠ [])
    (h : ValidChain chrono worldline src dst phi (xs ++ b :: ys) target) :
    ValidChain chrono worldline src dst phi xs b ∧
    ValidChain chrono worldline src dst phi (b :: ys) target := by
  induction xs with
  | nil => contradiction
  | cons x rest ih =>
    cases rest with
    | nil =>
      exact ⟨h.1, h.2⟩
    | cons x₂ tail =>
      have ⟨left, right⟩ := ih (by simp) h.2
      exact ⟨⟨h.1, left⟩, right⟩

/-- Cyclic rotation preserves `IsCTC`. -/
theorem isCTC_rotate
    {chrono : Event → Event → Prop}
    {worldline : Mouth → Time → Event}
    {src dst : Throat → Mouth}
    {phi : Throat → Time → Time}
    {a : Hop Throat Time} {xs : List (Hop Throat Time)}
    {b : Hop Throat Time} {ys : List (Hop Throat Time)}
    (hctc : IsCTC chrono worldline src dst phi ((a :: xs) ++ (b :: ys))) :
    IsCTC chrono worldline src dst phi ((b :: ys) ++ (a :: xs)) := by
  have hsplit := validChain_split (xs := a :: xs) (b := b) (ys := ys) (target := a) (by simp) hctc
  exact validChain_append (xs := b :: ys) (b := a) (ys := xs) (target := b) (by simp) hsplit.2 hsplit.1

theorem validChain_congr_target
    {chrono : Event → Event → Prop}
    {worldline : Mouth → Time → Event}
    {src dst : Throat → Mouth}
    {phi : Throat → Time → Time}
    {hops : List (Hop Throat Time)} {t₁ t₂ : Hop Throat Time}
    (hc : ValidChain chrono worldline src dst phi hops t₁)
    (hev : entryEvent worldline src t₁ = entryEvent worldline src t₂) :
    ValidChain chrono worldline src dst phi hops t₂ := by
  induction hops with
  | nil => cases hc
  | cons h rest ih =>
    cases rest with
    | nil =>
      unfold ValidChain at hc ⊢
      rw [← hev]
      exact hc
    | cons h₂ tail =>
      exact ⟨hc.1, ih hc.2⟩

/-- Core shortcutting lemma: if a CTC begins at hop `a` and later visits hop `b`
    on the same entry mouth (`src a.throat = src b.throat`), then either the prefix
    `a :: xs` or the suffix `b :: ys` is ALREADY a strictly shorter CTC. -/
theorem shortcut_same_mouth
    {chrono : Event → Event → Prop}
    {worldline : Mouth → Time → Event}
    {src dst : Throat → Mouth}
    {phi : Throat → Time → Time}
    {lt : Time → Time → Prop}
    (net : RelativisticNetwork chrono worldline src dst phi lt)
    {a : Hop Throat Time} {xs : List (Hop Throat Time)}
    {b : Hop Throat Time} {ys : List (Hop Throat Time)}
    (hmouth : src a.throat = src b.throat)
    (hctc : IsCTC chrono worldline src dst phi ((a :: xs) ++ (b :: ys))) :
    IsCTC chrono worldline src dst phi (a :: xs) ∨
    IsCTC chrono worldline src dst phi (b :: ys) := by
  have ⟨hleft, hright⟩ :=
    validChain_split (xs := a :: xs) (b := b) (ys := ys) (target := a) (by simp) hctc
  rcases net.lt_trichotomy b.tau a.tau with hba | heq | hab
  · left
    have hmono : chrono (entryEvent worldline src b) (entryEvent worldline src a) := by
      unfold entryEvent
      rw [← hmouth]
      exact net.worldline_mono (src a.throat) hba
    exact validChain_retarget (@net.chrono_trans) hleft hmono
  · left
    have hev : entryEvent worldline src b = entryEvent worldline src a := by
      unfold entryEvent
      rw [hmouth, heq]
    exact validChain_congr_target hleft hev
  · right
    have hmono : chrono (entryEvent worldline src a) (entryEvent worldline src b) := by
      unfold entryEvent
      rw [hmouth]
      exact net.worldline_mono (src b.throat) hab
    exact validChain_retarget (@net.chrono_trans) hright hmono

/-- Pairwise-distinct list predicate (standalone in `Init`). -/
inductive PairwiseDistinct {α : Type} : List α → Prop
  | nil : PairwiseDistinct []
  | cons {x : α} {xs : List α} : (∀ y ∈ xs, x ≠ y) → PairwiseDistinct xs → PairwiseDistinct (x :: xs)

/-- Constructively splits a list containing a duplicate element into `pre ++ (a :: mid) ++ (b :: suf)`
    with matching projections `f a = f b`. -/
theorem exists_duplicate_split {α β : Type} [DecidableEq β] (f : α → β) :
    (xs : List α) →
    PairwiseDistinct (xs.map f) ∨
      ∃ pre a mid b suf, xs = pre ++ (a :: mid) ++ (b :: suf) ∧ f a = f b
  | [] => Or.inl PairwiseDistinct.nil
  | x :: rest =>
    match exists_duplicate_split f rest with
    | Or.inr ⟨pre, a, mid, b, suf, heq, hfeq⟩ =>
      Or.inr ⟨x :: pre, a, mid, b, suf, by simp [heq], hfeq⟩
    | Or.inl hdistinct =>
      if hmem : ∃ y ∈ rest, f x = f y then
        Or.inr <| by
          rcases hmem with ⟨y, hy, hfxy⟩
          rcases List.append_of_mem hy with ⟨mid, suf, hrest⟩
          exact ⟨[], x, mid, y, suf, by simp [hrest], hfxy⟩
      else
        Or.inl <| PairwiseDistinct.cons
          (by
            intro z hz hcontra
            rw [List.mem_map] at hz
            rcases hz with ⟨y, hy, rfl⟩
            exact hmem ⟨y, hy, hcontra⟩)
          hdistinct

/-- Theorem 2 (Universal Simple-Cycle Reduction):
    Every closed timelike walk in a moving-mouth relativistic network reduces to a
    simple closed timelike walk visiting pairwise-distinct entry mouths. -/
theorem ctc_reduces_to_simple_cycle
    [DecidableEq Mouth]
    {chrono : Event → Event → Prop}
    {worldline : Mouth → Time → Event}
    {src dst : Throat → Mouth}
    {phi : Throat → Time → Time}
    {lt : Time → Time → Prop}
    (net : RelativisticNetwork chrono worldline src dst phi lt)
    (hops : List (Hop Throat Time))
    (hctc : IsCTC chrono worldline src dst phi hops) :
    ∃ simple : List (Hop Throat Time),
      IsCTC chrono worldline src dst phi simple ∧
      PairwiseDistinct (simple.map (fun h => src h.throat)) ∧
      simple.length ≤ hops.length := by
  have aux : ∀ n : Nat, ∀ l : List (Hop Throat Time), l.length ≤ n →
      IsCTC chrono worldline src dst phi l →
      ∃ simple : List (Hop Throat Time),
        IsCTC chrono worldline src dst phi simple ∧
        PairwiseDistinct (simple.map (fun h => src h.throat)) ∧
        simple.length ≤ l.length := by
    intro n
    induction n with
    | zero =>
      intro l hlen hctc_l
      cases l with
      | nil => cases hctc_l
      | cons _ _ => simp at hlen
    | succ m ih =>
      intro l hlen hctc_l
      rcases exists_duplicate_split (fun h : Hop Throat Time => src h.throat) l with hdist | hdup
      · exact ⟨l, hctc_l, hdist, Nat.le_refl _⟩
      · rcases hdup with ⟨pre, a, mid, b, suf, rfl, hmouth⟩
        -- Rotate `pre` to the back so `a` is at the front
        have hrot : IsCTC chrono worldline src dst phi ((a :: mid) ++ (b :: (suf ++ pre))) := by
          cases pre with
          | nil =>
            simpa using hctc_l
          | cons p prest =>
            have h1 : (p :: prest) ++ (a :: mid) ++ (b :: suf) =
                (p :: prest) ++ (a :: (mid ++ (b :: suf))) := by simp [List.append_assoc]
            rw [h1] at hctc_l
            have h2 := isCTC_rotate hctc_l
            simpa [List.append_assoc] using h2
        rcases shortcut_same_mouth net hmouth hrot with hleft | hright
        · have hlen_left : (a :: mid).length ≤ m := by
            simp at hlen ⊢
            omega
          rcases ih (a :: mid) hlen_left hleft with ⟨s, hs1, hs2, hs3⟩
          refine ⟨s, hs1, hs2, ?_⟩
          simp at hs3 ⊢
          omega
        · have hlen_right : (b :: (suf ++ pre)).length ≤ m := by
            simp at hlen ⊢
            omega
          rcases ih (b :: (suf ++ pre)) hlen_right hright with ⟨s, hs1, hs2, hs3⟩
          refine ⟨s, hs1, hs2, ?_⟩
          simp at hs3 ⊢
          omega
  exact aux hops.length hops (Nat.le_refl _) hctc

end WorldlineReduction

/-! ## 2. Monotone Transfer Operator & Branch-and-Bound Interval Certificate -/

section MonotoneOperator

/-- Certified continuous-interval pruning bound (CHRONOLOGY.md Part II §1.2):
    If `F` is monotonically non-decreasing (`a ≤ b → F a ≤ F b`) and `τ_b < F(τ_a)`,
    then `τ < F(τ)` holds at EVERY point `τ` in the interval `[τ_a, τ_b]`. -/
theorem monotone_interval_no_ctc
    (F : Int → Int)
    (hmono : ∀ {x y : Int}, x ≤ y → F x ≤ F y)
    {tauA tauB : Int}
    (hcert : tauB < F tauA) :
    ∀ tau : Int, tauA ≤ tau → tau ≤ tauB → tau < F tau := by
  intro tau hlo hhi
  have hF : F tauA ≤ F tau := hmono hlo
  omega

end MonotoneOperator

/-! ## 3. Nexus Foliation Soundness & McShane-Whitney Extension -/

section FoliationDuality

/-- Integer-scaled McShane-Whitney envelope over a non-empty list of mouths:
    `mcshane num den dist mouths x = max_{m ∈ mouths} (den * m.psi - num * dist x m.loc)`. -/
structure MouthPot (Space : Type) where
  loc : Space
  psi : Int

def mcshaneTerm {Space : Type} (num den : Int) (dist : Space → Space → Int)
    (m : MouthPot Space) (x : Space) : Int :=
  den * m.psi - num * dist x m.loc

def maxList (head : Int) : List Int → Int
  | [] => head
  | y :: ys => max head (maxList y ys)

theorem le_maxList_head (h : Int) (ys : List Int) : h ≤ maxList h ys := by
  cases ys with
  | nil => exact Int.le_refl h
  | cons y tail => exact Int.le_max_left h (maxList y tail)

theorem le_maxList_of_mem {z : Int} (h : Int) :
    ∀ {ys : List Int}, z ∈ ys → z ≤ maxList h ys
  | [], hmem => by cases hmem
  | y :: tail, hmem => by
    simp [maxList]
    rcases List.mem_cons.mp hmem with heq | htail
    · subst heq
      exact Int.le_trans (le_maxList_head z tail) (Int.le_max_right h (maxList z tail))
    · exact Int.le_trans (le_maxList_of_mem y htail) (Int.le_max_right h (maxList y tail))

theorem maxList_le {B : Int} {h : Int} {ys : List Int}
    (hh : h ≤ B) (hys : ∀ z ∈ ys, z ≤ B) : maxList h ys ≤ B := by
  induction ys generalizing h with
  | nil => exact hh
  | cons y tail ih =>
    simp [maxList]
    have htail : maxList y tail ≤ B :=
      ih (hys y (List.mem_cons_self ..)) (fun z hz => hys z (List.mem_cons_of_mem y hz))
    exact Int.max_le.mpr ⟨hh, htail⟩

def mcshaneScaled {Space : Type} (num den : Int) (dist : Space → Space → Int)
    (m₀ : MouthPot Space) (rest : List (MouthPot Space)) (x : Space) : Int :=
  maxList (mcshaneTerm num den dist m₀ x) (rest.map (fun m => mcshaneTerm num den dist m x))

/-- McShane-Whitney Exact Interpolation:
    If `psi` is (num/den)-Lipschitz on the mouths (`den * (m.psi - n.psi) ≤ num * dist n.loc m.loc`)
    and `dist x x = 0`, then `mcshaneScaled` equals `den * n.psi` at every mouth `n`. -/
theorem mcshane_interpolates {Space : Type}
    (num den : Int) (dist : Space → Space → Int)
    (hdiag : ∀ x, dist x x = 0)
    (m₀ : MouthPot Space) (rest : List (MouthPot Space))
    (hlip : ∀ m ∈ (m₀ :: rest), ∀ n ∈ (m₀ :: rest),
      den * (m.psi - n.psi) ≤ num * dist n.loc m.loc)
    (n : MouthPot Space) (hn : n ∈ (m₀ :: rest)) :
    mcshaneScaled num den dist m₀ rest n.loc = den * n.psi := by
  apply Int.le_antisymm
  · apply maxList_le
    · have h0 := hlip m₀ (List.mem_cons_self ..) n hn
      unfold mcshaneTerm
      have : den * m₀.psi - den * n.psi = den * (m₀.psi - n.psi) := by
        rw [Int.mul_sub]
      omega
    · intro z hz
      rw [List.mem_map] at hz
      rcases hz with ⟨m, hm, rfl⟩
      have hm' := hlip m (List.mem_cons_of_mem m₀ hm) n hn
      unfold mcshaneTerm
      have : den * m.psi - den * n.psi = den * (m.psi - n.psi) := by
        rw [Int.mul_sub]
      omega
  · have hself : den * n.psi = mcshaneTerm num den dist n n.loc := by
      unfold mcshaneTerm
      rw [hdiag, Int.mul_zero, Int.sub_zero]
    rw [hself]
    rcases List.mem_cons.mp hn with rfl | hn_rest
    · exact le_maxList_head _ _
    · have hmem : mcshaneTerm num den dist n n.loc ∈
          rest.map (fun m => mcshaneTerm num den dist m n.loc) :=
        List.mem_map.mpr ⟨n, hn_rest, rfl⟩
      exact le_maxList_of_mem _ hmem

/-- McShane-Whitney Global Lipschitz Property:
    For any metric `dist` (triangle inequality) and `0 ≤ num`,
    `mcshaneScaled y - mcshaneScaled x ≤ num * dist x y` everywhere in `Space`. -/
theorem mcshane_lipschitz {Space : Type}
    (num den : Int) (hnum : 0 ≤ num)
    (dist : Space → Space → Int)
    (_hsym : ∀ x y, dist x y = dist y x)
    (htri : ∀ x y z, dist x z ≤ dist x y + dist y z)
    (m₀ : MouthPot Space) (rest : List (MouthPot Space))
    (x y : Space) :
    mcshaneScaled num den dist m₀ rest y - mcshaneScaled num den dist m₀ rest x ≤
      num * dist x y := by
  suffices mcshaneScaled num den dist m₀ rest y ≤
      mcshaneScaled num den dist m₀ rest x + num * dist x y by omega
  apply maxList_le
  · have hbase : mcshaneTerm num den dist m₀ x ≤ mcshaneScaled num den dist m₀ rest x :=
      le_maxList_head _ _
    have ht := htri x y m₀.loc
    have hmul : num * dist x m₀.loc ≤ num * (dist x y + dist y m₀.loc) :=
      Int.mul_le_mul_of_nonneg_left ht hnum
    rw [Int.mul_add] at hmul
    unfold mcshaneTerm at hbase ⊢
    omega
  · intro z hz
    rw [List.mem_map] at hz
    rcases hz with ⟨m, hm, rfl⟩
    have hmem : mcshaneTerm num den dist m x ∈
        rest.map (fun m' => mcshaneTerm num den dist m' x) :=
      List.mem_map.mpr ⟨m, hm, rfl⟩
    have hbase : mcshaneTerm num den dist m x ≤ mcshaneScaled num den dist m₀ rest x :=
      le_maxList_of_mem _ hmem
    have ht := htri x y m.loc
    have hmul : num * dist x m.loc ≤ num * (dist x y + dist y m.loc) :=
      Int.mul_le_mul_of_nonneg_left ht hnum
    rw [Int.mul_add] at hmul
    unfold mcshaneTerm at hbase ⊢
    omega

/-- One step of a static cycle: throat time jump `dt` from `u` to `v` followed by
    ambient light-travel distance `dNext` from `v` to the next entry mouth `uNext`. -/
structure CycleLeg where
  psiU : Int
  psiV : Int
  psiUNext : Int
  dt : Int
  dNext : Int

def cycleWeight : List CycleLeg → Int
  | [] => 0
  | leg :: rest => (leg.dt + leg.dNext) + cycleWeight rest

def cyclePerimeter : List CycleLeg → Int
  | [] => 0
  | leg :: rest => leg.dNext + cyclePerimeter rest

def telescopingPotentialSum : List CycleLeg → Int
  | [] => 0
  | leg :: rest => (leg.psiUNext - leg.psiU) + telescopingPotentialSum rest

/-- Foliation Soundness (Theorem 3, (c) ⇒ (a)):
    If every throat is aligned with potential `psi` (`psiV - psiU = dt`) and `psi` is
    strictly 1-Lipschitz with slope `num / den < 1` (`0 ≤ num < den`, `den > 0`,
    `den * (psiUNext - psiV) ≤ num * dNext`), then on any closed cycle (`telescoping = 0`)
    we have `den * W(C) ≥ (den - num) * perimeter(C)`, which is strictly positive whenever
    `perimeter(C) > 0`! -/
theorem foliation_implies_positive_cycle_weight
    (num den : Int)
    (legs : List CycleLeg)
    (halign : ∀ l ∈ legs, l.psiV - l.psiU = l.dt)
    (hlip : ∀ l ∈ legs, den * (l.psiUNext - l.psiV) ≤ num * l.dNext) :
    (den - num) * cyclePerimeter legs ≤
      den * cycleWeight legs - den * telescopingPotentialSum legs := by
  induction legs with
  | nil =>
    simp [cyclePerimeter, cycleWeight, telescopingPotentialSum]
  | cons l rest ih =>
    have hal := halign l (List.mem_cons_self ..)
    have hli := hlip l (List.mem_cons_self ..)
    have hrec := ih (fun x hx => halign x (List.mem_cons_of_mem l hx))
                    (fun x hx => hlip x (List.mem_cons_of_mem l hx))
    dsimp only [cyclePerimeter, cycleWeight, telescopingPotentialSum]
    have hstep : (den - num) * l.dNext ≤
        den * (l.dt + l.dNext) - den * (l.psiUNext - l.psiU) := by
      have hdt : den * l.dt = den * l.psiV - den * l.psiU := by
        rw [← hal, Int.mul_sub]
      have hdiff : den * (l.psiUNext - l.psiV) = den * l.psiUNext - den * l.psiV :=
        Int.mul_sub den l.psiUNext l.psiV
      have hd1 : (den - num) * l.dNext = den * l.dNext - num * l.dNext :=
        Int.sub_mul den num l.dNext
      have hd2 : den * (l.dt + l.dNext) = den * l.dt + den * l.dNext :=
        Int.mul_add den l.dt l.dNext
      have hd3 : den * (l.psiUNext - l.psiU) = den * l.psiUNext - den * l.psiU :=
        Int.mul_sub den l.psiUNext l.psiU
      omega
    have hm1 : (den - num) * (l.dNext + cyclePerimeter rest) =
        (den - num) * l.dNext + (den - num) * cyclePerimeter rest :=
      Int.mul_add (den - num) l.dNext (cyclePerimeter rest)
    have hm2 : den * ((l.dt + l.dNext) + cycleWeight rest) =
        den * (l.dt + l.dNext) + den * cycleWeight rest :=
      Int.mul_add den (l.dt + l.dNext) (cycleWeight rest)
    have hm3 : den * ((l.psiUNext - l.psiU) + telescopingPotentialSum rest) =
        den * (l.psiUNext - l.psiU) + den * telescopingPotentialSum rest :=
      Int.mul_add den (l.psiUNext - l.psiU) (telescopingPotentialSum rest)
    omega

theorem closed_foliated_cycle_strictly_positive
    (num den : Int) (hsub : num < den)
    (legs : List CycleLeg)
    (hclosed : telescopingPotentialSum legs = 0)
    (hperim : 0 < cyclePerimeter legs)
    (halign : ∀ l ∈ legs, l.psiV - l.psiU = l.dt)
    (hlip : ∀ l ∈ legs, den * (l.psiUNext - l.psiV) ≤ num * l.dNext) :
    0 < den * cycleWeight legs := by
  have hbound := foliation_implies_positive_cycle_weight num den legs halign hlip
  rw [hclosed, Int.mul_zero, Int.sub_zero] at hbound
  have hpos : 0 < (den - num) * cyclePerimeter legs :=
    Int.mul_pos (by omega) hperim
  omega

end FoliationDuality

/-! ## 4. Exact Rational Audits of Orion's Arm Claims & Snapshot Failure -/

section Audits

/-- Counterexample A to Getchell (2005/2006) Claim 1 (CHRONOLOGY.md Part III §2.2):
    Units: milli-light-years / milli-years (1 ly = 1000).
    Star S0 at x = 0, S1 at x = 10000 (10.0 ly), S2 at x = 10100 (10.1 ly).
    Deployment edges: e1 = (S0 → S1, σ1 = 250 [0.250 yr]), e2 = (S0 → S2, σ2 = 4124 [4.124 yr]).
    1. Strictly outward from core: r(S0) < r(S1) ∧ r(S0) < r(S2), DAG rank strictly increases.
    2. Yet cycle S0 --W1--> S1 ~~flat(100)~~> S2 --W2⁻¹--> S0 has W(C) = -3774 < 0 (CTC!). -/
theorem getchell_counterexample_A_outward_star_tree :
    let r0 : Int := 0
    let r1 : Int := 10000
    let r2 : Int := 10100
    let sigma1 : Int := 250
    let sigma2 : Int := 4124
    let d_S1_S2 : Int := r2 - r1
    -- Outward radial DAG property holds on both wormholes:
    (r0 < r1 ∧ r0 < r2) ∧
    -- Each individual wormhole is single-pair safe (|σ| < separation):
    (sigma1 < r1 ∧ sigma2 < r2) ∧
    -- Yet the 2-wormhole cycle through flat space has negative chronological weight:
    (sigma1 + d_S1_S2 - sigma2 < 0) := by
  decide

/-- Counterexample B to Getchell (2005/2006) Claim 1 (CHRONOLOGY.md Part III §2.3):
    Even when ALL linelayers cruise at the SAME speed β = 0.70c (408 milli-yr shift per ly),
    an outward tree S0(0,0) → S1(6,8) → S2(10, 0.2) and S0(0,0) → S3(10,0) has:
    - Strictly increasing radial distance from S0 on every edge:
      ‖S0‖² = 0 < ‖S1‖² = 100 < ‖S2‖² = 100.04 and ‖S0‖² = 0 < ‖S3‖² = 100,
    - Yet W(S0 → S3 ~~> S2 → S1 → S0) < 0! (Units: milli-years.) -/
theorem getchell_counterexample_B_uniform_speed_tree :
    let r0_sq : Int := 0
    let r1_sq : Int := 6000 * 6000 + 8000 * 8000       -- 10.000 ly
    let r2_sq : Int := 10000 * 10000 + 200 * 200       -- 10.002 ly > 10.000 ly
    let r3_sq : Int := 10000 * 10000                   -- 10.000 ly
    let sigma_S0_S1 : Int := 4083                      -- 10.000 ly * 0.40837
    let sigma_S1_S2 : Int := 3579                      -- 8.7658 ly * 0.40837
    let sigma_S0_S3 : Int := 4083                      -- 10.000 ly * 0.40837
    let d_S3_S2 : Int := 200                           -- 0.200 ly flat-space hop
    (r0_sq < r1_sq ∧ r1_sq < r2_sq ∧ r0_sq < r3_sq) ∧
    (sigma_S0_S3 + d_S3_S2 - (sigma_S0_S1 + sigma_S1_S2) < 0) := by
  decide

/-- Exact Rational Verification of Snapshot False Positive at β = 4/5, γ = 5/3
    (CHRONOLOGY.md Part I §1.4):
    Scale L' = 15 (so γ L' = 25, γ β L' = 20, L' / γ = 9, β L' = 12).
    1. Equal-t snapshot distance is d_snap = L'/γ = 9.
    2. Equal-τ coordinate jump is |Δt_wh| = γ β L' = 20 > 9, and equal-t clock difference
       is |Δτ_snap| = β L' = 12 > 9 (both naive snapshot tests scream "CTC!").
    3. Yet the exact forward light-cone arrival proper time from γ_A(0) = (0, 0) to
       γ_B(τ') = (5 τ' / 3 + 20, 5 τ' * 4 / 15 + 25) = ((5 τ' + 60)/3, (4 τ' + 75)/3)
       solves t_B(τ') - 0 = x_B(τ') - 0 ⟺ 5 τ' + 60 = 4 τ' + 75 ⟺ τ' = 15 = L' > 0! -/
theorem boosted_comoving_wormhole_snapshot_paradox :
    let L_rest : Int := 15
    let d_snap : Int := 9         -- L' / γ = 15 / (5/3) = 9
    let dt_throat : Int := 20     -- γ β L' = (5/3)(4/5)(15) = 20
    let dtau_snap : Int := 12     -- β L'   = (4/5)(15) = 12
    -- Naive snapshot tests fail:
    (dt_throat > d_snap ∧ dtau_snap > d_snap) ∧
    -- Exact light-cone intersection 5 τ' + 60 = 4 τ' + 75 occurs uniquely at τ' = L_rest > 0:
    (∀ tau' : Int, (5 * tau' + 60 ≥ 4 * tau' + 75) ↔ tau' ≥ L_rest) ∧
    (L_rest > 0) := by
  refine ⟨by decide, ?_, by decide⟩
  intro tau'
  omega

end Audits

end Nexus.Chronology
