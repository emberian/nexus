module
public import Nexus.Worldline

/-!
# Routes through moving mouths and the return map

Stripped of names: for continuous strictly increasing `f₁, …, fₙ`, intermediate
values `r₁, …, rₙ₋₁` with `f₁ t < r₁`, `f₂ r₁ < r₂`, …, `fₙ rₙ₋₁ < s` exist iff
`(fₙ ∘ ⋯ ∘ f₁) t < s` (and the same with `≤`). The `fₖ` are throat maps composed
with the earliest-arrival maps of `Nexus.Worldline`, so `closed_timelike_iff` says
a closed route is a closed timelike itinerary at `τ` iff its return map satisfies
`F τ < τ`. Worldlines and throats are eternal here; finite operating windows are
not modelled.
-/

@[expose] public section
namespace Nexus
variable {M E : Type*}

structure MovingNetwork (M E : Type*) where
  line : M → Worldline
  src : E → M
  dst : E → M
  throat : E → ℝ → ℝ
  continuous_throat : ∀ e, Continuous (throat e)
  strict_throat : ∀ e, StrictMono (throat e)

namespace MovingNetwork
variable (N : MovingNetwork M E)

noncomputable def step (e : E) (j : M) (t : ℝ) :=
  (N.line j).transfer (N.line (N.dst e)) (N.throat e t)

theorem step_regular (e : E) (j : M) : Continuous (N.step e j) ∧ StrictMono (N.step e j) := by
  obtain ⟨hc, hm⟩ := (N.line j).transfer_regular (N.line (N.dst e))
  exact ⟨hc.comp (N.continuous_throat e), hm.comp (N.strict_throat e)⟩

def legTimelike (e : E) (j : M) (t s : ℝ) :=
  Timelike ((N.line (N.dst e)).event (N.throat e t)) ((N.line j).event s)

theorem leg_iff (e : E) (j : M) (t s : ℝ) : N.legTimelike e j t s ↔ N.step e j t < s :=
  (N.line j).timelike_iff ..

/-- Nonempty throat sequences. Each exterior leg lands on the next throat's
source. Equal endpoint indices close the spatial itinerary. -/
inductive Route : M → M → Type _
  | last (e : E) (j : M) : Route (N.src e) j
  | cons (e : E) {j k : M} (tail : Route j k) : Route (N.src e) k

namespace Route
variable {N : MovingNetwork M E} {i j : M}

noncomputable def earliest : {i j : M} → N.Route i j → ℝ → ℝ
  | _, j, .last e _, t => N.step e j t
  | _, _, .cons e (j := m) tail, t => earliest tail (N.step e m t)

def itinerary : {i j : M} → N.Route i j → ℝ → ℝ → Prop
  | _, j, .last e _, t, s => N.legTimelike e j t s
  | _, _, .cons e (j := m) tail, t, s => ∃ r, N.legTimelike e m t r ∧ itinerary tail r s

/-- Causal scheduling allows waiting and admits the null boundary itself. -/
def causalItinerary : {i j : M} → N.Route i j → ℝ → ℝ → Prop
  | _, j, .last e _, t, s =>
    Causal ((N.line (N.dst e)).event (N.throat e t)) ((N.line j).event s)
  | _, _, .cons e (j := m) tail, t, s => ∃ r,
    Causal ((N.line (N.dst e)).event (N.throat e t)) ((N.line m).event r) ∧ causalItinerary tail r s

theorem regular (r : N.Route i j) : Continuous r.earliest ∧ StrictMono r.earliest := by
  induction r with
  | last e j => exact N.step_regular e j
  | @cons e m k tail ih =>
    exact ⟨ih.1.comp (N.step_regular e m).1, ih.2.comp (N.step_regular e m).2⟩

theorem itinerary_iff (r : N.Route i j) (t s : ℝ) : r.itinerary t s ↔ r.earliest t < s := by
  induction r generalizing t s with
  | last e j => exact N.leg_iff e j t s
  | @cons e m k tail ih =>
    change (∃ b, N.legTimelike e m t b ∧ tail.itinerary b s) ↔ tail.earliest (N.step e m t) < s
    simp only [N.leg_iff, ih]
    constructor
    · rintro ⟨b, hb, hs⟩
      exact (tail.regular.2 hb).trans hs
    · intro hs
      obtain ⟨lo, hi, ⟨hlo, hhi⟩, hsub⟩ :=
        (tail.regular.1.continuousAt.eventually_lt continuousAt_const hs).exists_Ioo_subset
      obtain ⟨b, hb, hb'⟩ := exists_between hhi
      exact ⟨b, hb, hsub ⟨hlo.trans hb, hb'⟩⟩

theorem causal_itinerary_iff (r : N.Route i j) (t s : ℝ) :
    r.causalItinerary t s ↔ r.earliest t ≤ s := by
  induction r generalizing t s with
  | last e j => exact (N.line j).causal_iff ..
  | @cons e m k tail ih =>
    change (∃ b, Causal _ _ ∧ tail.causalItinerary b s) ↔ tail.earliest (N.step e m t) ≤ s
    simp only [Worldline.causal_iff, ih]
    constructor
    · rintro ⟨b, hb, hs⟩
      exact (tail.regular.2.monotone hb).trans hs
    · exact fun h => ⟨_, le_rfl, h⟩

theorem closed_timelike_iff (c : N.Route i i) (τ : ℝ) :
    c.earliest τ < τ ↔ c.itinerary τ τ := (c.itinerary_iff τ τ).symm

theorem prune_interval (c : N.Route i i) {a b : ℝ} (h : b < c.earliest a) :
    ∀ τ ∈ Set.Icc a b, τ < c.earliest τ := fun _ hτ =>
  (hτ.2.trans_lt h).trans_le (c.regular.2.monotone hτ.1)

end Route
end MovingNetwork
end Nexus
end
