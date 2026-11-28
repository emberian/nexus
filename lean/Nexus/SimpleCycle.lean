module
public import Nexus.Itinerary
public import Mathlib.Data.Fintype.Card
public import Mathlib.Data.List.Nodup

/-!
# Simple-cycle reduction for moving networks

Domain names stripped: given strictly increasing maps composed along a walk in a
finite graph, a closed walk whose composite satisfies `F τ < τ` (or `≤`) contains a
closed walk with pairwise distinct source vertices whose composite satisfies the same
inequality at some base point. The witness may sit at a different mouth and time
than the original. The proof is the FIFO cut: an inner loop either is itself a
witness or can be removed without delaying the arrival.
-/

@[expose] public section
namespace Nexus.MovingNetwork.Route
variable {M E : Type*} {N : MovingNetwork M E}

/-- The throats of a route in order of traversal. -/
def throats : {i j : M} → N.Route i j → List E
  | _, _, .last e _ => [e]
  | _, _, .cons e tail => e :: throats tail

/-- The entry mouths of a route in order of traversal. -/
def sources {i j : M} (r : N.Route i j) : List M := r.throats.map N.src

theorem throats_head {i j : M} (r : N.Route i j) : ∃ e l, r.throats = e :: l ∧ N.src e = i := by
  cases r with
  | last e j => exact ⟨e, [], rfl, rfl⟩
  | cons e tail => exact ⟨e, _, rfl, rfl⟩

/-- Cut a route at an entry mouth `x`: the remainder `b` starts at `x`, and for
every throat `e` prepended, the part before `x` is a route `ℓ` ending on `x`. -/
theorem split {m k : M} (tail : N.Route m k) {x : M} (hx : x ∈ tail.sources) :
    ∃ b : N.Route x k, b.throats <:+ tail.throats ∧ ∀ e : E, ∃ ℓ : N.Route (N.src e) x,
      (∀ t, (Route.cons e tail).earliest t = b.earliest (ℓ.earliest t)) ∧
      e :: tail.throats = ℓ.throats ++ b.throats := by
  induction tail with
  | last e' k =>
    simp only [sources, throats, List.map_cons, List.map_nil, List.mem_singleton] at hx
    subst hx
    exact ⟨.last e' k, List.suffix_refl _, fun e => ⟨.last e (N.src e'), fun t => rfl, rfl⟩⟩
  | @cons e' m' k tl ih =>
    simp only [sources, throats, List.map_cons, List.mem_cons] at hx
    rcases hx with rfl | hx
    · exact ⟨.cons e' tl, List.suffix_refl _, fun e => ⟨.last e (N.src e'), fun t => rfl, rfl⟩⟩
    · obtain ⟨b, hb, hl⟩ := ih hx
      refine ⟨b, hb.trans (List.suffix_cons _ _), fun e => ?_⟩
      obtain ⟨ℓ', he, ht⟩ := hl e'
      refine ⟨.cons e ℓ', fun t => he _, ?_⟩
      change e :: e' :: tl.throats = e :: (ℓ'.throats ++ b.throats)
      rw [ht]

/-- Either some loop with distinct entry mouths, built from throats of `r`,
returns before it leaves, or `r` has a shortcut with distinct entry mouths
that arrives no later. -/
theorem shortcut {i j : M} (r : N.Route i j) (t : ℝ) :
    (∃ (k : M) (c : N.Route k k) (σ : ℝ),
      c.sources.Nodup ∧ c.throats ⊆ r.throats ∧ c.earliest σ < σ) ∨
    ∃ r' : N.Route i j, r'.sources.Nodup ∧ r'.throats ⊆ r.throats ∧
      r'.earliest t ≤ r.earliest t := by
  induction r generalizing t with
  | last e j =>
    exact .inr ⟨.last e j, by simp [sources, throats], List.Subset.refl _, le_rfl⟩
  | @cons e m k tail ih =>
    rcases ih (N.step e m t) with ⟨k', c, σ, hn, hs, hc⟩ | ⟨tail', hn, hs, hle⟩
    · exact .inl ⟨k', c, σ, hn, fun a ha => List.mem_cons_of_mem _ (hs ha), hc⟩
    · have hsub : e :: tail'.throats ⊆ e :: tail.throats := List.cons_subset_cons e hs
      by_cases hmem : N.src e ∈ tail'.sources
      · obtain ⟨b, hb, hl⟩ := tail'.split hmem
        obtain ⟨ℓ, he, ht⟩ := hl e
        have hℓs : ℓ.throats ⊆ e :: tail.throats := fun a ha =>
          hsub (ht ▸ List.mem_append_left _ ha)
        have hbs : b.throats ⊆ e :: tail.throats := fun a ha =>
          hsub (ht ▸ List.mem_append_right _ ha)
        have hbn : b.sources.Nodup := hn.sublist (hb.sublist.map _)
        obtain ⟨e₁, l₁, hℓ, h₁⟩ := ℓ.throats_head
        obtain ⟨e₂, l₂, hb₂, h₂⟩ := b.throats_head
        have hℓn : ℓ.sources.Nodup := by
          rw [hℓ, List.cons_append, List.cons.injEq] at ht
          have hn' : (l₁.map N.src ++ b.sources).Nodup := by
            have := hn
            rw [sources, ht.2, List.map_append] at this
            exact this
          have hin : N.src e ∈ b.sources := by
            rw [sources, hb₂, List.map_cons, h₂]
            exact List.mem_cons_self
          rw [sources, hℓ, List.map_cons, h₁]
          exact List.nodup_cons.mpr
            ⟨fun h => List.disjoint_of_nodup_append hn' h hin, hn'.of_append_left⟩
        rcases lt_or_ge (ℓ.earliest t) t with hlt | hge
        · exact .inl ⟨_, ℓ, t, hℓn, hℓs, hlt⟩
        · refine .inr ⟨b, hbn, hbs, ?_⟩
          calc b.earliest t ≤ b.earliest (ℓ.earliest t) := b.regular.2.monotone hge
            _ = tail'.earliest (N.step e m t) := (he t).symm
            _ ≤ tail.earliest (N.step e m t) := hle
      · exact .inr ⟨.cons e tail', List.nodup_cons.mpr ⟨hmem, hn⟩, hsub, hle⟩

theorem simple_length_le [Fintype M] {i j : M} (r : N.Route i j) (h : r.sources.Nodup) :
    r.throats.length ≤ Fintype.card M := by
  simpa [sources] using h.length_le_card

/-- Any closed timelike itinerary contains one whose entry mouths are pairwise
distinct, using only throats of the original. Base mouth and time may change. -/
theorem exists_simple_timelike {i : M} (c : N.Route i i) {τ : ℝ} (h : c.itinerary τ τ) :
    ∃ (k : M) (c' : N.Route k k) (σ : ℝ),
      c'.sources.Nodup ∧ c'.throats ⊆ c.throats ∧ c'.itinerary σ σ := by
  have h := (c.closed_timelike_iff τ).2 h
  rcases c.shortcut τ with ⟨k, c', σ, hn, hs, hc⟩ | ⟨c', hn, hs, hle⟩
  · exact ⟨k, c', σ, hn, hs, (c'.closed_timelike_iff σ).1 hc⟩
  · exact ⟨i, c', τ, hn, hs, (c'.closed_timelike_iff τ).1 (hle.trans_lt h)⟩

/-- The same for closed causal (timelike or null) itineraries. -/
theorem exists_simple_causal {i : M} (c : N.Route i i) {τ : ℝ} (h : c.causalItinerary τ τ) :
    ∃ (k : M) (c' : N.Route k k) (σ : ℝ),
      c'.sources.Nodup ∧ c'.throats ⊆ c.throats ∧ c'.causalItinerary σ σ := by
  have h := (c.causal_itinerary_iff τ τ).1 h
  rcases c.shortcut τ with ⟨k, c', σ, hn, hs, hc⟩ | ⟨c', hn, hs, hle⟩
  · exact ⟨k, c', σ, hn, hs, (c'.causal_itinerary_iff σ σ).2 hc.le⟩
  · exact ⟨i, c', τ, hn, hs, (c'.causal_itinerary_iff τ τ).2 (hle.trans h)⟩

end Route

variable {M E : Type*}

/-- A moving network has a closed timelike itinerary iff it has one through at
most `|M|` throats with pairwise distinct entry mouths. -/
theorem violation_iff_simple [Fintype M] (N : MovingNetwork M E) :
    (∃ (i : M) (c : N.Route i i) (τ : ℝ), c.itinerary τ τ) ↔
    ∃ (i : M) (c : N.Route i i) (τ : ℝ),
      c.sources.Nodup ∧ c.throats.length ≤ Fintype.card M ∧ c.itinerary τ τ := by
  constructor
  · rintro ⟨i, c, τ, h⟩
    obtain ⟨k, c', σ, hn, _, hc⟩ := c.exists_simple_timelike h
    exact ⟨k, c', σ, hn, c'.simple_length_le hn, hc⟩
  · rintro ⟨i, c, τ, _, _, h⟩
    exact ⟨i, c, τ, h⟩

end Nexus.MovingNetwork
end
