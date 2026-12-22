import Certify.Basic

namespace Certify

/-- Unit propagation over the hints in order, from the literals `T` that are true. -/
def rup : List Lit → List Clause → Bool
  | _, [] => false
  | T, c :: cs =>
    match c.filter (fun l => !T.contains l.neg) with
    | [] => true
    | u :: us => us.all (· == u) && rup (u :: T) cs

theorem rup_conflict {σ : Assign} :
    ∀ (hints : List Clause) (T : List Lit), rup T hints = true →
      (∀ l ∈ T, l.eval σ = true) → (∀ c ∈ hints, Clause.eval c σ = true) → False
  | [], _, h, _, _ => by simp [rup] at h
  | c :: cs, T, h, hT, hc => by
    have hsat : ∃ l ∈ c, l.eval σ = true := by
      have := hc c (List.mem_cons_self _ _)
      simpa [Clause.eval] using this
    obtain ⟨l, hl, hlt⟩ := hsat
    have hmem : l ∈ c.filter (fun l => !T.contains l.neg) := by
      rw [List.mem_filter]
      refine ⟨hl, ?_⟩
      cases hcon : T.contains l.neg
      · rfl
      · have hm : l.neg ∈ T := by simpa using hcon
        have := hT _ hm
        rw [Lit.eval_neg, hlt] at this
        cases this
    unfold rup at h
    split at h
    · rename_i heq; rw [heq] at hmem; cases hmem
    · rename_i u us heq
      rw [heq] at hmem
      simp only [Bool.and_eq_true] at h
      have hu : l = u := by
        cases List.mem_cons.mp hmem with
        | inl e => exact e
        | inr m => exact by simpa using List.all_eq_true.mp h.1 l m
      refine rup_conflict cs (u :: T) h.2 ?_ (fun d hd => hc d (List.mem_cons_of_mem _ hd))
      intro x hx
      cases List.mem_cons.mp hx with
      | inl e => rw [e, ← hu]; exact hlt
      | inr m => exact hT x m

/-- An accepted step is implied by its hints. -/
theorem rup_sound {c : Clause} {hints : List Clause} (h : rup (c.map Lit.neg) hints = true)
    {σ : Assign} (hs : ∀ d ∈ hints, Clause.eval d σ = true) : Clause.eval c σ = true := by
  cases hc : Clause.eval c σ
  · exfalso
    refine rup_conflict hints _ h ?_ hs
    intro l hl
    obtain ⟨m, hm, rfl⟩ := List.mem_map.mp hl
    rw [Lit.eval_neg]
    cases hv : m.eval σ
    · rfl
    · have : Clause.eval c σ = true := List.any_eq_true.mpr ⟨m, hm, hv⟩
      rw [hc] at this
      cases this
  · rfl

end Certify
