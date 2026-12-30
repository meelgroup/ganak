-- SPDX-License-Identifier: MIT

/-
Unit propagation over the hints of a proof step, and the proof that a clause for which
this ends in a conflict really follows.
-/
import Certify.Marks

namespace Certify

/-- Unit propagation over the hints in order, from the literals in `m`, which are true. -/
def rup : Marks → List Clause → Bool × Marks
  | m, [] => (false, m)
  | m, c :: cs =>
    match c.filter (fun l => !m.has l.neg.code) with
    | [] => (true, m)
    | u :: us => if us.all (· == u) then rup (m.set u.code) cs else (false, m)

/-- The clause from its first literal on that is not false. -/
def firstOpen (m : Marks) : Clause → Clause
  | [] => []
  | l :: c => if m.has l.neg.code then firstOpen m c else l :: c

/-- All but `u` are false. -/
def onlyOpen (m : Marks) (u : Lit) : Clause → Bool
  | [] => true
  | l :: c => (m.has l.neg.code || l == u) && onlyOpen m u c

/-- `rup` without making lists. -/
def rupFast : Marks → List Clause → Bool × Marks
  | m, [] => (false, m)
  | m, c :: cs =>
    match firstOpen m c with
    | [] => (true, m)
    | u :: us => if onlyOpen m u us then rupFast (m.set u.code) cs else (false, m)

theorem filter_firstOpen (m : Marks) : ∀ c : Clause,
    c.filter (fun l => !m.has l.neg.code) = match firstOpen m c with
      | [] => []
      | u :: us => u :: us.filter fun l => !m.has l.neg.code
  | [] => rfl
  | l :: c => by
    unfold firstOpen
    cases h : m.has l.neg.code
    · simp [h]
    · simp only [List.filter, h, Bool.not_true, if_true]; exact filter_firstOpen m c

theorem onlyOpen_eq (m : Marks) (u : Lit) : ∀ c : Clause,
    (c.filter fun l => !m.has l.neg.code).all (· == u) = onlyOpen m u c
  | [] => rfl
  | l :: c => by
    unfold onlyOpen
    rw [← onlyOpen_eq m u c]
    cases h : m.has l.neg.code <;> simp [h]

@[csimp] theorem rup_eq_rupFast : @rup = @rupFast := by
  funext m cs
  induction cs generalizing m with
  | nil => rfl
  | cons c cs ih =>
    unfold rup rupFast
    rw [filter_firstOpen]
    cases firstOpen m c with
    | nil => rfl
    | cons u us => dsimp only; rw [onlyOpen_eq, ih]

/-- Mark the negation of every literal. -/
def assume (m : Marks) : Clause → Marks
  | [] => m
  | l :: c => assume (m.set l.neg.code) c

def AllTrue (σ : Assign) (m : Marks) : Prop := ∀ l : Lit, m.has l.code = true → l.eval σ = true

theorem AllTrue.set {σ m} (h : AllTrue σ m) {u : Lit} (hu : u.eval σ = true) : AllTrue σ (m.set u.code) := by
  intro l hl
  cases Marks.has_set hl with
  | inl e => rw [Lit.code_inj e]; exact hu
  | inr e => exact h l e

theorem rup_conflict {σ : Assign} :
    ∀ (hints : List Clause) (m : Marks), (rup m hints).1 = true →
      AllTrue σ m → (∀ c ∈ hints, Clause.eval c σ = true) → False
  | [], _, h, _, _ => by cases h
  | c :: cs, m, h, hm, hc => by
    obtain ⟨l, hl, hlt⟩ := List.any_eq_true.mp (hc c (List.mem_cons_self _ _))
    have hmem : l ∈ c.filter (fun l => !m.has l.neg.code) := by
      rw [List.mem_filter]
      refine ⟨hl, ?_⟩
      cases hcon : m.has l.neg.code
      · rfl
      · have := hm _ hcon
        rw [Lit.eval_neg, hlt] at this
        cases this
    unfold rup at h
    split at h
    · rename_i heq; rw [heq] at hmem; cases hmem
    · rename_i u us heq
      rw [heq] at hmem
      split at h
      · rename_i hall
        have hu : l = u := by
          cases List.mem_cons.mp hmem with
          | inl e => exact e
          | inr i => exact by simpa using List.all_eq_true.mp hall l i
        exact rup_conflict cs _ h (hm.set (hu ▸ hlt)) (fun d hd => hc d (List.mem_cons_of_mem _ hd))
      · cases h

theorem open_ok {σ : Assign} {m : Marks} {c : Clause} (hm : AllTrue σ m) (hc : Clause.eval c σ = true) :
    ∃ u us, firstOpen m c = u :: us ∧ (onlyOpen m u us = true → u.eval σ = true) := by
  obtain ⟨l, hl, hlt⟩ := List.any_eq_true.mp hc
  have hmem : l ∈ c.filter (fun l => !m.has l.neg.code) := by
    rw [List.mem_filter]
    refine ⟨hl, ?_⟩
    cases hcon : m.has l.neg.code
    · rfl
    · have := hm _ hcon
      rw [Lit.eval_neg, hlt] at this
      cases this
  rw [filter_firstOpen] at hmem
  cases hf : firstOpen m c with
  | nil => rw [hf] at hmem; cases hmem
  | cons u us =>
    rw [hf] at hmem
    refine ⟨u, us, rfl, fun ho => ?_⟩
    rw [← onlyOpen_eq] at ho
    cases List.mem_cons.mp hmem with
    | inl e => exact e ▸ hlt
    | inr i => have : l = u := by simpa using List.all_eq_true.mp ho l i
               exact this ▸ hlt

theorem assume_ok {σ : Assign} : ∀ {c : Clause} {m : Marks}, AllTrue σ m → Clause.eval c σ = false →
    AllTrue σ (assume m c)
  | [], _, h, _ => h
  | l :: c, m, h, hc => by
    have hc : (l.eval σ || Clause.eval c σ) = false := hc
    rw [Bool.or_eq_false_iff] at hc
    exact assume_ok (m := m.set l.neg.code) (h.set (by rw [Lit.eval_neg, hc.1]; rfl)) hc.2

/-- An accepted step is implied by its hints. -/
theorem rup_sound {c : Clause} {m : Marks} {hints : List Clause}
    (h : (rup (assume m.clear c) hints).1 = true)
    {σ : Assign} (hs : ∀ d ∈ hints, Clause.eval d σ = true) : Clause.eval c σ = true := by
  cases hc : Clause.eval c σ
  · refine (rup_conflict hints _ h (assume_ok (fun l hl => ?_) hc) hs).elim
    rw [Marks.has_clear] at hl; cases hl
  · rfl

end Certify
