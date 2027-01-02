-- SPDX-License-Identifier: MIT

/-
Fast data structures for the checker: arrays made from long lists without using up the stack,
and sets of numbers that can be emptied in constant time.
-/
import Certify.Basic

namespace Certify

theorem lt_of_get {α} {a : Array α} {i : Nat} {x : α} (h : a[i]? = some x) : i < a.size := by
  cases Nat.lt_or_ge i a.size with
  | inl h => exact h
  | inr g => rw [Array.getElem?_len_le a g] at h; cases h

def pushAll {α} : Array α → List α → Array α
  | a, [] => a
  | a, x :: l => pushAll (a.push x) l

/-- `⟨l⟩`, whose compiled code overflows the stack on long lists. -/
def ofList {α} (l : List α) : Array α := pushAll #[] l

theorem ofList_eq {α} (l : List α) : ofList l = ⟨l⟩ := by
  have key : ∀ (l : List α) (a : Array α), pushAll a l = ⟨a.data ++ l⟩ := by
    intro l
    induction l with
    | nil => intro a; simp [pushAll]
    | cons x l ih => intro a; simp [pushAll, ih, Array.push]
  exact key l #[]

/-- A set of numbers that is emptied in constant time: `i` is in it if `arr[i]` is the current stamp. Numbers that do not
fit in the array are in `far`, by their remainder, if its stamp is the current one. If `far` is empty, they are never in the set. -/
structure Marks where
  arr : Array Nat
  far : Array (Nat × List Nat)
  stamp : Nat
  le : ∀ (i x : Nat), arr[i]? = some x → x ≤ stamp
  farLe : ∀ (i : Nat) (x : Nat × List Nat), far[i]? = some x → x.1 ≤ stamp

namespace Marks

/-- For numbers below `size`, and with `far` for a few larger ones too. -/
def empty (size : Nat) (far : Nat := 0) : Marks where
  arr := mkArray size 0
  far := mkArray far (0, [])
  stamp := 1
  le := fun i x h => by
    have hi := lt_of_get h
    rw [Array.getElem?_eq_getElem _ _ hi, Array.getElem_mkArray] at h
    cases h; exact Nat.zero_le _
  farLe := fun i x h => by
    have hi := lt_of_get h
    rw [Array.getElem?_eq_getElem _ _ hi, Array.getElem_mkArray] at h
    cases h; exact Nat.zero_le _

@[noinline] def inFar (far : Array (Nat × List Nat)) (stamp i : Nat) : Bool :=
  if h : i % far.size < far.size then
    match far[i % far.size] with
    | (s, l) => s == stamp && l.contains i
  else false

@[inline] def has (m : Marks) (i : Nat) : Bool := if h : i < m.arr.size then m.arr[i] == m.stamp else inFar m.far m.stamp i

def clear : Marks → Marks
  | ⟨arr, far, stamp, le, farLe⟩ => ⟨arr, far, stamp + 1, fun i x h => Nat.le_succ_of_le (le i x h), fun i x h => Nat.le_succ_of_le (farLe i x h)⟩

/-- With `i`, and what was in it if that is still valid. -/
def fill (stamp i : Nat) : Nat × List Nat → Nat × List Nat
  | (s, l) => (stamp, if s = stamp then i :: l else [i])

def set : Marks → Nat → Marks
  | ⟨arr, far, stamp, le, farLe⟩, i =>
    if h : i < arr.size then
      ⟨arr.set ⟨i, h⟩ stamp, far, stamp, fun j x hj => by
        by_cases e : i = j
        · subst e; rw [Array.getElem?_set_eq] at hj; cases hj; exact Nat.le_refl _
        · rw [Array.getElem?_set_ne arr ⟨i, h⟩ stamp e] at hj; exact le j x hj, farLe⟩
    else if h : i % far.size < far.size then
      ⟨arr, far.set ⟨_, h⟩ (fill stamp i far[i % far.size]), stamp, le, fun j x hj => by
        by_cases e : i % far.size = j
        · subst e; rw [Array.getElem?_set_eq far ⟨_, h⟩] at hj; cases hj; exact Nat.le_refl _
        · rw [Array.getElem?_set_ne far ⟨_, h⟩ _ e] at hj; exact farLe j x hj⟩
    else ⟨arr, far, stamp, le, farLe⟩

theorem inFar_iff {far : Array (Nat × List Nat)} {stamp i : Nat} : inFar far stamp i = true ↔ ∃ l, far[i % far.size]? = some (stamp, l) ∧ i ∈ l := by
  unfold inFar
  constructor
  · intro h
    split at h
    · rename_i hi
      split at h
      rename_i s l e
      rw [Bool.and_eq_true, beq_iff_eq] at h
      exact ⟨l, by rw [Array.getElem?_eq_getElem _ _ hi, e, h.1], List.elem_iff.mp h.2⟩
    · cases h
  · rintro ⟨l, h, m⟩
    have hi := lt_of_get h
    rw [Array.getElem?_eq_getElem _ _ hi] at h
    rw [dif_pos hi, Option.some.inj h]
    dsimp only
    rw [Bool.and_eq_true, beq_iff_eq]; exact ⟨rfl, List.elem_iff.mpr m⟩

theorem has_iff {m : Marks} {i : Nat} : m.has i = true ↔ m.arr[i]? = some m.stamp ∨ (m.arr.size ≤ i ∧ inFar m.far m.stamp i = true) := by
  unfold has
  constructor
  · intro h
    split at h
    · rename_i hi; exact .inl (by rw [Array.getElem?_eq_getElem _ _ hi]; exact congrArg some ((beq_iff_eq _ _).mp h))
    · rename_i hi; exact .inr ⟨Nat.le_of_not_lt hi, h⟩
  · rintro (h | ⟨l, h⟩)
    · have hi := lt_of_get h
      rw [Array.getElem?_eq_getElem _ _ hi] at h
      rw [dif_pos hi]; exact (beq_iff_eq _ _).mpr (Option.some.inj h)
    · rw [dif_neg (Nat.not_lt_of_le l)]; exact h

theorem has_clear (m : Marks) (i : Nat) : m.clear.has i = false := by
  cases h : m.clear.has i
  · rfl
  · rcases has_iff.mp h with h | ⟨_, h⟩
    · exact absurd (m.le i (m.stamp + 1) h) (Nat.not_succ_le_self _)
    · obtain ⟨l, h, _⟩ := inFar_iff.mp h
      exact absurd (m.farLe _ _ h) (Nat.not_succ_le_self _)

theorem has_empty (s i : Nat) : (Marks.empty s).has i = false := by
  cases h : (Marks.empty s).has i
  · rfl
  · rcases has_iff.mp h with h | ⟨_, h⟩
    · have l := lt_of_get h
      rw [Array.getElem?_eq_getElem _ _ l] at h
      have : (mkArray s 0)[i]'l = 1 := Option.some.inj h
      rw [Array.getElem_mkArray] at this; cases this
    · obtain ⟨_, h, _⟩ := inFar_iff.mp h
      exact absurd (lt_of_get h) (Nat.not_lt_zero _)

theorem fill_mem {stamp i j : Nat} {x : Nat × List Nat} (h : j ∈ (fill stamp i x).2) : j = i ∨ (x.1 = stamp ∧ j ∈ x.2) := by
  obtain ⟨s, l⟩ := x
  have h : j ∈ if s = stamp then i :: l else [i] := h
  split at h
  · rename_i e; exact (List.mem_cons.mp h).imp id fun h => ⟨e, h⟩
  · exact .inl (List.mem_singleton.mp h)

theorem has_set {m : Marks} {i j : Nat} (h : (m.set i).has j = true) : j = i ∨ m.has j = true := by
  rw [has_iff] at h
  rw [has_iff]
  unfold set at h
  split at h
  rename_i arr far stamp le farLe
  split at h
  · rename_i hi
    rw [Array.size_set] at h
    by_cases e : i = j
    · exact .inl e.symm
    · rw [Array.getElem?_set_ne arr ⟨i, hi⟩ stamp e] at h
      exact .inr h
  · split at h
    · rename_i hf
      rcases h with h | ⟨l, h⟩
      · exact .inr (.inl h)
      · obtain ⟨x, h, m⟩ := inFar_iff.mp h
        rw [Array.size_set] at h
        by_cases e : i % far.size = j % far.size
        · rw [← e, Array.getElem?_set_eq far ⟨_, hf⟩] at h
          have h : (fill stamp i far[i % far.size]).2 = x := congrArg Prod.snd (Option.some.inj h)
          rw [← h] at m
          refine (fill_mem m).imp id fun ⟨a, b⟩ => .inr ⟨l, inFar_iff.mpr ⟨_, ?_, b⟩⟩
          rw [← e, Array.getElem?_eq_getElem _ _ hf]; exact congrArg some (Prod.ext a rfl)
        · rw [Array.getElem?_set_ne far ⟨_, hf⟩ _ e] at h
          exact .inr (.inr ⟨l, inFar_iff.mpr ⟨x, h, m⟩⟩)
    · exact .inr h

end Marks

@[inline] def Lit.code (l : Lit) : Nat := 2 * l.var + l.pos.toNat

theorem Lit.code_inj {l m : Lit} (h : l.code = m.code) : l = m := by
  cases l with | mk v p => cases m with | mk w q =>
  have h : 2 * v + p.toNat = 2 * w + q.toNat := h
  have hp := Bool.toNat_lt p
  have hq := Bool.toNat_lt q
  have hv : v = w := by omega
  have hb : p.toNat = q.toNat := by omega
  subst hv
  cases p <;> cases q <;> first | rfl | cases hb

end Certify
