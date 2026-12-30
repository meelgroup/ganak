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

/-- A set of numbers that is emptied in constant time: `i` is in it if `arr[i]` is the
current stamp. Numbers that do not fit in the array are never in it. -/
structure Marks where
  arr : Array Nat
  stamp : Nat
  le : ∀ (i x : Nat), arr[i]? = some x → x ≤ stamp

namespace Marks

def empty (size : Nat) : Marks where
  arr := mkArray size 0
  stamp := 1
  le := fun i x h => by
    have hi := lt_of_get h
    rw [Array.getElem?_eq_getElem _ _ hi, Array.getElem_mkArray] at h
    cases h; exact Nat.zero_le _

@[inline] def has (m : Marks) (i : Nat) : Bool := if h : i < m.arr.size then m.arr[i] == m.stamp else false

def clear : Marks → Marks
  | ⟨arr, stamp, le⟩ => ⟨arr, stamp + 1, fun i x h => Nat.le_succ_of_le (le i x h)⟩

def set : Marks → Nat → Marks
  | ⟨arr, stamp, le⟩, i =>
    if h : i < arr.size then
      ⟨arr.set ⟨i, h⟩ stamp, stamp, fun j x hj => by
        by_cases e : i = j
        · subst e; rw [Array.getElem?_set_eq] at hj; cases hj; exact Nat.le_refl _
        · rw [Array.getElem?_set_ne arr ⟨i, h⟩ stamp e] at hj; exact le j x hj⟩
    else ⟨arr, stamp, le⟩

theorem has_iff {m : Marks} {i : Nat} : m.has i = true ↔ m.arr[i]? = some m.stamp := by
  unfold has
  constructor
  · intro h
    split at h
    · rename_i hi; rw [Array.getElem?_eq_getElem _ _ hi]; exact congrArg some (by simpa using h)
    · cases h
  · intro h
    have hi := lt_of_get h
    rw [Array.getElem?_eq_getElem _ _ hi] at h
    rw [dif_pos hi]; simpa using h

theorem has_clear (m : Marks) (i : Nat) : m.clear.has i = false := by
  cases h : m.clear.has i
  · rfl
  · exact absurd (m.le i (m.stamp + 1) (has_iff.mp h)) (Nat.not_succ_le_self _)

theorem has_set {m : Marks} {i j : Nat} (h : (m.set i).has j = true) : j = i ∨ m.has j = true := by
  rw [has_iff] at h
  unfold set at h
  split at h
  rename_i arr stamp le
  split at h
  · rename_i hi
    by_cases e : i = j
    · exact .inl e.symm
    · rw [Array.getElem?_set_ne arr ⟨i, hi⟩ stamp e] at h
      exact .inr (has_iff.mpr h)
  · exact .inr (has_iff.mpr h)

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
