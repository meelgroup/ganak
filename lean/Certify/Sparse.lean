-- SPDX-License-Identifier: MIT

/-
Sets of numbers of which only the words that are not 0 are kept, 63 numbers to a word.
-/
import Certify.Words

namespace Certify

/-- Pairs: the place of a word, and the word. -/
abbrev Sparse := Array Nat

namespace Sparse

open Words (mem)

/-- Adds the first `t` words of `A`. -/
def pack (A : Array Nat) : (t : Nat) → Sparse → t ≤ A.size → Sparse
  | 0, S, _ => S
  | q + 1, S, h =>
    let w := A[q]'h
    if w = 0 then pack A q S (Nat.le_of_succ_le h) else pack A q ((S.push q).push w) (Nat.le_of_succ_le h)

/-! ### Correctness -/

def Has (S : Sparse) (x : Nat) : Prop := ∃ t, x / 63 = S.getD (2 * t) 0 ∧ (S.getD (2 * t + 1) 0).testBit (x % 63) = true

theorem getD_get? (A : Array Nat) (i : Nat) : A.getD i 0 = (A[i]?).getD 0 := by
  unfold Array.getD
  split
  · rename_i h; rw [Array.getElem?_eq_getElem _ _ h]; rfl
  · rename_i h; rw [Array.getElem?_len_le A (Nat.le_of_not_lt h)]; rfl

theorem getD_push (A : Array Nat) (x i : Nat) : (A.push x).getD i 0 = if i = A.size then x else A.getD i 0 := by
  rw [getD_get?, getD_get?, Array.get?_push]
  split <;> rfl

theorem getD_out {A : Array Nat} {i : Nat} (h : A.size ≤ i) : A.getD i 0 = 0 := by
  unfold Array.getD; rw [dif_neg (Nat.not_lt_of_le h)]

theorem not_has {x : Nat} : ¬Has #[] x := fun ⟨_, _, b⟩ => by
  rw [getD_out (A := #[]) (Nat.zero_le _), Nat.zero_testBit] at b; cases b

theorem has_push {S : Sparse} (even : S.size % 2 = 0) {q w x : Nat} :
    Has ((S.push q).push w) x ↔ Has S x ∨ (x / 63 = q ∧ w.testBit (x % 63) = true) := by
  have g : ∀ i, ((S.push q).push w).getD i 0 = if i = S.size + 1 then w else if i = S.size then q else S.getD i 0 := fun i => by
    rw [getD_push, getD_push, Array.size_push]
  constructor
  · rintro ⟨t, a, b⟩
    rw [g] at a b
    by_cases e : 2 * t = S.size
    · rw [if_neg (by omega), if_pos e] at a
      rw [if_pos (by omega)] at b
      exact .inr ⟨a, b⟩
    · rw [if_neg (by omega), if_neg e] at a
      rw [if_neg (by omega), if_neg (by omega)] at b
      exact .inl ⟨t, a, b⟩
  · rintro (⟨t, a, b⟩ | ⟨a, b⟩)
    · have l : 2 * t + 1 < S.size := by
        cases Nat.lt_or_ge (2 * t + 1) S.size with
        | inl h => exact h
        | inr h => rw [getD_out h, Nat.zero_testBit] at b; cases b
      exact ⟨t, by rw [g, if_neg (by omega), if_neg (by omega)]; exact a, by rw [g, if_neg (by omega), if_neg (by omega)]; exact b⟩
    · exact ⟨S.size / 2, by rw [g, if_neg (by omega), if_pos (by omega)]; exact a, by rw [g, if_pos (by omega)]; exact b⟩

theorem pack_ok {A : Array Nat} : ∀ {t : Nat} {S : Sparse} (h : t ≤ A.size), S.size % 2 = 0 →
    ∀ x, Has (pack A t S h) x → Has S x ∨ mem A x = true
  | 0, _, _, _, _ => .inl
  | q + 1, S, h, even, x => fun hx => by
    unfold pack at hx
    dsimp only at hx
    split at hx
    · exact pack_ok _ even x hx
    · rcases pack_ok _ (by rw [Array.size_push, Array.size_push]; omega) x hx with g | g
      · exact ((has_push even).mp g).imp id fun g => by unfold mem; rw [g.1, Words.getD_eq h]; exact g.2
      · exact .inr g

end Sparse
end Certify
