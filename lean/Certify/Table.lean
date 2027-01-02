-- SPDX-License-Identifier: MIT

/-
A hash table by number, whose size depends on what is in it now, not on how large the numbers are.
For the nodes and clauses that are still in use, of a circuit and a proof that need not fit in memory.
-/
import Certify.Marks

namespace Certify

inductive Bucket (α : Type) where
  | nil
  | cons (key : Nat) (val : α) (rest : Bucket α)

namespace Bucket
variable {α : Type}

def find (i : Nat) : Bucket α → Option α
  | nil => none
  | cons k v r => if k = i then some v else find i r

def erase (i : Nat) : Bucket α → Bucket α
  | nil => nil
  | cons k v r => if k = i then r else cons k v (erase i r)

def Has (i : Nat) (x : α) : Bucket α → Prop
  | nil => False
  | cons k v r => (k = i ∧ v = x) ∨ Has i x r

theorem find_has {i : Nat} {x : α} : ∀ {b : Bucket α}, b.find i = some x → b.Has i x
  | nil, h => by cases h
  | cons k v r, h => by
    unfold find at h
    split at h
    · rename_i e; cases h; exact .inl ⟨e, rfl⟩
    · exact .inr (find_has h)

theorem erase_has {i j : Nat} {x : α} : ∀ {b : Bucket α}, (b.erase i).Has j x → b.Has j x
  | nil, h => h
  | cons k v r, h => by
    unfold erase at h
    split at h
    · exact .inr h
    · exact h.imp id erase_has

end Bucket

structure Table (α : Type) where
  slots : Array (Bucket α)
  used : Nat

namespace Table
variable {α : Type}

def empty : Table α := ⟨mkArray 64 .nil, 0⟩

def find (t : Table α) (i : Nat) : Option α :=
  if h : i % t.slots.size < t.slots.size then t.slots[i % t.slots.size].find i else none

def put (S : Array (Bucket α)) (i : Nat) (x : α) : Array (Bucket α) :=
  if h : i % S.size < S.size then S.set ⟨_, h⟩ (.cons i x S[i % S.size]) else S

def move : Bucket α → Array (Bucket α) → Array (Bucket α)
  | .nil, T => T
  | .cons k v r, T => move r (put T k v)

def moveAll (S : Array (Bucket α)) : Nat → Array (Bucket α) → Array (Bucket α)
  | 0, T => T
  | p + 1, T => moveAll S p (move (S.getD p .nil) T)

def add : Table α → Nat → α → Table α
  | ⟨S, k⟩, i, x =>
    ⟨put (if S.size ≤ k then moveAll S S.size (mkArray (2 * S.size) .nil) else S) i x, k + 1⟩

def erase : Table α → Nat → Table α
  | ⟨S, k⟩, i =>
    if h : i % S.size < S.size then
      match S[i % S.size].find i with
      | none => ⟨S, k⟩
      | some _ => ⟨S.set ⟨_, h⟩ (S[i % S.size].erase i), k - 1⟩
    else ⟨S, k⟩

def In (S : Array (Bucket α)) (i : Nat) (x : α) : Prop := ∃ (p : Nat) (b : Bucket α), S[p]? = some b ∧ b.Has i x

/-- `x` is somewhere in the table with the number `i`. -/
def Has (t : Table α) (i : Nat) (x : α) : Prop := In t.slots i x

theorem find_has {t : Table α} {i : Nat} {x : α} (h : t.find i = some x) : t.Has i x := by
  unfold find at h
  split at h
  · rename_i l; exact ⟨_, _, Array.getElem?_eq_getElem _ _ l, Bucket.find_has h⟩
  · cases h

theorem in_new {k i : Nat} {x : α} : ¬In (mkArray k .nil) i x := fun ⟨p, b, h, g⟩ => by
  have l := lt_of_get h
  rw [Array.getElem?_eq_getElem _ _ l, Array.getElem_mkArray] at h
  cases h; exact g

theorem in_set {S : Array (Bucket α)} {q : Nat} (h : q < S.size) {b : Bucket α} {i : Nat} {x : α} (g : In (S.set ⟨q, h⟩ b) i x) :
    b.Has i x ∨ In S i x := by
  obtain ⟨p, c, e, k⟩ := g
  by_cases hp : q = p
  · subst hp; rw [Array.getElem?_set_eq] at e; cases e; exact .inl k
  · rw [Array.getElem?_set_ne S ⟨q, h⟩ _ hp] at e; exact .inr ⟨p, c, e, k⟩

theorem in_put {S : Array (Bucket α)} {i j : Nat} {x y : α} (g : In (put S i x) j y) : (i = j ∧ x = y) ∨ In S j y := by
  unfold put at g
  split at g
  · rename_i h
    rcases in_set h g with (g | g) | g
    · exact .inl g
    · exact .inr ⟨_, _, Array.getElem?_eq_getElem _ _ h, g⟩
    · exact .inr g
  · exact .inr g

theorem in_move {j : Nat} {y : α} : ∀ {b : Bucket α} {T : Array (Bucket α)}, In (move b T) j y → b.Has j y ∨ In T j y
  | .nil, _, g => .inr g
  | .cons k v r, _, g => by
    rcases in_move (b := r) g with g | g
    · exact .inl (.inr g)
    · exact (in_put g).imp .inl id

theorem in_moveAll {S : Array (Bucket α)} {j : Nat} {y : α} : ∀ {p : Nat} {T : Array (Bucket α)}, In (moveAll S p T) j y → In S j y ∨ In T j y
  | 0, _, g => .inr g
  | p + 1, _, g => by
    rcases in_moveAll (p := p) g with g | g
    · exact .inl g
    · refine (in_move g).imp (fun g => ?_) id
      unfold Array.getD at g
      split at g
      · rename_i l; exact ⟨p, _, Array.getElem?_eq_getElem _ _ l, g⟩
      · exact g.elim

theorem add_has {t : Table α} {i j : Nat} {x y : α} (g : (t.add i x).Has j y) : (i = j ∧ x = y) ∨ t.Has j y := by
  obtain ⟨S, k⟩ := t
  refine (in_put (S := if S.size ≤ k then moveAll S S.size (mkArray (2 * S.size) .nil) else S) g).imp id fun g => ?_
  split at g
  · exact (in_moveAll g).elim id fun g => (in_new g).elim
  · exact g

theorem erase_has {t : Table α} {i j : Nat} {y : α} (g : (t.erase i).Has j y) : t.Has j y := by
  cases t with | mk S k =>
  unfold erase at g
  dsimp only at g
  by_cases h : i % S.size < S.size
  · rw [dif_pos h] at g
    cases hf : S[i % S.size].find i with
    | none => rw [hf] at g; exact g
    | some _ =>
      rw [hf] at g
      rcases in_set h g with g | g
      · exact ⟨_, _, Array.getElem?_eq_getElem _ _ h, Bucket.erase_has g⟩
      · exact g
  · rw [dif_neg h] at g; exact g

theorem empty_has {i : Nat} {x : α} : ¬(empty : Table α).Has i x := in_new

end Table
end Certify
