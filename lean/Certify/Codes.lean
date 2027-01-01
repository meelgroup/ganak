-- SPDX-License-Identifier: MIT

/-
Clauses and unit propagation without lists: a clause is one array of numbers, as a proof file has it.
-/
import Certify.Rup

namespace Certify

def codeLit (c : Nat) : Lit := ⟨c / 2, c % 2 = 0⟩

/-- A clause. For each literal the code of its negation, which is what `Marks` is asked for. -/
abbrev Codes := Array Nat

namespace Codes

def eval (A : Codes) (σ : Assign) : Bool := A.data.any fun x => (codeLit x).eval σ

/-- For messages. -/
def lits (A : Codes) : Clause := A.toList.map codeLit

def pushLits : Clause → Codes → Codes
  | [], A => A
  | l :: c, A => pushLits c (A.push l.neg.code)

def ofClause (c : Clause) : Codes := pushLits c #[]

/-- The code of the literal itself. -/
@[inline] def flip (x : Nat) : Nat := if x % 2 = 0 then x + 1 else x - 1

/-- One more than the place of the last literal before `k` that is not false, 0 if all are. -/
def lastOpen (m : Marks) (A : Codes) : (k : Nat) → Nat
  | 0 => 0
  | k + 1 => if m.has (A.getD k 0) then lastOpen m A k else k + 1

/-- Are all before `k` false, or `u`? -/
def onlyOpen (m : Marks) (A : Codes) (u : Nat) : (k : Nat) → Bool
  | 0 => true
  | k + 1 => let x := A.getD k 0; (m.has x || x == u) && onlyOpen m A u k

/-- Mark the negations of the literals before `k`. -/
def assume (A : Codes) : (k : Nat) → Marks → Marks
  | 0, m => m
  | k + 1, m => assume A k (m.set (A.getD k 0))

/-! The same without checks of the bounds, for the compiler -/

theorem getD_eq {A : Codes} {i : Nat} (h : i < A.size) : A.getD i 0 = A[i] := by unfold Array.getD; rw [dif_pos h]; rfl

def lastOpenIn (m : Marks) (A : Codes) : (k : Nat) → k ≤ A.size → Nat
  | 0, _ => 0
  | k + 1, h => if m.has (A[k]'h) then lastOpenIn m A k (Nat.le_of_succ_le h) else k + 1

theorem lastOpenIn_eq {m : Marks} {A : Codes} : ∀ {k : Nat} (h : k ≤ A.size), lastOpenIn m A k h = lastOpen m A k
  | 0, _ => rfl
  | k + 1, h => by unfold lastOpenIn lastOpen; rw [getD_eq h, lastOpenIn_eq]

def lastOpenFast (m : Marks) (A : Codes) (k : Nat) : Nat := if h : k ≤ A.size then lastOpenIn m A k h else lastOpen m A k

@[csimp] theorem lastOpen_fast : @lastOpen = @lastOpenFast := by
  funext m A k; unfold lastOpenFast; split
  · exact (lastOpenIn_eq _).symm
  · rfl

def onlyOpenIn (m : Marks) (A : Codes) (u : Nat) : (k : Nat) → k ≤ A.size → Bool
  | 0, _ => true
  | k + 1, h => let x := A[k]'h; (m.has x || x == u) && onlyOpenIn m A u k (Nat.le_of_succ_le h)

theorem onlyOpenIn_eq {m : Marks} {A : Codes} {u : Nat} : ∀ {k : Nat} (h : k ≤ A.size), onlyOpenIn m A u k h = onlyOpen m A u k
  | 0, _ => rfl
  | k + 1, h => by unfold onlyOpenIn onlyOpen; dsimp only; rw [getD_eq h, onlyOpenIn_eq]

def onlyOpenFast (m : Marks) (A : Codes) (u k : Nat) : Bool := if h : k ≤ A.size then onlyOpenIn m A u k h else onlyOpen m A u k

@[csimp] theorem onlyOpen_fast : @onlyOpen = @onlyOpenFast := by
  funext m A u k; unfold onlyOpenFast; split
  · exact (onlyOpenIn_eq _).symm
  · rfl

def assumeIn (A : Codes) : (k : Nat) → Marks → k ≤ A.size → Marks
  | 0, m, _ => m
  | k + 1, m, h => assumeIn A k (m.set (A[k]'h)) (Nat.le_of_succ_le h)

theorem assumeIn_eq {A : Codes} : ∀ {k : Nat} {m : Marks} (h : k ≤ A.size), assumeIn A k m h = assume A k m
  | 0, _, _ => rfl
  | k + 1, m, h => by unfold assumeIn assume; rw [getD_eq h, assumeIn_eq]

def assumeFast (A : Codes) (k : Nat) (m : Marks) : Marks := if h : k ≤ A.size then assumeIn A k m h else assume A k m

@[csimp] theorem assume_fast : @assume = @assumeFast := by
  funext A k m; unfold assumeFast; split
  · exact (assumeIn_eq _).symm
  · rfl

/-! ### Correctness -/

theorem codeLit_neg (l : Lit) : codeLit l.neg.code = l := by
  cases l with | mk v p =>
  cases p
  · have h1 : (2 * v + 1) / 2 = v := by omega
    have h2 : ¬(2 * v + 1) % 2 = 0 := by omega
    show (⟨(2 * v + 1) / 2, decide ((2 * v + 1) % 2 = 0)⟩ : Lit) = _
    rw [h1, decide_eq_false h2]
  · have h1 : (2 * v + 0) / 2 = v := by omega
    have h2 : (2 * v + 0) % 2 = 0 := by omega
    show (⟨(2 * v + 0) / 2, decide ((2 * v + 0) % 2 = 0)⟩ : Lit) = _
    rw [h1, decide_eq_true h2]

theorem neg_code (x : Nat) : (codeLit x).neg.code = x := by
  show 2 * (x / 2) + (!decide (x % 2 = 0)).toNat = x
  by_cases h : x % 2 = 0
  · rw [decide_eq_true h]; show 2 * (x / 2) + 0 = x; omega
  · rw [decide_eq_false h]; show 2 * (x / 2) + 1 = x; omega

theorem flip_eq (x : Nat) : flip x = (codeLit x).code := by
  show (if x % 2 = 0 then x + 1 else x - 1) = 2 * (x / 2) + (decide (x % 2 = 0)).toNat
  by_cases h : x % 2 = 0
  · rw [if_pos h, decide_eq_true h]; show x + 1 = 2 * (x / 2) + 1; omega
  · rw [if_neg h, decide_eq_false h]; show x - 1 = 2 * (x / 2) + 0; omega

theorem eval_push (A : Codes) (x : Nat) (σ : Assign) : eval (A.push x) σ = (eval A σ || (codeLit x).eval σ) := by
  unfold eval
  simp only [Array.push, List.concat_eq_append]
  induction A.data with
  | nil => exact Bool.or_false _
  | cons y l ih => rw [List.cons_append, List.any_cons, ih, List.any_cons, Bool.or_assoc]

theorem eval_pushLits (σ : Assign) : ∀ (c : Clause) (A : Codes), eval (pushLits c A) σ = (eval A σ || Clause.eval c σ)
  | [], A => (Bool.or_false _).symm
  | l :: c, A => by
    show eval (pushLits c (A.push l.neg.code)) σ = (eval A σ || (l.eval σ || Clause.eval c σ))
    rw [eval_pushLits σ c, eval_push, codeLit_neg, Bool.or_assoc]

theorem eval_ofClause (c : Clause) (σ : Assign) : eval (ofClause c) σ = Clause.eval c σ := by
  unfold ofClause; rw [eval_pushLits]; rfl

theorem eval_iff {A : Codes} {σ : Assign} : eval A σ = true ↔ ∃ i, i < A.size ∧ (codeLit (A.getD i 0)).eval σ = true := by
  constructor
  · intro h
    obtain ⟨x, hx, e⟩ := List.any_eq_true.mp h
    obtain ⟨i, hi, g⟩ := List.getElem_of_mem hx
    exact ⟨i, hi, by rw [getD_eq hi]; show (codeLit A.data[i]).eval σ = true; rw [g]; exact e⟩
  · rintro ⟨i, hi, e⟩
    rw [getD_eq hi] at e
    exact List.any_eq_true.mpr ⟨_, Array.getElem_mem_data A hi, e⟩

theorem not_has {σ : Assign} {m : Marks} (hm : AllTrue σ m) {x : Nat} (h : (codeLit x).eval σ = true) : m.has x = false := by
  cases e : m.has x
  · rfl
  · have := hm (codeLit x).neg (by rw [neg_code]; exact e)
    rw [Lit.eval_neg, h] at this; cases this

theorem onlyOpen_eq {m : Marks} {A : Codes} {u i : Nat} (hi : m.has (A.getD i 0) = false) : ∀ {k : Nat}, i < k →
    onlyOpen m A u k = true → A.getD i 0 = u
  | 0, h, _ => absurd h (Nat.not_lt_zero _)
  | k + 1, h, e => by
    unfold onlyOpen at e
    dsimp only at e
    rw [Bool.and_eq_true] at e
    by_cases q : i = k
    · subst q
      have := e.1
      rw [hi, Bool.false_or] at this
      exact (beq_iff_eq _ _).mp this
    · exact onlyOpen_eq hi (by omega) e.2

theorem open_ok {σ : Assign} {m : Marks} (hm : AllTrue σ m) {A : Codes} {i : Nat} (hi : (codeLit (A.getD i 0)).eval σ = true) :
    ∀ {k : Nat}, i < k → ∃ j, lastOpen m A k = j + 1 ∧ (onlyOpen m A (A.getD j 0) j = true → (codeLit (A.getD j 0)).eval σ = true)
  | 0, h => absurd h (Nat.not_lt_zero _)
  | k + 1, h => by
    unfold lastOpen
    cases e : m.has (A.getD k 0)
    · refine ⟨k, if_neg Bool.false_ne_true, fun o => ?_⟩
      by_cases q : i = k
      · exact q ▸ hi
      · exact onlyOpen_eq (not_has hm hi) (by omega) o ▸ hi
    · have q : i ≠ k := fun q => by rw [q] at hi; rw [not_has hm hi] at e; cases e
      rw [if_pos rfl]
      exact open_ok hm hi (by omega)

theorem set_flip {σ : Assign} {m : Marks} (hm : AllTrue σ m) {u : Nat} (h : (codeLit u).eval σ = true) : AllTrue σ (m.set (flip u)) := by
  rw [flip_eq]; exact hm.set h

theorem assume_ok {σ : Assign} {A : Codes} (h : eval A σ = false) : ∀ {k : Nat} {m : Marks}, k ≤ A.size → AllTrue σ m → AllTrue σ (assume A k m)
  | 0, _, _, hm => hm
  | k + 1, m, hk, hm => by
    refine assume_ok h (k := k) (by omega) ?_
    have : (codeLit (A.getD k 0)).eval σ = false := by
      cases e : (codeLit (A.getD k 0)).eval σ
      · rfl
      · rw [eval_iff.mpr ⟨k, by omega, e⟩] at h; cases h
    have := hm.set (u := (codeLit (A.getD k 0)).neg) (by rw [Lit.eval_neg, this]; rfl)
    rwa [neg_code] at this

end Codes
end Certify
