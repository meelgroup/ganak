-- SPDX-License-Identifier: MIT

/-
Rule `z` of count proofs: the constraints have no solution,
shown by clauses that follow from each other by unit propagation or from sums of parity equations, down to the empty one.
-/
import Certify.Parity
import Certify.Equation
import Certify.Forward

namespace Certify

def Form.lit? : Form → Option Lit
  | ⟨[v], flip⟩ => some ⟨v, !flip⟩
  | _ => none

def Con.clause? : Con → Option Clause
  | [] => some []
  | f :: c =>
    match f.lit?, Con.clause? c with
    | some l, some d => some (l :: d)
    | _, _ => none

/-- Clauses and equations are numbered on their own. -/
inductive RupStep where
  /-- By unit propagation. -/
  | clause (c : Clause) (hints : List Nat)
  /-- The sum of these equations: an odd number of the literals is true. -/
  | sum (c : Clause) (equations : List Nat)
  /-- A new equation, from clauses: an odd number of the literals is true. -/
  | equation (c : Clause) (hints : List Nat)

/-- Each step gets the next free number. The proof ends at the empty clause. -/
def runRup : List RupStep → Db → Array Nat → Marks → Bool
  | [], _, _, _ => false
  | .clause c hints :: ss, db, E, m =>
    match lookup db hints with
    | none => false
    | some cs =>
      match rup (assume m.clear c) cs with
      | (false, _) => false
      | (true, m) => c.isEmpty || runRup ss (db.push (some c)) E m
  | .sum c is :: ss, db, E, m =>
    Equation.sum E is 0 == some (Equation.ofClause c) && (c.isEmpty || runRup ss (db.push (some c)) E m)
  | .equation c hints :: ss, db, E, m =>
    match lookup db hints with
    | none => false
    | some cs => Equation.follows cs c && runRup ss db (E.push (Equation.ofClause c)) m

def maxVar (R : List Con) : Nat :=
  R.foldl (fun a c => c.foldl (fun a f => f.vars.foldl max a) a) 0

/-- The constraints that are clauses have no solution. Constraint `i` of `R` has number `i`. -/
def Refute.run (ss : List RupStep) (_ : List Nat) (R : List Con) : Option Nat :=
  if runRup ss (ofList (R.map Con.clause?)) #[] (Marks.empty (2 * maxVar R + 2)) then some 0 else none

theorem Form.lit?_eval {f : Form} {l : Lit} (h : f.lit? = some l) (σ : Assign) : l.eval σ = f.eval σ := by
  unfold Form.lit? at h
  split at h
  · cases h
    simp only [Form.eval, parity, Lit.eval]
    rename_i v b
    cases σ v <;> cases b <;> rfl
  · cases h

theorem Con.clause?_eval : ∀ {c : Con} {d : Clause}, c.clause? = some d → ∀ σ, Clause.eval d σ = c.eval σ
  | [], _, h, _ => by cases h; rfl
  | f :: c, d, h, σ => by
    unfold Con.clause? at h
    split at h
    · rename_i l e hl he
      cases h
      show (l.eval σ || Clause.eval e σ) = (f.eval σ || Con.eval c σ)
      rw [Form.lit?_eval hl, Con.clause?_eval he]
    · cases h

theorem runRup_ok {τ : Assign} : ∀ {ss : List RupStep} {db : Db} {E : Array Nat} {m : Marks}, DbOk τ db →
    (∀ (i e : Nat), E[i]? = some e → Equation.Holds τ e) → runRup ss db E m = true → False
  | [], _, _, _, _, _, e => by cases e
  | s :: ss, db, E, m, h, hE, e => by
    have done : ∀ {c m}, Clause.eval c τ = true → (c.isEmpty || runRup ss (db.push (some c)) E m) = true → False := by
      intro c m hc e
      cases c with
      | nil => cases hc
      | cons l c =>
        simp only [List.isEmpty_cons, Bool.false_or] at e
        exact runRup_ok (push_ok h fun d hd => by cases hd; exact hc) hE e
    cases s with
    | clause c hints =>
      unfold runRup at e
      split at e
      · cases e
      · rename_i cs hcs
        split at e
        · cases e
        · rename_i m' hrup
          exact done (rup_sound (m := m) (by rw [hrup]) (lookup_ok h hcs)) e
    | sum c is =>
      unfold runRup at e
      have ⟨a, e⟩ := (Bool.and_eq_true _ _).mp e
      have v : Equation.Holds τ (Equation.ofClause c) := Equation.sum_ok hE (eq_of_beq a) (Equation.val_zero _)
      unfold Equation.Holds at v
      rw [Equation.ofClause_val] at v
      exact done (Equation.clause_of_odd (by simpa using v)) e
    | equation c hints =>
      unfold runRup at e
      split at e
      · cases e
      · rename_i cs hcs
        have ⟨a, e⟩ := (Bool.and_eq_true _ _).mp e
        refine runRup_ok h (fun i x hx => ?_) e
        rw [Array.get?_push] at hx
        split at hx
        · cases hx
          unfold Equation.Holds
          rw [Equation.ofClause_val, Equation.follows_ok a (lookup_ok h hcs)]; rfl
        · exact hE i x hx

theorem ofList_mem {α} {l : List α} {i : Nat} {x : α} (h : (ofList l)[i]? = some x) : x ∈ l := by
  rw [ofList_eq] at h
  have hlt := lt_of_get h
  rw [Array.getElem?_eq_getElem _ _ hlt] at h
  have := Array.getElem_mem_data (⟨l⟩ : Array α) hlt
  rw [Option.some.inj h] at this
  exact this

theorem Refute.sound (ss : List RupStep) : Sound (Refute.run ss) := by
  intro V R k h _ _ σ
  unfold Refute.run at h
  split at h
  · rename_i hr
    cases h
    have : evalAll R = fun _ => false := funext fun τ => by
      cases e : evalAll R τ
      · rfl
      · refine (runRup_ok (τ := τ) (fun i c hi => ?_) (fun i e he => absurd (lt_of_get he) (Nat.not_lt_zero _)) hr).elim
        obtain ⟨d, hd, hdc⟩ := List.mem_map.mp (ofList_mem hi)
        rw [Con.clause?_eval hdc]
        exact evalAll_iff.mp e d hd
    rw [this]; exact count_const_false V σ
  · cases h

theorem evalAll_units (σ : Assign) : ∀ C : List Form, evalAll (C.map fun f => [f]) σ = C.all (·.eval σ)
  | [] => rfl
  | f :: C => by
    show (Con.eval [f] σ && evalAll (C.map _) σ) = (f.eval σ && C.all _)
    rw [evalAll_units σ C]; simp [Con.eval]

theorem eval_map_not (σ : Assign) : ∀ C : List Form, Con.eval (C.map Form.not) σ = !C.all (·.eval σ)
  | [] => rfl
  | f :: C => by
    show (f.not.eval σ || Con.eval (C.map _) σ) = !(f.eval σ && C.all _)
    rw [eval_map_not σ C, Form.eval_not]; cases f.eval σ <;> rfl

private def cls (c : List Int) : Con := c.map fun i => ⟨[i.natAbs], i < 0⟩
private def unsat : List Con := [cls [1, 2], cls [1, -2], [⟨[1, 2], false⟩], cls [-1]]

#guard Refute.run [.clause [⟨1, true⟩] [0, 1], .clause [] [4, 3]] [1, 2] unsat = some 0
#guard Refute.run [.clause [⟨1, true⟩] [0, 1]] [1, 2] unsat = none
#guard Refute.run [.clause [⟨1, true⟩] [0], .clause [] [4, 3]] [1, 2] unsat = none
#guard Refute.run [.clause [⟨1, true⟩] [0, 1], .clause [] [5, 3]] [1, 2] unsat = none
-- constraint 2 is not a clause
#guard Refute.run [.clause [] [2, 3]] [1, 2] unsat = none
#guard Refute.run [] [1, 2] unsat = none
-- 1 xor 2, 2 xor 3, 1 xor 3
private def odd : List Con := [cls [1, 2], cls [-1, -2], cls [2, 3], cls [-2, -3], cls [1, 3], cls [-1, -3]]
private def two (v w : Nat) : Clause := [⟨v, true⟩, ⟨w, true⟩]
private def three : List RupStep := [.equation (two 1 2) [0, 1], .equation (two 2 3) [2, 3], .equation (two 3 1) [4, 5]]
#guard Refute.run (three ++ [.sum [] [0, 1, 2]]) [1, 2, 3] odd = some 0
#guard Refute.run (three ++ [.sum [⟨1, true⟩, ⟨3, false⟩] [1, 0], .sum [⟨1, false⟩, ⟨3, true⟩] [0, 1], .clause [⟨1, true⟩] [4, 6],
  .clause [] [8, 7, 5]]) [1, 2, 3] odd = some 0
#guard Refute.run (three ++ [.sum [] [0, 1]]) [1, 2, 3] odd = none
#guard Refute.run (three ++ [.sum [⟨1, true⟩, ⟨3, true⟩] [0, 1]]) [1, 2, 3] odd = none
#guard Refute.run (three ++ [.sum [] [0, 1, 3]]) [1, 2, 3] odd = none
#guard Refute.run [.equation (two 1 2) [0], .sum [] [0]] [1, 2, 3] odd = none
#guard Refute.run [.equation [⟨1, true⟩, ⟨2, false⟩] [0, 1], .equation (two 1 2) [0, 1], .sum [] [0, 1]] [1, 2, 3] odd = none

end Certify
