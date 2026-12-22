-- SPDX-License-Identifier: MIT

/-
What everything else is about: literals, clauses, CNFs, and the number of models of a CNF.
This has to be read to know what the checker promises, as all theorems are stated with it.
-/

namespace Certify

abbrev Assign := Nat → Bool

structure Lit where
  var : Nat
  pos : Bool
deriving DecidableEq, Repr

namespace Lit
def neg (l : Lit) : Lit := ⟨l.var, !l.pos⟩
def eval (l : Lit) (σ : Assign) : Bool := σ l.var == l.pos

theorem eval_neg (l : Lit) (σ : Assign) : l.neg.eval σ = !l.eval σ := by
  unfold eval neg
  cases σ l.var <;> cases l.pos <;> rfl
end Lit

abbrev Clause := List Lit
abbrev Cnf := List Clause

def Clause.eval (c : Clause) (σ : Assign) : Bool := c.any (·.eval σ)
def Cnf.eval (F : Cnf) (σ : Assign) : Bool := F.all (Clause.eval · σ)

def upd (σ : Assign) (v : Nat) (b : Bool) : Assign := fun x => if x = v then b else σ x

/-- The number of ways to set the variables `vs` that make `f` true; the others are as in `σ`. -/
def count : List Nat → (Assign → Bool) → Assign → Nat
  | [], f, σ => (f σ).toNat
  | v :: vs, f, σ => count vs f (upd σ v true) + count vs f (upd σ v false)

/-- The model count of a CNF over the variables 1..n. -/
def modelCount (n : Nat) (F : Cnf) : Nat :=
  count ((List.range n).map (· + 1)) F.eval (fun _ => false)

/-- Can the variables `vs` be set so that `f` is true? The others are as in `σ`. -/
def existsOver : List Nat → (Assign → Bool) → Assign → Bool
  | [], f, σ => f σ
  | v :: vs, f, σ => existsOver vs f (upd σ v true) || existsOver vs f (upd σ v false)

/-- The projected model count of a CNF over the variables 1..n: the number of ways to set those
in `P` that can be extended to a model. -/
def projCount (n : Nat) (P : Nat → Bool) (F : Cnf) : Nat :=
  let vs := (List.range n).map (· + 1)
  count (vs.filter P) (existsOver (vs.filter (!P ·)) F.eval) (fun _ => false)

end Certify
