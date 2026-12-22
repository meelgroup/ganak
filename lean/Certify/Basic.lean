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

end Certify
