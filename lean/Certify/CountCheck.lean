import Certify.Parity
import Certify.Rewrite

/-! A CNF and a counting proof give the count. -/

namespace Certify

def checkCount (n : Nat) (F : Cnf) (p : Rewrite) (t : Tree) : Option Nat :=
  match Rewrite.run n F p with
  | some R => t.run ((List.range n).map (· + 1)) R
  | none => none

theorem checkCount_sound {n : Nat} {F : Cnf} {p : Rewrite} {t : Tree} {k : Nat}
    (h : checkCount n F p t = some k) : modelCount n F = k := by
  unfold checkCount at h
  split at h
  · rename_i R hR
    obtain ⟨same, over⟩ := Rewrite.run_ok hR
    have e : F.eval = evalAll R := funext fun σ => (same σ).symm
    rw [modelCount, e]
    exact Tree.run_ok h (fresh_range n) over _
  · cases h

end Certify
