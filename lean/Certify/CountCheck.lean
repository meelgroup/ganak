-- SPDX-License-Identifier: MIT

/-
The whole check of a count proof, which needs no circuit: `ganak --certify` without `--compile`.
The main theorem `checkCount_sound`: if `checkCount` gives a number, it is the count of the CNF.
-/
import Certify.Tree

namespace Certify

structure CountProof where
  rewrite : Rewrite
  lemmas : List Stated
  tree : Tree

def checkCount (n : Nat) (F : Cnf) (p : CountProof) : Option Nat :=
  match Rewrite.run n F p.rewrite with
  | some R => runProof p.lemmas p.tree (upTo n) R
  | none => none

theorem checkCount_sound {n : Nat} {F : Cnf} {p : CountProof} {k : Nat}
    (h : checkCount n F p = some k) : modelCount n F = k := by
  unfold checkCount at h
  split at h
  · rename_i R hR
    obtain ⟨same, over⟩ := Rewrite.run_ok hR
    have e : F.eval = evalAll R := funext fun σ => (same σ).symm
    rw [modelCount, e]
    exact runProof_sound p.lemmas p.tree _ _ _ h (fresh_range n) over _
  · cases h

end Certify
