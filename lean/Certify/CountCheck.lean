-- SPDX-License-Identifier: MIT

/-
The whole check of a count proof, which needs no circuit: `ganak --certify` without `--compile`.
First it removes the projection, if there is one.
The main theorem `checkProjCount_sound`: if `checkProjCount` gives a number, it is the projected count of the CNF.
-/
import Certify.Tree
import Certify.Hide

namespace Certify

structure CountProof where
  hide : List Hide.Step := []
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

/-- A CNF whose model count is the projected count of `F`. -/
def unproject (n : Nat) (P : Nat → Bool) (F : Cnf) (steps : List Hide.Step) : Option Cnf :=
  if steps.isEmpty && (Hide.vars n).all P then some F else Hide.run n P F steps

def checkProjCount (n : Nat) (P : Nat → Bool) (F : Cnf) (p : CountProof) : Option Nat :=
  match unproject n P F p.hide with
  | some F => checkCount n F p
  | none => none

theorem unproject_ok {n : Nat} {P : Nat → Bool} {F F' : Cnf} {steps : List Hide.Step}
    (h : unproject n P F steps = some F') : projCount n P F = modelCount n F' := by
  unfold unproject at h
  split at h
  · rename_i hp
    cases h
    have hp := List.all_eq_true.mp ((Bool.and_eq_true _ _).mp hp).2
    show count ((Hide.vars n).filter P) (existsOver ((Hide.vars n).filter (!P ·)) F.eval) _ = _
    rw [List.filter_eq_self.mpr hp, show (Hide.vars n).filter (!P ·) = [] from
      List.filter_eq_nil.mpr fun v m => by simp [hp v m]]
    rfl
  · exact Hide.run_ok h

theorem checkProjCount_sound {n : Nat} {P : Nat → Bool} {F : Cnf} {p : CountProof} {k : Nat}
    (h : checkProjCount n P F p = some k) : projCount n P F = k := by
  unfold checkProjCount at h
  split at h
  · rename_i F' hF
    rw [unproject_ok hF]; exact checkCount_sound h
  · cases h

end Certify
