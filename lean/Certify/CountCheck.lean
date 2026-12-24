-- SPDX-License-Identifier: MIT

/-
The whole check of a count proof, which needs no circuit: `ganak --certify` without `--compile`.
First it takes out single solutions, then it removes the projection, if there is one.
The main theorem `checkProjCount_sound`: if `checkProjCount` gives a number, it is the projected count of the CNF.
-/
import Certify.Tree
import Certify.Solution

namespace Certify

structure CountProof where
  /-- The variables that are true, for each solution that is counted on its own. -/
  solutions : List (List Nat) := []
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

/-- With a projection that is not removed the rest can only show that nothing is left. -/
def addSolutions (plain : Bool) (solutions : Nat) : Option Nat → Option Nat
  | some k => if plain || k == 0 then some (k + solutions) else none
  | none => none

def checkProjCount (n : Nat) (P : Nat → Bool) (F : Cnf) (p : CountProof) : Option Nat :=
  match Solution.takeAll n P p.solutions F with
  | none => none
  | some F =>
    let u := unproject n P F p.hide
    addSolutions u.isSome p.solutions.length (checkCount n (u.getD F) p)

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
  · cases h
  · rename_i G hG
    rw [Solution.takeAll_ok hG]
    simp only [addSolutions] at h
    split at h
    · rename_i j hj
      split at h
      · rename_i hz
        cases h
        congr 1
        cases hu : unproject n P G p.hide with
        | some G' => rw [hu] at hj; rw [unproject_ok hu]; exact checkCount_sound hj
        | none =>
          rw [hu] at hj hz
          have hz : j = 0 := by simpa using hz
          subst hz
          exact Solution.projCount_zero (checkCount_sound hj)
      · cases h
    · cases h

end Certify
