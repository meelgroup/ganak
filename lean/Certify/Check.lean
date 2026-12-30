-- SPDX-License-Identifier: MIT

/-
The whole check of a circuit and its proof, from Reverse.lean and Forward.lean. The main theorem
`check_sound`: if `check` gives a number, it is the count of the CNF.
-/
import Certify.Forward

namespace Certify

def inRange (n : Nat) (F : Cnf) : Bool := F.all fun c => c.all fun l => l.var ≤ n

/-- The clauses get the numbers 1, 2, ... -/
def inputs (F : Cnf) : Db := ofList (none :: F.map some)

/-- `O`: what the ORs may differ on, `P` and variables that it determines, see `Checked.ok`. -/
def checkExt (n : Nat) (P O : Nat → Bool) (F : Cnf) (nodes : Array Node) (root : Nat) (proof : List Step)
    (hints : Option (Array Stored) := none) : Option Nat :=
  match checkReverse n O F nodes.data root hints with
  | none => none
  | some c =>
    if inRange n F && runSteps n (fun i => (ofList (nodes.data.map (dropNode P)))[i]?) (some root) proof (inputs F)
      (Marks.empty (2 * (n + nodes.size) + 4)) then some c else none

/-- `some c`: without its projected-out literals the circuit is the CNF with these variables
quantified away, whose model count is `c`. -/
def check (n : Nat) (P : Nat → Bool) (F : Cnf) (nodes : Array Node) (root : Nat) (proof : List Step) : Option Nat :=
  checkExt n P P F nodes root proof

def checkUnsat (n : Nat) (F : Cnf) (proof : List Step) : Bool :=
  runSteps 0 (fun _ => none) none proof (inputs F) (Marks.empty (2 * n + 2))

theorem inputs_ok {τ : Assign} {F : Cnf} (h : Cnf.eval F τ = true) : DbOk τ (inputs F) := by
  intro i c hi
  have hdef : inputs F = ⟨none :: F.map some⟩ := ofList_eq _
  rw [hdef] at hi
  have hlt := lt_of_get hi
  rw [Array.getElem?_eq_getElem _ _ hlt] at hi
  have hm : some c ∈ none :: F.map some := by
    have := Array.getElem_mem_data (⟨none :: F.map some⟩ : Db) hlt
    rw [Option.some.inj hi] at this
    exact this
  cases List.mem_cons.mp hm with
  | inl e => cases e
  | inr m =>
    obtain ⟨d, hd, e⟩ := List.mem_map.mp m
    cases e
    exact List.all_eq_true.mp h _ hd

theorem ext_eval {n : Nat} {S : Sem} {σ : Assign} {F : Cnf} (hr : inRange n F = true)
    (h : Cnf.eval F σ = true) : Cnf.eval F (ext n S σ) = true := by
  refine List.all_eq_true.mpr fun c hc => ?_
  obtain ⟨l, hl, e⟩ := List.any_eq_true.mp (List.all_eq_true.mp h c hc)
  have hv : l.var ≤ n := by simpa using List.all_eq_true.mp (List.all_eq_true.mp hr c hc) l hl
  exact Clause.eval_of_mem hl (by simpa only [Lit.eval, ext, if_pos hv] using e)

/-- What the theorems need of an accepted circuit and proof. -/
structure Checked (n : Nat) (P O : Nat → Bool) (F : Cnf) (ns : List Node) (root c : Nat) : Prop where
  reverse : Reverse n O F ns root c
  range : inRange n F = true
  forward : ∃ proof m, runSteps n (fun i => (ns.map (dropNode P))[i]?) (some root) proof (inputs F) m = true

theorem checkExt_checked {n P O F nodes root proof c H} (h : checkExt n P O F nodes root proof H = some c) :
    Checked n P O F nodes.data root c := by
  unfold checkExt at h
  split at h
  · cases h
  · rename_i hrev
    split at h
    · rename_i hp
      cases h
      rw [Bool.and_eq_true] at hp
      refine ⟨checkReverse_ok hrev, hp.1, _, _, runSteps_mono (fun i nd hi => ?_) (fun _ h => h) hp.2⟩
      rw [ofList_eq] at hi
      have hlt := lt_of_get hi
      rw [Array.getElem?_eq_getElem _ _ hlt] at hi
      rw [List.getElem?_eq_getElem hlt]; exact hi
    · cases h

theorem Checked.models {n P O F ns root c} (h : Checked n P O F ns root c)
    (σ : Assign) (e : Cnf.eval F σ = true) : projSem P ns root σ = true := by
  obtain ⟨_, _, hp⟩ := h.forward
  cases hroot : projSem P ns root σ
  · exfalso
    refine runSteps_ok (S := projSem P ns) (σ := σ) (fun i nd hi => ?_) (fun r hr => ?_) (inputs_ok (ext_eval h.range e)) hp
    · have := semFrom_node σ (k := 0) (S := fun _ _ => false) (h.reverse.below P) i nd hi
      simpa [projSem, sem] using this
    · cases hr; exact hroot
  · rfl

/-- If the checker accepts, its number is the CNF's projected model count. -/
theorem check_sound {n P F nodes root proof c} (h : check n P F nodes root proof = some c) :
    projCount n P F = c := (checkExt_checked h).reverse.count_eq (checkExt_checked h).models

/-- ... and the circuit without its projected-out literals is what is counted. -/
theorem check_equiv {n P F nodes root proof c} (h : check n P F nodes root proof = some c) (σ : Assign) :
    projSem P nodes.data root σ = existsOver (((List.range n).map (· + 1)).filter (!P ·)) F.eval σ :=
  ((checkExt_checked h).reverse.exists_eq (checkExt_checked h).models σ).symm

theorem filter_all (V : List Nat) : V.filter (fun _ => true) = V :=
  List.filter_eq_self.mpr fun _ _ => rfl

/-- Without a projection it is the plain model count. -/
theorem projCount_all (n : Nat) (F : Cnf) : projCount n (fun _ => true) F = modelCount n F := by
  have : ((List.range n).map (· + 1)).filter (fun _ => !true) = [] :=
    List.eq_nil_iff_forall_not_mem.mpr fun x hx => by cases (List.mem_filter.mp hx).2
  unfold projCount modelCount
  simp only [filter_all, this]
  rfl

theorem checkUnsat_sound {n : Nat} {P : Nat → Bool} {F : Cnf} {proof : List Step}
    (h : checkUnsat n F proof = true) : projCount n P F = 0 := by
  have hf : ∀ σ, Cnf.eval F σ = false := fun σ => by
    cases e : Cnf.eval F σ
    · rfl
    · exfalso
      have hx : ext 0 (fun v => fun τ => τ (v + 1)) σ = σ := by
        funext v
        unfold ext
        split
        · rfl
        · rename_i hv; exact congrArg σ (by omega)
      refine runSteps_ok (S := fun v => fun τ => τ (v + 1)) (σ := σ) (n := 0) ?_ ?_ ?_ h
      · intro i nd hi; exact nomatch hi
      · intro r hr; cases hr
      · rw [hx]; exact inputs_ok e
  have hx : ∀ W, existsOver W (Cnf.eval F) = fun _ => false := fun W => funext fun σ => by
    cases e : existsOver W (Cnf.eval F) σ
    · rfl
    · obtain ⟨τ, _, ht⟩ := (existsOver_iff _ _).mp e
      rw [hf τ] at ht; cases ht
  have : ∀ (W V : List Nat) (σ : Assign), count V (existsOver W (Cnf.eval F)) σ = 0 := by
    intro W V
    rw [hx W]
    induction V with
    | nil => intro σ; rfl
    | cons v V ih => intro σ; simp only [count, ih]
  exact this _ _ _

end Certify
