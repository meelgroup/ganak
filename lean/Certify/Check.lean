-- SPDX-License-Identifier: MIT

/-
What it means that a circuit and its proof are accepted, from Reverse.lean and Forward.lean. The main theorem
`Checked.sound`: then the number is the count of the CNF. `Stream.lean` does the check.
-/
import Certify.Forward

namespace Certify

def inRange (n : Nat) (F : Cnf) : Bool := F.all fun c => c.all fun l => l.var ≤ n

/-- The clauses get the numbers 1, 2, ... -/
def inputs (F : Cnf) : Db := ofList (none :: F.map some)

def giveAll : Nat → Cnf → Live → Live
  | _, [], db => db
  | i, c :: F, db => giveAll (i + 1) F (db.add i (.ofClause c))

/-- The same as a table. -/
def given (F : Cnf) : Live := giveAll 1 F .empty

def checkUnsat (n : Nat) (F : Cnf) (proof : List Step) : Bool :=
  runSteps 0 (fun _ => none) none proof (given F) (Marks.empty (2 * n + 2))

theorem giveAll_ok {τ : Assign} : ∀ {F : Cnf} {i : Nat} {db : Live}, Cnf.eval F τ = true → LiveOk τ db → LiveOk τ (giveAll i F db)
  | [], _, _, _, h => h
  | c :: F, _, _, e, h => by
    have e := List.all_eq_true.mp e
    exact giveAll_ok (F := F) (List.all_eq_true.mpr fun d m => e d (List.mem_cons_of_mem _ m)) (h.add ((Codes.eval_ofClause _ _).trans (e c (List.mem_cons_self _ _))))

theorem given_ok {τ : Assign} {F : Cnf} (h : Cnf.eval F τ = true) : LiveOk τ (given F) :=
  giveAll_ok h fun _ _ e => (Table.empty_has e).elim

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

/-- What the theorems need of an accepted circuit and proof. `O`: what the ORs may differ on, `P` and variables that it
determines, see `Checked.ok`. -/
structure Checked (n : Nat) (P O : Nat → Bool) (F : Cnf) (ns : List Node) (root c : Nat) : Prop where
  reverse : Reverse n O F ns root c
  range : inRange n F = true
  forward : ∃ proof m, runSteps n (fun i => (ns.map (dropNode P))[i]?) (some root) proof (given F) m = true

theorem Checked.models {n P O F ns root c} (h : Checked n P O F ns root c)
    (σ : Assign) (e : Cnf.eval F σ = true) : projSem P ns root σ = true := by
  obtain ⟨_, _, hp⟩ := h.forward
  cases hroot : projSem P ns root σ
  · exfalso
    refine runSteps_ok (S := projSem P ns) (σ := σ) (fun i nd hi => ?_) (fun r hr => ?_) (given_ok (ext_eval h.range e)) hp
    · have := semFrom_node σ (k := 0) (S := fun _ _ => false) (h.reverse.below P) i nd hi
      simpa [projSem, sem] using this
    · cases hr; exact hroot
  · rfl

/-- If the checker accepts, its number is the CNF's projected model count. -/
theorem Checked.sound {n P F ns root c} (h : Checked n P P F ns root c) : projCount n P F = c := h.reverse.count_eq h.models

/-- ... and the circuit without its projected-out literals is what is counted. -/
theorem Checked.equiv {n P F ns root c} (h : Checked n P P F ns root c) (σ : Assign) :
    projSem P ns root σ = existsOver (((List.range n).map (· + 1)).filter (!P ·)) F.eval σ :=
  (h.reverse.exists_eq h.models σ).symm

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
      · rw [hx]; exact given_ok e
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
