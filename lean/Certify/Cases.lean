import Certify.Parity
import Certify.Forward

/-! Cases given as cubes. The cases are complete if the constraints and the negated cubes are refuted. -/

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

structure RupStep where
  clause : Clause
  hints : List Nat

/-- Each step gets the next free number. The proof ends at the empty clause. -/
def runRup : List RupStep → Db → Marks → Bool
  | [], _, _ => false
  | s :: ss, db, m =>
    match lookup db s.hints with
    | none => false
    | some cs =>
      match rup (assume m.clear s.clause) cs with
      | (false, _) => false
      | (true, m) => s.clause.isEmpty || runRup ss (db.push (some s.clause)) m

def maxVar (R : List Con) : Nat :=
  R.foldl (fun a c => c.foldl (fun a f => f.vars.foldl max a) a) 0

/-- The constraints that are clauses have no solution. Constraint `i` of `R` has number `i`. -/
def Refute.run (ss : List RupStep) (_ : List Nat) (R : List Con) : Option Nat :=
  if runRup ss (ofList (R.map Con.clause?)) (Marks.empty (2 * maxVar R + 2)) then some 0 else none

/-- All of `C` is true. Constraints that share a form with `C` go, so also the negations of exclusive cubes. -/
def cubeYes (C : List Form) (R : List Con) : List Con :=
  C.map (fun f => [f]) ++ R.filter fun c => !c.any C.contains

def cubeNo (C : List Form) (R : List Con) : List Con := C.map Form.not :: R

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

theorem runRup_ok {τ : Assign} : ∀ {ss : List RupStep} {db : Db} {m : Marks}, DbOk τ db →
    runRup ss db m = true → False
  | [], _, _, _, e => by cases e
  | s :: ss, db, m, h, e => by
    unfold runRup at e
    split at e
    · cases e
    · rename_i cs hcs
      split at e
      · cases e
      · rename_i m' hrup
        have hc : Clause.eval s.clause τ = true := rup_sound (m := m) (by rw [hrup]) (lookup_ok h hcs)
        cases hs : s.clause with
        | nil => rw [hs] at hc; cases hc
        | cons l c =>
          rw [hs] at e
          simp only [List.isEmpty_cons, Bool.false_or] at e
          exact runRup_ok (push_ok h fun d hd => by cases hd; rw [← hs]; exact hc) e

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
      · refine (runRup_ok (τ := τ) (fun i c hi => ?_) hr).elim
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

theorem cubeYes_eval (C : List Form) (R : List Con) (σ : Assign) :
    evalAll (cubeYes C R) σ = (C.all (·.eval σ) && evalAll R σ) := by
  unfold cubeYes
  rw [evalAll_append, evalAll_units]
  cases hC : C.all (·.eval σ)
  · rfl
  · show evalAll _ σ = evalAll R σ
    apply Bool.eq_iff_iff.mpr
    rw [evalAll_iff, evalAll_iff]
    refine ⟨fun h c hc => ?_, fun h c hc => h c (List.mem_filter.mp hc).1⟩
    cases e : c.any C.contains
    · exact h c (List.mem_filter.mpr ⟨hc, by simp only [e]; rfl⟩)
    · obtain ⟨f, hf, hm⟩ := List.any_eq_true.mp e
      exact List.any_eq_true.mpr ⟨f, hf, List.all_eq_true.mp hC f (by simpa using hm)⟩

theorem cubeNo_eval (C : List Form) (R : List Con) (σ : Assign) :
    evalAll (cubeNo C R) σ = (!C.all (·.eval σ) && evalAll R σ) := by
  show (Con.eval (C.map Form.not) σ && evalAll R σ) = _
  rw [eval_map_not]

theorem count_cube (C : List Form) (R : List Con) (V : List Nat) (σ : Assign) :
    count V (evalAll R) σ = count V (evalAll (cubeYes C R)) σ + count V (evalAll (cubeNo C R)) σ := by
  rw [← count_or]
  · congr 1
    funext τ
    rw [cubeYes_eval, cubeNo_eval]
    cases C.all (·.eval τ) <;> simp
  · intro τ
    rw [cubeYes_eval, cubeNo_eval]
    cases C.all (·.eval τ) <;> simp

theorem cubeYes_over {C : List Form} {R : List Con} {V : List Nat} (hC : ∀ f ∈ C, ∀ v ∈ f.vars, v ∈ V)
    (h : Over V R) : Over V (cubeYes C R) := fun c hc g hg v hv => by
  cases List.mem_append.mp hc with
  | inl hc =>
    obtain ⟨f, hf, rfl⟩ := List.mem_map.mp hc
    cases List.mem_singleton.mp hg
    exact hC _ hf v hv
  | inr hc => exact h c (List.mem_filter.mp hc).1 g hg v hv

theorem cubeNo_over {C : List Form} {R : List Con} {V : List Nat} (hC : ∀ f ∈ C, ∀ v ∈ f.vars, v ∈ V)
    (h : Over V R) : Over V (cubeNo C R) := fun c hc g hg v hv => by
  cases List.mem_cons.mp hc with
  | inl hc =>
    subst hc
    obtain ⟨f, hf, rfl⟩ := List.mem_map.mp hg
    exact hC _ hf v hv
  | inr hc => exact h c hc g hg v hv

private def cls (c : List Int) : Con := c.map fun i => ⟨[i.natAbs], i < 0⟩
private def unsat : List Con := [cls [1, 2], cls [1, -2], [⟨[1, 2], false⟩], cls [-1]]

#guard Refute.run [⟨[⟨1, true⟩], [0, 1]⟩, ⟨[], [4, 3]⟩] [1, 2] unsat = some 0
#guard Refute.run [⟨[⟨1, true⟩], [0, 1]⟩] [1, 2] unsat = none
#guard Refute.run [⟨[⟨1, true⟩], [0]⟩, ⟨[], [4, 3]⟩] [1, 2] unsat = none
#guard Refute.run [⟨[⟨1, true⟩], [0, 1]⟩, ⟨[], [5, 3]⟩] [1, 2] unsat = none
-- constraint 2 is not a clause
#guard Refute.run [⟨[], [2, 3]⟩] [1, 2] unsat = none
#guard Refute.run [] [1, 2] unsat = none

end Certify
