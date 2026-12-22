import Certify.Forward

namespace Certify

def inRange (n : Nat) (F : Cnf) : Bool := F.all fun c => c.all fun l => l.var ≤ n

/-- The clauses get the numbers 1, 2, ... -/
def inputs (F : Cnf) : Db := ofList (none :: F.map some)

/-- `some c`: the circuit is equivalent to the CNF, whose model count is `c`. -/
def check (n : Nat) (F : Cnf) (nodes : Array Node) (root : Nat) (proof : List Step) : Option Nat :=
  match checkReverse n F nodes.data root with
  | none => none
  | some c => if inRange n F && runSteps n nodes (some root) proof (inputs F) (Marks.empty (2 * (n + nodes.size) + 4)) then some c else none

def checkUnsat (n : Nat) (F : Cnf) (proof : List Step) : Bool :=
  runSteps 0 #[] none proof (inputs F) (Marks.empty (2 * n + 2))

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

theorem check_forward {n F nodes root proof c} (h : check n F nodes root proof = some c)
    (σ : Assign) (e : Cnf.eval F σ = true) : sem nodes.data root σ = true := by
  unfold check at h
  split at h
  · cases h
  · rename_i d hrev
    split at h
    · rename_i hp
      simp only [Bool.and_eq_true] at hp
      cases hroot : sem nodes.data root σ
      · exfalso
        refine runSteps_ok (S := sem nodes.data) (σ := σ) ?_ ?_ (inputs_ok (ext_eval hp.1 e)) hp.2
        · intro i nd hi
          unfold checkReverse at hrev
          split at hrev
          · cases hrev
          · rename_i infos hinfos
            have hlt := lt_of_get hi
            have hl : nodes.data[i]? = some nd := by
              rw [Array.getElem?_eq_getElem _ _ hlt] at hi
              rw [List.getElem?_eq_getElem hlt, ← Array.getElem_eq_data_getElem]
              exact hi
            have := semFrom_node σ (S := fun _ _ => false) (infos := #[]) hinfos i nd hl
            simpa [sem] using this
        · intro r hr
          cases hr
          exact hroot
      · rfl
    · cases h

/-- If the checker accepts, its number is the CNF's model count. -/
theorem check_sound {n F nodes root proof c} (h : check n F nodes root proof = some c) :
    modelCount n F = c := by
  have fwd := check_forward h
  unfold check at h
  split at h
  · cases h
  · rename_i d hrev
    split at h
    · cases h; exact checkReverse_eq hrev fwd
    · cases h

/-- ... and the circuit has exactly the CNF's models. -/
theorem check_equiv {n F nodes root proof c} (h : check n F nodes root proof = some c) (σ : Assign) :
    sem nodes.data root σ = Cnf.eval F σ := by
  have fwd := check_forward h σ
  unfold check at h
  split at h
  · cases h
  · rename_i d hrev
    have rev := checkReverse_implies hrev σ
    cases a : sem nodes.data root σ <;> cases b : Cnf.eval F σ <;> simp_all

theorem checkUnsat_sound {n : Nat} {F : Cnf} {proof : List Step} (h : checkUnsat n F proof = true) :
    modelCount n F = 0 := by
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
      · intro i nd hi; exact absurd (lt_of_get hi) (Nat.not_lt_zero i)
      · intro r hr; cases hr
      · rw [hx]; exact inputs_ok e
  have : ∀ (V : List Nat) (σ : Assign), count V (Cnf.eval F) σ = 0 := by
    intro V
    induction V with
    | nil => intro σ; simp only [count, hf]; rfl
    | cons v V ih => intro σ; simp only [count, ih]
  exact this _ _

end Certify
