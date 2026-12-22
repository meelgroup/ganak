import Certify.Forward

namespace Certify

theorem Sem.set_other {S : Sem} {k i : Nat} {f : Assign → Bool} (h : i ≠ k) : S.set k f i = S i := by
  simp [Sem.set, h]

theorem Sem.set_self {S : Sem} {k : Nat} {f : Assign → Bool} : S.set k f k = f := by
  simp [Sem.set]

/-- Later nodes do not change what earlier ones compute. -/
theorem semFrom_lt : ∀ {ns : List Node} {k : Nat} {S : Sem} {i : Nat}, i < k → semFrom ns k S i = S i
  | [], _, _, _, _ => rfl
  | n :: ns, k, S, i, h => by
    unfold semFrom
    rw [semFrom_lt (Nat.lt_succ_of_lt h), Sem.set_other (Nat.ne_of_lt h)]

theorem checkItem_agree {S T : Sem} {infos : Array Info} (h : ∀ i, i < infos.size → S i = T i)
    {x : Item} {p : Info} (e : checkItem infos x = some p) (σ : Assign) : x.eval S σ = x.eval T σ := by
  cases x with
  | lit l => rfl
  | free v => rfl
  | node i => exact congrFun (h i (lt_of_get e)) σ

theorem checkArc_agree {S T : Sem} {infos : Array Info} (h : ∀ i, i < infos.size → S i = T i)
    (σ : Assign) : ∀ {a : Arc} {p : Info}, checkArc infos a = some p → Arc.eval S σ a = Arc.eval T σ a
  | [], _, _ => rfl
  | x :: a, p, e => by
    unfold checkArc at e
    split at e
    · rename_i hx ha
      show (x.eval S σ && Arc.eval S σ a) = (x.eval T σ && Arc.eval T σ a)
      rw [checkItem_agree h hx, checkArc_agree h σ ha]
    · cases e

theorem checkNode_agree {S T : Sem} {infos : Array Info} (h : ∀ i, i < infos.size → S i = T i)
    (σ : Assign) : ∀ {n : Node} {p : Info}, checkNode infos n = some p → Node.eval S σ n = Node.eval T σ n
  | [], _, _ => rfl
  | [a], p, e => by
    show (Arc.eval S σ a || false) = (Arc.eval T σ a || false)
    rw [checkArc_agree h σ e]
  | a :: b :: n, p, e => by
    unfold checkNode at e
    split at e
    · rename_i ha hn
      show (Arc.eval S σ a || Node.eval S σ (b :: n)) = (Arc.eval T σ a || Node.eval T σ (b :: n))
      rw [checkArc_agree h σ ha, checkNode_agree h σ hn]
    · cases e

/-- In an accepted circuit, a node computes the OR of its arcs over what its children compute. -/
theorem semFrom_node (σ : Assign) : ∀ {ns : List Node} {S : Sem} {infos r : Array Info},
    checkNodes ns infos = some r → ∀ (i : Nat) (nd : Node), ns[i]? = some nd →
      semFrom ns infos.size S (infos.size + i) σ = Node.eval (semFrom ns infos.size S) σ nd
  | [], _, _, _, _, i, nd, h => by simp at h
  | n :: ns, S, infos, r, e, i, nd, h => by
    unfold checkNodes at e
    split at e
    · rename_i p hp
      cases i with
      | zero =>
        have hn : n = nd := by simpa using h
        subst hn
        unfold semFrom
        show semFrom ns (infos.size + 1) _ infos.size σ = _
        rw [semFrom_lt (Nat.lt_succ_self _), Sem.set_self]
        refine checkNode_agree (fun j hj => ?_) σ hp
        rw [semFrom_lt (Nat.lt_succ_of_lt hj), Sem.set_other (Nat.ne_of_lt hj)]
      | succ i =>
        have := semFrom_node σ (S := S.set infos.size fun σ => Node.eval S σ n) e i nd (by simpa using h)
        rw [Array.size_push] at this
        unfold semFrom
        rw [show infos.size + (i + 1) = infos.size + 1 + i by omega]
        exact this
    · cases e

def inRange (n : Nat) (F : Cnf) : Bool := F.all fun c => c.all fun l => l.var ≤ n

/-- The clauses get the numbers 1, 2, ... -/
def inputs (F : Cnf) : Db := ⟨none :: F.map some⟩

/-- `some c`: the circuit is equivalent to the CNF, whose model count is `c`. -/
def check (n : Nat) (F : Cnf) (nodes : Array Node) (root : Nat) (proof : List Step) : Option Nat :=
  match checkReverse n F nodes.data root with
  | none => none
  | some c => if inRange n F && runSteps n nodes (some root) proof (inputs F) then some c else none

def checkUnsat (F : Cnf) (proof : List Step) : Bool := runSteps 0 #[] none proof (inputs F)

theorem inputs_ok {τ : Assign} {F : Cnf} (h : Cnf.eval F τ = true) : DbOk τ (inputs F) := by
  intro i c hi
  have hlt := lt_of_get hi
  rw [Array.getElem?_eq_getElem _ _ hlt] at hi
  have hm : some c ∈ none :: F.map some := by
    have := Array.getElem_mem_data (inputs F) hlt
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

theorem checkUnsat_sound {F : Cnf} {proof : List Step} (h : checkUnsat F proof = true) (n : Nat) :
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
