import Certify.Circuit

namespace Certify

/-- `marks` says for each node whether it is known to imply the clause. -/
def markItem (c : Clause) (marks : Array Bool) : Item → Bool
  | .lit l => c.contains l
  | .free _ => false
  | .node i => marks[i]? == some true

def markNode (c : Clause) (marks : Array Bool) (n : Node) : Bool :=
  n.all fun a => a.any (markItem c marks)

def markNodes (c : Clause) : List Node → Array Bool → Array Bool
  | [], marks => marks
  | n :: ns, marks => markNodes c ns (marks.push (markNode c marks n))

def tautology (c : Clause) : Bool := c.any fun l => c.contains l.neg

def implies (ns : List Node) (root : Nat) (c : Clause) : Bool :=
  tautology c || (markNodes c ns #[])[root]? == some true

def MarksOk (S : Sem) (c : Clause) (marks : Array Bool) : Prop :=
  ∀ i, marks[i]? = some true → ∀ σ, S i σ = true → Clause.eval c σ = true

theorem Clause.eval_of_mem {c : Clause} {l : Lit} {σ : Assign} (h : l ∈ c) (e : l.eval σ = true) :
    Clause.eval c σ = true := List.any_eq_true.mpr ⟨l, h, e⟩

theorem tautology_ok {c : Clause} (h : tautology c = true) (σ : Assign) : Clause.eval c σ = true := by
  obtain ⟨l, hl, hn⟩ := List.any_eq_true.mp h
  have hn : l.neg ∈ c := by simpa using hn
  cases e : l.eval σ
  · exact Clause.eval_of_mem hn (by rw [Lit.eval_neg, e]; rfl)
  · exact Clause.eval_of_mem hl e

theorem markNode_ok {S c marks} (h : MarksOk S c marks) {n : Node} (m : markNode c marks n = true)
    (σ : Assign) (e : Node.eval S σ n = true) : Clause.eval c σ = true := by
  obtain ⟨a, ha, hae⟩ := List.any_eq_true.mp e
  obtain ⟨x, hx, hxm⟩ := List.any_eq_true.mp (List.all_eq_true.mp m a ha)
  have hxe : x.eval S σ = true := List.all_eq_true.mp hae x hx
  cases x with
  | lit l => exact Clause.eval_of_mem (by simpa [markItem] using hxm) hxe
  | free v => cases hxm
  | node i => exact h i (by simpa [markItem] using hxm) σ hxe

theorem markNodes_ok {c : Clause} : ∀ {ns : List Node} {S : Sem} {marks : Array Bool},
    MarksOk S c marks → MarksOk (semFrom ns marks.size S) c (markNodes c ns marks)
  | [], _, _, h => h
  | n :: ns, S, marks, h => by
    have := markNodes_ok (c := c) (ns := ns) (S := S.set marks.size fun σ => Node.eval S σ n)
      (marks := marks.push (markNode c marks n)) ?_
    · rw [Array.size_push] at this; exact this
    · intro i hi σ hs
      rw [Array.get?_push] at hi
      by_cases hk : i = marks.size
      · rw [if_pos hk] at hi
        have hm : markNode c marks n = true := by simpa using hi
        exact markNode_ok h hm σ (by simpa [Sem.set, hk] using hs)
      · rw [if_neg hk] at hi
        exact h i hi σ (by simpa [Sem.set, hk] using hs)

theorem implies_ok {ns : List Node} {root : Nat} {c : Clause} (h : implies ns root c = true)
    (σ : Assign) (e : sem ns root σ = true) : Clause.eval c σ = true := by
  cases ht : tautology c
  · have hm : (markNodes c ns #[])[root]? = some true := by simpa [implies, ht] using h
    exact markNodes_ok (marks := #[]) (S := fun _ _ => false) (fun i hi => absurd (lt_of_get hi) (Nat.not_lt_zero i)) root hm σ e
  · exact tautology_ok ht σ

theorem count_mono {f g : Assign → Bool} (h : ∀ σ, f σ = true → g σ = true) :
    ∀ (V : List Nat) (σ : Assign), count V f σ ≤ count V g σ
  | [], σ => by
    have := h σ
    simp only [count]
    cases hf : f σ <;> cases hg : g σ <;> simp_all [Bool.toNat]
  | v :: V, σ => by
    simp only [count]
    exact Nat.add_le_add (count_mono h V _) (count_mono h V _)

/-- The circuit's structure, its count, and that all its models satisfy the CNF. -/
def checkReverse (n : Nat) (F : Cnf) (ns : List Node) (root : Nat) : Option Nat :=
  match checkNodes ns #[] with
  | none => none
  | some infos =>
    match infos[root]? with
    | none => none
    | some (v, c) =>
      if v = (List.range n).map (· + 1) ∧ F.all (implies ns root) = true then some c else none

/-- The number the checker accepts is the number of models of the circuit. -/
theorem checkReverse_count {n F ns root c} (h : checkReverse n F ns root = some c) :
    ∀ σ, count ((List.range n).map (· + 1)) (sem ns root) σ = c := by
  unfold checkReverse at h
  split at h
  · cases h
  · rename_i infos hi
    split at h
    · cases h
    · rename_i v d hr
      split at h
      · rename_i hc
        cases h
        have ok := checkNodes_ok (S := fun _ _ => false) (infos := #[]) (fun i p e => absurd (lt_of_get e) (Nat.not_lt_zero i)) hi
        have := (ok root _ hr).cnt
        rw [hc.1] at this
        exact this
      · cases h

theorem checkReverse_implies {n F ns root c} (h : checkReverse n F ns root = some c)
    (σ : Assign) (e : sem ns root σ = true) : Cnf.eval F σ = true := by
  unfold checkReverse at h
  split at h
  · cases h
  · split at h
    · cases h
    · split at h
      · rename_i hc
        exact List.all_eq_true.mpr fun cl hcl => implies_ok (List.all_eq_true.mp hc.2 cl hcl) σ e
      · cases h

/-- An accepted circuit never counts too much. -/
theorem checkReverse_le {n F ns root c} (h : checkReverse n F ns root = some c) :
    c ≤ modelCount n F := by
  rw [← checkReverse_count h (fun _ => false)]
  exact count_mono (checkReverse_implies h) _ _

/-- What is still missing for the exact count: every model of the CNF is one of the circuit. -/
theorem checkReverse_eq {n F ns root c} (h : checkReverse n F ns root = some c)
    (fwd : ∀ σ, Cnf.eval F σ = true → sem ns root σ = true) : modelCount n F = c := by
  have : Cnf.eval F = sem ns root := funext fun σ => by
    cases e : sem ns root σ
    · cases e' : Cnf.eval F σ
      · rfl
      · rw [fwd σ e'] at e; cases e
    · exact checkReverse_implies h σ e
  rw [modelCount, this]
  exact checkReverse_count h _

end Certify
