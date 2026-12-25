-- SPDX-License-Identifier: MIT

/-
The direction "circuit implies CNF": `checkReverse` checks the structure of the circuit and that each of its
models satisfies the CNF. Without a proof this gives a lower bound of the count.
-/
import Certify.Descend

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

theorem mem_range {x n : Nat} (h : x < n) : x ∈ List.range n := by
  have key : ∀ (k : Nat) (l : List Nat), (x < k ∨ x ∈ l) → x ∈ List.range.loop k l := by
    intro k
    induction k with
    | zero => intro l h; exact h.resolve_left (Nat.not_lt_zero _)
    | succ k ih =>
      intro l h
      refine ih (k :: l) ?_
      cases h with
      | inr h => exact .inr (List.mem_cons_of_mem _ h)
      | inl h =>
        by_cases e : x = k
        · exact .inr (e ▸ List.mem_cons_self _ _)
        · exact .inl (by omega)
  exact key n [] (.inl h)

/-- A waiting clause takes up to 24 bytes at each of the `k` nodes, but every batch looks at all nodes again. -/
def batchSize (clauses k : Nat) : Nat := max (clauses / 16 + 1) (2 ^ 24 / k)

/-- Every clause is implied. The pass from the root is enough for what Ganak writes; other
circuits may need the clauses one by one, which is slow. -/
def impliesAll (n : Nat) (F : Cnf) (ns : List Node) (infos : Array Stored) (root : Nat) : Bool :=
  let Fa : Array Clause := ofList F
  let xs := (List.range F.length).filter fun x => !(match Fa[x]? with | some c => tautology c | none => false)
  let k := ns.length
  let w : Work := ⟨.empty F.length, .empty (2 * n + 2), .empty k, mkArray (n + 1) 0⟩
  let nodes := ofList ns
  batches (fun xs => if h : root < (mkArray k ([] : List Nat)).size
    then descend Fa infos nodes k ((mkArray k []).set ⟨root, h⟩ xs) w else false) (batchSize xs.length k) xs.length xs ||
    F.all (implies ns root)

theorem impliesAll_ok {P n F ns infos root} (hi : checkNodes P ns #[] = some infos)
    (h : impliesAll n F ns infos root = true) (σ : Assign) (e : sem ns root σ = true) :
    Cnf.eval F σ = true := by
  unfold impliesAll at h
  simp only [Bool.or_eq_true, ofList_eq] at h
  refine List.all_eq_true.mpr fun c hc => ?_
  cases h with
  | inr h => exact implies_ok (List.all_eq_true.mp h c hc) σ e
  | inl h =>
    obtain ⟨x, hx, hxc⟩ := List.getElem_of_mem hc
    cases ht : tautology c
    · have hFx : (⟨F⟩ : Array Clause)[x]? = some c := by
        rw [Array.getElem?_eq_getElem _ _ hx]; exact congrArg some hxc
      obtain ⟨b, hb, h⟩ := batches_ok h x (by
        rw [List.mem_filter]
        refine ⟨mem_range hx, ?_⟩
        rw [hFx]; simp only [ht]; rfl)
      split at h
      · rename_i hr
        have hk : root < ns.length := by simpa using hr
        refine descend_ok (S := sem ns) (fun i nd hnd => ?_) h root hk x
          ⟨_, Array.getElem?_set_eq _ _ _, hb⟩ e c hFx
        have hlt := lt_of_get hnd
        have hl : ns[i]? = some nd := by
          rw [Array.getElem?_eq_getElem _ _ hlt] at hnd
          rw [List.getElem?_eq_getElem hlt]; exact hnd
        have := semFrom_node σ (k := 0) (S := fun _ _ => false) (checkNodes_below hi) i nd hl
        simpa [sem] using this
      · cases h
    · exact tautology_ok ht σ

def impliesAllIO (tell : String → Nat → Nat → IO Unit) (n : Nat) (F : Cnf) (ns : List Node) (infos : Array Stored) (root : Nat) :
    IO { r : Bool // r = impliesAll n F ns infos root } := do
  let Fa : Array Clause := ofList F
  let xs := (List.range F.length).filter fun x => !(match Fa[x]? with | some c => tautology c | none => false)
  let k := ns.length
  let w : Work := ⟨.empty F.length, .empty (2 * n + 2), .empty k, mkArray (n + 1) 0⟩
  let nodes := ofList ns
  let total := xs.length
  let ⟨r, e⟩ ← batchesIO (fun left => tell "circuit against the CNF, clauses" (total - left) total) (fun xs => if h : root < (mkArray k ([] : List Nat)).size
    then descend Fa infos nodes k ((mkArray k []).set ⟨root, h⟩ xs) w else false) (batchSize xs.length k) xs.length xs
  return ⟨r || F.all (implies ns root), by rw [e]; rfl⟩

/-- The circuit's structure, its projected count, and that all its models satisfy the CNF. -/
def checkReverse (n : Nat) (P : Nat → Bool) (F : Cnf) (ns : List Node) (root : Nat) : Option Nat :=
  match checkNodes P ns #[] with
  | none => none
  | some infos =>
    match infos[root]?.map Stored.info with
    | none => none
    | some (v, c) =>
      if v.filter P = ((List.range n).map (· + 1)).filter P ∧ v.all (fun x => 0 < x && x ≤ n) = true ∧
        impliesAll n F ns infos root = true then some c else none

/-- `tell`: see `checkNodesIO`. -/
def checkReverseIO (tell : String → Nat → Nat → IO Unit) (n : Nat) (P : Nat → Bool) (F : Cnf) (ns : List Node) (root : Nat) :
    IO { r : Option Nat // r = checkReverse n P F ns root } := do
  let ⟨infos, h⟩ ← checkNodesIO tell ns.length P (ns.length / 4096 + 1) ns #[]
  match infos, h.symm with
  | none, h => return ⟨none, by unfold checkReverse; rw [h]⟩
  | some infos, h =>
    match hr : infos[root]?.map Stored.info with
    | none => return ⟨none, by unfold checkReverse; rw [h]; dsimp only; rw [hr]⟩
    | some (v, c) =>
      if hv : v.filter P = ((List.range n).map (· + 1)).filter P ∧ v.all (fun x => 0 < x && x ≤ n) = true then
        let ⟨r, e⟩ ← impliesAllIO tell n F ns infos root
        return ⟨if r then some c else none, by
          unfold checkReverse; rw [h]; dsimp only; rw [hr]; dsimp only; rw [e]
          cases hi : impliesAll n F ns infos root with
          | true => rw [if_pos rfl, if_pos ⟨hv.1, hv.2, rfl⟩]
          | false => rw [if_neg Bool.false_ne_true, if_neg fun x => Bool.false_ne_true x.2.2]⟩
      else return ⟨none, by
        unfold checkReverse; rw [h]; dsimp only; rw [hr]; dsimp only; rw [if_neg fun x => hv ⟨x.1, x.2.1⟩]⟩

/-- What the circuit computes without the literals of projected-out variables. -/
def projSem (P : Nat → Bool) (ns : List Node) : Sem := sem (ns.map (dropNode P))

theorem checkReverse_projects {n P F ns root c} (h : checkReverse n P F ns root = some c) :
    ∃ V, Projects P (sem ns root) (projSem P ns root) V c ∧
      V.filter P = ((List.range n).map (· + 1)).filter P ∧ ∀ v ∈ V, v ∈ (List.range n).map (· + 1) := by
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
        have ok := checkNodes_ok (S := fun _ _ => false) (T := fun _ _ => false) (infos := #[])
          (fun i p e => absurd (lt_of_get e) (Nat.not_lt_zero i)) hi
        obtain ⟨s, hs, hsi⟩ := Option.map_eq_some'.mp hr
        have hv := ok root s hs
        rw [hsi] at hv
        refine ⟨v, hv, hc.1, fun x hx => ?_⟩
        have := List.all_eq_true.mp hc.2.1 x hx
        simp only [Bool.and_eq_true, decide_eq_true_eq] at this
        exact List.mem_map.mpr ⟨x - 1, mem_range (by omega), by omega⟩
      · cases h

theorem checkReverse_below (Q : Nat → Bool) {n P F ns root c} (h : checkReverse n P F ns root = some c) :
    ∀ i nd, (ns.map (dropNode Q))[i]? = some nd → Below (0 + i) nd := by
  unfold checkReverse at h
  split at h
  · cases h
  · rename_i hi
    intro i nd hn
    rw [List.getElem?_map] at hn
    obtain ⟨m, hm, rfl⟩ := Option.map_eq_some'.mp hn
    exact (checkNodes_below hi i m hm).drop Q

theorem checkReverse_implies {n P F ns root c} (h : checkReverse n P F ns root = some c)
    (σ : Assign) (e : sem ns root σ = true) : Cnf.eval F σ = true := by
  unfold checkReverse at h
  split at h
  · cases h
  · rename_i hi
    split at h
    · cases h
    · split at h
      · rename_i hc
        exact impliesAll_ok hi hc.2.2 σ e
      · cases h

/-- An accepted circuit never counts too much. -/
theorem checkReverse_le {n P F ns root c} (h : checkReverse n P F ns root = some c) :
    c ≤ projCount n P F := by
  obtain ⟨V, hp, hv, hr⟩ := checkReverse_projects h
  have := hp.cnt.cnt (fun _ => false)
  rw [hv] at this
  rw [← this]
  exact count_mono (hp.to_exists hr (checkReverse_implies h)) _ _

/-- What is still missing for the exact count: every model of the CNF is one of the circuit
without the projected-out literals. That is then the CNF with these variables quantified away. -/
theorem checkReverse_exists {n P F ns root c} (h : checkReverse n P F ns root = some c)
    (fwd : ∀ σ, Cnf.eval F σ = true → projSem P ns root σ = true) (σ : Assign) :
    existsOver (((List.range n).map (· + 1)).filter (!P ·)) F.eval σ = projSem P ns root σ := by
  obtain ⟨V, hp, _, hr⟩ := checkReverse_projects h
  exact Bool.eq_iff_iff.mpr ⟨hp.of_exists fwd σ, hp.to_exists hr (checkReverse_implies h) σ⟩

theorem checkReverse_eq {n P F ns root c} (h : checkReverse n P F ns root = some c)
    (fwd : ∀ σ, Cnf.eval F σ = true → projSem P ns root σ = true) : projCount n P F = c := by
  obtain ⟨V, hp, hv, _⟩ := checkReverse_projects h
  have := hp.cnt.cnt (fun _ => false)
  rw [hv] at this
  unfold projCount
  simp only [funext (checkReverse_exists h fwd)]
  exact this

end Certify
