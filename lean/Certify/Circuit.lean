import Certify.Count

namespace Certify

/-- Part of a conjunction. `node i` is the i-th node of the circuit. -/
inductive Item where
  | lit (l : Lit)
  | free (v : Nat)
  | node (i : Nat)
deriving DecidableEq, Repr

abbrev Arc := List Item
/-- A node is the OR of its arcs, an arc the AND of its items; an AND node has one arc. -/
abbrev Node := List Arc

/-- What each node computes. -/
abbrev Sem := Nat → Assign → Bool

def Item.eval (S : Sem) (σ : Assign) : Item → Bool
  | .lit l => l.eval σ
  | .free _ => true
  | .node i => S i σ

def Arc.eval (S : Sem) (σ : Assign) (a : Arc) : Bool := a.all (Item.eval S σ)
def Node.eval (S : Sem) (σ : Assign) (n : Node) : Bool := n.any (Arc.eval S σ)

/-- The variables below a node, ascending, and its count. -/
abbrev Info := List Nat × Nat

def merge : List Nat → List Nat → List Nat
  | [], w => w
  | v, [] => v
  | x :: v, y :: w => if x ≤ y then x :: merge v (y :: w) else y :: merge (x :: v) w
termination_by v w => v.length + w.length

def ascending : List Nat → Bool
  | x :: y :: l => x < y && ascending (y :: l)
  | _ => true

def checkItem (infos : Array Info) : Item → Option Info
  | .lit l => some ([l.var], 1)
  | .free v => some ([v], 2)
  | .node i => infos[i]?

def checkArc (infos : Array Info) : Arc → Option Info
  | [] => some ([], 1)
  | x :: a =>
    match checkItem infos x, checkArc infos a with
    | some (v, c), some (w, d) => if ascending (merge v w) then some (merge v w, c * d) else none
    | _, _ => none

/-- Two arcs that cannot both be true: a literal of one is negated in the other. -/
def exclusive (a b : Arc) : Bool :=
  a.any fun
    | .lit l => b.contains (.lit l.neg)
    | _ => false

def checkNode (infos : Array Info) : Node → Option Info
  | [] => none
  | [a] => checkArc infos a
  | a :: b :: n =>
    match checkArc infos a, checkNode infos (b :: n) with
    | some (v, c), some (w, d) =>
      if v = w ∧ (b :: n).all (exclusive a) = true then some (v, c + d) else none
    | _, _ => none

def checkNodes : List Node → Array Info → Option (Array Info)
  | [], infos => some infos
  | n :: ns, infos =>
    match checkNode infos n with
    | some p => checkNodes ns (infos.push p)
    | none => none

theorem merge_perm (v w : List Nat) : Perm (v ++ w) (merge v w) := by
  have refl : ∀ l : List Nat, Perm l l := fun l => by
    induction l with
    | nil => exact .nil
    | cons x _ ih => exact .cons x ih
  have front : ∀ (y : Nat) (v w : List Nat), Perm (v ++ y :: w) (y :: (v ++ w)) := fun y v w => by
    induction v with
    | nil => exact refl _
    | cons x _ ih => exact .trans (.cons x ih) (.swap y x _)
  induction v, w using merge.induct with
  | case1 w => rw [merge]; exact refl _
  | case2 v h => 
    cases v with
    | nil => exact absurd rfl h
    | cons x v => rw [merge, List.append_nil]; exact refl _; simp
  | case3 x v y w h ih => rw [merge, if_pos h]; exact .cons x ih
  | case4 x v y w h ih => rw [merge, if_neg h]; exact .trans (front y (x :: v) w) (.cons y ih)

theorem ascending_tail {x : Nat} {l : List Nat} (h : ascending (x :: l) = true) :
    ascending l = true := by
  cases l with
  | nil => rfl
  | cons y l => simp only [ascending, Bool.and_eq_true] at h; exact h.2

theorem ascending_lt {l : List Nat} : ∀ {x : Nat}, ascending (x :: l) = true → ∀ y ∈ l, x < y := by
  induction l with
  | nil => intro x _ y hy; cases hy
  | cons z l ih =>
    intro x h y hy
    simp only [ascending, Bool.and_eq_true, decide_eq_true_eq] at h
    cases List.mem_cons.mp hy with
    | inl e => rw [e]; exact h.1
    | inr m => exact Nat.lt_trans h.1 (ih h.2 y m)

inductive Distinct : List Nat → Prop
  | nil : Distinct []
  | cons {x : Nat} {l : List Nat} : x ∉ l → Distinct l → Distinct (x :: l)

theorem ascending_distinct : ∀ {l : List Nat}, ascending l = true → Distinct l
  | [], _ => .nil
  | _ :: _, h => .cons (fun m => Nat.lt_irrefl _ (ascending_lt h _ m)) (ascending_distinct (ascending_tail h))

theorem Distinct.perm {v w : List Nat} (p : Perm v w) : Distinct w → Distinct v := by
  induction p with
  | nil => exact id
  | cons x p ih => 
    intro h
    cases h with
    | cons hx hl => exact .cons (fun m => hx ((p.mem x).mp m)) (ih hl)
  | swap x y l =>
    intro h
    cases h with
    | cons hx h2 =>
      cases h2 with
      | cons hy hl =>
        refine .cons (fun m => ?_) (.cons (fun m => hx (List.mem_cons_of_mem _ m)) hl)
        cases List.mem_cons.mp m with
        | inl e => exact hx (e ▸ List.mem_cons_self _ _)
        | inr m => exact hy m
  | trans _ _ ih1 ih2 => exact fun h => ih1 (ih2 h)

theorem Distinct.disjoint {v w : List Nat} : Distinct (v ++ w) → ∀ x ∈ v, x ∉ w := by
  induction v with
  | nil => intro _ x hx; cases hx
  | cons y v ih =>
    intro h x hx hw
    cases h with
    | cons hy hl =>
      cases List.mem_cons.mp hx with
      | inl e => exact hy (List.mem_append_of_mem_right _ (e ▸ hw))
      | inr m => exact ih hl x m hw

/-- The recorded variables and counts are right. -/
def InfosOk (S : Sem) (infos : Array Info) : Prop :=
  ∀ i p, infos[i]? = some p → Counts (S i) p.1 p.2

theorem checkItem_ok {S infos} (h : InfosOk S infos) {x : Item} {p : Info}
    (e : checkItem infos x = some p) : Counts (fun σ => x.eval S σ) p.1 p.2 := by
  cases x with
  | lit l => cases e; exact Counts.lit l
  | free v => cases e; exact Counts.free v
  | node i => exact h i p e

theorem checkArc_ok {S infos} (h : InfosOk S infos) :
    ∀ {a : Arc} {p : Info}, checkArc infos a = some p → Counts (fun σ => Arc.eval S σ a) p.1 p.2
  | [], p, e => by cases e; exact Counts.true_
  | x :: a, p, e => by
    unfold checkArc at e
    split at e
    · rename_i v c w d hx ha
      split at e
      · rename_i hasc
        cases e
        have hd := ((ascending_distinct hasc).perm (merge_perm v w)).disjoint
        exact ((checkItem_ok h hx).and (checkArc_ok h ha) hd).perm (merge_perm v w)
      · cases e
    · cases e

theorem exclusive_ok {S : Sem} {a b : Arc} (h : exclusive a b = true) (σ : Assign) :
    (Arc.eval S σ a && Arc.eval S σ b) = false := by
  obtain ⟨x, hx, hb⟩ := List.any_eq_true.mp h
  cases x with
  | lit l =>
    have hm : Item.lit l.neg ∈ b := by simpa using hb
    cases ha : Arc.eval S σ a
    · rfl
    · cases hbe : Arc.eval S σ b
      · rfl
      · have h1 : l.eval σ = true := List.all_eq_true.mp ha _ hx
        have h2 : l.neg.eval σ = true := List.all_eq_true.mp hbe _ hm
        rw [Lit.eval_neg, h1] at h2
        cases h2
  | free v => cases hb
  | node i => cases hb

theorem checkNode_ok {S infos} (h : InfosOk S infos) :
    ∀ {n : Node} {p : Info}, checkNode infos n = some p → Counts (fun σ => Node.eval S σ n) p.1 p.2
  | [], p, e => by cases e
  | [a], p, e => by
    have : (fun σ => Node.eval S σ [a]) = fun σ => Arc.eval S σ a := by
      funext σ; simp [Node.eval]
    rw [this]; exact checkArc_ok h e
  | a :: b :: n, p, e => by
    unfold checkNode at e
    split at e
    · rename_i v c w d ha hn
      split at e
      · rename_i hc
        obtain ⟨hv, hx⟩ := hc
        cases e; subst hv
        refine (checkArc_ok h ha).or (checkNode_ok h hn) (fun σ => ?_)
        cases hae : Arc.eval S σ a
        · rfl
        · cases hne : Node.eval S σ (b :: n)
          · exact hne
          · obtain ⟨d, hd, hde⟩ := List.any_eq_true.mp hne
            have := exclusive_ok (S := S) (List.all_eq_true.mp hx d hd) σ
            rw [hae, hde] at this
            cases this
      · cases e
    · cases e

def Sem.set (S : Sem) (k : Nat) (f : Assign → Bool) : Sem := fun i => if i = k then f else S i

/-- What the nodes compute, the first of them being node `k`. -/
def semFrom : List Node → Nat → Sem → Sem
  | [], _, S => S
  | n :: ns, k, S => semFrom ns (k + 1) (S.set k fun σ => Node.eval S σ n)

/-- What the circuit's nodes compute, given in an order with children first. -/
def sem (ns : List Node) : Sem := semFrom ns 0 fun _ _ => false

theorem lt_of_get {α} {a : Array α} {i : Nat} {x : α} (h : a[i]? = some x) : i < a.size := by
  cases Nat.lt_or_ge i a.size with
  | inl h => exact h
  | inr g => rw [Array.getElem?_len_le a g] at h; cases h

theorem checkNodes_ok : ∀ {ns : List Node} {S : Sem} {infos r : Array Info}, InfosOk S infos →
    checkNodes ns infos = some r → InfosOk (semFrom ns infos.size S) r
  | [], _, _, _, h, e => by cases e; exact h
  | n :: ns, S, infos, r, h, e => by
    unfold checkNodes at e
    split at e
    · rename_i p hp
      have := checkNodes_ok (S := S.set infos.size fun σ => Node.eval S σ n) ?_ e
      · rw [Array.size_push] at this; exact this
      · intro i q hq
        rw [Array.get?_push] at hq
        by_cases hi : i = infos.size
        · rw [if_pos hi] at hq
          cases hq
          have : S.set infos.size (fun σ => Node.eval S σ n) i = fun σ => Node.eval S σ n := by
            simp [Sem.set, hi]
          rw [this]; exact checkNode_ok h hp
        · rw [if_neg hi] at hq
          have : S.set infos.size (fun σ => Node.eval S σ n) i = S i := by simp [Sem.set, hi]
          rw [this]; exact h i q hq
    · cases e

end Certify
