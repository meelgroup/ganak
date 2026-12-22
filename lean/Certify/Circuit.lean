import Certify.Count
import Certify.Marks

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

def mergeTR (acc : List Nat) : List Nat → List Nat → List Nat
  | [], w => acc.reverseAux w
  | v, [] => acc.reverseAux v
  | x :: v, y :: w => if x ≤ y then mergeTR (x :: acc) v (y :: w) else mergeTR (y :: acc) (x :: v) w
termination_by v w => v.length + w.length

theorem mergeTR_eq (v w acc : List Nat) : mergeTR acc v w = acc.reverseAux (merge v w) := by
  induction v, w using merge.induct generalizing acc with
  | case1 w => rw [mergeTR, merge]
  | case2 v h =>
    cases v with
    | nil => exact absurd rfl h
    | cons x v => rw [mergeTR, merge] <;> simp
  | case3 x v y w h ih => rw [mergeTR, merge, if_pos h, if_pos h, ih]; rfl
  | case4 x v y w h ih => rw [mergeTR, merge, if_neg h, if_neg h, ih]; rfl

def mergeFast (v w : List Nat) : List Nat := mergeTR [] v w

@[csimp] theorem merge_eq_mergeFast : @merge = @mergeFast := by
  funext v w
  exact (mergeTR_eq v w []).symm

def ascending : List Nat → Bool
  | x :: y :: l => x < y && ascending (y :: l)
  | _ => true

def checkItem (infos : Array Info) : Item → Option Info
  | .lit l => some ([l.var], 1)
  | .free v => some ([v], 2)
  | .node i => infos[i]?

/-- The variables of the items, one list each, and the product of their counts. -/
def gather (infos : Array Info) : Arc → List (List Nat) → Nat → Option (List (List Nat) × Nat)
  | [], vs, c => some (vs, c)
  | x :: a, vs, c =>
    match checkItem infos x with
    | some (v, d) => gather infos a (v :: vs) (d * c)
    | none => none

def pairs : List (List Nat) → List (List Nat)
  | v :: w :: vs => merge v w :: pairs vs
  | vs => vs

def mergeAll : Nat → List (List Nat) → List Nat
  | _, [] => []
  | _, [v] => v
  | 0, vs => vs.join
  | k + 1, vs => mergeAll k (pairs vs)

def checkArc (infos : Array Info) (a : Arc) : Option Info :=
  match gather infos a [] 1 with
  | none => none
  | some (vs, c) =>
    -- 64 rounds: more lists than fit in memory
    let v := mergeAll 64 vs
    if ascending v then some (v, c) else none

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

theorem Perm.refl : ∀ l : List Nat, Perm l l
  | [] => .nil
  | x :: l => .cons x (Perm.refl l)

theorem Perm.append_left : ∀ (u : List Nat) {v w : List Nat}, Perm v w → Perm (u ++ v) (u ++ w)
  | [], _, _, p => p
  | x :: u, _, _, p => .cons x (Perm.append_left u p)

theorem Perm.append_right (u : List Nat) {v w : List Nat} (p : Perm v w) : Perm (v ++ u) (w ++ u) := by
  induction p with
  | nil => exact Perm.refl _
  | cons x _ ih => exact .cons x ih
  | swap x y l => exact .swap x y _
  | trans _ _ ih1 ih2 => exact .trans ih1 ih2

theorem pairs_perm : ∀ vs : List (List Nat), Perm vs.join (pairs vs).join
  | [] => .nil
  | [_] => Perm.refl _
  | v :: w :: vs => by
    show Perm (v ++ (w ++ vs.join)) (merge v w ++ (pairs vs).join)
    rw [← List.append_assoc]
    exact .trans (Perm.append_right _ (merge_perm v w)) (Perm.append_left _ (pairs_perm vs))

theorem mergeAll_perm : ∀ (k : Nat) (vs : List (List Nat)), Perm vs.join (mergeAll k vs)
  | 0, [] => .nil
  | _ + 1, [] => .nil
  | 0, [v] | _ + 1, [v] => by
    show Perm (v ++ []) v
    rw [List.append_nil]; exact Perm.refl _
  | 0, _ :: _ :: _ => Perm.refl _
  | k + 1, v :: w :: vs => .trans (pairs_perm (v :: w :: vs)) (mergeAll_perm k _)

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

theorem Distinct.right {v w : List Nat} (h : Distinct (v ++ w)) : Distinct w := by
  induction v with
  | nil => exact h
  | cons x v ih => cases h with | cons _ hl => exact ih hl

theorem gather_distinct {infos} : ∀ {a : Arc} {vs ws : List (List Nat)} {c d : Nat},
    gather infos a vs c = some (ws, d) → Distinct ws.join → Distinct vs.join
  | [], _, _, _, _, e, h => by cases e; exact h
  | x :: a, vs, ws, c, d, e, h => by
    unfold gather at e
    split at e
    · exact (gather_distinct e h).right
    · cases e

theorem gather_ok {S infos} (h : InfosOk S infos) : ∀ {a : Arc} {vs ws : List (List Nat)} {c d : Nat}
    {f : Assign → Bool}, Counts f vs.join c → gather infos a vs c = some (ws, d) → Distinct ws.join →
      Counts (fun σ => f σ && Arc.eval S σ a) ws.join d
  | [], _, _, _, _, f, hf, e, _ => by
    cases e
    have : (fun σ => f σ && Arc.eval S σ []) = f := by funext σ; simp [Arc.eval]
    rw [this]; exact hf
  | x :: a, vs, ws, c, d, f, hf, e, hd => by
    unfold gather at e
    split at e
    · rename_i v k hx
      have := gather_ok h ((checkItem_ok h hx).and hf (gather_distinct e hd).disjoint) e hd
      have eq : (fun σ => f σ && Arc.eval S σ (x :: a)) =
          fun σ => (x.eval S σ && f σ) && Arc.eval S σ a := by
        funext σ
        show (f σ && (x.eval S σ && Arc.eval S σ a)) = _
        cases f σ <;> cases x.eval S σ <;> rfl
      rw [eq]; exact this
    · cases e

theorem checkArc_ok {S infos} (h : InfosOk S infos) {a : Arc} {p : Info}
    (e : checkArc infos a = some p) : Counts (fun σ => Arc.eval S σ a) p.1 p.2 := by
  unfold checkArc at e
  split at e
  · cases e
  · rename_i vs c hg
    simp only at e
    split at e
    · rename_i hasc
      cases e
      have hp := mergeAll_perm 64 vs
      have := gather_ok h Counts.true_ hg ((ascending_distinct hasc).perm hp)
      simp only [Bool.true_and] at this
      exact this.perm hp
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
