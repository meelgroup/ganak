-- SPDX-License-Identifier: MIT

/-
The circuit (d-DNNF): what its nodes mean, the check that ANDs share no variable and that the arcs of an OR
exclude each other, and the proof that its models can then be counted node by node.
-/
import Certify.Count
import Certify.Marks
import Certify.Packed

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

/-- Projected-out literals become free variables, so the count and the proof ignore them. -/
def dropItem (P : Nat → Bool) : Item → Item
  | .lit l => if P l.var then .lit l else .free l.var
  | x => x
def dropArc (P : Nat → Bool) (a : Arc) : Arc := a.map (dropItem P)
def dropNode (P : Nat → Bool) (n : Node) : Node := n.map (dropArc P)

/-- All of them; the nodes themselves, not a copy, if nothing is projected out. -/
def dropNodes (P : Nat → Bool) (ns : List Node) : List Node :=
  if ns.all (·.all (·.all fun | .lit l => P l.var | _ => true)) then ns else ns.map (dropNode P)

theorem map_same {α} {f : α → α} : ∀ {l : List α}, (∀ x ∈ l, f x = x) → l.map f = l
  | [], _ => rfl
  | x :: l, h => by
    rw [List.map_cons, h x (List.mem_cons_self _ _), map_same fun y hy => h y (List.mem_cons_of_mem _ hy)]

theorem dropNodes_eq (P : Nat → Bool) (ns : List Node) : dropNodes P ns = ns.map (dropNode P) := by
  unfold dropNodes
  split
  · rename_i h
    refine (map_same fun n hn => map_same fun a ha => map_same fun x hx => ?_).symm
    have := List.all_eq_true.mp (List.all_eq_true.mp (List.all_eq_true.mp h n hn) a ha) x hx
    cases x with
    | lit l => exact if_pos this
    | _ => rfl
  · rfl

/-- The variables below a node, ascending, and its count over those in `P`. -/
abbrev Info := List Nat × Nat

/-- An `Info` as it is kept for each node. -/
structure Stored where
  vars : Packed
  count : Nat

def Stored.info (s : Stored) : Info := (s.vars.list, s.count)
def Info.store (p : Info) : Stored := ⟨pack p.1, p.2⟩
theorem Info.store_info (p : Info) : (Info.store p).info = p := by
  simp only [Stored.info, Info.store, pack_list]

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

/-- What is in the first list and not in the second, if they ascend. -/
def minus (acc : List Nat) : List Nat → List Nat → List Nat
  | [], _ => acc.reverse
  | x :: v, [] => minus (x :: acc) v []
  | x :: v, y :: w =>
    if x < y then minus (x :: acc) v (y :: w)
    else if x = y then minus acc v w
    else minus acc (x :: v) w
termination_by v w => v.length + w.length

/-- The variables below an OR of arcs that agree on the projection variables below them. -/
def joinVars (P : Nat → Bool) (v w : List Nat) : Option (List Nat) :=
  if v = w then some v
  else if v.filter P = w.filter P then some (merge v ((minus [] w v).filter (!P ·)))
  else none

def checkItem (P : Nat → Bool) (infos : Array Stored) : Item → Option Info
  | .lit l => some ([l.var], 1)
  | .free v => some ([v], if P v then 2 else 1)
  | .node i => infos[i]?.map Stored.info

/-- The variables of the items, one list each, and the product of their counts. -/
def gather (P : Nat → Bool) (infos : Array Stored) : Arc → List (List Nat) → Nat → Option (List (List Nat) × Nat)
  | [], vs, c => some (vs, c)
  | x :: a, vs, c =>
    match checkItem P infos x with
    | some (v, d) => gather P infos a (v :: vs) (d * c)
    | none => none

/-- Joins the single variables that follow each other, `gather` has them in descending order. Without this,
most of the time would go into merging lists of one variable. -/
def runs : List Nat → List (List Nat) → List (List Nat)
  | r, [] => [r]
  | r, [x] :: vs => if r.head?.all (x < ·) then runs (x :: r) vs else r :: runs [x] vs
  | r, v :: vs => r :: runs v vs

def pairs : List (List Nat) → List (List Nat)
  | v :: w :: vs => merge v w :: pairs vs
  | vs => vs

def mergeAll : Nat → List (List Nat) → List Nat
  | _, [] => []
  | _, [v] => v
  | 0, vs => vs.join
  | k + 1, vs => mergeAll k (pairs vs)

def checkArc (P : Nat → Bool) (infos : Array Stored) (a : Arc) : Option Info :=
  match gather P infos a [] 1 with
  | none => none
  | some (vs, c) =>
    -- 64 rounds: more lists than fit in memory
    let v := mergeAll 64 (runs [] vs)
    if ascending v then some (v, c) else none

/-- Two arcs that cannot both be true: a projection literal of one is negated in the other. -/
def exclusive (P : Nat → Bool) (a b : Arc) : Bool :=
  a.any fun
    | .lit l => P l.var && b.contains (.lit l.neg)
    | _ => false

def checkNode (P : Nat → Bool) (infos : Array Stored) : Node → Option Info
  | [] => none
  | [a] => checkArc P infos a
  | a :: b :: n =>
    match checkArc P infos a, checkNode P infos (b :: n) with
    | some (v, c), some (w, d) =>
      match joinVars P v w with
      | some u => if (b :: n).all (exclusive P a) = true then some (u, c + d) else none
      | none => none
    | _, _ => none

def checkNodes (P : Nat → Bool) : List Node → Array Stored → Option (Array Stored)
  | [], infos => some infos
  | n :: ns, infos =>
    match checkNode P infos n with
    | some p => checkNodes P ns (infos.push (Info.store p))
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
theorem minus_mem {x : Nat} (acc v w : List Nat) (h : x ∈ acc ∨ x ∈ v) :
    x ∈ w ∨ x ∈ minus acc v w := by
  induction acc, v, w using minus.induct with
  | case1 acc w =>
    unfold minus
    exact .inr (List.mem_reverse.mpr (h.resolve_right (List.not_mem_nil x)))
  | case2 acc y v ih =>
    unfold minus
    refine ih ?_
    cases h with
    | inl h => exact .inl (List.mem_cons_of_mem _ h)
    | inr h =>
      cases List.mem_cons.mp h with
      | inl e => exact .inl (e ▸ List.mem_cons_self _ _)
      | inr h => exact .inr h
  | case3 acc y v z w hlt ih =>
    unfold minus
    rw [if_pos hlt]
    refine ih ?_
    cases h with
    | inl h => exact .inl (List.mem_cons_of_mem _ h)
    | inr h =>
      cases List.mem_cons.mp h with
      | inl e => exact .inl (e ▸ List.mem_cons_self _ _)
      | inr h => exact .inr h
  | case4 acc v y w hlt ih =>
    unfold minus
    rw [if_neg hlt, if_pos rfl]
    by_cases e : x = y
    · exact .inl (e ▸ List.mem_cons_self _ _)
    · have : x ∈ acc ∨ x ∈ v := h.imp_right fun h => (List.mem_cons.mp h).resolve_left e
      exact (ih this).imp_left (List.mem_cons_of_mem _)
  | case5 acc y v z w hlt hne ih =>
    unfold minus
    rw [if_neg hlt, if_neg hne]
    exact (ih h).imp_left (List.mem_cons_of_mem _)

theorem joinVars_ok {P : Nat → Bool} {v w u : List Nat} (h : joinVars P v w = some u) :
    v.filter P = w.filter P ∧ Perm (v.filter P) (u.filter P) ∧ (∀ x ∈ v, x ∈ u) ∧ ∀ x ∈ w, x ∈ u := by
  unfold joinVars at h
  split at h
  · rename_i e
    cases h; subst e
    exact ⟨rfl, Perm.refl _, fun _ h => h, fun _ h => h⟩
  · split at h
    · rename_i e
      cases h
      have p := merge_perm v ((minus [] w v).filter (!P ·))
      have none : ((minus [] w v).filter (!P ·)).filter P = [] := by
        apply List.eq_nil_iff_forall_not_mem.mpr
        intro x hx
        have h1 := (List.mem_filter.mp hx).2
        have h2 := (List.mem_filter.mp (List.mem_filter.mp hx).1).2
        rw [h1] at h2; cases h2
      refine ⟨e, ?_, fun x hx => (p.mem x).mp (List.mem_append_of_mem_left _ hx), fun x hx => (p.mem x).mp ?_⟩
      · have := p.filter P
        rw [List.filter_append, none, List.append_nil] at this
        exact this
      · cases hp : P x
        · cases minus_mem [] w v (.inr hx) with
          | inl h => exact List.mem_append_of_mem_left _ h
          | inr h => exact List.mem_append_of_mem_right _ (List.mem_filter.mpr ⟨h, by simp [hp]⟩)
        · have : x ∈ w.filter P := List.mem_filter.mpr ⟨hx, hp⟩
          rw [← e] at this
          exact List.mem_append_of_mem_left _ (List.mem_filter.mp this).1
    · cases h

/-- `S` is what the nodes compute, `T` the same for the circuit without projected-out literals. -/
def InfosOk (P : Nat → Bool) (S T : Sem) (infos : Array Stored) : Prop :=
  ∀ i s, infos[i]? = some s → Projects P (S i) (T i) s.info.1 s.info.2

theorem checkItem_ok {P S T infos} (h : InfosOk P S T infos) {x : Item} {p : Info}
    (e : checkItem P infos x = some p) :
    Projects P (fun σ => x.eval S σ) (fun σ => (dropItem P x).eval T σ) p.1 p.2 := by
  cases x with
  | lit l =>
    cases e
    have : (fun σ => (dropItem P (.lit l)).eval T σ) = fun σ => if P l.var then l.eval σ else true := by
      funext σ; cases hp : P l.var <;> simp [dropItem, hp, Item.eval]
    rw [this]; exact Projects.lit l
  | free v => cases e; exact Projects.free v
  | node i => obtain ⟨s, hs, rfl⟩ := Option.map_eq_some'.mp e; exact h i s hs

theorem Distinct.right {v w : List Nat} (h : Distinct (v ++ w)) : Distinct w := by
  induction v with
  | nil => exact h
  | cons x v ih => cases h with | cons _ hl => exact ih hl

theorem runs_perm (r : List Nat) (vs : List (List Nat)) : Perm (r ++ vs.join) (runs r vs).join := by
  induction r, vs using runs.induct with
  | case1 r => unfold runs; exact Perm.refl _
  | case2 r x vs h ih =>
    unfold runs; rw [if_pos h]
    refine .trans ?_ ih
    show Perm (r ++ x :: vs.join) (x :: (r ++ vs.join))
    clear ih h
    induction r with
    | nil => exact Perm.refl _
    | cons y r ih => exact .trans (.cons y ih) (.swap x y _)
  | case3 r x vs h ih =>
    unfold runs; rw [if_neg h]
    exact Perm.append_left r ih
  | case4 r v vs h ih =>
    have e : runs r (v :: vs) = r :: runs v vs := by
      cases v with
      | nil => rfl
      | cons x l => cases l with
        | nil => exact absurd rfl (h x)
        | cons _ _ => rfl
    rw [e]
    exact Perm.append_left r ih

theorem gather_distinct {P infos} : ∀ {a : Arc} {vs ws : List (List Nat)} {c d : Nat},
    gather P infos a vs c = some (ws, d) → Distinct ws.join → Distinct vs.join
  | [], _, _, _, _, e, h => by cases e; exact h
  | x :: a, vs, ws, c, d, e, h => by
    unfold gather at e
    split at e
    · exact (gather_distinct e h).right
    · cases e

theorem gather_ok {P S T infos} (h : InfosOk P S T infos) : ∀ {a : Arc} {vs ws : List (List Nat)} {c d : Nat}
    {f g : Assign → Bool}, Projects P f g vs.join c → gather P infos a vs c = some (ws, d) → Distinct ws.join →
      Projects P (fun σ => f σ && Arc.eval S σ a) (fun σ => g σ && Arc.eval T σ (dropArc P a)) ws.join d
  | [], _, _, _, _, f, g, hf, e, _ => by
    cases e
    have h1 : (fun σ => f σ && Arc.eval S σ []) = f := by funext σ; simp [Arc.eval]
    have h2 : (fun σ => g σ && Arc.eval T σ (dropArc P [])) = g := by funext σ; simp [Arc.eval, dropArc]
    rw [h1, h2]; exact hf
  | x :: a, vs, ws, c, d, f, g, hf, e, hd => by
    unfold gather at e
    split at e
    · rename_i v k hx
      have := gather_ok h ((checkItem_ok h hx).and hf (gather_distinct e hd).disjoint) e hd
      have h1 : (fun σ => f σ && Arc.eval S σ (x :: a)) =
          fun σ => (x.eval S σ && f σ) && Arc.eval S σ a := by
        funext σ
        show (f σ && (x.eval S σ && Arc.eval S σ a)) = _
        cases f σ <;> cases x.eval S σ <;> rfl
      have h2 : (fun σ => g σ && Arc.eval T σ (dropArc P (x :: a))) =
          fun σ => ((dropItem P x).eval T σ && g σ) && Arc.eval T σ (dropArc P a) := by
        funext σ
        show (g σ && ((dropItem P x).eval T σ && Arc.eval T σ (dropArc P a))) = _
        cases g σ <;> cases (dropItem P x).eval T σ <;> rfl
      rw [h1, h2]; exact this
    · cases e

theorem checkArc_ok {P S T infos} (h : InfosOk P S T infos) {a : Arc} {p : Info}
    (e : checkArc P infos a = some p) :
    Projects P (fun σ => Arc.eval S σ a) (fun σ => Arc.eval T σ (dropArc P a)) p.1 p.2 := by
  unfold checkArc at e
  split at e
  · cases e
  · rename_i vs c hg
    simp only at e
    split at e
    · rename_i hasc
      cases e
      have hp := (runs_perm [] vs).trans (mergeAll_perm 64 _)
      have := gather_ok h Projects.true_ hg ((ascending_distinct hasc).perm hp)
      simp only [Bool.true_and] at this
      exact this.perm hp
    · cases e

theorem exclusive_ok {P : Nat → Bool} {T : Sem} {a b : Arc} (h : exclusive P a b = true) (σ : Assign) :
    (Arc.eval T σ (dropArc P a) && Arc.eval T σ (dropArc P b)) = false := by
  obtain ⟨x, hx, hb⟩ := List.any_eq_true.mp h
  cases x with
  | lit l =>
    simp only [Bool.and_eq_true] at hb
    have hm : Item.lit l.neg ∈ b := by simpa using hb.2
    have h1 : Item.lit l ∈ dropArc P a :=
      List.mem_map.mpr ⟨_, hx, by simp [dropItem, hb.1]⟩
    have h2 : Item.lit l.neg ∈ dropArc P b :=
      List.mem_map.mpr ⟨_, hm, by
        have : P l.neg.var = true := hb.1
        simp [dropItem, this]⟩
    cases ha : Arc.eval T σ (dropArc P a)
    · rfl
    · cases hbe : Arc.eval T σ (dropArc P b)
      · rfl
      · have h1 : l.eval σ = true := List.all_eq_true.mp ha _ h1
        have h2 : l.neg.eval σ = true := List.all_eq_true.mp hbe _ h2
        rw [Lit.eval_neg, h1] at h2
        cases h2
  | free v => cases hb
  | node i => cases hb

theorem checkNode_ok {P S T infos} (h : InfosOk P S T infos) :
    ∀ {n : Node} {p : Info}, checkNode P infos n = some p →
      Projects P (fun σ => Node.eval S σ n) (fun σ => Node.eval T σ (dropNode P n)) p.1 p.2
  | [], p, e => by cases e
  | [a], p, e => by
    have h1 : (fun σ => Node.eval S σ [a]) = fun σ => Arc.eval S σ a := by
      funext σ; simp [Node.eval]
    have h2 : (fun σ => Node.eval T σ (dropNode P [a])) = fun σ => Arc.eval T σ (dropArc P a) := by
      funext σ; simp [Node.eval, dropNode]
    rw [h1, h2]; exact checkArc_ok h e
  | a :: b :: n, p, e => by
    unfold checkNode at e
    split at e
    · rename_i v c w d ha hn
      split at e
      · rename_i u hu
        split at e
        · rename_i hx
          cases e
          obtain ⟨hv, hp, h1, h2⟩ := joinVars_ok hu
          refine (checkArc_ok h ha).or (checkNode_ok h hn) (fun σ => ?_) hv hp h1 h2
          cases hae : Arc.eval T σ (dropArc P a)
          · rfl
          · cases hne : Node.eval T σ (dropNode P (b :: n))
            · exact hne
            · obtain ⟨d', hd', hde⟩ := List.any_eq_true.mp hne
              obtain ⟨d, hm, rfl⟩ := List.mem_map.mp hd'
              have := exclusive_ok (T := T) (List.all_eq_true.mp hx d hm) σ
              rw [hae, hde] at this
              cases this
        · cases e
      · cases e
    · cases e

def Sem.set (S : Sem) (k : Nat) (f : Assign → Bool) : Sem := fun i => if i = k then f else S i

/-- What the nodes compute, the first of them being node `k`. -/
def semFrom : List Node → Nat → Sem → Sem
  | [], _, S => S
  | n :: ns, k, S => semFrom ns (k + 1) (S.set k fun σ => Node.eval S σ n)

/-- What the circuit's nodes compute, given in an order with children first. -/
def sem (ns : List Node) : Sem := semFrom ns 0 fun _ _ => false

theorem checkNodes_ok {P} : ∀ {ns : List Node} {S T : Sem} {infos r : Array Stored}, InfosOk P S T infos →
    checkNodes P ns infos = some r →
      InfosOk P (semFrom ns infos.size S) (semFrom (ns.map (dropNode P)) infos.size T) r
  | [], _, _, _, _, h, e => by cases e; exact h
  | n :: ns, S, T, infos, r, h, e => by
    unfold checkNodes at e
    split at e
    · rename_i p hp
      have := checkNodes_ok (S := S.set infos.size fun σ => Node.eval S σ n)
        (T := T.set infos.size fun σ => Node.eval T σ (dropNode P n)) ?_ e
      · rw [Array.size_push] at this; exact this
      · intro i q hq
        rw [Array.get?_push] at hq
        by_cases hi : i = infos.size
        · rw [if_pos hi] at hq
          cases hq
          simp only [Sem.set, if_pos hi, Info.store_info]
          exact checkNode_ok h hp
        · rw [if_neg hi] at hq
          simp only [Sem.set, if_neg hi]
          exact h i q hq
    · cases e

theorem checkNodes_append (P : Nat → Bool) (ms : List Node) : ∀ (ns : List Node) (infos : Array Stored),
    checkNodes P (ns ++ ms) infos = (checkNodes P ns infos).bind (checkNodes P ms)
  | [], _ => rfl
  | n :: ns, infos => by
    rw [List.cons_append]
    unfold checkNodes
    cases checkNode P infos n with
    | none => rfl
    | some p => exact checkNodes_append P ms ns _

/-- `tell`: what is being done, how many are done, how many there are. `k`: at most that many pieces, then the rest. -/
def checkNodesIO (tell : String → Nat → Nat → IO Unit) (total : Nat) (P : Nat → Bool) :
    (k : Nat) → (ns : List Node) → (infos : Array Stored) → IO { r : Option (Array Stored) // r = checkNodes P ns infos }
  | 0, ns, infos => return ⟨checkNodes P ns infos, rfl⟩
  | k + 1, ns, infos => do
    tell "structure of the circuit, nodes" infos.size total
    match h : checkNodes P (ns.take 4096) infos with
    | none => return ⟨none, by rw [← List.take_append_drop 4096 ns, checkNodes_append, h]; rfl⟩
    | some infos' =>
      let ⟨r, e⟩ ← checkNodesIO tell total P k (ns.drop 4096) infos'
      return ⟨r, by
        have := checkNodes_append P (ns.drop 4096) (ns.take 4096) infos
        rw [List.take_append_drop, h] at this
        rw [e]; exact this.symm⟩

end Certify
