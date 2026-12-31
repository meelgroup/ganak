-- SPDX-License-Identifier: MIT

/-
Nodes of the circuit without lists: an arc is one array of numbers. `node` says which node it is, and theorems that the functions
here give the same as those of `Words.lean`, `Circuit.lean` and `Forward.lean` for that node.
-/
import Certify.Forward
import Certify.Words

namespace Certify

/-- One arc. For each item 4 times: the code of the negated literal, the free variable plus 1/4, or the node plus 1/2. -/
abbrev Parts := Array Nat
/-- One node. -/
abbrev Flat := Array Parts

namespace Flat
open Words

def item (x : Nat) : Item := if x % 4 = 0 then .lit (codeLit (x / 4)) else if x % 4 = 1 then .free (x / 4) else .node (x / 4)

def code : Item → Nat
  | .lit l => 4 * l.neg.code
  | .free v => 4 * v + 1
  | .node i => 4 * i + 2

def arc (A : Parts) : Arc := A.data.map item
def node (N : Flat) : Node := N.data.map arc

/-- For tests. -/
def ofNode (nd : Node) : Flat := ofList (nd.map fun a => ofList (a.map code))

/-! All go over the last `k` items of an arc, or arcs of a node. -/

@[inline] def at' (A : Parts) (k : Nat) : Nat := A.getD (A.size - k) 0
@[inline] def arcAt (N : Flat) (t : Nat) : Parts := N.getD (N.size - t) #[]

def arcF (P : Nat → Bool) (R : Table Fast) (A : Parts) : (k : Nat) → Words → Nat → Option Fast
  | 0, W, c => some { vars := W, count := c }
  | k + 1, W, c =>
    let x := at' A (k + 1)
    let v := x / 4
    if x % 4 = 0 then
      let v := v / 2
      if h : v / 63 < W.size then
        let a := W[v / 63]
        let b := bit (v % 63)
        if a &&& b = 0 then arcF P R A k (W.set ⟨_, h⟩ (a ||| b)) c else none
      else none
    else if x % 4 = 1 then
      if h : v / 63 < W.size then
        let a := W[v / 63]
        let b := bit (v % 63)
        if a &&& b = 0 then arcF P R A k (W.set ⟨_, h⟩ (a ||| b)) (if P v then 2 * c else c) else none
      else none
    else match R.find v with
      | none => none
      | some f =>
        match union f.vars f.vars.size W with
        | none => none
        | some W => arcF P R A k W (f.count * c)

def exclF (P : Nat → Bool) (A B : Parts) : (fuel i j : Nat) → Bool
  | 0, _, _ => false
  | _ + 1, 0, _ => false
  | _ + 1, _ + 1, 0 => false
  | f + 1, i + 1, j + 1 =>
    let x := at' A (i + 1)
    if x % 4 = 0 then
      let y := at' B (j + 1)
      if y % 4 = 0 then
        let v := x / 4 / 2
        let w := y / 4 / 2
        if v = w then (decide (x / 4 % 2 = 0) != decide (y / 4 % 2 = 0) && P v) || exclF P A B f i j
        else if v < w then exclF P A B f i (j + 1) else exclF P A B f (i + 1) j
      else exclF P A B f (i + 1) j
    else exclF P A B f i (j + 1)

def allExcl (P : Nat → Bool) (N : Flat) (A : Parts) : (t : Nat) → Bool
  | 0 => true
  | t + 1 =>
    let B := arcAt N (t + 1)
    (exclF P A B (A.size + B.size) A.size B.size || exclusive P (arc A) (arc B)) && allExcl P N A t

def nodeF (P : Nat → Bool) (R : Table Fast) (k : Nat) (N : Flat) : (t : Nat) → Option Fast
  | 0 => none
  | 1 => let A := arcAt N 1; arcF P R A A.size (mkArray k 0) 1
  | t + 2 =>
    let A := arcAt N (t + 2)
    match arcF P R A A.size (mkArray k 0) 1, nodeF P R k N (t + 1) with
    | some f, some g =>
      if f.vars.size = g.vars.size && allExcl P N A (t + 1) then
        match join P g.vars f.vars.size f.vars with
        | some W => some { vars := W, count := f.count + g.count }
        | none => none
      else none
    | _, _ => none

def keepsF (P : Nat → Bool) (A : Parts) : (k : Nat) → Bool
  | 0 => true
  | k + 1 => let x := at' A (k + 1); (x % 4 != 0 || P (x / 4 / 2)) && keepsF P A k

def keepsAll (P : Nat → Bool) (N : Flat) : (t : Nat) → Bool
  | 0 => true
  | t + 1 => let A := arcAt N (t + 1); keepsF P A A.size && keepsAll P N t

def dropCode (P : Nat → Bool) (x : Nat) : Nat := if x % 4 = 0 && !P (x / 4 / 2) then 4 * (x / 4 / 2) + 1 else x

/-- As `dropNode`. A node that stays the same is not copied. -/
def dropF (P : Nat → Bool) (N : Flat) : Flat := if keepsAll P N N.size then N else N.map (·.map (dropCode P))

def inRangeF (n : Nat) (A : Parts) : (k : Nat) → Bool
  | 0 => true
  | k + 1 => let x := at' A (k + 1); (x % 4 != 0 || decide (x / 4 / 2 ≤ n)) && inRangeF n A k

def pushNegF (n : Nat) (A : Parts) : (k : Nat) → Codes → Codes
  | 0, C => C
  | k + 1, C =>
    let x := at' A (k + 1)
    pushNegF n A k (if x % 4 = 0 then C.push (Codes.flip (x / 4)) else if x % 4 = 1 then C else C.push (2 * (n + 1 + x / 4) + 1))

/-- As `defClause`. -/
def defClauseF (n i : Nat) (A : Parts) : Codes := pushNegF n A A.size ((Array.mkEmpty (A.size + 1)).push (2 * (n + 1 + i)))

/-! ### They give the same -/

theorem drop_succ {α} (A : Array α) (d : α) {k : Nat} (h : k + 1 ≤ A.size) :
    A.data.drop (A.size - (k + 1)) = A.getD (A.size - (k + 1)) d :: A.data.drop (A.size - k) := by
  have hi : A.size - (k + 1) < A.size := by omega
  rw [List.drop_eq_getElem_cons (l := A.data) hi, show A.size - (k + 1) + 1 = A.size - k by omega]
  congr 1
  unfold Array.getD; rw [dif_pos hi]; rfl

def view (A : Parts) (k : Nat) : Arc := (A.data.drop (A.size - k)).map item
def views (N : Flat) (t : Nat) : Node := (N.data.drop (N.size - t)).map arc

theorem view_zero (A : Parts) : view A 0 = [] := by
  unfold view; rw [Nat.sub_zero, List.drop_eq_nil_of_le (Nat.le_refl _)]; rfl
theorem view_succ (A : Parts) {k : Nat} (h : k + 1 ≤ A.size) : view A (k + 1) = item (at' A (k + 1)) :: view A k := by
  unfold view; rw [drop_succ A 0 h]; rfl
theorem view_all (A : Parts) : view A A.size = arc A := by unfold view; rw [Nat.sub_self]; rfl
theorem views_zero (N : Flat) : views N 0 = [] := by
  unfold views; rw [Nat.sub_zero, List.drop_eq_nil_of_le (Nat.le_refl _)]; rfl
theorem views_succ (N : Flat) {t : Nat} (h : t + 1 ≤ N.size) : views N (t + 1) = arc (arcAt N (t + 1)) :: views N t := by
  unfold views; rw [drop_succ N #[] h]; rfl
theorem views_all (N : Flat) : views N N.size = node N := by unfold views; rw [Nat.sub_self]; rfl

theorem item_lit {x : Nat} (h : x % 4 = 0) : item x = .lit (codeLit (x / 4)) := if_pos h
theorem item_free {x : Nat} (h : x % 4 = 1) : item x = .free (x / 4) := by
  unfold item; rw [if_neg (by omega), if_pos h]
theorem item_node {x : Nat} (h : ¬x % 4 = 0) (g : ¬x % 4 = 1) : item x = .node (x / 4) := by
  unfold item; rw [if_neg h, if_neg g]

theorem arcF_eq {P : Nat → Bool} {R : Table Fast} {A : Parts} : ∀ {k : Nat} {W : Words} {c : Nat}, k ≤ A.size →
    arcF P R A k W c = Words.arc P R (view A k) W c
  | 0, W, c, _ => by rw [view_zero]; rfl
  | k + 1, W, c, h => by
    have ih : ∀ {W c}, arcF P R A k W c = Words.arc P R (view A k) W c := arcF_eq (Nat.le_of_succ_le h)
    rw [view_succ A h]
    unfold arcF
    dsimp only
    by_cases h0 : at' A (k + 1) % 4 = 0
    · rw [if_pos h0, item_lit h0]; simp only [ih]; rfl
    · rw [if_neg h0]
      by_cases h1 : at' A (k + 1) % 4 = 1
      · rw [if_pos h1, item_free h1]; simp only [ih]; rfl
      · rw [if_neg h1, item_node h0 h1]; simp only [ih]; rfl

theorem not_lit {x : Nat} (h : ¬x % 4 = 0) : (∃ v, item x = .free v) ∨ ∃ i, item x = .node i := by
  by_cases g : x % 4 = 1
  · exact .inl ⟨_, item_free g⟩
  · exact .inr ⟨_, item_node h g⟩

theorem exclF_eq {P : Nat → Bool} {A B : Parts} : ∀ {f i j : Nat}, i ≤ A.size → j ≤ B.size →
    exclF P A B f i j = excl P f (view A i) (view B j)
  | 0, _, _, _, _ => rfl
  | f + 1, 0, j, _, _ => by rw [view_zero]; generalize view B j = b; cases j <;> cases b <;> rfl
  | f + 1, i + 1, 0, hi, _ => by rw [view_zero, view_succ A hi]; cases item (at' A (i + 1)) <;> rfl
  | f + 1, i + 1, j + 1, hi, hj => by
    have h1 := exclF_eq (P := P) (f := f) (Nat.le_of_succ_le hi) (Nat.le_of_succ_le hj)
    have h2 := exclF_eq (P := P) (f := f) (Nat.le_of_succ_le hi) hj
    have h3 := exclF_eq (P := P) (f := f) hi (Nat.le_of_succ_le hj)
    rw [view_succ B hj] at h2
    rw [view_succ A hi] at h3
    unfold exclF
    dsimp only
    rw [h1, h2, h3, view_succ A hi, view_succ B hj]
    by_cases ha : at' A (i + 1) % 4 = 0
    · rw [if_pos ha, item_lit ha]
      by_cases hb : at' B (j + 1) % 4 = 0
      · rw [if_pos hb, item_lit hb]; rfl
      · rw [if_neg hb]; rcases not_lit hb with ⟨_, e⟩ | ⟨_, e⟩ <;> rw [e] <;> rfl
    · rw [if_neg ha]; rcases not_lit ha with ⟨_, e⟩ | ⟨_, e⟩ <;> rw [e] <;> rfl

theorem arc_length (A : Parts) : (arc A).length = A.size := List.length_map _ _

theorem allExcl_eq {P : Nat → Bool} {N : Flat} {A : Parts} : ∀ {t : Nat}, t ≤ N.size →
    allExcl P N A t = (views N t).all fun b => excl P ((arc A).length + b.length) (arc A) b || exclusive P (arc A) b
  | 0, _ => by rw [views_zero]; rfl
  | t + 1, h => by
    rw [views_succ N h, List.all_cons, ← allExcl_eq (Nat.le_of_succ_le h), arc_length, arc_length]
    show ((_ || _) && _) = _
    rw [exclF_eq (Nat.le_refl _) (Nat.le_refl _), view_all, view_all]

theorem nodeF_eq {P : Nat → Bool} {R : Table Fast} {k : Nat} {N : Flat} : ∀ {t : Nat}, t ≤ N.size →
    nodeF P R k N t = Words.node P R k (views N t)
  | 0, _ => by rw [views_zero]; rfl
  | 1, h => by
    rw [views_succ N h, views_zero]
    show arcF _ _ _ _ _ _ = Words.arc _ _ _ _ _
    rw [arcF_eq (Nat.le_refl _), view_all]
  | t + 2, h => by
    have h' := Nat.le_of_succ_le h
    have ih := nodeF_eq (P := P) (R := R) (k := k) h'
    have ex := allExcl_eq (P := P) (A := arcAt N (t + 2)) h'
    rw [views_succ N h]
    unfold nodeF
    dsimp only
    rw [ih, ex, arcF_eq (Nat.le_refl _), view_all, views_succ N h']
    rfl

theorem keepsF_eq {P : Nat → Bool} {A : Parts} : ∀ {k : Nat}, k ≤ A.size → keepsF P A k = (view A k).all (keeps P)
  | 0, _ => by rw [view_zero]; rfl
  | k + 1, h => by
    unfold keepsF
    dsimp only
    rw [view_succ A h, List.all_cons, keepsF_eq (Nat.le_of_succ_le h)]
    congr 1
    by_cases h0 : at' A (k + 1) % 4 = 0
    · rw [item_lit h0, h0]; rfl
    · rw [bne_iff_ne _ _ |>.mpr h0]; rcases not_lit h0 with ⟨_, e⟩ | ⟨_, e⟩ <;> rw [e] <;> rfl

theorem keepsAll_eq {P : Nat → Bool} {N : Flat} : ∀ {t : Nat}, t ≤ N.size → keepsAll P N t = (views N t).all (·.all (keeps P))
  | 0, _ => by rw [views_zero]; rfl
  | t + 1, h => by
    unfold keepsAll
    dsimp only
    rw [views_succ N h, List.all_cons, keepsAll_eq (Nat.le_of_succ_le h), keepsF_eq (Nat.le_refl _), view_all]

theorem item_drop (P : Nat → Bool) (x : Nat) : item (dropCode P x) = dropItem P (item x) := by
  unfold dropCode
  by_cases h0 : x % 4 = 0
  · rw [item_lit h0]
    cases hp : P (x / 4 / 2)
    · rw [if_pos (by simp [h0]), item_free (by omega), show (4 * (x / 4 / 2) + 1) / 4 = x / 4 / 2 by omega]
      exact (if_neg (by show ¬P (x / 4 / 2) = true; rw [hp]; exact Bool.false_ne_true)).symm
    · rw [if_neg (by simp), item_lit h0]; exact (if_pos hp).symm
  · rw [if_neg (by simp [h0])]; rcases not_lit h0 with ⟨_, e⟩ | ⟨_, e⟩ <;> rw [e] <;> rfl

theorem dropF_eq (P : Nat → Bool) (N : Flat) : node (dropF P N) = dropNode P (node N) := by
  unfold dropF
  split
  · rename_i h
    rw [keepsAll_eq (Nat.le_refl _), views_all] at h
    rw [dropNode_fast]; exact (if_pos h).symm
  · unfold node dropNode
    rw [Array.map_data, List.map_map, List.map_map]
    refine congrArg (N.data.map ·) (funext fun A => ?_)
    show (Array.map _ A).data.map item = (A.data.map item).map (dropItem P)
    rw [Array.map_data, List.map_map, List.map_map]
    exact congrArg (A.data.map ·) (funext fun x => item_drop P x)

theorem inRangeF_eq {n : Nat} {A : Parts} : ∀ {k : Nat}, k ≤ A.size → inRangeF n A k = (view A k).all (itemInRange n)
  | 0, _ => by rw [view_zero]; rfl
  | k + 1, h => by
    unfold inRangeF
    dsimp only
    rw [view_succ A h, List.all_cons, inRangeF_eq (Nat.le_of_succ_le h)]
    congr 1
    by_cases h0 : at' A (k + 1) % 4 = 0
    · rw [item_lit h0, h0]; rfl
    · rw [bne_iff_ne _ _ |>.mpr h0]; rcases not_lit h0 with ⟨_, e⟩ | ⟨_, e⟩ <;> rw [e] <;> rfl

theorem pushNegF_eq {n : Nat} {A : Parts} : ∀ {k : Nat} {C : Codes}, k ≤ A.size → pushNegF n A k C = pushNeg n (view A k) C
  | 0, _, _ => by rw [view_zero]; rfl
  | k + 1, C, h => by
    rw [view_succ A h]
    unfold pushNegF
    dsimp only
    rw [pushNegF_eq (Nat.le_of_succ_le h)]
    by_cases h0 : at' A (k + 1) % 4 = 0
    · rw [if_pos h0, item_lit h0, Codes.flip_eq]; rfl
    · rw [if_neg h0]
      by_cases h1 : at' A (k + 1) % 4 = 1
      · rw [if_pos h1, item_free h1]; rfl
      · rw [if_neg h1, item_node h0 h1]; rfl

theorem defClauseF_eq (n i : Nat) (A : Parts) : defClauseF n i A = defClause n i (arc A) := by
  unfold defClauseF defClause; rw [pushNegF_eq (Nat.le_refl _), view_all]; rfl

theorem get_arc (N : Flat) (j : Nat) : (node N)[j]? = N[j]?.map arc := by
  unfold node; rw [List.getElem?_map, Array.getElem?_eq_data_get?, List.get?_eq_getElem?]

end Flat
end Certify
