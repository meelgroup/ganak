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

/-! An arc can start from the variables of its first child instead of from none: what comes before that child is only
literals and free variables, and these can be added before or after it. -/

def arc0 (P : Nat → Bool) (R : Table Fast) (A : Parts) (n : Nat) : Option Fast := arcF P R A A.size (mkArray n 0) 1

/-- One more than the first child in the last `k` items, 0 if there is none. -/
def firstChild (A : Parts) : (k : Nat) → Nat
  | 0 => 0
  | k + 1 => let x := at' A (k + 1); if x % 4 = 0 then firstChild A k else if x % 4 = 1 then firstChild A k else x / 4 + 1

/-- `arcF` when `W` already has the first child, whose count is `fc`. -/
def arcRest (P : Nat → Bool) (R : Table Fast) (A : Parts) (fc : Nat) : (k : Nat) → Words → Nat → Option Fast
  | 0, _, _ => none
  | k + 1, W, c =>
    let x := at' A (k + 1)
    let v := x / 4
    if x % 4 = 0 then
      let v := v / 2
      if h : v / 63 < W.size then
        let a := W[v / 63]
        let b := bit (v % 63)
        if a &&& b = 0 then arcRest P R A fc k (W.set ⟨_, h⟩ (a ||| b)) c else none
      else none
    else if x % 4 = 1 then
      if h : v / 63 < W.size then
        let a := W[v / 63]
        let b := bit (v % 63)
        if a &&& b = 0 then arcRest P R A fc k (W.set ⟨_, h⟩ (a ||| b)) (if P v then 2 * c else c) else none
      else none
    else arcF P R A k W (fc * c)

def arc0Fast (P : Nat → Bool) (R : Table Fast) (A : Parts) (n : Nat) : Option Fast :=
  match firstChild A A.size with
  | 0 => arcF P R A A.size (mkArray n 0) 1
  | v + 1 =>
    match R.find v with
    | none => arcF P R A A.size (mkArray n 0) 1
    | some f => if f.vars.size = n then arcRest P R A f.count A.size f.vars 1 else arcF P R A A.size (mkArray n 0) 1

/-- Adds the bits `b` to word `q`, if none of them is in it. -/
def put (q b : Nat) (W : Words) : Option Words :=
  if h : q < W.size then if W[q] &&& b = 0 then some (W.set ⟨q, h⟩ (W[q] ||| b)) else none else none

theorem bits_or {a b c : Nat} : (a ||| b) &&& c = 0 ↔ a &&& c = 0 ∧ b &&& c = 0 := by
  have e : (a ||| b) &&& c = (a &&& c) ||| (b &&& c) := Nat.eq_of_testBit_eq fun i => by
    rw [Nat.testBit_and, Nat.testBit_or, Nat.testBit_or, Nat.testBit_and, Nat.testBit_and, Bool.and_or_distrib_right]
  rw [e]
  constructor
  · intro h
    constructor
    · refine Nat.eq_of_testBit_eq fun i => ?_
      have := congrArg (·.testBit i) h
      simp only [Nat.testBit_or, Nat.zero_testBit, Bool.or_eq_false_iff] at this
      rw [this.1, Nat.zero_testBit]
    · refine Nat.eq_of_testBit_eq fun i => ?_
      have := congrArg (·.testBit i) h
      simp only [Nat.testBit_or, Nat.zero_testBit, Bool.or_eq_false_iff] at this
      rw [this.2, Nat.zero_testBit]
  · rintro ⟨h, g⟩; rw [h, g]; rfl

theorem or_swap (a b c : Nat) : (a ||| b) ||| c = (a ||| c) ||| b := Nat.eq_of_testBit_eq fun i => by
  simp only [Nat.testBit_or]; cases a.testBit i <;> cases b.testBit i <;> cases c.testBit i <;> rfl

theorem and_swap (a b : Nat) : a &&& b = b &&& a := Nat.eq_of_testBit_eq fun i => by
  simp only [Nat.testBit_and]; exact Bool.and_comm _ _

theorem put_some {q b : Nat} {W X : Words} : put q b W = some X ↔ ∃ h : q < W.size, W[q] &&& b = 0 ∧ X = W.set ⟨q, h⟩ (W[q] ||| b) := by
  unfold put
  constructor
  · intro e
    split at e
    · rename_i h
      split at e
      · rename_i g; cases e; exact ⟨h, g, rfl⟩
      · cases e
    · cases e
  · rintro ⟨h, g, rfl⟩; rw [dif_pos h, if_pos g]

theorem set_swap {A : Words} {q p x y : Nat} (hq : q < A.size) (hp : p < A.size) (e : q ≠ p) :
    (A.set ⟨q, hq⟩ x).set ⟨p, by rw [Array.size_set]; exact hp⟩ y = (A.set ⟨p, hp⟩ y).set ⟨q, by rw [Array.size_set]; exact hq⟩ x := by
  refine Array.ext _ _ (by simp only [Array.size_set]) fun i h1 h2 => ?_
  simp only [Array.size_set] at h1
  rw [Array.getElem_set, Array.getElem_set, Array.getElem_set, Array.getElem_set]
  by_cases a : q = i
  · rw [if_pos a, if_neg (fun b => e (a.trans b.symm)), if_pos a]
  · rw [if_neg a, if_neg a]

theorem put_twice {q b p c : Nat} {W X Y : Words} (h : put q b W = some X) (g : put p c X = some Y) :
    ∃ Z, put p c W = some Z ∧ put q b Z = some Y := by
  obtain ⟨hq, hb, rfl⟩ := put_some.mp h
  obtain ⟨hp, hc, rfl⟩ := put_some.mp g
  have hp' : p < W.size := by rw [Array.size_set] at hp; exact hp
  rw [Array.getElem_set] at hc
  by_cases e : q = p
  · subst e
    rw [if_pos rfl, bits_or] at hc
    refine ⟨_, put_some.mpr ⟨hp', hc.1, rfl⟩, put_some.mpr ⟨by rw [Array.size_set]; exact hq, ?_, ?_⟩⟩
    · rw [Array.getElem_set, if_pos rfl, bits_or]; exact ⟨hb, by rw [and_swap]; exact hc.2⟩
    · rw [Array.getElem_set, Array.getElem_set, if_pos rfl, if_pos rfl, Array.set_set, Array.set_set, or_swap]
  · rw [if_neg e] at hc
    refine ⟨_, put_some.mpr ⟨hp', hc, rfl⟩, put_some.mpr ⟨by rw [Array.size_set]; exact hq, ?_, ?_⟩⟩
    · rw [Array.getElem_set, if_neg (fun h => e h.symm)]; exact hb
    · rw [Array.getElem_set, Array.getElem_set, if_neg e, if_neg (fun h => e h.symm)]
      exact set_swap hq hp' e

theorem put_comm (q b p c : Nat) (W : Words) : (put q b W).bind (put p c) = (put p c W).bind (put q b) := by
  have one : ∀ {q b p c : Nat} {Y}, (put q b W).bind (put p c) = some Y → (put p c W).bind (put q b) = some Y := fun h => by
    obtain ⟨X, a, b⟩ := Option.bind_eq_some.mp h
    obtain ⟨Z, c, d⟩ := put_twice a b
    exact Option.bind_eq_some.mpr ⟨Z, c, d⟩
  cases h : (put q b W).bind (put p c) with
  | some Y => exact (one h).symm
  | none =>
    cases g : (put p c W).bind (put q b) with
    | none => rfl
    | some Y => rw [one g] at h; cases h

theorem put_bind {α : Type} (q b : Nat) (W : Words) (f : Words → Option α) :
    (put q b W).bind f = if h : q < W.size then if W[q] &&& b = 0 then f (W.set ⟨q, h⟩ (W[q] ||| b)) else none else none := by
  unfold put
  split
  · split <;> rfl
  · rfl

theorem union_succ (B : Words) (q : Nat) (A : Words) :
    union B (q + 1) A = if B.getD q 0 = 0 then union B q A else (put q (B.getD q 0) A).bind (union B q) := by
  rw [put_bind]; rfl

theorem put_union (q b : Nat) (B : Words) : ∀ (n : Nat) (W : Words), (put q b W).bind (union B n) = (union B n W).bind (put q b)
  | 0, W => by cases h : put q b W <;> (show _ = put q b W; rw [h]; rfl)
  | n + 1, W => by
    rw [union_succ]
    by_cases z : B.getD n 0 = 0
    · rw [if_pos z, ← put_union q b B n W]
      exact congrArg _ (funext fun A => by rw [union_succ, if_pos z])
    · rw [if_neg z, show union B (n + 1) = fun A => (put n (B.getD n 0) A).bind (union B n) from
        funext fun A => by rw [union_succ, if_neg z], ← Option.bind_assoc, put_comm, Option.bind_assoc, Option.bind_assoc]
      exact congrArg _ (funext fun A => put_union q b B n A)

theorem union_none {B : Words} : ∀ {q : Nat} {A : Words}, A.size = B.size → q ≤ B.size → (∀ p, p < q → A.getD p 0 = 0) →
    (∀ p, q ≤ p → A.getD p 0 = B.getD p 0) → union B q A = some B
  | 0, A, hs, _, _, h => congrArg some (Array.ext _ _ hs fun i h1 h2 => by
      have := h i (Nat.zero_le _); rw [Words.getD_pos h1, Words.getD_pos h2] at this; exact this)
  | q + 1, A, hs, hq, z, h => by
    have hA : q < A.size := by omega
    rw [union_succ]
    split
    · rename_i b
      refine union_none hs (by omega) (fun p hp => z p (by omega)) fun p hp => ?_
      by_cases e : p = q
      · rw [e, b]; exact z q (by omega)
      · exact h p (by omega)
    · have a : A[q] = 0 := by rw [← Words.getD_pos hA]; exact z q (by omega)
      rw [put_bind, dif_pos hA, a, if_pos (Nat.zero_and _), Nat.zero_or]
      refine union_none (by rw [Array.size_set]; exact hs) (by omega) (fun p hp => ?_) fun p hp => ?_
      · rw [Words.getD_set hA, if_neg (by omega)]; exact z p (by omega)
      · rw [Words.getD_set hA]
        split
        · rename_i e; rw [e]
        · exact h p (by omega)

theorem arcRest_eq {P : Nat → Bool} {R : Table Fast} {A : Parts} {v : Nat} {f : Fast} (hf : R.find v = some f) :
    ∀ {k : Nat} {W : Words} {c : Nat}, firstChild A k = v + 1 →
      (union f.vars f.vars.size W).bind (fun X => arcRest P R A f.count k X c) = arcF P R A k W c
  | 0, _, _, h => by cases h
  | k + 1, W, c, h => by
    have lit : ∀ (u d : Nat), firstChild A k = v + 1 →
        (union f.vars f.vars.size W).bind (fun X => (put (u / 63) (bit (u % 63)) X).bind fun X => arcRest P R A f.count k X d) =
        (put (u / 63) (bit (u % 63)) W).bind fun X => arcF P R A k X d := fun u d e => by
      rw [← Option.bind_assoc, ← put_union, Option.bind_assoc]
      exact congrArg _ (funext fun X => arcRest_eq hf e)
    unfold firstChild at h
    dsimp only at h
    unfold arcRest
    conv => rhs; unfold arcF
    dsimp only
    by_cases h0 : at' A (k + 1) % 4 = 0
    · rw [if_pos h0] at h
      have := lit (at' A (k + 1) / 4 / 2) c h
      simp only [put_bind] at this
      simp only [if_pos h0]
      exact this
    · rw [if_neg h0] at h
      by_cases h1 : at' A (k + 1) % 4 = 1
      · rw [if_pos h1] at h
        have := lit (at' A (k + 1) / 4) (if P (at' A (k + 1) / 4) then 2 * c else c) h
        simp only [put_bind] at this
        simp only [if_neg h0, if_pos h1]
        exact this
      · rw [if_neg h1] at h
        have e : at' A (k + 1) / 4 = v := Nat.succ.inj h
        simp only [if_neg h0, if_neg h1, e, hf]
        cases union f.vars f.vars.size W <;> rfl

@[csimp] theorem arc0_fast : @arc0 = @arc0Fast := by
  funext P R A n
  unfold arc0 arc0Fast
  split
  · rfl
  · rename_i v e
    split
    · rfl
    · rename_i f hf
      split
      · rename_i hn
        have z : ∀ p, (mkArray n 0 : Words).getD p 0 = 0 := fun p => by
          unfold Array.getD
          split
          · exact Array.getElem_mkArray _ _ _
          · rfl
        rw [← arcRest_eq (P := P) hf e, union_none (by rw [Array.size_mkArray, hn]) (Nat.le_refl _) (fun p _ => z p) fun p hp => by
          rw [z]; unfold Array.getD; rw [dif_neg (Nat.not_lt_of_le hp)]]
        rfl
      · rfl

def nodeF (P : Nat → Bool) (R : Table Fast) (k : Nat) (N : Flat) : (t : Nat) → Option Fast
  | 0 => none
  | 1 => let A := arcAt N 1; arc0 P R A k
  | t + 2 =>
    let A := arcAt N (t + 2)
    match arc0 P R A k, nodeF P R k N (t + 1) with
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
    unfold nodeF arc0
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
