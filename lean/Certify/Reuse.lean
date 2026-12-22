-- SPDX-License-Identifier: MIT

/-
Rule `c` of count proofs: the count is that of a lemma,
whose variables are renamed or flipped.
-/
import Certify.Cases
import Certify.Circuit
import Certify.Rewrite

namespace Certify

section SortOrd
variable {α : Type} (le : α → α → Bool)

def mergeOrd (acc : List α) : List α → List α → List α
  | [], w => acc.reverseAux w
  | v, [] => acc.reverseAux v
  | x :: v, y :: w => if le x y then mergeOrd (x :: acc) v (y :: w) else mergeOrd (y :: acc) (x :: v) w
termination_by v w => v.length + w.length

def pairsBy (acc : List (List α)) : List (List α) → List (List α)
  | v :: w :: vs => pairsBy (mergeOrd le [] v w :: acc) vs
  | [v] => acc.reverseAux [v]
  | [] => acc.reverse

def roundsBy : Nat → List (List α) → List α
  | _, [] => []
  | _, [v] => v
  | 0, vs => vs.join
  | k + 1, vs => roundsBy k (pairsBy le [] vs)

def sortOrd (l : List α) : List α := roundsBy le 64 (l.map fun x => [x])
end SortOrd

/-- Without repetitions, if they are next to each other. -/
def dropRep {α} [DecidableEq α] (acc : List α) : List α → List α
  | [] => acc.reverse
  | x :: l => if acc.head? = some x then dropRep acc l else dropRep (x :: acc) l

/-- Equality, in constant stack. -/
def sameList {α} [DecidableEq α] : List α → List α → Bool
  | [], [] => true
  | x :: v, y :: w => x = y && sameList v w
  | _, _ => false

def sortNat (v : List Nat) : List Nat := mergeAll 64 (v.map fun x => [x])

def varsLe : List Nat → List Nat → Ordering
  | [], [] => .eq
  | [], _ :: _ => .lt
  | _ :: _, [] => .gt
  | x :: v, y :: w => if x < y then .lt else if y < x then .gt else varsLe v w

def Form.cmp (f g : Form) : Ordering :=
  match varsLe f.vars g.vars with
  | .eq => if f.flip = g.flip then .eq else if g.flip then .lt else .gt
  | o => o

def Con.cmp : Con → Con → Ordering
  | [], [] => .eq
  | [], _ :: _ => .lt
  | _ :: _, [] => .gt
  | f :: c, g :: d =>
    match f.cmp g with
    | .eq => Con.cmp c d
    | o => o

def Con.ordered (c : Con) : Con :=
  dropRep [] (sortOrd (fun f g => f.cmp g != .gt) (c.map fun f => ⟨sortNat f.vars, f.flip⟩))

/-- The same for problems that differ only in the order of constraints, forms and variables, or in repetitions. -/
def canon (R : List Con) : List Con :=
  dropRep [] (sortOrd (fun c d => c.cmp d != .gt) (R.map Con.ordered))

/-- The constraints `cons` over the variables 1..size have `cnt` solutions. -/
structure Lemma where
  size : Nat
  cons : List Con
  cnt : Nat

def upTo (n : Nat) : List Nat := (List.range n).map (· + 1)

/-- Variable `v` of the lemma becomes this literal. -/
def image (a : Array Lit) (v : Nat) : Lit := a.getD (v - 1) ⟨0, true⟩

def Form.rename (a : Array Lit) (f : Form) : Form :=
  ⟨f.vars.map fun v => (image a v).var, xor (parity (fun v => !(image a v).pos) f.vars) f.flip⟩

def useLemma (E : Array Lemma) (j : Nat) (images : List Lit) (V : List Nat) (R : List Con) : Option Nat :=
  match E[j]? with
  | none => none
  | some L =>
    let a := ofList images
    if sameList (sortNat ((upTo L.size).map fun v => (image a v).var)) (sortNat V) &&
        sameList (canon (L.cons.map (·.map (Form.rename a)))) (canon R) then some L.cnt else none

/-! ### Sorting keeps the meaning -/

theorem mem_reverseAux {β} {x : β} (a b : List β) : x ∈ a.reverseAux b ↔ x ∈ a ∨ x ∈ b := by
  rw [List.reverseAux_eq, List.mem_append, List.mem_reverse]

theorem mem_mergeOrd {β} {x : β} (le : β → β → Bool) (acc v w : List β) :
    x ∈ mergeOrd le acc v w ↔ x ∈ acc ∨ x ∈ v ∨ x ∈ w := by
  induction acc, v, w using mergeOrd.induct (le := le) with
  | case1 acc w => unfold mergeOrd; simp [mem_reverseAux]
  | case2 acc v h =>
    cases v with
    | nil => exact absurd rfl h
    | cons y v => unfold mergeOrd; simp [mem_reverseAux]
  | case3 acc y v z w h ih =>
    unfold mergeOrd; rw [if_pos h, ih]; simp only [List.mem_cons]
    constructor
    · rintro ((h | h) | h | h | h) <;> simp [h]
    · rintro (h | (h | h) | h | h) <;> simp [h]
  | case4 acc y v z w h ih =>
    unfold mergeOrd; rw [if_neg h, ih]; simp only [List.mem_cons]
    constructor
    · rintro ((h | h) | (h | h) | h) <;> simp [h]
    · rintro (h | (h | h) | h | h) <;> simp [h]

theorem mem_pairsBy {β} {x : β} (le : β → β → Bool) : ∀ (vs acc : List (List β)),
    x ∈ (pairsBy le acc vs).join ↔ x ∈ acc.join ∨ x ∈ vs.join
  | [], acc => by unfold pairsBy; simp
  | [v], acc => by
    unfold pairsBy
    simp only [List.mem_join, mem_reverseAux]
    constructor
    · rintro ⟨l, h | h, hx⟩
      · exact .inl ⟨l, h, hx⟩
      · exact .inr ⟨l, h, hx⟩
    · rintro (⟨l, h, hx⟩ | ⟨l, h, hx⟩)
      · exact ⟨l, .inl h, hx⟩
      · exact ⟨l, .inr h, hx⟩
  | v :: w :: vs, acc => by
    unfold pairsBy
    rw [mem_pairsBy le vs]
    simp only [List.join_cons, List.mem_append, mem_mergeOrd, List.not_mem_nil, false_or]
    constructor
    · rintro (((h | h) | h) | h) <;> simp [h]
    · rintro (h | h | h | h) <;> simp [h]

theorem mem_roundsBy {β} {x : β} (le : β → β → Bool) : ∀ (k : Nat) (vs : List (List β)),
    x ∈ roundsBy le k vs ↔ x ∈ vs.join
  | 0, [] | _ + 1, [] => by simp [roundsBy]
  | 0, [v] | _ + 1, [v] => by simp [roundsBy]
  | 0, _ :: _ :: _ => Iff.rfl
  | k + 1, v :: w :: vs => by
    show x ∈ roundsBy le k (pairsBy le [] (v :: w :: vs)) ↔ _
    rw [mem_roundsBy le k, mem_pairsBy]; simp

theorem join_single {β} : ∀ l : List β, (l.map fun x => [x]).join = l
  | [] => rfl
  | x :: l => congrArg (x :: ·) (join_single l)

theorem mem_sortOrd {β} {x : β} (le : β → β → Bool) (l : List β) : x ∈ sortOrd le l ↔ x ∈ l := by
  unfold sortOrd; rw [mem_roundsBy, join_single]

theorem mem_dropRep {β} [DecidableEq β] {x : β} : ∀ (l acc : List β), x ∈ dropRep acc l ↔ x ∈ acc ∨ x ∈ l
  | [], acc => by simp [dropRep]
  | y :: l, acc => by
    unfold dropRep
    split
    · rename_i h
      have hy : y ∈ acc := by
        cases acc with
        | nil => cases h
        | cons z acc => cases h; exact List.mem_cons_self _ _
      rw [mem_dropRep l acc, List.mem_cons]
      constructor
      · rintro (h | h) <;> simp [h]
      · rintro (h | h | h)
        · exact .inl h
        · exact .inl (h ▸ hy)
        · exact .inr h
    · rw [mem_dropRep l (y :: acc), List.mem_cons, List.mem_cons]
      constructor
      · rintro ((h | h) | h) <;> simp [h]
      · rintro (h | h | h) <;> simp [h]

theorem sameList_eq {β} [DecidableEq β] : ∀ {v w : List β}, sameList v w = true → v = w
  | [], [], _ => rfl
  | [], _ :: _, h | _ :: _, [], h => by cases h
  | x :: v, y :: w, h => by
    simp only [sameList, Bool.and_eq_true, decide_eq_true_eq] at h
    rw [h.1, sameList_eq h.2]

theorem sortNat_perm (v : List Nat) : Perm v (sortNat v) := by
  have := mergeAll_perm 64 (v.map fun x => [x])
  rw [join_single] at this; exact this

theorem parity_perm {v w : List Nat} (p : Perm v w) (σ : Assign) : parity σ v = parity σ w := by
  induction p with
  | nil => rfl
  | cons x _ ih => simp only [parity, ih]
  | swap x y l => simp only [parity]; cases σ x <;> cases σ y <;> cases parity σ l <;> rfl
  | trans _ _ h1 h2 => exact h1.trans h2

theorem Con.eval_ordered (c : Con) (σ : Assign) : c.ordered.eval σ = c.eval σ := by
  have key : ∀ f : Form, Form.eval ⟨sortNat f.vars, f.flip⟩ σ = f.eval σ := fun f => by
    unfold Form.eval; rw [← parity_perm (sortNat_perm f.vars)]
  apply Bool.eq_iff_iff.mpr
  unfold Con.eval
  rw [List.any_eq_true, List.any_eq_true]
  constructor
  · rintro ⟨g, hg, e⟩
    rw [Con.ordered, mem_dropRep, mem_sortOrd] at hg
    obtain ⟨f, hf, rfl⟩ := List.mem_map.mp (hg.resolve_left (List.not_mem_nil g))
    exact ⟨f, hf, (key f).symm.trans e⟩
  · rintro ⟨f, hf, e⟩
    refine ⟨⟨sortNat f.vars, f.flip⟩, ?_, (key f).trans e⟩
    rw [Con.ordered, mem_dropRep, mem_sortOrd]
    exact .inr (List.mem_map.mpr ⟨f, hf, rfl⟩)

theorem eval_canon (R : List Con) (σ : Assign) : evalAll (canon R) σ = evalAll R σ := by
  apply Bool.eq_iff_iff.mpr
  rw [evalAll_iff, evalAll_iff]
  constructor
  · intro h c hc
    rw [← Con.eval_ordered]
    refine h _ ?_
    rw [canon, mem_dropRep, mem_sortOrd]
    exact .inr (List.mem_map.mpr ⟨c, hc, rfl⟩)
  · intro h d hd
    rw [canon, mem_dropRep, mem_sortOrd] at hd
    obtain ⟨c, hc, rfl⟩ := List.mem_map.mp (hd.resolve_left (List.not_mem_nil d))
    rw [Con.eval_ordered]; exact h c hc

/-! ### Renaming keeps the count -/

/-- The values of the old variables, given those of the new ones. -/
def pull (ρ : Nat → Nat) (fl : Nat → Bool) (σ : Assign) : Assign := fun v => xor (σ (ρ v)) (fl v)

theorem count_rename {ρ : Nat → Nat} {fl : Nat → Bool} {g : Assign → Bool} {U : List Nat} (hg : DepOn g U)
    (inj : ∀ v ∈ U, ∀ w ∈ U, ρ v = ρ w → v = w) : ∀ (V : List Nat) (σ : Assign), (∀ v ∈ V, v ∈ U) →
    count (V.map ρ) (fun τ => g (pull ρ fl τ)) σ = count V g (pull ρ fl σ)
  | [], _, _ => rfl
  | v :: V, σ, hV => by
    have hv := hV v (List.mem_cons_self _ _)
    have step : ∀ b, count (V.map ρ) (fun τ => g (pull ρ fl τ)) (upd σ (ρ v) b) =
        count V g (upd (pull ρ fl σ) v (xor b (fl v))) := fun b => by
      rw [count_rename hg inj V _ fun w m => hV w (List.mem_cons_of_mem _ m)]
      refine count_irrel hg V _ _ fun u hu _ => ?_
      by_cases e : u = v
      · subst e; simp [pull, upd]
      · have : ρ u ≠ ρ v := fun h => e (inj u hu v hv h)
        simp only [pull, upd, if_neg this, if_neg e]
    show count (V.map ρ) _ (upd σ (ρ v) true) + count (V.map ρ) _ (upd σ (ρ v) false) =
      count V g (upd _ v true) + count V g (upd _ v false)
    rw [step, step]
    cases fl v
    · rfl
    · exact Nat.add_comm _ _

theorem Perm.symm' {V W : List Nat} (p : Perm V W) : Perm W V := by
  induction p with
  | nil => exact .nil
  | cons x _ ih => exact .cons x ih
  | swap x y l => exact .swap y x l
  | trans _ _ h1 h2 => exact .trans h2 h1

theorem Fresh.perm {V W : List Nat} (p : Perm V W) : Fresh V → Fresh W := by
  induction p with
  | nil => exact id
  | cons x p ih => exact fun h => ⟨fun m => h.1 ((p.mem x).mpr m), ih h.2⟩
  | swap x y l =>
    rintro ⟨h1, h2, h3⟩
    refine ⟨fun m => ?_, fun m => h1 (List.mem_cons_of_mem _ m), h3⟩
    cases List.mem_cons.mp m with
    | inl e => exact h1 (e ▸ List.mem_cons_self _ _)
    | inr m => exact h2 m
  | trans _ _ h1 h2 => exact fun h => h2 (h1 h)

theorem Fresh.inj {ρ : Nat → Nat} : ∀ {U : List Nat}, Fresh (U.map ρ) → ∀ v ∈ U, ∀ w ∈ U, ρ v = ρ w → v = w
  | [], _, _, hv, _, _, _ => by cases hv
  | u :: U, h, v, hv, w, hw, e => by
    cases List.mem_cons.mp hv with
    | inl a =>
      cases List.mem_cons.mp hw with
      | inl b => rw [a, b]
      | inr b => subst a; exact absurd (e ▸ List.mem_map_of_mem ρ b) h.1
    | inr a =>
      cases List.mem_cons.mp hw with
      | inl b => subst b; exact absurd (e ▸ List.mem_map_of_mem ρ a) h.1
      | inr b => exact Fresh.inj h.2 v a w b e

theorem Form.eval_rename (a : Array Lit) (f : Form) (σ : Assign) :
    (f.rename a).eval σ = f.eval (pull (fun v => (image a v).var) (fun v => !(image a v).pos) σ) := by
  have key : ∀ (ρ : Nat → Nat) (fl : Nat → Bool) (vs : List Nat),
      parity (pull ρ fl σ) vs = xor (parity σ (vs.map ρ)) (parity fl vs) := fun ρ fl vs => by
    induction vs with
    | nil => rfl
    | cons v vs ih =>
      simp only [parity, List.map_cons, ih, pull]
      cases σ (ρ v) <;> cases fl v <;> cases parity σ (vs.map ρ) <;> cases parity fl vs <;> rfl
  unfold Form.eval Form.rename
  rw [key, Bool.xor_assoc]

theorem evalAll_rename (a : Array Lit) (σ : Assign) : ∀ R : List Con,
    evalAll (R.map (·.map (Form.rename a))) σ =
      evalAll R (pull (fun v => (image a v).var) (fun v => !(image a v).pos) σ)
  | [] => rfl
  | c :: R => by
    have hc : ∀ c : Con, Con.eval (c.map (Form.rename a)) σ =
        Con.eval c (pull (fun v => (image a v).var) (fun v => !(image a v).pos) σ) := fun c => by
      unfold Con.eval
      induction c with
      | nil => rfl
      | cons f c ih => simp only [List.map_cons, List.any_cons, ih, Form.eval_rename]
    show (Con.eval (c.map _) σ && evalAll (R.map _) σ) = (Con.eval c _ && evalAll R _)
    rw [hc, evalAll_rename a σ R]

/-! ### Soundness -/

def Lemma.Holds (L : Lemma) : Prop :=
  Over (upTo L.size) L.cons ∧ ∀ σ, count (upTo L.size) (evalAll L.cons) σ = L.cnt

def EnvOk (E : Array Lemma) : Prop := ∀ (j : Nat) (L : Lemma), E[j]? = some L → L.Holds

theorem useLemma_sound {E : Array Lemma} (hE : EnvOk E) (j : Nat) (images : List Lit) :
    Sound (useLemma E j images) := by
  intro V R k h hf _ σ
  unfold useLemma at h
  split at h
  · cases h
  · rename_i L hL
    simp only at h
    split at h
    · rename_i hc
      cases h
      obtain ⟨over, cnt⟩ := hE j L hL
      rw [Bool.and_eq_true] at hc
      have pV := sortNat_perm V
      rw [← sameList_eq hc.1] at pV
      have p := pV.trans (sortNat_perm _).symm'
      have e : evalAll R = fun τ => evalAll L.cons (pull _ _ τ) := funext fun τ => by
        rw [← eval_canon, ← sameList_eq hc.2, eval_canon, evalAll_rename]
      rw [count_perm p, e, count_rename over.dep (Fresh.inj (hf.perm p)) _ σ fun _ m => m, cnt]
    · cases h

end Certify
