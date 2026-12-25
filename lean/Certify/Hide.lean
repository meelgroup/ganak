-- SPDX-License-Identifier: MIT

/-
Projected counts without a circuit: turns a projected CNF into one whose plain model count is the projected one,
over the same variables. A hidden variable becomes a shown one once clauses give it at most one value. Before that,
clauses are resolved, added and deleted such that the settings of the shown variables with a solution stay the same.
-/
import Certify.Define
import Certify.Reuse

namespace Certify
namespace Hide

inductive Step where
  /-- The resolvent of clauses `i`, with `x`, and `j`, with `-x`. -/
  | resolve (i j x : Nat)
  /-- Add a clause. Its first literal is on a hidden variable, and every resolvent on it is always true, or has a
  clause of `hints` in it. -/
  | add (c : Clause) (hints : List Nat)
  /-- Delete clause `i`, for the same reason, with this literal of it. -/
  | delete (i : Nat) (p : Lit) (hints : List Nat)
  /-- Show `x`: the clauses with `x`, and `help`, allow one value at most. -/
  | reveal (x : Nat) (help : List Nat)

structure State where
  /-- By number, from 1. Deleted ones are `none`. -/
  db : Array (Option Clause)
  /-- For each variable, the clauses with it, the last one first, also deleted ones. -/
  occ : Array (List Nat)
  revealed : Array Bool

abbrev Db := Array (Option Clause)

def get (db : Db) (i : Nat) : Option Clause := db.getD i none
def live (db : Db) : Cnf := db.data.filterMap id

def hidden (n : Nat) (P : Nat → Bool) (revealed : Array Bool) (v : Nat) : Bool :=
  decide (0 < v) && decide (v ≤ n) && !P v && !revealed.getD v false

def indexAt (i v : Nat) (occ : Array (List Nat)) : Array (List Nat) :=
  let is := occ.getD v []
  if is.head? = some i then occ else occ.setD v (i :: is)

def index (i : Nat) : Clause → Array (List Nat) → Array (List Nat)
  | [], occ => occ
  | l :: c, occ => index i c (indexAt i l.var occ)

def push (c : Clause) (s : State) : Option State :=
  if c.all fun l => l.var < s.occ.size then
    let ⟨db, occ, revealed⟩ := s
    let i := db.size
    some ⟨db.push (some c), index i c occ, revealed⟩
  else none

/-- `e` is part of the resolvent of `c` and `d` on `p`. -/
def covers (p : Lit) (c d e : Clause) : Bool := e.all fun l => l.var ≠ p.var && (c.contains l || d.contains l)

def clash (p : Lit) (c d : Clause) : Bool := c.any fun l => l.var ≠ p.var && d.contains l.neg

def resolvents (db : Db) (p : Lit) (c : Clause) : List Nat → List Nat → Bool
  | [], _ => true
  | i :: is, hs =>
    match get db i with
    | none => resolvents db p c is hs
    | some d =>
      if !d.contains p.neg || clash p c d then resolvents db p c is hs
      else match hs with
        | [] => false
        | h :: hs => match get db h with
          | some e => covers p c d e && resolvents db p c is hs
          | none => false

def redundant (n : Nat) (P : Nat → Bool) (s : State) (p : Lit) (c : Clause) (hints : List Nat) : Bool :=
  hidden n P s.revealed p.var && c.contains p && resolvents s.db p c (s.occ.getD p.var []) hints

/-- What a clause says of the other variables if it is true for both values of `x`. -/
def without (hid : Nat → Bool) (db : Db) (x : Nat) (i : Nat) : Option Clause :=
  match get db i with
  | none => none
  | some d =>
    if d.all (fun l => l.var = x || !hid l.var) && !(d.contains ⟨x, true⟩ && d.contains ⟨x, false⟩) then
      some (d.filter (·.var ≠ x))
    else none

def assign (l : Lit) (F : Cnf) : Cnf := (F.filter (!·.contains l)).map (·.filter (· ≠ l.neg))

def pick (F : Cnf) : Option Lit :=
  match F.find? (·.length = 1) with
  | some (l :: _) => some l
  | _ => F.head?.bind List.head?

/-- Has no solution, by a search of at most this depth. -/
def refute : Nat → Cnf → Bool
  | 0, _ => false
  | k + 1, F =>
    if F.contains [] then true
    else match pick F with
      | none => false
      | some l => refute k (assign l F) && refute k (assign l.neg F)

def Step.run (n : Nat) (P : Nat → Bool) (s : State) : Step → Option State
  | .resolve i j x =>
    match get s.db i, get s.db j with
    | some c, some d =>
      let c := c.filter (· ≠ ⟨x, true⟩)
      push (c ++ d.filter fun l => l ≠ ⟨x, false⟩ && !c.contains l) s
    | _, _ => none
  | .add c hints =>
    match c with
    | [] => none
    | p :: _ => if redundant n P s p c hints then push c s else none
  | .delete i p hints =>
    match get s.db i with
    | none => none
    | some c =>
      let ⟨db, occ, revealed⟩ := s
      let s := ⟨db.setD i none, occ, revealed⟩
      if redundant n P s p c hints then some s else none
  | .reveal x help =>
    let F : Cnf := (s.occ.getD x [] ++ help).filterMap (without (hidden n P s.revealed) s.db x)
    if hidden n P s.revealed x && refute (F.foldl (fun k c => k + c.length) 1) F then
      let ⟨db, occ, revealed⟩ := s
      some ⟨db, occ, revealed.setD x true⟩
    else none

def pushAll : Cnf → State → Option State
  | [], s => some s
  | c :: F, s => match push c s with
    | some s => pushAll F s
    | none => none

def runAll (n : Nat) (P : Nat → Bool) : List Step → State → Option State
  | [], s => some s
  | t :: ts, s => match t.run n P s with
    | some s => runAll n P ts s
    | none => none

def vars (n : Nat) : List Nat := (List.range n).map (· + 1)

def run (n : Nat) (P : Nat → Bool) (F : Cnf) (ts : List Step) : Option Cnf :=
  match pushAll F ⟨#[none], mkArray (n + 1) [], mkArray (n + 1) false⟩ with
  | none => none
  | some s => match runAll n P ts s with
    | none => none
    | some s => if (vars n).all fun v => !hidden n P s.revealed v then some (live s.db) else none

/-! ### Arrays -/

theorem getD_setD {α} (a : Array α) (i j : Nat) (x d : α) :
    (a.setD i x).getD j d = if i = j ∧ i < a.size then x else a.getD j d := by
  unfold Array.setD
  split
  · rename_i h
    unfold Array.getD
    simp only [Array.size_set]
    split
    · rename_i hj
      have := Array.get_set a ⟨i, h⟩ j hj x
      by_cases e : i = j
      · rw [if_pos ⟨e, h⟩]; rw [if_pos e] at this; exact this
      · rw [if_neg fun c => e c.1]; rw [if_neg e] at this; exact this
    · rename_i hj
      rw [if_neg fun (c : i = j ∧ i < a.size) => hj (c.1 ▸ h)]
  · rename_i h
    rw [if_neg fun c => h c.2]

theorem size_setD {α} (a : Array α) (i : Nat) (x : α) : (a.setD i x).size = a.size := by
  unfold Array.setD; split <;> simp

theorem getD_eq {α} (a : Array α) (i : Nat) (d : α) : a.getD i d = (a[i]?).getD d := by
  unfold Array.getD
  split
  · rename_i h; rw [getElem?_pos a i h]; rfl
  · rename_i h; rw [getElem?_neg a i h]; rfl

theorem get_push (db : Db) (c : Clause) (j : Nat) :
    get (db.push (some c)) j = if j = db.size then some c else get db j := by
  unfold get
  rw [getD_eq, getD_eq, Array.get?_push]
  split <;> rfl

theorem get_delete {db : Db} {i j : Nat} {c : Clause} (h : get (db.setD i none) j = some c) : get db j = some c := by
  unfold get at *
  rw [getD_setD] at h
  split at h
  · cases h
  · exact h

theorem get_other {db : Db} {i j : Nat} (h : j ≠ i) : get (db.setD i none) j = get db j := by
  unfold get
  rw [getD_setD, if_neg fun c => h c.1.symm]

theorem mem_live {db : Db} {c : Clause} : c ∈ live db ↔ ∃ i, get db i = some c := by
  unfold live get
  rw [List.mem_filterMap]
  constructor
  · rintro ⟨a, m, rfl⟩
    obtain ⟨i, hi⟩ := List.mem_iff_get?.mp m
    refine ⟨i, ?_⟩
    rw [getD_eq, Array.getElem?_eq_data_get?, hi]; rfl
  · rintro ⟨i, h⟩
    rw [getD_eq, Array.getElem?_eq_data_get?] at h
    cases e : db.data.get? i with
    | none => rw [e] at h; cases h
    | some a => rw [e] at h; exact ⟨a, List.mem_iff_get?.mpr ⟨i, e⟩, h⟩

theorem live_eval {db : Db} {σ : Assign} : (live db).eval σ = true ↔ ∀ i c, get db i = some c → Clause.eval c σ = true := by
  unfold Cnf.eval
  rw [List.all_eq_true]
  exact ⟨fun h i c e => h c (mem_live.mpr ⟨i, e⟩), fun h c m => let ⟨i, e⟩ := mem_live.mp m; h i c e⟩

/-! ### The index of the clauses -/

/-- The index misses no clause. -/
def Indexed (s : State) : Prop := ∀ i c, get s.db i = some c → ∀ l ∈ c, i ∈ s.occ.getD l.var []

theorem indexAt_keeps {i j v w : Nat} {occ : Array (List Nat)} (h : j ∈ occ.getD v []) : j ∈ (indexAt i w occ).getD v [] := by
  by_cases e : (occ.getD w []).head? = some i
  · simp only [indexAt, if_pos e]; exact h
  · simp only [indexAt, if_neg e, getD_setD]
    by_cases e : w = v ∧ w < occ.size
    · rw [if_pos e, e.1]; exact List.mem_cons_of_mem _ h
    · rw [if_neg e]; exact h

theorem indexAt_has {i v : Nat} {occ : Array (List Nat)} (h : v < occ.size) : i ∈ (indexAt i v occ).getD v [] := by
  by_cases e : (occ.getD v []).head? = some i
  · simp only [indexAt, if_pos e]
    generalize occ.getD v [] = is at e
    cases is with
    | nil => cases e
    | cons a _ => cases e; exact List.mem_cons_self _ _
  · simp only [indexAt, if_neg e, getD_setD]
    rw [if_pos (by simp [h])]; exact List.mem_cons_self _ _

theorem indexAt_size (i v : Nat) (occ : Array (List Nat)) : (indexAt i v occ).size = occ.size := by
  by_cases e : (occ.getD v []).head? = some i
  · simp only [indexAt, if_pos e]
  · simp only [indexAt, if_neg e, size_setD]

theorem index_keeps {i j v : Nat} : ∀ {c : Clause} {occ : Array (List Nat)}, j ∈ occ.getD v [] → j ∈ (index i c occ).getD v []
  | [], _, h => h
  | _ :: c, _, h => index_keeps (c := c) (indexAt_keeps h)

theorem index_has {i : Nat} : ∀ {c : Clause} {occ : Array (List Nat)}, (∀ l ∈ c, l.var < occ.size) →
    ∀ l ∈ c, i ∈ (index i c occ).getD l.var []
  | [], _, _, _, m => nomatch m
  | k :: c, occ, h, l, m => by
    unfold index
    cases List.mem_cons.mp m with
    | inl e => subst e; exact index_keeps (indexAt_has (h l (List.mem_cons_self _ _)))
    | inr m => exact index_has (fun l m => by rw [indexAt_size]; exact h l (List.mem_cons_of_mem _ m)) l m

theorem push_ok {c : Clause} {s t : State} (h : push c s = some t) (hs : Indexed s) :
    Indexed t ∧ t.revealed = s.revealed ∧ ∀ σ, (live t.db).eval σ = ((live s.db).eval σ && Clause.eval c σ) := by
  unfold push at h
  split at h
  · rename_i hc
    cases h
    have hc : ∀ l ∈ c, l.var < s.occ.size := fun l m => by simpa using List.all_eq_true.mp hc l m
    refine ⟨fun j d hd l m => ?_, rfl, fun σ => ?_⟩
    · simp only [get_push] at hd
      split at hd
      · rename_i e; cases hd; subst e; exact index_has hc l m
      · exact index_keeps (hs j d hd l m)
    · apply Bool.eq_iff_iff.mpr
      rw [Bool.and_eq_true, live_eval, live_eval]
      simp only [get_push]
      constructor
      · intro h
        refine ⟨fun i d e => h i d ?_, h s.db.size c (if_pos rfl)⟩
        rw [if_neg, e]
        intro ei
        rw [ei] at e
        unfold get Array.getD at e
        rw [dif_neg (Nat.lt_irrefl _)] at e
        cases e
      · rintro ⟨h, hc⟩ i d e
        split at e
        · cases e; exact hc
        · exact h i d e
  · cases h

/-! ### Adding and deleting -/

theorem eval_of {c : Clause} {σ : Assign} {l : Lit} (m : l ∈ c) (e : l.eval σ = true) : Clause.eval c σ = true :=
  List.any_eq_true.mpr ⟨l, m, e⟩

theorem resolvents_ok {db : Db} {p : Lit} {c : Clause} : ∀ {is hs : List Nat}, resolvents db p c is hs = true →
    ∀ i ∈ is, ∀ d, get db i = some d → p.neg ∈ d → clash p c d = true ∨ ∃ h e, get db h = some e ∧ covers p c d e = true
  | [], _, _, _, m, _, _, _ => nomatch m
  | j :: is, hs, h, i, m, d, hd, hp => by
    unfold resolvents at h
    split at h
    · rename_i hj
      cases List.mem_cons.mp m with
      | inl e => subst e; rw [hj] at hd; cases hd
      | inr m => exact resolvents_ok h i m d hd hp
    · rename_i d' hj
      split at h
      · rename_i hc
        cases List.mem_cons.mp m with
        | inl e =>
          subst e; rw [hj] at hd; cases hd
          left
          cases (Bool.or_eq_true _ _).mp hc with
          | inl hc => simp [hp] at hc
          | inr hc => exact hc
        | inr m => exact resolvents_ok h i m d hd hp
      · split at h
        · cases h
        · rename_i k hs'
          split at h
          · rename_i e he
            obtain ⟨h1, h2⟩ := (Bool.and_eq_true _ _).mp h
            cases List.mem_cons.mp m with
            | inl e' => subst e'; rw [hj] at hd; cases hd; exact .inr ⟨k, e, he, h1⟩
            | inr m => exact resolvents_ok h2 i m d hd hp
          · cases h

theorem same_lit {l p : Lit} (e : l.var = p.var) (h : l ≠ p.neg) : l = p := by
  cases l; cases p
  simp only [Lit.neg] at *
  subst e
  rename_i a b
  cases a <;> cases b <;> simp_all

/-- With `p` true, the other clauses stay true if the redundant clause was false. -/
theorem repair {n : Nat} {P : Nat → Bool} {s : State} {p : Lit} {c : Clause} {hints : List Nat} (hi : Indexed s)
    (h : redundant n P s p c hints = true) {σ : Assign} (hs : (live s.db).eval σ = true) (hc : Clause.eval c σ = false) :
    (live s.db).eval (upd σ p.var p.pos) = true ∧ Clause.eval c (upd σ p.var p.pos) = true := by
  unfold redundant at h
  simp only [Bool.and_eq_true] at h
  obtain ⟨⟨_, hp⟩, hr⟩ := h
  have hp : p ∈ c := by simpa using hp
  have ptrue : p.eval (upd σ p.var p.pos) = true := by simp [Lit.eval, upd]
  have other : ∀ l : Lit, l.var ≠ p.var → l.eval (upd σ p.var p.pos) = l.eval σ := fun l hl => by
    simp [Lit.eval, upd, hl]
  have cfalse : ∀ l ∈ c, l.eval σ = false := fun l m => by
    cases e : l.eval σ
    · rfl
    · rw [eval_of m e] at hc; cases hc
  refine ⟨live_eval.mpr fun i d hd => ?_, eval_of hp ptrue⟩
  by_cases hn : p.neg ∈ d
  · cases resolvents_ok hr i (hi i d hd p.neg hn) d hd hn with
    | inl hcl =>
      obtain ⟨l, m, hl⟩ := List.any_eq_true.mp hcl
      simp only [Bool.and_eq_true, decide_eq_true_eq] at hl
      have ml : l.neg ∈ d := by simpa using hl.2
      exact eval_of ml (by rw [other l.neg hl.1, Lit.eval_neg, cfalse l m]; rfl)
    | inr hcv =>
      obtain ⟨j, e, he, hcv⟩ := hcv
      obtain ⟨l, m, hl⟩ := List.any_eq_true.mp (live_eval.mp hs j e he)
      have := List.all_eq_true.mp hcv l m
      simp only [Bool.and_eq_true, Bool.or_eq_true, decide_eq_true_eq] at this
      have md : l ∈ d := by
        cases this.2 with
        | inl mc => rw [cfalse l (by simpa using mc)] at hl; cases hl
        | inr md => simpa using md
      exact eval_of md (by rw [other l this.1]; exact hl)
  · obtain ⟨l, m, hl⟩ := List.any_eq_true.mp (live_eval.mp hs i d hd)
    by_cases e : l.var = p.var
    · have : l = p := same_lit e fun h => hn (h ▸ m)
      exact eval_of (this ▸ m) ptrue
    · exact eval_of m (by rw [other l e]; exact hl)

theorem existsOver_eq {f g : Assign → Bool} {V : List Nat} (h1 : ∀ σ, g σ = true → f σ = true)
    (h2 : ∀ σ, f σ = true → ∃ τ, (∀ v, v ∉ V → τ v = σ v) ∧ g τ = true) : existsOver V f = existsOver V g :=
  funext fun σ => Bool.eq_iff_iff.mpr (by
    rw [existsOver_iff, existsOver_iff]
    constructor
    · rintro ⟨τ, a, e⟩
      obtain ⟨ρ, b, e⟩ := h2 τ e
      exact ⟨ρ, fun v m => (b v m).trans (a v m), e⟩
    · rintro ⟨τ, a, e⟩; exact ⟨τ, a, h1 τ e⟩)

theorem of_mem_range {x n : Nat} (h : x ∈ List.range n) : x < n := by
  have key : ∀ (k : Nat) (l : List Nat), x ∈ List.range.loop k l → x < k ∨ x ∈ l := by
    intro k
    induction k with
    | zero => exact fun _ h => .inr h
    | succ k ih =>
      intro l h
      cases ih _ h with
      | inl h => exact .inl (by omega)
      | inr h =>
        cases List.mem_cons.mp h with
        | inl e => exact .inl (by omega)
        | inr h => exact .inr h
  exact (key n [] h).resolve_right fun h => nomatch h

theorem mem_vars {n v : Nat} : v ∈ vars n ↔ 0 < v ∧ v ≤ n := by
  unfold vars
  rw [List.mem_map]
  constructor
  · rintro ⟨a, m, rfl⟩; exact ⟨Nat.succ_pos a, of_mem_range m⟩
  · rintro ⟨h, h'⟩; exact ⟨v - 1, mem_range (by omega), by omega⟩

theorem hidden_mem {n : Nat} {P : Nat → Bool} {r : Array Bool} {v : Nat} (h : hidden n P r v = true) : v ∈ vars n := by
  unfold hidden at h
  simp only [Bool.and_eq_true, decide_eq_true_eq] at h
  exact mem_vars.mpr h.1.1

theorem redundant_exists {n : Nat} {P : Nat → Bool} {s : State} {p : Lit} {c : Clause} {hints : List Nat} (hi : Indexed s)
    (h : redundant n P s p c hints = true) {g : Assign → Bool} (hg : ∀ σ, g σ = ((live s.db).eval σ && Clause.eval c σ)) :
    existsOver ((vars n).filter (hidden n P s.revealed)) (live s.db).eval =
      existsOver ((vars n).filter (hidden n P s.revealed)) g := by
  refine existsOver_eq (fun σ e => ?_) fun σ e => ?_
  · rw [hg, Bool.and_eq_true] at e; exact e.1
  · cases hc : Clause.eval c σ
    · have hv : hidden n P s.revealed p.var = true := by
        unfold redundant at h; simp only [Bool.and_eq_true] at h; exact h.1.1
      obtain ⟨a, b⟩ := repair hi h e hc
      refine ⟨_, fun v m => ?_, by rw [hg, a, b]; rfl⟩
      have : v ≠ p.var := fun e => m (List.mem_filter.mpr ⟨e ▸ hidden_mem hv, e ▸ hv⟩)
      simp [upd, this]
    · exact ⟨σ, fun _ _ => rfl, by rw [hg, e, hc]; rfl⟩

/-! ### Showing a variable -/

theorem refute_ok : ∀ {k : Nat} {F : Cnf}, refute k F = true → ∀ σ, F.eval σ = false
  | 0, _, h, _ => by cases h
  | k + 1, F, h, σ => by
    unfold refute at h
    split at h
    · rename_i hc
      cases e : F.eval σ
      · rfl
      · exact absurd (List.all_eq_true.mp e [] (by simpa using hc)) (by simp [Clause.eval])
    · split at h
      · cases h
      · rename_i l _
        obtain ⟨h1, h2⟩ := (Bool.and_eq_true _ _).mp h
        have key : ∀ l : Lit, l.eval σ = true → F.eval σ = true → (assign l F).eval σ = true := fun l hl e => by
          refine List.all_eq_true.mpr fun c m => ?_
          obtain ⟨d, md, rfl⟩ := List.mem_map.mp m
          obtain ⟨q, m', hq⟩ := List.any_eq_true.mp (List.all_eq_true.mp e d (List.mem_filter.mp md).1)
          refine eval_of (List.mem_filter.mpr ⟨m', ?_⟩) hq
          rw [decide_eq_true_eq]
          intro e
          rw [e, Lit.eval_neg, hl] at hq
          cases hq
        cases e : F.eval σ
        · rfl
        · cases hl : l.eval σ
          · have := key l.neg (by rw [Lit.eval_neg, hl]; rfl) e
            rw [refute_ok h2 σ] at this; cases this
          · have := key l hl e
            rw [refute_ok h1 σ] at this; cases this

theorem perm_filter {x : Nat} {p q : Nat → Bool} (hp : p x = false) (hq : q x = true) (same : ∀ v, v ≠ x → p v = q v) :
    ∀ {V : List Nat}, Fresh V → x ∈ V → Perm (V.filter q) (x :: V.filter p)
  | [], _, m => nomatch m
  | v :: V, hf, m => by
    have refl : ∀ l : List Nat, Perm l l := fun l => by
      induction l with
      | nil => exact .nil
      | cons x _ ih => exact .cons x ih
    by_cases e : v = x
    · subst e
      have : V.filter q = V.filter p := List.filter_congr fun w m => (same w fun e => hf.1 (e ▸ m)).symm
      simp only [List.filter, hp, hq, this]
      exact refl _
    · have ih := perm_filter hp hq same hf.2 ((List.mem_cons.mp m).resolve_left fun h => e h.symm)
      simp only [List.filter, ← same v e]
      cases p v
      · exact ih
      · exact .trans (.cons v ih) (.swap x v _)

/-- The projected count, with the variables shown so far. -/
def countOf (n : Nat) (P : Nat → Bool) (s : State) (σ : Assign) : Nat :=
  count ((vars n).filter fun v => !hidden n P s.revealed v)
    (existsOver ((vars n).filter (hidden n P s.revealed)) (live s.db).eval) σ

theorem reveal_ok {n : Nat} {P : Nat → Bool} {db : Db} {occ : Array (List Nat)} {r : Array Bool} {x : Nat} {is : List Nat} {k : Nat}
    (hx : hidden n P r x = true) (hr : x < r.size)
    (h : refute k (is.filterMap (without (hidden n P r) db x)) = true) (σ : Assign) :
    countOf n P ⟨db, occ, r⟩ σ = countOf n P ⟨db, occ, r.setD x true⟩ σ := by
  have hx' : hidden n P (r.setD x true) x = false := by
    unfold hidden; rw [getD_setD, if_pos ⟨rfl, hr⟩]; simp
  have same : ∀ v, v ≠ x → hidden n P (r.setD x true) v = hidden n P r v := fun v hv => by
    unfold hidden; rw [getD_setD, if_neg fun e => hv e.1.symm]
  have m := hidden_mem hx
  have pV := perm_filter (p := fun v => !hidden n P r v) (q := fun v => !hidden n P (r.setD x true) v)
    (by simp [hx]) (by simp [hx']) (fun v hv => by simp only [same v hv]) (show Fresh (vars n) from fresh_range n) m
  have pH := perm_filter hx' hx same (show Fresh (vars n) from fresh_range n) m
  unfold countOf
  rw [count_perm pV, Define.count_one (h' := existsOver ((vars n).filter (hidden n P r)) (live db).eval)]
  · intro m'
    have := (List.mem_filter.mp m').2
    simp [hx] at this
  intro τ
  have split : existsOver ((vars n).filter (hidden n P r)) (live db).eval τ =
      existsOver (x :: (vars n).filter (hidden n P (r.setD x true))) (live db).eval τ :=
    Bool.eq_iff_iff.mpr (by
      rw [existsOver_iff, existsOver_iff]
      constructor <;> rintro ⟨ρ, a, e⟩ <;> exact ⟨ρ, fun v hv => a v (by first | rwa [pH.mem] | rwa [← pH.mem]), e⟩)
  rw [split]
  simp only [existsOver]
  cases e1 : existsOver ((vars n).filter (hidden n P (r.setD x true))) (live db).eval (upd τ x true)
  · cases existsOver ((vars n).filter (hidden n P (r.setD x true))) (live db).eval (upd τ x false) <;> rfl
  cases e2 : existsOver ((vars n).filter (hidden n P (r.setD x true))) (live db).eval (upd τ x false)
  · rfl
  exfalso
  obtain ⟨ρ1, a1, e1⟩ := (existsOver_iff _ _).mp e1
  obtain ⟨ρ2, a2, e2⟩ := (existsOver_iff _ _).mp e2
  have shown : ∀ v, hidden n P (r.setD x true) v = false → v ∉ (vars n).filter (hidden n P (r.setD x true)) :=
    fun v hv m => by have := (List.mem_filter.mp m).2; rw [hv] at this; cases this
  have key : Cnf.eval (is.filterMap (without (hidden n P r) db x)) τ = true := by
    refine List.all_eq_true.mpr fun c mc => ?_
    obtain ⟨i, _, hi⟩ := (List.mem_filterMap _ _).mp mc
    unfold without at hi
    split at hi
    · cases hi
    · rename_i d hd
      split at hi
      · rename_i hc
        cases hi
        simp only [Bool.and_eq_true, List.all_eq_true, Bool.or_eq_true, decide_eq_true_eq, Bool.not_eq_true'] at hc
        obtain ⟨hv, hb⟩ := hc
        obtain ⟨l1, m1, t1⟩ := List.any_eq_true.mp (live_eval.mp e1 i d hd)
        obtain ⟨l2, m2, t2⟩ := List.any_eq_true.mp (live_eval.mp e2 i d hd)
        have use : ∀ (ρ : Assign) (b : Bool) (l : Lit), l ∈ d → l.var ≠ x → l.eval ρ = true →
            (∀ v, v ∉ (vars n).filter (hidden n P (r.setD x true)) → ρ v = upd τ x b v) →
            Clause.eval (d.filter fun l => decide (l.var ≠ x)) τ = true := fun ρ b l m ne t a => by
          refine eval_of (List.mem_filter.mpr ⟨m, by simpa using ne⟩) ?_
          have hs := shown l.var (by rw [same _ ne]; exact (hv l m).resolve_left ne)
          have := a l.var hs
          simp only [upd, if_neg ne] at this
          unfold Lit.eval at *; rw [← this]; exact t
        by_cases n1 : l1.var = x
        · by_cases n2 : l2.var = x
          · exfalso
            have x1 := a1 x (shown x hx')
            have x2 := a2 x (shown x hx')
            simp only [upd, if_true] at x1 x2
            have b1 : l1 = ⟨x, true⟩ := by
              cases l1; simp only at n1; subst n1; simp only [Lit.eval, x1] at t1; simp at t1; simp [t1]
            have b2 : l2 = ⟨x, false⟩ := by
              cases l2; simp only at n2; subst n2; simp only [Lit.eval, x2] at t2; simp at t2; simp [t2]
            rw [b1] at m1; rw [b2] at m2
            simp [m1, m2] at hb
          · exact use ρ2 false l2 m2 n2 t2 a2
        · exact use ρ1 true l1 m1 n1 t1 a1
      · cases hi
  rw [refute_ok h τ] at key
  cases key

/-! ### All steps -/

structure Ok (n : Nat) (s : State) : Prop where
  indexed : Indexed s
  size : s.revealed.size = n + 1

theorem countOf_congr {n : Nat} {P : Nat → Bool} {s t : State} (hr : t.revealed = s.revealed)
    (h : existsOver ((vars n).filter (hidden n P s.revealed)) (live s.db).eval =
      existsOver ((vars n).filter (hidden n P s.revealed)) (live t.db).eval) (σ : Assign) :
    countOf n P s σ = countOf n P t σ := by
  unfold countOf; rw [hr, h]

theorem Step.run_ok {n : Nat} {P : Nat → Bool} {s t : State} (hs : Ok n s) : ∀ {a : Step}, a.run n P s = some t →
    Ok n t ∧ ∀ σ, countOf n P s σ = countOf n P t σ
  | .resolve i j x, h => by
    simp only [Step.run] at h
    split at h
    · rename_i c d hc hd
      obtain ⟨a, b, e⟩ := push_ok h hs.indexed
      refine ⟨⟨a, b ▸ hs.size⟩, countOf_congr b (congrArg _ (funext fun σ => ?_))⟩
      rw [e σ]
      cases hl : (live s.db).eval σ
      · rfl
      · rw [Bool.true_and]
        refine Eq.symm ?_
        obtain ⟨l1, m1, t1⟩ := List.any_eq_true.mp (live_eval.mp hl i c hc)
        obtain ⟨l2, m2, t2⟩ := List.any_eq_true.mp (live_eval.mp hl j d hd)
        by_cases e1 : l1 = ⟨x, true⟩
        · have ne : l2 ≠ ⟨x, false⟩ := fun e2 => by
            subst e1; subst e2
            simp only [Lit.eval] at t1 t2
            cases hx : σ x <;> simp [hx] at t1 t2
          by_cases mc : l2 ∈ c.filter fun l => decide (l ≠ ⟨x, true⟩)
          · exact eval_of (List.mem_append.mpr (.inl mc)) t2
          · refine eval_of (List.mem_append.mpr (.inr (List.mem_filter.mpr ⟨m2, ?_⟩))) t2
            rw [Bool.and_eq_true]
            refine ⟨by simpa using ne, ?_⟩
            cases hc : List.contains (c.filter fun l => decide (l ≠ ⟨x, true⟩)) l2
            · rfl
            · exact absurd (by simpa using hc) mc
        · exact eval_of (List.mem_append.mpr (.inl (List.mem_filter.mpr ⟨m1, by simpa using e1⟩))) t1
    · cases h
  | .add c hints, h => by
    simp only [Step.run] at h
    split at h
    · cases h
    · split at h
      · rename_i hr
        obtain ⟨a, b, e⟩ := push_ok h hs.indexed
        exact ⟨⟨a, b ▸ hs.size⟩, countOf_congr b (redundant_exists hs.indexed hr e)⟩
      · cases h
  | .delete i p hints, h => by
    simp only [Step.run] at h
    split at h
    · cases h
    · rename_i c hc
      split at h
      · rename_i hr
        cases h
        have hi : Indexed ⟨s.db.setD i none, s.occ, s.revealed⟩ := fun j d hd => hs.indexed j d (get_delete hd)
        refine ⟨⟨hi, hs.size⟩, countOf_congr rfl (redundant_exists hi hr fun σ => ?_).symm⟩
        apply Bool.eq_iff_iff.mpr
        rw [Bool.and_eq_true, live_eval, live_eval]
        constructor
        · exact fun h => ⟨fun j d hd => h j d (get_delete hd), h i c hc⟩
        · rintro ⟨h, h'⟩ j d hd
          by_cases e : j = i
          · subst e; rw [hc] at hd; cases hd; exact h'
          · exact h j d (by rw [get_other e]; exact hd)
      · cases h
  | .reveal x help, h => by
    simp only [Step.run] at h
    split at h
    · rename_i hr
      cases h
      obtain ⟨hx, hr⟩ := (Bool.and_eq_true _ _).mp hr
      have : x < s.revealed.size := by
        rw [hs.size]; have := mem_vars.mp (hidden_mem hx); omega
      exact ⟨⟨hs.indexed, by rw [size_setD]; exact hs.size⟩, reveal_ok hx this hr⟩
    · cases h

theorem runAll_ok {n : Nat} {P : Nat → Bool} : ∀ {ts : List Step} {s t : State}, Ok n s → runAll n P ts s = some t →
    ∀ σ, countOf n P s σ = countOf n P t σ
  | [], _, _, _, h, _ => by cases h; rfl
  | a :: ts, s, t, hs, h, σ => by
    unfold runAll at h
    split at h
    · rename_i u hu
      obtain ⟨ho, e⟩ := Step.run_ok hs hu
      rw [e σ, runAll_ok ho h σ]
    · cases h

theorem pushAll_ok {n : Nat} : ∀ {F : Cnf} {s t : State}, Ok n s → pushAll F s = some t →
    Ok n t ∧ t.revealed = s.revealed ∧ ∀ σ, (live t.db).eval σ = ((live s.db).eval σ && F.eval σ)
  | [], _, _, hs, h => by cases h; exact ⟨hs, rfl, fun σ => by simp [Cnf.eval]⟩
  | c :: F, s, t, hs, h => by
    unfold pushAll at h
    split at h
    · rename_i u hu
      obtain ⟨a, b, e⟩ := push_ok hu hs.indexed
      obtain ⟨a', b', e'⟩ := pushAll_ok ⟨a, b ▸ hs.size⟩ h
      exact ⟨a', b'.trans b, fun σ => by rw [e' σ, e σ, Bool.and_assoc]; rfl⟩
    · cases h

theorem getD_mkArray {α} (n i : Nat) (d : α) : (mkArray n d).getD i d = d := by
  unfold Array.getD; split
  · exact Array.getElem_mkArray n d _
  · rfl

theorem run_ok {n : Nat} {P : Nat → Bool} {F F' : Cnf} {ts : List Step} (h : run n P F ts = some F') :
    projCount n P F = modelCount n F' := by
  unfold run at h
  split at h
  · cases h
  rename_i s hs
  split at h
  · cases h
  rename_i t ht
  split at h
  · rename_i hv
    cases h
    have start : Ok n ⟨#[none], mkArray (n + 1) [], mkArray (n + 1) false⟩ :=
      ⟨fun i c hc => (by
        unfold get at hc
        cases i with
        | zero => cases hc
        | succ i =>
          unfold Array.getD at hc
          rw [dif_neg (by show ¬ i + 1 < 1; omega)] at hc
          cases hc), by simp⟩
    obtain ⟨ok, hr, e⟩ := pushAll_ok start hs
    have hid : hidden n P s.revealed = fun v => decide (0 < v) && decide (v ≤ n) && !P v := funext fun v => by
      unfold hidden; rw [hr, getD_mkArray]; simp
    have f0 : (live s.db).eval = F.eval := funext fun σ => by rw [e σ]; simp [live, Cnf.eval]
    have before : projCount n P F = countOf n P s fun _ => false := by
      unfold countOf projCount
      rw [f0, hid]
      have a : (vars n).filter P = (vars n).filter fun v => !(decide (0 < v) && decide (v ≤ n) && !P v) :=
        List.filter_congr fun v m => by simp [mem_vars.mp m]
      have b : ((vars n).filter fun v => !P v) = (vars n).filter fun v => decide (0 < v) && decide (v ≤ n) && !P v :=
        List.filter_congr fun v m => by simp [mem_vars.mp m]
      rw [← a, ← b]; rfl
    rw [before, runAll_ok ok ht]
    have hv := List.all_eq_true.mp hv
    unfold countOf modelCount
    rw [List.filter_eq_self.mpr hv, show (vars n).filter (hidden n P t.revealed) = [] from
      List.filter_eq_nil.mpr fun v m => by simpa using hv v m]
    rfl
  · cases h

/-! ### Tests -/

private def cl (l : List Int) : Clause := l.map fun x => ⟨x.natAbs, 0 < x⟩
private def cnf (F : List (List Int)) : Cnf := F.map cl
private def shows (vs : List Nat) (v : Nat) : Bool := vs.contains v
private def p (v : Nat) : Lit := ⟨v, true⟩
private def m (v : Nat) : Lit := ⟨v, false⟩

-- 3 = 1 and 2
private def gate : Cnf := cnf [[-3, 1], [-3, 2], [3, -1, -2]]
#guard run 3 (shows [1, 2]) gate [.reveal 3 []] = some gate
#guard run 3 (shows [1, 2]) gate [] = none
#guard run 3 (shows [1]) gate [.reveal 3 []] = none
#guard run 3 (shows [1, 2]) (gate.take 2) [.reveal 3 []] = none
#guard run 3 (shows [1, 2]) (gate.take 2) [.add (cl [3, -1, -2]) [], .reveal 3 []] = some gate
#guard run 3 (shows [1, 2]) (gate.take 2) [.add (cl [3, -1]) [], .reveal 3 []] = none
#guard run 3 (shows [1, 2]) gate [.delete 1 (m 3) [], .delete 2 (m 3) [], .delete 3 (p 3) [], .add (cl [3]) [], .reveal 3 []] = some (cnf [[3]])
#guard run 3 (shows [1, 2]) gate [.delete 1 (p 1) [], .reveal 3 []] = none
-- 1 or 3, 2 or not 3: 3 is resolved away
private def two : Cnf := cnf [[1, 3], [-3, 2]]
#guard run 3 (shows [1, 2]) two [.resolve 1 2 3, .delete 1 (p 3) [3], .delete 2 (m 3) [], .add (cl [3]) [], .reveal 3 []] = some (cnf [[1, 2], [3]])
#guard run 3 (shows [1, 2]) two [.delete 1 (p 3) [], .delete 2 (m 3) [], .add (cl [3]) [], .reveal 3 []] = none
#guard run 3 (shows [1, 2]) two [.resolve 1 2 3, .delete 1 (p 3) [2]] = none
#guard run 3 (shows [1, 2]) two [.reveal 3 []] = none
#guard run 3 (shows [1, 2]) two [.reveal 1 []] = none
#guard run 2 (shows [1, 2]) two [] = none
#guard run 3 (shows [1, 2, 3]) two [] = some two
-- the clause that helps is over shown variables
#guard run 3 (shows [1, 2]) (cnf [[1, 3], [-3, 2], [-1, -2]]) [.reveal 3 [3]] = some (cnf [[1, 3], [-3, 2], [-1, -2]])

end Hide
end Certify
