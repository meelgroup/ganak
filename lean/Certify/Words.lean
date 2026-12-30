-- SPDX-License-Identifier: MIT

/-
`checkNodes` with sets of variables as bits, 63 to a word, so that Lean has no big numbers. A node is forgotten after its
last parent. The main theorem is `run_ok`: if this accepts, `checkNodes` does.
-/
import Certify.Sorted
import Certify.Bits

namespace Certify
namespace Words

abbrev Words := Array Nat

def mem (A : Words) (v : Nat) : Bool := (A.getD (v / 63) 0).testBit (v % 63)

structure Fast where
  vars : Words
  count : Nat
  /-- The clauses that the node implies, only for `Stream.lean`. -/
  clauses : Words := #[]

/-- Adds the words below `q` of `B`, unless they share a bit with `A`. -/
def union (B : Words) : (q : Nat) → Words → Option Words
  | 0, A => some A
  | q + 1, A =>
    let b := B.getD q 0
    if b = 0 then union B q A
    else if h : q < A.size then
      let a := A[q]
      if a &&& b = 0 then union B q (A.set ⟨q, h⟩ (a ||| b)) else none
    else none

def arc (P : Nat → Bool) (R : Array (Option Fast)) : Arc → Words → Nat → Option Fast
  | [], A, c => some { vars := A, count := c }
  | .lit l :: xs, A, c =>
    if h : l.var / 63 < A.size then
      let a := A[l.var / 63]
      let b := 1 <<< (l.var % 63)
      if a &&& b = 0 then arc P R xs (A.set ⟨_, h⟩ (a ||| b)) c else none
    else none
  | .free v :: xs, A, c =>
    if h : v / 63 < A.size then
      let a := A[v / 63]
      let b := 1 <<< (v % 63)
      if a &&& b = 0 then arc P R xs (A.set ⟨_, h⟩ (a ||| b)) (if P v then 2 * c else c) else none
    else none
  | .node j :: xs, A, c =>
    match R.getD j none with
    | none => none
    | some f =>
      match union f.vars f.vars.size A with
      | none => none
      | some A => arc P R xs A (f.count * c)

/-- Is no variable of the word `d`, which is the `q`-th, in `P`? -/
def outside (P : Nat → Bool) (d q : Nat) : Nat → Bool
  | 0 => true
  | r + 1 => (!d.testBit r || !P (63 * q + r)) && outside P d q r

/-- Both sets together, if they only differ outside of `P`. -/
def join (P : Nat → Bool) (B : Words) : (q : Nat) → Words → Option Words
  | 0, A => some A
  | q + 1, A =>
    if h : q < A.size then
      let a := A[q]
      let b := B.getD q 0
      if a = b then join P B q A
      else if (a ^^^ b) < 2 ^ 63 && outside P (a ^^^ b) q 63 then join P B q (A.set ⟨q, h⟩ (a ||| b)) else none
    else none

/-- `exclusive` for arcs whose literals are sorted by variable. -/
def excl (P : Nat → Bool) : (fuel : Nat) → Arc → Arc → Bool
  | 0, _, _ => false
  | _ + 1, [], _ => false
  | _ + 1, _, [] => false
  | f + 1, .lit l :: a, .lit k :: b =>
    if l.var = k.var then (l.pos != k.pos && P l.var) || excl P f a b
    else if l.var < k.var then excl P f a (.lit k :: b) else excl P f (.lit l :: a) b
  | f + 1, .lit l :: a, _ :: b => excl P f (.lit l :: a) b
  | f + 1, _ :: a, b => excl P f a b

def node (P : Nat → Bool) (R : Array (Option Fast)) (k : Nat) : Node → Option Fast
  | [] => none
  | [a] => arc P R a (mkArray k 0) 1
  | a :: b :: n =>
    match arc P R a (mkArray k 0) 1, node P R k (b :: n) with
    | some f, some g =>
      if f.vars.size = g.vars.size && (b :: n).all (fun b => excl P (a.length + b.length) a b || exclusive P a b) then
        match join P g.vars f.vars.size f.vars with
        | some A => some { vars := A, count := f.count + g.count }
        | none => none
      else none
    | _, _ => none

def forgetArc (last : Array Nat) (i : Nat) : Arc → Array (Option Fast) → Array (Option Fast)
  | [], R => R
  | .node j :: a, R => forgetArc last i a (if last.getD j 0 = i then R.setD j none else R)
  | _ :: a, R => forgetArc last i a R

def forget (last : Array Nat) (i : Nat) : Node → Array (Option Fast) → Array (Option Fast)
  | [], R => R
  | a :: n, R => forget last i n (forgetArc last i a R)

def list (A : Words) : List Nat :=
  go A.size []
where
  bits (w q : Nat) : Nat → List Nat → List Nat
    | 0, l => l
    | r + 1, l => bits w q r (if w.testBit r then (63 * q + r) :: l else l)
  go : Nat → List Nat → List Nat
    | 0, l => l
    | q + 1, l => let w := A.getD q 0; go q (if w = 0 then l else bits w q 63 l)

/-- How many variables each node has. Only a hint: with projection there can be more. -/
def sizes (ns : List Node) : Array Nat :=
  ns.foldl (fun s n => s.push (match n with
    | [] => 0
    | a :: _ => a.foldl (fun k x => match x with | .node j => k + s.getD j 0 | _ => k + 1) 0)) (.mkEmpty ns.length)

/-- Keeps the variables of all children but the largest, for `descend`. -/
def keep (sizes : Array Nat) (R : Array (Option Fast)) (H : Array Stored) (n : Node) : Array Stored :=
  n.foldl (fun H a =>
    let (kids, main, _) := a.foldl (fun (k, m, s) x => match x with
      | .node j => let z := sizes.getD j 0; if k = 0 || z > s then (k + 1, j, z) else (k + 1, m, s)
      | _ => (k, m, s)) (0, 0, 0)
    if kids < 2 then H else a.foldl (fun H x => match x with
      | .node j => if j = main then H else
        match H[j]?, R.getD j none with
        | some h, some f => if h.vars.size = 0 then H.setD j ⟨pack (list f.vars), 0⟩ else H
        | _, _ => H
      | _ => H) H) H

abbrev State := Array Stored × Array (Option Fast)

/-- `sizes`: `none` if nobody needs the hints. Inlined, it would run after `R.push` in `run`, which then copies `R`. -/
@[noinline] def hints (sizes : Option (Array Nat)) (R : Array (Option Fast)) (H : Array Stored) (n : Node) : Array Stored :=
  match sizes with
  | none => H
  | some z => keep z R H n

def run (P : Nat → Bool) (k : Nat) (last : Array Nat) (sizes : Option (Array Nat)) : List Node → State → Option State
  | [], s => some s
  | n :: ns, (H, R) =>
    match node P R k n with
    | none => none
    | some f =>
      let H := hints sizes R H n
      run P k last sizes ns (H, forget last R.size n (R.push (some f)))

def allBelow (p : Nat → Bool) : Nat → Bool
  | 0 => true
  | n + 1 => p n && allBelow p n

/-- Only variables up to `n`, and all of those in `P`. -/
def full (P : Nat → Bool) (n : Nat) (A : Words) : Bool :=
  allBelow (fun v => if 0 < v && v ≤ n then !P v || mem A v else !mem A v) (63 * A.size) && n < 63 * A.size

/-- Is this expected to be faster than lists, without much more memory? -/
def pays (n : Nat) (ns : List Node) (last sizes : Array Nat) : Bool :=
  let k := n / 63 + 1
  let (_, arcs, vars, stored) := ns.foldl (fun (i, a, v, s) n =>
    let z := sizes.getD i 0
    (i + 1, a + n.length, v + n.length * z, s + z)) (0, 0, 0, 0)
  let ends := last.foldl (fun e i => if h : i < e.size then e.set ⟨i, h⟩ (e[i] + 1) else e) (mkArray (ns.length + 1) 0)
  let (_, most) := ends.foldl (fun (l, m) e => let l := l + 1; (l - e, max m l)) (0, 0)
  arcs * k ≤ 4 * vars + 2 ^ 24 && most * k * 8 ≤ 2 * stored + 2 ^ 28

/-! ### Correctness -/

theorem getD_eq {A : Words} {q : Nat} (h : q < A.size) : A.getD q 0 = A[q] := by unfold Array.getD; rw [dif_pos h]; rfl

theorem getD_set {A : Words} {q : Nat} (h : q < A.size) (x p : Nat) : (A.set ⟨q, h⟩ x).getD p 0 = if q = p then x else A.getD p 0 := by
  by_cases hp : p < A.size
  · have hs : p < (A.set ⟨q, h⟩ x).size := by rw [Array.size_set]; exact hp
    rw [getD_eq hp, getD_eq hs, Array.getElem_set]
  · have hs : ¬p < (A.set ⟨q, h⟩ x).size := by rw [Array.size_set]; exact hp
    unfold Array.getD
    rw [dif_neg hp, dif_neg hs, if_neg fun e : q = p => hp (e ▸ h)]

theorem mem_set {A : Words} {q : Nat} (h : q < A.size) (x v : Nat) :
    mem (A.set ⟨q, h⟩ x) v = if q = v / 63 then x.testBit (v % 63) else mem A v := by
  unfold mem; rw [getD_set]; split <;> rfl

theorem and_zero {a b : Nat} (h : a &&& b = 0) (i : Nat) : a.testBit i = true → b.testBit i = true → False := fun ha hb => by
  have := Nat.testBit_and a b i
  rw [h, ha, hb, Nat.zero_testBit] at this; cases this

theorem same_var {v x : Nat} (h1 : x / 63 = v / 63) (h2 : x % 63 = v % 63) : v = x := by omega

theorem one_bit (r i : Nat) : (1 <<< r).testBit i = true ↔ i = r := by
  rw [Nat.testBit_shiftLeft, Bool.and_eq_true, decide_eq_true_eq, Nat.testBit_one_eq_true_iff_self_eq_zero]
  exact ⟨fun h => by omega, fun h => ⟨by omega, by omega⟩⟩

theorem add_ok {A : Words} {x : Nat} (h : x / 63 < A.size) (d : A[x / 63] &&& 1 <<< (x % 63) = 0) :
    mem A x = false ∧ ∀ v, mem (A.set ⟨x / 63, h⟩ (A[x / 63] ||| 1 <<< (x % 63))) v = true ↔ v = x ∨ mem A v = true := by
  constructor
  · cases e : mem A x
    · rfl
    · unfold mem at e; rw [getD_eq h] at e; exact (and_zero d _ e ((one_bit _ _).mpr rfl)).elim
  · intro v
    rw [mem_set]
    split
    · rename_i q
      rw [Nat.testBit_or, Bool.or_eq_true, one_bit]
      have : mem A v = A[x / 63].testBit (v % 63) := by unfold mem; rw [← q, getD_eq h]
      rw [this]
      exact ⟨fun k => k.elim .inr fun r => .inl (same_var q r.symm), fun k => k.elim (fun r => .inr (by rw [r])) .inl⟩
    · rename_i q
      exact ⟨.inr, fun k => k.resolve_left fun r => q (by rw [r])⟩

theorem union_ok {B : Words} : ∀ {q : Nat} {A A' : Words}, union B q A = some A' → A'.size = A.size ∧
    ∀ v, (mem A' v = true ↔ (v / 63 < q ∧ mem B v = true) ∨ mem A v = true) ∧ (v / 63 < q → mem B v = true → mem A v = false)
  | 0, A, A', h => by
    cases h
    exact ⟨rfl, fun v => ⟨⟨.inr, fun k => k.resolve_left fun k => Nat.not_lt_zero _ k.1⟩, fun k => absurd k (Nat.not_lt_zero _)⟩⟩
  | q + 1, A, A', h => by
    unfold union at h
    dsimp only at h
    split at h
    · rename_i z
      obtain ⟨s, m⟩ := union_ok h
      have none : ∀ v, mem B v = true → v / 63 ≠ q := fun v hv e => by
        unfold mem at hv; rw [e, z, Nat.zero_testBit] at hv; cases hv
      refine ⟨s, fun v => ⟨(m v).1.trans ⟨fun k => k.imp (fun k => ⟨Nat.lt_succ_of_lt k.1, k.2⟩) id, fun k => k.imp (fun k => ⟨?_, k.2⟩) id⟩,
        fun l k => (m v).2 ?_ k⟩⟩
      · have := none v k.2; omega
      · have := none v k; omega
    · split at h
      · rename_i hq
        split at h
        · rename_i d
          obtain ⟨s, m⟩ := union_ok h
          rw [Array.size_set] at s
          have at_ : ∀ v, v / 63 = q → mem B v = (B.getD q 0).testBit (v % 63) ∧ mem A v = A[q].testBit (v % 63) := fun v e => by
            unfold mem; rw [e, getD_eq hq]; exact ⟨rfl, rfl⟩
          refine ⟨s, fun v => ⟨(m v).1.trans ?_, fun l k => ?_⟩⟩
          · rw [mem_set]
            by_cases e : q = v / 63
            · rw [if_pos e, Nat.testBit_or, Bool.or_eq_true, (at_ v e.symm).1, (at_ v e.symm).2]
              constructor
              · rintro (k | k | k)
                · omega
                · exact .inr k
                · exact .inl ⟨by omega, k⟩
              · rintro (k | k)
                · exact .inr (.inr k.2)
                · exact .inr (.inl k)
            · rw [if_neg e]
              exact ⟨fun k => k.imp (fun k => ⟨by omega, k.2⟩) id, fun k => k.imp (fun k => ⟨by omega, k.2⟩) id⟩
          · by_cases e : v / 63 = q
            · rw [(at_ v e).1] at k; rw [(at_ v e).2]
              cases x : A[q].testBit (v % 63)
              · rfl
              · exact (and_zero d _ x k).elim
            · have := (m v).2 (by omega) k
              rw [mem_set, if_neg fun x => e x.symm] at this; exact this
        · cases h
      · cases h

/-- `f` is what `checkNodes` has as `p`. -/
structure Same (f : Fast) (p : Info) : Prop where
  count : f.count = p.2
  asc : ascending p.1 = true
  mem : ∀ v, v ∈ p.1 ↔ mem f.vars v = true

def AllSame (R : Array (Option Fast)) (infos : Array Stored) : Prop :=
  R.size = infos.size ∧ ∀ (i : Nat) (f : Fast), R[i]? = some (some f) → ∃ s : Stored, infos[i]? = some s ∧ Same f s.info

theorem mem_big {A : Words} {v : Nat} (h : mem A v = true) : v / 63 < A.size := by
  rcases Nat.lt_or_ge (v / 63) A.size with l | l
  · exact l
  · unfold mem Array.getD at h
    rw [dif_neg (Nat.not_lt_of_le l), Nat.zero_testBit] at h; cases h

theorem arc_ok {P : Nat → Bool} {R : Array (Option Fast)} {infos : Array Stored} (hR : AllSame R infos) :
    ∀ {a : Arc} {A : Words} {c : Nat} {vs : List (List Nat)} {f : Fast}, (∀ v, v ∈ vs.join ↔ mem A v = true) → Distinct vs.join →
      (∀ v ∈ vs, Sorted v) → arc P R a A c = some f → f.vars.size = A.size ∧
        ∃ ws, gather P infos a vs c = some (ws, f.count) ∧ (∀ v, v ∈ ws.join ↔ mem f.vars v = true) ∧ Distinct ws.join ∧ ∀ v ∈ ws, Sorted v
  | [], A, c, vs, f, m, d, s, h => by cases h; exact ⟨rfl, vs, rfl, m, d, s⟩
  | x :: a, A, c, vs, f, m, d, s, h => by
    have single : ∀ (y : Nat), mem A y = false → Distinct ([y] :: vs).join := fun y hy =>
      .cons (fun k => by rw [(m y).mp k] at hy; cases hy) d
    have sorted : ∀ (w : List Nat), Sorted w → ∀ v ∈ w :: vs, Sorted v := fun w hw v hv =>
      (List.mem_cons.mp hv).elim (fun e => e ▸ hw) (s v)
    have one : ∀ y : Nat, Sorted [y] := fun y => .cons (fun _ h => absurd h (List.not_mem_nil _)) .nil
    cases x with
    | lit l =>
      unfold arc at h
      split at h
      · rename_i hl
        dsimp only at h
        split at h
        · rename_i dis
          obtain ⟨n, m'⟩ := add_ok hl dis
          have := arc_ok hR (vs := [l.var] :: vs) (fun v => by rw [m' v, ← m v]; exact List.mem_cons) (single _ n) (sorted _ (one _)) h
          rw [Array.size_set] at this
          refine ⟨this.1, ?_⟩
          unfold gather; simp only [checkItem, Nat.one_mul]; exact this.2
        · cases h
      · cases h
    | free y =>
      unfold arc at h
      split at h
      · rename_i hl
        dsimp only at h
        split at h
        · rename_i dis
          obtain ⟨n, m'⟩ := add_ok hl dis
          have := arc_ok hR (vs := [y] :: vs) (fun v => by rw [m' v, ← m v]; exact List.mem_cons) (single _ n) (sorted _ (one _)) h
          rw [Array.size_set] at this
          refine ⟨this.1, ?_⟩
          have k : (if P y then 2 else 1) * c = if P y then 2 * c else c := by cases P y <;> simp
          unfold gather; simp only [checkItem, k]; exact this.2
        · cases h
      · cases h
    | node j =>
      unfold arc at h
      split at h
      · cases h
      · rename_i g hg
        split at h
        · cases h
        · rename_i A' hu
          have hj : R[j]? = some (some g) := by
            unfold Array.getD at hg
            split at hg
            · rename_i l; rw [Array.getElem?_eq_getElem _ _ l]; exact congrArg some hg
            · cases hg
          obtain ⟨st, hs, same⟩ := hR.2 j g hj
          obtain ⟨sz, u⟩ := union_ok hu
          have := arc_ok hR (vs := st.info.1 :: vs) (fun v => ?_) ?_ (sorted _ (ascending_sorted same.asc)) h
          · refine ⟨this.1.trans sz, ?_⟩
            unfold gather; simp only [checkItem, hs, Option.map_some', ← same.count]; exact this.2
          · rw [(u v).1, ← m v]
            show v ∈ st.info.1 ++ vs.join ↔ _
            rw [List.mem_append, same.mem v]
            exact ⟨fun k => k.imp (fun k => ⟨mem_big k, k⟩) id, fun k => k.imp And.right id⟩
          · refine (ascending_distinct same.asc).append d fun v hv hw => ?_
            have hv := (same.mem v).mp hv
            have := (u v).2 (mem_big hv) hv
            rw [(m v).mp hw] at this; cases this

theorem checkArc_same {P R infos} (hR : AllSame R infos) {a : Arc} {k : Nat} {f : Fast} (h : arc P R a (mkArray k 0) 1 = some f) :
    f.vars.size = k ∧ ∃ p, checkArc P infos a = some p ∧ Same f p := by
  have empty : ∀ v, mem (mkArray k 0) v = false := fun v => by
    unfold mem Array.getD
    split
    · rename_i l
      show ((mkArray k 0)[v / 63]).testBit _ = false
      rw [Array.getElem_mkArray]; exact Nat.zero_testBit _
    · exact Nat.zero_testBit _
  obtain ⟨sz, ws, g, m, d, s⟩ := arc_ok hR (vs := []) (fun v => by rw [empty v]; simp) .nil (fun _ h => absurd h (List.not_mem_nil _)) h
  rw [Array.size_mkArray] at sz
  obtain ⟨v, e, a, mv⟩ := checkArc_of_gather g d s
  exact ⟨sz, _, e, rfl, a, fun x => (mv x).trans (m x)⟩

theorem outside_ok {P : Nat → Bool} {d q : Nat} : ∀ {r : Nat}, outside P d q r = true → ∀ i, i < r → d.testBit i = true → P (63 * q + i) = false
  | 0, _, i, hi, _ => absurd hi (Nat.not_lt_zero i)
  | r + 1, h, i, hi, b => by
    unfold outside at h
    simp only [Bool.and_eq_true, Bool.or_eq_true, Bool.not_eq_true'] at h
    by_cases e : i = r
    · subst e; exact h.1.resolve_left fun x => by rw [b] at x; cases x
    · exact outside_ok h.2 i (by omega) b

theorem join_ok {P : Nat → Bool} {B : Words} : ∀ {q : Nat} {A A' : Words}, join P B q A = some A' → A'.size = A.size ∧
    ∀ v, (mem A' v = true ↔ mem A v = true ∨ (v / 63 < q ∧ mem B v = true)) ∧ (v / 63 < q → P v = true → mem A v = mem B v)
  | 0, A, A', h => by
    cases h
    exact ⟨rfl, fun v => ⟨⟨.inl, fun k => k.resolve_right fun k => Nat.not_lt_zero _ k.1⟩, fun k => absurd k (Nat.not_lt_zero _)⟩⟩
  | q + 1, A, A', h => by
    unfold join at h
    split at h
    · rename_i hq
      have at_ : ∀ v, v / 63 = q → mem B v = (B.getD q 0).testBit (v % 63) ∧ mem A v = A[q].testBit (v % 63) := fun v e => by
        unfold mem; rw [e, getD_eq hq]; exact ⟨rfl, rfl⟩
      dsimp only at h
      split at h
      · rename_i eq
        obtain ⟨s, m⟩ := join_ok h
        have same : ∀ v, v / 63 = q → mem A v = mem B v := fun v e => by rw [(at_ v e).1, (at_ v e).2, eq]
        refine ⟨s, fun v => ⟨(m v).1.trans ⟨fun k => k.imp id fun k => ⟨by omega, k.2⟩, fun k => ?_⟩, fun l p => ?_⟩⟩
        · by_cases e : v / 63 = q
          · exact .inl (k.elim id fun k => (same v e).trans k.2)
          · exact k.imp id fun k => ⟨by omega, k.2⟩
        · by_cases e : v / 63 = q
          · exact same v e
          · exact (m v).2 (by omega) p
      · split at h
        · rename_i c
          rw [Bool.and_eq_true] at c
          obtain ⟨s, m⟩ := join_ok h
          rw [Array.size_set] at s
          refine ⟨s, fun v => ⟨(m v).1.trans ?_, fun l p => ?_⟩⟩
          · rw [mem_set]
            by_cases e : q = v / 63
            · rw [if_pos e, Nat.testBit_or, Bool.or_eq_true, (at_ v e.symm).1, (at_ v e.symm).2]
              constructor
              · rintro ((k | k) | k)
                · exact .inl k
                · exact .inr ⟨by omega, k⟩
                · omega
              · rintro (k | k)
                · exact .inl (.inl k)
                · exact .inl (.inr k.2)
            · rw [if_neg e]
              exact ⟨fun k => k.imp id fun k => ⟨by omega, k.2⟩, fun k => k.imp id fun k => ⟨by omega, k.2⟩⟩
          · by_cases e : v / 63 = q
            · rw [(at_ v e).1, (at_ v e).2]
              have o := outside_ok c.2 (v % 63) (Nat.mod_lt _ (by decide))
              have hv : 63 * q + v % 63 = v := by omega
              rw [hv, p, Nat.testBit_xor] at o
              cases x : A[q].testBit (v % 63) <;> cases y : (B.getD q 0).testBit (v % 63) <;> rw [x, y] at o <;>
                first | rfl | exact absurd (o rfl) (by decide)
            · have := (m v).2 (by omega) p
              rw [mem_set, if_neg fun x => e x.symm] at this; exact this
        · cases h
    · cases h

theorem excl_ok {P : Nat → Bool} : ∀ {f : Nat} {a b : Arc}, excl P f a b = true → ∃ l : Lit, Item.lit l ∈ a ∧ P l.var = true ∧ Item.lit l.neg ∈ b
  | 0, _, _, h => by unfold excl at h; cases h
  | f + 1, [], b, h => by cases b <;> simp [excl] at h
  | f + 1, x :: a, [], h => by cases x <;> simp [excl] at h
  | f + 1, .lit l :: a, .lit k :: b, h => by
    unfold excl at h
    split at h
    · rename_i e
      rw [Bool.or_eq_true, Bool.and_eq_true] at h
      cases h with
      | inl h =>
        refine ⟨l, List.mem_cons_self _ _, h.2, ?_⟩
        have : l.neg = k := by
          cases l with | mk v p => cases k with | mk w r =>
          have e : v = w := e
          have n : (p != r) = true := h.1
          subst e
          cases p <;> cases r <;> first | rfl | cases n
        rw [this]; exact List.mem_cons_self _ _
      | inr h => obtain ⟨m, x, y, z⟩ := excl_ok h; exact ⟨m, List.mem_cons_of_mem _ x, y, List.mem_cons_of_mem _ z⟩
    · split at h
      · obtain ⟨m, x, y, z⟩ := excl_ok h; exact ⟨m, List.mem_cons_of_mem _ x, y, z⟩
      · obtain ⟨m, x, y, z⟩ := excl_ok h; exact ⟨m, x, y, List.mem_cons_of_mem _ z⟩
  | f + 1, .lit l :: a, .free _ :: b, h | f + 1, .lit l :: a, .node _ :: b, h => by
    unfold excl at h
    obtain ⟨m, x, y, z⟩ := excl_ok h; exact ⟨m, x, y, List.mem_cons_of_mem _ z⟩
  | f + 1, .free _ :: a, y :: b, h | f + 1, .node _ :: a, y :: b, h => by
    unfold excl at h
    obtain ⟨m, x, y, z⟩ := excl_ok h; exact ⟨m, List.mem_cons_of_mem _ x, y, z⟩

theorem exclusive_of {P : Nat → Bool} {f : Nat} {a b : Arc} (h : (excl P f a b || exclusive P a b) = true) : exclusive P a b = true := by
  rw [Bool.or_eq_true] at h
  refine h.elim (fun h => ?_) id
  obtain ⟨l, x, y, z⟩ := excl_ok h
  exact List.any_eq_true.mpr ⟨_, x, by simp only [y, Bool.true_and]; simpa using z⟩

theorem node_ok {P R infos k} (hR : AllSame R infos) : ∀ {n : Node} {f : Fast}, node P R k n = some f →
    f.vars.size = k ∧ ∃ p, checkNode P infos n = some p ∧ Same f p
  | [], _, h => by cases h
  | [a], _, h => checkArc_same hR h
  | a :: b :: n, r, h => by
    unfold node at h
    split at h
    · rename_i f g hf hg
      obtain ⟨sf, ⟨v, c⟩, ef, af⟩ := checkArc_same hR hf
      obtain ⟨sg, ⟨w, d⟩, eg, ag⟩ := node_ok hR hg
      split at h
      · rename_i cond
        rw [Bool.and_eq_true] at cond
        split at h
        · rename_i A hj
          cases h
          obtain ⟨sA, m⟩ := join_ok hj
          have small : ∀ {x}, mem g.vars x = true → x / 63 < f.vars.size := fun h => by rw [sf, ← sg]; exact mem_big h
          obtain ⟨u, ju, au, mu⟩ := joinVars_some (P := P) af.asc ag.asc fun x p => by
            rw [af.mem x, ag.mem x]
            constructor
            · intro h; rw [← (m x).2 (mem_big h) p]; exact h
            · intro h; rw [(m x).2 (small h) p]; exact h
          have ex : (b :: n).all (exclusive P a) = true :=
            List.all_eq_true.mpr fun y hy => exclusive_of (List.all_eq_true.mp cond.2 y hy)
          refine ⟨sA.trans sf, (u, c + d), ?_, ?_, au, fun x => ?_⟩
          · unfold checkNode; rw [ef, eg]; dsimp only; rw [ju]; dsimp only; rw [if_pos ex]
          · show f.count + g.count = c + d; rw [af.count, ag.count]
          · rw [mu x, (m x).1, af.mem x, ag.mem x]
            exact ⟨fun h => h.imp id fun h => ⟨small h, h⟩, fun h => h.imp id And.right⟩
        · cases h
      · cases h
    · cases h

theorem AllSame.clear {R infos} (h : AllSame R infos) (j : Nat) : AllSame (R.setD j none) infos := by
  refine ⟨by rw [Array.size_setD]; exact h.1, fun i f e => ?_⟩
  unfold Array.setD at e
  split at e
  · rename_i hj
    by_cases q : j = i
    · subst q; rw [Array.getElem?_set_eq] at e; cases e
    · rw [Array.getElem?_set_ne R ⟨j, hj⟩ _ q] at e; exact h.2 i f e
  · exact h.2 i f e

theorem forgetArc_ok {infos last i} : ∀ {a : Arc} {R}, AllSame R infos → AllSame (forgetArc last i a R) infos
  | [], _, h => h
  | .lit _ :: a, _, h => forgetArc_ok (a := a) h
  | .free _ :: a, _, h => forgetArc_ok (a := a) h
  | .node j :: a, R, h => by
    unfold forgetArc
    split
    · exact forgetArc_ok (a := a) (h.clear j)
    · exact forgetArc_ok (a := a) h

theorem forget_ok {infos last i} : ∀ {n : Node} {R}, AllSame R infos → AllSame (forget last i n R) infos
  | [], _, h => h
  | a :: n, _, h => forget_ok (n := n) (forgetArc_ok (a := a) h)

theorem AllSame.push {R infos f p} (h : AllSame R infos) (s : Same f p) : AllSame (R.push (some f)) (infos.push (Info.store p)) := by
  refine ⟨by rw [Array.size_push, Array.size_push, h.1], fun i g e => ?_⟩
  rw [Array.get?_push] at e
  rw [Array.get?_push]
  by_cases q : i = R.size
  · rw [if_pos q] at e
    cases e
    rw [if_pos (q.trans h.1)]; exact ⟨_, rfl, by rw [Info.store_info]; exact s⟩
  · rw [if_neg q] at e
    rw [if_neg fun x => q (x.trans h.1.symm)]; exact h.2 i g e

theorem run_ok {P k last sizes} : ∀ {ns : List Node} {s s' : State} {infos : Array Stored}, AllSame s.2 infos →
    run P k last sizes ns s = some s' → ∃ infos', checkNodes P ns infos = some infos' ∧ AllSame s'.2 infos'
  | [], _, _, infos, h, e => by cases e; exact ⟨infos, rfl, h⟩
  | n :: ns, (H, R), s', infos, h, e => by
    unfold run at e
    split at e
    · cases e
    · rename_i f hf
      obtain ⟨_, p, hp, s⟩ := node_ok h hf
      obtain ⟨r, hr, a⟩ := run_ok (s := (_, forget last R.size n (R.push (some f)))) (forget_ok (h.push s)) e
      exact ⟨r, by unfold checkNodes; rw [hp]; exact hr, a⟩

theorem allBelow_ok {p : Nat → Bool} : ∀ {n}, allBelow p n = true → ∀ i, i < n → p i = true
  | 0, _, _, h => absurd h (Nat.not_lt_zero _)
  | n + 1, h, i, hi => by
    unfold allBelow at h
    rw [Bool.and_eq_true] at h
    by_cases e : i = n
    · rw [e]; exact h.1
    · exact allBelow_ok h.2 i (by omega)

theorem range_ascending : ∀ (n : Nat) (l : List Nat), ascending (l.map (· + 1)) = true → (∀ x ∈ l, n ≤ x) →
    ascending ((List.range.loop n l).map (· + 1)) = true
  | 0, _, h, _ => h
  | n + 1, l, h, g => range_ascending n (n :: l)
      (ascending_cons (fun y hy => by obtain ⟨x, hx, e⟩ := List.mem_map.mp hy; have := g x hx; simp only at e ⊢; omega) h)
      fun x hx => (List.mem_cons.mp hx).elim (fun e => Nat.le_of_eq e.symm) fun m => Nat.le_of_succ_le (g x m)

theorem full_ok {P n f p} (s : Same f p) (h : full P n f.vars = true) :
    p.1.filter P = ((List.range n).map (· + 1)).filter P ∧ p.1.all (fun x => 0 < x && x ≤ n) = true := by
  unfold full at h
  rw [Bool.and_eq_true, decide_eq_true_eq] at h
  have all := allBelow_ok h.1
  have inside : ∀ x ∈ p.1, 0 < x ∧ x ≤ n := fun x hx => by
    have m := (s.mem x).mp hx
    have := all x (by have := mem_big m; omega)
    split at this
    · rename_i c; rwa [Bool.and_eq_true, decide_eq_true_eq, decide_eq_true_eq] at c
    · rw [m] at this; cases this
  refine ⟨ascending_ext (ascending_filter P s.asc) (ascending_filter P (range_ascending n [] rfl fun _ h => absurd h (List.not_mem_nil _)))
    fun x => ?_, List.all_eq_true.mpr fun x hx => by
      rw [Bool.and_eq_true, decide_eq_true_eq, decide_eq_true_eq]; exact inside x hx⟩
  rw [List.mem_filter, List.mem_filter]
  constructor
  · rintro ⟨a, b⟩
    have := inside x a
    exact ⟨List.mem_map.mpr ⟨x - 1, mem_range (by omega), by omega⟩, b⟩
  · rintro ⟨a, b⟩
    obtain ⟨y, hy, e⟩ := List.mem_map.mp a
    have hy := of_mem_range hy
    have e : y + 1 = x := e
    have := all x (by omega)
    have c : (decide (0 < x) && decide (x ≤ n)) = true := by
      rw [Bool.and_eq_true, decide_eq_true_eq, decide_eq_true_eq]; exact ⟨by omega, by omega⟩
    rw [if_pos c, b] at this
    exact ⟨(s.mem x).mpr (by simpa using this), b⟩

/-- `tell`: see `checkNodesIO`. -/
def runIO (tell : String → Nat → Nat → IO Unit) (total : Nat) (P : Nat → Bool) (k : Nat) (last : Array Nat) (sizes : Option (Array Nat)) :
    (pieces : Nat) → (ns : List Node) → (s : State) → IO { r : Option State // ∀ s', r = some s' → ∀ infos, AllSame s.2 infos →
      ∃ infos', checkNodes P ns infos = some infos' ∧ AllSame s'.2 infos' }
  | 0, ns, s => return ⟨run P k last sizes ns s, fun _ e _ h => run_ok h e⟩
  | p + 1, ns, s => do
    tell "structure of the circuit, nodes" s.2.size total
    match h : run P k last sizes (ns.take 4096) s with
    | none => return ⟨none, fun _ e => nomatch e⟩
    | some t =>
      let ⟨r, g⟩ ← runIO tell total P k last sizes p (ns.drop 4096) t
      return ⟨r, fun s' e infos a => by
        obtain ⟨i1, h1, a1⟩ := run_ok a h
        obtain ⟨i2, h2, a2⟩ := g s' e i1 a1
        have := checkNodes_append P (ns.drop 4096) (ns.take 4096) infos
        rw [List.take_append_drop, h1] at this
        exact ⟨i2, this.trans h2, a2⟩⟩

theorem AllSame.empty : AllSame #[] #[] := ⟨rfl, fun i _ e => absurd (lt_of_get e) (Nat.not_lt_zero i)⟩

end Words
end Certify
