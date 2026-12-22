-- SPDX-License-Identifier: MIT

/-
Rule `U` of count proofs: puts in the values of all units, until there is none left.
The search may miss some; what it finds follows from the constraints.
-/
import Certify.Batch
import Certify.Define

namespace Certify
namespace Units

/-- The known values. -/
abbrev Vals := Array (Option Bool)

def val (a : Vals) (x : Nat) : Option Bool := a.getD x none

/-- `f` with the known values put in. -/
def put (a : Vals) (f : Form) : Form :=
  match f with
  | ⟨[v], flip⟩ => match val a v with
    | none => f
    | some b => ⟨[], xor flip b⟩
  | ⟨vs, flip⟩ => ⟨vs.filter fun v => (val a v).isNone, vs.foldl (fun b v => xor b ((val a v).getD false)) flip⟩

/-- Like `norm`, but does not look for repeated forms. -/
def quick (a : Vals) : Con → Con → Option Con
  | acc, [] => some acc.reverse
  | acc, f :: c =>
    let g := put a f
    if g.vars = [] then if g.flip then none else quick a acc c
    else quick a (g :: acc) c

def reduce (a : Vals) (repeats : Bool) (c : Con) : Option Con :=
  if repeats then norm [] (c.map (put a)) else quick a [] c

def reduceAll (a : Vals) (rep : Array Bool) : Nat → List Con → List Con → List Con
  | _, acc, [] => acc.reverse
  | i, acc, c :: R =>
    match reduce a (member rep i) c with
    | some d => reduceAll a rep (i + 1) (d :: acc) R
    | none => reduceAll a rep (i + 1) acc R

/-- A variable is known: constraints with it that may have become a unit go on the queue. -/
def touch : List Nat → Array Nat → List Nat → Array Nat × List Nat
  | [], left, q => (left, q)
  | j :: js, left, q =>
    let n := left.getD j 0
    touch js (left.setD j (n - 1)) (if n ≤ 2 then j :: q else q)

/-- None if a constraint becomes false. -/
def search (A : Array Con) (occ : Array (List Nat)) : (fuel : Nat) → List Nat → Array Nat → Vals → Option Vals
  | 0, _, _, a => some a
  | _, [], _, a => some a
  | n + 1, i :: q, left, a =>
    match A[i]? with
    | none => search A occ n q left a
    | some c =>
      match reduce a true c with
      | some [] => none
      | some [⟨[x], flip⟩] =>
        let (left, q) := touch (occ.getD x []) left q
        search A occ n q left (a.setD x (some !flip))
      | _ => search A occ n q left a

/-- `left` has the number of unknown variables of each constraint, `rep` whether it has one twice. -/
structure Index where
  occ : Array (List Nat)
  last : Array Nat
  left : Array Nat
  rep : Array Bool
  queue : List Nat
  total : Nat

def indexRow (i : Nat) : List Nat → Array (List Nat) → Array Nat → Nat → Bool →
    Array (List Nat) × Array Nat × Nat × Bool
  | [], occ, last, n, r => (occ, last, n, r)
  | v :: vs, occ, last, n, r =>
    let seen := last.getD v 0 == i + 1
    if seen then indexRow i vs occ last n true
    else
      let l := occ.getD v []
      indexRow i vs (occ.setD v (i :: l)) (last.setD v (i + 1)) (n + 1) r

def index : Nat → List Con → Index → Index
  | _, [], s => s
  | i, c :: R, ⟨occ, last, left, rep, queue, total⟩ =>
    let (occ, last, n, r) := indexRow i (c.bind Form.vars) occ last 0 false
    index (i + 1) R ⟨occ, last, left.push n, rep.push r, if n ≤ 1 then i :: queue else queue, total + n + 1⟩

def run (V : List Nat) (R : List Con) : Option (List Nat × List Con) :=
  let size := V.foldl max 0 + 1
  let s := index 0 R ⟨mkArray size [], mkArray size 0, #[], #[], [], 1⟩
  match search (ofList R) s.occ s.total s.queue s.left (mkArray size none) with
  | none => some (V, [[]])
  | some a => some (V.filter fun v => !(val a v).isSome, reduceAll a s.rep 0 [] R)

/-! ### Values -/

theorem val_empty (n x : Nat) : val (mkArray n none) x = none := by
  unfold val Array.getD; split
  · exact Array.getElem_mkArray n none _
  · rfl

theorem val_setD {a : Vals} {x y : Nat} {o : Option Bool} {b : Bool} (h : val (a.setD x o) y = some b) :
    (y = x ∧ o = some b) ∨ val a y = some b := by
  unfold Array.setD at h
  split at h
  · rename_i hx
    unfold val Array.getD at *
    split at h
    · rename_i hy
      rw [Array.size_set] at hy
      rw [dif_pos hy]
      have := Array.get_set a ⟨x, hx⟩ y hy o
      by_cases e : x = y
      · rw [if_pos e] at this; exact .inl ⟨e.symm, this.symm.trans h⟩
      · rw [if_neg e] at this; exact .inr (this.symm.trans h)
    · cases h
  · exact .inr h

def Agree (a : Vals) (σ : Assign) : Prop := ∀ x b, val a x = some b → σ x = b

theorem put_long {σ : Assign} {p q : Nat → Bool} (h : ∀ v, p v = false → σ v = q v) (hp : ∀ v, p v = true → q v = false) :
    ∀ (vs : List Nat) (flip : Bool),
      xor (parity σ (vs.filter p)) (vs.foldl (fun b v => xor b (q v)) flip) = xor (parity σ vs) flip
  | [], _ => rfl
  | v :: vs, flip => by
    simp only [List.filter, List.foldl]
    cases e : p v
    · simp only [parity, put_long h hp vs, h v e]
      cases parity σ vs <;> cases flip <;> cases q v <;> rfl
    · simp only [parity, hp v e, Bool.xor_assoc, put_long h hp vs, Bool.xor_false]

theorem put_eval {a : Vals} {σ : Assign} (h : Agree a σ) (f : Form) : (put a f).eval σ = f.eval σ := by
  unfold put
  split
  · rename_i v flip
    split
    · rfl
    · rename_i b e
      simp only [Form.eval, parity, h v b e]
      cases b <;> cases flip <;> rfl
  · refine put_long (fun v e => ?_) (fun v e => ?_) _ _
    · cases hv : val a v with
      | none => rw [hv] at e; cases e
      | some b => exact h v b hv
    · cases hv : val a v with
      | none => rfl
      | some b => rw [hv] at e; cases e

theorem put_mem {a : Vals} {f : Form} {z : Nat} (h : z ∈ (put a f).vars) : z ∈ f.vars ∧ val a z = none := by
  unfold put at h
  split at h
  · rename_i v flip
    split at h
    · rename_i e
      exact ⟨h, by rw [List.mem_singleton.mp h]; exact e⟩
    · cases h
  · have := List.mem_filter.mp h
    exact ⟨this.1, by simpa using this.2⟩

/-! ### Constraints -/

theorem map_put_eval {a : Vals} {σ : Assign} (h : Agree a σ) (c : Con) : Con.eval (c.map (put a)) σ = Con.eval c σ := by
  unfold Con.eval
  induction c with
  | nil => rfl
  | cons f c ih => simp only [List.map_cons, List.any_cons, put_eval h, ih]

theorem quick_eval {a : Vals} {σ : Assign} (h : Agree a σ) : ∀ c acc : Con,
    optEval σ (quick a acc c) = (Con.eval acc σ || Con.eval c σ)
  | [], acc => by
    show Con.eval acc.reverse σ = _
    apply Bool.eq_iff_iff.mpr; simp [Con.eval, List.any_eq_true]
  | f :: c, acc => by
    have hc : Con.eval (f :: c) σ = ((put a f).eval σ || Con.eval c σ) := by rw [put_eval h]; rfl
    unfold quick
    simp only
    by_cases hv : (put a f).vars = []
    · have e : (put a f).eval σ = (put a f).flip := by simp [Form.eval, hv, parity]
      rw [if_pos hv, hc, e]
      by_cases hf : (put a f).flip = true
      · rw [if_pos hf, hf]; simp [optEval]
      · rw [if_neg hf, quick_eval h c acc]; simp [hf]
    · rw [if_neg hv, quick_eval h c, hc]
      show (((put a f).eval σ || Con.eval acc σ) || _) = _
      cases (put a f).eval σ <;> cases Con.eval acc σ <;> rfl

theorem quick_mem {a : Vals} {g : Form} : ∀ {c acc d : Con}, quick a acc c = some d → g ∈ d →
    g ∈ acc ∨ ∃ f ∈ c, g = put a f
  | [], acc, d, h, m => by cases h; exact .inl (List.mem_reverse.mp m)
  | f :: c, acc, d, h, m => by
    have up : (∃ e ∈ c, g = put a e) → ∃ e ∈ f :: c, g = put a e := fun ⟨e, he, h⟩ =>
      ⟨e, List.mem_cons_of_mem _ he, h⟩
    unfold quick at h
    simp only at h
    split at h
    · split at h
      · cases h
      · exact (quick_mem h m).imp_right up
    · cases quick_mem h m with
      | inr h => exact .inr (up h)
      | inl h =>
        cases List.mem_cons.mp h with
        | inl e => exact .inr ⟨f, List.mem_cons_self _ _, e⟩
        | inr h => exact .inl h

theorem reduce_eval {a : Vals} {σ : Assign} (h : Agree a σ) (r : Bool) (c : Con) :
    optEval σ (reduce a r c) = Con.eval c σ := by
  unfold reduce
  split
  · rw [norm_eval, map_put_eval h]; rfl
  · rw [quick_eval h]; rfl

theorem reduce_mem {a : Vals} {r : Bool} {c d : Con} {g : Form} {z : Nat} (h : reduce a r c = some d) (hg : g ∈ d)
    (hz : z ∈ g.vars) : (∃ f ∈ c, z ∈ f.vars) ∧ val a z = none := by
  have key : ∃ f ∈ c, g = put a f := by
    unfold reduce at h
    split at h
    · obtain ⟨f, hf, e⟩ := List.mem_map.mp ((norm_mem h hg).resolve_left (List.not_mem_nil _))
      exact ⟨f, hf, e.symm⟩
    · exact (quick_mem h hg).resolve_left (List.not_mem_nil _)
  obtain ⟨f, hf, e⟩ := key
  subst e
  exact ⟨⟨f, hf, (put_mem hz).1⟩, (put_mem hz).2⟩

theorem reduceAll_eval {a : Vals} {rep : Array Bool} {σ : Assign} (h : Agree a σ) : ∀ (R acc : List Con) (i : Nat),
    evalAll (reduceAll a rep i acc R) σ = (evalAll acc σ && evalAll R σ)
  | [], acc, _ => by simp only [reduceAll, evalAll_reverse]; simp [evalAll]
  | c :: R, acc, i => by
    have hn := reduce_eval h (member rep i) c
    have hc : evalAll (c :: R) σ = (c.eval σ && evalAll R σ) := rfl
    unfold reduceAll
    split
    · rename_i d hd
      rw [hd] at hn
      have hn : Con.eval d σ = c.eval σ := hn
      rw [reduceAll_eval h R, hc]
      show ((Con.eval d σ && evalAll acc σ) && _) = _
      rw [hn]
      cases c.eval σ <;> cases evalAll acc σ <;> rfl
    · rename_i hd
      rw [hd] at hn
      have hn : c.eval σ = true := hn.symm
      rw [reduceAll_eval h R, hc, hn, Bool.true_and]

theorem reduceAll_mem {a : Vals} {rep : Array Bool} {d : Con} : ∀ {R acc : List Con} {i : Nat},
    d ∈ reduceAll a rep i acc R → d ∈ acc ∨ ∃ c ∈ R, ∃ r, reduce a r c = some d
  | [], acc, _, h => .inl (List.mem_reverse.mp h)
  | c :: R, acc, i, h => by
    have up : (∃ e ∈ R, ∃ r, reduce a r e = some d) → ∃ e ∈ c :: R, ∃ r, reduce a r e = some d :=
      fun ⟨e, he, h⟩ => ⟨e, List.mem_cons_of_mem _ he, h⟩
    unfold reduceAll at h
    split at h
    · rename_i d' hd
      cases reduceAll_mem h with
      | inr h => exact .inr (up h)
      | inl h =>
        cases List.mem_cons.mp h with
        | inl e => exact .inr ⟨c, List.mem_cons_self _ _, _, e ▸ hd⟩
        | inr h => exact .inl h
    · exact (reduceAll_mem h).imp_right up

/-! ### The search -/

structure Implied (V : List Nat) (R : List Con) (a : Vals) : Prop where
  agree : ∀ σ, evalAll R σ = true → Agree a σ
  known : ∀ x b, val a x = some b → x ∈ V

def Found (V : List Nat) (R : List Con) : Option Vals → Prop
  | none => ∀ σ, evalAll R σ = false
  | some a => Implied V R a

theorem search_ok {V : List Nat} {R : List Con} {occ : Array (List Nat)} (ho : Over V R) :
    ∀ {fuel : Nat} {q : List Nat} {left : Array Nat} {a : Vals}, Implied V R a →
      Found V R (search (ofList R) occ fuel q left a)
  | 0, _, _, _, ha => by simp only [search]; exact ha
  | n + 1, [], _, _, ha => by simp only [search]; exact ha
  | n + 1, i :: q, left, a, ha => by
    simp only [search]
    split
    · exact search_ok ho ha
    · rename_i c hc
      have hc : c ∈ R := by
        rw [ofList_eq, Array.getElem?_eq_data_get?] at hc; exact mem_get (i := i) (by simpa using hc)
      have ev : ∀ σ, evalAll R σ = true → optEval σ (reduce a true c) = true := fun σ h => by
        rw [reduce_eval (ha.agree σ h)]; exact evalAll_iff.mp h c hc
      split
      · rename_i e
        intro σ
        cases h : evalAll R σ
        · rfl
        · have := ev σ h; rw [e] at this; cases this
      · rename_i x flip e
        refine search_ok ho ⟨fun σ h y b hy => ?_, fun y b hy => ?_⟩
        · cases val_setD hy with
          | inr hy => exact ha.agree σ h y b hy
          | inl hy =>
            obtain ⟨rfl, hb⟩ := hy
            cases hb
            have := ev σ h
            rw [e] at this
            simp only [optEval, Con.eval, List.any_cons, List.any_nil, Form.eval, parity] at this
            revert this
            cases σ y <;> cases flip <;> decide
        · cases val_setD hy with
          | inr hy => exact ha.known y b hy
          | inl hy =>
            obtain ⟨rfl, _⟩ := hy
            obtain ⟨⟨f, hf, hv⟩, _⟩ := reduce_mem e (List.mem_cons_self _ _) (List.mem_cons_self _ _)
            exact ho c hc f hf _ hv
      · exact search_ok ho ha

/-- `x` has its known value. -/
def fact (a : Vals) (x : Nat) : Form := ⟨[x], !(val a x).getD true⟩

theorem fact_eval {a : Vals} {σ : Assign} {x : Nat} {b : Bool} (h : val a x = some b) :
    (fact a x).eval σ = true ↔ σ x = b := by
  simp only [fact, Form.eval, parity, h, Option.getD]
  cases σ x <;> cases b <;> decide

theorem run_ok {V V' : List Nat} {R R' : List Con} (h : run V R = some (V', R')) (hf : Fresh V) (ho : Over V R) :
    Define.Keeps V R V' R' := by
  unfold run at h
  simp only at h
  generalize index 0 R _ = s at h
  have start : Implied V R (mkArray (V.foldl max 0 + 1) none) :=
    ⟨fun _ _ x b h => (by rw [val_empty] at h; cases h), fun x b h => (by rw [val_empty] at h; cases h)⟩
  have hs := search_ok (occ := s.occ) ho (fuel := s.total) (q := s.queue) (left := s.left) start
  split at h
  · rename_i e
    rw [e] at hs
    cases h
    refine ⟨hf, fun c hc f hf => ?_, fun σ => ?_⟩
    · rw [List.mem_singleton.mp hc] at hf; cases hf
    · rw [show evalAll R = fun _ => false from funext hs]; rfl
  · rename_i a e
    rw [e] at hs
    have hs : Implied V R a := hs
    cases h
    have mem : ∀ c ∈ reduceAll a s.rep 0 [] R, ∀ f ∈ c, ∀ v ∈ f.vars, v ∈ V ∧ val a v = none := fun c hc f hf v hv => by
      obtain ⟨d, hd, r, hr⟩ := (reduceAll_mem hc).resolve_left (List.not_mem_nil _)
      obtain ⟨⟨g, hg, hm⟩, hn⟩ := reduce_mem hr hf hv
      exact ⟨ho d hd g hg v hm, hn⟩
    have isv : ∀ x, x ∈ V.filter (fun v => (val a v).isSome) → ∃ b, val a x = some b := fun x m =>
      Option.isSome_iff_exists.mp (List.mem_filter.mp m).2
    refine ⟨hf.filter _, fun c hc f hf v hv => ?_, fun σ => ?_⟩
    · have := mem c hc f hf v hv
      exact List.mem_filter.mpr ⟨this.1, by rw [this.2]; rfl⟩
    · rw [count_perm (perm_partition (fun v => (val a v).isSome) V)]
      have e : evalAll R = fun σ => (V.filter fun v => (val a v).isSome).all (fun x => (fact a x).eval σ) &&
          evalAll (reduceAll a s.rep 0 [] R) σ := funext fun τ => by
        cases ha : (V.filter fun v => (val a v).isSome).all fun x => (fact a x).eval τ
        · cases hR : evalAll R τ
          · rfl
          · have : ((V.filter fun v => (val a v).isSome).all fun x => (fact a x).eval τ) = true :=
              List.all_eq_true.mpr fun x m => by
                obtain ⟨b, hb⟩ := isv x m
                exact (fact_eval hb).mpr (hs.agree τ hR x b hb)
            rw [ha] at this; cases this
        · rw [reduceAll_eval fun x b hb => ?_]
          · rfl
          · exact (fact_eval hb).mp (List.all_eq_true.mp ha x
              (List.mem_filter.mpr ⟨hs.known x b hb, by rw [hb]; rfl⟩))
      rw [e]
      refine count_batch (G := fact a) (hf.filter _) (fun x m n => ?_) (fun x _ => ?_)
        (fun x _ y _ hy => List.mem_singleton.mp hy) (fun _ _ => rfl) (fun x m τ b => ?_) σ
      · have h1 := (List.mem_filter.mp m).2
        have h2 := (List.mem_filter.mp n).2
        rw [h1] at h2; cases h2
      · simp only [fact, occurs, if_pos]
      · refine Define.evalAll_upd (fun c hc f hf v hv e => ?_) τ b
        obtain ⟨t, ht⟩ := isv x m
        rw [← e, (mem c hc f hf v hv).2] at ht; cases ht

/-! ### Tests -/

private def cl (l : List Int) : Con := l.map fun x => ⟨[x.natAbs], x < 0⟩
private def par (vs : List Nat) (flip := false) : Con := [⟨vs, flip⟩]

#guard run [1, 2, 3, 4, 5] [cl [-3, 4, 5], cl [-1, 2], cl [1], cl [5, -2, 3, 4]] =
  some ([3, 4, 5], [cl [-3, 4, 5], cl [5, 3, 4]])
-- a chain against the order
#guard run [1, 2, 3, 4, 5] [cl [-4, 5, 1], cl [-3, 4], cl [-2, 3], cl [-1, 2], cl [1], cl [-4, 5]] = some ([], [])
#guard run [1, 2, 3] [cl [1], cl [-1, 2], cl [-2, -1], cl [3]] = some ([1, 2, 3], [[]])
#guard run [1, 2] [cl [1], [], cl [2]] = some ([1, 2], [[]])
#guard run [1, 2] [cl [1], cl [-1]] = some ([1, 2], [[]])
#guard run [1, 2] [cl [1], cl [1], cl [1, 2]] = some ([2], [])
-- repeated and opposite literals
#guard run [1, 2, 3, 4] [cl [2, 2], cl [3, -3], cl [4, 3, 4], cl [3, 4]] = some ([1, 3, 4], [cl [4, 3], cl [3, 4]])
#guard run [1, 2, 3] [cl [1], cl [2, -1, 2]] = some ([3], [])
-- parity: x1 = 1, x1 + x2 = 1, x2 + x3 + x4 = 0, (x3 + x2 or x3 + x1 + 1), (x1 + x5, x6)
#guard run [1, 2, 3, 4, 5, 6] [par [1], par [1, 2], par [2, 3, 4] true, [⟨[1, 5], false⟩, ⟨[6], false⟩]] =
  some ([3, 4, 5, 6], [par [3, 4] true, [⟨[5], true⟩, ⟨[6], false⟩]])
#guard run [1, 2, 3] [par [1], [⟨[2, 3], false⟩, ⟨[1, 2, 3], true⟩]] = some ([2, 3], [par [2, 3]])
#guard run [1, 2, 3] [par [1], par [2], [⟨[1, 3], false⟩, ⟨[2, 3], false⟩]] = some ([], [])
#guard run [1, 2] [par [1], par [2], par [1, 2]] = some ([1, 2], [[]])
#guard run [] [] = some ([], [])

end Units
end Certify
