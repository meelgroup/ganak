-- SPDX-License-Identifier: MIT

/-
Rule `b` of count proofs: sums the variables out of tables of numbers, one after the other.
The proof only has the order of the variables, all tables are computed here.
-/
import Certify.Constraint
import Certify.Marks

namespace Certify

structure Elim where
  /-- Constraints with more forms are cut with new variables; 0 cuts none. -/
  cut : Nat
  /-- The variables to sum out, in order. No constraint may have any other. -/
  order : List Nat
deriving Repr

namespace Elim

def maxWidth : Nat := 20

/-! ### Sums over assignments -/

def sum : List Nat → (Assign → Nat) → Assign → Nat
  | [], f, σ => f σ
  | v :: vs, f, σ => sum vs f (upd σ v true) + sum vs f (upd σ v false)

theorem sum_count (f : Assign → Bool) : ∀ (V : List Nat) (σ : Assign), sum V (fun τ => (f τ).toNat) σ = count V f σ
  | [], _ => rfl
  | v :: V, σ => by simp only [sum, count, sum_count f V]

theorem sum_add (f g : Assign → Nat) : ∀ (V : List Nat) (σ : Assign),
    sum V f σ + sum V g σ = sum V (fun τ => f τ + g τ) σ
  | [], _ => rfl
  | v :: V, σ => by simp only [sum, ← sum_add f g V]; omega

theorem sum_const (k : Nat) : ∀ (V : List Nat) (σ : Assign), sum V (fun _ => k) σ = k * 2 ^ V.length
  | [], _ => by simp [sum]
  | v :: V, σ => by
    simp only [sum, sum_const k V, List.length_cons, Nat.pow_succ, ← Nat.mul_assoc]; omega

theorem sum_upd {f : Assign → Nat} {x : Nat} {b : Bool} : ∀ {V : List Nat} (σ : Assign), x ∉ V →
    sum V f (upd σ x b) = sum V (fun τ => f (upd τ x b)) σ
  | [], _, _ => rfl
  | v :: V, σ, h => by
    have hv : v ≠ x := fun e => h (e ▸ List.mem_cons_self _ _)
    have hV : x ∉ V := fun m => h (List.mem_cons_of_mem _ m)
    simp only [sum]
    rw [← sum_upd _ hV, ← sum_upd _ hV, upd_comm σ hv true b, upd_comm σ hv false b]

/-- One variable is summed out. -/
theorem sum_out {f g : Assign → Nat} {x : Nat} {V : List Nat} (hx : x ∉ V)
    (h : ∀ τ, f (upd τ x true) + f (upd τ x false) = g τ) (σ : Assign) : sum (x :: V) f σ = sum V g σ := by
  show sum V f (upd σ x true) + sum V f (upd σ x false) = _
  rw [sum_upd σ hx, sum_upd σ hx, sum_add]
  congr 1; funext τ; exact h τ

/-! ### Arrays -/

def build (n : Nat) (f : Nat → Nat) : Array Nat := Array.ofFn (n := n) fun i => f i.val

theorem build_get {n i : Nat} {f : Nat → Nat} (h : i < n) : (build n f).getD i 0 = f i := by
  have hs : i < (build n f).size := by simpa [build] using h
  unfold Array.getD
  rw [dif_pos hs]
  exact Array.getElem_ofFn _ _ hs

theorem build_size (n : Nat) (f : Nat → Nat) : (build n f).size = n := by simp [build]

/-- The number of the cell for `σ`, the first variable is the lowest bit. -/
def idx (σ : Assign) : List Nat → Nat
  | [] => 0
  | v :: vs => (σ v).toNat + 2 * idx σ vs

theorem idx_lt (σ : Assign) : ∀ vs : List Nat, idx σ vs < 2 ^ vs.length
  | [] => by simp [idx]
  | v :: vs => by
    have := idx_lt σ vs
    simp only [idx, List.length_cons, Nat.pow_succ]
    cases σ v <;> simp [Bool.toNat] <;> omega

theorem half (b : Bool) (k : Nat) : (b.toNat + 2 * k) / 2 = k := by cases b <;> simp [Bool.toNat] <;> omega
theorem low (b : Bool) (k : Nat) : (b.toNat + 2 * k) % 2 = b.toNat := by cases b <;> simp [Bool.toNat] <;> omega

theorem idx_agree {σ τ : Assign} : ∀ {vs : List Nat}, (∀ v ∈ vs, σ v = τ v) → idx σ vs = idx τ vs
  | [], _ => rfl
  | v :: vs, h => by
    simp only [idx, h v (List.mem_cons_self _ _), idx_agree fun w m => h w (List.mem_cons_of_mem _ m)]

def pos : List Nat → Nat → Nat
  | [], _ => 0
  | u :: s, v => if u = v then 0 else pos s v + 1

theorem testBit_idx {σ : Assign} {v : Nat} : ∀ {s : List Nat}, v ∈ s → (idx σ s).testBit (pos s v) = σ v
  | u :: s, h => by
    unfold pos idx
    by_cases e : u = v
    · rw [if_pos e, Nat.testBit_zero, low, e]; cases σ v <;> rfl
    · rw [if_neg e, Nat.testBit_add_one, half]
      exact testBit_idx ((List.mem_cons.mp h).resolve_left (Ne.symm e))

def relabel (p : Nat → Nat) (c : Con) : Con := c.map fun f => ⟨f.vars.map p, f.flip⟩

theorem parity_map {σ τ : Assign} {p : Nat → Nat} : ∀ {vs : List Nat}, (∀ v ∈ vs, τ (p v) = σ v) →
    parity τ (vs.map p) = parity σ vs
  | [], _ => rfl
  | v :: vs, h => by
    simp only [List.map_cons, parity, h v (List.mem_cons_self _ _),
      parity_map fun w m => h w (List.mem_cons_of_mem _ m)]

theorem relabel_eval {σ τ : Assign} {p : Nat → Nat} : ∀ {c : Con}, (∀ f ∈ c, ∀ v ∈ f.vars, τ (p v) = σ v) →
    (relabel p c).eval τ = c.eval σ
  | [], _ => rfl
  | f :: c, h => by
    show (xor (parity τ (f.vars.map p)) f.flip || (relabel p c).eval τ) = (f.eval σ || Con.eval c σ)
    rw [parity_map (h f (List.mem_cons_self _ _)), relabel_eval fun g m => h g (List.mem_cons_of_mem _ m)]; rfl

theorem relabel_all {σ τ : Assign} {p : Nat → Nat} : ∀ {R : List Con},
    (∀ c ∈ R, ∀ f ∈ c, ∀ v ∈ f.vars, τ (p v) = σ v) → evalAll (R.map (relabel p)) τ = evalAll R σ
  | [], _ => rfl
  | c :: R, h => by
    show ((relabel p c).eval τ && evalAll (R.map (relabel p)) τ) = (c.eval σ && evalAll R σ)
    rw [relabel_eval (h c (List.mem_cons_self _ _)), relabel_all fun d m => h d (List.mem_cons_of_mem _ m)]

structure Table where
  vars : List Nat
  cells : Array Nat

def Table.eval (t : Table) (σ : Assign) : Nat := t.cells.getD (idx σ t.vars) 0

def prod : List Table → Assign → Nat
  | [], _ => 1
  | t :: ts, σ => t.eval σ * prod ts σ

def weight : List Nat → Nat → Nat
  | [], _ => 0
  | u :: us, v => (if u = v then 1 else 0) + 2 * weight us v

/-- For each cell over the scope the cell of a table, given the weight of each scope variable in it. -/
def proj : List Nat → Array Nat
  | [] => build 1 fun _ => 0
  | w :: ws =>
    let q := proj ws
    build (2 * q.size) fun i => q.getD (i / 2) 0 + if i % 2 = 1 then w else 0

def lin (σ : Assign) (w : Nat → Nat) : List Nat → Nat
  | [] => 0
  | v :: s => lin σ w s + if (σ v).toNat = 1 then w v else 0

theorem proj_size : ∀ ws : List Nat, (proj ws).size = 2 ^ ws.length
  | [] => by simp [proj, build_size]
  | w :: ws => by simp only [proj, build_size, proj_size ws, List.length_cons, Nat.pow_succ]; omega

theorem proj_get (σ : Assign) (w : Nat → Nat) : ∀ s : List Nat, (proj (s.map w)).getD (idx σ s) 0 = lin σ w s
  | [] => build_get (by simp [idx])
  | v :: s => by
    have := idx_lt σ (v :: s)
    simp only [List.map_cons, proj]
    rw [build_get (by rw [proj_size, List.length_map]; simp only [List.length_cons, Nat.pow_succ] at this; omega)]
    simp only [idx, lin, half, low, proj_get σ w s]

theorem lin_zero (σ : Assign) : ∀ s, lin σ (fun _ => 0) s = 0
  | [] => rfl
  | v :: s => by simp only [lin, lin_zero σ s]; split <;> rfl

theorem lin_double (σ : Assign) (e w : Nat → Nat) : ∀ s, lin σ (fun v => e v + 2 * w v) s = lin σ e s + 2 * lin σ w s
  | [] => rfl
  | v :: s => by simp only [lin, lin_double σ e w s]; split <;> omega

theorem lin_miss (σ : Assign) {u : Nat} : ∀ {s}, u ∉ s → lin σ (fun v => if u = v then 1 else 0) s = 0
  | [], _ => rfl
  | v :: s, h => by
    have h1 : u ≠ v := fun e => h (e ▸ List.mem_cons_self _ _)
    simp only [lin, lin_miss σ fun m => h (List.mem_cons_of_mem _ m), if_neg h1]; split <;> rfl

theorem lin_one (σ : Assign) {u : Nat} : ∀ {s}, Fresh s → u ∈ s →
    lin σ (fun v => if u = v then 1 else 0) s = (σ u).toNat
  | v :: s, hf, h => by
    simp only [lin]
    by_cases e : u = v
    · subst e
      rw [lin_miss σ hf.1, if_pos rfl]; cases σ u <;> rfl
    · rw [lin_one σ hf.2 ((List.mem_cons.mp h).resolve_left e), if_neg e]; split <;> rfl

theorem lin_idx (σ : Assign) {s : List Nat} (hf : Fresh s) : ∀ {us : List Nat}, (∀ u ∈ us, u ∈ s) →
    lin σ (weight us) s = idx σ us
  | [], _ => lin_zero σ s
  | u :: us, h => by
    show lin σ (fun v => (if u = v then 1 else 0) + 2 * weight us v) s = _
    rw [lin_double, lin_one σ hf (h u (List.mem_cons_self _ _)),
      lin_idx σ hf fun w m => h w (List.mem_cons_of_mem _ m)]; rfl

def mul (out ix cells : Array Nat) : Array Nat :=
  build out.size fun i =>
    let o := out.getD i 0
    if o = 0 then 0 else o * cells.getD (ix.getD i 0) 0

def mulAll (s : List Nat) : Array Nat → List Table → Array Nat
  | out, [] => out
  | out, t :: ts => mulAll s (mul out (proj (s.map (weight t.vars))) t.cells) ts

theorem mulAll_size {s : List Nat} : ∀ (ts : List Table) (out : Array Nat), (mulAll s out ts).size = out.size
  | [], _ => rfl
  | t :: ts, out => by unfold mulAll; rw [mulAll_size ts]; exact build_size _ _

theorem mulAll_get {σ : Assign} {s : List Nat} (hf : Fresh s) : ∀ {ts : List Table} {out : Array Nat},
    out.size = 2 ^ s.length → (∀ t ∈ ts, ∀ v ∈ t.vars, v ∈ s) →
    (mulAll s out ts).getD (idx σ s) 0 = out.getD (idx σ s) 0 * prod ts σ
  | [], _, _, _ => by simp [mulAll, prod]
  | t :: ts, out, hs, h => by
    unfold mulAll
    rw [mulAll_get hf (by unfold mul; rw [build_size, hs]) fun u m => h u (List.mem_cons_of_mem _ m)]
    unfold mul
    rw [build_get (by rw [hs]; exact idx_lt σ s), proj_get, lin_idx σ hf (h t (List.mem_cons_self _ _))]
    simp only [prod, Table.eval]
    split
    · rename_i e; rw [e]; simp
    · rw [Nat.mul_assoc]

/-! ### Summing out one variable -/

/-- Everything in the bucket of a variable, as a function. -/
def bucket (cs : List Con) (ts : List Table) (σ : Assign) : Nat := (evalAll cs σ).toNat * prod ts σ

/-- The other variables, not all of them if there are too many. -/
def collect (x : Nat) : List Nat → List Nat → List Nat
  | s, [] => s
  | s, v :: vs =>
    if v = x ∨ s.length > maxWidth ∨ s.contains v then collect x s vs else collect x (v :: s) vs

theorem collect_fresh {x : Nat} : ∀ {vs s : List Nat}, Fresh (x :: s) → Fresh (x :: collect x s vs)
  | [], _, h => h
  | v :: vs, s, h => by
    unfold collect
    split
    · exact collect_fresh h
    · rename_i hn
      refine collect_fresh ⟨fun m => ?_, fun m => hn (.inr (.inr (by simpa using m))), h.2⟩
      cases List.mem_cons.mp m with
      | inl e => exact hn (.inl e.symm)
      | inr m => exact h.1 m

def sumOut (x : Nat) (cs : List Con) (ts : List Table) : Option Table :=
  let s := collect x [] (cs.bind (·.bind (·.vars)) ++ ts.bind (·.vars))
  let full := x :: s
  if s.length ≤ maxWidth ∧ cs.all (·.within full.contains) ∧ ts.all (·.vars.all full.contains) then
    let cs' := cs.map (relabel (pos full))
    let all := mulAll full (build (2 ^ full.length) fun i => (evalAll cs' i.testBit).toNat) ts
    some ⟨s, build (2 ^ s.length) fun i => all.getD (1 + 2 * i) 0 + all.getD (2 * i) 0⟩
  else none

theorem sumOut_eval {x : Nat} {cs : List Con} {ts : List Table} {t : Table} (h : sumOut x cs ts = some t) (σ : Assign) :
    bucket cs ts (upd σ x true) + bucket cs ts (upd σ x false) = t.eval σ := by
  unfold sumOut at h
  simp only at h
  have hf := collect_fresh (x := x) (s := []) (vs := cs.bind (·.bind (·.vars)) ++ ts.bind (·.vars))
    ⟨List.not_mem_nil x, trivial⟩
  revert h hf
  generalize collect x [] _ = s
  intro h hf
  split at h
  · rename_i hc
    obtain ⟨_, h1, h2⟩ := hc
    cases h
    have h1 : ∀ c ∈ cs, ∀ f ∈ c, ∀ v ∈ f.vars, v ∈ x :: s := fun c m f hf v hv =>
      List.elem_iff.mp (Con.within_iff.mp (List.all_eq_true.mp h1 c m) f hf v hv)
    have h2 : ∀ t ∈ ts, ∀ v ∈ t.vars, v ∈ x :: s := fun t m v hv =>
      List.elem_iff.mp (List.all_eq_true.mp (List.all_eq_true.mp h2 t m) v hv)
    have key : ∀ τ : Assign, (mulAll (x :: s) (build (2 ^ (x :: s).length) fun i =>
        (evalAll (cs.map (relabel (pos (x :: s)))) i.testBit).toNat) ts).getD (idx τ (x :: s)) 0 = bucket cs ts τ := by
      intro τ
      rw [mulAll_get hf (build_size _ _) h2, build_get (idx_lt τ _),
        relabel_all (σ := τ) fun c m f hf v hv => testBit_idx (h1 c m f hf v hv)]; rfl
    have cell : ∀ b, idx (upd σ x b) (x :: s) = b.toNat + 2 * idx σ s := fun b => by
      simp only [idx]
      rw [idx_agree (σ := upd σ x b) (τ := σ) fun v m => if_neg fun e => by subst e; exact hf.1 m]
      simp [upd]
    show _ = (build _ _).getD (idx σ s) 0
    rw [build_get (idx_lt σ s), ← key, ← key, cell, cell]
    simp [Bool.toNat]
  · cases h

/-! ### Buckets: each factor waits at its variable that is summed out first -/

/-- The product of the buckets from `j` on, `m` of them. -/
def rest (C : Array (List Con)) (T : Array (List Table)) : Nat → Nat → Assign → Nat
  | 0, _, _ => 1
  | m + 1, j, σ => bucket (C.getD j []) (T.getD j []) σ * rest C T m (j + 1) σ

theorem getD_modify {α} (a : Array (List α)) {i : Nat} (g : List α → List α) (h : i < a.size) (k : Nat) :
    (a.modify i g).getD k [] = if i = k then g (a.getD k []) else a.getD k [] := by
  unfold Array.getD
  by_cases hk : k < a.size
  · rw [dif_pos hk, dif_pos (by rw [Array.size_modify]; exact hk)]
    show (a.modify i g)[k]'_ = _
    exact Array.get_modify hk
  · rw [dif_neg hk, dif_neg (by rw [Array.size_modify]; exact hk), if_neg (by omega)]

theorem rest_table {C : Array (List Con)} {T : Array (List Table)} {t : Table} {r : Nat} (hr : r < T.size) (σ : Assign) :
    ∀ m j, rest C (T.modify r (t :: ·)) m j σ = if j ≤ r ∧ r < j + m then t.eval σ * rest C T m j σ else rest C T m j σ
  | 0, j => by rw [if_neg fun h => by omega]; rfl
  | m + 1, j => by
    simp only [rest]
    rw [rest_table hr σ m (j + 1), getD_modify T _ hr]
    by_cases e : r = j
    · rw [if_pos e, if_neg (fun h => by omega), if_pos ⟨by omega, by omega⟩]
      simp only [bucket, prod]; ac_rfl
    · rw [if_neg e]
      by_cases h : j + 1 ≤ r ∧ r < j + 1 + m
      · rw [if_pos h, if_pos ⟨by omega, by omega⟩]; ac_rfl
      · rw [if_neg h, if_neg fun q => h ⟨by clear h; omega, by clear h; omega⟩]

theorem rest_con {C : Array (List Con)} {T : Array (List Table)} {c : Con} {r : Nat} (hr : r < C.size) (σ : Assign) :
    ∀ m j, rest (C.modify r (c :: ·)) T m j σ =
      if j ≤ r ∧ r < j + m then (c.eval σ).toNat * rest C T m j σ else rest C T m j σ
  | 0, j => by rw [if_neg fun h => by omega]; rfl
  | m + 1, j => by
    simp only [rest]
    rw [rest_con hr σ m (j + 1), getD_modify C _ hr]
    by_cases e : r = j
    · rw [if_pos e, if_neg (fun h => by omega), if_pos ⟨by omega, by omega⟩]
      have : ∀ R, (evalAll (c :: R) σ).toNat = (c.eval σ).toNat * (evalAll R σ).toNat := fun R => by
        show (c.eval σ && evalAll R σ).toNat = _
        cases c.eval σ <;> cases evalAll R σ <;> rfl
      simp only [bucket, this]; ac_rfl
    · rw [if_neg e]
      by_cases h : j + 1 ≤ r ∧ r < j + 1 + m
      · rw [if_pos h, if_pos ⟨by omega, by omega⟩]; ac_rfl
      · rw [if_neg h, if_neg fun q => h ⟨by clear h; omega, by clear h; omega⟩]

def Good (rk : Nat → Nat) (C : Array (List Con)) (T : Array (List Table)) : Prop :=
  ∀ i, (∀ c ∈ C.getD i [], ∀ f ∈ c, ∀ v ∈ f.vars, i ≤ rk v) ∧ ∀ t ∈ T.getD i [], ∀ v ∈ t.vars, i ≤ rk v

theorem prod_agree {σ τ : Assign} : ∀ {ts : List Table}, (∀ t ∈ ts, ∀ v ∈ t.vars, σ v = τ v) → prod ts σ = prod ts τ
  | [], _ => rfl
  | t :: ts, h => by
    simp only [prod, Table.eval, idx_agree (h t (List.mem_cons_self _ _)),
      prod_agree fun u m => h u (List.mem_cons_of_mem _ m)]

theorem rest_upd {rk : Nat → Nat} {C : Array (List Con)} {T : Array (List Table)} (g : Good rk C T) {x : Nat}
    (σ : Assign) (b : Bool) : ∀ m j, rk x < j → rest C T m j (upd σ x b) = rest C T m j σ
  | 0, _, _ => rfl
  | m + 1, j, h => by
    have ne : ∀ v, j ≤ rk v → upd σ x b v = σ v := fun v hv => if_neg fun e => by subst e; omega
    simp only [rest, bucket]
    rw [rest_upd g σ b m (j + 1) (by omega), evalAll_agree fun c hc f hf v hv => ne v ((g j).1 c hc f hf v hv),
      prod_agree fun t ht v hv => ne v ((g j).2 t ht v hv)]

def first (rk : Nat → Nat) : Nat → List Nat → Nat
  | m, [] => m
  | m, v :: vs => first rk (min m (rk v)) vs

theorem first_le {rk : Nat → Nat} : ∀ {vs : List Nat} {m : Nat}, first rk m vs ≤ m ∧ ∀ v ∈ vs, first rk m vs ≤ rk v
  | [], m => ⟨Nat.le_refl _, fun _ h => absurd h (List.not_mem_nil _)⟩
  | v :: vs, m => by
    have ih := first_le (rk := rk) (vs := vs) (m := min m (rk v))
    unfold first
    refine ⟨Nat.le_trans ih.1 (Nat.min_le_left _ _), fun w h => ?_⟩
    cases List.mem_cons.mp h with
    | inl e => subst e; exact Nat.le_trans ih.1 (Nat.min_le_right _ _)
    | inr h => exact ih.2 w h

def loop (rk : Nat → Nat) (n : Nat) (C : Array (List Con)) : List Nat → Nat → Array (List Table) → Nat → Option Nat
  | [], _, _, k => some k
  | x :: xs, j, T, k =>
    match sumOut x (C.getD j []) (T.getD j []) with
    | none => none
    | some t =>
      if t.vars = [] then loop rk n C xs (j + 1) T (k * t.cells.getD 0 0)
      else
        let r := first rk n t.vars
        if j < r ∧ r < n ∧ r < T.size then loop rk n C xs (j + 1) (T.modify r (t :: ·)) k else none

def Ranked (rk : Nat → Nat) : Nat → List Nat → Prop
  | _, [] => True
  | j, x :: xs => rk x = j ∧ Ranked rk (j + 1) xs

theorem Ranked.le {rk : Nat → Nat} : ∀ {xs : List Nat} {j : Nat}, Ranked rk j xs → ∀ x ∈ xs, j ≤ rk x ∧ rk x < j + xs.length
  | y :: xs, j, h, x, m => by
    rw [List.length_cons]
    cases List.mem_cons.mp m with
    | inl e => subst e; have := h.1; exact ⟨by omega, by omega⟩
    | inr m => have := h.2.le x m; exact ⟨by omega, by omega⟩

theorem Ranked.fresh {rk : Nat → Nat} : ∀ {xs : List Nat} {j : Nat}, Ranked rk j xs → Fresh xs
  | [], _, _ => trivial
  | y :: xs, j, h => ⟨fun m => by have := (h.2.le y m).1; have := h.1; omega, h.2.fresh⟩

theorem loop_ok {rk : Nat → Nat} {n : Nat} {C : Array (List Con)} {U : List Nat} (hU : ∀ u ∈ U, n ≤ rk u) :
    ∀ {xs : List Nat} {j : Nat} {T : Array (List Table)} {k a : Nat}, loop rk n C xs j T k = some a →
      Ranked rk j xs → j + xs.length = n → Good rk C T → ∀ σ,
      sum (xs ++ U) (fun τ => k * rest C T xs.length j τ) σ = a * 2 ^ U.length
  | [], j, T, k, a, h, _, _, _, σ => by
    cases h; simp only [List.length_nil, rest, Nat.mul_one, List.nil_append, sum_const]
  | x :: xs, j, T, k, a, h, hr, hn, g, σ => by
    rw [List.length_cons] at hn
    have hx : x ∉ xs ++ U := fun m => by
      cases List.mem_append.mp m with
      | inl m => exact hr.fresh.1 m
      | inr m => have := hU x m; have := hr.1; omega
    unfold loop at h
    split at h
    · cases h
    · rename_i t ht
      have out : ∀ τ, k * rest C T (xs.length + 1) j (upd τ x true) + k * rest C T (xs.length + 1) j (upd τ x false)
          = k * (t.eval τ * rest C T xs.length (j + 1) τ) := fun τ => by
        have lt : rk x < j + 1 := by have := hr.1; omega
        simp only [rest]
        rw [rest_upd g τ true _ _ lt, rest_upd g τ false _ _ lt, ← Nat.mul_add, ← Nat.add_mul, sumOut_eval ht]
      show sum (x :: (xs ++ U)) (fun τ => k * rest C T (xs.length + 1) j τ) σ = _
      rw [sum_out hx out]
      split at h
      · rename_i e
        rw [← loop_ok hU h hr.2 (by omega) g σ]
        congr 1; funext τ
        simp only [Table.eval, e, idx]; rw [Nat.mul_assoc]
      · simp only at h
        split at h
        · rename_i hc
          rw [← loop_ok hU h hr.2 (by omega) (fun i => ⟨(g i).1, fun u hu v hv => by
            rw [getD_modify T _ hc.2.2] at hu
            split at hu
            · rename_i e
              cases List.mem_cons.mp hu with
              | inl e' => subst e'; exact e ▸ first_le.2 v hv
              | inr hu => exact (g i).2 u hu v hv
            · exact (g i).2 u hu v hv⟩) σ]
          congr 1; funext τ
          rw [rest_table hc.2.2, if_pos ⟨by omega, by omega⟩]
        · cases h

/-- Puts the constraints in their buckets. -/
def place (rk : Nat → Nat) (n : Nat) : List Con → Array (List Con) → Nat → Option (Array (List Con) × Nat)
  | [], C, k => some (C, k)
  | c :: R, C, k =>
    let vs := c.bind (·.vars)
    let r := first rk n vs
    if r < n ∧ r < C.size then place rk n R (C.modify r (c :: ·)) k
    else if vs = [] then place rk n R C (if c.eval (fun _ => false) then k else 0)
    else none

theorem place_ok {rk : Nat → Nat} {n : Nat} {T : Array (List Table)} : ∀ {R : List Con} {C C' : Array (List Con)} {k k' : Nat},
    place rk n R C k = some (C', k') → Good rk C T →
    Good rk C' T ∧ ∀ σ, k' * rest C' T n 0 σ = (evalAll R σ).toNat * (k * rest C T n 0 σ)
  | [], C, C', k, k', h, g => by cases h; exact ⟨g, fun σ => by simp [evalAll]⟩
  | c :: R, C, C', k, k', h, g => by
    have cons : ∀ σ, (evalAll (c :: R) σ).toNat = (evalAll R σ).toNat * (c.eval σ).toNat := fun σ => by
      show (c.eval σ && evalAll R σ).toNat = _
      cases c.eval σ <;> cases evalAll R σ <;> rfl
    unfold place at h
    simp only at h
    split at h
    · rename_i hc
      have ih := place_ok h (T := T) fun i => ⟨fun d hd f hf v hv => by
        rw [getD_modify C _ hc.2] at hd
        split at hd
        · rename_i e
          cases List.mem_cons.mp hd with
          | inl e' => subst e'; exact e ▸ first_le.2 v (List.mem_bind.mpr ⟨f, hf, hv⟩)
          | inr hd => exact (g i).1 d hd f hf v hv
        · exact (g i).1 d hd f hf v hv, (g i).2⟩
      refine ⟨ih.1, fun σ => ?_⟩
      rw [ih.2, rest_con hc.2, if_pos ⟨by omega, by omega⟩, cons]; ac_rfl
    · split at h
      · rename_i e
        have ih := place_ok h g
        refine ⟨ih.1, fun σ => ?_⟩
        have : c.eval (fun _ => false) = c.eval σ := Con.eval_agree fun f hf v hv => by
          have := List.mem_bind.mpr ⟨f, hf, hv⟩
          rw [e] at this; cases this
        rw [ih.2, cons, this, Nat.mul_assoc]
        cases c.eval σ <;> simp [Bool.toNat]
      · cases h

/-! ### Ranks -/

def setAll : List Nat → Nat → Array Nat → Array Nat
  | [], _, a => a
  | x :: xs, j, a => setAll xs (j + 1) (a.setD x j)

def ranked (rk : Nat → Nat) : Nat → List Nat → Bool
  | _, [] => true
  | j, x :: xs => rk x == j && ranked rk (j + 1) xs

theorem ranked_ok {rk : Nat → Nat} : ∀ {xs : List Nat} {j : Nat}, ranked rk j xs = true → Ranked rk j xs
  | [], _, _ => trivial
  | x :: xs, j, h => by
    unfold ranked at h
    rw [Bool.and_eq_true] at h
    exact ⟨eq_of_beq h.1, ranked_ok h.2⟩

theorem perm_of_mem : ∀ {B A : List Nat}, Fresh A → Fresh B → (∀ v, v ∈ A ↔ v ∈ B) → Perm A B
  | [], [], _, _, _ => .nil
  | [], a :: A, _, _, h => absurd ((h a).mp (List.mem_cons_self _ _)) (List.not_mem_nil _)
  | x :: B, A, ha, hb, h => by
    refine .trans (perm_front ha ((h x).mpr (List.mem_cons_self _ _))) (.cons x (perm_of_mem (ha.filter _) hb.2 fun v => ?_))
    constructor
    · intro m
      have := List.mem_filter.mp m
      exact (List.mem_cons.mp ((h v).mp this.1)).resolve_left (by simpa using this.2)
    · intro m
      exact List.mem_filter.mpr ⟨(h v).mpr (List.mem_cons_of_mem _ m), by
        have : v ≠ x := fun e => hb.1 (e ▸ m)
        simpa using this⟩

theorem perm_app {V W : List Nat} (p : Perm V W) (U : List Nat) : Perm (V ++ U) (W ++ U) := by
  induction p with
  | nil => exact Perm.refl' _
  | cons x _ ih => exact .cons x ih
  | swap x y l => exact .swap x y _
  | trans _ _ ih1 ih2 => exact .trans ih1 ih2

theorem sum_perm {V W : List Nat} (p : Perm V W) (f : Assign → Nat) : ∀ σ, sum V f σ = sum W f σ := by
  induction p with
  | nil => intro σ; rfl
  | cons x _ ih => intro σ; simp only [sum, ih]
  | swap x y l =>
    intro σ
    by_cases h : x = y
    · subst h; rfl
    · simp only [sum]
      rw [upd_comm σ h true true, upd_comm σ h true false, upd_comm σ h false true, upd_comm σ h false false]
      omega
  | trans _ _ ih1 ih2 => intro σ; rw [ih1, ih2]

/-- `x` is where the table `rk` says. -/
def at_ (xs : Array Nat) (rk : Nat → Nat) (x : Nat) : Bool := xs[rk x]? == some x

theorem at_mem {l : List Nat} {rk : Nat → Nat} {x : Nat} (h : at_ (ofList l) rk x = true) : x ∈ l := by
  have h : (ofList l)[rk x]? = some x := eq_of_beq h
  rw [ofList_eq] at h
  have hi := lt_of_get h
  rw [Array.getElem?_eq_getElem _ _ hi] at h
  have e : (l[rk x]'hi) = x := by injection h
  exact e ▸ List.getElem_mem l _ hi

/-- `rk` is meant to give the place in `order`, `rv` that in `V`; both are checked. -/
def solveWith (rk rv : Nat → Nat) (order V : List Nat) (R : List Con) : Option Nat :=
  let n := order.length
  let os := ofList order
  let vs := ofList V
  if ranked rk 0 order ∧ order.all (at_ vs rv) ∧ V.all (fun v => n ≤ rk v || at_ os rk v) then
    match place rk n R (mkArray n []) 1 with
    | none => none
    | some (C, k) =>
      match loop rk n C order 0 (mkArray n []) k with
      | none => none
      | some k => some (k * 2 ^ (V.filter fun v => n ≤ rk v).length)
  else none

def solve (order V : List Nat) (R : List Con) : Option Nat :=
  let n := order.length
  let size := V.foldl max 0 + 1
  let a := setAll order 0 (mkArray size n)
  let b := setAll V 0 (mkArray size 0)
  solveWith (a.getD · n) (b.getD · 0) order V R

theorem getD_empty {α} (n i : Nat) : (mkArray n ([] : List α)).getD i [] = [] := by
  unfold Array.getD
  split
  · exact Array.getElem_mkArray ..
  · rfl

theorem rest_empty (n : Nat) (σ : Assign) : ∀ m j, rest (mkArray n []) (mkArray n []) m j σ = 1
  | 0, _ => rfl
  | m + 1, j => by simp only [rest, rest_empty n σ m, getD_empty]; rfl

theorem solveWith_sound (rk rv : Nat → Nat) (order : List Nat) : Sound (solveWith rk rv order) := by
  intro V R k h hf _ σ
  unfold solveWith at h
  simp only at h
  split at h
  · rename_i hc
    obtain ⟨h1, h2, h3⟩ := hc
    have h1 := ranked_ok h1
    split at h
    · cases h
    · rename_i C a hp
      split at h
      · cases h
      · rename_i b hl
        cases h
        have hp := place_ok (T := mkArray order.length []) hp fun i => by
          simp only [getD_empty]
          exact ⟨fun _ m => absurd m (List.not_mem_nil _), fun _ m => absurd m (List.not_mem_nil _)⟩
        have hl := loop_ok (U := V.filter fun v => order.length ≤ rk v)
          (fun u m => by simpa using (List.mem_filter.mp m).2) hl h1 (Nat.zero_add _) hp.1 σ
        rw [← hl, ← sum_count]
        have e : (fun τ => (evalAll R τ).toNat) = fun τ => a * rest C (mkArray order.length []) order.length 0 τ :=
          funext fun τ => by rw [hp.2, rest_empty]; simp
        rw [e]
        have p := perm_partition (fun v => !decide (order.length ≤ rk v)) V
        simp only [Bool.not_not] at p
        rw [sum_perm p]
        have q := perm_of_mem (hf.filter fun v => !decide (order.length ≤ rk v)) h1.fresh fun v => by
          constructor
          · intro m
            have m := List.mem_filter.mp m
            have := List.all_eq_true.mp h3 v m.1
            cases hd : decide (order.length ≤ rk v)
            · rw [hd, Bool.false_or] at this; exact at_mem this
            · rw [hd] at m; cases m.2
          · intro m
            have := h1.le v m
            exact List.mem_filter.mpr ⟨at_mem (List.all_eq_true.mp h2 v m), by simp; omega⟩
        exact sum_perm (perm_app q _) _ σ
  · cases h

theorem solve_sound (order : List Nat) : Sound (solve order) := fun V R k h =>
  solveWith_sound _ _ order V R k h

/-! ### Long constraints -/

/-- `y` is true exactly if `a` is. -/
def defs (y : Nat) (a : Con) : List Con := (⟨[y], true⟩ :: a) :: a.map fun f => [f.not, ⟨[y], false⟩]

def cutAll (K : Nat) : Nat → List Nat → Nat → List Con → List Con → List Nat × List Con
  | 0, V, _, acc, R => (V, acc ++ R)
  | _ + 1, V, _, acc, [] => (V, acc)
  | fuel + 1, V, y, acc, c :: R =>
    if c.length ≤ K then cutAll K fuel V y (c :: acc) R
    else cutAll K fuel (y :: V) (y + 1) (defs y (c.take (K - 1)) ++ acc) ((⟨[y], false⟩ :: c.drop (K - 1)) :: R)

theorem var_eval (y : Nat) (b : Bool) (σ : Assign) : (Form.mk [y] b).eval σ = xor (σ y) b := by simp [Form.eval, parity]

theorem defs_eval (y : Nat) (a : Con) (σ : Assign) : evalAll (defs y a) σ = (σ y == a.eval σ) := by
  have h : ∀ a : Con, evalAll (a.map fun f => [f.not, ⟨[y], false⟩]) σ = (!a.eval σ || σ y) := by
    intro a
    induction a with
    | nil => rfl
    | cons f a ih =>
      show (Con.eval [f.not, ⟨[y], false⟩] σ && evalAll (a.map _) σ) = (!(f.eval σ || Con.eval a σ) || σ y)
      rw [ih]
      simp only [Con.eval, List.any_cons, List.any_nil, Form.eval_not, var_eval]
      cases f.eval σ <;> cases σ y <;> simp
  show (((⟨[y], true⟩ : Form).eval σ || Con.eval a σ) && evalAll (a.map _) σ) = _
  rw [h, var_eval]
  cases σ y <;> cases Con.eval a σ <;> rfl

theorem con_append (a b : Con) (σ : Assign) : Con.eval (a ++ b) σ = (a.eval σ || b.eval σ) := by
  induction a with
  | nil => rfl
  | cons f a ih =>
    show (f.eval σ || Con.eval (a ++ b) σ) = ((f.eval σ || Con.eval a σ) || _)
    rw [ih, Bool.or_assoc]

theorem count_cut {V : List Nat} {y : Nat} {A R : List Con} {a b : Con} (hy : y ∉ V)
    (ho : Over V (A ++ (a ++ b) :: R)) (σ : Assign) :
    count (y :: V) (evalAll ((defs y a ++ A) ++ (⟨[y], false⟩ :: b) :: R)) σ = count V (evalAll (A ++ (a ++ b) :: R)) σ := by
  have ne : ∀ (τ : Assign) (v : Nat) (k : Bool), v ∈ V → upd τ y k v = τ v := fun τ v k m => if_neg fun e => by subst e; exact hy m
  have split : ∀ (c : Con) τ, evalAll (A ++ c :: R) τ = (evalAll A τ && (c.eval τ && evalAll R τ)) := fun c τ =>
    evalAll_append A (c :: R) τ
  have value : ∀ τ k, evalAll ((defs y a ++ A) ++ (⟨[y], false⟩ :: b) :: R) (upd τ y k) =
      ((k == a.eval τ) && (evalAll A τ && ((k || b.eval τ) && evalAll R τ))) := by
    intro τ k
    have mid : (a ++ b) ∈ A ++ (a ++ b) :: R := List.mem_append_of_mem_right _ (List.mem_cons_self _ _)
    have ea : a.eval (upd τ y k) = a.eval τ := Con.eval_agree fun f hf v hv =>
      ne τ v k (ho _ mid f (List.mem_append_of_mem_left _ hf) v hv)
    have eb : b.eval (upd τ y k) = b.eval τ := Con.eval_agree fun f hf v hv =>
      ne τ v k (ho _ mid f (List.mem_append_of_mem_right _ hf) v hv)
    have eA : evalAll A (upd τ y k) = evalAll A τ := evalAll_agree fun c hc f hf v hv =>
      ne τ v k (ho c (List.mem_append_of_mem_left _ hc) f hf v hv)
    have eR : evalAll R (upd τ y k) = evalAll R τ := evalAll_agree fun c hc f hf v hv =>
      ne τ v k (ho c (List.mem_append_of_mem_right _ (List.mem_cons_of_mem _ hc)) f hf v hv)
    have ey : upd τ y k y = k := if_pos rfl
    rw [List.append_assoc, evalAll_append, split, defs_eval, ea, eA, eR, ey]
    show _ = _
    have : Con.eval (⟨[y], false⟩ :: b) (upd τ y k) = (k || b.eval τ) := by
      show ((⟨[y], false⟩ : Form).eval _ || Con.eval b _) = _
      rw [var_eval, eb, ey]; simp
    rw [this]
  show count V _ (upd σ y true) + count V _ (upd σ y false) = _
  rw [count_upd σ hy, count_upd σ hy, ← count_or]
  · congr 1; funext τ
    rw [value, value, split, con_append]
    cases a.eval τ <;> cases b.eval τ <;> simp
  · intro τ
    rw [value, value]
    cases a.eval τ <;> simp

theorem cutAll_ok (K : Nat) : ∀ (fuel : Nat) (V : List Nat) (y : Nat) (A R : List Con),
    Fresh V → (∀ v ∈ V, v < y) → Over V (A ++ R) →
    Fresh (cutAll K fuel V y A R).1 ∧ Over (cutAll K fuel V y A R).1 (cutAll K fuel V y A R).2 ∧
    ∀ σ, count (cutAll K fuel V y A R).1 (evalAll (cutAll K fuel V y A R).2) σ = count V (evalAll (A ++ R)) σ
  | 0, V, y, A, R, hf, _, ho => by unfold cutAll; exact ⟨hf, ho, fun _ => rfl⟩
  | fuel + 1, V, y, A, [], hf, _, ho => by
    unfold cutAll; rw [List.append_nil] at *; exact ⟨hf, ho, fun _ => rfl⟩
  | fuel + 1, V, y, A, c :: R, hf, hl, ho => by
    unfold cutAll
    split
    · have ih := cutAll_ok K fuel V y (c :: A) R hf hl fun d hd => ho d (by
        simp only [List.cons_append, List.mem_cons, List.mem_append] at *
        exact hd.elim (fun e => .inr (.inl e)) fun h => h.elim .inl fun h => .inr (.inr h))
      refine ⟨ih.1, ih.2.1, fun σ => ?_⟩
      rw [ih.2.2]; congr 1; funext τ
      apply Bool.eq_iff_iff.mpr
      rw [evalAll_iff, evalAll_iff]
      simp only [List.cons_append, List.mem_cons, List.mem_append]
      exact ⟨fun h d m => h d (m.elim (fun h => .inr (.inl h)) fun m => m.elim .inl fun h => .inr (.inr h)),
        fun h d m => h d (m.elim (fun h => .inr (.inl h)) fun m => m.elim .inl fun h => .inr (.inr h))⟩
    · have hy : y ∉ V := fun m => Nat.lt_irrefl _ (hl y m)
      have e : c.take (K - 1) ++ c.drop (K - 1) = c := List.take_append_drop _ _
      revert e
      generalize c.take (K - 1) = a
      generalize c.drop (K - 1) = b
      intro e
      subst e
      have mid : (a ++ b) ∈ A ++ (a ++ b) :: R := List.mem_append_of_mem_right _ (List.mem_cons_self _ _)
      have ha : ∀ f ∈ a, ∀ v ∈ f.vars, v ∈ y :: V := fun f hf v hv =>
        List.mem_cons_of_mem _ (ho _ mid f (List.mem_append_of_mem_left _ hf) v hv)
      have one : ∀ v ∈ [y], v ∈ y :: V := fun v m => by cases List.mem_singleton.mp m; exact List.mem_cons_self _ _
      have ih := cutAll_ok K fuel (y :: V) (y + 1) (defs y a ++ A) ((⟨[y], false⟩ :: b) :: R) ⟨hy, hf⟩
        (fun v m => by
          cases List.mem_cons.mp m with
          | inl e => omega
          | inr m => have := hl v m; omega)
        (fun d hd f hf v hv => by
          cases List.mem_append.mp hd with
          | inl hd =>
            cases List.mem_append.mp hd with
            | inl hd =>
              cases List.mem_cons.mp hd with
              | inl e =>
                subst e
                cases List.mem_cons.mp hf with
                | inl e => subst e; exact one v hv
                | inr hf => exact ha f hf v hv
              | inr hd =>
                obtain ⟨g, hg, e⟩ := List.mem_map.mp hd
                subst e
                cases List.mem_cons.mp hf with
                | inl e => subst e; exact ha g hg v hv
                | inr hf => cases List.mem_singleton.mp hf; exact one v hv
            | inr hd => exact List.mem_cons_of_mem _ (ho d (List.mem_append_of_mem_left _ hd) f hf v hv)
          | inr hd =>
            cases List.mem_cons.mp hd with
            | inl e =>
              subst e
              cases List.mem_cons.mp hf with
              | inl e => subst e; exact one v hv
              | inr hf => exact List.mem_cons_of_mem _ (ho _ mid f (List.mem_append_of_mem_right _ hf) v hv)
            | inr hd => exact List.mem_cons_of_mem _ (ho d (List.mem_append_of_mem_right _ (List.mem_cons_of_mem _ hd)) f hf v hv))
      exact ⟨ih.1, ih.2.1, fun σ => by rw [ih.2.2, count_cut hy ho]⟩

theorem le_max : ∀ {l : List Nat} {m : Nat}, m ≤ l.foldl max m ∧ ∀ v ∈ l, v ≤ l.foldl max m
  | [], _ => ⟨Nat.le_refl _, fun _ h => absurd h (List.not_mem_nil _)⟩
  | x :: l, m => by
    have ih := le_max (l := l) (m := max m x)
    refine ⟨Nat.le_trans (Nat.le_max_left _ _) ih.1, fun v h => ?_⟩
    cases List.mem_cons.mp h with
    | inl e => subst e; exact Nat.le_trans (Nat.le_max_right _ _) ih.1
    | inr h => exact ih.2 v h

def run (e : Elim) (V : List Nat) (R : List Con) : Option Nat :=
  if e.cut < 3 then solve e.order V R
  else
    let (V, R) := cutAll e.cut (R.foldl (fun k c => k + c.length + 1) 1) V (V.foldl max 0 + 1) [] R
    solve e.order V R

theorem sound (p : Elim) : Sound p.run := by
  intro V R k h hf ho σ
  unfold run at h
  split at h
  · exact solve_sound _ V R k h hf ho σ
  · have c := cutAll_ok p.cut (R.foldl (fun k c => k + c.length + 1) 1) V (V.foldl max 0 + 1) [] R hf
      (fun v m => Nat.lt_succ_of_le (le_max.2 v m)) ho
    rw [← solve_sound _ _ _ k h c.1 c.2.1 σ, c.2.2]; rfl

section
private def cl (c : List Int) : Con := c.map fun l => ⟨[l.natAbs], decide (l < 0)⟩
private def cnf (F : List (List Int)) : List Con := F.map cl
private def cycle : List Con := cnf [[1, 2], [2, 3], [3, 4], [4, 1]]

#guard run ⟨0, [1, 3, 2, 4]⟩ [1, 2, 3, 4] cycle = some 7
#guard run ⟨0, [4, 3, 2, 1]⟩ [4, 2, 9, 1, 3] cycle = some 14
#guard run ⟨0, []⟩ [1, 2, 3] [] = some 8
#guard run ⟨0, []⟩ [1, 2] [[]] = some 0
#guard run ⟨0, [2, 1]⟩ [1, 2] (cnf [[1], [-1], [2]]) = some 0
#guard run ⟨0, [2, 3, 1]⟩ [1, 2, 3] [[⟨[1, 2, 3], true⟩]] = some 4
#guard run ⟨0, [2, 3, 1]⟩ [1, 2, 3] [[⟨[1, 2], true⟩, ⟨[2, 3], false⟩], cl [-1, 3]] = some 5
#guard run ⟨3, [1, 2, 3, 4, 5, 6, 7, 8, 9]⟩ [1, 2, 3, 4, 5, 6] (cnf [[1, 2, 3, 4, 5, -6]]) = some 63
#guard run ⟨3, [1, 2, 3, 4, 5, 6, 7, 8, 9]⟩ [1, 2, 3, 4, 5, 6] (cnf [[1, 2, 3, 4, 5, -6], [-1, 6]]) = some 47
private def upto (n : Nat) : List Nat := (List.range n).map (· + 1)
private def wide : List Con := [cl ((upto 30).map Int.ofNat)]
#guard run ⟨0, upto 30⟩ (upto 30) wide = none
#guard run ⟨6, upto 35⟩ (upto 30) wide = none
#guard run ⟨6, upto 36⟩ (upto 30) wide = some (2 ^ 30 - 1)
-- A variable is missing, there twice, unknown.
#guard run ⟨0, [1, 3, 2]⟩ [1, 2, 3, 4] cycle = none
#guard run ⟨0, []⟩ [1, 2, 3, 4] cycle = none
#guard run ⟨0, [1, 3, 2, 4, 1]⟩ [1, 2, 3, 4] cycle = none
#guard run ⟨0, [1, 3, 2, 4, 5]⟩ [1, 2, 3, 4] cycle = none
#guard run ⟨3, [1, 2, 3, 4, 5, 6, 7, 8]⟩ [1, 2, 3, 4, 5, 6] (cnf [[1, 2, 3, 4, 5, -6]]) = none
end

end Elim
end Certify
