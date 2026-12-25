-- SPDX-License-Identifier: MIT

/-
Decision diagrams that the checker builds itself, and the number of solutions of several of them together.
References 0 and 1 are false and true. Level `l` is the variable `o l`. Nothing here needs the levels to be in order,
or nodes to be unique: that only makes it fast.
-/
import Certify.Domains

namespace Certify
namespace Bdd

structure Node where
  lev : Nat
  lo : Nat
  hi : Nat
deriving DecidableEq

/-- `r` is "if `f` then `g` else `h`". -/
structure Entry where
  f : Nat
  g : Nat
  h : Nat
  r : Nat

structure Store where
  nodes : Array Node
  /-- By hash. -/
  uniq : Array (List Nat)
  cache : Array Entry

def den (o : Nat → Nat) (N : Array Node) (σ : Assign) (r : Nat) : Bool :=
  if r < 2 then r == 1
  else match N[r]? with
    | none => false
    | some n => if h : n.lo < r ∧ n.hi < r then
        have := h.1
        have := h.2
        if σ (o n.lev) then den o N σ n.hi else den o N σ n.lo
      else false
termination_by r

def slot (a : Nat) (x y z : Nat) : Nat := (x * 12582917 + y * 4256249 + z * 741457) % a

def mk (l lo hi : Nat) (s : Store) : Nat × Store :=
  if lo = hi then (lo, s) else
  let ⟨N, U, C⟩ := s
  let i := slot U.size l lo hi
  let L := U.getD i []
  match L.find? fun r => 2 ≤ r && lo < r && hi < r && N[r]? == some ⟨l, lo, hi⟩ with
  | some r => (r, ⟨N, U, C⟩)
  | none => (N.size, ⟨N.push ⟨l, lo, hi⟩, U.setD i (N.size :: L), C⟩)

/-- `r` where level `l` has the value `b`, if `l` is its top level. -/
def cof (N : Array Node) (l : Nat) (b : Bool) (r : Nat) : Nat :=
  match N[r]? with
  | some n => if 2 ≤ r ∧ n.lev = l ∧ n.lo < r ∧ n.hi < r then (if b then n.hi else n.lo) else r
  | none => r

def lev (N : Array Node) (r : Nat) : Nat :=
  match N[r]? with
  | some n => n.lev
  | none => 0

/-- The first argument bounds the depth. -/
def ite : Nat → Nat → Nat → Nat → Store → Option (Nat × Store)
  | 0, _, _, _, _ => none
  | k + 1, f, g, h, s =>
    if f = 1 then some (g, s) else if f = 0 then some (h, s) else if g = h then some (g, s)
    else if g = 1 ∧ h = 0 then some (f, s)
    else
      let i := slot s.cache.size f g h
      match s.cache[i]? with
      | none => none
      | some e =>
        if e.f = f ∧ e.g = g ∧ e.h = h then some (e.r, s)
        else
          let l := min (lev s.nodes f) (min (lev s.nodes g) (lev s.nodes h))
          let f0 := cof s.nodes l false f
          let g0 := cof s.nodes l false g
          let h0 := cof s.nodes l false h
          match ite k (cof s.nodes l true f) (cof s.nodes l true g) (cof s.nodes l true h) s with
          | none => none
          | some (r1, s) =>
            match ite k f0 g0 h0 s with
            | none => none
            | some (r0, s) =>
              match mk l r0 r1 s with
              | (r, ⟨N, U, C⟩) => some (r, ⟨N, U, C.setD i ⟨f, g, h, r⟩⟩)

/-! ### Soundness of the operations -/

variable {o : Nat → Nat}

theorem den_push {N : Array Node} {x : Node} {σ : Assign} : ∀ {r : Nat}, r < N.size → den o (N.push x) σ r = den o N σ r := by
  intro r
  induction r using Nat.strongInductionOn with
  | ind r ih =>
    intro h
    rw [den, den, Array.get?_push, if_neg (Nat.ne_of_lt h)]
    split
    · rfl
    · split
      · rfl
      · split
        · rename_i hc
          rw [ih _ hc.1 (Nat.lt_trans hc.1 h), ih _ hc.2 (Nat.lt_trans hc.2 h)]
        · rfl

theorem den_node {N : Array Node} {σ : Assign} {r : Nat} {n : Node} (h2 : 2 ≤ r) (hn : N[r]? = some n) (hl : n.lo < r) (hh : n.hi < r) :
    den o N σ r = if σ (o n.lev) then den o N σ n.hi else den o N σ n.lo := by
  rw [den, if_neg (Nat.not_lt.mpr h2), hn]
  simp only [hl, hh, and_self, dif_pos]

theorem den_zero {N : Array Node} {σ : Assign} : den o N σ 0 = false := by rw [den]; rfl
theorem den_one {N : Array Node} {σ : Assign} : den o N σ 1 = true := by rw [den]; rfl

theorem cof_ok (N : Array Node) (l r : Nat) (σ : Assign) : den o N σ (cof N l (σ (o l)) r) = den o N σ r := by
  unfold cof
  split
  · rename_i n hn
    split
    · rename_i h
      rw [den_node h.1 hn h.2.2.1 h.2.2.2, h.2.1]
      cases σ (o l) <;> rfl
    · rfl
  · rfl

theorem cof_lt {N : Array Node} {l r : Nat} {b : Bool} (h : r < N.size) : cof N l b r < N.size := by
  unfold cof
  split
  · split
    · rename_i c
      cases b
      · exact Nat.lt_trans c.2.2.1 h
      · exact Nat.lt_trans c.2.2.2 h
    · exact h
  · exact h

theorem cof_same {N : Array Node} {l r : Nat} {b : Bool} (h : lev N r ≠ l ∨ r < 2) : cof N l b r = r := by
  unfold cof
  split
  · rename_i n hn
    rw [if_neg]
    rintro ⟨h2, hl, _⟩
    cases h with
    | inl h => exact h (by rw [lev, hn]; exact hl)
    | inr h => exact Nat.not_lt.mpr h2 h
  · rfl

def Extends (o : Nat → Nat) (N M : Array Node) : Prop :=
  N.size ≤ M.size ∧ ∀ r, r < N.size → ∀ σ, den o M σ r = den o N σ r

theorem Extends.refl (N : Array Node) : Extends o N N := ⟨Nat.le_refl _, fun _ _ _ => rfl⟩
theorem Extends.trans {N M K : Array Node} (a : Extends o N M) (b : Extends o M K) : Extends o N K :=
  ⟨Nat.le_trans a.1 b.1, fun r h σ => (b.2 r (Nat.lt_of_lt_of_le h a.1) σ).trans (a.2 r h σ)⟩

def Entry.Ok (o : Nat → Nat) (N : Array Node) (e : Entry) : Prop :=
  e.f < N.size ∧ e.g < N.size ∧ e.h < N.size ∧ e.r < N.size ∧
    ∀ σ, den o N σ e.r = if den o N σ e.f then den o N σ e.g else den o N σ e.h

theorem Entry.Ok.mono {N M : Array Node} {e : Entry} (h : e.Ok o N) (x : Extends o N M) : e.Ok o M := by
  obtain ⟨a, b, c, d, h⟩ := h
  refine ⟨Nat.lt_of_lt_of_le a x.1, Nat.lt_of_lt_of_le b x.1, Nat.lt_of_lt_of_le c x.1, Nat.lt_of_lt_of_le d x.1, fun σ => ?_⟩
  rw [x.2 _ a, x.2 _ b, x.2 _ c, x.2 _ d]; exact h σ

def Good (o : Nat → Nat) (s : Store) : Prop := 2 ≤ s.nodes.size ∧ ∀ (i : Nat) (e : Entry), s.cache[i]? = some e → e.Ok o s.nodes

/-- An operation on `s` gives `r`, which is `φ`, and `t`. -/
def Gives (o : Nat → Nat) (s : Store) (r : Nat) (t : Store) (φ : Assign → Bool) : Prop :=
  Good o t ∧ Extends o s.nodes t.nodes ∧ r < t.nodes.size ∧ ∀ σ, den o t.nodes σ r = φ σ

theorem get_setD {α} {a : Array α} {i j : Nat} {x y : α} (h : (a.setD i x)[j]? = some y) : y = x ∨ a[j]? = some y := by
  unfold Array.setD at h
  split at h
  · rename_i hi
    by_cases e : i = j
    · subst e
      rw [Array.getElem?_eq_getElem _ _ (by rw [Array.size_set]; exact hi)] at h
      rw [Array.getElem_set_eq _ _ _ rfl] at h
      exact .inl (Option.some.inj h).symm
    · have hj : j < a.size := by have := lt_of_get h; rwa [Array.size_set] at this
      rw [Array.getElem?_eq_getElem _ _ (by rw [Array.size_set]; exact hj), Array.getElem_set_ne _ ⟨i, hi⟩ _ (by rw [Array.size_set]; exact hj) e] at h
      exact .inr (by rw [Array.getElem?_eq_getElem _ _ hj]; exact h)
  · exact .inr h

theorem mk_ok {l lo hi r : Nat} {s t : Store} (h : mk l lo hi s = (r, t)) (hs : Good o s) (hlo : lo < s.nodes.size) (hhi : hi < s.nodes.size) :
    Gives o s r t fun σ => if σ (o l) then den o s.nodes σ hi else den o s.nodes σ lo := by
  unfold mk at h
  split at h
  · rename_i e
    subst e; cases h
    exact ⟨hs, .refl _, hlo, fun σ => by simp only [ite_self]⟩
  · obtain ⟨N, U, C⟩ := s
    simp only at h
    split at h
    · rename_i r hr
      cases h
      have h := List.find?_some hr
      simp only [Bool.and_eq_true, decide_eq_true_eq] at h
      obtain ⟨⟨⟨h2, h3⟩, h4⟩, h5⟩ := h
      have h5 : N[r]? = some ⟨l, lo, hi⟩ := eq_of_beq h5
      exact ⟨hs, .refl _, lt_of_get h5, fun σ => den_node h2 h5 h3 h4⟩
    · cases h
      have x : Extends o N (N.push ⟨l, lo, hi⟩) := ⟨by rw [Array.size_push]; exact Nat.le_succ _, fun r h σ => den_push h⟩
      refine ⟨⟨Nat.le_trans hs.1 x.1, fun i e h => (hs.2 i e h).mono x⟩, x, ?_, fun σ => ?_⟩
      · show N.size < (N.push _).size; rw [Array.size_push]; exact Nat.lt_succ_self _
      · show den o (N.push _) σ N.size = _
        rw [den_node (n := ⟨l, lo, hi⟩) hs.1 (by rw [Array.get?_push, if_pos rfl]) hlo hhi, den_push hlo, den_push hhi]

theorem ite_ok : ∀ {k f g h : Nat} {s : Store} {r : Nat} {t : Store}, ite k f g h s = some (r, t) → Good o s → f < s.nodes.size →
    g < s.nodes.size → h < s.nodes.size →
    Gives o s r t fun σ => if den o s.nodes σ f then den o s.nodes σ g else den o s.nodes σ h
  | 0, _, _, _, _, _, _, e, _, _, _, _ => by cases e
  | k + 1, f, g, h, s, _, _, e, hs, hf, hg, hh => by
    unfold ite at e
    split at e
    · rename_i e1; cases e; subst e1; exact ⟨hs, .refl _, hg, fun σ => by simp only [den_one, if_true]⟩
    split at e
    · rename_i e1; cases e; subst e1; exact ⟨hs, .refl _, hh, fun σ => by simp only [den_zero, Bool.false_eq_true, if_false]⟩
    split at e
    · rename_i e1; cases e; subst e1; exact ⟨hs, .refl _, hg, fun σ => by simp only [ite_self]⟩
    split at e
    · rename_i e1; cases e; obtain ⟨rfl, rfl⟩ := e1
      exact ⟨hs, .refl _, hf, fun σ => by simp only [den_one, den_zero]; cases den o s.nodes σ f <;> simp⟩
    simp only at e
    split at e
    · cases e
    rename_i en hen
    split at e
    · rename_i e1; cases e; obtain ⟨rfl, rfl, rfl⟩ := e1
      have ok := hs.2 _ _ hen
      exact ⟨hs, .refl _, ok.2.2.2.1, ok.2.2.2.2⟩
    generalize min (lev s.nodes f) (min (lev s.nodes g) (lev s.nodes h)) = l at e
    split at e
    · cases e
    rename_i r1 s1 h1
    split at e
    · cases e
    rename_i r0 s0 h0
    have ⟨a1, x1, b1, c1⟩ := ite_ok h1 hs (cof_lt hf) (cof_lt hg) (cof_lt hh)
    have up := fun {r} (h : r < s.nodes.size) => Nat.lt_of_lt_of_le h x1.1
    have ⟨a0, x0, b0, c0⟩ := ite_ok h0 a1 (up (cof_lt hf)) (up (cof_lt hg)) (up (cof_lt hh))
    generalize hm : mk l r0 r1 s0 = m' at e
    obtain ⟨r, N, U, C⟩ := m'
    have ⟨a, x, b, c⟩ := mk_ok hm a0 b0 (Nat.lt_of_lt_of_le b1 x0.1)
    cases e
    have all := (x1.trans x0).trans x
    have val : ∀ σ, den o N σ r = if den o s.nodes σ f then den o s.nodes σ g else den o s.nodes σ h := fun σ => by
      have c := c σ
      simp only at c
      rw [c, x0.2 _ b1, c1, c0]
      simp only [x1.2 _ (cof_lt hf), x1.2 _ (cof_lt hg), x1.2 _ (cof_lt hh)]
      have cf := cof_ok (o := o) s.nodes l f σ
      have cg := cof_ok (o := o) s.nodes l g σ
      have ch := cof_ok (o := o) s.nodes l h σ
      cases hv : σ (o l) <;> rw [hv] at cf cg ch <;> simp only [cf, cg, ch, if_true, Bool.false_eq_true, if_false]
    refine ⟨⟨a.1, fun i e he => ?_⟩, all, b, val⟩
    cases get_setD he with
    | inr he => exact a.2 i e he
    | inl he =>
      subst he
      refine ⟨Nat.lt_of_lt_of_le hf all.1, Nat.lt_of_lt_of_le hg all.1, Nat.lt_of_lt_of_le hh all.1, b, fun σ => ?_⟩
      show den o N σ r = if den o N σ f then den o N σ g else den o N σ h
      rw [val, all.2 _ hf, all.2 _ hg, all.2 _ hh]

/-! ### The number of solutions of several diagrams together -/

/-- `rs` have `c` solutions together over the levels from `l` up to `e`. -/
structure Known where
  l : Nat
  e : Nat
  rs : List Nat
  c : Nat

abbrev Memo := Array (Option Known)

def key (M : Memo) (l e : Nat) (rs : List Nat) : Nat := (rs.foldl (fun h r => (h * 1000003 + r) % 1099511627689) (l * 1009 + e)) % M.size

/-- Over the levels from `l`, one for each of `vs`; `fin` does the rest, up to `e`. -/
def walk (N : Array Node) (e : Nat) (fin : List Nat → Memo → Option (Nat × Memo)) : List Nat → Nat → List Nat → Memo → Option (Nat × Memo)
  | [], _, rs, M => fin rs M
  | _ :: vs, l, rs, M =>
    if rs.contains 0 then some (0, M)
    else if rs.all fun r => r < 2 || lev N r != l then
      match walk N e fin vs (l + 1) rs M with
      | none => none
      | some (c, M) => some (2 * c, M)
    else
      let i := key M l e rs
      let make := fun M => match walk N e fin vs (l + 1) (rs.map (cof N l true)) M with
        | none => none
        | some (a, M) => match walk N e fin vs (l + 1) (rs.map (cof N l false)) M with
          | none => none
          | some (b, M) => some (a + b, M.setD i (some ⟨l, e, rs, a + b⟩))
      match M[i]? with
      | some (some k) => if k.l = l ∧ k.e = e ∧ k.rs = rs then some (k.c, M) else make M
      | _ => make M

/-- All are decided. -/
def last (rs : List Nat) (M : Memo) : Option (Nat × Memo) :=
  if rs.all (· == 1) then some (1, M) else if rs.contains 0 then some (0, M) else none

/-- Each of `rs` has its own variables: the number of them in `blocks`. -/
def times (N : Array Node) : List Nat → List Nat → Nat → List Nat → Memo → Option (Nat × Memo)
  | [], [], _, rs, M => last rs M
  | b :: bs, vs, l, r :: rs, M =>
    if vs.length < b then none else
    match walk N (l + b) last (vs.take b) l [r] M with
    | none => none
    | some (c, M) => match times N bs (vs.drop b) (l + b) rs M with
      | none => none
      | some (d, M) => some (c * d, M)
  | _, _, _, _, _ => none

def both (o : Nat → Nat) (N : Array Node) (rs : List Nat) (σ : Assign) : Bool := rs.all (den o N σ)

/-- The variables of the levels from `l` up to `e`. -/
def levels (O : List Nat) (l e : Nat) : List Nat := (O.drop l).take (e - l)

def Memo.Ok (O : List Nat) (N : Array Node) (M : Memo) : Prop :=
  ∀ (i : Nat) (k : Known), M[i]? = some (some k) → Counts (both (O.getD · 0) N k.rs) (levels O k.l k.e) k.c

/-- `f` counts over `V`. -/
def Fine (O : List Nat) (N : Array Node) (V : List Nat) (rs : List Nat) (M : Memo) (m : Option (Nat × Memo)) : Prop :=
  ∀ c M', m = some (c, M') → M.Ok O N → M'.Ok O N ∧ Counts (both (O.getD · 0) N rs) V c

theorem both_cof (N : Array Node) (l : Nat) (rs : List Nat) (σ : Assign) :
    both o N (rs.map (cof N l (σ (o l)))) σ = both o N rs σ := by
  unfold both
  induction rs with
  | nil => rfl
  | cons r rs ih => simp only [List.map_cons, List.all_cons, cof_ok, ih]

theorem counts_step {f f1 f0 : Assign → Bool} {v : Nat} {V : List Nat} {a b : Nat} (hv : v ∉ V)
    (h : ∀ σ, f σ = if σ v then f1 σ else f0 σ) (h1 : Counts f1 V a) (h0 : Counts f0 V b) : Counts f (v :: V) (a + b) := by
  refine ⟨fun σ τ e => ?_, fun σ => ?_⟩
  · have e' := fun x hx => e x (List.mem_cons_of_mem _ hx)
    rw [h, h, e v (List.mem_cons_self _ _), h1.dep σ τ e', h0.dep σ τ e']
  · have key : ∀ (b : Bool) (U : List Nat) (σ : Assign), v ∉ U → σ v = b → count U f σ = count U (if b then f1 else f0) σ := by
      intro b U
      induction U with
      | nil => intro σ _ e; show (f σ).toNat = _; rw [h, e]; cases b <;> rfl
      | cons u U ih =>
        intro σ m e
        have ne : v ≠ u := fun e => m (e ▸ List.mem_cons_self _ _)
        have m := fun k => m (List.mem_cons_of_mem _ k)
        simp only [count]
        rw [ih _ m (by rw [upd, if_neg ne]; exact e), ih _ m (by rw [upd, if_neg ne]; exact e)]
    show count V f (upd σ v true) + count V f (upd σ v false) = a + b
    rw [key true V _ hv (by simp [upd]), key false V _ hv (by simp [upd])]
    exact congr (congrArg _ (h1.cnt _)) (h0.cnt _)

theorem both_zero {N : Array Node} {rs : List Nat} (h : rs.contains 0 = true) (σ : Assign) : both o N rs σ = false :=
  Bool.eq_false_iff.mpr fun t => by
    have := List.all_eq_true.mp t 0 (by simpa using h)
    rw [den_zero] at this; cases this

theorem levels_cons {O V : List Nat} {v l e : Nat} (fr : Fresh O) (h : v :: V = levels O l e) :
    O.getD l 0 = v ∧ V = levels O (l + 1) e ∧ v ∉ V := by
  have f : Fresh (v :: V) := by
    rw [h]
    exact (Domains.fresh_append (B := (O.drop l).drop (e - l)) (by
      rw [levels, List.take_append_drop]
      exact (Domains.fresh_append (A := O.take l) (by rw [List.take_append_drop]; exact fr)).2.1)).1
  unfold levels at h ⊢
  cases he : e - l with
  | zero => rw [he] at h; cases h
  | succ k =>
    cases hd : O.drop l with
    | nil => rw [he, hd] at h; cases h
    | cons w T =>
      rw [he, hd, List.take_succ_cons] at h
      have hT : O.drop (l + 1) = T := by rw [Nat.add_comm, ← List.drop_drop, hd]; rfl
      refine ⟨?_, by rw [hT, (List.cons.inj h).2]; congr 1; omega, f.1⟩
      have g : (O.drop l)[0]? = some w := by rw [hd]; simp
      rw [List.getElem?_drop, Nat.add_zero] at g
      rw [List.getD_eq_getElem?, g, (List.cons.inj h).1]; rfl

theorem walk_ok {O : List Nat} {N : Array Node} {e : Nat} {fin : List Nat → Memo → Option (Nat × Memo)} {W : List Nat}
    (hfin : ∀ rs M, Fine O N W rs M (fin rs M)) (fr : Fresh O) :
    ∀ {vs : List Nat} {l : Nat} {rs : List Nat} {M : Memo}, vs ++ W = levels O l e → Fine O N (vs ++ W) rs M (walk N e fin vs l rs M)
  | [], _, rs, M, _ => hfin rs M
  | v :: vs, l, rs, M, hO => by
    intro c M' h hM
    have ⟨hv, hO', nv⟩ := levels_cons fr hO
    have ih := fun rs M => walk_ok hfin fr (rs := rs) (M := M) hO'
    unfold walk at h
    split at h
    · rename_i z
      cases h
      have : both (O.getD · 0) N rs = fun _ => false := funext fun σ => both_zero z σ
      rw [this]
      exact ⟨hM, fun _ _ _ => rfl, count_const_false _⟩
    split at h
    · rename_i same
      split at h
      · cases h
      · rename_i c' M1 h1
        cases h
        have ⟨a, b⟩ := ih rs M _ _ h1 hM
        refine ⟨a, ?_⟩
        rw [Nat.two_mul]
        exact counts_step nv (fun σ => by rw [ite_self]) b b
    · simp only at h
      have make : ∀ i, (match walk N e fin vs (l + 1) (rs.map (cof N l true)) M with
          | none => none
          | some (a, M) => match walk N e fin vs (l + 1) (rs.map (cof N l false)) M with
            | none => none
            | some (b, M) => some (a + b, M.setD i (some ⟨l, e, rs, a + b⟩))) = some (c, M') →
          M'.Ok O N ∧ Counts (both (O.getD · 0) N rs) (v :: (vs ++ W)) c := by
        intro i h
        split at h
        · cases h
        rename_i a M1 h1
        split at h
        · cases h
        rename_i b M0 h0
        cases h
        have ⟨m1, c1⟩ := ih _ _ _ _ h1 hM
        have ⟨m0, c0⟩ := ih _ _ _ _ h0 m1
        have ok : Counts (both (O.getD · 0) N rs) (v :: (vs ++ W)) (a + b) := counts_step nv (fun σ => by
          have k := both_cof (o := (O.getD · 0)) N l rs σ
          rw [← k]
          show both _ N (rs.map (cof N l (σ (O.getD l 0)))) σ = _
          rw [hv]
          cases σ v <;> rfl) c1 c0
        refine ⟨fun j k hk => ?_, ok⟩
        cases get_setD hk with
        | inl hk => cases hk; rw [← hO]; exact ok
        | inr hk => exact m0 j k hk
      split at h
      · rename_i k hk
        split at h
        · rename_i e'
          obtain ⟨rfl, rfl, rfl⟩ := e'
          cases h
          exact ⟨hM, by have := hM _ _ hk; rw [← hO] at this; exact this⟩
        · exact make _ h
      · exact make _ h

theorem last_ok {O : List Nat} {N : Array Node} (rs : List Nat) (M : Memo) : Fine O N [] rs M (last rs M) := by
  intro c M' h hM
  unfold last at h
  have const : ∀ b : Bool, (∀ σ, both (O.getD · 0) N rs σ = b) → Counts (both (O.getD · 0) N rs) [] b.toNat := fun b e =>
    ⟨fun σ τ _ => by rw [e, e], fun σ => by show (both _ _ _ σ).toNat = _; rw [e]⟩
  split at h
  · rename_i a
    cases h
    refine ⟨hM, const true fun σ => List.all_eq_true.mpr fun r hr => ?_⟩
    rw [eq_of_beq (List.all_eq_true.mp a r hr)]; exact den_one
  · split at h
    · rename_i a
      cases h
      exact ⟨hM, const false (both_zero a)⟩
    · cases h

/-- The one in core uses `Classical.choice`. -/
theorem drop_take : ∀ (m n : Nat) (l : List Nat), (l.take m).drop n = (l.drop n).take (m - n)
  | _, 0, _ => rfl
  | 0, _ + 1, _ => by rw [Nat.zero_sub]; rfl
  | _ + 1, _ + 1, [] => by rw [List.take_nil, List.drop_nil, List.take_nil]
  | m + 1, n + 1, _ :: l => by rw [Nat.add_sub_add_right]; exact drop_take m n l

theorem times_ok {O : List Nat} {N : Array Node} {e : Nat} (fr : Fresh O) :
    ∀ {bs vs : List Nat} {l : Nat} {rs : List Nat} {M : Memo}, vs = levels O l e → Fine O N vs rs M (times N bs vs l rs M)
  | [], [], _, rs, M, _ => last_ok rs M
  | [], _ :: _, _, _, _, _ => fun _ _ h => by cases h
  | _ :: _, [], _, [], _, _ => fun _ _ h => by cases h
  | _ :: _, _ :: _, _, [], _, _ => fun _ _ h => by cases h
  | b :: bs, vs, l, r :: rs, M, hv => by
    intro c M' h hM
    unfold times at h
    split at h
    · cases h
    rename_i hb
    split at h
    · cases h
    rename_i c1 M1 h1
    split at h
    · cases h
    rename_i c2 M2 h2
    cases h
    have len : vs.length ≤ e - l := by rw [hv, levels, List.length_take]; exact Nat.min_le_left _ _
    have front : vs.take b ++ [] = levels O l (l + b) := by
      rw [List.append_nil, hv, levels, levels, List.take_take, Nat.min_eq_left (Nat.le_trans (Nat.not_lt.mp hb) len), Nat.add_sub_cancel_left]
    have back : vs.drop b = levels O (l + b) e := by
      rw [hv, levels, levels, drop_take, List.drop_drop, Nat.add_comm b l, Nat.sub_sub]
    have ⟨m1, k1⟩ := walk_ok (fun rs M => last_ok rs M) fr front _ _ h1 hM
    have ⟨m2, k2⟩ := times_ok fr back _ _ h2 m1
    refine ⟨m2, ?_⟩
    have f : Fresh vs := by
      rw [hv]
      exact (Domains.fresh_append (B := (O.drop l).drop (e - l)) (by
        rw [levels, List.take_append_drop]
        exact (Domains.fresh_append (A := O.take l) (by rw [List.take_append_drop]; exact fr)).2.1)).1
    rw [List.append_nil] at k1
    have k := k1.and k2 (Domains.fresh_append (by rw [List.take_append_drop]; exact f)).2.2
    rw [List.take_append_drop] at k
    exact (funext fun σ => by simp [both] : (fun σ => both (O.getD · 0) N [r] σ && both (O.getD · 0) N rs σ) =
      both (O.getD · 0) N (r :: rs)) ▸ k

end Bdd
end Certify
