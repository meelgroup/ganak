-- SPDX-License-Identifier: MIT

/-
Rules `x` and `j` of count proofs. `x`, pigeonhole: rows that each have a true form, and columns in which only one
can be true. As many columns as rows: each has exactly one; fewer: no solution. `j`: two forms are always equal.
-/
import Certify.Define
import Certify.Batch

namespace Certify

structure Pigeon where
  /-- The number of columns, which are 1..`width`. -/
  width : Nat
  /-- The new constraints say that at most one form is true in each of the last `last` rows, -/
  last : Nat
  /-- and that one is true in each column. -/
  full : Bool
  /-- A constraint, and the column of each of its forms. -/
  rows : List (Nat × List Nat)
  /-- For each row and each form in it: a constraint for each form of its column in the rows before,
  the closest row first, by which both cannot be true. -/
  excl : List Nat
deriving Repr, DecidableEq

namespace Pigeon

abbrev Cell := Nat × Form

def cells : List Nat → Con → Option (List Cell)
  | [], [] => some []
  | k :: ks, f :: fs => (cells ks fs).map ((k, f) :: ·)
  | _, _ => none

def apart (R : Array Con) (x : Cell) : List Cell → List Nat → Option (List Nat)
  | [], hs => some hs
  | p :: ps, hs =>
    if p.1 = x.1 then
      match hs with
      | [] => none
      | h :: hs =>
        match R[h]? with
        | none => none
        | some c => if c.all fun f => f = x.2.not || f = p.2.not then apart R x ps hs else none
    else apart R x ps hs

def rowApart (R : Array Con) (before : List Cell) : List Cell → List Nat → Option (List Nat)
  | [], hs => some hs
  | x :: xs, hs =>
    match apart R x before hs with
    | none => none
    | some hs => rowApart R before xs hs

/-- The rows, the last one first. `before` has the cells of `done`. -/
def grid (R : Array Con) (q : Nat) : List (Nat × List Nat) → (done : List (List Cell)) → (before : List Cell) →
    List Nat → Option (List (List Cell))
  | [], done, _, _ => some done
  | (i, ks) :: rows, done, before, hs =>
    match R[i]? with
    | none => none
    | some c =>
      match cells ks c with
      | none => none
      | some r =>
        if r.all fun x => 0 < x.1 && x.1 ≤ q then
          match rowApart R before r hs with
          | none => none
          | some hs => grid R q rows (r :: done) (r ++ before) hs
        else none

def pairs : List Cell → List Con
  | [] => []
  | x :: r => (r.filter (·.1 ≠ x.1)).map (fun y => [x.2.not, y.2.not]) ++ pairs r

def column (G : List (List Cell)) (k : Nat) : Con := G.bind fun r => (r.filter (·.1 = k)).map (·.2)

def columns (G : List (List Cell)) : Nat → List Con
  | 0 => []
  | k + 1 => column G (k + 1) :: columns G k

def news (p : Pigeon) (R : Array Con) : Option (List Con) :=
  match grid R p.width p.rows [] [] p.excl with
  | none => none
  | some G =>
    if p.width < G.length then some [[]]
    else if p.width = G.length then
      some ((G.take p.last).bind pairs ++ if p.full then columns G p.width else [])
    else none

def allNews (R : Array Con) : List Pigeon → List (List Con) → Option (List (List Con))
  | [], acc => some acc
  | p :: ps, acc =>
    match p.news R with
    | none => none
    | some N => allNews R ps (N :: acc)

/-- What follows from the rows of the last of `ps` comes first. -/
def run (ps : List Pigeon) (V : List Nat) (R : List Con) : Option (List Nat × List Con) :=
  let a := ofList R
  match allNews a ps [] with
  | none => none
  | some N => some (V, N.join ++ R)

theorem fresh_length : ∀ {q : Nat} {T : List Nat}, Fresh T → (∀ t ∈ T, 0 < t ∧ t ≤ q) → T.length ≤ q
  | 0, [], _, _ => Nat.le_refl 0
  | 0, t :: T, _, h => by have := h t (List.mem_cons_self _ _); omega
  | q + 1, T, hf, h => by
    have ih := fresh_length (q := q) (T := T.filter (· ≠ q + 1)) (hf.filter _) fun t m => by
      have ⟨m, e⟩ := List.mem_filter.mp m
      have := h t m
      have e : t ≠ q + 1 := of_decide_eq_true e
      exact ⟨this.1, by omega⟩
    by_cases m : q + 1 ∈ T
    · have : ∀ {A B : List Nat}, Perm A B → A.length = B.length := fun p => by
        induction p with
        | nil => rfl
        | cons _ _ ih => exact congrArg (· + 1) ih
        | swap => rfl
        | trans _ _ a b => exact a.trans b
      have := this (perm_front hf m)
      rw [List.length_cons] at this
      omega
    · rw [filter_ne m] at ih; omega

variable {σ : Assign}

def Hit (σ : Assign) (G : List (List Cell)) (t : Nat) : Prop := ∃ r ∈ G, ∃ x ∈ r, x.1 = t ∧ x.2.eval σ = true

theorem Hit.up {G : List (List Cell)} {t : Nat} {r : List Cell} : Hit σ G t → Hit σ (r :: G) t
  | ⟨s, m, h⟩ => ⟨s, List.mem_cons_of_mem _ m, h⟩

/-- Each row has a true form, and true forms of different rows are in different columns. -/
def Good (σ : Assign) : List (List Cell) → Prop
  | [] => True
  | r :: G => (∃ x ∈ r, x.2.eval σ = true) ∧ (∀ x ∈ r, x.2.eval σ = true → ¬ Hit σ G x.1) ∧ Good σ G

theorem Good.one : ∀ {G : List (List Cell)}, Good σ G → ∃ T, Fresh T ∧ T.length = G.length ∧ ∀ t ∈ T, Hit σ G t
  | [], _ => ⟨[], trivial, rfl, fun _ h => nomatch h⟩
  | r :: G, ⟨⟨x, m, e⟩, no, g⟩ => by
    obtain ⟨T, f, l, a⟩ := g.one
    refine ⟨x.1 :: T, ⟨fun h => no x m e (a _ h), f⟩, congrArg (· + 1) l, fun t h => ?_⟩
    cases List.mem_cons.mp h with
    | inl h => exact ⟨r, List.mem_cons_self _ _, x, m, h.symm, e⟩
    | inr h => exact (a t h).up

theorem Good.two {s : List Cell} {x y : Cell} (hx : x ∈ s) (hy : y ∈ s) (ne : x.1 ≠ y.1) (ex : x.2.eval σ = true)
    (ey : y.2.eval σ = true) : ∀ {G : List (List Cell)}, Good σ G → s ∈ G →
    ∃ T, Fresh T ∧ T.length = G.length + 1 ∧ ∀ t ∈ T, Hit σ G t
  | r :: G, ⟨⟨z, m, e⟩, no, g⟩, h => by
    cases List.mem_cons.mp h with
    | inl h =>
      subst h
      obtain ⟨T, f, l, a⟩ := g.one
      refine ⟨x.1 :: y.1 :: T, ⟨fun h => ?_, fun h => no y hy ey (a _ h), f⟩, by
        show T.length + 2 = G.length + 1 + 1; omega, fun t h => ?_⟩
      · cases List.mem_cons.mp h with
        | inl h => exact ne h
        | inr h => exact no x hx ex (a _ h)
      · cases List.mem_cons.mp h with
        | inl h => exact ⟨s, List.mem_cons_self _ _, x, hx, h.symm, ex⟩
        | inr h =>
          cases List.mem_cons.mp h with
          | inl h => exact ⟨s, List.mem_cons_self _ _, y, hy, h.symm, ey⟩
          | inr h => exact (a t h).up
    | inr h =>
      obtain ⟨T, f, l, a⟩ := Good.two hx hy ne ex ey g h
      refine ⟨z.1 :: T, ⟨fun h => no z m e (a _ h), f⟩, congrArg (· + 1) l, fun t h => ?_⟩
      cases List.mem_cons.mp h with
      | inl h => exact ⟨r, List.mem_cons_self _ _, z, m, h.symm, e⟩
      | inr h => exact (a t h).up

theorem cells_eval : ∀ {ks : List Nat} {c : Con} {r : List Cell}, cells ks c = some r → r.map (·.2) = c
  | [], [], r, h => by cases h; rfl
  | k :: ks, f :: fs, r, h => by
    unfold cells at h
    cases e : cells ks fs with
    | none => rw [e] at h; cases h
    | some r' => rw [e] at h; cases h; exact congrArg (f :: ·) (cells_eval e)

theorem apart_ok {R : List Con} (hR : evalAll R σ = true) {x : Cell} (ex : x.2.eval σ = true) :
    ∀ {ps : List Cell} {hs hs' : List Nat}, apart ⟨R⟩ x ps hs = some hs' → ∀ p ∈ ps, p.1 = x.1 → p.2.eval σ = false
  | q :: ps, hs, hs', h, p, m, e => by
    unfold apart at h
    split at h
    · split at h
      · cases h
      · split at h
        · cases h
        · rename_i c hc
          split at h
          · rename_i hall
            cases List.mem_cons.mp m with
            | inr m => exact apart_ok hR ex h p m e
            | inl m =>
              subst m
              have hc := evalAll_iff.mp hR c (Define.array_mem hc)
              obtain ⟨f, hf, ef⟩ := List.any_eq_true.mp hc
              have := List.all_eq_true.mp hall f hf
              rw [Bool.or_eq_true] at this
              cases this with
              | inl a => rw [of_decide_eq_true a, Form.eval_not, ex] at ef; cases ef
              | inr a =>
                rw [of_decide_eq_true a, Form.eval_not] at ef
                cases b : p.2.eval σ
                · rfl
                · rw [b] at ef; cases ef
          · cases h
    · rename_i ne
      cases List.mem_cons.mp m with
      | inl m => subst m; exact absurd e ne
      | inr m => exact apart_ok hR ex h p m e

theorem rowApart_ok {R : List Con} (hR : evalAll R σ = true) {before : List Cell} : ∀ {r : List Cell} {hs hs' : List Nat},
    rowApart ⟨R⟩ before r hs = some hs' → ∀ x ∈ r, x.2.eval σ = true → ∀ p ∈ before, p.1 = x.1 → p.2.eval σ = false
  | y :: r, hs, hs', h, x, m, ex => by
    unfold rowApart at h
    split at h
    · cases h
    · rename_i ha
      cases List.mem_cons.mp m with
      | inl m => subst m; exact apart_ok hR ex ha
      | inr m => exact rowApart_ok hR h x m ex

/-- What does not depend on the assignment. -/
def Within (q : Nat) (R : List Con) (G : List (List Cell)) : Prop :=
  ∀ r ∈ G, ∀ x ∈ r, (0 < x.1 ∧ x.1 ≤ q) ∧ ∃ c ∈ R, x.2 ∈ c

theorem grid_ok {R : List Con} {q : Nat} : ∀ {rows : List (Nat × List Nat)} {done G : List (List Cell)} {before : List Cell}
    {hs : List Nat}, grid ⟨R⟩ q rows done before hs = some G → (∀ r ∈ done, ∀ x ∈ r, x ∈ before) → Within q R done →
    Within q R G ∧ ∀ σ, evalAll R σ = true → Good σ done → Good σ G
  | [], done, G, before, hs, h, _, w => by cases h; exact ⟨w, fun _ _ g => g⟩
  | (i, ks) :: rows, done, G, before, hs, h, hb, w => by
    unfold grid at h
    split at h
    · cases h
    · rename_i c hc
      have hc := Define.array_mem hc
      split at h
      · cases h
      · rename_i r hr
        have hr := cells_eval hr
        split at h
        · rename_i hq
          split at h
          · cases h
          · rename_i ha
            have ih := grid_ok h (fun s m x mx => by
              cases List.mem_cons.mp m with
              | inl m => subst m; exact List.mem_append.mpr (.inl mx)
              | inr m => exact List.mem_append.mpr (.inr (hb s m x mx))) (fun s m x mx => by
              cases List.mem_cons.mp m with
              | inr m => exact w s m x mx
              | inl m =>
                subst m
                have := List.all_eq_true.mp hq x mx
                rw [Bool.and_eq_true] at this
                exact ⟨⟨of_decide_eq_true this.1, of_decide_eq_true this.2⟩, c, hc, hr ▸ List.mem_map_of_mem _ mx⟩)
            refine ⟨ih.1, fun σ hR g => ih.2 σ hR ⟨?_, fun x mx ex => ?_, g⟩⟩
            · obtain ⟨f, mf, ef⟩ := List.any_eq_true.mp (evalAll_iff.mp hR c hc)
              rw [← hr] at mf
              obtain ⟨x, mx, e⟩ := List.mem_map.mp mf
              exact ⟨x, mx, e ▸ ef⟩
            · intro ⟨s, ms, p, mp, e, ep⟩
              rw [rowApart_ok hR ha x mx ex p (hb s ms p mp) e] at ep
              cases ep
        · cases h

theorem pairs_mem {d : Con} : ∀ {r : List Cell}, d ∈ pairs r →
    ∃ x ∈ r, ∃ y ∈ r, x.1 ≠ y.1 ∧ d = [x.2.not, y.2.not]
  | x :: r, h => by
    cases List.mem_append.mp h with
    | inl h =>
      obtain ⟨y, m, e⟩ := List.mem_map.mp h
      have ⟨m, ne⟩ := List.mem_filter.mp m
      exact ⟨x, List.mem_cons_self _ _, y, List.mem_cons_of_mem _ m, (of_decide_eq_true ne).symm, e.symm⟩
    | inr h =>
      obtain ⟨a, ma, b, mb, h⟩ := pairs_mem h
      exact ⟨a, List.mem_cons_of_mem _ ma, b, List.mem_cons_of_mem _ mb, h⟩

theorem mem_take {α} {a : α} : ∀ {n : Nat} {l : List α}, a ∈ l.take n → a ∈ l
  | 0, _, h => by rw [List.take_zero] at h; cases h
  | n + 1, [], h => by cases h
  | n + 1, b :: l, h => by
    rw [List.take_succ_cons] at h
    cases List.mem_cons.mp h with
    | inl e => exact e ▸ List.mem_cons_self _ _
    | inr h => exact List.mem_cons_of_mem _ (mem_take h)

theorem mem_column {f : Form} {G : List (List Cell)} {k : Nat} :
    f ∈ column G k ↔ ∃ r ∈ G, ∃ x ∈ r, x.1 = k ∧ x.2 = f := by
  unfold column
  constructor
  · intro h
    obtain ⟨r, m, h⟩ := List.mem_bind.mp h
    obtain ⟨x, mx, e⟩ := List.mem_map.mp h
    have ⟨mx, ek⟩ := List.mem_filter.mp mx
    exact ⟨r, m, x, mx, of_decide_eq_true ek, e⟩
  · intro ⟨r, m, x, mx, ek, e⟩
    exact List.mem_bind.mpr ⟨r, m, List.mem_map.mpr ⟨x, List.mem_filter.mpr ⟨mx, decide_eq_true ek⟩, e⟩⟩

theorem mem_columns {d : Con} {G : List (List Cell)} : ∀ {q : Nat}, d ∈ columns G q →
    ∃ k, (0 < k ∧ k ≤ q) ∧ column G k = d
  | q + 1, h => by
    cases List.mem_cons.mp h with
    | inl e => exact ⟨q + 1, ⟨by omega, Nat.le_refl _⟩, e.symm⟩
    | inr h => have ⟨k, b, e⟩ := mem_columns h; exact ⟨k, ⟨b.1, Nat.le_succ_of_le b.2⟩, e⟩

theorem news_ok {p : Pigeon} {R N : List Con} (h : p.news ⟨R⟩ = some N) :
    (∀ d ∈ N, ∀ f ∈ d, ∃ c ∈ R, ∃ g ∈ c, f.vars = g.vars) ∧ ∀ σ, evalAll R σ = true → evalAll N σ = true := by
  unfold news at h
  split at h
  · cases h
  · rename_i G hG
    have ⟨w, good⟩ := grid_ok hG (fun _ m => nomatch m) (fun _ m => nomatch m)
    have bound : ∀ {σ : Assign} t, Hit σ G t → 0 < t ∧ t ≤ p.width := fun t ⟨r, mr, x, mx, e, _⟩ => e ▸ (w r mr x mx).1
    split at h
    · rename_i hw
      cases h
      refine ⟨fun d hd f hf => ?_, fun σ hR => ?_⟩
      · cases List.mem_singleton.mp hd; cases hf
      · obtain ⟨T, f, l, a⟩ := (good σ hR trivial).one
        have := fresh_length f fun t m => bound t (a t m)
        omega
    split at h
    · rename_i hw
      cases h
      constructor
      · intro d hd f hf
        cases List.mem_append.mp hd with
        | inl hd =>
          obtain ⟨r, mr, hd⟩ := List.mem_bind.mp hd
          obtain ⟨x, mx, y, my, _, e⟩ := pairs_mem hd
          have mr := mem_take mr
          subst e
          cases List.mem_cons.mp hf with
          | inl e => obtain ⟨_, c, hc, m⟩ := w r mr x mx; exact ⟨c, hc, _, m, e ▸ rfl⟩
          | inr h =>
            obtain ⟨_, c, hc, m⟩ := w r mr y my
            exact ⟨c, hc, _, m, List.mem_singleton.mp h ▸ rfl⟩
        | inr hd =>
          split at hd
          · obtain ⟨k, _, e⟩ := mem_columns hd
            subst e
            obtain ⟨r, mr, x, mx, _, e⟩ := mem_column.mp hf
            obtain ⟨_, c, hc, m⟩ := w r mr x mx
            exact ⟨c, hc, _, m, e ▸ rfl⟩
          · cases hd
      · intro σ hR
        have g := good σ hR trivial
        have small : ∀ T, Fresh T → (∀ t ∈ T, 0 < t ∧ t ≤ p.width) → ¬ T.length = G.length + 1 := fun T f b e => by
          have := fresh_length f b; omega
        refine evalAll_iff.mpr fun d hd => ?_
        cases List.mem_append.mp hd with
        | inl hd =>
          obtain ⟨r, mr, hd⟩ := List.mem_bind.mp hd
          obtain ⟨x, mx, y, my, ne, e⟩ := pairs_mem hd
          subst e
          simp only [Con.eval, List.any_cons, List.any_nil, Form.eval_not]
          cases ex : x.2.eval σ
          · rfl
          · cases ey : y.2.eval σ
            · rfl
            · obtain ⟨T, f, l, a⟩ := g.two mx my ne ex ey (mem_take mr)
              exact absurd l (small T f fun t m => bound t (a t m))
        | inr hd =>
          split at hd
          · obtain ⟨k, hk, e⟩ := mem_columns hd
            subst e
            cases ev : Con.eval (column G k) σ
            · obtain ⟨T, f, l, a⟩ := g.one
              refine absurd (congrArg (· + 1) l) (small (k :: T) ⟨fun m => ?_, f⟩ fun t m => ?_)
              · obtain ⟨r, mr, x, mx, e, ex⟩ := a _ m
                have : Con.eval (column G k) σ = true :=
                  List.any_eq_true.mpr ⟨x.2, mem_column.mpr ⟨r, mr, x, mx, e, rfl⟩, ex⟩
                rw [ev] at this; cases this
              · cases List.mem_cons.mp m with
                | inl e => exact e ▸ hk
                | inr m => exact bound t (a t m)
            · rfl
          · cases hd
    · cases h

theorem allNews_ok {R : List Con} : ∀ {ps : List Pigeon} {acc N : List (List Con)}, allNews ⟨R⟩ ps acc = some N →
    ∀ D ∈ N, D ∈ acc ∨ ∃ p : Pigeon, p.news ⟨R⟩ = some D
  | [], acc, N, h, D, m => by cases h; exact .inl m
  | p :: ps, acc, N, h, D, m => by
    unfold allNews at h
    split at h
    · cases h
    · rename_i M hM
      cases allNews_ok h D m with
      | inr h => exact .inr h
      | inl h =>
        cases List.mem_cons.mp h with
        | inl e => exact .inr ⟨p, e ▸ hM⟩
        | inr h => exact .inl h

theorem run_ok {ps : List Pigeon} {V V' : List Nat} {R R' : List Con} (h : run ps V R = some (V', R'))
    (hf : Fresh V) (ho : Over V R) : Define.Keeps V R V' R' := by
  unfold run at h
  simp only [ofList_eq] at h
  split at h
  · cases h
  · rename_i N hN
    cases h
    have all : ∀ d ∈ N.join, ∃ D, d ∈ D ∧ ∃ p : Pigeon, p.news ⟨R⟩ = some D := fun d m => by
      obtain ⟨D, mD, m⟩ := List.mem_join.mp m
      exact ⟨D, m, (allNews_ok hN D mD).resolve_left fun h => nomatch h⟩
    refine ⟨hf, fun d hd f mf v hv => ?_, fun σ => Define.count_agree V σ fun τ => ?_⟩
    · cases List.mem_append.mp hd with
      | inr hd => exact ho d hd f mf v hv
      | inl hd =>
        obtain ⟨D, m, p, hp⟩ := all d hd
        obtain ⟨c, hc, g, hg, e⟩ := (news_ok hp).1 d m f mf
        exact ho c hc g hg v (e ▸ hv)
    · rw [evalAll_append]
      cases e : evalAll R τ
      · rw [Bool.and_false]
      · rw [Bool.and_true]
        exact (evalAll_iff.mpr fun d hd => by
          obtain ⟨D, m, p, hp⟩ := all d hd
          exact evalAll_iff.mp ((news_ok hp).2 τ e) d m).symm

private def ints (ls : List (List Int)) : List Con := ls.map (·.map fun l => ⟨[l.natAbs], l < 0⟩)
private def two : List Con := ints [[1, 2], [3, 4], [-1, -3], [-2, -4]]

#guard run [⟨2, 2, true, [(0, [1, 2]), (1, [1, 2])], [2, 3]⟩] [1, 2, 3, 4] two =
  some ([1, 2, 3, 4], ints [[-3, -4], [-1, -2], [4, 2], [3, 1]] ++ two)
#guard run [⟨2, 1, false, [(0, [1, 2]), (1, [1, 2])], [2, 3]⟩] [1, 2, 3, 4] two = some ([1, 2, 3, 4], ints [[-3, -4]] ++ two)
#guard run [⟨3, 1, false, [(0, [1, 2]), (1, [1, 2])], [2, 3]⟩] [1, 2, 3, 4] two = none
#guard run [⟨2, 1, false, [(0, [1, 2]), (1, [1, 2])], [3, 2]⟩] [1, 2, 3, 4] two = none
#guard run [⟨2, 1, false, [(0, [1, 2]), (1, [1, 2])], [2]⟩] [1, 2, 3, 4] two = none
#guard run [⟨2, 1, false, [(0, [1, 2]), (0, [1, 2])], [2, 3]⟩] [1, 2, 3, 4] two = none
#guard run [⟨2, 1, false, [(0, [1, 3]), (1, [1, 2])], [2]⟩] [1, 2, 3, 4] two = none
#guard run [⟨2, 1, false, [(0, [1]), (1, [1, 2])], [2]⟩] [1, 2, 3, 4] two = none
#guard run [⟨2, 1, false, [(0, [1, 2])], []⟩] [1, 2, 3, 4] two = none
#guard run [⟨1, 0, false, [(0, [1]), (1, [1])], [2]⟩] [1, 2] (ints [[1], [2], [-1, -2]]) =
  some ([1, 2], [] :: ints [[1], [2], [-1, -2]])

end Pigeon

/-- Two forms that are always the same. -/
structure Twin where
  a : Form
  b : Form
  /-- Constraint `i` has `b`, and `a` excludes its other forms; `j` has `a`, and `b` excludes its other forms. -/
  i : Nat
  j : Nat
  /-- If not 0: add the equation of an earlier twin, counted from 1. -/
  via : Nat
  /-- The constraints that say so, for the forms of `i`, then for those of `j`. -/
  hints : List Nat
deriving Repr, DecidableEq

namespace Twin

/-- If `a` is true then so is `b`. -/
def gives (R : Array Con) (a b : Form) : Con → List Nat → Option (List Nat)
  | [], hs => some hs
  | f :: c, hs =>
    if f = b then gives R a b c hs
    else match hs with
      | [] => none
      | h :: hs =>
        match R[h]? with
        | none => none
        | some d => if d.all fun g => g = a.not || g = f.not then gives R a b c hs else none

def step (R : Array Con) (E : Array Form) (t : Twin) : Option Form :=
  match R[t.i]?, R[t.j]? with
  | some c, some d =>
    if c.contains t.b && d.contains t.a then
      match gives R t.a t.b c t.hints with
      | none => none
      | some hs =>
        match gives R t.b t.a d hs with
        | none => none
        | some _ =>
          let g := (t.a.add t.b).not
          if t.via = 0 then some g
          else match E[t.via - 1]? with
            | none => none
            | some f => some (g.add f).not
    else none
  | _, _ => none

def steps (R : Array Con) : List Twin → Array Form → Option (Array Form)
  | [], E => some E
  | t :: ts, E =>
    match t.step R E with
    | none => none
    | some g => steps R ts (E.push g)

def run (ts : List Twin) (V : List Nat) (R : List Con) : Option (List Nat × List Con) :=
  let a := ofList R
  match steps a ts #[] with
  | none => none
  | some E => some (V, E.data.map (fun g => [g]) ++ R)

theorem gives_ok {R : List Con} {σ : Assign} (hR : evalAll R σ = true) {a b : Form} (ea : a.eval σ = true) :
    ∀ {c : Con} {hs hs' : List Nat}, gives ⟨R⟩ a b c hs = some hs' → Con.eval c σ = true → b.eval σ = true
  | f :: c, hs, hs', h, e => by
    unfold gives at h
    have e : (f.eval σ || Con.eval c σ) = true := e
    split at h
    · rename_i fb
      cases ef : f.eval σ
      · rw [ef] at e; exact gives_ok hR ea h e
      · exact fb ▸ ef
    · split at h
      · cases h
      · split at h
        · cases h
        · rename_i d hd
          split at h
          · rename_i hall
            obtain ⟨g, mg, eg⟩ := List.any_eq_true.mp (evalAll_iff.mp hR d (Define.array_mem hd))
            have := List.all_eq_true.mp hall g mg
            rw [Bool.or_eq_true] at this
            cases this with
            | inl q => rw [of_decide_eq_true q, Form.eval_not, ea] at eg; cases eg
            | inr q =>
              rw [of_decide_eq_true q, Form.eval_not] at eg
              cases ef : f.eval σ
              · rw [ef] at e; exact gives_ok hR ea h e
              · rw [ef] at eg; cases eg
          · cases h

def Fine (R : List Con) (g : Form) : Prop :=
  (∀ v ∈ g.vars, ∃ c ∈ R, ∃ f ∈ c, v ∈ f.vars) ∧ ∀ σ, evalAll R σ = true → g.eval σ = true

theorem add_vars {f g : Form} {v : Nat} (h : v ∈ (f.add g).not.vars) : v ∈ f.vars ∨ v ∈ g.vars :=
  (symDiff_mem [] _ _ h).resolve_left (List.not_mem_nil v)

theorem step_ok {R : List Con} {E : Array Form} {t : Twin} {g : Form} (h : t.step ⟨R⟩ E = some g)
    (hE : ∀ f ∈ E.data, Fine R f) : Fine R g := by
  unfold step at h
  split at h
  · rename_i c d hc hd
    have hc := Define.array_mem hc
    have hd := Define.array_mem hd
    split at h
    · rename_i hm
      rw [Bool.and_eq_true] at hm
      have mb : t.b ∈ c := by simpa using hm.1
      have ma : t.a ∈ d := by simpa using hm.2
      split at h
      · cases h
      · rename_i h1
        split at h
        · cases h
        · rename_i h2
          have base : Fine R (t.a.add t.b).not := by
            refine ⟨fun v hv => ?_, fun σ hR => ?_⟩
            · cases add_vars hv with
              | inl h => exact ⟨d, hd, _, ma, h⟩
              | inr h => exact ⟨c, hc, _, mb, h⟩
            · rw [Form.eval_not, Form.eval_add]
              cases ea : t.a.eval σ
              · cases eb : t.b.eval σ
                · rfl
                · rw [gives_ok hR eb h2 (evalAll_iff.mp hR d hd)] at ea; cases ea
              · rw [gives_ok hR ea h1 (evalAll_iff.mp hR c hc)]; rfl
          simp only at h
          split at h
          · cases h; exact base
          · split at h
            · cases h
            · rename_i f hf
              cases h
              have ⟨vf, ef⟩ := hE f (by
                rw [Array.getElem?_eq_data_get?] at hf
                exact List.mem_iff_get?.mpr ⟨_, hf⟩)
              refine ⟨fun v hv => (add_vars hv).elim (base.1 v) (vf v), fun σ hR => ?_⟩
              rw [Form.eval_not, Form.eval_add, base.2 σ hR, ef σ hR]; rfl
    · cases h
  · cases h

theorem steps_ok {R : List Con} : ∀ {ts : List Twin} {E E' : Array Form}, steps ⟨R⟩ ts E = some E' →
    (∀ f ∈ E.data, Fine R f) → ∀ f ∈ E'.data, Fine R f
  | [], E, E', h, hE => by cases h; exact hE
  | t :: ts, E, E', h, hE => by
    unfold steps at h
    split at h
    · cases h
    · rename_i g hg
      refine steps_ok h fun f m => ?_
      rw [Array.push_data] at m
      cases List.mem_append.mp m with
      | inl m => exact hE f m
      | inr m => exact List.mem_singleton.mp m ▸ step_ok hg hE

theorem run_ok {ts : List Twin} {V V' : List Nat} {R R' : List Con} (h : run ts V R = some (V', R'))
    (hf : Fresh V) (ho : Over V R) : Define.Keeps V R V' R' := by
  unfold run at h
  simp only [ofList_eq] at h
  split at h
  · cases h
  · rename_i E hE
    cases h
    have all := steps_ok hE fun _ m => nomatch m
    refine ⟨hf, fun d hd f mf v hv => ?_, fun σ => Define.count_agree V σ fun τ => ?_⟩
    · cases List.mem_append.mp hd with
      | inr hd => exact ho d hd f mf v hv
      | inl hd =>
        obtain ⟨g, mg, e⟩ := List.mem_map.mp hd
        subst e
        cases List.mem_singleton.mp mf
        obtain ⟨c, hc, f, hf, h⟩ := (all _ mg).1 v hv
        exact ho c hc f hf v h
    · rw [evalAll_append]
      cases e : evalAll R τ
      · rw [Bool.and_false]
      · rw [Bool.and_true]
        exact (evalAll_iff.mpr fun d hd => by
          obtain ⟨g, mg, e'⟩ := List.mem_map.mp hd
          subst e'
          show (g.eval τ || false) = true
          rw [(all g mg).2 τ e]; rfl).symm

private def ints (ls : List (List Int)) : List Con := ls.map (·.map fun l => ⟨[l.natAbs], l < 0⟩)
private def three : List Con := ints [[1, 2], [3, 2], [4, 2], [-1, -2], [-3, -2], [-4, -2]]
private def lit (v : Nat) : Form := ⟨[v], false⟩

#guard run [⟨lit 3, lit 1, 0, 1, 0, [4, 3]⟩, ⟨lit 4, lit 3, 1, 2, 1, [5, 4]⟩] [1, 2, 3, 4] three =
  some ([1, 2, 3, 4], [⟨[1, 3], true⟩] :: [⟨[1, 4], true⟩] :: three)
#guard run [⟨lit 3, lit 1, 0, 1, 0, [4]⟩] [1, 2, 3, 4] three = none
#guard run [⟨lit 3, lit 1, 0, 1, 1, [4, 3]⟩] [1, 2, 3, 4] three = none
#guard run [⟨lit 3, lit 1, 1, 1, 0, [4]⟩] [1, 2, 3, 4] three = none
#guard run [⟨lit 3, lit 2, 0, 1, 0, [4, 3]⟩] [1, 2, 3, 4] three = none
#guard run [⟨lit 3, lit 1, 0, 1, 0, [3, 4]⟩] [1, 2, 3, 4] three = none

end Twin
end Certify
