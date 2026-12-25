-- SPDX-License-Identifier: MIT

/-
Rule `K` of count proofs: colorings of a graph, vertex by vertex. A state is the colors of the vertices that still
have uncolored neighbors. States that differ only by swapped colors have the same count.
-/
import Certify.Domains
import Certify.Sweep
import Certify.Symmetry

namespace Certify

/-- The numbers of the constraints that are the vertices, in the order in which to color them. -/
structure Color where
  doms : List Nat
deriving DecidableEq, Repr

namespace Color
open Domains Sweep

def hits (c : Nat) : List Bool → List Nat → Bool
  | b :: bs, x :: g => (b && x == c) || hits c bs g
  | _, _ => false

def pick {α : Type} : List Bool → List α → List α
  | b :: bs, x :: l => if b then x :: pick bs l else pick bs l
  | _, _ => []

/-- Which vertices of the state are neighbors of the new one, and which vertices, the new one first,
are in the next state. -/
structure Step where
  near : List Bool
  keep : List Bool

def cols : Nat → List Nat
  | 0 => []
  | q + 1 => q :: cols q

/-- The number of colorings of the rest. -/
def ways (q : Nat) : List Step → List Nat → Nat
  | [], _ => 1
  | s :: ss, g => sumOver (fun c => if hits c s.near g then 0 else ways q ss (pick s.keep (c :: g))) (cols q)

/-! ### Swapping two colors -/

def swap (a b x : Nat) : Nat := if x = a then b else if x = b then a else x

theorem swap_swap (a b x : Nat) : swap a b (swap a b x) = x := by
  unfold swap; repeat' split
  all_goals omega

theorem swap_inj {a b x y : Nat} (h : swap a b x = swap a b y) : x = y := by
  rw [← swap_swap a b x, h, swap_swap]

theorem swap_lt {a b x q : Nat} (ha : a < q) (hb : b < q) (hx : x < q) : swap a b x < q := by
  unfold swap; repeat' split
  all_goals assumption

theorem mem_cols {x : Nat} : ∀ {q : Nat}, x ∈ cols q ↔ x < q
  | 0 => by simp [cols]
  | q + 1 => by
    rw [cols, List.mem_cons, mem_cols (q := q)]
    exact ⟨fun h => h.elim (fun e => e ▸ Nat.lt_succ_self _) Nat.lt_succ_of_lt,
      fun h => (Nat.eq_or_lt_of_le (Nat.le_of_lt_succ h))⟩

theorem cols_fresh : ∀ q, Fresh (cols q)
  | 0 => trivial
  | q + 1 => ⟨fun m => Nat.lt_irrefl _ (mem_cols.mp m), cols_fresh q⟩

theorem sumOver_perm {A B : List Nat} (g : Nat → Nat) (p : Perm A B) : sumOver g A = sumOver g B := by
  induction p with
  | nil => rfl
  | cons _ _ ih => simp only [sumOver, ih]
  | swap => simp only [sumOver]; omega
  | trans _ _ a b => exact a.trans b

theorem sumOver_map (g h : Nat → Nat) : ∀ l : List Nat, sumOver g (l.map h) = sumOver (fun x => g (h x)) l
  | [] => rfl
  | x :: l => by simp only [List.map, sumOver, sumOver_map g h l]

theorem sum_swap {a b q : Nat} (ha : a < q) (hb : b < q) (g : Nat → Nat) :
    sumOver (fun c => g (swap a b c)) (cols q) = sumOver g (cols q) := by
  rw [← sumOver_map]
  refine sumOver_perm g (perm_of_subset ((cols_fresh q).map fun _ _ _ _ => swap_inj) (cols_fresh q) (fun x m => ?_)
    (List.length_map _ _))
  obtain ⟨y, m, e⟩ := List.mem_map.mp m
  exact e ▸ mem_cols.mpr (swap_lt ha hb (mem_cols.mp m))

theorem pick_map {α β : Type} (f : α → β) : ∀ (bs : List Bool) (l : List α), pick bs (l.map f) = (pick bs l).map f
  | [], l => by cases l <;> rfl
  | _ :: _, [] => rfl
  | b :: bs, x :: l => by cases b <;> simp [pick, pick_map f bs l]

theorem hits_swap (a b c : Nat) : ∀ (bs : List Bool) (g : List Nat), hits (swap a b c) bs (g.map (swap a b)) = hits c bs g
  | [], g => by cases g <;> rfl
  | _ :: _, [] => rfl
  | n :: bs, x :: g => by
    have : (swap a b x == swap a b c) = (x == c) := by
      by_cases e : x = c
      · subst e; rw [beq_self_eq_true, beq_self_eq_true]
      · rw [(beq_eq_false_iff_ne _ _).mpr e, (beq_eq_false_iff_ne _ _).mpr fun h => e (swap_inj h)]
    simp only [List.map, hits, this, hits_swap a b c bs g]

theorem ways_swap {a b q : Nat} (ha : a < q) (hb : b < q) : ∀ (ss : List Step) (g : List Nat),
    ways q ss (g.map (swap a b)) = ways q ss g
  | [], _ => rfl
  | s :: ss, g => by
    unfold ways
    rw [← sum_swap ha hb]
    refine sumOver_congr fun c _ => ?_
    rw [hits_swap, show swap a b c :: g.map (swap a b) = (c :: g).map (swap a b) from rfl, pick_map, ways_swap ha hb ss]

/-! ### Colors in the order in which they first occur -/

/-- The first argument is only there for termination, colors below the second one have their name. -/
def canon : Nat → Nat → List Nat → List Nat
  | 0, _, g => g
  | _, _, [] => []
  | n + 1, m, c :: r =>
    if c < m then c :: canon n m r
    else m :: canon n (m + 1) (if c = m then r else r.map (swap c m))

theorem canon_ok {q : Nat} : ∀ (n m : Nat) (g : List Nat), (∀ x ∈ g, x < q) → ∃ π : Nat → Nat,
    (∀ x, x < m → π x = x) ∧ (∀ x, x < q → π x < q) ∧ (∀ ss h, ways q ss (h.map π) = ways q ss h) ∧ canon n m g = g.map π
  | 0, m, g, _ => ⟨id, fun _ _ => rfl, fun _ h => h, fun _ h => by rw [List.map_id], by rw [List.map_id]; cases g <;> rfl⟩
  | n + 1, m, [], _ => ⟨id, fun _ _ => rfl, fun _ h => h, fun _ h => by rw [List.map_id], rfl⟩
  | n + 1, m, c :: r, hg => by
    have hc := hg c (List.mem_cons_self _ _)
    have hr : ∀ x ∈ r, x < q := fun x m => hg x (List.mem_cons_of_mem _ m)
    unfold canon
    split
    · rename_i lt
      obtain ⟨π, h1, h2, h3, h4⟩ := canon_ok n m r hr
      exact ⟨π, h1, h2, h3, by rw [h4, List.map, h1 c lt]⟩
    · rename_i ge
      have hm : m < q := Nat.lt_of_le_of_lt (Nat.le_of_not_lt ge) hc
      have same : (if c = m then r else r.map (swap c m)) = r.map (swap c m) := by
        split
        · rename_i e
          subst e
          have : swap c c = id := funext fun x => by unfold swap; split <;> simp_all
          rw [this, List.map_id]
        · rfl
      rw [same]
      obtain ⟨π, h1, h2, h3, h4⟩ := canon_ok n (m + 1) (r.map (swap c m)) fun x mx => by
        obtain ⟨y, my, e⟩ := List.mem_map.mp mx
        exact e ▸ swap_lt hc hm (hr y my)
      refine ⟨fun x => π (swap c m x), fun x lt => ?_, fun x lt => h2 _ (swap_lt hc hm lt), fun ss h => ?_, ?_⟩
      · have : swap c m x = x := by unfold swap; repeat' split
                                    all_goals omega
        show π (swap c m x) = x
        rw [this]; exact h1 x (Nat.lt_succ_of_lt lt)
      · rw [show h.map (fun x => π (swap c m x)) = (h.map (swap c m)).map π from (List.map_map ..).symm, h3, ways_swap hc hm]
      · rw [h4, List.map_map]
        have : swap c m c = m := if_pos rfl
        show _ = π (swap c m c) :: _
        rw [this, h1 m (Nat.lt_succ_self m)]; rfl

/-! ### States as numbers -/

def enc (q : Nat) : List Nat → Nat
  | [] => 0
  | c :: l => c + q * enc q l

def dec (q : Nat) : Nat → Nat → List Nat
  | 0, _ => []
  | n + 1, k => k % q :: dec q n (k / q)

theorem dec_enc {q : Nat} : ∀ {l : List Nat}, (∀ x ∈ l, x < q) → dec q l.length (enc q l) = l
  | [], _ => rfl
  | c :: l, h => by
    have hc := h c (List.mem_cons_self _ _)
    show (c + q * enc q l) % q :: dec q l.length ((c + q * enc q l) / q) = _
    rw [Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hc, Nat.add_mul_div_left _ _ (Nat.lt_of_le_of_lt (Nat.zero_le _) hc),
      Nat.div_eq_of_lt hc, Nat.zero_add, dec_enc fun x m => h x (List.mem_cons_of_mem _ m)]

theorem dec_lt {q : Nat} (hq : 0 < q) : ∀ (n k : Nat), ∀ x ∈ dec q n k, x < q
  | 0, _, _, m => nomatch m
  | n + 1, k, x, m => by
    cases List.mem_cons.mp m with
    | inl e => exact e ▸ Nat.mod_lt _ hq
    | inr m => exact dec_lt hq n _ x m

theorem dec_length (q : Nat) : ∀ n k : Nat, (dec q n k).length = n
  | 0, _ => rfl
  | n + 1, k => congrArg (· + 1) (dec_length q n _)

def branch (q : Nat) (s : Step) (g : List Nat) (m : Nat) : List Nat → Table → Table
  | [], acc => acc
  | c :: cs, acc =>
    branch q s g m cs (if hits c s.near g then acc else
      let g' := pick s.keep (c :: g)
      let k := enc q (canon g'.length 0 g')
      Table.ins k m Table.depth (Table.hash k) acc)

def layer (q : Nat) (s : Step) (n : Nat) : Table → Table → Table
  | .nil, acc => acc
  | .leaf k m t, acc => layer q s n t (branch q s (dec q n k) m (cols q) acc)
  | .node l r, acc => layer q s n r (layer q s n l acc)

def size (keep : List Bool) : Nat := (keep.filter id).length

def go (q : Nat) : List Step → Nat → Table → Option Nat
  | [], _, t => some (t.sum fun _ => 1)
  | s :: ss, n, t => if s.keep.length = n + 1 then go q ss (size s.keep) (layer q s n t .nil) else none

theorem pick_length {α : Type} : ∀ {bs : List Bool} {l : List α}, bs.length = l.length → (pick bs l).length = size bs
  | [], [], _ => rfl
  | b :: bs, x :: l, h => by
    have ih := pick_length (Nat.succ.inj h : bs.length = l.length)
    unfold size at ih ⊢
    cases b <;> simp [pick, ih]

theorem pick_mem {α : Type} {x : α} : ∀ {bs : List Bool} {l : List α}, x ∈ pick bs l → x ∈ l
  | [], l, h => by cases l <;> cases h
  | _ :: _, [], h => by cases h
  | b :: bs, y :: l, h => by
    cases b with
    | false => exact List.mem_cons_of_mem _ (pick_mem (bs := bs) h)
    | true =>
      cases List.mem_cons.mp h with
      | inl e => exact e ▸ List.mem_cons_self _ _
      | inr h => exact List.mem_cons_of_mem _ (pick_mem h)

theorem branch_sum {q : Nat} {s : Step} {ss : List Step} {g : List Nat} (hg : ∀ x ∈ g, x < q) (hl : s.keep.length = g.length + 1)
    (m : Nat) : ∀ (cs : List Nat) (acc : Table), (∀ c ∈ cs, c < q) →
    (branch q s g m cs acc).sum (fun k => ways q ss (dec q (size s.keep) k)) =
      m * sumOver (fun c => if hits c s.near g then 0 else ways q ss (pick s.keep (c :: g))) cs +
        acc.sum (fun k => ways q ss (dec q (size s.keep) k))
  | [], acc, _ => by simp [branch, sumOver]
  | c :: cs, acc, hc => by
    unfold branch
    rw [branch_sum hg hl m cs _ fun x m => hc x (List.mem_cons_of_mem _ m)]
    simp only [sumOver, Nat.mul_add]
    split
    · omega
    · have lt : ∀ x ∈ pick s.keep (c :: g), x < q := fun x mx => by
        cases List.mem_cons.mp (pick_mem mx) with
        | inl e => exact e ▸ hc c (List.mem_cons_self _ _)
        | inr mx => exact hg x mx
      obtain ⟨π, _, h2, h3, h4⟩ := canon_ok (q := q) (pick s.keep (c :: g)).length 0 (pick s.keep (c :: g)) lt
      have len : (canon (pick s.keep (c :: g)).length 0 (pick s.keep (c :: g))).length = size s.keep := by
        rw [h4, List.length_map]; exact pick_length hl
      have back : dec q (size s.keep) (enc q (canon (pick s.keep (c :: g)).length 0 (pick s.keep (c :: g)))) =
          (pick s.keep (c :: g)).map π := by
        rw [← len, dec_enc, h4]
        rw [h4]
        intro x mx
        obtain ⟨y, my, e⟩ := List.mem_map.mp mx
        exact e ▸ h2 y (lt y my)
      rw [Table.sum_ins, back, h3]; omega

theorem layer_sum {q : Nat} (hq : 0 < q) {s : Step} {ss : List Step} {n : Nat} (hl : s.keep.length = n + 1) : ∀ t acc : Table,
    (layer q s n t acc).sum (fun k => ways q ss (dec q (size s.keep) k)) =
      t.sum (fun k => ways q (s :: ss) (dec q n k)) + acc.sum (fun k => ways q ss (dec q (size s.keep) k))
  | .nil, acc => by simp [layer, Table.sum]
  | .leaf k m t, acc => by
    simp only [layer, Table.sum]
    rw [layer_sum hq hl t, branch_sum (dec_lt hq n k) (by rw [dec_length]; exact hl) m (cols q) acc fun c => mem_cols.mp]
    simp only [ways]; omega
  | .node l r, acc => by
    simp only [layer, Table.sum]
    rw [layer_sum hq hl r, layer_sum hq hl l]; omega

theorem go_ok {q : Nat} (hq : 0 < q) : ∀ {ss : List Step} {n : Nat} {t : Table} {r : Nat}, go q ss n t = some r →
    r = t.sum fun k => ways q ss (dec q n k)
  | [], _, _, _, h => by cases h; rfl
  | s :: ss, n, t, r, h => by
    unfold go at h
    split at h
    · rename_i hl
      rw [go_ok hq h, layer_sum hq hl t .nil]; rfl
    · cases h

/-! ### From the constraints to the steps -/

def bad (no : Array Nat) (d e : List Nat) (a b : Nat) : Bool := (no.getD (d.getD a 0) 0).testBit (e.getD b 0)

/-- Do `d` and `e` have to differ? Nothing if they exclude other pairs. -/
def rel (no : Array Nat) (q : Nat) (d e : List Nat) : Option Bool :=
  if (cols q).all fun a => (cols q).all fun b => bad no d e a b == false then some false
  else if (cols q).all fun a => (cols q).all fun b => bad no d e a b == (a == b) then some true
  else none

def rels (no : Array Nat) (q : Nat) (e : List Nat) : List (List Nat) → Option (List Bool)
  | [] => some []
  | d :: F => match rel no q d e, rels no q e F with
    | some b, some bs => some (b :: bs)
    | _, _ => none

def touches (no : Array Nat) (L : List (List Nat)) (d : List Nat) : Bool :=
  d.any fun a => let x := no.getD a 0; L.any fun e => e.any fun b => x.testBit b

def steps (no : Array Nat) (q : Nat) : List (List Nat) → List (List Nat) → Option (List Step)
  | _, [] => some []
  | F, e :: L =>
    let keep := (e :: F).map (touches no L)
    match rels no q e F, steps no q (pick keep (e :: F)) L with
    | some near, some ss => some (⟨near, keep⟩ :: ss)
    | _, _ => none

def run (p : Color) (V : List Nat) (R : List Con) : Option Nat :=
  match read p.doms V R with
  | none => none
  | some (no, L) =>
    let q := (L.headD []).length
    if 0 < q ∧ L.all (fun d => d.length == q) = true then
      match steps no q [] L with
      | none => none
      | some ss => go q ss 0 (.leaf 0 1 .nil)
    else none

theorem rel_ok {no : Array Nat} {q : Nat} {d e : List Nat} {r : Bool} (h : rel no q d e = some r) {a b : Nat} (ha : a < q)
    (hb : b < q) : bad no d e a b = (r && a == b) := by
  unfold rel at h
  split at h
  · rename_i hx
    cases h
    exact eq_of_beq (List.all_eq_true.mp (List.all_eq_true.mp hx a (mem_cols.mpr ha)) b (mem_cols.mpr hb))
  · split at h
    · rename_i hx
      cases h
      exact eq_of_beq (List.all_eq_true.mp (List.all_eq_true.mp hx a (mem_cols.mpr ha)) b (mem_cols.mpr hb))
    · cases h

theorem rels_ok {no : Array Nat} {q : Nat} {e : List Nat} {c : Nat} (hc : c < q) : ∀ {P : List (List Nat × Nat)} {bs : List Bool},
    rels no q e (P.map (·.1)) = some bs → (∀ p ∈ P, p.2 < q) →
    (hits c bs (P.map (·.2)) = true ↔ ∃ p ∈ P, Not2 no (p.1.getD p.2 0) (e.getD c 0))
  | [], bs, h, _ => by cases h; simp [hits]
  | p :: P, bs, h, hp => by
    simp only [List.map] at h
    unfold rels at h
    split at h
    · rename_i b bs' h1 h2
      cases h
      have r := rel_ok h1 (hp p (List.mem_cons_self _ _)) hc
      have ih := rels_ok hc h2 fun x m => hp x (List.mem_cons_of_mem _ m)
      simp only [List.map, hits, Bool.or_eq_true, ih, List.mem_cons, exists_eq_or_imp, ← r]
      exact Iff.rfl
    · cases h

theorem pick_filter {α β γ : Type} (h : α → β) (b : β → Bool) (k : α → γ) : ∀ l : List α,
    pick ((l.map h).map b) (l.map k) = (l.filter fun x => b (h x)).map k
  | [] => rfl
  | x :: l => by
    simp only [List.map, pick, pick_filter h b k l, List.filter]
    cases b (h x) <;> rfl

theorem sum_cols (g : Nat → Nat) : ∀ n, sumOver g (cols (n + 1)) = g 0 + sumOver (fun c => g (c + 1)) (cols n)
  | 0 => rfl
  | n + 1 => by
    show g (n + 1) + sumOver g (cols (n + 1)) = g 0 + (g (n + 1) + sumOver _ (cols n))
    rw [sum_cols g n]; omega

theorem sum_index (g : Nat → Nat) : ∀ e : List Nat, sumOver g e = sumOver (fun c => g (e.getD c 0)) (cols e.length)
  | [] => rfl
  | x :: e => by
    show g x + sumOver g e = _
    rw [sum_index g e, List.length_cons, sum_cols]; rfl

theorem getD_mem : ∀ {e : List Nat} {c : Nat}, c < e.length → e.getD c 0 ∈ e
  | [], _, h => absurd h (Nat.not_lt_zero _)
  | x :: e, 0, _ => List.mem_cons_self x e
  | x :: e, _ + 1, h => List.mem_cons_of_mem x (getD_mem (e := e) (Nat.lt_of_succ_lt_succ h))

theorem steps_ok {no : Array Nat} {f : Assign → Bool} {q : Nat} (F : Facts no f) : ∀ {L : List (List Nat)}
    {P : List (List Nat × Nat)} {ss : List Step} {dead : Nat} {σ : Assign}, steps no q (P.map (·.1)) L = some ss →
    Fresh L.join → (∀ d ∈ L, Group no f d ∧ d.length = q) → (∀ p ∈ P, p.2 < q ∧ p.1.length = q) →
    Inv no f σ dead L.join L → (∀ d ∈ L, ∀ v ∈ d, dead.testBit v = true ↔ ∃ p ∈ P, Not2 no (p.1.getD p.2 0) v) →
    count L.join f σ = ways q ss (P.map (·.2))
  | [], P, ss, dead, σ, hs, _, _, _, h, _ => by
    cases hs
    have : f σ = true := h.enough σ (fun _ _ => rfl) (fun _ m => nomatch m) (fun _ m => nomatch m) (fun _ m => nomatch m)
    show (f σ).toNat = 1
    rw [this]; rfl
  | e :: L, P, ss, dead, σ, hs, hf, hg, hP, h, hd => by
    unfold steps at hs
    dsimp only at hs
    split at hs
    · rename_i near ss' h1 h2
      cases hs
      have hf : Fresh (e ++ L.join) := hf
      obtain ⟨fe, fr, disj⟩ := fresh_append hf
      obtain ⟨g, le⟩ := hg e (List.mem_cons_self _ _)
      have h : Inv no f σ dead (e ++ L.join) (e :: L) := h
      show count (e ++ L.join) f σ = _
      rw [count_only disj fe (fun τ _ t => g.one τ t) fun τ _ t a ma b mb ta tb => by
        by_cases ab : a = b
        · exact ab
        · rw [F.excl a b (g.two a ma b mb ab) τ ta tb] at t; cases t]
      unfold ways
      rw [sum_index, le]
      refine sumOver_congr fun c mc => ?_
      have hc : c < q := mem_cols.mp mc
      have me : e.getD c 0 ∈ e := getD_mem (le ▸ hc)
      have hh := (rels_ok hc h1 fun p m => (hP p m).1).trans (hd e (List.mem_cons_self _ _) _ me).symm
      dsimp only
      cases live : dead.testBit (e.getD c 0) with
      | true =>
        rw [if_pos (hh.mpr live)]
        refine count_zero fun τ a => h.dead_ok _ (List.mem_append.mpr (.inl me)) live τ (only_agree a) ?_
        rw [a _ (disj _ me)]; unfold only; rw [if_pos me]; exact decide_eq_true rfl
      | false =>
        rw [if_neg fun x => by rw [hh.mp x] at live; cases live]
        have p1 := pick_filter (fun p : List Nat × Nat => p.1) (touches no L) (fun p => p.1) ((e, c) :: P)
        have p2 := pick_filter (fun p : List Nat × Nat => p.1) (touches no L) (fun p => p.2) ((e, c) :: P)
        simp only [List.map] at p1 p2 h2 ⊢
        rw [p2]
        rw [p1] at h2
        have hP' : ∀ p ∈ (e, c) :: P, p.2 < q ∧ p.1.length = q := fun p m => by
          cases List.mem_cons.mp m with
          | inl x => subst x; exact ⟨hc, le⟩
          | inr m => exact hP p m
        refine steps_ok F h2 fr (fun d m => hg d (List.mem_cons_of_mem _ m)) (fun p m => hP' p (List.mem_filter.mp m).1)
          (h.step F me live disj) fun d md v mv => ?_
        rw [Nat.testBit_or, Bool.or_eq_true, hd d (List.mem_cons_of_mem _ md) v mv]
        have keep : ∀ p ∈ (e, c) :: P, Not2 no (p.1.getD p.2 0) v → touches no L p.1 = true := fun p m n =>
          List.any_eq_true.mpr ⟨_, getD_mem ((hP' p m).2 ▸ (hP' p m).1), List.any_eq_true.mpr ⟨d, md, List.any_eq_true.mpr ⟨v, mv, n⟩⟩⟩
        constructor
        · intro x
          cases x with
          | inl x =>
            obtain ⟨p, m, n⟩ := x
            exact ⟨p, List.mem_filter.mpr ⟨List.mem_cons_of_mem _ m, keep p (List.mem_cons_of_mem _ m) n⟩, n⟩
          | inr n => exact ⟨(e, c), List.mem_filter.mpr ⟨List.mem_cons_self _ _, keep _ (List.mem_cons_self _ _) n⟩, n⟩
        · intro ⟨p, m, n⟩
          cases List.mem_cons.mp (List.mem_filter.mp m).1 with
          | inl x => subst x; exact .inr n
          | inr m => exact .inl ⟨p, m, n⟩
    · cases hs

theorem sound (p : Color) : Sound p.run := by
  intro V R k h hf ho σ
  unfold run at h
  split at h
  · cases h
  · rename_i no L hr
    have r := read_ok hr hf ho
    dsimp only at h
    split at h
    · rename_i hq
      split at h
      · cases h
      · rename_i ss hs
        rw [count_perm r.perm, go_ok hq.1 h, steps_ok (P := []) r.facts hs r.fresh
          (fun d m => ⟨r.groups d m, eq_of_beq (List.all_eq_true.mp hq.2 d m)⟩) (fun _ m => nomatch m) (r.inv σ)
          fun d _ v _ => ⟨fun e => by (rw [Nat.zero_testBit] at e; cases e), fun ⟨_, m, _⟩ => nomatch m⟩]
        simp [Table.sum, dec]
    · cases h

section
private def pos (l : List Nat) : Con := l.map fun v => ⟨[v], false⟩
private def not2 (a b : Nat) : Con := [⟨[a], true⟩, ⟨[b], true⟩]
private def triangle := [pos [1, 2, 3], pos [4, 5, 6], pos [7, 8, 9], not2 1 2, not2 1 3, not2 2 3, not2 4 5, not2 4 6, not2 5 6,
  not2 7 8, not2 7 9, not2 8 9, not2 1 4, not2 2 5, not2 3 6, not2 4 7, not2 5 8, not2 6 9]
#guard run ⟨[0, 1, 2]⟩ [1, 2, 3, 4, 5, 6, 7, 8, 9] triangle == some 12
#guard run ⟨[1, 0, 2]⟩ [1, 2, 3, 4, 5, 6, 7, 8, 9] (triangle ++ [not2 1 7, not2 2 8, not2 3 9]) == some 6
#guard run ⟨[1, 0, 2]⟩ [1, 2, 3, 4, 5, 6, 7, 8, 9] (triangle ++ [not2 1 8]) == none
#guard run ⟨[0, 1]⟩ [1, 2, 3, 4, 5, 6, 7, 8, 9] triangle == none
end

end Color
end Certify
