-- SPDX-License-Identifier: MIT

/-
Rule `i` of count proofs: blocks of variables that share only a few clauses, the rows. An assignment matters to other
blocks only by the rows it satisfies. The tables of these sets are combined by inclusion and exclusion over the rows.
-/
import Certify.Sweep
import Certify.Marks

namespace Certify

/-- The variables of each block, in the order in which they are set. The others must be free. -/
structure Blocks where
  blocks : List (List Nat)

namespace Blocks
open Sweep (litVal bit Table Agree testBit_bit asLit asLit_val lits_set)

/-! ### Sums over assignments -/

def ws : List Nat → (Assign → Nat) → Assign → Nat
  | [], F, σ => F σ
  | v :: V, F, σ => ws V F (upd σ v true) + ws V F (upd σ v false)

theorem ws_count (f : Assign → Bool) : ∀ (V : List Nat) (σ : Assign),
    ws V (fun τ => if f τ then 1 else 0) σ = count V f σ
  | [], σ => by simp only [ws, count]; cases f σ <;> rfl
  | v :: V, σ => by simp only [ws, count, ws_count f V]

theorem ws_append (F : Assign → Nat) : ∀ (V W : List Nat) (σ : Assign), ws (V ++ W) F σ = ws V (ws W F) σ
  | [], _, _ => rfl
  | v :: V, W, σ => by
    show ws (V ++ W) F _ + ws (V ++ W) F _ = _
    rw [ws_append F V W, ws_append F V W]; rfl

theorem ws_const (c : Nat) : ∀ (V : List Nat) (σ : Assign), ws V (fun _ => c) σ = 2 ^ V.length * c
  | [], σ => by simp [ws]
  | v :: V, σ => by
    simp only [ws, ws_const c V, List.length_cons, Nat.pow_succ]
    rw [Nat.mul_right_comm]; omega

theorem ws_congr {F G : Assign → Nat} : ∀ {V : List Nat} {σ : Assign},
    (∀ τ, (∀ v, v ∉ V → τ v = σ v) → F τ = G τ) → ws V F σ = ws V G σ
  | [], σ, h => h σ fun _ _ => rfl
  | x :: V, σ, h => by
    have step : ∀ b, ws V F (upd σ x b) = ws V G (upd σ x b) := fun b => ws_congr fun τ ht => h τ fun v hv => by
      rw [ht v fun m => hv (List.mem_cons_of_mem _ m)]
      simp [upd, show v ≠ x from fun e => hv (e ▸ List.mem_cons_self _ _)]
    simp only [ws, step]

theorem ws_upd {F : Assign → Nat} {x : Nat} {b : Bool} : ∀ {V : List Nat} (σ : Assign), x ∉ V →
    ws V F (upd σ x b) = ws V (fun τ => F (upd τ x b)) σ
  | [], _, _ => rfl
  | v :: V, σ, h => by
    have hv : v ≠ x := fun e => h (e ▸ List.mem_cons_self _ _)
    have hV : x ∉ V := fun m => h (List.mem_cons_of_mem _ m)
    simp only [ws]
    rw [← ws_upd _ hV, ← ws_upd _ hV, upd_comm σ hv true b, upd_comm σ hv false b]

theorem ws_rename {F G : Assign → Nat} : ∀ {Z D : List (Nat × Nat)} {σ σ' : Assign},
    Fresh (Z.map (·.1)) → Fresh (Z.map (·.2)) →
    (∀ d ∈ D, d.1 ∉ Z.map (·.1) ∧ d.2 ∉ Z.map (·.2)) → (∀ d ∈ D, σ d.1 = σ' d.2) →
    (∀ τ τ', (∀ d, d ∈ D ∨ d ∈ Z → τ d.1 = τ' d.2) → F τ = G τ') →
    ws (Z.map (·.1)) F σ = ws (Z.map (·.2)) G σ'
  | [], D, σ, σ', _, _, _, hs, h => h σ σ' fun d hd => hs d (hd.resolve_right (List.not_mem_nil d))
  | (x, i) :: Z, D, σ, σ', f1, f2, hd, hs, h => by
    have step : ∀ b, ws (Z.map (·.1)) F (upd σ x b) = ws (Z.map (·.2)) G (upd σ' i b) := fun b =>
      ws_rename (D := (x, i) :: D) f1.2 f2.2
        (fun d m => by
          cases List.mem_cons.mp m with
          | inl e => subst e; exact ⟨f1.1, f2.1⟩
          | inr m => exact ⟨fun k => (hd d m).1 (List.mem_cons_of_mem _ k), fun k => (hd d m).2 (List.mem_cons_of_mem _ k)⟩)
        (fun d m => by
          cases List.mem_cons.mp m with
          | inl e => subst e; simp [upd]
          | inr m =>
            have a : d.1 ≠ x := fun e => (hd d m).1 (e ▸ List.mem_cons_self _ _)
            have b : d.2 ≠ i := fun e => (hd d m).2 (e ▸ List.mem_cons_self _ _)
            simp only [upd, if_neg a, if_neg b, hs d m])
        (fun τ τ' ht => h τ τ' fun d m => ht d (by
          rcases m with m | m
          · exact .inl (List.mem_cons_of_mem _ m)
          · cases List.mem_cons.mp m with
            | inl e => exact .inl (e ▸ List.mem_cons_self _ _)
            | inr m => exact .inr m))
    simp only [List.map_cons, ws, step]

/-! ### Tables by the satisfied rows -/

/-- Row by row: first without the row, then with it. -/
inductive Trie where
  | nil
  | leaf (num : Nat)
  | node (l r : Trie)

namespace Trie

/-- Sums `g` over the entries with exactly `d` rows. -/
def sum : Nat → Trie → (List Bool → Nat) → Nat
  | 0, leaf m, g => m * g []
  | d + 1, node l r, g => sum d l (fun s => g (false :: s)) + sum d r (fun s => g (true :: s))
  | _, _, _ => 0

def add : Nat → Trie → Trie → Trie
  | 0, leaf a, leaf b => leaf (a + b)
  | 0, leaf a, _ => leaf a
  | 0, _, b => b
  | d + 1, node l r, node l' r' => node (add d l l') (add d r r')
  | _ + 1, node l r, _ => node l r
  | _ + 1, _, b => b

theorem sum_add : ∀ (d : Nat) (a b : Trie) (g : List Bool → Nat), (add d a b).sum d g = a.sum d g + b.sum d g
  | 0, a, b, g => by cases a <;> cases b <;> simp [add, sum, Nat.add_mul]
  | d + 1, a, b, g => by
    cases a <;> cases b <;> simp only [add, sum, Nat.zero_add, Nat.add_zero, sum_add d]
    omega

theorem sum_congr {g h : List Bool → Nat} (e : ∀ s, g s = h s) (d : Nat) (t : Trie) : t.sum d g = t.sum d h := by
  rw [show g = h from funext e]

theorem sum_plus : ∀ (d : Nat) (t : Trie) (g h : List Bool → Nat), t.sum d (fun s => g s + h s) = t.sum d g + t.sum d h
  | 0, t, g, h => by cases t <;> simp [sum, Nat.mul_add]
  | d + 1, t, g, h => by
    cases t <;> simp only [sum, Nat.add_zero]
    rw [sum_plus d, sum_plus d]; omega

def bits : Nat → Nat → Nat → List Bool
  | _, 0, _ => []
  | p, d + 1, k => k.testBit p :: bits (p + 1) d k

def one : Nat → Nat → Nat → Nat → Trie
  | _, 0, _, m => leaf m
  | p, d + 1, k, m => if k.testBit p then node nil (one (p + 1) d k m) else node (one (p + 1) d k m) nil

def ins : Nat → Nat → Nat → Nat → Trie → Trie
  | p, d, k, m, nil => one p d k m
  | _, 0, _, m, leaf a => leaf (a + m)
  | p, d + 1, k, m, node l r =>
    if k.testBit p then node l (ins (p + 1) d k m r) else node (ins (p + 1) d k m l) r
  | p, d, k, m, _ => one p d k m

theorem sum_nil : ∀ (d : Nat) (g : List Bool → Nat), nil.sum d g = 0
  | 0, _ => rfl
  | _ + 1, _ => rfl

theorem sum_one : ∀ (d p k m : Nat) (g : List Bool → Nat), (one p d k m).sum d g = m * g (bits p d k)
  | 0, p, k, m, g => rfl
  | d + 1, p, k, m, g => by
    unfold one bits
    split <;> rename_i h <;> simp only [sum, sum_nil, sum_one d, h, Nat.zero_add, Nat.add_zero]

theorem sum_ins : ∀ (d p k m : Nat) (t : Trie) (g : List Bool → Nat),
    (ins p d k m t).sum d g = m * g (bits p d k) + t.sum d g
  | d, p, k, m, nil, g => by simp only [ins, sum_one, sum_nil, Nat.add_zero]
  | 0, p, k, m, leaf a, g => by simp only [ins, sum, bits, Nat.add_mul]; omega
  | d + 1, p, k, m, leaf a, g => by simp only [ins, sum_one, sum, Nat.add_zero]
  | 0, p, k, m, node l r, g => by simp only [ins, sum_one, sum, bits, Nat.add_zero]
  | d + 1, p, k, m, node l r, g => by
    unfold ins
    split <;> rename_i h <;> simp only [sum, sum_ins d, bits, h] <;> omega

def ofTable (d : Nat) : Table → Trie → Trie
  | .nil, acc => acc
  | .leaf k m t, acc => ofTable d t (ins 0 d k m acc)
  | .node l r, acc => ofTable d r (ofTable d l acc)

theorem ofTable_ok (d : Nat) (g : List Bool → Nat) : ∀ (t : Table) (acc : Trie),
    (ofTable d t acc).sum d g = t.sum (fun k => g (bits 0 d k)) + acc.sum d g
  | .nil, acc => by simp [ofTable, Table.sum]
  | .leaf k m t, acc => by simp only [ofTable, Table.sum]; rw [ofTable_ok d g t, sum_ins]; omega
  | .node l r, acc => by simp only [ofTable, Table.sum]; rw [ofTable_ok d g r, ofTable_ok d g l]; omega

def low : Trie → Trie
  | node l _ => l
  | _ => nil

def full (d : Nat) : Trie → Trie
  | node l r => add d l r
  | _ => nil

def isNil : Trie → Bool
  | nil => true
  | _ => false

def noHigh : Trie → Bool
  | node _ r => r.isNil
  | _ => true

def num : Trie → Nat
  | leaf m => m
  | _ => 0

end Trie

/-- Each table as often as its number says. -/
def expand : List (Trie × Nat) → List Trie
  | [] => []
  | (t, k) :: ps => List.replicate k t ++ expand ps

/-- How many choices of one entry from each table satisfy all rows together. For the first row: those of any
entries, minus those of entries without it. -/
def solve : Nat → List (Trie × Nat) → Nat
  | 0, ps => ps.foldl (fun a p => a * p.1.num ^ p.2) 1
  | d + 1, ps =>
    if ps.any (fun p => p.1.isNil && p.2 != 0) || ps.all (·.1.noHigh) then 0
    else solve d (ps.map fun p => (p.1.full d, p.2)) - solve d (ps.map fun p => (p.1.low, p.2))

def join (s t : List Bool) : List Bool := List.zipWith or s t

/-- What `solve` has to compute; the rows of `s` are already satisfied. -/
def choices (d : Nat) : List Trie → List Bool → Nat
  | [], s => if s.all id then 1 else 0
  | t :: ts, s => t.sum d fun u => choices d ts (join s u)

theorem choices_yes (d : Nat) : ∀ (ts : List Trie) (s : List Bool),
    choices (d + 1) ts (true :: s) = choices d (ts.map (Trie.full d)) s
  | [], s => by simp [choices]
  | t :: ts, s => by
    simp only [choices, List.map_cons]
    cases t with
    | nil => simp [Trie.sum, Trie.full, Trie.sum_nil]
    | leaf m => simp [Trie.sum, Trie.full, Trie.sum_nil]
    | node l r =>
      simp only [Trie.sum, Trie.full, Trie.sum_add, join, List.zipWith_cons_cons, Bool.true_or]
      congr 1 <;> exact Trie.sum_congr (fun u => choices_yes d ts _) d _

theorem choices_no (d : Nat) : ∀ (ts : List Trie) (s : List Bool),
    choices (d + 1) ts (false :: s) + choices d (ts.map Trie.low) s = choices d (ts.map (Trie.full d)) s
  | [], s => by simp [choices]
  | t :: ts, s => by
    simp only [choices, List.map_cons]
    cases t with
    | nil => simp [Trie.sum, Trie.full, Trie.low, Trie.sum_nil]
    | leaf m => simp [Trie.sum, Trie.full, Trie.low, Trie.sum_nil]
    | node l r =>
      simp only [Trie.sum, Trie.full, Trie.low, Trie.sum_add, join, List.zipWith_cons_cons, Bool.false_or]
      rw [Trie.sum_congr (fun u => choices_yes d ts _) d r, Nat.add_right_comm, ← Trie.sum_plus]
      congr 1
      exact Trie.sum_congr (fun u => choices_no d ts _) d l

theorem choices_nil (d : Nat) : ∀ (ts : List Trie) (s : List Bool), ts.any (·.isNil) = true → choices d ts s = 0
  | t :: ts, s, h => by
    simp only [choices]
    cases e : t.isNil
    · rw [List.any_cons, e, Bool.false_or] at h
      rw [Trie.sum_congr (h := fun _ => 0) (fun u => choices_nil d ts _ h) d t]
      have := Trie.sum_plus d t (fun _ => 0) (fun _ => 0)
      simp only [Nat.add_zero] at this
      omega
    · cases t with
      | nil => exact Trie.sum_nil _ _
      | leaf m => cases e
      | node l r => cases e

theorem full_low {d : Nat} {t : Trie} (h : t.noHigh = true) (g : List Bool → Nat) :
    (t.full d).sum d g = t.low.sum d g := by
  cases t with
  | nil => rfl
  | leaf m => rfl
  | node l r =>
    cases r with
    | nil => simp only [Trie.full, Trie.low, Trie.sum_add, Trie.sum_nil, Nat.add_zero]
    | leaf m => cases h
    | node a b => cases h

theorem choices_low (d : Nat) : ∀ (ts : List Trie) (s : List Bool), ts.all (·.noHigh) = true →
    choices d (ts.map (Trie.full d)) s = choices d (ts.map Trie.low) s
  | [], _, _ => rfl
  | t :: ts, s, h => by
    rw [List.all_cons, Bool.and_eq_true] at h
    simp only [List.map_cons, choices]
    rw [full_low h.1]
    exact Trie.sum_congr (fun u => choices_low d ts _ h.2) d _

theorem foldl_num : ∀ (ts : List Trie) (a : Nat), ts.foldl (fun a t => a * t.num) a = a * choices 0 ts []
  | [], a => by simp [choices]
  | t :: ts, a => by
    rw [List.foldl_cons, foldl_num ts, Nat.mul_assoc]
    congr 1
    cases t <;> simp [choices, Trie.sum, Trie.num, join]

theorem expand_map (f : Trie → Trie) : ∀ ps : List (Trie × Nat), expand (ps.map fun p => (f p.1, p.2)) = (expand ps).map f
  | [] => rfl
  | (t, k) :: ps => by simp only [List.map_cons, expand, expand_map f ps, List.map_append, List.map_replicate]

theorem expand_mem {t : Trie} : ∀ {ps : List (Trie × Nat)}, t ∈ expand ps → ∃ p ∈ ps, p.1 = t
  | (u, k) :: ps, h => by
    cases List.mem_append.mp h with
    | inl h => exact ⟨_, List.mem_cons_self _ _, (List.eq_of_mem_replicate h).symm⟩
    | inr h => obtain ⟨p, hp, e⟩ := expand_mem h; exact ⟨p, List.mem_cons_of_mem _ hp, e⟩

theorem mem_expand {t : Trie} {k : Nat} (hk : k ≠ 0) : ∀ {ps : List (Trie × Nat)}, (t, k) ∈ ps → t ∈ expand ps
  | (u, j) :: ps, h => by
    unfold expand
    cases List.mem_cons.mp h with
    | inl e => cases e; exact List.mem_append.mpr (.inl (List.mem_replicate.mpr ⟨hk, rfl⟩))
    | inr h => exact List.mem_append.mpr (.inr (mem_expand hk h))

theorem foldl_replicate (t : Trie) : ∀ (k a : Nat), (List.replicate k t).foldl (fun a t => a * t.num) a = a * t.num ^ k
  | 0, a => by simp
  | k + 1, a => by rw [List.replicate_succ, List.foldl_cons, foldl_replicate t k, Nat.pow_succ, Nat.mul_assoc, Nat.mul_comm t.num]

theorem foldl_expand : ∀ (ps : List (Trie × Nat)) (a : Nat),
    ps.foldl (fun a p => a * p.1.num ^ p.2) a = (expand ps).foldl (fun a t => a * t.num) a
  | [], _ => rfl
  | (t, k) :: ps, a => by
    unfold expand
    rw [List.foldl_cons, foldl_expand ps, List.foldl_append, foldl_replicate]

theorem solve_ok : ∀ (d : Nat) (ps : List (Trie × Nat)), solve d ps = choices d (expand ps) (List.replicate d false)
  | 0, ps => by unfold solve; rw [foldl_expand, foldl_num, Nat.one_mul]; rfl
  | d + 1, ps => by
    have h := choices_no d (expand ps) (List.replicate d false)
    unfold solve
    rw [List.replicate_succ]
    split
    · rename_i e
      cases e' : ps.any (fun p => p.1.isNil && p.2 != 0)
      · rw [e', Bool.false_or] at e
        rw [choices_low d (expand ps) _ (List.all_eq_true.mpr fun t ht => by
          obtain ⟨p, hp, q⟩ := expand_mem ht
          exact q ▸ List.all_eq_true.mp e p hp)] at h
        omega
      · obtain ⟨p, hp, q⟩ := List.any_eq_true.mp e'
        rw [Bool.and_eq_true] at q
        exact (choices_nil _ _ _ (List.any_eq_true.mpr ⟨p.1, mem_expand (by simpa using q.2) hp, q.1⟩)).symm
    · rw [solve_ok d, solve_ok d, expand_map, expand_map]; omega

/-! ### The states of one block -/

/-- A clause as variables with the value that satisfies it. -/
abbrev Cl := List (Nat × Bool)

def ev (σ : Assign) (c : Cl) : Bool := c.any (litVal σ)
def drop (x : Nat) (c : Cl) : Cl := c.filter (·.1 != x)
def hit (x : Nat) (b : Bool) (c : Cl) : Bool := c.any fun l => l.1 == x && l.2 == b

theorem ev_upd (x : Nat) (b : Bool) (σ : Assign) (c : Cl) : ev (upd σ x b) c = (hit x b c || ev σ (drop x c)) :=
  lits_set x b σ c

/-- The clauses that had the same literals left when they were opened: the bit at `pos` says that all of them are
satisfied, else one of `lits` has to be true. -/
structure Open where
  pos : Nat
  lits : Cl

def Open.val (k : Nat) (τ : Assign) (o : Open) : Bool := k.testBit o.pos || ev τ o.lits
def sem (O : List Open) (k : Nat) (τ : Assign) : Bool := O.all (·.val k τ)

def del (k m : Nat) : Nat := k ^^^ (k &&& m)

theorem testBit_del (k m q : Nat) : (del k m).testBit q = (k.testBit q && !m.testBit q) := by
  unfold del; rw [Nat.testBit_xor, Nat.testBit_and]; cases k.testBit q <;> cases m.testBit q <;> rfl

def mask (p : Open → Bool) : List Open → Nat
  | [] => 0
  | o :: O => (if p o then bit o.pos else 0) ||| mask p O

theorem mask_bit (p : Open → Bool) (q : Nat) : ∀ O : List Open, (mask p O).testBit q = true ↔ ∃ o ∈ O, p o = true ∧ o.pos = q
  | [] => by simp [mask]
  | o :: O => by
    unfold mask
    rw [Nat.testBit_or, Bool.or_eq_true, mask_bit p q O]
    constructor
    · rintro (h | ⟨e, he, h⟩)
      · split at h
        · rename_i hp
          rw [testBit_bit] at h
          exact ⟨o, List.mem_cons_self _ _, hp, by simpa using h⟩
        · simp at h
      · exact ⟨e, List.mem_cons_of_mem _ he, h⟩
    · rintro ⟨e, he, hp, h⟩
      cases List.mem_cons.mp he with
      | inl e' => subst e'; left; rw [if_pos hp, testBit_bit]; simpa using h
      | inr he => exact .inr ⟨e, he, hp, h⟩

def rowMask (x : Nat) (b : Bool) : Nat → List Cl → Nat
  | _, [] => 0
  | p, f :: F => (if hit x b f then bit p else 0) ||| rowMask x b (p + 1) F

/-- What setting a variable does: first set bits, then clear some. -/
structure Acc where
  opens : List Open
  st : Nat
  sf : Nat
  ct : Nat
  cf : Nat

namespace Acc
def set (a : Acc) (b : Bool) : Nat := if b then a.st else a.sf
def clr (a : Acc) (b : Bool) : Nat := if b then a.ct else a.cf
def next (a : Acc) (b : Bool) (k : Nat) : Nat := del (k ||| a.set b) (a.clr b)

def start (x : Nat) (O : List Open) (F : List Cl) : Acc :=
  ⟨O.map fun o => ⟨o.pos, drop x o.lits⟩,
   rowMask x true 0 F ||| mask (hit x true ·.lits) O, rowMask x false 0 F ||| mask (hit x false ·.lits) O, 0, 0⟩

def seek (u : Nat) : Nat → Nat → Nat
  | 0, p => p
  | n + 1, p => if u.testBit p then seek u n (p + 1) else p

def off (h : Bool) (p m : Nat) : Nat := if h then m else m ||| bit p

/-- Opens a clause that has `x`. The bits below `n` are those of the rows. -/
def open_ (n x : Nat) (a : Acc) (c : Cl) : Option Acc :=
  let r := drop x c
  match a.opens.find? (·.lits == r) with
  | some o => some { a with ct := off (hit x true c) o.pos a.ct, cf := off (hit x false c) o.pos a.cf }
  | none =>
    let u := mask (fun _ => true) a.opens ||| (a.ct ||| a.cf)
    let p := seek u (a.opens.length + 1) n
    if n ≤ p && !u.testBit p then
      some ⟨⟨p, r⟩ :: a.opens, a.st ||| bit p, a.sf ||| bit p, off (hit x true c) p a.ct, off (hit x false c) p a.cf⟩
    else none

def openAll (n x : Nat) : List Cl → Acc → Option Acc
  | [], a => some a
  | c :: C, a =>
    match a.open_ n x c with
    | some a => openAll n x C a
    | none => none
end Acc

def step (a : Acc) (close : Nat) : Table → Table → Table
  | .nil, acc => acc
  | .leaf k m t, acc => step a close t (put false k m (put true k m acc))
  | .node l r, acc => step a close r (step a close l acc)
where put (b : Bool) (k m : Nat) (t : Table) : Table :=
  let k := a.next b k
  if k &&& close = close then
    let k := del k close
    t.ins k m Table.depth (Table.hash k)
  else t

/-- `P` are the clauses not yet opened, `F` what is left of the rows. -/
def go (n : Nat) : List Nat → List Cl → List Open → List Cl → Table → Option Table
  | [], P, O, F, t => if P.isEmpty && O.isEmpty && F.all (·.isEmpty) then some t else none
  | x :: o, P, O, F, t =>
    match Acc.openAll n x (P.filter (·.any (·.1 == x))) (Acc.start x O F) with
    | some a =>
      go n o (P.filter (!·.any (·.1 == x))) (a.opens.filter (!·.lits.isEmpty)) (F.map (drop x))
        (step a (mask (·.lits.isEmpty) a.opens) t .nil)
    | none => none

/-- Which rows are satisfied. -/
def rowVals (k : Nat) (τ : Assign) : Nat → List Cl → List Bool
  | _, [] => []
  | p, f :: F => (k.testBit p || ev τ f) :: rowVals k τ (p + 1) F

theorem rowMask_bit (x : Nat) (b : Bool) : ∀ (F : List Cl) (p q : Nat), (rowMask x b p F).testBit q = true →
    p ≤ q ∧ q < p + F.length
  | [], p, q, h => by rw [rowMask, Nat.zero_testBit] at h; cases h
  | f :: F, p, q, h => by
    unfold rowMask at h
    rw [Nat.testBit_or, Bool.or_eq_true] at h
    rw [List.length_cons]
    cases h with
    | inl h =>
      cases e : hit x b f
      · rw [e, if_neg Bool.false_ne_true, Nat.zero_testBit] at h; cases h
      · rw [e, if_pos rfl, testBit_bit] at h
        have : p = q := of_decide_eq_true h
        exact ⟨by omega, by omega⟩
    | inr h =>
      have := rowMask_bit x b F (p + 1) q h
      exact ⟨by omega, by omega⟩

theorem rows_step (x : Nat) (b : Bool) (τ : Assign) (k k' : Nat) : ∀ (F : List Cl) (p : Nat),
    (∀ q, p ≤ q → q < p + F.length → k'.testBit q = (k.testBit q || (rowMask x b p F).testBit q)) →
    rowVals k' τ p (F.map (drop x)) = rowVals k (upd τ x b) p F
  | [], _, _ => rfl
  | f :: F, p, h => by
    simp only [List.map_cons, rowVals]
    congr 1
    · rw [h p (Nat.le_refl _) (by rw [List.length_cons]; omega), ev_upd]
      unfold rowMask
      have : (rowMask x b (p + 1) F).testBit p = false := by
        cases e : (rowMask x b (p + 1) F).testBit p
        · rfl
        · have := rowMask_bit x b F _ _ e; omega
      rw [Nat.testBit_or, this, Bool.or_false]
      cases hit x b f <;> simp [testBit_bit]
    · refine rows_step x b τ k k' F (p + 1) fun q h1 h2 => ?_
      rw [h q (by omega) (by rw [List.length_cons]; omega)]
      have : ¬ p = q := by omega
      show _ = (_ || (rowMask x b (p + 1) F).testBit q)
      congr 1
      show (_ ||| rowMask x b (p + 1) F).testBit q = _
      rw [Nat.testBit_or]
      cases hit x b f <;> simp [testBit_bit, this]

theorem rowVals_done (k : Nat) (τ : Assign) : ∀ (F : List Cl) (p : Nat), F.all (·.isEmpty) = true →
    rowVals k τ p F = Trie.bits p F.length k
  | [], _, _ => rfl
  | f :: F, p, h => by
    rw [List.all_cons, Bool.and_eq_true] at h
    cases f with
    | cons a l => cases h.1
    | nil => simp only [rowVals, List.length_cons, Trie.bits, rowVals_done k τ F _ h.2]; simp [ev]

abbrev Places (O : List Open) : Prop := Fresh (O.map (·.pos))

theorem sem_iff {O : List Open} {k : Nat} {τ : Assign} : sem O k τ = true ↔ ∀ o ∈ O, o.val k τ = true := by
  simp [sem, List.all_eq_true]

theorem places_same : ∀ {O : List Open}, Places O → ∀ {o e : Open}, o ∈ O → e ∈ O → o.pos = e.pos → o = e
  | a :: O, h, o, e, ho, he, hp => by
    cases List.mem_cons.mp ho with
    | inl h1 =>
      cases List.mem_cons.mp he with
      | inl h2 => rw [h1, h2]
      | inr h2 => subst h1; exact absurd (List.mem_map.mpr ⟨e, h2, hp.symm⟩) h.1
    | inr h1 =>
      cases List.mem_cons.mp he with
      | inl h2 => subst h2; exact absurd (List.mem_map.mpr ⟨o, h1, hp⟩) h.1
      | inr h2 => exact places_same h.2 h1 h2 hp

theorem Places.filter (p : Open → Bool) : ∀ {O : List Open}, Places O → Places (O.filter p)
  | [], _ => trivial
  | a :: O, h => by
    simp only [List.filter]
    cases p a
    · exact Places.filter p h.2
    · refine ⟨fun m => h.1 ?_, Places.filter p h.2⟩
      obtain ⟨e, he, hp⟩ := List.mem_map.mp m
      exact List.mem_map.mpr ⟨e, (List.mem_filter.mp he).1, hp⟩

/-- `a` does what setting `x` does to the open clauses `O`, the rows `F` and the clauses `D`. -/
structure Right (n x : Nat) (O : List Open) (F : List Cl) (D : List Cl) (a : Acc) : Prop where
  places : Places a.opens
  high : ∀ o ∈ a.opens, n ≤ o.pos
  sem : ∀ b k τ, sem a.opens (a.next b k) τ = (sem O k (upd τ x b) && D.all (ev (upd τ x b)))
  rows : ∀ b q, q < n → (a.set b).testBit q = (rowMask x b 0 F).testBit q ∧ (a.clr b).testBit q = false

theorem Acc.next_bit (a : Acc) (b : Bool) (k q : Nat) :
    (a.next b k).testBit q = ((k.testBit q || (a.set b).testBit q) && !(a.clr b).testBit q) := by
  unfold Acc.next; rw [testBit_del, Nat.testBit_or]

theorem start_right {n x : Nat} {O : List Open} {F : List Cl} (hp : Places O) (hh : ∀ o ∈ O, n ≤ o.pos)
    (hn : F.length = n) : Right n x O F [] (Acc.start x O F) := by
  have hset : ∀ b, (Acc.start x O F).set b = rowMask x b 0 F ||| mask (hit x b ·.lits) O := fun b => by cases b <;> rfl
  have hclr : ∀ b, (Acc.start x O F).clr b = 0 := fun b => by cases b <;> rfl
  refine ⟨?_, ?_, ?_, ?_⟩
  · show Fresh ((O.map _).map _)
    rw [List.map_map]; exact hp
  · intro o ho
    obtain ⟨e, he, rfl⟩ := List.mem_map.mp ho
    exact hh e he
  · intro b k τ
    rw [List.all_nil, Bool.and_true]
    show (O.map _).all _ = O.all _
    rw [List.all_map]
    apply Bool.eq_iff_iff.mpr
    have : ∀ o ∈ O, Open.val ((Acc.start x O F).next b k) τ ⟨o.pos, drop x o.lits⟩ = o.val k (upd τ x b) := fun o ho => by
      unfold Open.val
      rw [Acc.next_bit, hset, hclr, ev_upd, Nat.testBit_or, Nat.zero_testBit, Bool.not_false, Bool.and_true]
      have h1 : (rowMask x b 0 F).testBit o.pos = false := by
        cases e : (rowMask x b 0 F).testBit o.pos
        · rfl
        · have := rowMask_bit x b F _ _ e; have := hh o ho; omega
      have h2 : (mask (hit x b ·.lits) O).testBit o.pos = hit x b o.lits := by
        apply Bool.eq_iff_iff.mpr
        rw [mask_bit]
        exact ⟨fun ⟨e, he, h, hq⟩ => places_same hp he ho hq ▸ h, fun h => ⟨o, ho, h, rfl⟩⟩
      rw [h1, h2, Bool.false_or, Bool.or_assoc]
    simp only [List.all_eq_true]
    exact ⟨fun h o ho => by rw [← this o ho]; exact h o ho, fun h o ho => (this o ho).trans (h o ho)⟩
  · intro b q hq
    rw [hset, hclr, Nat.testBit_or]
    refine ⟨?_, Nat.zero_testBit q⟩
    have : (mask (hit x b ·.lits) O).testBit q = false := by
      cases e : (mask (hit x b ·.lits) O).testBit q
      · rfl
      · obtain ⟨o, ho, _, hp⟩ := (mask_bit _ _ _).mp e
        have := hh o ho; omega
    rw [this, Bool.or_false]

theorem off_bit (h : Bool) (p m q : Nat) : (Acc.off h p m).testBit q = (m.testBit q || (!h && decide (p = q))) := by
  unfold Acc.off
  cases h
  · simp [Nat.testBit_or, testBit_bit]
  · simp

theorem open_right {n x : Nat} {O : List Open} {F D : List Cl} {a a' : Acc} {c : Cl} (hr : Right n x O F D a)
    (h : a.open_ n x c = some a') : Right n x O F (c :: D) a' := by
  unfold Acc.open_ at h
  simp only at h
  split at h
  · rename_i o ho
    cases h
    have hm := List.mem_of_find?_eq_some ho
    have hl : o.lits = drop x c := by simpa using List.find?_some ho
    have hclr : ∀ b, Acc.clr { a with ct := Acc.off (hit x true c) o.pos a.ct, cf := Acc.off (hit x false c) o.pos a.cf } b =
        Acc.off (hit x b c) o.pos (a.clr b) := fun b => by cases b <;> rfl
    refine ⟨hr.places, hr.high, fun b k τ => ?_, fun b q hq => ⟨(hr.rows b q hq).1, ?_⟩⟩
    · rw [List.all_cons, Bool.and_left_comm, ← hr.sem b k τ, ev_upd]
      have hbit : ∀ q, (Acc.next { a with ct := Acc.off (hit x true c) o.pos a.ct, cf := Acc.off (hit x false c) o.pos a.cf } b k).testBit q =
          ((a.next b k).testBit q && (hit x b c || !decide (o.pos = q))) := fun q => by
        rw [Acc.next_bit, Acc.next_bit, hclr, off_bit]
        show ((_ || (a.set b).testBit q) && _) = _
        cases k.testBit q <;> cases (a.set b).testBit q <;> cases (a.clr b).testBit q <;> cases hit x b c <;>
          cases decide (o.pos = q) <;> rfl
      apply Bool.eq_iff_iff.mpr
      rw [Bool.and_eq_true]
      simp only [sem_iff]
      constructor
      · intro g
        have go := g o hm
        unfold Open.val at go
        rw [hbit, hl] at go
        refine ⟨?_, fun e he => ?_⟩
        · cases hb : hit x b c <;> simp_all
        · have ge := g e he
          unfold Open.val at ge ⊢
          rw [hbit] at ge
          cases hb : (a.next b k).testBit e.pos <;> simp_all
      · rintro ⟨g1, g2⟩ e he
        have ge := g2 e he
        unfold Open.val at ge ⊢
        rw [hbit]
        by_cases hq : o.pos = e.pos
        · have := places_same hr.places hm he hq
          subst this
          rw [hl] at ge ⊢
          cases hb : hit x b c <;> simp_all
        · simp only [hq, decide_False, Bool.not_false, Bool.or_true, Bool.and_true]; exact ge
    · rw [hclr, off_bit, (hr.rows b q hq).2]
      have := hr.high o hm
      have : ¬ o.pos = q := by omega
      simp [this]
  · split at h
    · rename_i hc
      cases h
      revert hc
      generalize Acc.seek _ _ _ = p
      intro hc
      rw [Bool.and_eq_true] at hc
      have hn : n ≤ p := by simpa using hc.1
      have hu : (mask (fun _ => true) a.opens ||| (a.ct ||| a.cf)).testBit p = false := by simpa using hc.2
      rw [Nat.testBit_or, Nat.testBit_or, Bool.or_eq_false_iff, Bool.or_eq_false_iff] at hu
      have new : ∀ o ∈ a.opens, ¬ p = o.pos := fun o ho e => by
        have := (mask_bit (fun _ => true) p a.opens).mpr ⟨o, ho, rfl, e.symm⟩
        rw [hu.1] at this; cases this
      have cp : ∀ b, (a.clr b).testBit p = false := fun b => by cases b; exact hu.2.2; exact hu.2.1
      have hset : ∀ b, Acc.set ⟨⟨p, drop x c⟩ :: a.opens, a.st ||| bit p, a.sf ||| bit p, Acc.off (hit x true c) p a.ct,
          Acc.off (hit x false c) p a.cf⟩ b = a.set b ||| bit p := fun b => by cases b <;> rfl
      have hclr : ∀ b, Acc.clr ⟨⟨p, drop x c⟩ :: a.opens, a.st ||| bit p, a.sf ||| bit p, Acc.off (hit x true c) p a.ct,
          Acc.off (hit x false c) p a.cf⟩ b = Acc.off (hit x b c) p (a.clr b) := fun b => by cases b <;> rfl
      refine ⟨⟨fun m => ?_, hr.places⟩, fun o ho => ?_, fun b k τ => ?_, fun b q hq => ?_⟩
      · obtain ⟨o, ho, e⟩ := List.mem_map.mp m
        exact new o ho e.symm
      · cases List.mem_cons.mp ho with
        | inl e => subst e; exact hn
        | inr ho => exact hr.high o ho
      · rw [List.all_cons, Bool.and_left_comm, ← hr.sem b k τ, ev_upd]
        show (Open.val _ τ ⟨p, drop x c⟩ && sem a.opens _ τ) = _
        congr 1
        · unfold Open.val
          rw [Acc.next_bit, hset, hclr, off_bit, Nat.testBit_or, testBit_bit, cp]
          cases hit x b c <;> simp
        · apply Bool.eq_iff_iff.mpr
          simp only [sem_iff]
          have : ∀ o ∈ a.opens, Open.val (Acc.next ⟨⟨p, drop x c⟩ :: a.opens, a.st ||| bit p, a.sf ||| bit p,
              Acc.off (hit x true c) p a.ct, Acc.off (hit x false c) p a.cf⟩ b k) τ o = o.val (a.next b k) τ := fun o ho => by
            unfold Open.val
            rw [Acc.next_bit, Acc.next_bit, hset, hclr, off_bit, Nat.testBit_or, testBit_bit]
            simp [new o ho]
          exact ⟨fun h o ho => this o ho ▸ h o ho, fun h o ho => (this o ho).trans (h o ho)⟩
      · have : ¬ p = q := by omega
        rw [hset, hclr, off_bit, Nat.testBit_or, testBit_bit, (hr.rows b q hq).1, (hr.rows b q hq).2]
        simp [this]
    · cases h

theorem openAll_right {n x : Nat} {O : List Open} {F : List Cl} : ∀ {C D : List Cl} {a a' : Acc}, Right n x O F D a →
    Acc.openAll n x C a = some a' → ∃ D', Right n x O F D' a' ∧ ∀ σ, D'.all (ev σ) = (C.all (ev σ) && D.all (ev σ))
  | [], D, a, a', hr, h => by cases h; exact ⟨D, hr, fun σ => by simp⟩
  | c :: C, D, a, a', hr, h => by
    unfold Acc.openAll at h
    split at h
    · rename_i a1 h1
      obtain ⟨D', hr', e⟩ := openAll_right (open_right hr h1) h
      exact ⟨D', hr', fun σ => by rw [e σ, List.all_cons, List.all_cons, Bool.and_left_comm, Bool.and_assoc]⟩
    · cases h

/-! ### Clauses without open variables -/

theorem close_yes {O : List Open} (hp : Places O) {k : Nat}
    (h : k &&& mask (·.lits.isEmpty) O = mask (·.lits.isEmpty) O) (τ : Assign) :
    sem (O.filter (!·.lits.isEmpty)) (del k (mask (·.lits.isEmpty) O)) τ = sem O k τ := by
  have same : ∀ o ∈ O, o.lits.isEmpty = false → o.val (del k (mask (·.lits.isEmpty) O)) τ = o.val k τ := fun o ho e => by
    unfold Open.val
    rw [testBit_del]
    cases e' : (mask (·.lits.isEmpty) O).testBit o.pos
    · simp
    · obtain ⟨d, hd, hd', hq⟩ := (mask_bit _ _ _).mp e'
      rw [places_same hp hd ho hq, e] at hd'; cases hd'
  apply Bool.eq_iff_iff.mpr
  simp only [sem_iff, List.mem_filter, Bool.not_eq_true']
  constructor
  · intro g o ho
    cases e : o.lits.isEmpty
    · rw [← same o ho e]; exact g o ⟨ho, e⟩
    · have := (mask_bit (·.lits.isEmpty) o.pos O).mpr ⟨o, ho, e, rfl⟩
      rw [← h, Nat.testBit_and, Bool.and_eq_true] at this
      unfold Open.val; rw [this.1]; rfl
  · intro g o ho
    rw [same o ho.1 ho.2]; exact g o ho.1

theorem close_no {O : List Open} {k : Nat} (h : ¬ k &&& mask (·.lits.isEmpty) O = mask (·.lits.isEmpty) O)
    (τ : Assign) : sem O k τ = false := by
  cases e : sem O k τ
  · rfl
  · refine absurd (Nat.eq_of_testBit_eq fun q => ?_) h
    rw [Nat.testBit_and]
    cases m : (mask (·.lits.isEmpty) O).testBit q
    · simp
    · obtain ⟨o, ho, ho', rfl⟩ := (mask_bit _ _ _).mp m
      have := sem_iff.mp e o ho
      unfold Open.val at this
      cases hl : o.lits with
      | cons a l => rw [hl] at ho'; cases ho'
      | nil => rw [hl] at this; simp [ev] at this; rw [this]; rfl

theorem close_low {O : List Open} {n q : Nat} (hh : ∀ o ∈ O, n ≤ o.pos) (hq : q < n) (p : Open → Bool) :
    (mask p O).testBit q = false := by
  cases e : (mask p O).testBit q
  · rfl
  · obtain ⟨o, ho, _, rfl⟩ := (mask_bit _ _ _).mp e
    have := hh o ho; omega

/-! ### The sweep over one block -/

theorem sum_step (a : Acc) (close : Nat) (g : Bool → Nat → Nat) (g' : Nat → Nat)
    (put : ∀ b k m acc, (step.put a close b k m acc).sum g' = m * g b k + acc.sum g') :
    ∀ t acc, (step a close t acc).sum g' = t.sum (fun k => g true k + g false k) + acc.sum g'
  | .nil, acc => by simp [step, Table.sum]
  | .leaf k m t, acc => by
    simp only [step, Table.sum]
    rw [sum_step a close g g' put t, put, put, Nat.mul_add]; omega
  | .node l r, acc => by
    simp only [step, Table.sum]
    rw [sum_step a close g g' put r, sum_step a close g g' put l]; omega

theorem ws_zero (V : List Nat) (σ : Assign) : ws V (fun _ => 0) σ = 0 := by rw [ws_const]; rfl

theorem ev_other {x : Nat} {b : Bool} {τ : Assign} {c : Cl} (h : (c.any (·.1 == x)) = false) :
    ev (upd τ x b) c = ev τ c := by
  unfold ev
  induction c with
  | nil => rfl
  | cons l c ih =>
    rw [List.any_cons, Bool.or_eq_false_iff] at h
    rw [List.any_cons, List.any_cons, ih h.2]
    have : l.1 ≠ x := by simpa using h.1
    simp [litVal, upd, this]

theorem all_split (p : Cl → Bool) (f : Cl → Bool) (P : List Cl) :
    P.all f = ((P.filter p).all f && (P.filter (!p ·)).all f) := by
  apply Bool.eq_iff_iff.mpr
  simp only [Bool.and_eq_true, List.all_eq_true, List.mem_filter]
  constructor
  · exact fun h => ⟨fun c hc => h c hc.1, fun c hc => h c hc.1⟩
  · rintro ⟨h1, h2⟩ c hc
    cases e : p c
    · exact h2 c ⟨hc, by simp [e]⟩
    · exact h1 c ⟨hc, e⟩

theorem go_ok {n : Nat} (Q : List Bool → Nat) : ∀ {o : List Nat} {P : List Cl} {O : List Open} {F : List Cl} {t t' : Table},
    go n o P O F t = some t' → Fresh o → Places O → (∀ d ∈ O, n ≤ d.pos) → F.length = n → ∀ σ,
    t'.sum (fun k => Q (Trie.bits 0 n k)) =
      t.sum fun k => ws o (fun τ => if P.all (ev τ) && sem O k τ then Q (rowVals k τ 0 F) else 0) σ
  | [], P, O, F, t, t', h, _, _, _, hn, σ => by
    unfold go at h
    split at h
    · rename_i e
      cases h
      rw [Bool.and_eq_true, Bool.and_eq_true] at e
      cases P with
      | cons a l => cases e.1.1
      | nil =>
        cases O with
        | cons a l => cases e.1.2
        | nil =>
          refine Sweep.Table.sum_congr (fun k => ?_) t
          show _ = Q (rowVals k σ 0 F)
          rw [rowVals_done k σ F 0 e.2, hn]
    · cases h
  | x :: o, P, O, F, t, t', h, hf, hp, hh, hn, σ => by
    unfold go at h
    split at h
    · rename_i a ha
      obtain ⟨D, hr, hD⟩ := openAll_right (start_right hp hh hn) ha
      have ih := go_ok Q h hf.2 (hr.places.filter _) (fun d hd => hr.high d (List.mem_filter.mp hd).1)
        ((List.length_map _ _).trans hn) σ
      rw [ih, sum_step a _ (fun b k => ws o (fun τ => if P.all (ev τ) && sem O k τ then Q (rowVals k τ 0 F) else 0) (upd σ x b))]
      · simp only [Table.sum, Nat.add_zero]; rfl
      · intro b k m acc
        have rest : ∀ τ, (P.all (ev (upd τ x b)) && sem O k (upd τ x b)) =
            ((P.filter (!·.any (·.1 == x))).all (ev τ) && sem a.opens (a.next b k) τ) := fun τ => by
          rw [hr.sem, hD, List.all_nil, Bool.and_true, all_split (·.any (·.1 == x)) _ P]
          have : (P.filter (!·.any (·.1 == x))).all (ev (upd τ x b)) = (P.filter (!·.any (·.1 == x))).all (ev τ) := by
            apply Bool.eq_iff_iff.mpr
            simp only [List.all_eq_true]
            have e : ∀ c ∈ P.filter (!·.any (·.1 == x)), ev (upd τ x b) c = ev τ c := fun c hc =>
              ev_other (by simpa using (List.mem_filter.mp hc).2)
            exact ⟨fun h c hc => e c hc ▸ h c hc, fun h c hc => (e c hc).trans (h c hc)⟩
          rw [this]
          cases (P.filter (·.any (·.1 == x))).all (ev (upd τ x b)) <;>
            cases (P.filter (!·.any (·.1 == x))).all (ev τ) <;> cases sem O k (upd τ x b) <;> rfl
        rw [ws_upd σ hf.1]
        unfold step.put
        simp only
        split
        · rename_i hc
          rw [Table.sum_ins]
          congr 2
          refine congrArg (fun f => ws o f σ) (funext fun τ => ?_)
          rw [close_yes hr.places hc τ, rest τ]
          congr 2
          refine rows_step x b τ k _ F 0 fun q _ hq => ?_
          have hq : q < n := by omega
          rw [testBit_del, close_low hr.high hq, Bool.not_false, Bool.and_true, Acc.next_bit,
            (hr.rows b q hq).1, (hr.rows b q hq).2, Bool.not_false, Bool.and_true]
        · rename_i hc
          have : (fun τ => if (P.all (ev (upd τ x b)) && sem O k (upd τ x b)) = true then
              Q (rowVals k (upd τ x b) 0 F) else 0) = fun _ => 0 := funext fun τ => by
            rw [rest τ, close_no hc τ, Bool.and_false]; rfl
          rw [this, ws_zero, Nat.mul_zero, Nat.zero_add]
    · cases h

/-! ### Blocks with their variables numbered from 0 -/

def numb : Nat → List Nat → List (Nat × Nat)
  | _, [] => []
  | p, x :: W => (x, p) :: numb (p + 1) W

theorem numb_fst : ∀ (W : List Nat) (p : Nat), (numb p W).map (·.1) = W
  | [], _ => rfl
  | x :: W, p => by simp only [numb, List.map_cons, numb_fst W]

theorem numb_snd : ∀ (W : List Nat) (p : Nat), ∀ i ∈ (numb p W).map (·.2), p ≤ i
  | x :: W, p, i, h => by
    simp only [numb, List.map_cons] at h
    cases List.mem_cons.mp h with
    | inl e => omega
    | inr h => have := numb_snd W (p + 1) i h; omega

theorem numb_fresh : ∀ (W : List Nat) (p : Nat), Fresh ((numb p W).map (·.2))
  | [], _ => trivial
  | x :: W, p => ⟨fun m => by have := numb_snd W (p + 1) p m; omega, numb_fresh W (p + 1)⟩

theorem numb_mem : ∀ {W : List Nat} {p i x : Nat}, W[i]? = some x → (x, p + i) ∈ numb p W
  | [], p, i, x, h => by simp at h
  | y :: W, p, 0, x, h => by
    have : y = x := by simpa using h
    subst this; exact List.mem_cons_self _ _
  | y :: W, p, i + 1, x, h => by
    have := numb_mem (p := p + 1) (i := i) (x := x) (by simpa using h)
    rw [show p + (i + 1) = p + 1 + i from by omega]
    exact List.mem_cons_of_mem _ this

structure Block where
  vars : List Nat
  tab : Array Nat

/-- The number of `x` in the block; `pos` only says where to look. -/
def Block.find (pos : Array Nat) (B : Block) (x : Nat) : Option Nat :=
  let i := pos.getD x 0
  if B.tab[i]? = some x then some i else none

def Block.has (pos : Array Nat) (B : Block) (l : Nat × Bool) : Bool := (B.find pos l.1).isSome

def Block.ok (B : Block) : Prop := B.tab = ⟨B.vars⟩

theorem find_mem {pos : Array Nat} {B : Block} (hB : B.ok) {x i : Nat} (h : B.find pos x = some i) : (x, i) ∈ numb 0 B.vars := by
  unfold Block.find at h
  simp only at h
  split at h
  · rename_i e
    cases h
    rw [hB, Array.getElem?_eq_data_get?, List.get?_eq_getElem?] at e
    have := numb_mem (p := 0) e
    rwa [Nat.zero_add] at this
  · cases h

theorem has_mem {pos : Array Nat} {B : Block} (hB : B.ok) {l : Nat × Bool} (h : B.has pos l = true) : l.1 ∈ B.vars := by
  unfold Block.has at h
  cases e : B.find pos l.1 with
  | none => rw [e] at h; cases h
  | some i =>
    have := List.mem_map_of_mem (·.1) (find_mem hB e)
    rwa [numb_fst] at this

def key (l : Nat × Bool) : Nat := 2 * l.1 + l.2.toNat

def insLit (l : Nat × Bool) : Cl → Cl
  | [] => [l]
  | m :: c => if key l ≤ key m then l :: m :: c else m :: insLit l c

theorem ev_ins (σ : Assign) (l : Nat × Bool) : ∀ c : Cl, ev σ (insLit l c) = (litVal σ l || ev σ c)
  | [] => rfl
  | m :: c => by
    unfold insLit
    split
    · rfl
    · show (litVal σ m || ev σ (insLit l c)) = (litVal σ l || (litVal σ m || ev σ c))
      rw [ev_ins σ l c, Bool.or_left_comm]

/-- The literals of `c` in the block, renamed and sorted. -/
def Block.rename (pos : Array Nat) (B : Block) : Cl → Cl
  | [] => []
  | l :: c => match B.find pos l.1 with
    | some i => insLit (i, l.2) (B.rename pos c)
    | none => B.rename pos c

theorem rename_ev {pos : Array Nat} {B : Block} (hB : B.ok) {τ τ' : Assign}
    (h : ∀ d ∈ numb 0 B.vars, τ d.1 = τ' d.2) : ∀ c : Cl, ev τ' (B.rename pos c) = ev τ (c.filter (B.has pos))
  | [] => rfl
  | l :: c => by
    unfold Block.rename
    rw [List.filter_cons]
    have ih := rename_ev hB h (pos := pos) c
    unfold Block.has at ih ⊢
    split
    · rename_i i e
      have := h _ (find_mem hB e)
      rw [ev_ins, ih, e]
      show _ = (litVal τ l || _)
      simp only [litVal, this]
      rfl
    · rename_i e; rw [ih, e]; rfl

/-- What a block looks like, whatever its variables are called. -/
structure Local where
  size : Nat
  own : List Cl
  rows : List Cl

def Block.inside (pos : Array Nat) (B : Block) (c : Cl) : Bool := c.all (B.has pos)

def Block.toLocal (pos : Array Nat) (L S : List Cl) (B : Block) : Local :=
  ⟨B.vars.length, (L.filter (B.inside pos)).map (B.rename pos), S.map (B.rename pos)⟩

def Local.same (a b : Local) : Bool :=
  a.size == b.size && a.rows == b.rows && (a.own.all b.own.contains && b.own.all a.own.contains)

/-- The block sum of any function of the satisfied rows. -/
def Local.Holds (d : Nat) (a : Local) (t : Trie) : Prop :=
  ∀ (Q : List Bool → Nat) (W : List Nat) (σ : Assign), W.length = a.size →
    t.sum d Q = ws ((numb 0 W).map (·.2)) (fun τ => if a.own.all (ev τ) then Q (a.rows.map (ev τ)) else 0) σ

theorem numb_same : ∀ (W W' : List Nat) (p : Nat), W.length = W'.length → (numb p W).map (·.2) = (numb p W').map (·.2)
  | [], [], _, _ => rfl
  | x :: W, y :: W', p, h => by
    simp only [numb, List.map_cons]
    rw [numb_same W W' (p + 1) (by simpa using h)]

def Local.trie (d : Nat) (a : Local) : Option Trie :=
  if a.rows.length = d then
    match go d ((numb 0 (List.replicate a.size 0)).map (·.2)) a.own [] a.rows (.leaf 0 1 .nil) with
    | some t => some (Trie.ofTable d t .nil)
    | none => none
  else none

theorem rowVals_zero (τ : Assign) : ∀ (F : List Cl) (p : Nat), rowVals 0 τ p F = F.map (ev τ)
  | [], _ => rfl
  | f :: F, p => by simp only [rowVals, List.map_cons, rowVals_zero τ F, Nat.zero_testBit, Bool.false_or]

theorem trie_ok {d : Nat} {a : Local} {t : Trie} (h : a.trie d = some t) : a.Holds d t := by
  intro Q W σ hW
  unfold Local.trie at h
  split at h
  · rename_i hd
    split at h
    · rename_i t' ht
      cases h
      have hr : (numb 0 W).map (·.2) = (numb 0 (List.replicate a.size 0)).map (·.2) :=
        numb_same W _ 0 (by rw [hW, List.length_replicate])
      rw [Trie.ofTable_ok, Trie.sum_nil, Nat.add_zero,
        go_ok Q ht (hr ▸ numb_fresh W 0) trivial (fun _ m => absurd m (List.not_mem_nil _)) hd σ, hr]
      simp only [Table.sum, Nat.one_mul, Nat.add_zero, rowVals_zero]
      congr 1
      funext τ
      simp [sem]
    · cases h
  · cases h

theorem same_ok {d : Nat} {a b : Local} {t : Trie} (h : a.same b = true) (ha : a.Holds d t) : b.Holds d t := by
  intro Q W σ hW
  unfold Local.same at h
  simp only [Bool.and_eq_true, beq_iff_eq, List.all_eq_true] at h
  obtain ⟨⟨h1, h2⟩, h3, h4⟩ := h
  rw [ha Q W σ (hW.trans h1.symm), h2]
  congr 1
  funext τ
  have : a.own.all (ev τ) = b.own.all (ev τ) := by
    apply Bool.eq_iff_iff.mpr
    simp only [List.all_eq_true]
    exact ⟨fun h c hc => h c (List.mem_of_elem_eq_true (h4 c hc)), fun h c hc => h c (List.mem_of_elem_eq_true (h3 c hc))⟩
  rw [this]

/-- Blocks that look the same and follow each other, with their number. -/
def group : List Local → List (Local × Nat)
  | [] => []
  | a :: as => match group as with
    | (b, k) :: gs => if b.same a then (b, k + 1) :: gs else (a, 1) :: (b, k) :: gs
    | [] => [(a, 1)]

def tries (d : Nat) : List (Local × Nat) → Option (List (Trie × Nat))
  | [] => some []
  | (a, k) :: gs =>
    match a.trie d with
    | some t =>
      match tries d gs with
      | some ps => some ((t, k) :: ps)
      | none => none
    | none => none

inductive AllHold (d : Nat) : List Local → List Trie → Prop
  | nil : AllHold d [] []
  | cons {a t as ts} : a.Holds d t → AllHold d as ts → AllHold d (a :: as) (t :: ts)

theorem tries_ok {d : Nat} : ∀ {as : List Local} {ps : List (Trie × Nat)}, tries d (group as) = some ps → AllHold d as (expand ps)
  | [], ps, h => by cases h; exact .nil
  | a :: as, ps, h => by
    unfold group at h
    split at h
    · rename_i b k gs hg
      have ih := fun qs => tries_ok (d := d) (as := as) (ps := qs)
      rw [hg] at ih
      split at h
      · rename_i hs
        unfold tries at h ih
        split at h
        · rename_i t ht
          split at h
          · rename_i ps' hp
            cases h
            exact .cons (same_ok hs (trie_ok ht)) (ih ((t, k) :: ps') (by simp only [ht, hp]))
          · cases h
        · cases h
      · unfold tries at h
        split at h
        · rename_i t ht
          split at h
          · rename_i ps' hp
            cases h
            exact .cons (trie_ok ht) (ih _ hp)
          · cases h
        · cases h
    · rename_i hg
      have ih := tries_ok (d := d) (as := as) (ps := [])
      rw [hg] at ih
      unfold tries tries at h
      split at h
      · rename_i t ht
        cases h
        exact .cons (trie_ok ht) (ih rfl)
      · cases h

/-! ### All blocks together -/

def Block.own (pos : Array Nat) (L : List Cl) (B : Block) (ρ : Assign) : Bool := (L.filter (B.inside pos)).all (ev ρ)
def Block.part (pos : Array Nat) (B : Block) (ρ : Assign) (c : Cl) : Bool := ev ρ (c.filter (B.has pos))

theorem ev_agree {ρ τ : Assign} {c : Cl} (h : ∀ l ∈ c, ρ l.1 = τ l.1) : ev ρ c = ev τ c := by
  unfold ev
  induction c with
  | nil => rfl
  | cons l c ih =>
    rw [List.any_cons, List.any_cons, ih fun m hm => h m (List.mem_cons_of_mem _ hm)]
    simp only [litVal, h l (List.mem_cons_self _ _)]

theorem all_congr {α : Type} {f g : α → Bool} {l : List α} (h : ∀ a ∈ l, f a = g a) : l.all f = l.all g := by
  apply Bool.eq_iff_iff.mpr
  simp only [List.all_eq_true]
  exact ⟨fun k a ha => h a ha ▸ k a ha, fun k a ha => (h a ha).trans (k a ha)⟩

theorem all_map' {α β : Type} (f : α → β) (p : β → Bool) (l : List α) : (l.map f).all p = l.all fun a => p (f a) := by
  rw [List.all_map]; rfl

theorem block_ok {pos : Array Nat} {L S : List Cl} {B : Block} {d : Nat} {t : Trie} (hB : B.ok) (hf : Fresh B.vars)
    (h : (B.toLocal pos L S).Holds d t) (Q : List Bool → Nat) (σ : Assign) :
    t.sum d Q = ws B.vars (fun τ => if B.own pos L τ then Q (S.map (B.part pos τ)) else 0) σ := by
  let σ' : Assign := σ
  rw [h Q B.vars σ' rfl]
  have := ws_rename (Z := numb 0 B.vars) (D := []) (σ := σ) (σ' := σ')
    (F := fun τ => if B.own pos L τ then Q (S.map (B.part pos τ)) else 0)
    (G := fun τ => if (B.toLocal pos L S).own.all (ev τ) then Q ((B.toLocal pos L S).rows.map (ev τ)) else 0)
    ((numb_fst _ _).symm ▸ hf) (numb_fresh _ _) (fun _ m => absurd m (List.not_mem_nil _))
    (fun _ m => absurd m (List.not_mem_nil _)) (fun τ τ' ht => by
      have ht : ∀ d ∈ numb 0 B.vars, τ d.1 = τ' d.2 := fun d m => ht d (.inr m)
      have h1 : (B.toLocal pos L S).own.all (ev τ') = B.own pos L τ := by
        unfold Block.toLocal Block.own
        simp only
        rw [all_map']
        refine all_congr fun c hc => ?_
        rw [rename_ev hB ht, List.filter_eq_self.mpr]
        exact List.all_eq_true.mp (List.mem_filter.mp hc).2
      have h2 : (B.toLocal pos L S).rows.map (ev τ') = S.map (B.part pos τ) := by
        unfold Block.toLocal Block.part
        simp only [List.map_map]
        exact List.map_congr_left fun c _ => rename_ev hB ht c
      simp only [h1, h2])
  rw [← this, numb_fst]

theorem join_map {α : Type} (f g : α → Bool) : ∀ S : List α, join (S.map f) (S.map g) = S.map fun c => f c || g c
  | [] => rfl
  | c :: S => by
    have := join_map f g S
    unfold join at this ⊢
    simp only [List.map_cons, List.zipWith_cons_cons, this]

theorem join_assoc : ∀ s t u : List Bool, join (join s t) u = join s (join t u)
  | [], t, u => by simp [join]
  | a :: s, [], u => by simp [join]
  | a :: s, b :: t, [] => by simp [join]
  | a :: s, b :: t, c :: u => by
    have := join_assoc s t u
    unfold join at this ⊢
    simp only [List.zipWith_cons_cons, this, Bool.or_assoc]

theorem join_false {α : Type} (S : List α) : ∀ s : List Bool, s.length = S.length → join s (S.map fun _ => false) = s := by
  induction S with
  | nil => intro s h; cases s with | nil => rfl | cons a l => cases h
  | cons c S ih =>
    intro s h
    cases s with
    | nil => cases h
    | cons a l =>
      have := ih l (by simpa using h)
      unfold join at this ⊢
      simp only [List.map_cons, List.zipWith_cons_cons, this, Bool.or_false]

theorem sum_mul (c : Nat) : ∀ (d : Nat) (t : Trie) (g : List Bool → Nat), c * t.sum d g = t.sum d fun s => c * g s
  | 0, t, g => by cases t <;> simp [Trie.sum, Nat.mul_left_comm]
  | d + 1, t, g => by cases t <;> simp [Trie.sum, Nat.mul_add, sum_mul c d]

def allVars : List Block → List Nat
  | [] => []
  | B :: Bs => B.vars ++ allVars Bs

theorem Fresh.split : ∀ {A B : List Nat}, Fresh (A ++ B) → Fresh A ∧ Fresh B ∧ ∀ v ∈ A, v ∉ B
  | [], _, h => ⟨trivial, h, fun _ m => absurd m (List.not_mem_nil _)⟩
  | a :: A, B, h => by
    obtain ⟨h1, h2, h3⟩ := Fresh.split (A := A) h.2
    refine ⟨⟨fun m => h.1 (List.mem_append.mpr (.inl m)), h1⟩, h2, fun v hv => ?_⟩
    cases List.mem_cons.mp hv with
    | inl e => subst e; exact fun m => h.1 (List.mem_append.mpr (.inr m))
    | inr hv => exact h3 v hv

theorem blocks_ok {pos : Array Nat} {L S : List Cl} {V' : List Nat} : ∀ {Bs : List Block} {ts : List Trie},
    AllHold S.length (Bs.map (Block.toLocal pos L S)) ts → (∀ B ∈ Bs, B.ok) → Fresh (allVars Bs ++ V') →
    ∀ (s : List Bool) (σ : Assign), s.length = S.length →
    2 ^ V'.length * choices S.length ts s = ws (allVars Bs ++ V') (fun ρ =>
      if (Bs.all (·.own pos L ρ) && (join s (S.map fun c => Bs.any (·.part pos ρ c))).all id) = true then 1 else 0) σ
  | [], ts, h, _, _, s, σ, hs => by
    cases h
    simp only [List.all_nil, List.any_nil, Bool.true_and, join_false S s hs]
    exact (ws_const _ V' σ).symm
  | B :: Bs, _, h, hB, hf, s, σ, hs => by
    cases h with
    | cons ht hts =>
      rename_i t ts
      have hf : Fresh (B.vars ++ (allVars Bs ++ V')) := by rw [← List.append_assoc]; exact hf
      obtain ⟨f1, f2, f3⟩ := Fresh.split hf
      have hb := hB B (List.mem_cons_self _ _)
      show _ = ws ((B.vars ++ allVars Bs) ++ V') _ σ
      rw [List.append_assoc, ws_append]
      simp only [choices]
      rw [sum_mul, block_ok hb f1 ht]
      refine congrArg (fun f => ws B.vars f σ) (funext fun τ => ?_)
      have len : (join s (S.map (B.part pos τ))).length = S.length := by simp [join, hs]
      rw [blocks_ok hts (fun C hC => hB C (List.mem_cons_of_mem _ hC)) f2 _ τ len]
      have keep : ∀ ρ, (∀ v, v ∉ allVars Bs ++ V' → ρ v = τ v) →
          B.own pos L ρ = B.own pos L τ ∧ S.map (B.part pos ρ) = S.map (B.part pos τ) := fun ρ hρ => by
        have hl : ∀ l, B.has pos l = true → ρ l.1 = τ l.1 := fun l h => hρ _ (f3 _ (has_mem hb h))
        constructor
        · exact all_congr fun c hc => ev_agree fun l m =>
            hl l (List.all_eq_true.mp (List.mem_filter.mp hc).2 l m)
        · exact List.map_congr_left fun c _ => ev_agree fun l m => hl l (List.mem_filter.mp m).2
      cases e : B.own pos L τ
      · rw [if_neg (by simp)]
        rw [ws_congr (G := fun _ => 0) (σ := τ) fun ρ hρ => by
          rw [List.all_cons, (keep ρ hρ).1, e]; simp]
        rw [ws_const, Nat.mul_zero]
      · rw [if_pos rfl]
        refine ws_congr fun ρ hρ => ?_
        have : (S.map fun c => (B :: Bs).any (·.part pos ρ c)) =
            join (S.map (B.part pos τ)) (S.map fun c => Bs.any (·.part pos ρ c)) := by
          rw [← (keep ρ hρ).2, join_map]; rfl
        rw [this, List.all_cons, (keep ρ hρ).1, e, Bool.true_and, join_assoc]

/-! ### The rule -/

def plain (c : Con) : Bool := c.all (asLit · |>.isSome)

theorem toCl_ev (σ : Assign) : ∀ {c : Con}, plain c = true → ev σ (c.filterMap asLit) = c.eval σ
  | [], _ => rfl
  | f :: c, h => by
    unfold plain at h
    rw [List.all_cons, Bool.and_eq_true] at h
    cases e : asLit f with
    | none => rw [e] at h; cases h.1
    | some l =>
      rw [List.filterMap_cons_some _ _ _ e]
      show (litVal σ l || ev σ (c.filterMap asLit)) = (f.eval σ || Con.eval c σ)
      rw [toCl_ev σ (c := c) h.2, asLit_val e]

/-- `V` without `xs`, if they are all there. -/
def takeAll : List Nat → List Nat → Option (List Nat)
  | [], V => some V
  | x :: xs, V => if V.contains x then takeAll xs (V.filter (· ≠ x)) else none

theorem takeAll_ok : ∀ {xs V V' : List Nat}, takeAll xs V = some V' → Fresh V → Perm V (xs ++ V') ∧ Fresh (xs ++ V')
  | [], V, V', h, hf => by cases h; exact ⟨Perm.refl' V, hf⟩
  | x :: xs, V, V', h, hf => by
    unfold takeAll at h
    split at h
    · rename_i hx
      have hx : x ∈ V := by simpa using hx
      obtain ⟨p, f⟩ := takeAll_ok h (hf.filter _)
      refine ⟨.trans (perm_front hf hx) (.cons x p), fun m => ?_, f⟩
      have := (List.mem_filter.mp ((p.mem x).mpr m)).2
      simp at this
    · cases h

def places : List Block → Array Nat → Array Nat
  | [], a => a
  | B :: Bs, a => places Bs ((numb 0 B.vars).foldl (fun a e => a.setD e.1 e.2) a)

def run (p : Blocks) (V : List Nat) (R : List Con) : Option Nat :=
  if R.all plain then
    let L := R.map (·.filterMap asLit)
    let Bs := p.blocks.map fun W => (⟨W, ofList W⟩ : Block)
    match takeAll (allVars Bs) V with
    | some V' =>
      let pos := places Bs (mkArray (V.foldl max 0 + 1) 0)
      let S := L.filter fun c => !Bs.any (·.inside pos c)
      if S.all fun c => c.all fun l => Bs.any (·.has pos l) then
        match tries S.length (group (Bs.map (Block.toLocal pos L S))) with
        | some ps => some (2 ^ V'.length * solve S.length ps)
        | none => none
      else none
    | none => none
  else none

theorem parts_ev {pos : Array Nat} {Bs : List Block} {ρ : Assign} {c : Cl} (h : ∀ l ∈ c, Bs.any (·.has pos l) = true) :
    Bs.any (·.part pos ρ c) = ev ρ c := by
  apply Bool.eq_iff_iff.mpr
  unfold Block.part ev
  simp only [List.any_eq_true, List.mem_filter]
  constructor
  · rintro ⟨B, _, l, hl, h⟩; exact ⟨l, hl.1, h⟩
  · rintro ⟨l, hl, hv⟩
    obtain ⟨B, hB, hh⟩ := List.any_eq_true.mp (h l hl)
    exact ⟨B, hB, l, ⟨hl, hh⟩, hv⟩

theorem sound (p : Blocks) : Sound p.run := fun V R r h hf _ σ => by
  unfold run at h
  split at h
  · rename_i hp
    simp only at h
    split at h
    · rename_i V' hV
      split at h
      · rename_i hS
        split at h
        · rename_i ts hts
          cases h
          obtain ⟨pm, fr⟩ := takeAll_ok hV hf
          rw [solve_ok, blocks_ok (tries_ok hts) (fun B hB => by
              obtain ⟨W, _, rfl⟩ := List.mem_map.mp hB
              exact ofList_eq W) fr _ σ (List.length_replicate _ _), ws_count, count_perm pm]
          refine congrArg (fun f => count _ f σ) (funext fun ρ => ?_)
          generalize p.blocks.map (fun W => (⟨W, ofList W⟩ : Block)) = Bs at *
          generalize places Bs _ = pos at *
          have hj : ∀ (S : List Cl) (f : Cl → Bool), join (List.replicate S.length false) (S.map f) = S.map f := fun S f => by
            have : List.replicate S.length false = S.map fun _ => false := by
              induction S with
              | nil => rfl
              | cons c S ih => rw [List.length_cons, List.replicate_succ, ih]; rfl
            rw [this, join_map]; simp
          rw [hj]
          have hR : ∀ c ∈ R, ev ρ (c.filterMap asLit) = c.eval ρ := fun c hc =>
            toCl_ev ρ (List.all_eq_true.mp hp c hc)
          apply Bool.eq_iff_iff.mpr
          rw [Bool.and_eq_true, all_map', evalAll_iff]
          unfold Block.own
          simp only [List.all_eq_true, List.mem_filter, id]
          constructor
          · intro h
            refine ⟨fun B _ c hc => ?_, fun c hc => ?_⟩
            · obtain ⟨d, hd, rfl⟩ := List.mem_map.mp hc.1
              rw [hR d hd]; exact h d hd
            · rw [parts_ev (List.all_eq_true.mp (List.all_eq_true.mp hS c (List.mem_filter.mpr hc)))]
              obtain ⟨d, hd, rfl⟩ := List.mem_map.mp hc.1
              rw [hR d hd]; exact h d hd
          · rintro ⟨h1, h2⟩ d hd
            have hc := List.mem_map_of_mem (·.filterMap asLit) hd
            rw [← hR d hd]
            cases e : Bs.any (·.inside pos (d.filterMap asLit))
            · have m := h2 _ ⟨hc, by simp only [e]; rfl⟩
              rwa [parts_ev (List.all_eq_true.mp (List.all_eq_true.mp hS _ (List.mem_filter.mpr ⟨hc, by simp only [e]; rfl⟩)))] at m
            · obtain ⟨B, hB, hi⟩ := List.any_eq_true.mp e
              exact h1 B hB _ ⟨hc, hi⟩
        · cases h
      · cases h
    · cases h
  · cases h

/-! ### Tests -/

private def cl (ls : List Int) : Con := ls.map fun l => ⟨[l.natAbs], l < 0⟩

-- x1 or x2, and not both: two blocks of one variable.
#guard run ⟨[[1], [2]]⟩ [1, 2] [cl [1, 2], cl [-1, -2]] = some 2
#guard run ⟨[[1], [2]]⟩ [1, 2, 3] [cl [1, 2], cl [-1, -2]] = some 4
#guard run ⟨[[1, 2]]⟩ [1, 2] [cl [1, 2], cl [-1, -2]] = some 2
#guard run ⟨[]⟩ [1, 2] [] = some 4
#guard run ⟨[]⟩ [1, 2] [[]] = some 0
#guard run ⟨[[1], [2]]⟩ [1, 2] [cl [1], cl [-1], cl [2]] = some 0
#guard run ⟨[[], [1]]⟩ [1] [cl [1, -1], cl [1, 1]] = some 1
-- A variable that is missing, there twice, or unknown; a constraint that is no clause.
#guard run ⟨[[1]]⟩ [1, 2] [cl [1, 2]] = none
#guard run ⟨[[1], [1, 2]]⟩ [1, 2] [cl [1, 2]] = none
#guard run ⟨[[1, 1], [2]]⟩ [1, 2] [cl [1, 2]] = none
#guard run ⟨[[1], [2], [3]]⟩ [1, 2] [cl [1, 2]] = none
#guard run ⟨[[1], [2]]⟩ [1, 2] [[⟨[1, 2], false⟩]] = none

-- Two pairs per block, a selector for each of two rows, and a point that is forbidden.
private def block (v s : Int) : List Con :=
  [cl [v, v + 1], cl [v + 2, v + 3], cl [-s, v], cl [-s, v + 2], cl [-(s + 1), v + 1], cl [-(s + 1), v + 2],
    cl [-v, -(v + 3)]]
private def two : List Con := cl [9, 11] :: cl [10, 12] :: (block 1 9 ++ (block 5 11).reverse)
private def order : List (List Nat) := [[1, 2, 3, 4, 9, 10], [5, 6, 7, 8, 11, 12]]
private def V : List Nat := (List.range 12).map (· + 1)

private def brute (V : List Nat) (R : List Con) : Nat := count V (evalAll R) fun _ => false

#guard run ⟨order⟩ V two = some (brute V two)
#guard run ⟨order.map List.reverse⟩ V two = some (brute V two)
#guard run ⟨[V]⟩ V two = some (brute V two)
#guard run ⟨V.map fun v => [v]⟩ V two = some (brute V two)
#guard run ⟨order.take 1⟩ V two = none

private def rand (s : Nat) : Nat := (s * 1103515245 + 12345) % 2147483648
private def pick (s : Nat) : List Con := Id.run do
  let mut s := s
  let mut R := []
  for _ in [0:7] do
    let mut c := []
    s := rand s
    for _ in [0 : 1 + s / 65536 % 4] do
      s := rand s
      let v := s / 65536 % 7
      s := rand s
      c := ⟨[v], s / 65536 % 2 = 0⟩ :: c
    R := c :: R
  return R
#guard (List.range 300).all fun s => run ⟨[[3, 0], [5, 1, 4], [2, 6]]⟩ (List.range 7) (pick s) = some (brute (List.range 7) (pick s))

end Blocks
end Certify
