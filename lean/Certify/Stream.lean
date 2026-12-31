-- SPDX-License-Identifier: MIT

/-
The check of a circuit and its proof, read side by side, once. Of a node, only what `Words.Fast` has is kept, until the
circuit says that nothing uses it any more, and its arcs only for the next few steps of the proof. So neither file has to
fit in memory. The main theorem is `loop`'s: if it accepts, then the nodes and steps that were read are `Checked`.
-/
import Certify.Progress
import Certify.Weighted

namespace Certify
namespace Stream
open Words

/-- Bit `x` of `A` is only set if `f` implies clause `x`. -/
def Holds (F : Cnf) (f : Assign → Bool) (A : Words) : Prop :=
  ∀ x, mem A x = true → ∀ c, F[x]? = some c → ∀ σ, f σ = true → Clause.eval c σ = true

/-- The clauses that have a literal: the words that are not 0, each after its place, or all words if there are many. -/
inductive Occ where
  | few (ws : Array Nat)
  | many (w : Words)

def addWords (ws : Array Nat) : Nat → Words → Words
  | 0, A => A
  | t + 1, A =>
    let q := ws.getD (2 * t) 0
    addWords ws t (if h : q < A.size then A.set ⟨q, h⟩ (A[q] ||| ws.getD (2 * t + 1) 0) else A)

def orWords (B : Words) : Nat → Words → Words
  | 0, A => A
  | q + 1, A =>
    let b := B.getD q 0
    orWords B q (if b = 0 then A else if h : q < A.size then A.set ⟨q, h⟩ (A[q] ||| b) else A)

def andWords (B : Words) : Nat → Words → Words
  | 0, A => A
  | q + 1, A => andWords B q (if h : q < A.size then A.set ⟨q, h⟩ (A[q] &&& B.getD q 0) else A)

/-- What the children imply. That of a single child is not copied. -/
def kids (R : Table Fast) : Arc → Option Words → Option Words
  | [], A => A
  | .node j :: a, A => kids R a (match R.find j with
    | some f => (match A with
      | none => some f.clauses
      | some A => some (orWords f.clauses f.clauses.size A))
    | none => A)
  | _ :: a, A => kids R a A

def lits (occ : Array Occ) : Arc → Words → Words
  | [], A => A
  | .lit l :: a, A => lits occ a (match occ.getD l.code (.few #[]) with
    | .few ws => addWords ws (ws.size / 2) A
    | .many w => orWords w w.size A)
  | _ :: a, A => lits occ a A

def arcClauses (occ : Array Occ) (R : Table Fast) (k : Nat) (a : Arc) : Words :=
  lits occ a (match kids R a none with | some A => A | none => mkArray k 0)

def nodeClauses (occ : Array Occ) (R : Table Fast) (k : Nat) : Node → Words
  | [] => #[]
  | [a] => arcClauses occ R k a
  | a :: b :: n =>
    let A := arcClauses occ R k a
    andWords (nodeClauses occ R k (b :: n)) A.size A

/-! The same for flat nodes, see `Flat.lean` -/

open Flat (at' arcAt view views)

def kidsF (R : Table Fast) (A : Parts) : (k : Nat) → Option Words → Option Words
  | 0, W => W
  | k + 1, W =>
    let x := at' A (k + 1)
    kidsF R A k (if x % 4 = 0 then W else if x % 4 = 1 then W else match R.find (x / 4) with
      | some f => (match W with
        | none => some f.clauses
        | some W => some (orWords f.clauses f.clauses.size W))
      | none => W)

def litsF (occ : Array Occ) (A : Parts) : (k : Nat) → Words → Words
  | 0, W => W
  | k + 1, W =>
    let x := at' A (k + 1)
    litsF occ A k (if x % 4 = 0 then match occ.getD (Codes.flip (x / 4)) (.few #[]) with
      | .few ws => addWords ws (ws.size / 2) W
      | .many w => orWords w w.size W
      else W)

def arcClausesF (occ : Array Occ) (R : Table Fast) (k : Nat) (A : Parts) : Words :=
  litsF occ A A.size (match kidsF R A A.size none with | some W => W | none => mkArray k 0)

def nodeClausesF (occ : Array Occ) (R : Table Fast) (k : Nat) (N : Flat) : (t : Nat) → Words
  | 0 => #[]
  | 1 => arcClausesF occ R k (arcAt N 1)
  | t + 2 =>
    let W := arcClausesF occ R k (arcAt N (t + 2))
    andWords (nodeClausesF occ R k N (t + 1)) W.size W

theorem kidsF_eq {R : Table Fast} {A : Parts} : ∀ {k : Nat} {W : Option Words}, k ≤ A.size → kidsF R A k W = kids R (view A k) W
  | 0, _, _ => by rw [Flat.view_zero]; rfl
  | k + 1, W, h => by
    unfold kidsF
    dsimp only
    rw [Flat.view_succ A h, kidsF_eq (Nat.le_of_succ_le h)]
    by_cases h0 : at' A (k + 1) % 4 = 0
    · rw [if_pos h0, Flat.item_lit h0]; rfl
    · rw [if_neg h0]
      by_cases h1 : at' A (k + 1) % 4 = 1
      · rw [if_pos h1, Flat.item_free h1]; rfl
      · rw [if_neg h1, Flat.item_node h0 h1]; rfl

theorem litsF_eq {occ : Array Occ} {A : Parts} : ∀ {k : Nat} {W : Words}, k ≤ A.size → litsF occ A k W = lits occ (view A k) W
  | 0, _, _ => by rw [Flat.view_zero]; rfl
  | k + 1, W, h => by
    unfold litsF
    dsimp only
    rw [Flat.view_succ A h, litsF_eq (Nat.le_of_succ_le h)]
    by_cases h0 : at' A (k + 1) % 4 = 0
    · rw [if_pos h0, Flat.item_lit h0, Codes.flip_eq]; rfl
    · rw [if_neg h0]; rcases Flat.not_lit h0 with ⟨_, e⟩ | ⟨_, e⟩ <;> rw [e] <;> rfl

theorem arcClausesF_eq (occ : Array Occ) (R : Table Fast) (k : Nat) (A : Parts) : arcClausesF occ R k A = arcClauses occ R k (Flat.arc A) := by
  unfold arcClausesF arcClauses
  rw [litsF_eq (Nat.le_refl _), kidsF_eq (Nat.le_refl _), Flat.view_all]

theorem nodeClausesF_eq {occ : Array Occ} {R : Table Fast} {k : Nat} {N : Flat} : ∀ {t : Nat}, t ≤ N.size →
    nodeClausesF occ R k N t = nodeClauses occ R k (views N t)
  | 0, _ => by rw [Flat.views_zero]; rfl
  | 1, h => by rw [Flat.views_succ N h, Flat.views_zero]; exact arcClausesF_eq _ _ _ _
  | t + 2, h => by
    have h' := Nat.le_of_succ_le h
    have ih := nodeClausesF_eq (occ := occ) (R := R) (k := k) h'
    unfold nodeClausesF
    dsimp only
    rw [ih, arcClausesF_eq, Flat.views_succ N h, Flat.views_succ N h']
    rfl

/-! ### The clauses of each literal -/

def note (x : Nat) : List (Nat × Nat) → List (Nat × Nat)
  | [] => [(x / 63, 1 <<< (x % 63))]
  | (q, b) :: ws => if q = x / 63 then (q, b ||| 1 <<< (x % 63)) :: ws else (x / 63, 1 <<< (x % 63)) :: (q, b) :: ws

def noteClause (x : Nat) : Clause → Array (List (Nat × Nat)) → Array (List (Nat × Nat))
  | [], t => t
  | l :: c, t => noteClause x c (if h : l.code < t.size then t.set ⟨l.code, h⟩ (note x t[l.code]) else t)

def noteAll : Nat → Cnf → Array (List (Nat × Nat)) → Array (List (Nat × Nat))
  | _, [], t => t
  | x, c :: F, t => noteAll (x + 1) F (noteClause x c t)

def flat : List (Nat × Nat) → Array Nat → Array Nat
  | [], A => A
  | (q, b) :: ws, A => flat ws ((A.push q).push b)

def pack (k : Nat) (ws : List (Nat × Nat)) : Occ :=
  let A := flat ws #[]
  if A.size < k then .few A else .many (addWords A (A.size / 2) (mkArray k 0))

def occurrences (n : Nat) (F : Cnf) : Array Occ :=
  (noteAll 0 F (mkArray (2 * n + 2) [])).map (pack (F.length / 63 + 1))

/-! ### One node -/

def itemWeight (w : Weights) (P : Nat → Bool) (R : Table Fast) : Item → Option Gauss
  | .lit l => some (if P l.var then w l.var l.pos else .one)
  | .free v => some (if P v then w v true + w v false else .one)
  | .node i => (R.find i).map (·.weight)

def arcWeight (w : Weights) (P : Nat → Bool) (R : Table Fast) : Arc → Gauss → Option Gauss
  | [], c => some c
  | x :: a, c =>
    match itemWeight w P R x with
    | some z => arcWeight w P R a (z * c)
    | none => none

def nodeWeight (w : Weights) (P : Nat → Bool) (R : Table Fast) : Node → Option Gauss
  | [] => some .zero
  | a :: n =>
    match arcWeight w P R a .one, nodeWeight w P R n with
    | some x, some y => some (x + y)
    | _, _ => none

def arcWeightF (w : Weights) (P : Nat → Bool) (R : Table Fast) (A : Parts) : (k : Nat) → Gauss → Option Gauss
  | 0, c => some c
  | k + 1, c =>
    match itemWeight w P R (Flat.item (at' A (k + 1))) with
    | some z => arcWeightF w P R A k (z * c)
    | none => none

def nodeWeightF (w : Weights) (P : Nat → Bool) (R : Table Fast) (N : Flat) : (t : Nat) → Option Gauss
  | 0 => some .zero
  | t + 1 =>
    let A := arcAt N (t + 1)
    match arcWeightF w P R A A.size .one, nodeWeightF w P R N t with
    | some x, some y => some (x + y)
    | _, _ => none

theorem arcWeightF_eq {w P R} {A : Parts} : ∀ {k : Nat} {c : Gauss}, k ≤ A.size → arcWeightF w P R A k c = arcWeight w P R (view A k) c
  | 0, _, _ => by rw [Flat.view_zero]; rfl
  | k + 1, c, h => by
    have ih : ∀ {c}, arcWeightF w P R A k c = _ := arcWeightF_eq (Nat.le_of_succ_le h)
    unfold arcWeightF
    rw [Flat.view_succ A h]
    simp only [ih]; rfl

theorem nodeWeightF_eq {w P R} {N : Flat} : ∀ {t : Nat}, t ≤ N.size → nodeWeightF w P R N t = nodeWeight w P R (views N t)
  | 0, _ => by rw [Flat.views_zero]; rfl
  | t + 1, h => by
    unfold nodeWeightF
    dsimp only
    rw [Flat.views_succ N h, nodeWeightF_eq (Nat.le_of_succ_le h), arcWeightF_eq (Nat.le_refl _), Flat.view_all]; rfl

/-- What to keep of a node. -/
def known (w : Option Weights) (O : Nat → Bool) (occ : Array Occ) (R : Table Fast) (k m : Nat) (nd : Node) : Option Fast :=
  match node O R k nd with
  | none => none
  | some f =>
    match w with
    | none => some { f with clauses := nodeClauses occ R m nd }
    | some w =>
      match nodeWeight w O R nd with
      | none => none
      | some z => some { f with clauses := nodeClauses occ R m nd, weight := z }

/-- The same. Not inlined: `R` is changed right after it. -/
@[noinline] def knownF (w : Option Weights) (O : Nat → Bool) (occ : Array Occ) (R : Table Fast) (k m : Nat) (N : Flat) : Option Fast :=
  match Flat.nodeF O R k N N.size with
  | none => none
  | some f =>
    match w with
    | none => some { f with clauses := nodeClausesF occ R m N N.size }
    | some w =>
      match nodeWeightF w O R N N.size with
      | none => none
      | some z => some { f with clauses := nodeClausesF occ R m N N.size, weight := z }

theorem knownF_eq (w O occ R k m) (N : Flat) : knownF w O occ R k m N = known w O occ R k m N.node := by
  unfold knownF known
  rw [Flat.nodeF_eq (Nat.le_refl _), nodeClausesF_eq (Nat.le_refl _), Flat.views_all]
  cases w with
  | none => rfl
  | some w => dsimp only; rw [nodeWeightF_eq (Nat.le_refl _), Flat.views_all]

/-- The last nodes, node `i` at `i % size`. -/
abbrev Ring := Array (Option (Nat × Flat))

def look (g : Ring) (i : Nat) : Option Flat :=
  match g[i % g.size]? with
  | some (some (j, nd)) => if j = i then some nd else none
  | _ => none

structure State where
  /-- How many nodes there were so far. -/
  count : Nat
  known : Table Fast
  ring : Ring
  root : Option Nat

inductive Piece where
  | node (nd : Flat)
  /-- The nodes from `i`, `k` of them, are not used any more. -/
  | delete (i k : Nat)
  /-- At the end. -/
  | root (i : Nat)

def deleteAll (i : Nat) : Nat → Table Fast → Table Fast
  | 0, R => R
  | k + 1, R => deleteAll i k (R.erase (i + k))

structure Conf where
  n : Nat
  P : Nat → Bool
  O : Nat → Bool
  F : Cnf
  /-- Those outside of `O` do not matter. -/
  w : Option Weights
  occ : Array Occ
  words : Nat

/-- Takes pieces until there are more than `upTo` nodes. -/
def feed (c : Conf) (upTo : Nat) : List Piece → State → Except String (List Piece × State)
  | [], s => .ok ([], s)
  | .delete i k :: ps, ⟨m, R, g, r⟩ => feed c upTo ps ⟨m, deleteAll i (min k (m - i)) R, g, r⟩
  | .root i :: ps, ⟨m, R, g, r⟩ =>
    match r with
    | none => feed c upTo ps ⟨m, R, g, some i⟩
    | some _ => .error "the circuit has two roots"
  | .node nd :: ps, ⟨m, R, g, r⟩ =>
    if upTo < m then .ok (.node nd :: ps, ⟨m, R, g, r⟩) else
    match knownF c.w c.O c.occ R (c.n / 63 + 1) c.words nd with
    | none => .error s!"node {m + 2} of the circuit is wrong: {whyNotNode c.O R (c.n / 63 + 1) nd.node}"
    | some f => feed c upTo ps ⟨m + 1, R.add m f, g.setD (m % g.size) (some (m, nd.dropF c.P)), r⟩

/-- The first clause that is not implied, with its number. -/
def missing (A : Words) : Cnf → Nat → Option (Nat × Clause)
  | [], _ => none
  | c :: F, x => if mem A x || tautology c then missing A F (x + 1) else some (x, c)

def whyNotFull (O : Nat → Bool) (n : Nat) (A : Words) : String :=
  match (list A).find? fun v => v = 0 || v > n with
  | some v => s!"the circuit has variable {v}, the CNF only {n}"
  | none =>
    match (List.range n).find? fun v => O (v + 1) && !mem A (v + 1) with
    | some v => s!"the circuit does not have variable {v + 1}"
    | none => "the circuit does not have the variables of the CNF"

/-- What was found of an accepted circuit. `weight`: only if there are weights. -/
structure Found where
  root : Nat
  count : Nat
  weight : Gauss

def finish (c : Conf) (s : State) : Except String Found :=
  match s.root with
  | none => .error "the circuit has no root"
  | some r =>
    match s.known.find r with
    | none => .error "the circuit does not have its root node"
    | some f =>
      if full c.O c.n f.vars then
        match missing f.clauses c.F 0 with
        | none => .ok ⟨r, f.count, f.weight⟩
        | some (x, d) => .error s!"the circuit has a model that violates clause {x + 1} of the CNF, {showLits d}"
      else .error (whyNotFull c.O c.n f.vars)

/-- How many of the steps can be done with the first `size` nodes. -/
def ready (size : Nat) (root : Bool) : List Step → Nat → Nat
  | .define _ i _ :: ss, k => if i < size then ready size root ss (k + 1) else k
  | .notRoot _ :: ss, k => if root then ready size root ss (k + 1) else k
  | _ :: ss, k => ready size root ss (k + 1)
  | [], k => k

/-! ### Correctness -/

/-- `ws`, as in `Occ.few`, has only clauses that `f` implies. -/
def Few (F : Cnf) (f : Assign → Bool) (ws : Array Nat) : Prop := ∀ t x, x / 63 = ws.getD (2 * t) 0 →
  (ws.getD (2 * t + 1) 0).testBit (x % 63) = true → ∀ c, F[x]? = some c → ∀ σ, f σ = true → Clause.eval c σ = true

theorem addWords_ok {F : Cnf} {f : Assign → Bool} {ws : Array Nat} (g : Few F f ws) : ∀ {t : Nat} {A : Words}, Holds F f A →
    Holds F f (addWords ws t A)
  | 0, _, h => h
  | t + 1, A, h => by
    unfold addWords
    refine addWords_ok g ?_
    split
    · rename_i hq
      intro x hx
      rw [mem_set] at hx
      split at hx
      · rename_i e
        rw [Nat.testBit_or, Bool.or_eq_true] at hx
        cases hx with
        | inl hx => exact h x (by unfold mem; rw [← e, getD_eq hq]; exact hx)
        | inr hx => exact g t x e.symm hx
      · exact h x hx
    · exact h

theorem orWords_ok {F : Cnf} {f : Assign → Bool} {B : Words} (hB : Holds F f B) : ∀ {q : Nat} {A : Words}, Holds F f A →
    Holds F f (orWords B q A)
  | 0, _, h => h
  | q + 1, A, h => by
    unfold orWords
    refine orWords_ok hB ?_
    split
    · exact h
    · split
      · rename_i hq
        intro x hx
        rw [mem_set] at hx
        split at hx
        · rename_i e
          rw [Nat.testBit_or, Bool.or_eq_true] at hx
          cases hx with
          | inl hx => exact h x (by unfold mem; rw [← e, getD_eq hq]; exact hx)
          | inr hx => exact hB x (by unfold mem; rw [← e]; exact hx)
        · exact h x hx
      · exact h

theorem andWords_ok {B : Words} : ∀ {q : Nat} {A : Words} {x : Nat}, mem (andWords B q A) x = true →
    mem A x = true ∧ (x / 63 < q → mem B x = true)
  | 0, _, _, h => ⟨h, fun l => absurd l (Nat.not_lt_zero _)⟩
  | q + 1, A, x, h => by
    unfold andWords at h
    have ih := andWords_ok h
    split at ih
    · rename_i hq
      rw [mem_set] at ih
      by_cases e : q = x / 63
      · rw [if_pos e, Nat.testBit_and, Bool.and_eq_true] at ih
        exact ⟨by unfold mem; rw [← e, getD_eq hq]; exact ih.1.1, fun _ => by unfold mem; rw [← e]; exact ih.1.2⟩
      · rw [if_neg e] at ih
        exact ⟨ih.1, fun l => ih.2 (by omega)⟩
    · rename_i hq
      refine ⟨ih.1, fun l => ?_⟩
      have := mem_big ih.1
      exact ih.2 (by omega)

theorem Holds.zero {F f k} : Holds F f (mkArray k 0) := fun x hx => by
  unfold mem Array.getD at hx
  split at hx
  · rename_i l
    have : ((mkArray k 0)[x / 63]).testBit (x % 63) = true := hx
    rw [Array.getElem_mkArray, Nat.zero_testBit] at this; cases this
  · rw [Nat.zero_testBit] at hx; cases hx

theorem Holds.mono {F} {f g : Assign → Bool} {A} (h : Holds F g A) (e : ∀ σ, f σ = true → g σ = true) : Holds F f A :=
  fun x hx c hc σ hs => h x hx c hc σ (e σ hs)

def OccOk (F : Cnf) (l : Lit) : Occ → Prop
  | .few ws => Few F l.eval ws
  | .many w => Holds F l.eval w

def OccsOk (F : Cnf) (occ : Array Occ) : Prop := ∀ (l : Lit) o, occ[l.code]? = some o → OccOk F l o

def ClausesOk (F : Cnf) (S : Sem) (R : Table Fast) : Prop :=
  ∀ (i : Nat) (f : Fast), R.Has i f → Holds F (S i) f.clauses

theorem getD_some {α} {a : Array α} {i : Nat} {d x : α} (h : a.getD i d = x) : a[i]? = some x ∨ d = x := by
  unfold Array.getD at h
  split at h
  · rename_i l; exact .inl (by rw [Array.getElem?_eq_getElem _ _ l]; exact congrArg some h)
  · exact .inr h

theorem kids_ok {F : Cnf} {S : Sem} {R : Table Fast} (hR : ClausesOk F S R) {f : Assign → Bool} :
    ∀ {a : Arc} {A : Option Words}, (∀ σ, f σ = true → Arc.eval S σ a = true) → (∀ B, A = some B → Holds F f B) →
      ∀ B, kids R a A = some B → Holds F f B
  | [], _, _, h => h
  | x :: a, A, hf, h => by
    have h1 : ∀ σ, f σ = true → x.eval S σ = true := fun σ e => List.all_eq_true.mp (hf σ e) x (List.mem_cons_self _ _)
    have h2 : ∀ σ, f σ = true → Arc.eval S σ a = true := fun σ e =>
      List.all_eq_true.mpr fun y hy => List.all_eq_true.mp (hf σ e) y (List.mem_cons_of_mem _ hy)
    cases x with
    | free v => exact kids_ok (a := a) hR h2 h
    | lit l => exact kids_ok (a := a) hR h2 h
    | node j =>
      refine kids_ok (a := a) hR h2 ?_
      split
      · rename_i g e
        have hg : Holds F f g.clauses := (hR j g (Table.find_has e)).mono h1
        cases A with
        | none => intro B e; cases e; exact hg
        | some A => intro B e; cases e; exact orWords_ok hg (h A rfl)
      · exact h

theorem lits_ok {F : Cnf} {S : Sem} {occ : Array Occ} (ho : OccsOk F occ) {f : Assign → Bool} :
    ∀ {a : Arc} {A : Words}, (∀ σ, f σ = true → Arc.eval S σ a = true) → Holds F f A → Holds F f (lits occ a A)
  | [], _, _, h => h
  | x :: a, A, hf, h => by
    have h1 : ∀ σ, f σ = true → x.eval S σ = true := fun σ e => List.all_eq_true.mp (hf σ e) x (List.mem_cons_self _ _)
    have h2 : ∀ σ, f σ = true → Arc.eval S σ a = true := fun σ e =>
      List.all_eq_true.mpr fun y hy => List.all_eq_true.mp (hf σ e) y (List.mem_cons_of_mem _ hy)
    cases x with
    | free v => exact lits_ok (a := a) ho h2 h
    | node j => exact lits_ok (a := a) ho h2 h
    | lit l =>
      refine lits_ok (a := a) ho h2 ?_
      split
      · rename_i ws e
        rcases getD_some e with e | e
        · exact addWords_ok (fun t x hx hb c hc σ hs => ho l _ e t x hx hb c hc σ (h1 σ hs)) h
        · cases e; exact h
      · rename_i w e
        rcases getD_some e with e | e
        · exact orWords_ok (Holds.mono (ho l _ e) h1) h
        · cases e

theorem arcClauses_ok {F : Cnf} {S : Sem} {occ : Array Occ} {R : Table Fast} {k : Nat} (ho : OccsOk F occ) (hR : ClausesOk F S R)
    (a : Arc) : Holds F (fun σ => Arc.eval S σ a) (arcClauses occ R k a) := by
  unfold arcClauses
  refine lits_ok (S := S) ho (fun _ e => e) ?_
  split
  · rename_i B e; exact kids_ok hR (fun _ e => e) (fun _ e => by cases e) B e
  · exact Holds.zero

theorem nodeClauses_ok {F : Cnf} {S : Sem} {occ : Array Occ} {R : Table Fast} {k : Nat} (ho : OccsOk F occ) (hR : ClausesOk F S R) :
    ∀ nd : Node, Holds F (fun σ => Node.eval S σ nd) (nodeClauses occ R k nd)
  | [] => fun x hx => absurd (mem_big hx) (Nat.not_lt_zero _)
  | [a] => (arcClauses_ok ho hR a).mono fun σ e => by simpa [Node.eval] using e
  | a :: b :: n => by
    intro x hx c hc σ hs
    have hx := andWords_ok (B := nodeClauses occ R k (b :: n)) hx
    have hs : (Arc.eval S σ a || Node.eval S σ (b :: n)) = true := hs
    rw [Bool.or_eq_true] at hs
    cases hs with
    | inl hs => exact arcClauses_ok ho hR a x hx.1 c hc σ hs
    | inr hs => exact nodeClauses_ok ho hR (b :: n) x (hx.2 (mem_big hx.1)) c hc σ hs

/-! The clauses of each literal -/

def ListOk (F : Cnf) (l : Lit) (ws : List (Nat × Nat)) : Prop :=
  ∀ p ∈ ws, ∀ x, x / 63 = p.1 → p.2.testBit (x % 63) = true → ∀ c, F[x]? = some c → ∀ σ, l.eval σ = true → Clause.eval c σ = true

def ListsOk (F : Cnf) (t : Array (List (Nat × Nat))) : Prop := ∀ (l : Lit) ws, t[l.code]? = some ws → ListOk F l ws

theorem note_ok {F : Cnf} {x : Nat} {l : Lit} {c : Clause} (hc : F[x]? = some c) (hl : l ∈ c) :
    ∀ {ws : List (Nat × Nat)}, ListOk F l ws → ListOk F l (note x ws) := by
  have new : ∀ y, y / 63 = x / 63 → (1 <<< (x % 63)).testBit (y % 63) = true → ∀ d, F[y]? = some d → ∀ σ, l.eval σ = true →
      Clause.eval d σ = true := fun y e b d hd σ hs => by
    have := same_var e.symm ((one_bit _ _).mp b).symm
    rw [this, hc] at hd
    cases hd
    exact Clause.eval_of_mem hl hs
  intro ws h
  cases ws with
  | nil => intro p hp; rw [List.mem_singleton.mp hp]; exact new
  | cons w ws =>
    obtain ⟨q, b⟩ := w
    show ListOk F l (if q = x / 63 then (q, b ||| 1 <<< (x % 63)) :: ws else (x / 63, 1 <<< (x % 63)) :: (q, b) :: ws)
    split
    · rename_i e
      intro p hp
      cases List.mem_cons.mp hp with
      | inr m => exact h p (List.mem_cons_of_mem _ m)
      | inl m =>
        subst m
        intro y hy hb
        have hb : (b ||| 1 <<< (x % 63)).testBit (y % 63) = true := hb
        rw [Nat.testBit_or, Bool.or_eq_true] at hb
        exact hb.elim (h (q, b) (List.mem_cons_self _ _) y hy) (new y (hy.trans e))
    · intro p hp
      cases List.mem_cons.mp hp with
      | inr m => exact h p m
      | inl m => subst m; exact new

theorem noteClause_ok {F : Cnf} {x : Nat} {c : Clause} (hc : F[x]? = some c) : ∀ {d : Clause} {t : Array (List (Nat × Nat))},
    (∀ l ∈ d, l ∈ c) → ListsOk F t → ListsOk F (noteClause x d t)
  | [], _, _, h => h
  | l :: d, t, hd, h => by
    unfold noteClause
    refine noteClause_ok hc (fun m hm => hd m (List.mem_cons_of_mem _ hm)) ?_
    split
    · rename_i hi
      intro m ws hw
      by_cases e : l.code = m.code
      · have : l = m := Lit.code_inj e
        subst this
        rw [Array.getElem?_set_eq] at hw
        cases hw
        exact note_ok hc (hd l (List.mem_cons_self _ _)) (h l _ (Array.getElem?_eq_getElem _ _ hi))
      · rw [Array.getElem?_set_ne t ⟨l.code, hi⟩ _ e] at hw
        exact h m ws hw
    · exact h

theorem noteAll_ok {F : Cnf} : ∀ {G : Cnf} {x : Nat} {t}, (∀ i, G[i]? = F[x + i]?) → ListsOk F t → ListsOk F (noteAll x G t)
  | [], _, _, _, h => h
  | c :: G, x, t, hg, h => by
    unfold noteAll
    refine noteAll_ok (fun i => ?_) (noteClause_ok (c := c) ?_ (fun _ h => h) h)
    · have := hg (i + 1)
      rw [show x + 1 + i = x + (i + 1) by omega, ← this]; simp
    · have := hg 0
      rw [Nat.add_zero] at this; rw [← this]; simp

theorem getD_push {A : Array Nat} (x i : Nat) : (A.push x).getD i 0 = if i = A.size then x else A.getD i 0 := by
  have key : ∀ (B : Array Nat), B.getD i 0 = (B[i]?).getD 0 := fun B => by
    unfold Array.getD
    split
    · rename_i h; rw [Array.getElem?_eq_getElem _ _ h]; rfl
    · rename_i h; rw [Array.getElem?_len_le B (Nat.le_of_not_lt h)]; rfl
  rw [key, key, Array.get?_push]
  split <;> rfl

theorem flat_ok {F : Cnf} {l : Lit} : ∀ {ws : List (Nat × Nat)} {A : Array Nat}, ListOk F l ws → Few F l.eval A → A.size % 2 = 0 →
    Few F l.eval (flat ws A)
  | [], _, _, h, _ => h
  | (q, b) :: ws, A, hw, h, even => by
    unfold flat
    refine flat_ok (fun p hp => hw p (List.mem_cons_of_mem _ hp)) (fun t x hx hb => ?_) (by rw [Array.size_push, Array.size_push]; omega)
    rw [getD_push, getD_push, Array.size_push] at hx hb
    by_cases e : 2 * t = A.size
    · rw [if_neg (by omega), if_pos e] at hx
      rw [if_pos (by omega)] at hb
      exact hw (q, b) (List.mem_cons_self _ _) x hx hb
    · rw [if_neg (by omega), if_neg e] at hx
      rw [if_neg (by omega), if_neg (by omega)] at hb
      exact h t x hx hb

theorem Few.empty {F f} : Few F f #[] := fun t x _ hb => by
  have : (#[] : Array Nat).getD (2 * t + 1) 0 = 0 := rfl
  rw [this, Nat.zero_testBit] at hb; cases hb

theorem pack_ok {F l k ws} (h : ListOk F l ws) : OccOk F l (pack k ws) := by
  have := flat_ok h Few.empty rfl
  unfold pack
  dsimp only
  split
  · exact this
  · exact addWords_ok this Holds.zero

theorem occurrences_ok (n : Nat) (F : Cnf) : OccsOk F (occurrences n F) := by
  have hl : ListsOk F (noteAll 0 F (mkArray (2 * n + 2) [])) := noteAll_ok (fun i => by rw [Nat.zero_add]) fun l ws hw => by
    have hlt := lt_of_get hw
    rw [Array.getElem?_eq_getElem _ _ hlt, Array.getElem_mkArray] at hw
    cases hw; intro p hp; cases hp
  intro l o ho
  unfold occurrences at ho
  have hlt := lt_of_get ho
  rw [Array.getElem?_eq_getElem _ _ hlt, Array.getElem_map] at ho
  cases ho
  rw [Array.size_map] at hlt
  exact pack_ok (hl l _ (Array.getElem?_eq_getElem _ _ hlt))

/-! What is kept fits the nodes so far, `ns`, which are only in the theorems -/

theorem checkNodes_size {O} : ∀ {ns : List Node} {infos r : Array Stored}, checkNodes O ns infos = some r → r.size = infos.size + ns.length
  | [], _, _, e => by cases e; rfl
  | n :: ns, infos, r, e => by
    unfold checkNodes at e
    split at e
    · have := checkNodes_size e
      rw [Array.size_push] at this
      rw [this, List.length_cons]; omega
    · cases e

theorem semFrom_snoc (nd : Node) : ∀ (ns : List Node) (k : Nat) (S : Sem),
    semFrom (ns ++ [nd]) k S = (semFrom ns k S).set (k + ns.length) fun σ => Node.eval (semFrom ns k S) σ nd
  | [], _, _ => rfl
  | n :: ns, k, S => by
    show semFrom (ns ++ [nd]) (k + 1) _ = _
    rw [semFrom_snoc nd ns, List.length_cons, show k + 1 + ns.length = k + (ns.length + 1) by omega]; rfl

theorem get_append {α} : ∀ {l m : List α} {i : Nat} {x : α}, l[i]? = some x → (l ++ m)[i]? = some x
  | [], _, _, _, h => by simp at h
  | y :: l, m, 0, x, h => by simpa using h
  | y :: l, m, i + 1, x, h => by
    have h : l[i]? = some x := by simpa using h
    have := get_append (m := m) h
    simp [this]

theorem get_snoc {α} : ∀ (l : List α) (x : α), (l ++ [x])[l.length]? = some x
  | [], _ => rfl
  | y :: l, x => by have := get_snoc l x; simpa using this

theorem look_set {g : Ring} {k i : Nat} {nd n : Flat} (e : look (g.setD (k % g.size) (some (k, nd))) i = some n) :
    look g i = some n ∨ i = k ∧ n = nd := by
  by_cases hk : k % g.size < g.size
  · have hs : g.setD (k % g.size) (some (k, nd)) = g.set ⟨_, hk⟩ (some (k, nd)) := dif_pos hk
    rw [hs] at e
    unfold look at e ⊢
    rw [Array.size_set] at e
    by_cases q : k % g.size = i % g.size
    · rw [← q, Array.getElem?_set_eq g ⟨_, hk⟩] at e
      dsimp only at e
      split at e
      · rename_i h; cases e; exact .inr ⟨h.symm, rfl⟩
      · cases e
    · rw [Array.getElem?_set_ne g ⟨_, hk⟩ _ q] at e; exact .inl e
  · have hs : g.setD (k % g.size) (some (k, nd)) = g := dif_neg hk
    rw [hs] at e; exact .inl e

/-! Weights -/

theorem weighNodes_size {w : Weights} {P : Nat → Bool} : ∀ {ns : List Node} {v : Array Gauss}, (weighNodes w P ns v).size = v.size + ns.length
  | [], _ => rfl
  | n :: ns, v => by
    show (weighNodes w P ns _).size = _
    rw [weighNodes_size, Array.size_push, List.length_cons]; omega

theorem weighNodes_snoc {w : Weights} {P : Nat → Bool} (nd : Node) : ∀ {ns : List Node} {v : Array Gauss},
    weighNodes w P (ns ++ [nd]) v = (weighNodes w P ns v).push (weighNode w P (weighNodes w P ns v) nd)
  | [], _ => rfl
  | n :: ns, v => weighNodes_snoc nd (ns := ns)

def WeightsOk (R : Table Fast) (v : Array Gauss) : Prop := ∀ (i : Nat) (f : Fast), R.Has i f → v[i]? = some f.weight

theorem itemWeight_ok {w P R v} (h : WeightsOk R v) {x : Item} {z : Gauss} (e : itemWeight w P R x = some z) : weighItem w P v x = z := by
  cases x with
  | lit l => exact Option.some.inj e
  | free y => exact Option.some.inj e
  | node i =>
    obtain ⟨f, hf, rfl⟩ := Option.map_eq_some'.mp e
    show v.getD i .zero = _
    rw [Array.getD_eq_get?, h i f (Table.find_has hf)]; rfl

theorem arcWeight_ok {w P R v} (h : WeightsOk R v) : ∀ {a : Arc} {c z : Gauss}, arcWeight w P R a c = some z → weighArc w P v a c = z
  | [], _, _, e => Option.some.inj e
  | x :: a, c, z, e => by
    unfold arcWeight at e
    split at e
    · rename_i y hy
      show weighArc w P v a (weighItem w P v x * c) = z
      rw [itemWeight_ok h hy]; exact arcWeight_ok h e
    · cases e

theorem nodeWeight_ok {w P R v} (h : WeightsOk R v) : ∀ {n : Node} {z : Gauss}, nodeWeight w P R n = some z → weighNode w P v n = z
  | [], _, e => Option.some.inj e
  | a :: n, z, e => by
    unfold nodeWeight at e
    split at e
    · rename_i x y hx hy
      show weighArc w P v a .one + weighNode w P v n = z
      rw [arcWeight_ok h hx, nodeWeight_ok h hy]; exact Option.some.inj e
    · cases e

/-! The state -/

structure Fits (c : Conf) (ns : List Node) (s : State) : Prop where
  count : s.count = ns.length
  known : ∃ infos, checkNodes c.O ns #[] = some infos ∧ AllSame s.known infos
  clauses : ClausesOk c.F (sem ns) s.known
  weights : ∀ w, c.w = some w → WeightsOk s.known (weighNodes w c.O ns #[])
  ring : ∀ i nd, look s.ring i = some nd → (ns.map (dropNode c.P))[i]? = some nd.node

def start (recent : Nat) : State := ⟨0, .empty, mkArray recent none, none⟩

theorem Fits.start (c : Conf) (k : Nat) : Fits c [] (start k) where
  count := rfl
  known := ⟨#[], rfl, AllSame.empty⟩
  clauses := fun _ _ e => (Table.empty_has e).elim
  weights := fun _ _ _ _ e => (Table.empty_has e).elim
  ring := fun i nd e => by
    unfold look at e
    split at e
    · rename_i h
      have h : (mkArray k (none : Option (Nat × Flat)))[i % (mkArray k (none : Option (Nat × Flat))).size]? = _ := h
      have hlt := lt_of_get h
      rw [Array.getElem?_eq_getElem _ _ hlt, Array.getElem_mkArray] at h
      cases h
    · cases e

theorem Fits.delete {c ns m g r} (i : Nat) : ∀ k {R}, Fits c ns ⟨m, R, g, r⟩ → Fits c ns ⟨m, deleteAll i k R, g, r⟩
  | 0, _, h => h
  | k + 1, R, h => Fits.delete i k (R := R.erase (i + k)) ⟨h.count, by obtain ⟨infos, a, b⟩ := h.known; exact ⟨infos, a, b.erase _⟩,
      fun j f e => h.clauses j f (Table.erase_has e), fun w hw j f e => h.weights w hw j f (Table.erase_has e), h.ring⟩

theorem known_ok {w O occ R k m nd f} (h : Stream.known w O occ R k m nd = some f) : ∃ f', node O R k nd = some f' ∧ f.vars = f'.vars ∧
    f.count = f'.count ∧ f.clauses = nodeClauses occ R m nd ∧ ∀ w', w = some w' → nodeWeight w' O R nd = some f.weight := by
  unfold Stream.known at h
  split at h
  · cases h
  · rename_i f' hn
    split at h
    · cases h; exact ⟨f', hn, rfl, rfl, rfl, fun _ e => nomatch e⟩
    · rename_i w
      split at h
      · cases h
      · rename_i z hz
        cases h; exact ⟨f', hn, rfl, rfl, rfl, fun w' e => by cases e; exact hz⟩

theorem Fits.push {c ns R g r k m q f} {N : Flat} (ho : OccsOk c.F c.occ) (h : Fits c ns ⟨q, R, g, r⟩) (hf : knownF c.w c.O c.occ R k m N = some f) :
    Fits c (ns ++ [N.node]) ⟨q + 1, R.add q f, g.setD (q % g.size) (some (q, N.dropF c.P)), r⟩ := by
  rw [knownF_eq] at hf
  generalize hN : N.node = nd at hf ⊢
  obtain ⟨infos, hi, same⟩ := h.known
  have hq : q = ns.length := h.count
  have size : q = infos.size := by
    have := checkNodes_size hi
    rw [hq, this]; exact (Nat.zero_add _).symm
  obtain ⟨f', hn, hv, hc, hcl, hw⟩ := known_ok hf
  obtain ⟨_, p, hp, s⟩ := node_ok same hn
  have hsem : sem (ns ++ [nd]) = (sem ns).set q fun σ => Node.eval (sem ns) σ nd := by
    unfold sem; rw [semFrom_snoc, Nat.zero_add, hq]
  refine ⟨?_, ⟨infos.push (Info.store p), ?_, ?_⟩, fun i f' e => ?_, fun w e i f' e' => ?_, fun i n e => ?_⟩
  · show q + 1 = _; rw [hq, List.length_append]; rfl
  · rw [checkNodes_append, hi]
    show checkNodes c.O [nd] infos = _
    unfold checkNodes; rw [hp]; rfl
  · show AllSame (R.add q f) _
    rw [size]; exact same.push ⟨hc.trans s.count, s.asc, fun v => by rw [hv]; exact s.mem v⟩
  · rw [hsem]
    rcases Table.add_has e with ⟨rfl, rfl⟩ | e
    · rw [Sem.set_self, hcl]; exact nodeClauses_ok ho h.clauses nd
    · obtain ⟨_, l, _⟩ := same i f' e
      rw [Sem.set_other (by rw [size]; exact Nat.ne_of_lt (lt_of_get l))]; exact h.clauses i f' e
  · have wsize : (weighNodes w c.O ns #[]).size = q := by rw [weighNodes_size, hq]; exact Nat.zero_add _
    rw [weighNodes_snoc, Array.get?_push, wsize]
    rcases Table.add_has e' with ⟨rfl, rfl⟩ | e'
    · rw [if_pos rfl, nodeWeight_ok (h.weights w e) (hw w e)]
    · have := h.weights w e i f' e'
      rw [if_neg (by rw [← wsize]; exact Nat.ne_of_lt (lt_of_get this))]; exact this
  · rcases look_set (g := g) e with e | ⟨rfl, rfl⟩
    · rw [List.map_append]; exact get_append (h.ring i n e)
    · rw [Flat.dropF_eq, hN, List.map_append, hq, ← List.length_map ns (dropNode c.P)]; exact get_snoc _ _

theorem feed_ok {c : Conf} (ho : OccsOk c.F c.occ) {upTo : Nat} : ∀ {ps ps' : List Piece} {s s' : State}, feed c upTo ps s = .ok (ps', s') →
    (∀ x, s.root = some x → s'.root = some x) ∧ ∀ ns, Fits c ns s → ∃ more, Fits c (ns ++ more) s'
  | [], _, _, _, e => by cases e; exact ⟨fun _ h => h, fun ns h => ⟨[], by rw [List.append_nil]; exact h⟩⟩
  | .delete i k :: ps, _, ⟨m, R, g, r⟩, _, e => by
    unfold feed at e
    have := feed_ok ho e
    exact ⟨this.1, fun ns h => this.2 ns (Fits.delete i _ h)⟩
  | .root i :: ps, _, ⟨m, R, g, r⟩, _, e => by
    unfold feed at e
    split at e
    · have := feed_ok ho e
      refine ⟨fun _ h => ?_, fun ns h => this.2 ns ⟨h.count, h.known, h.clauses, h.weights, h.ring⟩⟩
      cases h
    · cases e
  | .node nd :: ps, _, ⟨m, R, g, r⟩, _, e => by
    unfold feed at e
    split at e
    · cases e; exact ⟨fun _ h => h, fun ns h => ⟨[], by rw [List.append_nil]; exact h⟩⟩
    · split at e
      · cases e
      · rename_i f hf
        have := feed_ok ho e
        refine ⟨this.1, fun ns h => ?_⟩
        obtain ⟨more, hm⟩ := this.2 _ (h.push ho hf)
        exact ⟨nd.node :: more, by rw [List.append_assoc] at hm; exact hm⟩

theorem missing_ok {F : Cnf} {A : Words} {f : Assign → Bool} (h : Holds F f A) :
    ∀ {G : Cnf} {x : Nat}, (∀ i, G[i]? = F[x + i]?) → missing A G x = none → ∀ σ, f σ = true → ∀ c ∈ G, Clause.eval c σ = true
  | [], _, _, _, _, _, _, hc => by cases hc
  | d :: G, x, hg, e, σ, hs, c, hc => by
    unfold missing at e
    split at e
    · rename_i ok
      rw [Bool.or_eq_true] at ok
      cases List.mem_cons.mp hc with
      | inl hc =>
        subst hc
        refine ok.elim (fun hx => h x hx c ?_ σ hs) (fun ht => tautology_ok ht σ)
        have := hg 0
        rw [Nat.add_zero] at this; rw [← this]; simp
      | inr hc =>
        refine missing_ok h (fun i => ?_) e σ hs c hc
        have := hg (i + 1)
        rw [show x + 1 + i = x + (i + 1) by omega, ← this]; simp
    · cases e

/-- What is shown of the circuit `ns`. -/
def Ends (c : Conf) (ns : List Node) (r : Found) : Prop :=
  Reverse c.n c.O c.F ns r.root r.count ∧ ∀ w, c.w = some w → weigh w c.O ns r.root = r.weight

theorem finish_ok {c : Conf} {s : State} {r : Found} (e : finish c s = .ok r) :
    s.root = some r.root ∧ ∀ ns, Fits c ns s → Ends c ns r := by
  unfold finish at e
  split at e
  · cases e
  · rename_i x hx
    split at e
    · cases e
    · rename_i f hr
      split at e
      · rename_i hf
        split at e
        · rename_i ha
          cases e
          refine ⟨hx, fun ns h => ?_⟩
          have hr := Table.find_has hr
          obtain ⟨infos, hi, same⟩ := h.known
          obtain ⟨st, hs, sm⟩ := same x f hr
          have g := full_ok sm hf
          refine ⟨⟨⟨infos, st, hi, hs, sm.count.symm, g.1, g.2⟩, fun σ e => List.all_eq_true.mpr
            (missing_ok (h.clauses x f hr) (fun i => by rw [Nat.zero_add]) ha σ e)⟩, fun w hw => ?_⟩
          show (weighNodes w c.O ns #[]).getD x .zero = _
          rw [Array.getD_eq_get?, h.weights w hw x f hr]; rfl
        · cases e
      · cases e

/-! ### Side by side -/

theorem Fits.more {c ns s more} (h : Fits c ns s) : ∀ i nd, look s.ring i = some nd → ((ns ++ more).map (dropNode c.P))[i]? = some nd.node :=
  fun i nd e => by rw [List.map_append]; exact get_append (h.ring i nd e)

/-- `s` is enough to show `r`, if the rest of the circuit is fine. -/
def Rests (c : Conf) (s : State) (r : Found) : Prop :=
  (∀ x, s.root = some x → r.root = x) ∧ ∀ ns, Fits c ns s → ∃ more, Ends c (ns ++ more) r

/-- The same with the steps `ss` and what follows them. -/
def Goes (c : Conf) (s : State) (ss : List Step) (db : Live) (m : Marks) (r : Found) : Prop :=
  (∀ x, s.root = some x → r.root = x) ∧ ∀ ns, Fits c ns s → ∃ more t, Ends c (ns ++ more) r ∧
    runSteps c.n (fun i => ((ns ++ more).map (dropNode c.P))[i]?) (some r.root) (ss ++ t) db m = true

theorem Rests.feed {c : Conf} (ho : OccsOk c.F c.occ) {upTo ps ps' s s' r} (e : feed c upTo ps s = .ok (ps', s')) (h : Rests c s' r) :
    Rests c s r := ⟨fun x hx => h.1 x ((feed_ok ho e).1 x hx), fun ns f => by
  obtain ⟨m1, f1⟩ := (feed_ok ho e).2 ns f
  obtain ⟨m2, f2⟩ := h.2 _ f1
  exact ⟨m1 ++ m2, by rw [List.append_assoc] at f2; exact f2⟩⟩

theorem Goes.feed {c : Conf} (ho : OccsOk c.F c.occ) {upTo ps ps' s s' ss db m r} (e : feed c upTo ps s = .ok (ps', s'))
    (h : Goes c s' ss db m r) : Goes c s ss db m r := ⟨fun x hx => h.1 x ((feed_ok ho e).1 x hx), fun ns f => by
  obtain ⟨m1, f1⟩ := (feed_ok ho e).2 ns f
  obtain ⟨m2, t, h1, h2⟩ := h.2 _ f1
  exact ⟨m1 ++ m2, t, by rw [List.append_assoc] at h1; exact h1, by rw [List.append_assoc] at h2; exact h2⟩⟩

theorem Goes.steps {c s j ss db m rest db' m' r} (e : someSteps c.n (look s.ring) s.root j ss db m = .inr (rest, db', m'))
    (h : Goes c s rest db' m' r) : Goes c s ss db m r := ⟨h.1, fun ns f => by
  obtain ⟨more, t, h1, h2⟩ := h.2 ns f
  exact ⟨more, t, h1, someSteps_more f.more (fun x hx => congrArg some (h.1 x hx)) _ ss db m (by rw [e]; exact h2)⟩⟩

theorem Goes.last {c s j ss db m r} (e : someSteps c.n (look s.ring) s.root j ss db m = .inl none)
    (h : Rests c s r) : Goes c s ss db m r := ⟨h.1, fun ns f => by
  obtain ⟨more, h1⟩ := h.2 ns f
  exact ⟨more, [], h1, someSteps_more f.more (fun x hx => congrArg some (h.1 x hx)) _ ss db m (by rw [e]; rfl)⟩⟩

theorem Rests.last {c s r} (e : finish c s = .ok r) : Rests c s r :=
  ⟨fun x hx => by rw [(finish_ok e).1] at hx; exact Option.some.inj hx, fun ns f => ⟨[], by rw [List.append_nil]; exact (finish_ok e).2 ns f⟩⟩

/-- The rest of the circuit. `circ`: the next pieces, none at the end. `tell` gets the number of nodes. `back` makes the calls tail
calls: there can be one for each node. -/
partial def drain {Q : Found → Prop} (tell : Nat → IO Unit) (c : Conf) (ho : OccsOk c.F c.occ) (circ : IO (List Piece)) (ps : List Piece)
    (s : State) (back : ∀ r, Rests c s r → Q r) : IO { r : Except String Found // ∀ x, r = .ok x → Q x } := do
  tell s.count
  match h : feed c (s.count + 4096) ps s with
  | .error e => return ⟨.error e, fun _ e => nomatch e⟩
  | .ok (ps', s') =>
    let back' : ∀ r, Rests c s' r → Q r := fun r g => back r (g.feed ho h)
    if ps'.isEmpty then
      let new ← circ
      if new.isEmpty then return ⟨finish c s', fun r e => back' r (.last e)⟩
      drain tell c ho circ new s' back'
    else drain tell c ho circ ps' s' back'

/-- The node that the first step waits for: the root comes after all of them. -/
def need (size : Nat) : List Step → Nat
  | .define _ i _ :: _ => i
  | _ => size + 4096

def tooFew : List Step → String
  | .define id i _ :: _ => s!"step {id}: the circuit has no node {i + 2}"
  | _ => "the circuit has no root"

/-- `ss`: steps that were read and not checked yet, and `ps` pieces of the circuit. -/
partial def loop {At : Type} {Q : Found → Prop} (tell : Nat → IO Unit) (c : Conf) (ho : OccsOk c.F c.occ) (circ : IO (List Piece))
    (src : Source At) (a : At) (ps : List Piece) (s : State) (ss : List Step) (db : Live) (m : Marks)
    (back : ∀ r, Goes c s ss db m r → Q r) : IO { r : Except String Found // ∀ x, r = .ok x → Q x } := do
  match ss with
  | [] =>
    tell s.count
    let (new, a) ← src.next a
    if new.isEmpty then return ⟨.error "the proof does not end in the empty clause", fun _ e => nomatch e⟩
    loop tell c ho circ src a ps s new db m fun r g => back r ⟨g.1, fun ns f =>
      let ⟨more, t, h1, h2⟩ := g.2 ns f; ⟨more, new ++ t, h1, h2⟩⟩
  | st :: sts =>
    let k := ready s.count s.root.isSome (st :: sts) 0
    if k = 0 then
      if ps.isEmpty then
        let new ← circ
        if new.isEmpty then return ⟨.error (tooFew (st :: sts)), fun _ e => nomatch e⟩
        loop tell c ho circ src a new s (st :: sts) db m back
      else
        match h : feed c (need s.count (st :: sts)) ps s with
        | .error e => return ⟨.error e, fun _ e => nomatch e⟩
        | .ok (ps', s') => loop tell c ho circ src a ps' s' (st :: sts) db m fun r g => back r (g.feed ho h)
    else
      match h : someSteps c.n (look s.ring) s.root k (st :: sts) db m with
      | .inl (some e) => return ⟨.error e, fun _ e => nomatch e⟩
      | .inl none => drain tell c ho circ ps s fun r g => back r (Goes.last h g)
      | .inr (rest, db', m') => loop tell c ho circ src a ps s rest db' m' fun r g => back r (g.steps h)

def recent : Nat := 1024

def conf (n : Nat) (P O : Nat → Bool) (F : Cnf) (w : Option Weights) : Conf := ⟨n, P, O, F, w, occurrences n F, F.length / 63 + 1⟩

def checkedIO {At : Type} (tell : Nat → IO Unit) (n : Nat) (P O : Nat → Bool) (F : Cnf) (w : Option Weights) (circ : IO (List Piece))
    (src : Source At) : IO { r : Except String Found // ∀ x, r = .ok x → ∃ ns, Checked n P O F ns x.root x.count ∧
      ∀ w', w = some w' → weigh w' O ns x.root = x.weight } := do
  match hF : inRange n F with
  | false => return ⟨.error "the CNF has a variable that is out of range", fun _ e => nomatch e⟩
  | true =>
    loop tell (conf n P O F w) (occurrences_ok n F) circ src src.start [] (start recent) [] (given F) (Marks.empty (2 * n + 2) 4096)
      fun _ g => let ⟨more, t, h1, h2⟩ := g.2 [] (Fits.start _ _); ⟨more, ⟨h1.1, hF, t, _, h2⟩, h1.2⟩

/-- Without a proof: the circuit has no other models than the CNF. -/
def reverseIO (tell : Nat → IO Unit) (n : Nat) (O : Nat → Bool) (F : Cnf) (circ : IO (List Piece)) :
    IO { r : Except String Found // ∀ x, r = .ok x → ∃ ns, Reverse n O F ns x.root x.count } :=
  drain tell (conf n O O F none) (occurrences_ok n F) circ [] (start recent) fun _ r =>
    let ⟨more, h⟩ := r.2 [] (Fits.start _ _); ⟨more, h.1⟩

end Stream
end Certify
