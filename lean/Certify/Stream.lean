-- SPDX-License-Identifier: MIT

/-
The whole check with the circuit and its proof read side by side: of a node, only what `Words.Fast` has is kept, until the
circuit says that nothing uses it any more, and its arcs only for the next few steps of the proof. The main theorem is
`loop`'s: if it accepts, then the nodes and steps that were read are `Checked`.
-/
import Certify.Progress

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
def kids (R : Array (Option Fast)) : Arc → Option Words → Option Words
  | [], A => A
  | .node j :: a, A => kids R a (match R.getD j none with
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

def arcClauses (occ : Array Occ) (R : Array (Option Fast)) (k : Nat) (a : Arc) : Words :=
  lits occ a (match kids R a none with | some A => A | none => mkArray k 0)

def nodeClauses (occ : Array Occ) (R : Array (Option Fast)) (k : Nat) : Node → Words
  | [] => #[]
  | [a] => arcClauses occ R k a
  | a :: b :: n =>
    let A := arcClauses occ R k a
    andWords (nodeClauses occ R k (b :: n)) A.size A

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

/-- What to keep of a node. Not inlined: `R` is changed right after it. -/
@[noinline] def known (O : Nat → Bool) (occ : Array Occ) (R : Array (Option Fast)) (k m : Nat) (nd : Node) : Option Fast :=
  match node O R k nd with
  | none => none
  | some f => some { f with clauses := nodeClauses occ R m nd }

/-- The last nodes, node `i` at `i % size`. -/
abbrev Ring := Array (Option (Nat × Node))

def look (g : Ring) (i : Nat) : Option Node :=
  match g[i % g.size]? with
  | some (some (j, nd)) => if j = i then some nd else none
  | _ => none

structure State where
  known : Array (Option Fast)
  ring : Ring

inductive Piece where
  | node (nd : Node)
  /-- The nodes from `i`, `k` of them, are not used any more. -/
  | delete (i k : Nat)

def deleteAll (i : Nat) : Nat → Array (Option Fast) → Array (Option Fast)
  | 0, R => R
  | k + 1, R => deleteAll i k (R.setD (i + k) none)

structure Conf where
  n : Nat
  P : Nat → Bool
  O : Nat → Bool
  F : Cnf
  occ : Array Occ
  words : Nat
  root : Nat

/-- Takes pieces until there are more than `upTo` nodes. The error is the number of the bad node. -/
def feed (c : Conf) (upTo : Nat) : List Piece → State → Except Nat (List Piece × State)
  | [], s => .ok ([], s)
  | .delete i k :: ps, ⟨R, g⟩ => feed c upTo ps ⟨deleteAll i k R, g⟩
  | .node nd :: ps, ⟨R, g⟩ =>
    if upTo < R.size then .ok (.node nd :: ps, ⟨R, g⟩) else
    match known c.O c.occ R (c.n / 63 + 1) c.words nd with
    | none => .error R.size
    | some f =>
      let i := R.size
      feed c upTo ps ⟨R.push (some f), g.setD (i % g.size) (some (i, dropNode c.P nd))⟩

def allClauses (A : Words) : Cnf → Nat → Bool
  | [], _ => true
  | c :: F, x => (mem A x || tautology c) && allClauses A F (x + 1)

/-- The count, if the root is fine. -/
def finish (c : Conf) (s : State) : Except String Nat :=
  match s.known[c.root]? with
  | some (some f) =>
    if full c.O c.n f.vars then
      if allClauses f.clauses c.F 0 then .ok f.count else .error "the circuit has a model that violates a clause of the CNF"
    else .error "the circuit does not have the variables of the CNF"
  | _ => .error "the circuit has no root"

/-- How many of the steps only need the first `size` nodes. -/
def ready (size : Nat) : List Step → Nat → Nat
  | .define _ i _ :: ss, k => if i < size then ready size ss (k + 1) else k
  | _ :: ss, k => ready size ss (k + 1)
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

def ClausesOk (F : Cnf) (S : Sem) (R : Array (Option Fast)) : Prop :=
  ∀ (i : Nat) (f : Fast), R[i]? = some (some f) → Holds F (S i) f.clauses

theorem getD_some {α} {a : Array α} {i : Nat} {d x : α} (h : a.getD i d = x) : a[i]? = some x ∨ d = x := by
  unfold Array.getD at h
  split at h
  · rename_i l; exact .inl (by rw [Array.getElem?_eq_getElem _ _ l]; exact congrArg some h)
  · exact .inr h

theorem kids_ok {F : Cnf} {S : Sem} {R : Array (Option Fast)} (hR : ClausesOk F S R) {f : Assign → Bool} :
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
        have hg : Holds F f g.clauses := by
          rcases getD_some e with e | e
          · exact (hR j g e).mono h1
          · cases e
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

theorem arcClauses_ok {F : Cnf} {S : Sem} {occ : Array Occ} {R : Array (Option Fast)} {k : Nat} (ho : OccsOk F occ) (hR : ClausesOk F S R)
    (a : Arc) : Holds F (fun σ => Arc.eval S σ a) (arcClauses occ R k a) := by
  unfold arcClauses
  refine lits_ok (S := S) ho (fun _ e => e) ?_
  split
  · rename_i B e; exact kids_ok hR (fun _ e => e) (fun _ e => by cases e) B e
  · exact Holds.zero

theorem nodeClauses_ok {F : Cnf} {S : Sem} {occ : Array Occ} {R : Array (Option Fast)} {k : Nat} (ho : OccsOk F occ) (hR : ClausesOk F S R) :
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

theorem look_set {g : Ring} {k i : Nat} {nd n : Node} (e : look (g.setD (k % g.size) (some (k, nd))) i = some n) :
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

structure Fits (c : Conf) (ns : List Node) (s : State) : Prop where
  known : ∃ infos, checkNodes c.O ns #[] = some infos ∧ AllSame s.known infos
  clauses : ClausesOk c.F (sem ns) s.known
  ring : ∀ i nd, look s.ring i = some nd → (ns.map (dropNode c.P))[i]? = some nd

theorem Fits.start (c : Conf) (k : Nat) : Fits c [] ⟨#[], mkArray k none⟩ where
  known := ⟨#[], rfl, .empty⟩
  clauses := fun i _ e => absurd (lt_of_get e) (Nat.not_lt_zero i)
  ring := fun i nd e => by
    unfold look at e
    split at e
    · rename_i h
      have hlt := lt_of_get h
      rw [Array.getElem?_eq_getElem _ _ hlt, Array.getElem_mkArray] at h
      cases h
    · cases e

theorem Fits.delete {c ns R g} (h : Fits c ns ⟨R, g⟩) (i : Nat) : ∀ k, Fits c ns ⟨deleteAll i k R, g⟩ := fun k => by
  induction k generalizing R with
  | zero => exact h
  | succ k ih =>
    refine ih (R := R.setD (i + k) none) ⟨?_, fun j f e => ?_, h.ring⟩
    · obtain ⟨infos, a, b⟩ := h.known; exact ⟨infos, a, b.clear _⟩
    · unfold Array.setD at e
      split at e
      · rename_i hk
        by_cases q : i + k = j
        · subst q; rw [Array.getElem?_set_eq] at e; cases e
        · rw [Array.getElem?_set_ne R ⟨i + k, hk⟩ _ q] at e; exact h.clauses j f e
      · exact h.clauses j f e

theorem Fits.push {c ns R g k m nd f} (ho : OccsOk c.F c.occ) (h : Fits c ns ⟨R, g⟩) (hf : Stream.known c.O c.occ R k m nd = some f) :
    Fits c (ns ++ [nd]) ⟨R.push (some f), g.setD (R.size % g.size) (some (R.size, dropNode c.P nd))⟩ := by
  obtain ⟨infos, hi, same⟩ := h.known
  have size : R.size = ns.length := by
    have := checkNodes_size hi
    rw [same.1, this]; exact Nat.zero_add _
  unfold Stream.known at hf
  split at hf
  · cases hf
  · rename_i f' hn
    cases hf
    obtain ⟨_, p, hp, s⟩ := node_ok same hn
    have hsem : sem (ns ++ [nd]) = (sem ns).set R.size fun σ => Node.eval (sem ns) σ nd := by
      unfold sem; rw [semFrom_snoc, Nat.zero_add, size]
    refine ⟨⟨infos.push (Info.store p), ?_, same.push ⟨s.count, s.asc, s.mem⟩⟩, fun i f e => ?_, fun i n e => ?_⟩
    · rw [checkNodes_append, hi]
      show checkNodes c.O [nd] infos = _
      unfold checkNodes; rw [hp]; rfl
    · have e : (R.push _)[i]? = some (some f) := e
      rw [Array.get?_push] at e
      rw [hsem]
      by_cases q : i = R.size
      · rw [if_pos q] at e
        cases e
        rw [q, Sem.set_self]; exact nodeClauses_ok ho h.clauses nd
      · rw [if_neg q] at e
        rw [Sem.set_other q]; exact h.clauses i f e
    · rcases look_set (g := g) e with e | ⟨rfl, rfl⟩
      · rw [List.map_append]; exact get_append (h.ring i n e)
      · rw [List.map_append, size, ← List.length_map ns (dropNode c.P)]; exact get_snoc _ _

theorem feed_ok {c : Conf} (ho : OccsOk c.F c.occ) {upTo : Nat} : ∀ {ps ps' : List Piece} {s s' : State} {ns : List Node}, Fits c ns s →
    feed c upTo ps s = .ok (ps', s') → ∃ more, Fits c (ns ++ more) s'
  | [], _, _, _, ns, h, e => by cases e; exact ⟨[], by rw [List.append_nil]; exact h⟩
  | .delete i k :: ps, _, ⟨R, g⟩, _, ns, h, e => by unfold feed at e; exact feed_ok ho (h.delete i k) e
  | .node nd :: ps, _, ⟨R, g⟩, _, ns, h, e => by
    unfold feed at e
    split at e
    · cases e; exact ⟨[], by rw [List.append_nil]; exact h⟩
    · split at e
      · cases e
      · rename_i f hf
        obtain ⟨more, hm⟩ := feed_ok ho (h.push ho hf) e
        exact ⟨nd :: more, by rw [List.append_assoc] at hm; exact hm⟩

theorem allClauses_ok {F : Cnf} {A : Words} {f : Assign → Bool} (h : Holds F f A) :
    ∀ {G : Cnf} {x : Nat}, (∀ i, G[i]? = F[x + i]?) → allClauses A G x = true → ∀ σ, f σ = true → ∀ c ∈ G, Clause.eval c σ = true
  | [], _, _, _, _, _, _, hc => by cases hc
  | d :: G, x, hg, e, σ, hs, c, hc => by
    unfold allClauses at e
    rw [Bool.and_eq_true, Bool.or_eq_true] at e
    cases List.mem_cons.mp hc with
    | inl hc =>
      subst hc
      refine e.1.elim (fun hx => h x hx c ?_ σ hs) (fun ht => tautology_ok ht σ)
      have := hg 0
      rw [Nat.add_zero] at this; rw [← this]; simp
    | inr hc =>
      refine allClauses_ok h (fun i => ?_) e.2 σ hs c hc
      have := hg (i + 1)
      rw [show x + 1 + i = x + (i + 1) by omega, ← this]; simp

theorem finish_ok {c : Conf} {ns : List Node} {s : State} {k : Nat} (h : Fits c ns s) (e : finish c s = .ok k) :
    Reverse c.n c.O c.F ns c.root k := by
  unfold finish at e
  split at e
  · rename_i f hr
    split at e
    · rename_i hf
      split at e
      · rename_i ha
        cases e
        obtain ⟨infos, hi, same⟩ := h.known
        obtain ⟨st, hs, sm⟩ := same.2 c.root f hr
        have g := full_ok sm hf
        exact ⟨⟨infos, st, hi, hs, sm.count.symm, g.1, g.2⟩, fun σ e => List.all_eq_true.mpr
          (allClauses_ok (h.clauses c.root f hr) (fun i => by rw [Nat.zero_add]) ha σ e)⟩
      · cases e
    · cases e
  · cases e

/-! ### Side by side -/

theorem Fits.more {c ns s more} (h : Fits c ns s) : ∀ i nd, look s.ring i = some nd → ((ns ++ more).map (dropNode c.P))[i]? = some nd :=
  fun i nd e => by rw [List.map_append]; exact get_append (h.ring i nd e)

def badNode (i : Nat) : String := s!"node {i + 2} is wrong"

/-- `s` is enough to show the count `k`, if the rest of the circuit is fine. -/
def Rests (c : Conf) (s : State) (k : Nat) : Prop := ∀ ns, Fits c ns s → ∃ more, Reverse c.n c.O c.F (ns ++ more) c.root k

/-- The same with the steps `ss` and what follows them. -/
def Goes (c : Conf) (s : State) (ss : List Step) (db : Db) (m : Marks) (k : Nat) : Prop :=
  ∀ ns, Fits c ns s → ∃ more t, Reverse c.n c.O c.F (ns ++ more) c.root k ∧
    runSteps c.n (fun i => ((ns ++ more).map (dropNode c.P))[i]?) (some c.root) (ss ++ t) db m = true

theorem Rests.feed {c : Conf} (ho : OccsOk c.F c.occ) {upTo ps ps' s s' k} (e : feed c upTo ps s = .ok (ps', s')) (h : Rests c s' k) :
    Rests c s k := fun ns f => by
  obtain ⟨m1, f1⟩ := feed_ok ho f e
  obtain ⟨m2, f2⟩ := h _ f1
  exact ⟨m1 ++ m2, by rw [List.append_assoc] at f2; exact f2⟩

theorem Goes.feed {c : Conf} (ho : OccsOk c.F c.occ) {upTo ps ps' s s' ss db m k} (e : feed c upTo ps s = .ok (ps', s'))
    (h : Goes c s' ss db m k) : Goes c s ss db m k := fun ns f => by
  obtain ⟨m1, f1⟩ := feed_ok ho f e
  obtain ⟨m2, t, h1, h2⟩ := h _ f1
  exact ⟨m1 ++ m2, t, by rw [List.append_assoc] at h1; exact h1, by rw [List.append_assoc] at h2; exact h2⟩

theorem Goes.steps {c s j ss db m rest db' m' k} (e : someSteps c.n (look s.ring) (some c.root) j ss db m = .inr (rest, db', m'))
    (h : Goes c s rest db' m' k) : Goes c s ss db m k := fun ns f => by
  obtain ⟨more, t, h1, h2⟩ := h ns f
  exact ⟨more, t, h1, someSteps_more f.more _ ss db m (by rw [e]; exact h2)⟩

theorem Goes.last {c s j ss db m k} (e : someSteps c.n (look s.ring) (some c.root) j ss db m = .inl none)
    (h : Rests c s k) : Goes c s ss db m k := fun ns f => by
  obtain ⟨more, h1⟩ := h ns f
  exact ⟨more, [], h1, someSteps_more f.more _ ss db m (by rw [e]; rfl)⟩

/-- The rest of the circuit. `circ`: the next pieces, none at the end. `tell` gets the number of nodes. `back` makes the calls tail
calls: there can be one for each node. -/
partial def drain {Q : Nat → Prop} (tell : Nat → IO Unit) (c : Conf) (ho : OccsOk c.F c.occ) (circ : IO (List Piece)) (ps : List Piece)
    (s : State) (back : ∀ k, Rests c s k → Q k) : IO { r : Except String Nat // ∀ k, r = .ok k → Q k } := do
  tell s.known.size
  match h : feed c (s.known.size + 4096) ps s with
  | .error i => return ⟨.error (badNode i), fun _ e => nomatch e⟩
  | .ok (ps', s') =>
    let back' : ∀ k, Rests c s' k → Q k := fun k r => back k (r.feed ho h)
    if ps'.isEmpty then
      let new ← circ
      if new.isEmpty then return ⟨finish c s', fun k e => back' k fun ns f => ⟨[], by rw [List.append_nil]; exact finish_ok f e⟩⟩
      drain tell c ho circ new s' back'
    else drain tell c ho circ ps' s' back'

def need : List Step → Nat
  | .define _ i _ :: _ => i
  | _ => 0

/-- `ss`: steps that were read and not checked yet, and `ps` pieces of the circuit. -/
partial def loop {At : Type} {Q : Nat → Prop} (tell : Nat → IO Unit) (c : Conf) (ho : OccsOk c.F c.occ) (circ : IO (List Piece))
    (src : Source At) (a : At) (ps : List Piece) (s : State) (ss : List Step) (db : Db) (m : Marks)
    (back : ∀ k, Goes c s ss db m k → Q k) : IO { r : Except String Nat // ∀ k, r = .ok k → Q k } := do
  match ss with
  | [] =>
    let (new, a) ← src.next a
    if new.isEmpty then return ⟨.error "the proof does not end in the empty clause", fun _ e => nomatch e⟩
    loop tell c ho circ src a ps s new db m fun k g => back k fun ns f => let ⟨more, t, h1, h2⟩ := g ns f; ⟨more, new ++ t, h1, h2⟩
  | st :: sts =>
    let k := ready s.known.size (st :: sts) 0
    if k = 0 then
      if ps.isEmpty then
        let new ← circ
        if new.isEmpty then return ⟨.error s!"the circuit has no node {need (st :: sts) + 2}", fun _ e => nomatch e⟩
        loop tell c ho circ src a new s (st :: sts) db m back
      else
        match h : feed c (need (st :: sts)) ps s with
        | .error i => return ⟨.error (badNode i), fun _ e => nomatch e⟩
        | .ok (ps', s') => loop tell c ho circ src a ps' s' (st :: sts) db m fun k g => back k (g.feed ho h)
    else
      match h : someSteps c.n (look s.ring) (some c.root) k (st :: sts) db m with
      | .inl (some e) => return ⟨.error e, fun _ e => nomatch e⟩
      | .inl none => drain tell c ho circ ps s fun k r => back k (Goes.last h r)
      | .inr (rest, db', m') => loop tell c ho circ src a ps s rest db' m' fun k g => back k (g.steps h)

def recent : Nat := 1024

def conf (n : Nat) (P O : Nat → Bool) (F : Cnf) (root : Nat) : Conf := ⟨n, P, O, F, occurrences n F, F.length / 63 + 1, root⟩

/-- `nodes`: how many there are. If that is wrong, a right proof can be rejected. -/
def checkedIO {At : Type} (tell : Nat → IO Unit) (n : Nat) (P O : Nat → Bool) (F : Cnf) (nodes root : Nat) (circ : IO (List Piece))
    (src : Source At) : IO { r : Except String Nat // ∀ k, r = .ok k → ∃ ns, Checked n P O F ns root k } := do
  match hF : inRange n F with
  | false => return ⟨.error "the CNF has a variable that is out of range", fun _ e => nomatch e⟩
  | true =>
    loop tell (conf n P O F root) (occurrences_ok n F) circ src src.start [] ⟨.mkEmpty nodes, mkArray recent none⟩ []
      (inputs F) (Marks.empty (2 * (n + nodes) + 4))
      fun _ g => let ⟨more, t, h1, h2⟩ := g [] (Fits.start _ _); ⟨more, h1, hF, t, _, h2⟩

/-- Without a proof: the circuit has no other models than the CNF. -/
def reverseIO (tell : Nat → IO Unit) (n : Nat) (O : Nat → Bool) (F : Cnf) (root : Nat) (circ : IO (List Piece)) :
    IO { r : Except String Nat // ∀ k, r = .ok k → ∃ ns, Reverse n O F ns root k } :=
  drain tell (conf n O O F root) (occurrences_ok n F) circ [] ⟨#[], mkArray recent none⟩ fun _ r => r [] (Fits.start _ _)

end Stream
end Certify
