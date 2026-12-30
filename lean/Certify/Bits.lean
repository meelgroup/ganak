-- SPDX-License-Identifier: MIT

/-
Which clauses each node implies, for all clauses at once: a number with one bit per clause, from the children up.
Fast for few clauses or many nodes; `descend` is for the other circuits.
-/
import Certify.Descend

namespace Certify

def tautology (c : Clause) : Bool := c.any fun l => c.contains l.neg

theorem tautology_ok {c : Clause} (h : tautology c = true) (σ : Assign) : Clause.eval c σ = true := by
  obtain ⟨l, hl, hn⟩ := List.any_eq_true.mp h
  have hn : l.neg ∈ c := by simpa using hn
  cases e : l.eval σ
  · exact Clause.eval_of_mem hn (by rw [Lit.eval_neg, e]; rfl)
  · exact Clause.eval_of_mem hl e

namespace Bits

/-- For each literal, by its code, the clauses that have it. -/
def addClause (x : Nat) : Clause → Array Nat → Array Nat
  | [], t => t
  | l :: c, t => addClause x c (if h : l.code < t.size then t.set ⟨l.code, h⟩ (t[l.code] ||| 1 <<< x) else t)

def table : Nat → Cnf → Array Nat → Array Nat
  | _, [], t => t
  | x, c :: F, t => table (x + 1) F (addClause x c t)

def arcBits (t I : Array Nat) : Arc → Nat → Nat
  | [], b => b
  | .lit l :: a, b => arcBits t I a (b ||| t.getD l.code 0)
  | .free _ :: a, b => arcBits t I a b
  | .node j :: a, b => arcBits t I a (b ||| I.getD j 0)

def nodeBits (t I : Array Nat) : Node → Nat
  | [] => 0
  | [a] => arcBits t I a 0
  | a :: n => arcBits t I a 0 &&& nodeBits t I n

/-- Forgets what a child implies after its last parent, `i`. -/
def forgetArc (last : Array Nat) (i : Nat) : Arc → Array Nat → Array Nat
  | [], I => I
  | .node j :: a, I => forgetArc last i a (if last.getD j 0 = i then I.setD j 0 else I)
  | _ :: a, I => forgetArc last i a I

def forget (last : Array Nat) (i : Nat) : Node → Array Nat → Array Nat
  | [], I => I
  | a :: n, I => forget last i n (forgetArc last i a I)

def up (t last : Array Nat) : List Node → Array Nat → Array Nat
  | [], I => I
  | n :: ns, I => up t last ns (forget last I.size n (I.push (nodeBits t I n)))

/-- The last parent of each node. Only a hint: a node forgotten too early implies nothing. -/
def lastParents (ns : List Node) (root : Nat) : Array Nat :=
  let k := ns.length
  let (a, _) := ns.foldl (fun (a, i) n =>
    (n.foldl (fun a arc => arc.foldl (fun a x => match x with | .node j => a.setD j i | _ => a) a) a, i + 1)) (mkArray k 0, 0)
  a.setD root k

def allBits (F : Cnf) (b : Nat) : Nat → Bool :=
  go F
where go : Cnf → Nat → Bool
  | [], _ => true
  | c :: F, x => (b.testBit x || tautology c) && go F (x + 1)

def implied (n : Nat) (F : Cnf) (ns : List Node) (root : Nat) : Bool :=
  allBits F ((up (table 0 F (mkArray (2 * n + 2) 0)) (lastParents ns root) ns (.mkEmpty ns.length)).getD root 0) 0

/-- Bit `x` of `b` is only set if `f` implies clause `x`. -/
def Implies (F : Cnf) (f : Assign → Bool) (b : Nat) : Prop :=
  ∀ x, b.testBit x = true → ∀ c, F[x]? = some c → ∀ σ, f σ = true → c.eval σ = true

theorem zero_ok {F f} : Implies F f 0 := fun x h => by rw [Nat.zero_testBit] at h; cases h

theorem Implies.or {F f a b} (ha : Implies F f a) (hb : Implies F f b) : Implies F f (a ||| b) := fun x h => by
  rw [Nat.testBit_or, Bool.or_eq_true] at h
  exact h.elim (ha x) (hb x)

theorem Implies.mono {F} {f g : Assign → Bool} {b} (h : Implies F g b) (e : ∀ σ, f σ = true → g σ = true) : Implies F f b :=
  fun x hx c hc σ hs => h x hx c hc σ (e σ hs)

theorem getD_of {P : Nat → Prop} {a : Array Nat} {i : Nat} (z : P 0) (h : ∀ b, a[i]? = some b → P b) : P (a.getD i 0) := by
  unfold Array.getD
  split
  · rename_i hi; exact h _ (Array.getElem?_eq_getElem _ _ hi)
  · exact z

/-- The bits of literal `l`, given by its code. -/
def TableOk (F : Cnf) (t : Array Nat) : Prop := ∀ (l : Lit) b, t[l.code]? = some b → Implies F l.eval b

theorem addClause_ok {F : Cnf} {x : Nat} {c : Clause} (hc : F[x]? = some c) : ∀ {d : Clause} {t : Array Nat},
    (∀ l ∈ d, l ∈ c) → TableOk F t → TableOk F (addClause x d t)
  | [], _, _, h => h
  | l :: d, t, hd, h => by
    unfold addClause
    refine addClause_ok hc (fun m hm => hd m (List.mem_cons_of_mem _ hm)) ?_
    split
    · rename_i hi
      intro m b hb
      by_cases e : l.code = m.code
      · have : l = m := Lit.code_inj e
        subst this
        rw [Array.getElem?_set_eq] at hb
        cases hb
        refine (h l _ (Array.getElem?_eq_getElem _ _ hi)).or fun y hy c' hc' σ hs => ?_
        have hy : y = x := by
          rw [Nat.testBit_shiftLeft, Bool.and_eq_true, decide_eq_true_eq, Nat.testBit_one_eq_true_iff_self_eq_zero] at hy
          omega
        rw [hy, hc] at hc'
        cases hc'
        exact Clause.eval_of_mem (hd l (List.mem_cons_self _ _)) hs
      · rw [Array.getElem?_set_ne t ⟨l.code, hi⟩ _ e] at hb
        exact h m b hb
    · exact h

theorem table_ok {F : Cnf} : ∀ {G : Cnf} {x : Nat} {t : Array Nat}, (∀ i, G[i]? = F[x + i]?) → TableOk F t → TableOk F (table x G t)
  | [], _, _, _, h => h
  | c :: G, x, t, hg, h => by
    unfold table
    refine table_ok (fun i => ?_) (addClause_ok (c := c) ?_ (fun _ h => h) h)
    · have := hg (i + 1)
      rw [show x + 1 + i = x + (i + 1) by omega, ← this]; simp
    · have := hg 0
      rw [Nat.add_zero] at this; rw [← this]; simp

def NodesOk (F : Cnf) (S : Sem) (I : Array Nat) : Prop := ∀ i b, I[i]? = some b → Implies F (S i) b

theorem arcBits_ok {F : Cnf} {S : Sem} {t I : Array Nat} (ht : TableOk F t) (hI : NodesOk F S I) :
    ∀ {a : Arc} {b : Nat} {f : Assign → Bool}, (∀ σ, f σ = true → a.eval S σ = true) → Implies F f b → Implies F f (arcBits t I a b)
  | [], _, _, _, h => h
  | x :: a, b, f, hf, h => by
    have h1 : ∀ σ, f σ = true → x.eval S σ = true := fun σ e => List.all_eq_true.mp (hf σ e) x (List.mem_cons_self _ _)
    have h2 : ∀ σ, f σ = true → Arc.eval S σ a = true := fun σ e =>
      List.all_eq_true.mpr fun y hy => List.all_eq_true.mp (hf σ e) y (List.mem_cons_of_mem _ hy)
    cases x with
    | lit l => exact arcBits_ok (a := a) ht hI h2 (h.or (getD_of zero_ok fun c hc => (ht l c hc).mono h1))
    | free v => exact arcBits_ok (a := a) ht hI h2 h
    | node j => exact arcBits_ok (a := a) ht hI h2 (h.or (getD_of zero_ok fun c hc => (hI j c hc).mono h1))

theorem nodeBits_ok {F : Cnf} {S : Sem} {t I : Array Nat} (ht : TableOk F t) (hI : NodesOk F S I) :
    ∀ n : Node, Implies F (fun σ => Node.eval S σ n) (nodeBits t I n)
  | [] => zero_ok
  | [a] => arcBits_ok ht hI (fun σ e => by simpa [Node.eval] using e) zero_ok
  | a :: b :: n => by
    intro x hx c hc σ hs
    have hx : (arcBits t I a 0 &&& nodeBits t I (b :: n)).testBit x = true := hx
    rw [Nat.testBit_and, Bool.and_eq_true] at hx
    have hs : (Arc.eval S σ a || Node.eval S σ (b :: n)) = true := hs
    rw [Bool.or_eq_true] at hs
    cases hs with
    | inl hs => exact arcBits_ok (f := fun σ => Arc.eval S σ a) ht hI (fun _ e => e) zero_ok x hx.1 c hc σ hs
    | inr hs => exact nodeBits_ok ht hI (b :: n) x hx.2 c hc σ hs

theorem NodesOk.clear {F S I} (h : NodesOk F S I) (j : Nat) : NodesOk F S (I.setD j 0) := by
  unfold Array.setD
  split
  · rename_i hj
    intro i b hb
    by_cases e : j = i
    · subst e
      rw [Array.getElem?_set_eq] at hb; cases hb; exact zero_ok
    · rw [Array.getElem?_set_ne I ⟨j, hj⟩ _ e] at hb; exact h i b hb
  · exact h

theorem forgetArc_ok {F S last i} : ∀ {a : Arc} {I : Array Nat}, NodesOk F S I →
    NodesOk F S (forgetArc last i a I) ∧ (forgetArc last i a I).size = I.size
  | [], _, h => ⟨h, rfl⟩
  | .lit _ :: a, _, h => forgetArc_ok (a := a) h
  | .free _ :: a, _, h => forgetArc_ok (a := a) h
  | .node j :: a, I, h => by
    unfold forgetArc
    split
    · have := forgetArc_ok (last := last) (i := i) (a := a) (h.clear j)
      rw [Array.size_setD] at this; exact this
    · exact forgetArc_ok (a := a) h

theorem forget_ok {F S last i} : ∀ {n : Node} {I : Array Nat}, NodesOk F S I →
    NodesOk F S (forget last i n I) ∧ (forget last i n I).size = I.size
  | [], _, h => ⟨h, rfl⟩
  | a :: n, I, h => by
    have h1 := forgetArc_ok (last := last) (i := i) (a := a) h
    have h2 := forget_ok (last := last) (i := i) (n := n) h1.1
    exact ⟨h2.1, h2.2.trans h1.2⟩

theorem up_ok {F : Cnf} {t last : Array Nat} (ht : TableOk F t) : ∀ {ns : List Node} {S : Sem} {I : Array Nat},
    NodesOk F S I → NodesOk F (semFrom ns I.size S) (up t last ns I)
  | [], _, _, h => h
  | n :: ns, S, I, h => by
    unfold up semFrom
    have hp : NodesOk F (S.set I.size fun σ => Node.eval S σ n) (I.push (nodeBits t I n)) := by
      intro i b hb
      rw [Array.get?_push] at hb
      by_cases e : i = I.size
      · rw [if_pos e] at hb
        cases hb
        rw [e, Sem.set_self]; exact nodeBits_ok ht h n
      · rw [if_neg e] at hb
        rw [Sem.set_other e]; exact h i b hb
    have hf := forget_ok (last := last) (i := I.size) (n := n) hp
    have := up_ok (last := last) ht (ns := ns) hf.1
    rw [hf.2, Array.size_push] at this
    exact this

theorem allBits_ok {F : Cnf} {b : Nat} {f : Assign → Bool} (h : Implies F f b) :
    ∀ {G : Cnf} {x : Nat}, (∀ i, G[i]? = F[x + i]?) → allBits.go b G x = true → ∀ σ, f σ = true → ∀ c ∈ G, Clause.eval c σ = true
  | [], _, _, _, _, _, _, hc => by cases hc
  | d :: G, x, hg, e, σ, hs, c, hc => by
    unfold allBits.go at e
    rw [Bool.and_eq_true, Bool.or_eq_true] at e
    cases List.mem_cons.mp hc with
    | inl hc =>
      subst hc
      refine e.1.elim (fun hx => h x hx c ?_ σ hs) (fun ht => tautology_ok ht σ)
      have := hg 0
      rw [Nat.add_zero] at this; rw [← this]; simp
    | inr hc =>
      refine allBits_ok h (fun i => ?_) e.2 σ hs c hc
      have := hg (i + 1)
      rw [show x + 1 + i = x + (i + 1) by omega, ← this]; simp

theorem implied_ok {n : Nat} {F : Cnf} {ns : List Node} {root : Nat} (h : implied n F ns root = true)
    (σ : Assign) (e : sem ns root σ = true) : Cnf.eval F σ = true := by
  have ht : TableOk F (table 0 F (mkArray (2 * n + 2) 0)) := table_ok (fun i => by rw [Nat.zero_add]) fun l b hb => by
    have hlt := lt_of_get hb
    rw [Array.getElem?_eq_getElem _ _ hlt, Array.getElem_mkArray] at hb
    cases hb; exact zero_ok
  have hu : NodesOk F (sem ns) (up (table 0 F (mkArray (2 * n + 2) 0)) (lastParents ns root) ns (.mkEmpty ns.length)) :=
    up_ok (S := fun _ _ => false) (I := .mkEmpty ns.length) ht fun i b hb => absurd (lt_of_get hb) (Nat.not_lt_zero i)
  exact List.all_eq_true.mpr fun c hc =>
    allBits_ok (getD_of (P := Implies F (sem ns root)) zero_ok (hu root)) (fun i => by rw [Nat.zero_add]) h σ e c hc

/-- Is this expected to be faster than `descend`? From times in ns: 10 for each item plus 3 for each 600 clauses, against 0.1 for
each arc and clause. -/
def pays (clauses : Nat) (ns : List Node) : Bool :=
  let (arcs, items) := ns.foldl (fun p n => n.foldl (fun (a, i) arc => (a + 1, i + arc.length + 1)) p) (0, 0)
  items * (100 + clauses / 20) < arcs * clauses

end Bits
end Certify
