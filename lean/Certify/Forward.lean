-- SPDX-License-Identifier: MIT

/-
The direction "CNF implies circuit": the steps of the proof from `ganak --compile --certify`, which
refute "the CNF is true, the circuit is false". Format: spec-proof.md.
-/
import Certify.Reverse
import Certify.Codes
import Certify.Table

namespace Certify

/-- A step of the refutation of "CNF, node definitions, root false". Clauses have numbers. -/
inductive Step where
  | add (id : Nat) (c : Codes) (hints : Array Nat)
  /-- The clause "node or not its k-th arc". -/
  | define (id node arc : Nat)
  | notRoot (id : Nat)
  | delete (ids : Array Nat)

/-- For proofs that are small, those of Arjun and for a count without a circuit. -/
abbrev Db := Array (Option Clause)

/-- The clauses that are not deleted. -/
abbrev Live := Table Codes

def pad (db : Db) : Nat → Db
  | 0 => db
  | k + 1 => pad (db.push none) k

/-- Numbers only grow; the skipped ones stay unused. -/
def insert (db : Db) (id : Nat) (c : Clause) : Option Db :=
  if db.size ≤ id then some ((pad db (id - db.size)).push (some c)) else none

def lookup (db : Db) : List Nat → Option (List Clause)
  | [] => some []
  | i :: is =>
    match db[i]?, lookup db is with
    | some (some c), some cs => some (c :: cs)
    | _, _ => none

/-- `rup` over the last `k` hints, which are numbers of clauses. A missing one ends it. -/
def rupIds (db : Live) (hints : Array Nat) : (k : Nat) → Marks → Bool × Marks
  | 0, m => (false, m)
  | k + 1, m =>
    match db.find (hints.getD (hints.size - (k + 1)) 0) with
    | none => (false, m)
    | some A =>
      match Codes.lastOpen m A A.size with
      | 0 => (true, m)
      | j + 1 =>
        let u := A.getD j 0
        if Codes.onlyOpen m A u j then rupIds db hints k (m.set (Codes.flip u)) else (false, m)

/-- Does `c` follow from its hints? -/
def follows (db : Live) (m : Marks) (c : Codes) (hints : Array Nat) : Bool × Marks :=
  rupIds db hints hints.size (Codes.assume c c.size m.clear)

/-- Without the clauses with the first `k` of these numbers. -/
def remove (ids : Array Nat) : (k : Nat) → Live → Live
  | 0, db => db
  | k + 1, db => remove ids k (db.erase (ids.getD k 0))

/-- Node `i` is variable `n + 1 + i`. -/
def ext (n : Nat) (S : Sem) (σ : Assign) : Assign :=
  fun v => if v ≤ n then σ v else S (v - n - 1) σ

def negItem (n : Nat) : Item → Option Lit
  | .lit l => some l.neg
  | .free _ => none
  | .node j => some ⟨n + 1 + j, false⟩

/-- Adds what `negItem` gives for each. -/
def pushNeg (n : Nat) : Arc → Codes → Codes
  | [], A => A
  | .lit l :: a, A => pushNeg n a (A.push l.code)
  | .free _ :: a, A => pushNeg n a A
  | .node j :: a, A => pushNeg n a (A.push (2 * (n + 1 + j) + 1))

/-- The clause "node `i` or not the arc `a`". -/
def defClause (n i : Nat) (a : Arc) : Codes := pushNeg n a #[2 * (n + 1 + i)]

def itemInRange (n : Nat) : Item → Bool
  | .lit l => l.var ≤ n
  | _ => true

/-- `nodes`: node `i`, if it exists. -/
def runSteps (n : Nat) (nodes : Nat → Option Node) (root : Option Nat) : List Step → Live → Marks → Bool
  | [], _, _ => false
  | .add id c hints :: ss, db, m =>
    match follows db m c hints with
    | (false, _) => false
    | (true, m) => c.isEmpty || runSteps n nodes root ss (db.add id c) m
  | .define id i k :: ss, db, m =>
    match nodes i with
    | none => false
    | some nd =>
      match nd[k]? with
      | none => false
      | some a =>
        a.all (itemInRange n) && runSteps n nodes root ss (db.add id (defClause n i a)) m
  | .notRoot id :: ss, db, m =>
    match root with
    | none => false
    | some r => runSteps n nodes root ss (db.add id #[2 * (n + 1 + r) + 1]) m
  | .delete ids :: ss, db, m => runSteps n nodes root ss (remove ids ids.size db) m

def DbOk (τ : Assign) (db : Db) : Prop := ∀ (i : Nat) (c : Clause), db[i]? = some (some c) → Clause.eval c τ = true

def LiveOk (τ : Assign) (db : Live) : Prop := ∀ (i : Nat) (c : Codes), db.Has i c → c.eval τ = true

theorem LiveOk.add {τ db} (h : LiveOk τ db) {id : Nat} {c : Codes} (hc : c.eval τ = true) : LiveOk τ (db.add id c) := fun i d e =>
  (Table.add_has e).elim (fun e => e.2 ▸ hc) (h i d)

theorem push_ok {τ db} (h : DbOk τ db) {o : Option Clause}
    (ho : ∀ c, o = some c → Clause.eval c τ = true) : DbOk τ (db.push o) := by
  intro i c hi
  rw [Array.get?_push] at hi
  by_cases hk : i = db.size
  · rw [if_pos hk] at hi; exact ho c (Option.some.inj hi)
  · rw [if_neg hk] at hi; exact h i c hi

theorem pad_ok {τ} : ∀ (k : Nat) {db : Db}, DbOk τ db → DbOk τ (pad db k)
  | 0, _, h => h
  | k + 1, _, h => pad_ok k (push_ok h fun _ e => nomatch e)

theorem insert_ok {τ db id c db'} (h : DbOk τ db) (hc : Clause.eval c τ = true)
    (e : insert db id c = some db') : DbOk τ db' := by
  unfold insert at e
  split at e
  · cases e
    exact push_ok (pad_ok _ h) fun d hd => by cases hd; exact hc
  · cases e

theorem lookup_ok {τ db} (h : DbOk τ db) : ∀ {ids : List Nat} {cs : List Clause},
    lookup db ids = some cs → ∀ c ∈ cs, Clause.eval c τ = true
  | [], _, e => by cases e; intro c hc; cases hc
  | i :: is, cs, e => by
    unfold lookup at e
    split at e
    · rename_i d ds hd hds
      cases e
      intro c hc
      cases List.mem_cons.mp hc with
      | inl e => rw [e]; exact h i d hd
      | inr m => exact lookup_ok h hds c m
    · cases e

theorem rupIds_conflict {σ : Assign} {db : Live} (hd : LiveOk σ db) {hints : Array Nat} :
    ∀ {k : Nat} {m : Marks}, (rupIds db hints k m).1 = true → AllTrue σ m → False
  | 0, _, h, _ => by cases h
  | k + 1, m, h, hm => by
    unfold rupIds at h
    split at h
    · cases h
    · rename_i A hA
      obtain ⟨i, hi, e⟩ := Codes.eval_iff.mp (hd _ A (Table.find_has hA))
      obtain ⟨j, e, hu⟩ := Codes.open_ok hm e hi
      rw [e] at h
      dsimp only at h
      split at h
      · rename_i ho; exact rupIds_conflict hd h (Codes.set_flip hm (hu ho))
      · cases h

theorem follows_ok {τ : Assign} {db : Live} (hd : LiveOk τ db) {c : Codes} {m : Marks} {hints : Array Nat}
    (h : (follows db m c hints).1 = true) : c.eval τ = true := by
  cases hc : c.eval τ
  · refine (rupIds_conflict hd h (Codes.assume_ok hc (Nat.le_refl _) fun l hl => ?_)).elim
    rw [Marks.has_clear] at hl; cases hl
  · rfl

theorem remove_ok {τ} {ids : Array Nat} : ∀ {k : Nat} {db : Live}, LiveOk τ db → LiveOk τ (remove ids k db)
  | 0, _, h => h
  | k + 1, db, h => remove_ok (k := k) (db := db.erase (ids.getD k 0)) fun i c e => h i c (Table.erase_has e)

theorem exists_of_all_false {α} {p : α → Bool} : ∀ {l : List α}, l.all p = false → ∃ x ∈ l, p x = false
  | [], h => by cases h
  | x :: l, h => by
    cases hx : p x
    · exact ⟨x, List.mem_cons_self _ _, hx⟩
    · simp only [List.all_cons, hx, Bool.true_and] at h
      obtain ⟨y, hy, hyp⟩ := exists_of_all_false h
      exact ⟨y, List.mem_cons_of_mem _ hy, hyp⟩

theorem mem_of_get {α} : ∀ {l : List α} {i : Nat} {x : α}, l[i]? = some x → x ∈ l
  | [], _, x, h => by simp at h
  | y :: l, 0, x, h => by
    have : y = x := by simpa using h
    exact this ▸ List.mem_cons_self _ _
  | y :: l, i + 1, x, h => List.mem_cons_of_mem _ (mem_of_get (by simpa using h))

theorem ext_node (n : Nat) (S : Sem) (σ : Assign) (i : Nat) : ext n S σ (n + 1 + i) = S i σ := by
  have h1 : ¬ n + 1 + i ≤ n := by omega
  have h2 : n + 1 + i - n - 1 = i := by omega
  simp only [ext, if_neg h1, h2]

theorem define_ok {n : Nat} {S : Sem} {σ : Assign} {i : Nat} {nd : Node} {a : Arc}
    (hs : S i σ = Node.eval S σ nd) (ha : a ∈ nd) (hr : a.all (itemInRange n) = true) :
    Clause.eval (⟨n + 1 + i, true⟩ :: a.filterMap (negItem n)) (ext n S σ) = true := by
  cases he : Arc.eval S σ a
  · have : ∃ x ∈ a, x.eval S σ = false := by
      exact exists_of_all_false he
    obtain ⟨x, hx, hxe⟩ := this
    have key : ∀ l, negItem n x = some l → l.eval (ext n S σ) = true →
        Clause.eval (⟨n + 1 + i, true⟩ :: a.filterMap (negItem n)) (ext n S σ) = true :=
      fun l hl e => Clause.eval_of_mem
        (List.mem_cons_of_mem _ ((List.mem_filterMap _ _).mpr ⟨x, hx, hl⟩)) e
    cases x with
    | free v => cases hxe
    | node j =>
      refine key _ rfl ?_
      have : S j σ = false := hxe
      simp only [Lit.eval, ext_node, this]; rfl
    | lit l =>
      refine key _ rfl ?_
      have hv : l.var ≤ n := by simpa [itemInRange] using List.all_eq_true.mp hr _ hx
      have : l.eval (ext n S σ) = l.eval σ := by simp only [Lit.eval, ext, if_pos hv]
      have hxe : l.eval σ = false := hxe
      rw [Lit.eval_neg, this, hxe]; rfl
  · refine Clause.eval_of_mem (List.mem_cons_self _ _) ?_
    have : Node.eval S σ nd = true := List.any_eq_true.mpr ⟨a, ha, he⟩
    simp only [Lit.eval, ext_node, hs, this]; rfl

theorem pushNeg_eval (n : Nat) (τ : Assign) : ∀ (a : Arc) (A : Codes),
    (pushNeg n a A).eval τ = (A.eval τ || Clause.eval (a.filterMap (negItem n)) τ)
  | [], A => (Bool.or_false _).symm
  | .lit l :: a, A => by
    have e : codeLit l.code = l.neg := by have := Codes.codeLit_neg l.neg; rwa [show l.neg.neg = l by cases l; simp [Lit.neg]] at this
    show (pushNeg n a (A.push l.code)).eval τ = (A.eval τ || (l.neg.eval τ || Clause.eval (a.filterMap (negItem n)) τ))
    rw [pushNeg_eval n τ a, Codes.eval_push, e, Bool.or_assoc]
  | .free _ :: a, A => pushNeg_eval n τ a A
  | .node j :: a, A => by
    have e : codeLit (2 * (n + 1 + j) + 1) = ⟨n + 1 + j, false⟩ := Codes.codeLit_neg ⟨n + 1 + j, false⟩
    show (pushNeg n a (A.push (2 * (n + 1 + j) + 1))).eval τ =
      (A.eval τ || ((⟨n + 1 + j, false⟩ : Lit).eval τ || Clause.eval (a.filterMap (negItem n)) τ))
    rw [pushNeg_eval n τ a, Codes.eval_push, e, Bool.or_assoc]

theorem one_eval (l : Lit) (τ : Assign) : Codes.eval #[l.neg.code] τ = l.eval τ := by
  show ((codeLit l.neg.code).eval τ || false) = _
  rw [Codes.codeLit_neg, Bool.or_false]

theorem defClause_eval (n i : Nat) (a : Arc) (τ : Assign) :
    (defClause n i a).eval τ = Clause.eval (⟨n + 1 + i, true⟩ :: a.filterMap (negItem n)) τ := by
  unfold defClause
  rw [pushNeg_eval]
  exact congrArg (· || _) (one_eval ⟨n + 1 + i, true⟩ τ)

theorem runSteps_ok {n : Nat} {nodes : Nat → Option Node} {root : Option Nat} {S : Sem} {σ : Assign}
    (hs : ∀ i nd, nodes i = some nd → S i σ = Node.eval S σ nd)
    (hr : ∀ r, root = some r → S r σ = false) :
    ∀ {ss : List Step} {db : Live} {m : Marks}, LiveOk (ext n S σ) db → runSteps n nodes root ss db m = true → False
  | [], _, _, _, e => by cases e
  | .add id c hints :: ss, db, m, h, e => by
    unfold runSteps at e
    split at e
    · cases e
    · rename_i m' hrup
      have hc : c.eval (ext n S σ) = true := follows_ok h (m := m) (by rw [hrup])
      cases he : c.isEmpty
      · rw [he, Bool.false_or] at e
        exact runSteps_ok hs hr (h.add hc) e
      · obtain ⟨i, hi, _⟩ := Codes.eval_iff.mp hc
        have : c.size = 0 := by simpa [Array.isEmpty] using he
        omega
  | .define id i k :: ss, db, m, h, e => by
    unfold runSteps at e
    split at e
    · cases e
    · rename_i nd hnd
      split at e
      · cases e
      · rename_i a ha
        simp only [Bool.and_eq_true] at e
        exact runSteps_ok hs hr (h.add ((defClause_eval _ _ _ _).trans (define_ok (hs i nd hnd) (mem_of_get ha) e.1))) e.2
  | .notRoot id :: ss, db, m, h, e => by
    unfold runSteps at e
    split at e
    · cases e
    · rename_i r
      refine runSteps_ok hs hr (h.add ?_) e
      refine (one_eval ⟨n + 1 + r, false⟩ _).trans ?_
      simp only [Lit.eval, ext_node, hr r rfl]; rfl
  | .delete ids :: ss, db, m, h, e => by
    unfold runSteps at e
    exact runSteps_ok hs hr (remove_ok h) e

end Certify
