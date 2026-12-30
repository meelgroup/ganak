-- SPDX-License-Identifier: MIT

/-
The direction "CNF implies circuit": the steps of the proof from `ganak --compile --certify`, which
refute "the CNF is true, the circuit is false". Format: spec-proof.md.
-/
import Certify.Reverse
import Certify.Rup

namespace Certify

/-- A step of the refutation of "CNF, node definitions, root false". Clauses have numbers. -/
inductive Step where
  | add (id : Nat) (c : Clause) (hints : List Nat)
  /-- The clause "node or not its k-th arc". -/
  | define (id node arc : Nat)
  | notRoot (id : Nat)
  | delete (ids : List Nat)

abbrev Db := Array (Option Clause)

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

/-- `rup` over the hints with these numbers. A missing one ends it. -/
def rupIds (db : Db) : Marks → List Nat → Bool × Marks
  | m, [] => (false, m)
  | m, i :: is =>
    if h : i < db.size then
      match db[i] with
      | none => (false, m)
      | some c =>
        match firstOpen m c with
        | [] => (true, m)
        | u :: us => if onlyOpen m u us then rupIds db (m.set u.code) is else (false, m)
    else (false, m)

def remove (db : Db) : List Nat → Db
  | [] => db
  | i :: is => remove (if h : i < db.size then db.set ⟨i, h⟩ none else db) is

/-- Node `i` is variable `n + 1 + i`. -/
def ext (n : Nat) (S : Sem) (σ : Assign) : Assign :=
  fun v => if v ≤ n then σ v else S (v - n - 1) σ

def negItem (n : Nat) : Item → Option Lit
  | .lit l => some l.neg
  | .free _ => none
  | .node j => some ⟨n + 1 + j, false⟩

def itemInRange (n : Nat) : Item → Bool
  | .lit l => l.var ≤ n
  | _ => true

/-- `nodes`: node `i`, if it exists. -/
def runSteps (n : Nat) (nodes : Nat → Option Node) (root : Option Nat) : List Step → Db → Marks → Bool
  | [], _, _ => false
  | .add id c hints :: ss, db, m =>
    match rupIds db (assume m.clear c) hints with
    | (false, _) => false
    | (true, m) => c.isEmpty || match insert db id c with
        | none => false
        | some db => runSteps n nodes root ss db m
  | .define id i k :: ss, db, m =>
    match nodes i with
    | none => false
    | some nd =>
      match nd[k]? with
      | none => false
      | some a =>
        a.all (itemInRange n) && match insert db id (⟨n + 1 + i, true⟩ :: a.filterMap (negItem n)) with
          | none => false
          | some db => runSteps n nodes root ss db m
  | .notRoot id :: ss, db, m =>
    match root with
    | none => false
    | some r =>
      match insert db id [⟨n + 1 + r, false⟩] with
      | none => false
      | some db => runSteps n nodes root ss db m
  | .delete ids :: ss, db, m => runSteps n nodes root ss (remove db ids) m

def DbOk (τ : Assign) (db : Db) : Prop := ∀ (i : Nat) (c : Clause), db[i]? = some (some c) → Clause.eval c τ = true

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

theorem rupIds_conflict {σ : Assign} {db : Db} (hd : DbOk σ db) :
    ∀ (hints : List Nat) (m : Marks), (rupIds db m hints).1 = true → AllTrue σ m → False
  | [], _, h, _ => by cases h
  | i :: is, m, h, hm => by
    unfold rupIds at h
    split at h
    · rename_i hi
      split at h
      · cases h
      · rename_i c hc
        obtain ⟨u, us, e, hu⟩ := open_ok hm (hd i c (by rw [Array.getElem?_eq_getElem _ _ hi, hc]))
        rw [e] at h
        dsimp only at h
        split at h
        · rename_i ho; exact rupIds_conflict hd is _ h (hm.set (hu ho))
        · cases h
    · cases h

theorem rupIds_sound {τ : Assign} {db : Db} (hd : DbOk τ db) {c : Clause} {m : Marks} {hints : List Nat}
    (h : (rupIds db (assume m.clear c) hints).1 = true) : Clause.eval c τ = true := by
  cases hc : Clause.eval c τ
  · refine (rupIds_conflict hd hints _ h (assume_ok (fun l hl => ?_) hc)).elim
    rw [Marks.has_clear] at hl; cases hl
  · rfl

theorem remove_ok {τ} : ∀ (ids : List Nat) {db : Db}, DbOk τ db → DbOk τ (remove db ids)
  | [], _, h => h
  | i :: is, db, h => by
    unfold remove
    apply remove_ok is
    split
    · rename_i hi
      intro j c hj
      by_cases e : i = j
      · subst e
        rw [Array.getElem?_set_eq] at hj
        cases hj
      · rw [Array.getElem?_set_ne db ⟨i, hi⟩ none e] at hj
        exact h j c hj
    · exact h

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

theorem runSteps_ok {n : Nat} {nodes : Nat → Option Node} {root : Option Nat} {S : Sem} {σ : Assign}
    (hs : ∀ i nd, nodes i = some nd → S i σ = Node.eval S σ nd)
    (hr : ∀ r, root = some r → S r σ = false) :
    ∀ {ss : List Step} {db : Db} {m : Marks}, DbOk (ext n S σ) db → runSteps n nodes root ss db m = true → False
  | [], _, _, _, e => by cases e
  | .add id c hints :: ss, db, m, h, e => by
    unfold runSteps at e
    split at e
    · cases e
    · rename_i m' hrup
      have hc : Clause.eval c (ext n S σ) = true := rupIds_sound h (m := m) (by rw [hrup])
      cases c with
      | nil => cases hc
      | cons l c =>
        simp only [List.isEmpty_cons, Bool.false_or] at e
        split at e
        · cases e
        · rename_i db' hi
          exact runSteps_ok hs hr (insert_ok h hc hi) e
  | .define id i k :: ss, db, m, h, e => by
    unfold runSteps at e
    split at e
    · cases e
    · rename_i nd hnd
      split at e
      · cases e
      · rename_i a ha
        simp only [Bool.and_eq_true] at e
        obtain ⟨e1, e⟩ := e
        split at e
        · cases e
        · rename_i db' hi
          exact runSteps_ok hs hr (insert_ok h (define_ok (hs i nd hnd) (mem_of_get ha) e1) hi) e
  | .notRoot id :: ss, db, m, h, e => by
    unfold runSteps at e
    split at e
    · cases e
    · rename_i r
      split at e
      · cases e
      · rename_i db' hi
        refine runSteps_ok hs hr (insert_ok h ?_ hi) e
        refine Clause.eval_of_mem (List.mem_cons_self _ _) ?_
        simp only [Lit.eval, ext_node, hr r rfl]; rfl
  | .delete ids :: ss, db, m, h, e => by
    unfold runSteps at e
    exact runSteps_ok hs hr (remove_ok ids h) e

/-- With more nodes, and the root where there was none, a proof stays right. -/
theorem runSteps_mono {n : Nat} {nodes nodes' : Nat → Option Node} {root root' : Option Nat}
    (hn : ∀ i nd, nodes i = some nd → nodes' i = some nd) (hr : ∀ r, root = some r → root' = some r) :
    ∀ {ss : List Step} {db : Db} {m : Marks}, runSteps n nodes root ss db m = true → runSteps n nodes' root' ss db m = true
  | [], _, _, e => by cases e
  | .add id c hints :: ss, db, m, e => by
    unfold runSteps at e ⊢
    split at e
    · cases e
    · rename_i h
      try rw [h]
      try dsimp only at e ⊢
      rw [Bool.or_eq_true] at e ⊢
      refine e.imp (fun e => e) fun e => ?_
      split at e
      · cases e
      · rename_i h; exact runSteps_mono hn hr e
  | .define id i k :: ss, db, m, e => by
    unfold runSteps at e ⊢
    split at e
    · cases e
    · rename_i nd h
      rw [hn i nd h]; dsimp only
      split at e
      · cases e
      · rw [Bool.and_eq_true] at e ⊢
        refine ⟨e.1, ?_⟩
        have e := e.2
        split at e
        · cases e
        · exact runSteps_mono hn hr e
  | .notRoot id :: ss, db, m, e => by
    unfold runSteps at e ⊢
    split at e
    · cases e
    · rename_i r
      have hr' := hr r rfl
      subst hr'
      dsimp only
      split at e
      · cases e
      · exact runSteps_mono hn hr e
  | .delete ids :: ss, db, m, e => by
    unfold runSteps at e ⊢
    exact runSteps_mono hn hr e

end Certify
