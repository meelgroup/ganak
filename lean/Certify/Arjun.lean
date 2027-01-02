-- SPDX-License-Identifier: MIT

/-
Checks that a CNF from Arjun and its definitions have the projected models of the input. Format: spec-certify.md
of Arjun. The main theorems: `Preprocessed.projCount_eq`, the counts are the same, and `Preprocessed.bwd`,
the definitions make a model of the input from each model of the output.
-/
import Certify.Progress

namespace Certify
namespace Arjun

inductive Def where
  /-- A new variable. -/
  | node (v : Nat) (ls : List Lit)
  | var (v : Nat) (l : Lit)
deriving DecidableEq, Repr

def Def.holds (τ : Assign) : Def → Prop
  | .node v ls => τ v = ls.all (·.eval τ)
  | .var v l => τ v = l.eval τ

def Def.clauses : Def → List Clause
  | .node v ls => ls.map (fun l => [⟨v, false⟩, l]) ++ [⟨v, true⟩ :: ls.map Lit.neg]
  | .var v l => [[⟨v, false⟩, l], [⟨v, true⟩, l.neg]]

/-- What there is to know about an output `G` with the definitions `ds`. -/
structure Preprocessed (n : Nat) (P : Nat → Bool) (F G : Cnf) (ds : List Def) : Prop where
  fwd : ∀ σ, F.eval σ = true → G.eval σ = true
  bwd : ∀ τ, G.eval τ = true → (∀ d ∈ ds, d.holds τ) → F.eval τ = true
  /-- The definitions can be made true by changing only the variables that they define, which are outside of `P`. -/
  defs : ∀ σ, G.eval σ = true → ∃ τ, G.eval τ = true ∧ (∀ d ∈ ds, d.holds τ) ∧
    ∀ v, v ≤ n → (P v = true ∨ v = 0 ∨ ∀ l, Def.var v l ∉ ds) → τ v = σ v
  range : inRange n F = true

theorem lit_congr {σ τ : Assign} {l : Lit} (h : τ l.var = σ l.var) : l.eval τ = l.eval σ := by
  unfold Lit.eval; rw [h]

theorem all_congr {α} {p q : α → Bool} : ∀ {l : List α}, (∀ x ∈ l, p x = q x) → l.all p = l.all q
  | [], _ => rfl
  | x :: l, h => by
    rw [List.all_cons, List.all_cons, h x (List.mem_cons_self _ _),
      all_congr fun y hy => h y (List.mem_cons_of_mem _ hy)]

theorem cnf_congr {σ τ : Assign} {F : Cnf} (h : ∀ c ∈ F, ∀ l ∈ c, τ l.var = σ l.var)
    (e : F.eval σ = true) : F.eval τ = true := by
  refine List.all_eq_true.mpr fun c hc => ?_
  obtain ⟨l, hl, hlt⟩ := List.any_eq_true.mp (List.all_eq_true.mp e c hc)
  exact List.any_eq_true.mpr ⟨l, hl, by rw [lit_congr (h c hc l hl)]; exact hlt⟩

theorem inRange_iff {n : Nat} {F : Cnf} (h : inRange n F = true) : ∀ c ∈ F, ∀ l ∈ c, l.var ≤ n := fun c hc l hl => by
  simpa using List.all_eq_true.mp (List.all_eq_true.mp h c hc) l hl

theorem Preprocessed.exists_eq {n P F G ds} (h : Preprocessed n P F G ds) :
    existsOver (((List.range n).map (· + 1)).filter (!P ·)) F.eval =
      existsOver (((List.range n).map (· + 1)).filter (!P ·)) G.eval := by
  funext σ
  apply Bool.eq_iff_iff.mpr
  rw [existsOver_iff, existsOver_iff]
  constructor
  · rintro ⟨τ, a, e⟩; exact ⟨τ, a, h.fwd τ e⟩
  · rintro ⟨τ₀, a, e⟩
    obtain ⟨τ, g, d, k⟩ := h.defs τ₀ e
    refine ⟨fun v => if v ≤ n then τ v else σ v, fun v hv => ?_, ?_⟩
    · by_cases hn : v ≤ n
      · simp only [if_pos hn]
        rw [← a v hv]
        apply k v hn
        cases hp : P v
        · right
          cases v with
          | zero => left; rfl
          | succ w =>
            refine absurd (List.mem_filter.mpr ⟨List.mem_map.mpr ⟨w, mem_range hn, rfl⟩, ?_⟩) hv
            rw [hp]; rfl
        · left; rfl
      · simp only [if_neg hn]
    · refine cnf_congr (fun c hc l hl => ?_) (h.bwd τ g d)
      simp only [if_pos (inRange_iff h.range c hc l hl)]

/-- The projected counts are the same. -/
theorem Preprocessed.projCount_eq {n P F G ds} (h : Preprocessed n P F G ds) : projCount n P F = projCount n P G := by
  unfold projCount
  simp only [h.exists_eq]

/-! ### The definitions -/

theorem Def.clauses_ok {τ : Assign} {d : Def} (h : d.holds τ) : ∀ c ∈ d.clauses, Clause.eval c τ = true := by
  intro c hc
  cases d with
  | node v ls =>
    have h : τ v = ls.all (·.eval τ) := h
    cases List.mem_append.mp hc with
    | inl hc =>
      obtain ⟨l, hl, e⟩ := List.mem_map.mp hc
      subst e
      cases hv : τ v
      · exact Clause.eval_of_mem (List.mem_cons_self _ _) (by simp only [Lit.eval, hv]; rfl)
      · rw [hv] at h
        exact Clause.eval_of_mem (List.mem_cons_of_mem _ (List.mem_cons_self _ _)) (List.all_eq_true.mp h.symm l hl)
    | inr hc =>
      cases List.mem_singleton.mp hc
      cases hv : τ v
      · rw [hv] at h
        obtain ⟨l, hl, e⟩ := exists_of_all_false h.symm
        exact Clause.eval_of_mem (List.mem_cons_of_mem _ (List.mem_map_of_mem _ hl)) (by rw [Lit.eval_neg, e]; rfl)
      · exact Clause.eval_of_mem (List.mem_cons_self _ _) (by simp only [Lit.eval, hv]; rfl)
  | var v l =>
    have h : τ v = l.eval τ := h
    have hc : c = [⟨v, false⟩, l] ∨ c = [⟨v, true⟩, l.neg] := by simpa [Def.clauses] using hc
    cases hc with
    | inl e =>
      subst e
      cases hv : τ v
      · exact Clause.eval_of_mem (List.mem_cons_self _ _) (by simp only [Lit.eval, hv]; rfl)
      · exact Clause.eval_of_mem (List.mem_cons_of_mem _ (List.mem_cons_self _ _)) (by rw [← h, hv])
    | inr e =>
      subst e
      cases hv : τ v
      · exact Clause.eval_of_mem (List.mem_cons_of_mem _ (List.mem_cons_self _ _)) (by rw [Lit.eval_neg, ← h, hv]; rfl)
      · exact Clause.eval_of_mem (List.mem_cons_self _ _) (by simp only [Lit.eval, hv]; rfl)

/-- Which variables were not used yet: only those can be defined. -/
def isOpen (a : Array Bool) (v : Nat) : Bool := if h : v < a.size then a[v] else false

def close (a : Array Bool) (v : Nat) : Array Bool := if h : v < a.size then a.set ⟨v, h⟩ false else a

def closeAll : Array Bool → List Lit → Array Bool
  | a, [] => a
  | a, l :: ls => closeAll (close a l.var) ls

def closeCnf : Array Bool → Cnf → Array Bool
  | a, [] => a
  | a, c :: cs => closeCnf (closeAll a c) cs

theorem isOpen_iff {a : Array Bool} {v : Nat} : isOpen a v = true ↔ a[v]? = some true := by
  unfold isOpen
  split
  · rename_i h; rw [Array.getElem?_eq_getElem _ _ h]; simp
  · rename_i h; rw [Array.getElem?_len_le a (Nat.le_of_not_lt h)]; simp

theorem isOpen_close {a : Array Bool} {i v : Nat} (h : isOpen (close a i) v = true) : isOpen a v = true ∧ v ≠ i := by
  rw [isOpen_iff] at h ⊢
  unfold close at h
  split at h
  · rename_i hi
    by_cases e : i = v
    · subst e; rw [Array.getElem?_set_eq] at h; cases h
    · rw [Array.getElem?_set_ne a ⟨i, hi⟩ false e] at h; exact ⟨h, fun x => e x.symm⟩
  · rename_i hi
    exact ⟨h, fun e => hi (e ▸ lt_of_get h)⟩

theorem isOpen_closeAll : ∀ {ls : List Lit} {a : Array Bool} {v : Nat}, isOpen (closeAll a ls) v = true →
    isOpen a v = true ∧ ∀ l ∈ ls, v ≠ l.var
  | [], _, _, h => ⟨h, fun _ m => nomatch m⟩
  | l :: ls, a, v, h => by
    obtain ⟨h1, h2⟩ := isOpen_closeAll (ls := ls) h
    obtain ⟨h3, h4⟩ := isOpen_close h1
    refine ⟨h3, fun m hm => ?_⟩
    cases List.mem_cons.mp hm with
    | inl e => rw [e]; exact h4
    | inr e => exact h2 m e

theorem isOpen_closeCnf : ∀ {G : Cnf} {a : Array Bool} {v : Nat}, isOpen (closeCnf a G) v = true →
    isOpen a v = true ∧ ∀ c ∈ G, ∀ l ∈ c, v ≠ l.var
  | [], _, _, h => ⟨h, fun _ m => nomatch m⟩
  | c :: cs, a, v, h => by
    obtain ⟨h1, h2⟩ := isOpen_closeCnf (G := cs) h
    obtain ⟨h3, h4⟩ := isOpen_closeAll h1
    refine ⟨h3, fun d hd => ?_⟩
    cases List.mem_cons.mp hd with
    | inl e => rw [e]; exact h4
    | inr e => exact h2 d e

def avail (n : Nat) (P : Nat → Bool) (a : Array Bool) (v : Nat) : Bool := !P v && 1 ≤ v && v ≤ n && isOpen a v

/-- Why the variable cannot be defined. -/
def notAvail (n : Nat) (P : Nat → Bool) (v : Nat) : String :=
  if v = 0 || v > n then "is not in the input"
  else if P v then "is in the projection"
  else "is in the output, or was used or defined before"

/-- The largest variable after them, or which definition is wrong. -/
def checkDefs (n : Nat) (P : Nat → Bool) : Nat → Array Bool → Nat → List Def → Except String Nat
  | _, _, top, [] => .ok top
  | k, a, top, .node v ls :: ds =>
    if v = top + 1 then
      if ls.all (·.var ≤ top) then checkDefs n P (k + 1) (closeAll a ls) v ds
      else .error s!"definition {k}: new variable {v} has a variable above {top}"
    else .error s!"definition {k}: the new variable must be {top + 1}, not {v}"
  | k, a, top, .var v l :: ds =>
    if avail n P a v then
      if l.var ≤ top && l.var ≠ v then checkDefs n P (k + 1) (close (close a v) l.var) top ds
      else .error s!"definition {k}: variable {v} is defined by {l.var}, which is itself or not there"
    else .error s!"definition {k}: variable {v} {notAvail n P v}"

theorem avail_mono {n P a b v} (h : isOpen b v = true → isOpen a v = true) (e : avail n P a v = false) :
    avail n P b v = false := by
  cases hb : avail n P b v
  · rfl
  · simp only [avail, Bool.and_eq_true] at hb
    rw [← e]
    simp only [avail, Bool.and_eq_true]
    simp [hb.1, h hb.2]

theorem avail_closed {n P a v} (h : isOpen a v = true → False) : avail n P a v = false := by
  cases hb : avail n P a v
  · rfl
  · simp only [avail, Bool.and_eq_true] at hb
    exact (h hb.2).elim

theorem upd_eq (σ : Assign) (v : Nat) (b : Bool) : upd σ v b v = b := by simp [upd]
theorem upd_ne (σ : Assign) {v w : Nat} (b : Bool) (h : w ≠ v) : upd σ v b w = σ w := by simp [upd, h]

theorem checkDefs_ok {n : Nat} {P : Nat → Bool} : ∀ {ds : List Def} {k : Nat} {a : Array Bool} {top top' : Nat}, n ≤ top →
    checkDefs n P k a top ds = .ok top' → ∀ σ : Assign,
      ∃ τ, (∀ d ∈ ds, d.holds τ) ∧ ∀ v, v ≤ top → (avail n P a v = false ∨ ∀ l, Def.var v l ∉ ds) → τ v = σ v
  | [], _, _, _, _, _, _, σ => ⟨σ, ⟨fun d m => absurd m (List.not_mem_nil d), fun _ _ _ => rfl⟩⟩
  | .node v ls :: ds, k, a, top, top', hn, h, σ => by
    unfold checkDefs at h
    split at h
    · rename_i hv
      split at h
      · rename_i hls
        obtain ⟨τ, hd, ha⟩ := checkDefs_ok (by omega) h (upd σ v (ls.all (·.eval σ)))
        have old : ∀ u, u ≤ top → (avail n P (closeAll a ls) u = false ∨ ∀ l, Def.var u l ∉ ds) → τ u = σ u := fun u hu hc => by
          rw [ha u (by omega) hc, upd_ne _ _ (by omega)]
        refine ⟨τ, fun d m => ?_, fun u hu hc => old u hu (hc.imp (avail_mono fun x => (isOpen_closeAll x).1)
          fun h l m => h l (List.mem_cons_of_mem _ m))⟩
        cases List.mem_cons.mp m with
        | inr m => exact hd d m
        | inl e =>
          subst e
          show τ v = ls.all (·.eval τ)
          rw [ha v (Nat.le_refl _) (.inl <| by
            cases e : avail n P (closeAll a ls) v
            · rfl
            · simp only [avail, Bool.and_eq_true, decide_eq_true_eq] at e; omega), upd_eq]
          refine (all_congr fun l hl => lit_congr ?_).symm
          exact old _ (by simpa using List.all_eq_true.mp hls l hl)
            (.inl (avail_closed fun x => (isOpen_closeAll x).2 l hl rfl))
      · cases h
    · cases h
  | .var v l :: ds, k, a, top, top', hn, h, σ => by
    unfold checkDefs at h
    split at h
    · rename_i hv
      split at h
      · rename_i hl
        simp only [Bool.and_eq_true, decide_eq_true_eq] at hl
        have hvt : v ≤ top := by simp only [avail, Bool.and_eq_true, decide_eq_true_eq] at hv; omega
        obtain ⟨τ, hd, ha⟩ := checkDefs_ok hn h (upd σ v (l.eval σ))
        refine ⟨τ, fun d m => ?_, fun u hu hc => ?_⟩
        · cases List.mem_cons.mp m with
          | inr m => exact hd d m
          | inl e =>
            subst e
            show τ v = l.eval τ
            rw [ha v hvt (.inl (avail_closed fun x => (isOpen_close (isOpen_close x).1).2 rfl)), upd_eq]
            refine (lit_congr ?_).symm
            rw [ha l.var hl.1 (.inl (avail_closed fun x => (isOpen_close x).2 rfl)), upd_ne _ _ hl.2]
        · have hne : u ≠ v := fun e => by
            cases hc with
            | inl hc => rw [e, hv] at hc; cases hc
            | inr hc => exact hc l (e ▸ List.mem_cons_self _ _)
          rw [ha u hu (hc.imp (avail_mono fun x => (isOpen_close (isOpen_close x).1).1)
            fun h l m => h l (List.mem_cons_of_mem _ m)), upd_ne _ _ hne]
      · cases h
    · cases h

/-- The definitions for an output, or what is wrong. -/
def checkOutput (n : Nat) (P : Nat → Bool) (G : Cnf) (ds : List Def) : Except String Nat :=
  checkDefs n P 1 (closeCnf (mkArray (n + 1) true) G) n ds

theorem checkOutput_ok {n P G ds top} (hr : inRange n G = true) (h : checkOutput n P G ds = .ok top) (σ : Assign)
    (e : G.eval σ = true) : ∃ τ, G.eval τ = true ∧ (∀ d ∈ ds, d.holds τ) ∧
      ∀ v, v ≤ n → (P v = true ∨ v = 0 ∨ ∀ l, Def.var v l ∉ ds) → τ v = σ v := by
  obtain ⟨τ, hd, ha⟩ := checkDefs_ok (Nat.le_refl n) h σ
  refine ⟨τ, cnf_congr (fun c hc l hl => ?_) e, hd, fun v hv hp => ha v hv ?_⟩
  · exact ha _ (inRange_iff hr c hc l hl) (.inl <| avail_closed fun x => (isOpen_closeCnf x).2 c hc l hl rfl)
  · unfold avail
    rcases hp with hp | hp | hp
    · left; simp [hp]
    · left; simp [hp]
    · exact .inr hp

/-! ### The derived clauses -/

/-- Clauses with numbers that are true whenever `I` is. -/
def Good (I : Assign → Prop) := { db : Db // ∀ σ, I σ → DbOk σ db }

def Good.ofCnf (F : Cnf) : Good (fun σ => F.eval σ = true) := ⟨inputs F, fun _ h => inputs_ok h⟩

/-- Adds the clause, if the hints show it. Else what is wrong. -/
def Good.add {I : Assign → Prop} (db : Good I) (m : Marks) (id : Nat) (c : Clause) (hints : List Nat) :
    Except String (Good I × Marks) :=
  match h : lookup db.1 hints with
  | none => .error s!"step {id}: {noHint (Db.there db.1) hints}"
  | some cs =>
    match hr : rup (assume m.clear c) cs with
    | (false, m) =>
      .error s!"step {id}: {showLits c} does not follow from its hints: {whyNot (assume m.clear c) (hints.zip cs)}"
    | (true, m') =>
      match hi : insert db.1 id c with
      | none => .error (badId id)
      | some db' => .ok (⟨db', fun σ s => insert_ok (db.2 σ s)
          (rup_sound (m := m) (by rw [hr]) (lookup_ok (db.2 σ s) h)) hi⟩, m')

/-- The clauses with these numbers, as a tail call: an output can have very many. -/
def gather (db : Db) : List Nat → Array Clause → Option Cnf
  | [], acc => some acc.toList
  | i :: is, acc =>
    match db[i]? with
    | some (some c) => gather db is (acc.push c)
    | _ => none

theorem gather_ok {db : Db} {τ : Assign} (h : DbOk τ db) : ∀ {ids : List Nat} {acc : Array Clause} {G : Cnf},
    (∀ c ∈ acc.data, Clause.eval c τ = true) → gather db ids acc = some G → Cnf.eval G τ = true
  | [], acc, _, ha, e => by
    unfold gather at e
    cases e
    rw [Array.toList_eq]
    exact List.all_eq_true.mpr ha
  | i :: is, acc, G, ha, e => by
    unfold gather at e
    split at e
    · rename_i c hc
      refine gather_ok h (fun d hd => ?_) e
      rw [Array.push_data, List.mem_append] at hd
      cases hd with
      | inl hd => exact ha d hd
      | inr hd => rw [List.mem_singleton.mp hd]; exact h i c hc
    · cases e

theorem gather_true {I : Assign → Prop} {db : Good I} {ids : List Nat} {G : Cnf} (h : gather db.1 ids #[] = some G)
    {σ : Assign} (s : I σ) : Cnf.eval G σ = true :=
  gather_ok (db.2 σ s) (fun c hc => absurd hc (List.not_mem_nil c)) h

/-- Is each clause of `F` there, or one with fewer literals? Number 0 is for a tautology. If not, which. -/
def covers (name : Nat → String) (db : Db) : Nat → Marks → Cnf → List Nat → Option String
  | _, _, [], [] => none
  | k, _, [], _ => some s!"there are only {k - 1} clauses to show, but more numbers"
  | k, _, _ :: _, [] => some s!"there are only {k - 1} numbers, there is none for {name k}"
  | k, m, c :: F, id :: ids =>
    if id = 0 then if tautology c then covers name db (k + 1) m F ids else some s!"{name k} is not a tautology"
    else match db[id]? with
      | some (some d) =>
        match rup (assume m.clear c) [d] with
        | (true, m) => covers name db (k + 1) m F ids
        | (false, _) => some s!"{name k}: clause {id} has a literal that is not in it"
      | _ => some s!"{name k}: there is no clause {id}"

theorem covers_ok {name : Nat → String} {db : Db} {τ : Assign} (h : DbOk τ db) : ∀ {F : Cnf} {ids : List Nat} {k : Nat} {m : Marks},
    covers name db k m F ids = none → F.eval τ = true
  | [], _, _, _, _ => rfl
  | _ :: _, [], _, _, e => by unfold covers at e; cases e
  | c :: F, id :: ids, k, m, e => by
    have both : Clause.eval c τ = true → Cnf.eval F τ = true → Cnf.eval (c :: F) τ = true := fun a b => by
      show (Clause.eval c τ && Cnf.eval F τ) = true
      rw [a, b]; rfl
    unfold covers at e
    split at e
    · split at e
      · rename_i ht; exact both (tautology_ok ht τ) (covers_ok h e)
      · cases e
    · split at e
      · rename_i d hd
        split at e
        · rename_i m' hr
          refine both (rup_sound (m := m) (by rw [hr]) fun x hx => ?_) (covers_ok h e)
          rw [List.mem_singleton.mp hx]; exact h id d hd
        · cases e
      · cases e

/-- The output and the clauses of the definitions. -/
def Good.ofOutput (G : Cnf) (ds : List Def) : Good (fun τ => G.eval τ = true ∧ ∀ d ∈ ds, d.holds τ) :=
  ⟨inputs (G ++ ds.bind Def.clauses), fun _ ⟨g, h⟩ => inputs_ok (by
    refine List.all_eq_true.mpr fun c hc => ?_
    cases List.mem_append.mp hc with
    | inl hc => exact List.all_eq_true.mp g c hc
    | inr hc =>
      obtain ⟨d, hd, hc⟩ := List.mem_bind.mp hc
      exact Def.clauses_ok (h d hd) c hc)⟩

theorem preprocessed {name n P F G ds top ids ids' k m}
    {db : Good (fun σ => F.eval σ = true)} {db' : Good (fun τ => G.eval τ = true ∧ ∀ d ∈ ds, d.holds τ)}
    (hF : inRange n F = true) (hG : inRange n G = true) (fwd : gather db.1 ids #[] = some G)
    (defs : checkOutput n P G ds = .ok top) (bwd : covers name db'.1 k m F ids' = none) : Preprocessed n P F G ds where
  fwd := fun _ h => gather_true fwd h
  bwd := fun τ g d => covers_ok (db'.2 τ ⟨g, d⟩) bwd
  defs := checkOutput_ok hG defs
  range := hF

end Arjun
end Certify
