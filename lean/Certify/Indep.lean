-- SPDX-License-Identifier: MIT

/-
Changes of the projection set of a CNF. `Det.projCount_eq`: variables that are determined by the others can be dropped
or added. `Flips.projCount_eq`: a variable that can always be flipped, together with some outside of the projection, only
doubles the count.
-/
import Certify.Arjun
import Certify.Hide

namespace Certify
namespace Arjun
open Hide (vars mem_vars)

/-- Models of `F` that agree on `Q` agree on `P`. -/
def Det (n : Nat) (F : Cnf) (Q P : Nat → Bool) : Prop :=
  ∀ σ τ : Assign, F.eval σ = true → F.eval τ = true → (∀ v ∈ vars n, Q v = true → σ v = τ v) →
    ∀ v ∈ vars n, P v = true → σ v = τ v

def Sub (n : Nat) (Q P : Nat → Bool) : Prop := ∀ v ∈ vars n, Q v = true → P v = true

theorem projCount_def (n : Nat) (P : Nat → Bool) (F : Cnf) :
    projCount n P F = count ((vars n).filter P) (existsOver ((vars n).filter (!P ·)) F.eval) (fun _ => false) := rfl

theorem projCount_congr {n : Nat} {P Q : Nat → Bool} (F : Cnf) (h : ∀ v ∈ vars n, P v = Q v) :
    projCount n P F = projCount n Q F := by
  rw [projCount_def, projCount_def, List.filter_congr h, List.filter_congr (p := (!P ·)) (q := (!Q ·)) fun v m => congrArg _ (h v m)]

theorem fresh_vars (n : Nat) : Fresh (vars n) := fresh_range n

theorem vars_succ (k : Nat) : vars (k + 1) = vars k ++ [k + 1] := by
  have key : ∀ (k : Nat) (l : List Nat), List.range.loop k l = List.range.loop k [] ++ l := by
    intro k
    induction k with
    | zero => exact fun _ => rfl
    | succ k ih =>
      intro l
      show List.range.loop k (k :: l) = List.range.loop k [k] ++ l
      rw [ih (k :: l), ih [k], List.append_assoc]; rfl
  show (List.range.loop k [k]).map (· + 1) = _
  rw [key k [k], List.map_append]; rfl

theorem count_upd {f : Assign → Bool} {x : Nat} {b : Bool} : ∀ {V : List Nat} {σ : Assign}, x ∉ V →
    count V f (upd σ x b) = count V (fun ρ => f (upd ρ x b)) σ
  | [], _, _ => rfl
  | v :: V, σ, h => by
    have hv : x ≠ v := fun e => h (e ▸ List.mem_cons_self _ _)
    have hV : x ∉ V := fun m => h (List.mem_cons_of_mem _ m)
    simp only [count, upd_comm σ hv, count_upd hV]

/-- One variable `x` less. -/
structure Less (n : Nat) (P Q : Nat → Bool) (x : Nat) : Prop where
  mem : x ∈ vars n
  before : P x = true
  after : Q x = false
  same : ∀ v, v ≠ x → Q v = P v

theorem Less.split {n P Q x} (h : Less n P Q x) (F : Cnf) :
    projCount n P F =
      count ((vars n).filter Q) (fun ρ => existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x true)) (fun _ => false) +
      count ((vars n).filter Q) (fun ρ => existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x false)) (fun _ => false) := by
  have hx : x ∉ (vars n).filter Q := fun m => by rw [List.mem_filter, h.after] at m; exact absurd m.2 Bool.false_ne_true
  rw [projCount_def, count_perm (Hide.perm_filter h.after h.before h.same (fresh_vars n) h.mem)]
  simp only [count, count_upd hx]

theorem Less.exists_iff {n P Q x} (h : Less n P Q x) (F : Cnf) (ρ : Assign) :
    existsOver ((vars n).filter (!Q ·)) F.eval ρ =
      (existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x true) || existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x false)) := by
  have up : ∀ v, v ∉ (vars n).filter (!Q ·) → v ∉ (vars n).filter (!P ·) ∧ v ≠ x := fun v hv => by
    have hne : v ≠ x := fun e => hv (List.mem_filter.mpr ⟨e ▸ h.mem, by rw [e, h.after]; rfl⟩)
    exact ⟨fun m => hv (by rw [List.mem_filter, h.same v hne]; exact List.mem_filter.mp m), hne⟩
  apply Bool.eq_iff_iff.mpr
  rw [Bool.or_eq_true, existsOver_iff, existsOver_iff, existsOver_iff]
  constructor
  · rintro ⟨τ, a, e⟩
    have key : ∀ v, v ∉ (vars n).filter (!P ·) → τ v = upd ρ x (τ x) v := fun v hv => by
      by_cases e : v = x
      · subst e; exact (upd_eq ρ v _).symm
      · rw [upd_ne _ _ e]
        exact a v fun m => hv (by rw [List.mem_filter, ← h.same v e]; exact List.mem_filter.mp m)
    cases hx : τ x
    · right; rw [hx] at key; exact ⟨τ, key, e⟩
    · left; rw [hx] at key; exact ⟨τ, key, e⟩
  · rintro (⟨τ, a, e⟩ | ⟨τ, a, e⟩) <;>
      exact ⟨τ, fun v hv => by rw [a v (up v hv).1, upd_ne _ _ (up v hv).2], e⟩

theorem Less.exclusive {n P Q x} (h : Less n P Q x) {F : Cnf}
    (d : ∀ σ τ : Assign, F.eval σ = true → F.eval τ = true → (∀ v ∈ vars n, Q v = true → σ v = τ v) → σ x = τ x) (ρ : Assign) :
    (existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x true) && existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x false)) = false := by
  cases e1 : existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x true)
  · rfl
  cases e2 : existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x false)
  · rfl
  obtain ⟨σ, a, f⟩ := (existsOver_iff _ _).mp e1
  obtain ⟨τ, b, g⟩ := (existsOver_iff _ _).mp e2
  have out : ∀ v, P v = true → v ∉ (vars n).filter (!P ·) := fun v hv m => by
    have := (List.mem_filter.mp m).2; rw [hv] at this; exact absurd this Bool.false_ne_true
  have := d σ τ f g fun v _ hv => by
    have hne : v ≠ x := fun e => by rw [e, h.after] at hv; cases hv
    have hp : P v = true := by rw [← h.same v hne]; exact hv
    rw [a v (out v hp), b v (out v hp), upd_ne _ _ hne, upd_ne _ _ hne]
  rw [a x (out x h.before), b x (out x h.before), upd_eq, upd_eq] at this
  cases this

theorem Less.determined {n P Q x} (h : Less n P Q x) {F : Cnf}
    (d : ∀ σ τ : Assign, F.eval σ = true → F.eval τ = true → (∀ v ∈ vars n, Q v = true → σ v = τ v) → σ x = τ x) :
    projCount n P F = projCount n Q F := by
  rw [h.split F, ← count_or (h.exclusive d), projCount_def]
  congr 1; funext ρ; exact (h.exists_iff F ρ).symm

theorem Less.free {n P Q x} (h : Less n P Q x) {F : Cnf} {fl : Assign → Assign}
    (keeps : ∀ σ, F.eval σ = true → F.eval (fl σ) = true) (flips : ∀ σ, fl σ x = !σ x)
    (others : ∀ σ v, v ∉ (vars n).filter (!P ·) → v ≠ x → fl σ v = σ v) :
    projCount n P F = 2 * projCount n Q F := by
  have key : ∀ (b : Bool) (ρ : Assign),
      existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x b) = existsOver ((vars n).filter (!Q ·)) F.eval ρ := by
    intro b ρ
    have imp : ∀ b c, existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x b) = true →
        existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x c) = true := by
      intro b c e
      have hx : x ∉ (vars n).filter (!P ·) := fun m => by
        have := (List.mem_filter.mp m).2; rw [h.before] at this; exact absurd this Bool.false_ne_true
      obtain ⟨τ, a, f⟩ := (existsOver_iff _ _).mp e
      by_cases hbc : b = c
      · rw [← hbc]; exact e
      · refine (existsOver_iff _ _).mpr ⟨fl τ, fun v hv => ?_, keeps τ f⟩
        by_cases hv' : v = x
        · subst hv'
          rw [flips, a v hx, upd_eq, upd_eq]
          cases b <;> cases c <;> simp_all
        · rw [others τ v hv hv', a v hv, upd_ne _ _ hv', upd_ne _ _ hv']
    rw [h.exists_iff F ρ]
    have h1 := imp true false
    have h2 := imp false true
    cases e1 : existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x true) <;>
      cases e2 : existsOver ((vars n).filter (!P ·)) F.eval (upd ρ x false) <;> cases b <;> simp_all
  rw [h.split F, projCount_def]
  simp only [key]
  exact (Nat.two_mul _).symm

/-- `P` without those of the first `k` variables that are not in `Q`. -/
def upTo (P Q : Nat → Bool) (k v : Nat) : Bool := P v && (Q v || decide (k < v))

theorem upTo_less {n k : Nat} {P Q : Nat → Bool} (hk : k < n) (hp : P (k + 1) = true) (hq : Q (k + 1) = false) :
    Less n (upTo P Q k) (upTo P Q (k + 1)) (k + 1) where
  mem := mem_vars.mpr ⟨by omega, by omega⟩
  before := by simp [upTo, hp]
  after := by simp [upTo, hq]
  same := fun v hv => by
    have : decide (k + 1 < v) = decide (k < v) := decide_eq_decide.mpr ⟨fun _ => by omega, fun _ => by omega⟩
    simp only [upTo, this]

theorem upTo_same {k : Nat} {P Q : Nat → Bool} (h : ¬(P (k + 1) = true ∧ Q (k + 1) = false)) (v : Nat) :
    upTo P Q (k + 1) v = upTo P Q k v := by
  by_cases e : v = k + 1
  · subst e
    unfold upTo
    cases hp : P (k + 1)
    · rfl
    · cases hq : Q (k + 1)
      · exact absurd ⟨hp, hq⟩ h
      · rfl
  · have : decide (k + 1 < v) = decide (k < v) := decide_eq_decide.mpr ⟨fun _ => by omega, fun _ => by omega⟩
    simp only [upTo, this]

theorem upTo_zero {n : Nat} {P Q : Nat → Bool} : ∀ v ∈ vars n, upTo P Q 0 v = P v := fun v hv => by
  simp [upTo, (mem_vars.mp hv).1]

theorem upTo_all {n : Nat} {P Q : Nat → Bool} (s : Sub n Q P) : ∀ v ∈ vars n, upTo P Q n v = Q v := fun v hv => by
  have : ¬ n < v := by have := (mem_vars.mp hv).2; omega
  cases hq : Q v
  · simp [upTo, hq, this]
  · simp [upTo, hq, s v hv hq]

theorem Det.projCount_eq {n : Nat} {F : Cnf} {P Q : Nat → Bool} (s : Sub n Q P) (d : Det n F Q P) :
    projCount n P F = projCount n Q F := by
  have key : ∀ k, k ≤ n → projCount n P F = projCount n (upTo P Q k) F := by
    intro k
    induction k with
    | zero => exact fun _ => projCount_congr F fun v m => (upTo_zero v m).symm
    | succ k ih =>
      intro hk
      rw [ih (by omega)]
      by_cases h : P (k + 1) = true ∧ Q (k + 1) = false
      · refine (upTo_less (by omega) h.1 h.2).determined fun σ τ f g a => ?_
        refine d σ τ f g (fun v m q => a v m ?_) _ (mem_vars.mpr ⟨by omega, hk⟩) h.1
        simp [upTo, q, s v m q]
      · exact projCount_congr F fun v _ => (upTo_same h v).symm
  rw [key n (Nat.le_refl n)]
  exact projCount_congr F (upTo_all s)

/-- The counter can also use only some of the variables that were added. -/
theorem Det.between {n : Nat} {F : Cnf} {P Q T : Nat → Bool} (d : Det n F Q P) (h1 : Sub n Q T) (h2 : Sub n T P) :
    projCount n T F = projCount n Q F :=
  Det.projCount_eq h1 fun σ τ f g a v m t => d σ τ f g a v m (h2 v m t)

/-! ### The check for determined variables: two copies of the CNF that share `Q` -/

def copyLit (n : Nat) (Q : Nat → Bool) (l : Lit) : Lit := if Q l.var && decide (0 < l.var) then l else ⟨n + 1 + l.var, l.pos⟩

def twice (n : Nat) (Q : Nat → Bool) (F : Cnf) : Cnf := F ++ F.map (·.map (copyLit n Q))

def both (n : Nat) (σ τ : Assign) (v : Nat) : Bool := if v ≤ n then σ v else τ (v - (n + 1))

theorem twice_ok {n : Nat} {Q : Nat → Bool} {F : Cnf} {σ τ : Assign} (r : inRange n F = true) (f : F.eval σ = true)
    (g : F.eval τ = true) (a : ∀ v ∈ vars n, Q v = true → σ v = τ v) : (twice n Q F).eval (both n σ τ) = true := by
  refine List.all_eq_true.mpr fun c hc => ?_
  cases List.mem_append.mp hc with
  | inl hc => exact List.all_eq_true.mp (cnf_congr (fun c hc l hl => if_pos (inRange_iff r c hc l hl)) f) c hc
  | inr hc =>
    obtain ⟨d, hd, e⟩ := List.mem_map.mp hc
    subst e
    obtain ⟨l, hl, e⟩ := List.any_eq_true.mp (List.all_eq_true.mp g d hd)
    refine List.any_eq_true.mpr ⟨copyLit n Q l, List.mem_map_of_mem _ hl, ?_⟩
    rw [← e]
    unfold copyLit
    have hr := inRange_iff r d hd l hl
    split
    · rename_i h
      simp only [Bool.and_eq_true, decide_eq_true_eq] at h
      refine lit_congr ?_
      rw [← a l.var (mem_vars.mpr ⟨h.2, hr⟩) h.1]
      exact if_pos hr
    · show (both n σ τ (n + 1 + l.var) == l.pos) = (τ l.var == l.pos)
      rw [both, if_neg (by omega), Nat.add_sub_cancel_left]

/-- The variables of `P` that are not in `Q`. -/
def missing (n : Nat) (Q P : Nat → Bool) : List Nat := (vars n).filter fun v => P v && !Q v

def equal (n v : Nat) : Cnf := [[⟨v, false⟩, ⟨n + 1 + v, true⟩], [⟨v, true⟩, ⟨n + 1 + v, false⟩]]

theorem det_ok {n : Nat} {F : Cnf} {Q P : Nat → Bool} (r : inRange n F = true)
    (h : ∀ ρ, (twice n Q F).eval ρ = true → Cnf.eval ((missing n Q P).bind (equal n)) ρ = true) : Det n F Q P := by
  intro σ τ f g a v m p
  cases q : Q v
  · have hv : v ∈ missing n Q P := List.mem_filter.mpr ⟨m, by rw [p, q]; rfl⟩
    have e := h _ (twice_ok r f g a)
    have mem : ∀ c ∈ equal n v, Clause.eval c (both n σ τ) = true := fun c hc =>
      List.all_eq_true.mp e c (List.mem_bind.mpr ⟨v, hv, hc⟩)
    have h1 := mem _ (List.mem_cons_self _ _)
    have h2 := mem _ (List.mem_cons_of_mem _ (List.mem_cons_self _ _))
    have e1 : both n σ τ v = σ v := if_pos (mem_vars.mp m).2
    have e2 : both n σ τ (n + 1 + v) = τ v := by rw [both, if_neg (by omega), Nat.add_sub_cancel_left]
    simp only [Clause.eval, List.any, Lit.eval, e1, e2] at h1 h2
    cases hs : σ v <;> cases ht : τ v <;> simp_all
  · exact a v m q

/-! ### The check for free variables. `cls`: each variable is in one class, or in none, 0 -/

def flip (cls : Nat → Nat) (i : Nat) (σ : Assign) (v : Nat) : Bool := if cls v = i then !σ v else σ v

def flipClause (cls : Nat → Nat) (i : Nat) (c : Clause) : Clause := c.map fun l => if cls l.var = i then l.neg else l

theorem flipClause_eval (cls : Nat → Nat) (i : Nat) (σ : Assign) : ∀ c : Clause,
    Clause.eval (flipClause cls i c) σ = Clause.eval c (flip cls i σ)
  | [] => rfl
  | l :: c => by
    have ih := flipClause_eval cls i σ c
    unfold Clause.eval flipClause at ih ⊢
    rw [List.map, List.any, List.any, ih]
    congr 1
    split
    · rename_i h
      rw [Lit.eval_neg]
      unfold Lit.eval flip
      rw [if_pos h]
      cases σ l.var <;> cases l.pos <;> rfl
    · rename_i h
      unfold Lit.eval flip
      rw [if_neg h]

/-- The classes of the literals, each once. -/
def classes (cls : Nat → Nat) : Clause → List Nat → List Nat
  | [], acc => acc
  | l :: c, acc => classes cls c (if cls l.var = 0 || acc.contains (cls l.var) then acc else cls l.var :: acc)

theorem classes_mem {cls : Nat → Nat} {i : Nat} (hi : i ≠ 0) : ∀ {c : Clause} {acc : List Nat},
    (i ∈ acc ∨ ∃ l ∈ c, cls l.var = i) → i ∈ classes cls c acc
  | [], acc, h => h.resolve_right fun ⟨_, m, _⟩ => nomatch m
  | l :: c, acc, h => by
    unfold classes
    apply classes_mem hi
    rcases h with h | ⟨k, m, e⟩
    · left; split
      · exact h
      · exact List.mem_cons_of_mem _ h
    · cases List.mem_cons.mp m with
      | inr m => exact .inr ⟨k, m, e⟩
      | inl m =>
        subst m
        left; split
        · rename_i h
          simp only [Bool.or_eq_true, decide_eq_true_eq] at h
          rcases h with h | h
          · exact absurd (e ▸ h) hi
          · rw [← e]; simpa using h
        · rw [← e]; exact List.mem_cons_self _ _

/-- Each clause, with each of its classes flipped. -/
def flipped (cls : Nat → Nat) (F : Cnf) : Cnf := F.bind fun c => (classes cls c []).map (flipClause cls · c)

theorem flipped_ok {cls : Nat → Nat} {F : Cnf} (h : ∀ σ, F.eval σ = true → (flipped cls F).eval σ = true) {i : Nat}
    (hi : i ≠ 0) (σ : Assign) (f : F.eval σ = true) : F.eval (flip cls i σ) = true := by
  refine List.all_eq_true.mpr fun c hc => ?_
  by_cases m : ∃ l ∈ c, cls l.var = i
  · show Clause.eval c _ = true
    rw [← flipClause_eval]
    exact List.all_eq_true.mp (h σ f) _ (List.mem_bind.mpr ⟨c, hc, List.mem_map_of_mem (flipClause cls · c) (classes_mem hi (.inr m))⟩)
  · obtain ⟨l, hl, e⟩ := List.any_eq_true.mp (List.all_eq_true.mp f c hc)
    exact List.any_eq_true.mpr ⟨l, hl, by rw [lit_congr (if_neg fun e => m ⟨l, hl, e⟩)]; exact e⟩

/-- What is needed of the classes: a class is within the CNF, and `rep` gives its only variable in `P`. -/
structure ClassesOk (n : Nat) (P : Nat → Bool) (cls rep : Nat → Nat) : Prop where
  mem : ∀ v, cls v ≠ 0 → v ∈ vars n
  rep : ∀ v ∈ vars n, P v = true → cls v ≠ 0 → rep (cls v) = v

def notFree (P : Nat → Bool) (cls : Nat → Nat) (v : Nat) : Bool := P v && cls v == 0

theorem Flips.projCount_eq {n : Nat} {F : Cnf} {P : Nat → Bool} {cls rep : Nat → Nat} (ok : ClassesOk n P cls rep)
    (h : ∀ σ, F.eval σ = true → (flipped cls F).eval σ = true) :
    projCount n P F = 2 ^ ((vars n).filter fun v => P v && cls v != 0).length * projCount n (notFree P cls) F := by
  have len : ∀ k, k ≤ n → projCount n P F =
      2 ^ ((vars k).filter fun v => P v && cls v != 0).length * projCount n (upTo P (notFree P cls) k) F := by
    intro k
    induction k with
    | zero => exact fun _ => by rw [projCount_congr F fun v m => (upTo_zero v m).symm]; exact (Nat.one_mul _).symm
    | succ k ih =>
      intro hk
      rw [ih (by omega), vars_succ, List.filter_append, List.length_append]
      by_cases hc : P (k + 1) = true ∧ cls (k + 1) ≠ 0
      · have hq : notFree P cls (k + 1) = false := by simp [notFree, hc.2]
        have less := upTo_less (n := n) (k := k) (by omega) hc.1 hq
        have mem : k + 1 ∈ vars n := less.mem
        rw [less.free (fl := flip cls (cls (k + 1))) (flipped_ok h hc.2) (fun σ => if_pos rfl) (fun σ v hv hne => if_neg fun e => ?_)]
        · have : ([k + 1].filter fun v => P v && cls v != 0) = [k + 1] := by
            have : (cls (k + 1) != 0) = true := bne_iff_ne _ _ |>.mpr hc.2
            simp [List.filter, hc.1, this]
          rw [this, List.length_singleton, Nat.pow_succ, Nat.mul_assoc]
        · have hc0 : cls v ≠ 0 := by rw [e]; exact hc.2
          have hm := ok.mem v hc0
          apply hv
          refine List.mem_filter.mpr ⟨hm, ?_⟩
          cases hp : P v
          · simp [upTo, hp]
          · have h1 := ok.rep v hm hp hc0
            rw [e, ok.rep _ mem hc.1 hc.2] at h1
            exact absurd h1.symm hne
      · have hq : ¬(P (k + 1) = true ∧ notFree P cls (k + 1) = false) := fun ⟨a, b⟩ => hc ⟨a, fun e => by simp [notFree, a, e] at b⟩
        have : ([k + 1].filter fun v => P v && cls v != 0) = [] := by
          cases hp : P (k + 1)
          · simp [List.filter, hp]
          · have : cls (k + 1) = 0 := Decidable.byContradiction fun e => hc ⟨hp, e⟩
            simp [List.filter, hp, this]
        rw [this, projCount_congr F fun v _ => upTo_same hq v]; rfl
  rw [len n (Nat.le_refl n), projCount_congr F (upTo_all fun v _ q => by simp only [notFree, Bool.and_eq_true] at q; exact q.1)]

/-! ### The checks -/

def inSet (a : Array Bool) (v : Nat) : Bool := a.getD v false

def ofVars (n : Nat) (vs : List Nat) : Array Bool := vs.foldl (fun a v => a.setD v true) (mkArray (n + 1) false)

/-- The first variable of `Q` that is not in `P`. -/
def outside (n : Nat) (Q P : Nat → Bool) : Option Nat := (vars n).find? fun v => Q v && !P v

theorem outside_none {n : Nat} {Q P : Nat → Bool} (h : outside n Q P = none) : Sub n Q P := fun v m q => by
  have := List.find?_eq_none.mp h v m
  cases p : P v
  · simp [q, p] at this
  · rfl

theorem change_ok {n : Nat} {F : Cnf} {small big : Nat → Bool} {k ids m} (r : inRange n F = true)
    {db : Good (fun ρ => (twice n small F).eval ρ = true)} {name}
    (c : covers name db.1 k m ((missing n small big).bind (equal n)) ids = none) : Det n F small big :=
  det_ok r fun ρ h => covers_ok (db.2 ρ h) c

/-- The class of each variable. The first one of each is the one in the projection. -/
def classOf (n : Nat) (a : Array Nat) (v : Nat) : Nat := if 0 < v && v ≤ n then a.getD v 0 else 0

def firstOf (reps : Array Nat) (i : Nat) : Nat := reps.getD i 0

/-- A variable of the projection that is not the first one of its class. -/
def wrongClass (n : Nat) (P : Nat → Bool) (cls rep : Nat → Nat) : Option Nat :=
  (vars n).find? fun v => P v && cls v != 0 && rep (cls v) != v

theorem wrongClass_none {n : Nat} {P : Nat → Bool} {a : Array Nat} {rep : Nat → Nat}
    (h : wrongClass n P (classOf n a) rep = none) : ClassesOk n P (classOf n a) rep where
  mem := fun v hv => by
    unfold classOf at hv
    split at hv
    · rename_i h; simpa [mem_vars] using h
    · exact absurd rfl hv
  rep := fun v m p c => by
    have := List.find?_eq_none.mp h v m
    have c' : (classOf n a v != 0) = true := bne_iff_ne _ _ |>.mpr c
    simpa [p, c'] using this

theorem free_ok {n : Nat} {F : Cnf} {P : Nat → Bool} {a : Array Nat} {rep : Nat → Nat} {k ids m name}
    (w : wrongClass n P (classOf n a) rep = none) {db : Good (fun σ => F.eval σ = true)}
    (c : covers name db.1 k m (flipped (classOf n a) F) ids = none) :
    projCount n P F = 2 ^ ((vars n).filter fun v => P v && classOf n a v != 0).length * projCount n (notFree P (classOf n a)) F :=
  Flips.projCount_eq (wrongClass_none w) fun σ h => covers_ok (db.2 σ h) c

end Arjun
end Certify
