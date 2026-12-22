import Certify.Count

/-! What all methods that count without a circuit share. A constraint is a disjunction of parity
forms, so clauses and parity equations are both constraints. -/

namespace Certify

/-- True if an odd number of `vars` is true, the other way round with `flip`. -/
structure Form where
  vars : List Nat
  flip : Bool
deriving DecidableEq, Repr

def parity (σ : Assign) : List Nat → Bool
  | [] => false
  | v :: vs => xor (σ v) (parity σ vs)

namespace Form
def eval (f : Form) (σ : Assign) : Bool := xor (parity σ f.vars) f.flip
def not (f : Form) : Form := ⟨f.vars, !f.flip⟩
end Form

abbrev Con := List Form

def Con.eval (c : Con) (σ : Assign) : Bool := c.any (·.eval σ)
def Con.within (c : Con) (p : Nat → Bool) : Bool := c.all fun f => f.vars.all p
def evalAll (R : List Con) (σ : Assign) : Bool := R.all (Con.eval · σ)

def occurs (x : Nat) : List Nat → Nat
  | [] => 0
  | v :: vs => (if v = x then 1 else 0) + occurs x vs

def Lit.form (l : Lit) : Form := ⟨[l.var], !l.pos⟩
def Clause.con (c : Clause) : Con := c.map Lit.form

inductive Tree where
  /-- No constraint is left: all variables are free. -/
  | done
  /-- A constraint is false. -/
  | zero
  /-- Constraint `i` is a single form, which gives the value of `x`. -/
  | elim (x i : Nat) (t : Tree)
  /-- `f` is true, or false. -/
  | split (f : Form) (yes no : Tree)
  /-- Without constraint `i`, minus where it fails. -/
  | sub (i : Nat) (without fails : Tree)
  /-- The constraints over the variables `vs`, times the others. -/
  | parts (vs : List Nat) (first second : Tree)

/-- A constraint that follows from earlier ones. The variables of `scope` are set in order, first to
true, then to false; when all are set and `con` is false, the next hint is an earlier constraint
that is false too. -/
structure Add where
  con : Con
  scope : List Nat
  hints : List Nat

/-- Constraints equivalent to a CNF. They are numbered from 1: the clauses, then `adds`. -/
structure Rewrite where
  adds : List Add
  /-- The numbers of the new constraints, in order. -/
  keep : List Nat
  /-- For each clause that is not kept, a kept constraint that is false whenever the clause is;
  0 for a clause that is always true. -/
  drops : List (Nat × Nat)

theorem parity_append (σ : Assign) : ∀ (v w : List Nat), parity σ (v ++ w) = xor (parity σ v) (parity σ w)
  | [], w => by simp [parity]
  | x :: v, w => by
    show xor (σ x) (parity σ (v ++ w)) = xor (xor (σ x) (parity σ v)) (parity σ w)
    rw [parity_append σ v w, Bool.xor_assoc]

theorem parity_reverse (σ : Assign) : ∀ v : List Nat, parity σ v.reverse = parity σ v
  | [] => rfl
  | x :: v => by
    rw [List.reverse_cons, parity_append, parity_reverse σ v]
    simp [parity, Bool.xor_comm]

theorem Form.eval_not (f : Form) (σ : Assign) : f.not.eval σ = !f.eval σ := by
  unfold Form.eval Form.not; cases parity σ f.vars <;> cases f.flip <;> rfl

theorem parity_upd_other {σ : Assign} {x : Nat} {b : Bool} : ∀ {vs : List Nat}, x ∉ vs →
    parity (upd σ x b) vs = parity σ vs
  | [], _ => rfl
  | v :: vs, h => by
    have h1 : v ≠ x := fun e => h (e ▸ List.mem_cons_self _ _)
    simp only [parity, parity_upd_other fun m => h (List.mem_cons_of_mem _ m), upd, if_neg h1]

theorem occurs_pos {x : Nat} : ∀ {vs : List Nat}, x ∈ vs → 0 < occurs x vs
  | v :: vs, h => by
    unfold occurs
    cases List.mem_cons.mp h with
    | inl e => rw [if_pos e.symm]; omega
    | inr h => have := occurs_pos h; omega

theorem parity_upd_once {σ : Assign} {x : Nat} : ∀ {vs : List Nat}, occurs x vs = 1 →
    parity (upd σ x true) vs = !parity (upd σ x false) vs
  | [], h => by cases h
  | v :: vs, h => by
    unfold occurs at h
    by_cases e : v = x
    · subst e
      rw [if_pos rfl] at h
      have : v ∉ vs := fun m => by have := occurs_pos m; omega
      simp [parity, parity_upd_other this, upd]
    · rw [if_neg e, Nat.zero_add] at h
      simp only [parity, parity_upd_once h, upd, if_neg e]
      cases σ v <;> cases parity (upd σ x false) vs <;> rfl

theorem parity_agree {σ τ : Assign} : ∀ {vs : List Nat}, (∀ v ∈ vs, σ v = τ v) → parity σ vs = parity τ vs
  | [], _ => rfl
  | v :: vs, h => by
    simp only [parity, h v (List.mem_cons_self _ _), parity_agree fun w m => h w (List.mem_cons_of_mem _ m)]

theorem Con.eval_agree {σ τ : Assign} {c : Con} (h : ∀ f ∈ c, ∀ v ∈ f.vars, σ v = τ v) :
    c.eval σ = c.eval τ := by
  unfold Con.eval
  induction c with
  | nil => rfl
  | cons f c ih =>
    simp only [List.any_cons]
    rw [ih fun g m => h g (List.mem_cons_of_mem _ m)]
    unfold Form.eval
    rw [parity_agree (h f (List.mem_cons_self _ _))]

theorem Con.within_iff {c : Con} {p : Nat → Bool} : c.within p = true ↔ ∀ f ∈ c, ∀ v ∈ f.vars, p v = true := by
  simp [Con.within, List.all_eq_true]

theorem evalAll_iff {R : List Con} {σ : Assign} : evalAll R σ = true ↔ ∀ c ∈ R, c.eval σ = true := by
  simp [evalAll, List.all_eq_true]

theorem evalAll_agree {σ τ : Assign} {R : List Con} (h : ∀ c ∈ R, ∀ f ∈ c, ∀ v ∈ f.vars, σ v = τ v) :
    evalAll R σ = evalAll R τ := by
  unfold evalAll
  induction R with
  | nil => rfl
  | cons c R ih =>
    simp only [List.all_cons]
    rw [ih fun d m => h d (List.mem_cons_of_mem _ m), Con.eval_agree (h c (List.mem_cons_self _ _))]

theorem evalAll_append (R S : List Con) (σ : Assign) : evalAll (R ++ S) σ = (evalAll R σ && evalAll S σ) := by
  apply Bool.eq_iff_iff.mpr
  simp only [Bool.and_eq_true, evalAll_iff, List.mem_append]
  exact ⟨fun h => ⟨fun c m => h c (.inl m), fun c m => h c (.inr m)⟩, fun h c m => m.elim (h.1 c) (h.2 c)⟩

def Fresh : List Nat → Prop
  | [] => True
  | x :: l => x ∉ l ∧ Fresh l

theorem Fresh.filter (p : Nat → Bool) : ∀ {V : List Nat}, Fresh V → Fresh (V.filter p)
  | [], _ => trivial
  | x :: V, h => by
    simp only [List.filter]
    cases p x
    · exact h.2.filter p
    · exact ⟨fun m => h.1 (List.mem_filter.mp m).1, h.2.filter p⟩

theorem Perm.refl' : ∀ l : List Nat, Perm l l
  | [] => .nil
  | x :: l => .cons x (Perm.refl' l)

theorem filter_ne {x : Nat} : ∀ {V : List Nat}, x ∉ V → V.filter (· ≠ x) = V := fun {V} h =>
  List.filter_eq_self.mpr fun v hv => by
    have : v ≠ x := fun e => h (e ▸ hv)
    simp [this]

theorem perm_front {x : Nat} : ∀ {V : List Nat}, Fresh V → x ∈ V → Perm V (x :: V.filter (· ≠ x))
  | [], _, h => by cases h
  | y :: V, hf, h => by
    by_cases e : y = x
    · subst e
      have : (y :: V).filter (· ≠ y) = V := by
        have e : (y :: V).filter (· ≠ y) = V.filter (· ≠ y) := by simp [List.filter]
        rw [e]; exact filter_ne hf.1
      rw [this]; exact Perm.refl' _
    · have h : x ∈ V := (List.mem_cons.mp h).resolve_left (Ne.symm e)
      have e' : (y :: V).filter (· ≠ x) = y :: V.filter (· ≠ x) := by simp [List.filter, e]
      rw [e']
      exact .trans (.cons y (perm_front hf.2 h)) (.swap x y _)

theorem perm_middle {x : Nat} : ∀ {A B : List Nat}, Perm (x :: (A ++ B)) (A ++ x :: B)
  | [], B => Perm.refl' _
  | a :: A, B => .trans (.swap a x _) (.cons a perm_middle)

theorem perm_partition (p : Nat → Bool) : ∀ V : List Nat, Perm V (V.filter p ++ V.filter fun v => !p v)
  | [] => .nil
  | x :: V => by
    simp only [List.filter]
    cases p x
    · exact .trans (.cons x (perm_partition p V)) perm_middle
    · exact .cons x (perm_partition p V)

theorem count_upd {f : Assign → Bool} {x : Nat} {b : Bool} : ∀ {V : List Nat} (σ : Assign), x ∉ V →
    count V f (upd σ x b) = count V (fun τ => f (upd τ x b)) σ
  | [], _, _ => rfl
  | v :: V, σ, h => by
    have hv : v ≠ x := fun e => h (e ▸ List.mem_cons_self _ _)
    have hV : x ∉ V := fun m => h (List.mem_cons_of_mem _ m)
    simp only [count]
    rw [← count_upd _ hV, ← count_upd _ hV, upd_comm σ hv true b, upd_comm σ hv false b]

theorem count_const_true : ∀ (V : List Nat) (σ : Assign), count V (fun _ => true) σ = 2 ^ V.length
  | [], _ => rfl
  | v :: V, σ => by simp only [count, count_const_true V, List.length_cons, Nat.pow_succ]; omega

theorem count_const_false : ∀ (V : List Nat) (σ : Assign), count V (fun _ => false) σ = 0
  | [], _ => rfl
  | v :: V, σ => by simp only [count, count_const_false V]

theorem evalAll_erase {σ : Assign} : ∀ {R : List Con} {i : Nat} {c : Con}, R[i]? = some c →
    evalAll R σ = (c.eval σ && evalAll (R.eraseIdx i) σ)
  | [], i, c, h => by simp at h
  | d :: R, 0, c, h => by
    have : d = c := by simpa using h
    subst this; rfl
  | d :: R, i + 1, c, h => by
    have := evalAll_erase (σ := σ) (R := R) (i := i) (c := c) (by simpa using h)
    show (d.eval σ && evalAll R σ) = (c.eval σ && (d.eval σ && evalAll (R.eraseIdx i) σ))
    rw [this]; cases c.eval σ <;> cases d.eval σ <;> rfl

theorem mem_erase {c : Con} : ∀ {R : List Con} {i : Nat}, c ∈ R.eraseIdx i → c ∈ R
  | [], _, h => h
  | d :: R, 0, h => List.mem_cons_of_mem _ h
  | d :: R, i + 1, h => by
    cases List.mem_cons.mp h with
    | inl e => exact e ▸ List.mem_cons_self _ _
    | inr h => exact List.mem_cons_of_mem _ (mem_erase h)

theorem mem_get {c : Con} : ∀ {R : List Con} {i : Nat}, R[i]? = some c → c ∈ R
  | [], _, h => by simp at h
  | d :: R, 0, h => by
    have : d = c := by simpa using h
    exact this ▸ List.mem_cons_self _ _
  | d :: R, i + 1, h => List.mem_cons_of_mem _ (mem_get (i := i) (by simpa using h))

/-- The constraints only have variables of `V`. -/
def Over (V : List Nat) (R : List Con) : Prop := ∀ c ∈ R, ∀ f ∈ c, ∀ v ∈ f.vars, v ∈ V

theorem Over.dep {V R} (h : Over V R) : DepOn (evalAll R) V := fun _ _ e =>
  evalAll_agree fun c hc f hf v hv => e v (h c hc f hf v hv)

/-- What every method has to show: if it says `k`, then `k` is the count. -/
def Sound (run : List Nat → List Con → Option Nat) : Prop :=
  ∀ V R k, run V R = some k → Fresh V → Over V R → ∀ σ, count V (evalAll R) σ = k

theorem Lit.eval_form (l : Lit) (σ : Assign) : l.form.eval σ = l.eval σ := by
  simp only [Lit.form, Form.eval, parity, Lit.eval]; cases σ l.var <;> cases l.pos <;> rfl

theorem Clause.eval_con (c : Clause) (σ : Assign) : c.con.eval σ = Clause.eval c σ := by
  unfold Clause.con Con.eval Clause.eval
  induction c with
  | nil => rfl
  | cons l c ih => simp only [List.map_cons, List.any_cons, Lit.eval_form, ih]

end Certify
