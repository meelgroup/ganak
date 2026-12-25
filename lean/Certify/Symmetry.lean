-- SPDX-License-Identifier: MIT

/-
Rules `o` and `h` of count proofs: cases that are images of each other under a symmetry
have the same count, so only one of them is counted.
-/
import Certify.Constraint
import Certify.Marks

namespace Certify

/-! ### Sorting. Only that nothing is lost or added is proven, not the order. -/

def mergeBy {α : Type} (le : α → α → Bool) (acc : List α) : List α → List α → List α
  | [], w => acc.reverse ++ w
  | v, [] => acc.reverse ++ v
  | x :: v, y :: w => if le x y then mergeBy le (x :: acc) v (y :: w) else mergeBy le (y :: acc) (x :: v) w
termination_by v w => v.length + w.length

def mergePairs {α : Type} (le : α → α → Bool) (acc : List (List α)) : List (List α) → List (List α)
  | a :: b :: l => mergePairs le (mergeBy le [] a b :: acc) l
  | [a] => a :: acc
  | [] => acc

def mergeRounds {α : Type} (le : α → α → Bool) : Nat → List (List α) → List α
  | _, [] => []
  | _, [a] => a
  | 0, l => l.join
  | n + 1, l => mergeRounds le n (mergePairs le [] l)

def sortBy {α : Type} (le : α → α → Bool) : List α → List α
  | [] => []
  | [a] => [a]
  | l => mergeRounds le l.length (l.map fun a => [a])

/-- An operation for which the order of a list does not matter. -/
structure Comm (op : Bool → Bool → Bool) (e : Bool) : Prop where
  comm : ∀ a b, op a b = op b a
  assoc : ∀ a b c, op (op a b) c = op a (op b c)
  unit : ∀ a, op e a = a

def foldBy {α : Type} (op : Bool → Bool → Bool) (e : Bool) (μ : α → Bool) : List α → Bool
  | [] => e
  | a :: l => op (μ a) (foldBy op e μ l)

section
variable {α : Type} {op : Bool → Bool → Bool} {e : Bool} (C : Comm op e) {μ : α → Bool} {le : α → α → Bool}

theorem foldBy_append : ∀ v w : List α, foldBy op e μ (v ++ w) = op (foldBy op e μ v) (foldBy op e μ w)
  | [], w => (C.unit _).symm
  | x :: v, w => by
    show op _ (foldBy op e μ (v ++ w)) = op (op _ _) _
    rw [foldBy_append v w, C.assoc]

theorem foldBy_reverse : ∀ v : List α, foldBy op e μ v.reverse = foldBy op e μ v
  | [] => rfl
  | x :: v => by
    rw [List.reverse_cons, foldBy_append C, foldBy_reverse v, C.comm]
    show op (op _ e) _ = op _ _
    rw [C.comm _ e, C.unit]

theorem foldBy_merge (acc v w : List α) :
    foldBy op e μ (mergeBy le acc v w) = op (foldBy op e μ acc) (op (foldBy op e μ v) (foldBy op e μ w)) := by
  induction acc, v, w using mergeBy.induct (le := le) with
  | case1 acc w =>
    have : mergeBy le acc [] w = acc.reverse ++ w := by cases w <;> unfold mergeBy <;> rfl
    rw [this, foldBy_append C, foldBy_reverse C]
    show _ = op _ (op e _); rw [C.unit]
  | case2 acc v h =>
    cases v with
    | nil => exact absurd rfl h
    | cons x v =>
      unfold mergeBy; rw [foldBy_append C, foldBy_reverse C]
      show _ = op _ (op _ e); rw [C.comm _ e, C.unit]
  | case3 acc x v y w h ih =>
    unfold mergeBy; rw [if_pos h, ih]
    show op (op (μ x) _) (op _ _) = op _ (op (op (μ x) _) _)
    rw [C.comm (μ x), C.assoc, C.assoc]
  | case4 acc x v y w h ih =>
    unfold mergeBy; rw [if_neg h, ih]
    show op (op (μ y) _) (op _ _) = op _ (op _ (op (μ y) _))
    rw [C.comm (μ y), C.assoc, ← C.assoc (μ y), C.comm (μ y), C.assoc]

theorem foldBy_pairs : ∀ (l acc : List (List α)),
    foldBy op e μ (mergePairs le acc l).join = op (foldBy op e μ acc.join) (foldBy op e μ l.join)
  | a :: b :: l, acc => by
    unfold mergePairs
    rw [foldBy_pairs l]
    simp only [List.join_cons, foldBy_append C, foldBy_merge C]
    show op (op (op e _) _) _ = _
    rw [C.unit, C.comm _ (foldBy op e μ acc.join), C.assoc, C.assoc]
  | [a], acc => by
    simp only [mergePairs, List.join_cons, List.join_nil, List.append_nil, foldBy_append C]
    exact C.comm _ _
  | [], acc => by
    show _ = op _ e
    rw [C.comm _ e, C.unit]; rfl

theorem foldBy_rounds : ∀ (n : Nat) (l : List (List α)),
    foldBy op e μ (mergeRounds le n l) = foldBy op e μ l.join
  | n, [] => by cases n <;> rfl
  | n, [a] => by cases n <;> simp only [mergeRounds, List.join_cons, List.join_nil, List.append_nil]
  | 0, a :: b :: l => by unfold mergeRounds; rfl
  | n + 1, a :: b :: l => by
    unfold mergeRounds
    rw [foldBy_rounds n, foldBy_pairs C]
    exact C.unit _

theorem foldBy_sort (l : List α) : foldBy op e μ (sortBy le l) = foldBy op e μ l := by
  have single : ∀ l : List α, (l.map fun a => [a]).join = l := fun l => by
    induction l with
    | nil => rfl
    | cons a l ih => show a :: (l.map fun a => [a]).join = _; rw [ih]
  unfold sortBy
  split
  · rfl
  · rfl
  · rw [foldBy_rounds C, single]
end

theorem Comm.xor : Comm xor false := ⟨by decide, by decide, by decide⟩
theorem Comm.or : Comm or false := ⟨by decide, by decide, by decide⟩
theorem Comm.and : Comm and true := ⟨by decide, by decide, by decide⟩

theorem fold_parity (σ : Assign) : ∀ vs, foldBy xor false σ vs = parity σ vs
  | [] => rfl
  | v :: vs => by show Bool.xor _ _ = Bool.xor _ _; rw [fold_parity σ vs]
theorem fold_con (σ : Assign) : ∀ c : Con, foldBy or false (·.eval σ) c = c.eval σ
  | [] => rfl
  | f :: c => by show or _ _ = or _ (Con.eval c σ); rw [fold_con σ c]
theorem fold_all (σ : Assign) : ∀ R : List Con, foldBy and true (Con.eval · σ) R = evalAll R σ
  | [] => rfl
  | c :: R => by show and _ _ = and _ (evalAll R σ); rw [fold_all σ R]

/-! ### Symmetries -/

/-- Variable `v` becomes the variable `(r.getD v _).1`, negated if `(r.getD v _).2`. -/
abbrev Ren := Array (Nat × Bool)

def Ren.at (r : Ren) (v : Nat) : Nat × Bool := r.getD v (v, false)

def Ren.ofPairs (n : Nat) (l : List (Nat × Nat × Bool)) : Ren :=
  l.foldl (fun r p => r.setD p.1 p.2) (Array.ofFn (n := n) fun v => (v.val, false))

/-- The assignment before the renaming, of one after it. -/
def Ren.pull (r : Ren) (σ : Assign) : Assign := fun v => xor (σ (r.at v).1) (r.at v).2

def natLe (a b : Nat) : Bool := decide (a ≤ b)

def lexCmp {α : Type} (cmp : α → α → Ordering) : List α → List α → Ordering
  | [], [] => .eq
  | [], _ => .lt
  | _, [] => .gt
  | x :: v, y :: w => match cmp x y with
    | .eq => lexCmp cmp v w
    | o => o

def formCmp (f g : Form) : Ordering :=
  match lexCmp (fun a b => if a < b then .lt else if a = b then .eq else .gt) f.vars g.vars with
  | .eq => if f.flip = g.flip then .eq else if g.flip then .lt else .gt
  | o => o

def formLe (f g : Form) : Bool := formCmp f g != .gt
def conLe (c d : Con) : Bool := lexCmp formCmp c d != .gt

def Form.canon (f : Form) : Form := ⟨sortBy natLe f.vars, f.flip⟩
def Form.ren (r : Ren) (f : Form) : Form :=
  ⟨sortBy natLe (f.vars.map fun v => (r.at v).1), xor f.flip (f.vars.foldl (fun b v => xor b (r.at v).2) false)⟩
def Con.canon (c : Con) : Con := sortBy formLe (c.map Form.canon)
def Con.ren (r : Ren) (c : Con) : Con := sortBy formLe (c.map (Form.ren r))

def dropRepeated : List Con → List Con → List Con
  | acc, [] => acc
  | acc, [c] => c :: acc
  | acc, c :: d :: l => if c = d then dropRepeated acc (d :: l) else dropRepeated (c :: acc) (d :: l)

theorem Form.eval_canon (f : Form) (σ : Assign) : f.canon.eval σ = f.eval σ := by
  unfold Form.eval Form.canon
  rw [← fold_parity, foldBy_sort Comm.xor, fold_parity]

theorem parity_ren (r : Ren) (σ : Assign) : ∀ (vs : List Nat) (b : Bool),
    xor (parity σ (vs.map fun v => (r.at v).1)) (vs.foldl (fun b v => xor b (r.at v).2) b) =
      xor (parity (r.pull σ) vs) b
  | [], b => rfl
  | v :: vs, b => by
    have := parity_ren r σ vs (xor b (r.at v).2)
    simp only [List.map_cons, List.foldl_cons, parity, Bool.xor_assoc] at *
    rw [this]; unfold Ren.pull
    cases σ (r.at v).1 <;> cases (r.at v).2 <;> cases b <;>
      cases parity (fun v => xor (σ (r.at v).1) (r.at v).2) vs <;> rfl

theorem Form.eval_ren (r : Ren) (f : Form) (σ : Assign) : (f.ren r).eval σ = f.eval (r.pull σ) := by
  have h := parity_ren r σ f.vars false
  unfold Form.eval Form.ren
  rw [← fold_parity, foldBy_sort Comm.xor, fold_parity]
  simp only [Bool.xor_false] at h
  rw [← h]
  show xor _ (xor _ _) = _
  rw [Bool.xor_comm f.flip, Bool.xor_assoc]

theorem Con.eval_map {g : Form → Form} {σ τ : Assign} (h : ∀ f, (g f).eval σ = f.eval τ) : ∀ c : Con,
    Con.eval (c.map g) σ = c.eval τ
  | [] => rfl
  | f :: c => by
    show ((g f).eval σ || Con.eval (c.map g) σ) = (f.eval τ || Con.eval c τ)
    rw [h, Con.eval_map h c]

theorem Con.eval_canon (c : Con) (σ : Assign) : c.canon.eval σ = c.eval σ := by
  unfold Con.canon
  rw [← fold_con, foldBy_sort Comm.or, fold_con, Con.eval_map (τ := σ) fun f => f.eval_canon σ]

theorem Con.eval_ren (r : Ren) (c : Con) (σ : Assign) : (c.ren r).eval σ = c.eval (r.pull σ) := by
  unfold Con.ren
  rw [← fold_con, foldBy_sort Comm.or, fold_con, Con.eval_map (τ := r.pull σ) fun f => f.eval_ren r σ]

theorem evalAll_map {g : Con → Con} {σ τ : Assign} (h : ∀ c, (g c).eval σ = c.eval τ) : ∀ R : List Con,
    evalAll (R.map g) σ = evalAll R τ
  | [] => rfl
  | c :: R => by
    show ((g c).eval σ && evalAll (R.map g) σ) = (c.eval τ && evalAll R τ)
    rw [h, evalAll_map h R]

theorem evalAll_dropRepeated (σ : Assign) : ∀ (R acc : List Con),
    evalAll (dropRepeated acc R) σ = (evalAll acc σ && evalAll R σ)
  | [], acc => (Bool.and_true _).symm
  | [c], acc => by
    show (c.eval σ && evalAll acc σ) = (evalAll acc σ && (c.eval σ && true))
    rw [Bool.and_true, Bool.and_comm]
  | c :: d :: R, acc => by
    have e : evalAll (c :: d :: R) σ = (c.eval σ && evalAll (d :: R) σ) := rfl
    have e' : evalAll (d :: R) σ = (d.eval σ && evalAll R σ) := rfl
    unfold dropRepeated
    by_cases h : c = d
    · rw [if_pos h, evalAll_dropRepeated σ (d :: R) acc, e, h, e']
      cases d.eval σ <;> rfl
    · rw [if_neg h, evalAll_dropRepeated σ (d :: R) (c :: acc), e]
      show ((c.eval σ && evalAll acc σ) && _) = _
      cases c.eval σ <;> cases evalAll acc σ <;> rfl

/-- Constraints as a sorted list, to compare them as sets. -/
def sortCons (R : List Con) : List Con := dropRepeated [] (sortBy conLe R)

theorem evalAll_sortCons (R : List Con) (σ : Assign) : evalAll (sortCons R) σ = evalAll R σ := by
  unfold sortCons
  rw [evalAll_dropRepeated, ← fold_all σ (sortBy _ _), foldBy_sort Comm.and, fold_all]; rfl

-- `==` on lists is not tail recursive.
def sameCons : List Con → List Con → Bool
  | [], [] => true
  | c :: R, d :: S => if c = d then sameCons R S else false
  | _, _ => false

theorem sameCons_eq : ∀ {R S : List Con}, sameCons R S = true → R = S
  | [], [], _ => rfl
  | [], _ :: _, h => by cases h
  | _ :: _, [], h => by cases h
  | c :: R, d :: S, h => by
    unfold sameCons at h
    split at h
    · rename_i e; rw [e, sameCons_eq h]
    · cases h

def Ren.fixes (r : Ren) (c : Con) : Bool := c.within fun v => r.at v == (v, false)

/-- Renaming gives the same constraints. -/
def Ren.keeps (r : Ren) (R : List Con) : Bool :=
  let T := R.filter fun c => !r.fixes c
  sameCons (sortCons (T.map (Con.ren r))) (sortCons (T.map Con.canon))

/-- Which variables a list has: `pos` is a guess of where, `at_` the list. -/
structure Vars where
  list : Array Nat
  pos : Array Nat

def Vars.of (V : List Nat) : Vars :=
  let n := V.foldl max 0 + 1
  ⟨ofList V, (V.foldl (fun (p : Array Nat × Nat) v => (p.1.setD v p.2, p.2 + 1)) (mkArray n 0, 0)).1⟩

def Vars.has (a : Vars) (v : Nat) : Bool := a.list.getD (a.pos.getD v 0) (v + 1) == v

/-- Renaming permutes the variables `V`, of which `a` is the table. -/
def Ren.permutes (r : Ren) (a : Vars) (V : List Nat) : Bool :=
  let inv := V.foldl (fun (t : Array Nat) v => t.setD (r.at v).1 v) (mkArray a.pos.size 0)
  V.all fun v => a.has (r.at v).1 && inv.getD (r.at v).1 0 == v

theorem toArray_mem {α : Type} {l : List α} {i : Nat} {a : α} (h : (ofList l)[i]? = some a) : a ∈ l := by
  rw [ofList_eq, Array.getElem?_eq_data_get?] at h
  exact List.get?_mem h

theorem Vars.has_mem {V : List Nat} {v : Nat} (h : (Vars.of V).has v = true) : v ∈ V := by
  unfold Vars.has at h
  rw [Array.getD_eq_get?] at h
  cases e : (Vars.of V).list[(Vars.of V).pos.getD v 0]? with
  | none =>
    rw [e] at h
    have : v + 1 = v := eq_of_beq h
    omega
  | some w =>
    rw [e] at h
    have h : w = v := by simpa using h
    exact h ▸ toArray_mem (l := V) e

theorem Perm.length {V W : List Nat} (p : Perm V W) : V.length = W.length := by
  induction p with
  | nil => rfl
  | cons _ _ ih => simp only [List.length_cons, ih]
  | swap => rfl
  | trans _ _ a b => exact a.trans b

theorem perm_of_subset : ∀ {A B : List Nat}, Fresh A → Fresh B → (∀ a ∈ A, a ∈ B) → A.length = B.length → Perm A B
  | [], [], _, _, _, _ => .nil
  | [], _ :: _, _, _, _, h => by cases h
  | a :: A, B, fa, fb, s, l => by
    have p := perm_front fb (s a (List.mem_cons_self _ _))
    have pl := p.length
    refine .trans (.cons a (perm_of_subset fa.2 (fb.filter _) (fun x hx => ?_) ?_)) (Perm.symm' p)
    · have : x ≠ a := fun e => fa.1 (e ▸ hx)
      exact List.mem_filter.mpr ⟨s x (List.mem_cons_of_mem _ hx), by simp [this]⟩
    · simp only [List.length_cons] at l pl; omega
where
  Perm.symm' {A B : List Nat} (p : Perm A B) : Perm B A := by
    induction p with
    | nil => exact .nil
    | cons x _ ih => exact .cons x ih
    | swap x y l => exact .swap y x l
    | trans _ _ a b => exact .trans b a

theorem Fresh.map {g : Nat → Nat} : ∀ {V : List Nat}, Fresh V → (∀ v ∈ V, ∀ w ∈ V, g v = g w → v = w) → Fresh (V.map g)
  | [], _, _ => trivial
  | v :: V, h, inj => by
    refine ⟨fun m => ?_, h.2.map fun a ha b hb => inj a (List.mem_cons_of_mem _ ha) b (List.mem_cons_of_mem _ hb)⟩
    obtain ⟨w, hw, e⟩ := List.mem_map.mp m
    exact h.1 (inj w (List.mem_cons_of_mem _ hw) v (List.mem_cons_self _ _) e ▸ hw)

theorem Ren.permutes_ok {r : Ren} {V : List Nat} (h : r.permutes (.of V) V = true) (hf : Fresh V) :
    (∀ v ∈ V, ∀ w ∈ V, (r.at v).1 = (r.at w).1 → v = w) ∧ Perm (V.map fun v => (r.at v).1) V := by
  unfold Ren.permutes at h
  simp only [List.all_eq_true, Bool.and_eq_true, beq_iff_eq] at h
  have inj : ∀ v ∈ V, ∀ w ∈ V, (r.at v).1 = (r.at w).1 → v = w := fun v hv w hw e => by
    rw [← (h v hv).2, ← (h w hw).2, e]
  refine ⟨inj, perm_of_subset (hf.map inj) hf (fun a ha => ?_) (List.length_map _ _)⟩
  obtain ⟨v, hv, e⟩ := List.mem_map.mp ha
  exact e ▸ Vars.has_mem (h v hv).1

theorem count_pull {r : Ren} {F : Assign → Bool} {U : List Nat} (hd : DepOn F U)
    (inj : ∀ v ∈ U, ∀ w ∈ U, (r.at v).1 = (r.at w).1 → v = w) : ∀ (V : List Nat) (σ : Assign), (∀ v ∈ V, v ∈ U) →
    count (V.map fun v => (r.at v).1) (fun τ => F (r.pull τ)) σ = count V F (r.pull σ)
  | [], _, _ => rfl
  | v :: V, σ, hV => by
    have ih := fun σ => count_pull hd inj V σ fun w m => hV w (List.mem_cons_of_mem _ m)
    have key : ∀ b, count V F (r.pull (upd σ (r.at v).1 b)) = count V F (upd (r.pull σ) v (xor b (r.at v).2)) := fun b =>
      count_irrel hd V _ _ fun w hw _ => by
        by_cases e : w = v
        · subst e; simp [Ren.pull, upd]
        · have : (r.at w).1 ≠ (r.at v).1 := fun h => e (inj w hw v (hV v (List.mem_cons_self _ _)) h)
          simp only [Ren.pull, upd, if_neg e, if_neg this]
    simp only [List.map_cons, count]
    rw [ih, ih, key, key]
    cases (r.at v).2
    · rfl
    · exact Nat.add_comm _ _

theorem evalAll_twoParts (p : Con → Bool) (σ : Assign) : ∀ R : List Con,
    evalAll R σ = (evalAll (R.filter p) σ && evalAll (R.filter fun c => !p c) σ)
  | [] => rfl
  | c :: R => by
    have e : ∀ (c : Con) R, evalAll (c :: R) σ = (c.eval σ && evalAll R σ) := fun _ _ => rfl
    simp only [List.filter]
    cases p c <;> simp only [Bool.not_true, Bool.not_false, e] <;> rw [evalAll_twoParts p σ R] <;>
      cases c.eval σ <;> cases evalAll (R.filter p) σ <;> rfl

theorem Ren.keeps_ok {r : Ren} {R : List Con} (h : r.keeps R = true) (τ : Assign) :
    evalAll R (r.pull τ) = evalAll R τ := by
  unfold Ren.keeps at h
  have h := congrArg (evalAll · τ) (sameCons_eq h)
  simp only [evalAll_sortCons] at h
  rw [evalAll_map (fun c => c.eval_ren r τ), evalAll_map (fun c => c.eval_canon τ)] at h
  rw [evalAll_twoParts r.fixes _ R, evalAll_twoParts r.fixes τ R, h]
  congr 1
  refine evalAll_agree fun c hc f hf v hv => ?_
  have := Con.within_iff.mp (List.mem_filter.mp hc).2 f hf v hv
  have : r.at v = (v, false) := eq_of_beq this
  simp [Ren.pull, this]

theorem evalAll_form (f : Form) (R : List Con) (σ : Assign) :
    evalAll ([f] :: R) σ = (f.eval σ && evalAll R σ) := by
  show ((f.eval σ || false) && evalAll R σ) = _; rw [Bool.or_false]

/-- A renaming that keeps `V` and `R`, and takes `f` to `g`: both have the same count. -/
theorem Ren.count_same {r : Ren} {V : List Nat} {R : List Con} {f g : Form} {k : Nat}
    (hp : r.permutes (.of V) V = true) (hk : r.keeps R = true) (hf : Fresh V) (ho : Over V ([f] :: R))
    (e : ∀ τ, g.eval τ = f.eval (r.pull τ)) (h : ∀ σ, count V (evalAll ([f] :: R)) σ = k) (σ : Assign) :
    count V (evalAll ([g] :: R)) σ = k := by
  obtain ⟨inj, p⟩ := Ren.permutes_ok hp hf
  rw [← h (r.pull σ), ← count_pull ho.dep inj V σ fun _ m => m, count_perm p]
  congr 1
  funext τ
  rw [evalAll_form, evalAll_form, e, Ren.keeps_ok hk]

/-! ### The rule -/

/-- One more case of an orbit. -/
structure Case where
  form : Form
  /-- The case that `sym` takes to this one: 0 is the one before, 1 the one before that. -/
  back : Nat
  sym : Nat
  /-- For each case before, the last one first, a constraint by which both cannot be true. -/
  excl : List Nat

/-- Forms of which at most one is true, and symmetries that take them to each other. -/
structure Orbit where
  syms : List (List (Nat × Nat × Bool))
  first : Form
  others : List Case

def excludes (A : Array Con) (g : Form) : List Form → List Nat → Bool
  | [], _ => true
  | _, [] => false
  | f :: fs, i :: is =>
    match A[i]? with
    | some c => c.all (fun h => h == f.not || h == g.not) && excludes A g fs is
    | none => false

def orbitCases (A : Array Con) (S : Array Ren) (seen : List Form) : List Case → Option (List Form)
  | [] => some seen
  | c :: cs =>
    match seen[c.back]?, S[c.sym]? with
    | some f, some r =>
      if c.form.canon == f.ren r && excludes A c.form seen c.excl then orbitCases A S (c.form :: seen) cs else none
    | _, _ => none

/-- The cases, if all is right. -/
def Orbit.check (o : Orbit) (V : List Nat) (R : List Con) : Option (List Form) :=
  let a := Vars.of V
  let S := o.syms.map (Ren.ofPairs a.pos.size)
  if o.first.vars.all a.has && S.all (fun r => r.permutes a V && r.keeps R) then
    orbitCases (ofList R) (ofList S) [o.first] o.others
  else none

/-- By constraint `i` one of the forms is true. -/
def covers (R : List Con) (i : Nat) (fs : List Form) : Bool :=
  match R[i]? with
  | some c => c.all fs.contains
  | none => false

/-- Constraint `i` says that one of the cases is true: the count is that of the first, times their number. -/
def Orbit.run (o : Orbit) (i : Nat) (V : List Nat) (R : List Con) (sub : List Con → Option Nat) : Option Nat :=
  match o.check V R with
  | some fs => if covers R i fs then (sub ([o.first] :: R)).map (fs.length * ·) else none
  | none => none

/-- As `run`, but it can be that no case is true: `rest` counts that. -/
def Orbit.runRest (o : Orbit) (V : List Nat) (R : List Con) (sub rest : List Con → Option Nat) : Option Nat :=
  match o.check V R with
  | some fs =>
    match sub ([o.first] :: R), rest (fs.reverse.map (fun f => [f.not]) ++ R) with
    | some a, some b => some (fs.length * a + b)
    | _, _ => none
  | none => none

theorem excludes_ok {A : Array Con} {R : List Con} (hA : ∀ {i : Nat} {c : Con}, A[i]? = some c → c ∈ R) {g : Form} {σ : Assign}
    (hR : evalAll R σ = true) (hg : g.eval σ = true) : ∀ {fs : List Form} {is : List Nat},
    excludes A g fs is = true → Con.eval fs σ = false
  | [], _, _ => rfl
  | f :: fs, [], h => by cases h
  | f :: fs, i :: is, h => by
    unfold excludes at h
    split at h
    · rename_i c hc
      rw [Bool.and_eq_true] at h
      obtain ⟨x, hx, ht⟩ := List.any_eq_true.mp (evalAll_iff.mp hR c (hA hc))
      have hs := List.all_eq_true.mp h.1 x hx
      simp only [Bool.or_eq_true, beq_iff_eq] at hs
      show (f.eval σ || Con.eval fs σ) = false
      rw [excludes_ok hA hR hg h.2, Bool.or_false]
      cases hs with
      | inl e => rw [e, Form.eval_not] at ht; simpa using ht
      | inr e => rw [e, Form.eval_not, hg] at ht; cases ht
    · cases h

theorem ren_vars {r : Ren} {V : List Nat} (hp : r.permutes (.of V) V = true) {f g : Form}
    (e : g.canon = f.ren r) (h : ∀ v ∈ f.vars, v ∈ V) : ∀ v ∈ g.vars, v ∈ V := fun v hv => by
  have hm : ∀ l : List Nat, (foldBy or false (· == v) l = true ↔ v ∈ l) := fun l => by
    induction l with
    | nil => exact ⟨fun h => (by cases h), fun h => (by cases h)⟩
    | cons a l ih =>
      show ((a == v) || foldBy or false (· == v) l) = true ↔ _
      rw [Bool.or_eq_true, ih, beq_iff_eq, List.mem_cons, eq_comm]
  have e := congrArg (fun f => foldBy or false (· == v) f.vars) e
  simp only [Form.canon, Form.ren, foldBy_sort Comm.or] at e
  rw [(hm _).mpr hv] at e
  obtain ⟨w, hw, hv⟩ := List.mem_map.mp ((hm _).mp e.symm)
  unfold Ren.permutes at hp
  simp only [List.all_eq_true, Bool.and_eq_true] at hp
  exact hv ▸ Vars.has_mem (hp w (h w hw)).1

theorem orbitCases_ok {V : List Nat} {R : List Con} {A : Array Con} {S : Array Ren} {k : Nat}
    (hA : ∀ {i : Nat} {c : Con}, A[i]? = some c → c ∈ R)
    (hS : ∀ {i : Nat} {r : Ren}, S[i]? = some r → r.permutes (.of V) V = true ∧ r.keeps R = true)
    (hf : Fresh V) (ho : Over V R) : ∀ {cs : List Case} {seen fs : List Form}, orbitCases A S seen cs = some fs →
    (∀ f ∈ seen, (∀ v ∈ f.vars, v ∈ V) ∧ ∀ σ, count V (evalAll ([f] :: R)) σ = k) →
    (∀ σ, count V (fun τ => Con.eval seen τ && evalAll R τ) σ = seen.length * k) →
    (∀ f ∈ fs, ∀ v ∈ f.vars, v ∈ V) ∧ ∀ σ, count V (fun τ => Con.eval fs τ && evalAll R τ) σ = fs.length * k
  | [], seen, fs, h, h1, h2 => by cases h; exact ⟨fun f m => (h1 f m).1, h2⟩
  | c :: cs, seen, fs, h, h1, h2 => by
    unfold orbitCases at h
    split at h
    · rename_i f r hc hr
      split at h
      · rename_i ht
        rw [Bool.and_eq_true] at ht
        have e : c.form.canon = f.ren r := eq_of_beq ht.1
        obtain ⟨hv, hk⟩ := h1 f (List.getElem?_mem hc)
        obtain ⟨hp, hkeep⟩ := hS hr
        have ho' : Over V ([f] :: R) := fun d hd g hg v m => by
          cases List.mem_cons.mp hd with
          | inl e => subst e; cases List.mem_singleton.mp hg; exact hv v m
          | inr hd => exact ho d hd g hg v m
        have hn := Ren.count_same hp hkeep hf ho' (g := c.form)
          (fun τ => by rw [← Form.eval_canon, e, Form.eval_ren]) hk
        refine orbitCases_ok hA hS hf ho h (fun g hg => ?_) (fun σ => ?_)
        · cases List.mem_cons.mp hg with
          | inl e' => exact e' ▸ ⟨ren_vars hp e hv, hn⟩
          | inr hg => exact h1 g hg
        · rw [List.length_cons, Nat.add_mul, Nat.one_mul, Nat.add_comm, ← h2 σ, ← hn σ, ← count_or]
          · congr 1
            funext τ
            rw [evalAll_form]
            show ((c.form.eval τ || Con.eval seen τ) && _) = _
            cases c.form.eval τ <;> cases evalAll R τ <;> simp
          · intro τ
            rw [evalAll_form]
            cases hR : evalAll R τ
            · simp
            · cases hg : c.form.eval τ
              · rfl
              · rw [excludes_ok hA hR hg ht.2]; rfl
      · cases h
    · cases h

theorem Orbit.check_ok {o : Orbit} {V : List Nat} {R : List Con} {fs : List Form} (h : o.check V R = some fs)
    (hf : Fresh V) (ho : Over V R) :
    Over V ([o.first] :: R) ∧ (∀ f ∈ fs, ∀ v ∈ f.vars, v ∈ V) ∧ ∀ k,
      (∀ σ, count V (evalAll ([o.first] :: R)) σ = k) →
      ∀ σ, count V (fun τ => Con.eval fs τ && evalAll R τ) σ = fs.length * k := by
  unfold Orbit.check at h
  simp only at h
  split at h
  · rename_i hc
    rw [Bool.and_eq_true] at hc
    have hv : ∀ v ∈ o.first.vars, v ∈ V := fun v m => Vars.has_mem (List.all_eq_true.mp hc.1 v m)
    have all := fun k hk => orbitCases_ok (k := k) (fun h => toArray_mem h)
      (fun {i r} h => by
        have := List.all_eq_true.mp hc.2 r (toArray_mem h)
        rwa [Bool.and_eq_true] at this) hf ho h
      (fun f m => by cases List.mem_singleton.mp m; exact ⟨hv, hk⟩)
      (fun σ => by
        rw [List.length_singleton, Nat.one_mul, ← hk σ]
        rfl)
    refine ⟨fun d hd g hg v m => ?_, ?_, fun k hk => (all k hk).2⟩
    · cases List.mem_cons.mp hd with
      | inl e => subst e; cases List.mem_singleton.mp hg; exact hv v m
      | inr hd => exact ho d hd g hg v m
    · exact orbitCases_vars (fun {i r} h => by
        have := List.all_eq_true.mp hc.2 r (toArray_mem h)
        rw [Bool.and_eq_true] at this; exact this.1) h (fun f m => by cases List.mem_singleton.mp m; exact hv)
  · cases h
where
  orbitCases_vars {V : List Nat} {A : Array Con} {S : Array Ren}
      (hS : ∀ {i : Nat} {r : Ren}, S[i]? = some r → r.permutes (.of V) V = true) : ∀ {cs : List Case} {seen fs : List Form},
      orbitCases A S seen cs = some fs → (∀ f ∈ seen, ∀ v ∈ f.vars, v ∈ V) → ∀ f ∈ fs, ∀ v ∈ f.vars, v ∈ V
    | [], seen, fs, h, h1 => by cases h; exact h1
    | c :: cs, seen, fs, h, h1 => by
      unfold orbitCases at h
      split at h
      · rename_i f r hc hr
        split at h
        · rename_i ht
          rw [Bool.and_eq_true] at ht
          refine orbitCases_vars hS h fun g hg => ?_
          cases List.mem_cons.mp hg with
          | inl e => exact e ▸ ren_vars (hS hr) (eq_of_beq ht.1) (h1 f (List.getElem?_mem hc))
          | inr hg => exact h1 g hg
        · cases h
      · cases h

/-- What the subtrees of a rule have to give. -/
def SubSound (V : List Nat) (sub : List Con → Option Nat) : Prop :=
  ∀ R k, sub R = some k → Over V R → ∀ σ, count V (evalAll R) σ = k

theorem Orbit.run_ok {o : Orbit} {i : Nat} {V : List Nat} {R : List Con} {sub : List Con → Option Nat} {k : Nat}
    (h : o.run i V R sub = some k) (hs : SubSound V sub) (hf : Fresh V) (ho : Over V R) (σ : Assign) :
    count V (evalAll R) σ = k := by
  unfold Orbit.run at h
  split at h
  · rename_i fs hc
    split at h
    · rename_i hv
      obtain ⟨o1, _, all⟩ := Orbit.check_ok hc hf ho
      cases e : sub ([o.first] :: R) with
      | none => rw [e] at h; cases h
      | some a =>
        rw [e] at h
        have h : fs.length * a = k := by simpa using h
        rw [← h, ← all a (hs _ a e o1) σ]
        congr 1
        funext τ
        cases hR : evalAll R τ
        · simp
        · unfold covers at hv
          split at hv
          · rename_i c hc
            obtain ⟨x, hx, ht⟩ := List.any_eq_true.mp (evalAll_iff.mp hR c (mem_get hc))
            have : x ∈ fs := by simpa using List.all_eq_true.mp hv x hx
            have : Con.eval fs τ = true := List.any_eq_true.mpr ⟨x, this, ht⟩
            rw [this]; rfl
          · cases hv
    · cases h
  · cases h

theorem evalAll_none (R : List Con) (σ : Assign) : ∀ fs : List Form,
    evalAll (fs.map (fun f => [f.not]) ++ R) σ = (!Con.eval fs σ && evalAll R σ)
  | [] => rfl
  | f :: fs => by
    show evalAll ([f.not] :: (fs.map _ ++ R)) σ = (!(f.eval σ || Con.eval fs σ) && _)
    rw [evalAll_form, evalAll_none R σ fs, Form.eval_not]
    cases f.eval σ <;> rfl

theorem Orbit.runRest_ok {o : Orbit} {V : List Nat} {R : List Con} {sub rest : List Con → Option Nat} {k : Nat}
    (h : o.runRest V R sub rest = some k) (hs : SubSound V sub) (hr : SubSound V rest) (hf : Fresh V)
    (ho : Over V R) (σ : Assign) : count V (evalAll R) σ = k := by
  unfold Orbit.runRest at h
  split at h
  · rename_i fs hc
    obtain ⟨o1, hv, all⟩ := Orbit.check_ok hc hf ho
    split at h
    · rename_i a b ha hb
      cases h
      have o2 : Over V (fs.reverse.map (fun f => [f.not]) ++ R) := fun d hd g hg v m => by
        cases List.mem_append.mp hd with
        | inr hd => exact ho d hd g hg v m
        | inl hd =>
          obtain ⟨f, hm, e⟩ := List.mem_map.mp hd
          subst e; cases List.mem_singleton.mp hg
          exact hv f (List.mem_reverse.mp hm) v m
      have rev : ∀ τ, Con.eval fs.reverse τ = Con.eval fs τ := fun τ => by
        rw [← fold_con, foldBy_reverse Comm.or, fold_con]
      rw [← all a (hs _ a ha o1) σ, ← hr _ b hb o2 σ, ← count_or]
      · congr 1
        funext τ
        rw [evalAll_none, rev]
        cases Con.eval fs τ <;> cases evalAll R τ <;> rfl
      · intro τ
        rw [evalAll_none, rev]
        cases Con.eval fs τ <;> cases evalAll R τ <;> rfl
    · cases h
  · cases h

/-! ### How many of m interchangeable forms are true -/

def swapAt {α : Type} : Nat → List α → List α
  | 0, a :: b :: l => b :: a :: l
  | n + 1, a :: l => a :: swapAt n l
  | _, l => l

/-- Forms, and for each two neighbours a symmetry that swaps them and keeps the others. -/
structure Binom where
  forms : List Form
  swaps : List (List (Nat × Nat × Bool))

def pattern : List Form → List Bool → List Con
  | f :: fs, b :: bs => [if b then f else f.not] :: pattern fs bs
  | _, _ => []

/-- The first `t` of `m` are true. -/
def firstTrue (t m : Nat) : List Bool := List.replicate t true ++ List.replicate (m - t) false

def adjacent : List Nat → List Nat
  | a :: b :: l => (a + b) :: adjacent (b :: l)
  | _ => []

def pascal : Nat → List Nat → List Nat
  | 0, l => l
  | n + 1, l => pascal n (adjacent l)

def swapsOk (a : Vars) (V : List Nat) (R : List Con) (fs : List Form) : Nat → List Ren → Bool
  | _, [] => true
  | j, r :: rs => r.permutes a V && r.keeps R && fs.map (Form.ren r) == (swapAt j fs).map Form.canon &&
    swapsOk a V R fs (j + 1) rs

def collectSubs (f : Nat → Option Nat) : Nat → List Nat → Option (List Nat)
  | 0, acc => some acc
  | n + 1, acc => match f n with
    | some k => collectSubs f n (k :: acc)
    | none => none

/-- `sub t` counts with the first `t` forms true and the others false, for t = 0..m; it stands for
binomial(m, t) cases. -/
def Binom.run (o : Binom) (V : List Nat) (R : List Con) (sub : Nat → List Con → Option Nat) : Option Nat :=
  let a := Vars.of V
  let m := o.forms.length
  if o.forms.all (fun f => f.vars.all a.has) && o.swaps.length + 1 == m &&
      swapsOk a V R o.forms 0 (o.swaps.map (Ren.ofPairs a.pos.size)) then
    match collectSubs (fun t => sub t (pattern o.forms (firstTrue t m) ++ R)) (m + 1) [] with
    | some ks => (pascal m ks).head?
    | none => none
  else none

def sums (G : List Bool → Nat) : Nat → List Bool → Nat
  | 0, A => G A
  | n + 1, A => sums G n (A ++ [true]) + sums G n (A ++ [false])

theorem sums_congr {G : List Bool → Nat} : ∀ {n : Nat} {A B : List Bool},
    (∀ r, r.length = n → G (A ++ r) = G (B ++ r)) → sums G n A = sums G n B
  | 0, A, B, h => by simpa [sums] using h [] rfl
  | n + 1, A, B, h => by
    unfold sums
    have : ∀ b, sums G n (A ++ [b]) = sums G n (B ++ [b]) := fun b => sums_congr fun r hr => by
      rw [List.append_assoc, List.append_assoc]; exact h (b :: r) (by rw [List.length_cons, hr])
    rw [this, this]

theorem swapAt_append {α : Type} {x y : α} {r : List α} : ∀ A : List α,
    swapAt A.length (A ++ x :: y :: r) = A ++ y :: x :: r
  | [] => rfl
  | a :: A => by
    show a :: swapAt A.length (A ++ _) = _
    rw [swapAt_append A]; rfl

theorem move_true {G : List Bool → Nat} {m : Nat}
    (hG : ∀ j b, j + 1 < m → b.length = m → G (swapAt j b) = G b) (r : List Bool) : ∀ (u : Nat) (A : List Bool),
    A.length + u + 1 + r.length = m →
    G (A ++ (List.replicate u false ++ true :: r)) = G (A ++ true :: (List.replicate u false ++ r))
  | 0, _, _ => rfl
  | u + 1, A, h => by
    have ih := move_true hG r u (A ++ [false]) (by simp only [List.length_append, List.length_singleton]; omega)
    simp only [List.append_assoc, List.singleton_append] at ih
    show G (A ++ false :: (List.replicate u false ++ true :: r)) = _
    rw [ih, ← hG A.length _ (by omega) (by simp; omega), swapAt_append]
    rfl

theorem adjacent_get : ∀ {l : List Nat} {t x : Nat}, (adjacent l)[t]? = some x →
    ∃ a b, l[t]? = some a ∧ l[t + 1]? = some b ∧ x = a + b
  | [], t, x, h => by simp [adjacent] at h
  | [_], t, x, h => by simp [adjacent] at h
  | a :: b :: l, 0, x, h => by
    refine ⟨a, b, by simp, by simp, ?_⟩
    simpa [adjacent] using h.symm
  | a :: b :: l, t + 1, x, h => by
    have h : (adjacent (b :: l))[t]? = some x := by simpa [adjacent] using h
    obtain ⟨c, d, h1, h2, e⟩ := adjacent_get h
    exact ⟨c, d, by simpa using h1, by simpa using h2, e⟩

theorem pascal_ok {G : List Bool → Nat} {m : Nat}
    (hG : ∀ j b, j + 1 < m → b.length = m → G (swapAt j b) = G b) : ∀ (n d : Nat) (l : List Nat), n + d = m →
    (∀ t x, l[t]? = some x → t + d ≤ m ∧ x = sums G d (firstTrue t (m - d))) →
    ∀ x, (pascal n l).head? = some x → x = sums G m []
  | 0, d, l, e, h, x, hx => by
    have hd : d = m := by omega
    subst hd
    have := (h 0 x (by cases l with
      | nil => cases hx
      | cons a l => simpa [pascal] using hx)).2
    rw [this]; simp [firstTrue]
  | n + 1, d, l, e, h, x, hx => by
    refine pascal_ok hG n (d + 1) (adjacent l) (by omega) (fun t y hy => ?_) x hx
    obtain ⟨a, b, h1, h2, e'⟩ := adjacent_get hy
    obtain ⟨_, ha⟩ := h t a h1
    obtain ⟨hb', hb⟩ := h (t + 1) b h2
    refine ⟨by omega, ?_⟩
    obtain ⟨u, hu⟩ : ∃ u, m = t + u + 1 + d := ⟨m - t - 1 - d, by omega⟩
    have r1 : m - d - t = u + 1 := by omega
    have r2 : m - d - (t + 1) = u := by omega
    have r3 : m - (d + 1) - t = u := by omega
    have snoc : ∀ (n : Nat) (b : Bool), List.replicate n b ++ [b] = b :: List.replicate n b := fun n b => by
      induction n with
      | zero => rfl
      | succ n ih => show b :: (List.replicate n b ++ [b]) = _; rw [ih]; rfl
    rw [e', ha, hb]
    show _ = sums G d (firstTrue t (m - (d + 1)) ++ [true]) + sums G d (firstTrue t (m - (d + 1)) ++ [false])
    unfold firstTrue
    rw [r1, r2, r3, Nat.add_comm]
    congr 1
    · refine sums_congr fun r hr => ?_
      have := move_true hG r u (List.replicate t true) (by rw [List.length_replicate]; omega)
      simp only [List.append_assoc, List.singleton_append]
      rw [this]
      have s := congrArg (· ++ (List.replicate u false ++ r)) (snoc t true)
      simp only [List.append_assoc, List.singleton_append] at s
      rw [s]; rfl
    · rw [List.append_assoc, snoc]; rfl

/-- `es` are as `bs` says. -/
def agrees : List Bool → List Bool → Bool
  | e :: es, b :: bs => (e == b) && agrees es bs
  | _, _ => true

theorem agrees_swap : ∀ {j : Nat} {es bs : List Bool}, es.length = bs.length →
    agrees (swapAt j es) bs = agrees es (swapAt j bs)
  | 0, [], [], _ => rfl
  | _ + 1, [], [], _ => rfl
  | 0, [_], [_], _ => rfl
  | 0, a :: b :: es, c :: d :: bs, _ => by
    show ((b == c) && ((a == d) && _)) = ((a == d) && ((b == c) && _))
    cases (b == c) <;> cases (a == d) <;> rfl
  | j + 1, a :: es, c :: bs, h => by
    show ((a == c) && agrees (swapAt j es) bs) = ((a == c) && agrees es (swapAt j bs))
    rw [agrees_swap (Nat.succ.inj h)]

theorem swapAt_length {α : Type} : ∀ (j : Nat) (l : List α), (swapAt j l).length = l.length
  | 0, [] => rfl
  | 0, [_] => rfl
  | 0, _ :: _ :: _ => rfl
  | _ + 1, [] => rfl
  | j + 1, a :: l => by show (swapAt j l).length + 1 = _; rw [swapAt_length j l]; rfl

theorem swapAt_map {α β : Type} (g : α → β) : ∀ (j : Nat) (l : List α), (swapAt j l).map g = swapAt j (l.map g)
  | 0, [] => rfl
  | 0, [_] => rfl
  | 0, _ :: _ :: _ => rfl
  | _ + 1, [] => rfl
  | j + 1, a :: l => by show g a :: (swapAt j l).map g = _; rw [swapAt_map g j l]; rfl

theorem evalAll_pattern (R : List Con) (σ : Assign) : ∀ (fs : List Form) (bs : List Bool),
    evalAll (pattern fs bs ++ R) σ = (agrees (fs.map (·.eval σ)) bs && evalAll R σ)
  | [], _ => rfl
  | _ :: _, [] => rfl
  | f :: fs, b :: bs => by
    show evalAll ([_] :: (pattern fs bs ++ R)) σ = (((f.eval σ == b) && agrees (fs.map _) bs) && _)
    rw [evalAll_form, evalAll_pattern R σ fs bs]
    cases b
    · simp only [Bool.false_eq_true, if_false, Form.eval_not]
      cases f.eval σ <;> rfl
    · simp only [if_true]
      cases f.eval σ <;> rfl

theorem pattern_over {V : List Nat} {R : List Con} (ho : Over V R) : ∀ {fs : List Form} {bs : List Bool},
    (∀ f ∈ fs, ∀ v ∈ f.vars, v ∈ V) → Over V (pattern fs bs ++ R)
  | [], _, _ => ho
  | _ :: _, [], _ => ho
  | f :: fs, b :: bs, h => fun d hd g hg v m => by
    cases List.mem_cons.mp hd with
    | inl e =>
      subst e
      have := List.mem_singleton.mp hg
      subst this
      refine h f (List.mem_cons_self _ _) v ?_
      cases b <;> exact m
    | inr hd => exact pattern_over ho (fun f m => h f (List.mem_cons_of_mem _ m)) d hd g hg v m

theorem swapsOk_get {a V R fs} : ∀ {rs : List Ren} {j i : Nat}, swapsOk a V R fs j rs = true → i < rs.length →
    ∃ r : Ren, r.permutes a V = true ∧ r.keeps R = true ∧ fs.map (Form.ren r) = (swapAt (j + i) fs).map Form.canon
  | r :: rs, j, i, h, hi => by
    unfold swapsOk at h
    simp only [Bool.and_eq_true, beq_iff_eq] at h
    cases i with
    | zero => exact ⟨r, h.1.1.1, h.1.1.2, h.1.2⟩
    | succ i =>
      obtain ⟨s, hs⟩ := swapsOk_get h.2 (Nat.lt_of_succ_lt_succ hi)
      refine ⟨s, ?_⟩
      rw [show j + (i + 1) = j + 1 + i by omega]; exact hs

theorem collectSubs_get {f : Nat → Option Nat} : ∀ {n : Nat} {acc ks : List Nat}, collectSubs f n acc = some ks →
    ∀ (t x : Nat), ks[t]? = some x → (t < n ∧ f t = some x) ∨ (n ≤ t ∧ acc[t - n]? = some x)
  | 0, acc, ks, h, t, x, hx => by cases h; exact .inr ⟨Nat.zero_le _, hx⟩
  | n + 1, acc, ks, h, t, x, hx => by
    unfold collectSubs at h
    split at h
    · rename_i k hk
      cases collectSubs_get h t x hx with
      | inl h => exact .inl ⟨by omega, h.2⟩
      | inr h =>
        obtain ⟨hn, h⟩ := h
        by_cases e : t = n
        · subst e
          rw [Nat.sub_self] at h
          have : k = x := by simpa using h
          exact .inl ⟨by omega, this ▸ hk⟩
        · refine .inr ⟨by omega, ?_⟩
          rw [show t - n = (t - (n + 1)) + 1 by omega] at h
          simpa using h
    · cases h

/-- Splitting on all forms. -/
theorem count_sums (V : List Nat) (H : Assign → Bool) (σ : Assign) (fs : List Form) : ∀ (rest done : List Form)
    (A : List Bool), A.length = done.length → done ++ rest = fs →
    count V (fun τ => agrees (done.map (·.eval τ)) A && H τ) σ =
      sums (fun b => count V (fun τ => agrees (fs.map (·.eval τ)) b && H τ) σ) rest.length A
  | [], done, A, _, e => by
    rw [List.append_nil] at e; subst e; rfl
  | f :: rest, done, A, hl, e => by
    have snoc : ∀ (b : Bool) (es bs : List Bool) (x : Bool), bs.length = es.length →
        agrees (es ++ [x]) (bs ++ [b]) = (agrees es bs && (x == b)) := fun b es => by
      induction es with
      | nil => intro bs x h; cases bs with
        | nil => show ((x == b) && true) = (true && (x == b)); cases (x == b) <;> rfl
        | cons _ _ => cases h
      | cons a es ih => intro bs x h; cases bs with
        | nil => cases h
        | cons c bs =>
          show ((a == c) && agrees (es ++ [x]) (bs ++ [b])) = (((a == c) && agrees es bs) && (x == b))
          rw [ih bs x (Nat.succ.inj h), Bool.and_assoc]
    have ih := fun b => count_sums V H σ fs rest (done ++ [f]) (A ++ [b]) (by simp [hl]) (by simpa using e)
    show _ = sums _ rest.length (A ++ [true]) + sums _ rest.length (A ++ [false])
    rw [← ih, ← ih, ← count_or]
    · congr 1
      funext τ
      simp only [List.map_append, List.map_cons, List.map_nil]
      rw [snoc _ _ _ _ (by simp [hl]), snoc _ _ _ _ (by simp [hl])]
      cases f.eval τ <;> cases agrees (done.map (·.eval τ)) A <;> cases H τ <;> rfl
    · intro τ
      simp only [List.map_append, List.map_cons, List.map_nil]
      rw [snoc _ _ _ _ (by simp [hl]), snoc _ _ _ _ (by simp [hl])]
      cases f.eval τ <;> cases agrees (done.map (·.eval τ)) A <;> cases H τ <;> rfl

theorem Binom.run_ok {o : Binom} {V : List Nat} {R : List Con} {sub : Nat → List Con → Option Nat} {k : Nat}
    (h : o.run V R sub = some k) (hs : ∀ t, SubSound V (sub t)) (hf : Fresh V) (ho : Over V R) (σ : Assign) :
    count V (evalAll R) σ = k := by
  unfold Binom.run at h
  simp only at h
  split at h
  · rename_i hc
    simp only [Bool.and_eq_true, beq_iff_eq] at hc
    obtain ⟨⟨hv, hlen⟩, hsw⟩ := hc
    have hv : ∀ f ∈ o.forms, ∀ v ∈ f.vars, v ∈ V := fun f hf v m =>
      Vars.has_mem (List.all_eq_true.mp (List.all_eq_true.mp hv f hf) v m)
    split at h
    · rename_i ks hks
      have pat : ∀ b, evalAll (pattern o.forms b ++ R) =
          fun τ => agrees (o.forms.map (·.eval τ)) b && evalAll R τ := fun b =>
        funext fun τ => evalAll_pattern R τ o.forms b
      have total := count_sums V (evalAll R) σ o.forms o.forms [] [] rfl rfl
      have e0 : (fun τ => agrees (List.map (fun f : Form => f.eval τ) []) [] && evalAll R τ) = evalAll R := rfl
      rw [e0] at total
      rw [total]
      refine (pascal_ok (fun j b hj hb => ?_) o.forms.length 0 ks rfl (fun t x hx => ?_) k h).symm
      · obtain ⟨r, hp, hk, e⟩ := swapsOk_get (i := j) hsw (by rw [List.length_map]; omega)
        rw [Nat.zero_add] at e
        obtain ⟨inj, p⟩ := Ren.permutes_ok hp hf
        have dep := (pattern_over ho (bs := b) hv).dep
        rw [pat] at dep
        rw [count_irrel dep V σ (r.pull σ) fun v m n => absurd m n,
          ← count_pull dep inj V σ fun _ m => m, count_perm p]
        congr 1
        funext τ
        rw [Ren.keeps_ok hk]
        have e1 : o.forms.map (fun f : Form => f.eval (r.pull τ)) = swapAt j (o.forms.map (·.eval τ)) := by
          have := congrArg (List.map (fun f : Form => f.eval τ)) e
          simp only [List.map_map] at this
          rw [← swapAt_map]
          refine Eq.trans (List.map_congr_left fun f _ => (Form.eval_ren r f τ).symm)
            (this.trans (List.map_congr_left fun f _ => Form.eval_canon f τ))
        rw [e1, agrees_swap (by rw [List.length_map, hb, Nat.add_zero])]
      · cases collectSubs_get hks t x hx with
        | inr h => simp at h
        | inl h =>
          refine ⟨by omega, ?_⟩
          rw [← hs t _ x h.2 (pattern_over ho hv) σ, pat]
          rfl
    · cases h
  · cases h

namespace SymmetryTest

def lit (i : Int) : Form := ⟨[i.natAbs], decide (i < 0)⟩

/-- A plain search, for constraints that are clauses. -/
def leaf : List Nat → List Con → Nat
  | [], R => if R.isEmpty then 1 else 0
  | v :: V, R =>
    if R.contains [] then 0 else
    let set := fun b => (R.filter fun c => !c.contains ⟨[v], !b⟩).map (·.filter fun f => f.vars != [v])
    leaf V (set true) + leaf V (set false)

inductive Rule where
  | leaf
  | orbit (o : Orbit) (i : Nat) (t : Rule)
  | orbitRest (o : Orbit) (t rest : Rule)
  | binom (o : Binom)

def Rule.run (V : List Nat) : Rule → List Con → Option Nat
  | .leaf, R => some (SymmetryTest.leaf V R)
  | .orbit o i t, R => o.run i V R (t.run V)
  | .orbitRest o t rest, R => o.runRest V R (t.run V) (rest.run V)
  | .binom o, R => o.run V R fun _ R => some (SymmetryTest.leaf V R)

def swap (l : List (Nat × Nat)) : List (Nat × Nat × Bool) :=
  l.bind fun p => [(p.1, p.2, false), (p.2, p.1, false)]

def vars (n : Nat) : List Nat := (List.range n).map (· + 1)

/-- Colorings with 3 colors: vertex v has color c iff 3v+c+1 is true. First the clauses of the vertices, then,
4 for each vertex, the pairs. -/
def coloring (n : Nat) (edges : List (Nat × Nat)) : List Con :=
  let x := fun v c => Int.ofNat (3 * v + c + 1)
  let con := fun (l : List Int) => l.map lit
  (List.range n).bind (fun v => [con [x v 0, x v 1, x v 2], con [-x v 0, -x v 1], con [-x v 0, -x v 2], con [-x v 1, -x v 2]])
    ++ edges.bind fun e => (List.range 3).map fun c => con [-x e.1 c, -x e.2 c]

def triangle := coloring 3 [(0, 1), (0, 2), (1, 2)]
def c01 := swap [(1, 2), (4, 5), (7, 8)]
def c12 := swap [(2, 3), (5, 6), (8, 9)]
def colors : Orbit := ⟨[c01, c12], lit 1, [⟨lit 2, 0, 0, [1]⟩, ⟨lit 3, 0, 1, [3, 2]⟩]⟩
def run (r : Rule) (R := triangle) := r.run (vars 9) R

#guard run .leaf == some 6
#guard run (.orbit colors 0 .leaf) == some 6
#guard run (.orbitRest colors .leaf .leaf) == some 6
-- Then the two colors that are left, for the next vertex; the constraints have moved by one.
#guard run (.orbit colors 0 (.orbitRest ⟨[c12], lit 5, [⟨lit 6, 0, 0, [8]⟩]⟩ .leaf .leaf)) == some 6
-- Color 1 is taken: it is no longer like color 2.
#guard run (.orbit colors 0 (.orbitRest ⟨[c01], lit 4, [⟨lit 5, 0, 0, [6]⟩]⟩ .leaf .leaf)) == none
-- The vertices of a clique: who has color 1.
#guard run (.orbitRest ⟨[swap [(1, 4), (2, 5), (3, 6)], swap [(4, 7), (5, 8), (6, 9)]], lit 1,
  [⟨lit 4, 0, 0, [12]⟩, ⟨lit 7, 0, 1, [18, 15]⟩]⟩ .leaf .leaf) == some 6

-- One case too few, the wrong clause, wrong pairs, the wrong symmetry, an index too large.
#guard run (.orbit { colors with others := colors.others.take 1 } 0 .leaf) == none
#guard run (.orbitRest { colors with others := colors.others.take 1 } .leaf .leaf) == some 6
#guard run (.orbit colors 1 .leaf) == none
#guard run (.orbit colors 99 .leaf) == none
#guard run (.orbit { colors with others := [⟨lit 2, 0, 0, [2]⟩, ⟨lit 3, 0, 1, [3, 2]⟩] } 0 .leaf) == none
#guard run (.orbit { colors with others := [⟨lit 2, 0, 0, []⟩, ⟨lit 3, 0, 1, [3, 2]⟩] } 0 .leaf) == none
#guard run (.orbit { colors with others := [⟨lit 2, 0, 1, [1]⟩, ⟨lit 3, 0, 1, [3, 2]⟩] } 0 .leaf) == none
#guard run (.orbit { colors with others := [⟨lit 2, 0, 0, [1]⟩, ⟨lit 3, 1, 1, [3, 2]⟩] } 0 .leaf) == none
#guard run (.orbit { colors with others := [⟨lit 2, 5, 0, [1]⟩, ⟨lit 3, 0, 1, [3, 2]⟩] } 0 .leaf) == none
-- The same case twice.
#guard run (.orbitRest { colors with others := [⟨lit 1, 0, 1, [1]⟩] } .leaf .leaf) == none
-- Not a permutation, or one that leaves the variables.
#guard run (.orbit { colors with syms := [(1, 2, false) :: swap [(4, 5), (7, 8)], c12] } 0 .leaf) == none
#guard run (.orbit { colors with syms := [swap [(1, 2), (4, 5), (7, 10)], c12] } 0 .leaf) == none
-- Vertex 0 must not have color 1: no symmetry.
#guard run .leaf ([lit (-1)] :: triangle) == some 4
#guard run (.orbit colors 1 .leaf) ([lit (-1)] :: triangle) == none
#guard run (.orbitRest colors .leaf .leaf) (triangle ++ [[lit (-1)]]) == none

-- Two disjoint sets of labels, neither empty, 3 labels.
def sets : List Con := [[1, 2, 3], [4, 5, 6], [-1, -4], [-2, -5], [-3, -6]].map (·.map lit)
def rows : Binom := ⟨[1, 2, 3].map lit, [swap [(1, 2), (4, 5)], swap [(2, 3), (5, 6)]]⟩
#guard Rule.leaf.run (vars 6) sets == some 12
#guard (Rule.binom rows).run (vars 6) sets == some 12
#guard (Rule.binom { rows with swaps := rows.swaps.take 1 }).run (vars 6) sets == none
#guard (Rule.binom { rows with swaps := rows.swaps.reverse }).run (vars 6) sets == none
#guard (Rule.binom { rows with swaps := [swap [(1, 2)], swap [(2, 3)]] }).run (vars 6) sets == none
#guard (Rule.binom rows).run (vars 6) ([lit 4] :: sets) == none
#guard (Rule.binom ⟨[1, 2, 3, 4, 5].map lit, (List.range 4).map fun i => swap [(i + 1, i + 2)]⟩).run (vars 5) [] == some 32

end SymmetryTest
end Certify
