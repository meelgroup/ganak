import Certify.Cases
import Certify.Circuit
import Certify.Rewrite

/-! Reuse of a count: lemmas, and the tree of rules with a rule to apply one. -/

namespace Certify

section SortOrd
variable {α : Type} (le : α → α → Bool)

def mergeOrd (acc : List α) : List α → List α → List α
  | [], w => acc.reverseAux w
  | v, [] => acc.reverseAux v
  | x :: v, y :: w => if le x y then mergeOrd (x :: acc) v (y :: w) else mergeOrd (y :: acc) (x :: v) w
termination_by v w => v.length + w.length

def pairsBy (acc : List (List α)) : List (List α) → List (List α)
  | v :: w :: vs => pairsBy (mergeOrd le [] v w :: acc) vs
  | [v] => acc.reverseAux [v]
  | [] => acc.reverse

def roundsBy : Nat → List (List α) → List α
  | _, [] => []
  | _, [v] => v
  | 0, vs => vs.join
  | k + 1, vs => roundsBy k (pairsBy le [] vs)

def sortOrd (l : List α) : List α := roundsBy le 64 (l.map fun x => [x])
end SortOrd

/-- Without repetitions, if they are next to each other. -/
def dropRep {α} [DecidableEq α] (acc : List α) : List α → List α
  | [] => acc.reverse
  | x :: l => if acc.head? = some x then dropRep acc l else dropRep (x :: acc) l

/-- Equality, in constant stack. -/
def sameList {α} [DecidableEq α] : List α → List α → Bool
  | [], [] => true
  | x :: v, y :: w => x = y && sameList v w
  | _, _ => false

def sortNat (v : List Nat) : List Nat := mergeAll 64 (v.map fun x => [x])

def varsLe : List Nat → List Nat → Ordering
  | [], [] => .eq
  | [], _ :: _ => .lt
  | _ :: _, [] => .gt
  | x :: v, y :: w => if x < y then .lt else if y < x then .gt else varsLe v w

def Form.cmp (f g : Form) : Ordering :=
  match varsLe f.vars g.vars with
  | .eq => if f.flip = g.flip then .eq else if g.flip then .lt else .gt
  | o => o

def Con.cmp : Con → Con → Ordering
  | [], [] => .eq
  | [], _ :: _ => .lt
  | _ :: _, [] => .gt
  | f :: c, g :: d =>
    match f.cmp g with
    | .eq => Con.cmp c d
    | o => o

def Con.ordered (c : Con) : Con :=
  dropRep [] (sortOrd (fun f g => f.cmp g != .gt) (c.map fun f => ⟨sortNat f.vars, f.flip⟩))

/-- The same for problems that differ only in the order of constraints, forms and variables, or in repetitions. -/
def canon (R : List Con) : List Con :=
  dropRep [] (sortOrd (fun c d => c.cmp d != .gt) (R.map Con.ordered))

/-- The constraints `cons` over the variables 1..size have `cnt` solutions. -/
structure Lemma where
  size : Nat
  cons : List Con
  cnt : Nat

def upTo (n : Nat) : List Nat := (List.range n).map (· + 1)

/-- Variable `v` of the lemma becomes this literal. -/
def image (a : Array Lit) (v : Nat) : Lit := a.getD (v - 1) ⟨0, true⟩

def Form.rename (a : Array Lit) (f : Form) : Form :=
  ⟨f.vars.map fun v => (image a v).var, xor (parity (fun v => !(image a v).pos) f.vars) f.flip⟩

def useLemma (E : Array Lemma) (j : Nat) (images : List Lit) (V : List Nat) (R : List Con) : Option Nat :=
  match E[j]? with
  | none => none
  | some L =>
    let a := ofList images
    if sameList (sortNat ((upTo L.size).map fun v => (image a v).var)) (sortNat V) &&
        sameList (canon (L.cons.map (·.map (Form.rename a)))) (canon R) then some L.cnt else none

/-- The rules of `Tree` and more. `α` has the methods that are used only at the leaves. -/
inductive RTree (α : Type) where
  | done
  | zero
  | elim (x i : Nat) (t : RTree α)
  | split (f : Form) (yes no : RTree α)
  | sub (i : Nat) (without fails : RTree α)
  | parts (vs : List Nat) (first second : RTree α)
  /-- All of `C` is true, or not. -/
  | cube (C : List Form) (yes no : RTree α)
  /-- The clauses among the constraints have no solution. -/
  | refute (steps : List RupStep)
  /-- Lemma `j`, whose variables become `images`. -/
  | use (j : Nat) (images : List Lit)
  | leaf (a : α)

variable {α : Type}

def RTree.run (leaf : α → List Nat → List Con → Option Nat) (E : Array Lemma) :
    RTree α → List Nat → List Con → Option Nat
  | .done, V, R => if R = [] then some (2 ^ V.length) else none
  | .zero, _, R => if R.contains [] then some 0 else none
  | .elim x i t, V, R =>
    match R[i]? with
    | some [g] =>
      let R' := elimAll g x [] (R.eraseIdx i)
      if occurs x g.vars = 1 ∧ V.contains x ∧ R'.all (·.within (· ≠ x)) then t.run leaf E (V.filter (· ≠ x)) R' else none
    | _ => none
  | .split f yes no, V, R =>
    if f.vars.all V.contains then
      match yes.run leaf E V ([f] :: R), no.run leaf E V ([f.not] :: R) with
      | some a, some b => some (a + b)
      | _, _ => none
    else none
  | .sub i without fails, V, R =>
    match R[i]? with
    | some c =>
      let R' := R.eraseIdx i
      match without.run leaf E V R', fails.run leaf E V (c.map (fun f => [f.not]) ++ R') with
      | some a, some b => some (a - b)
      | _, _ => none
    | none => none
  | .parts vs first second, V, R =>
    let a := table V vs
    let R1 := R.filter (·.within (member a))
    let R2 := R.filter fun c => !c.within (member a)
    if R2.all (·.within fun v => !member a v) then
      match first.run leaf E (V.filter (member a)) R1, second.run leaf E (V.filter fun v => !member a v) R2 with
      | some a, some b => some (a * b)
      | _, _ => none
    else none
  | .cube C yes no, V, R =>
    if C.all fun f => f.vars.all V.contains then
      match yes.run leaf E V (cubeYes C R), no.run leaf E V (cubeNo C R) with
      | some a, some b => some (a + b)
      | _, _ => none
    else none
  | .refute steps, V, R => Refute.run steps V R
  | .use j images, V, R => useLemma E j images V R
  | .leaf a, V, R => leaf a V R

/-- A lemma and the proof of its count. -/
structure Stated (α : Type) where
  size : Nat
  cons : List Con
  proof : RTree α

def Stated.check (leaf : α → List Nat → List Con → Option Nat) (E : Array Lemma) (s : Stated α) : Option Lemma :=
  if s.cons.all (·.within fun v => 0 < v && v ≤ s.size) then
    match s.proof.run leaf E (upTo s.size) s.cons with
    | some k => some ⟨s.size, s.cons, k⟩
    | none => none
  else none

/-- Each lemma may use the earlier ones. -/
def addLemmas (leaf : α → List Nat → List Con → Option Nat) : List (Stated α) → Array Lemma → Option (Array Lemma)
  | [], E => some E
  | s :: ss, E =>
    match s.check leaf E with
    | some L => addLemmas leaf ss (E.push L)
    | none => none

def runProof (leaf : α → List Nat → List Con → Option Nat) (ss : List (Stated α)) (t : RTree α)
    (V : List Nat) (R : List Con) : Option Nat :=
  match addLemmas leaf ss #[] with
  | some E => t.run leaf E V R
  | none => none

/-! ### Sorting keeps the meaning -/

theorem mem_reverseAux {β} {x : β} (a b : List β) : x ∈ a.reverseAux b ↔ x ∈ a ∨ x ∈ b := by
  rw [List.reverseAux_eq, List.mem_append, List.mem_reverse]

theorem mem_mergeOrd {β} {x : β} (le : β → β → Bool) (acc v w : List β) :
    x ∈ mergeOrd le acc v w ↔ x ∈ acc ∨ x ∈ v ∨ x ∈ w := by
  induction acc, v, w using mergeOrd.induct (le := le) with
  | case1 acc w => unfold mergeOrd; simp [mem_reverseAux]
  | case2 acc v h =>
    cases v with
    | nil => exact absurd rfl h
    | cons y v => unfold mergeOrd; simp [mem_reverseAux]
  | case3 acc y v z w h ih =>
    unfold mergeOrd; rw [if_pos h, ih]; simp only [List.mem_cons]
    constructor
    · rintro ((h | h) | h | h | h) <;> simp [h]
    · rintro (h | (h | h) | h | h) <;> simp [h]
  | case4 acc y v z w h ih =>
    unfold mergeOrd; rw [if_neg h, ih]; simp only [List.mem_cons]
    constructor
    · rintro ((h | h) | (h | h) | h) <;> simp [h]
    · rintro (h | (h | h) | h | h) <;> simp [h]

theorem mem_pairsBy {β} {x : β} (le : β → β → Bool) : ∀ (vs acc : List (List β)),
    x ∈ (pairsBy le acc vs).join ↔ x ∈ acc.join ∨ x ∈ vs.join
  | [], acc => by unfold pairsBy; simp
  | [v], acc => by
    unfold pairsBy
    simp only [List.mem_join, mem_reverseAux]
    constructor
    · rintro ⟨l, h | h, hx⟩
      · exact .inl ⟨l, h, hx⟩
      · exact .inr ⟨l, h, hx⟩
    · rintro (⟨l, h, hx⟩ | ⟨l, h, hx⟩)
      · exact ⟨l, .inl h, hx⟩
      · exact ⟨l, .inr h, hx⟩
  | v :: w :: vs, acc => by
    unfold pairsBy
    rw [mem_pairsBy le vs]
    simp only [List.join_cons, List.mem_append, mem_mergeOrd, List.not_mem_nil, false_or]
    constructor
    · rintro (((h | h) | h) | h) <;> simp [h]
    · rintro (h | h | h | h) <;> simp [h]

theorem mem_roundsBy {β} {x : β} (le : β → β → Bool) : ∀ (k : Nat) (vs : List (List β)),
    x ∈ roundsBy le k vs ↔ x ∈ vs.join
  | 0, [] | _ + 1, [] => by simp [roundsBy]
  | 0, [v] | _ + 1, [v] => by simp [roundsBy]
  | 0, _ :: _ :: _ => Iff.rfl
  | k + 1, v :: w :: vs => by
    show x ∈ roundsBy le k (pairsBy le [] (v :: w :: vs)) ↔ _
    rw [mem_roundsBy le k, mem_pairsBy]; simp

theorem join_single {β} : ∀ l : List β, (l.map fun x => [x]).join = l
  | [] => rfl
  | x :: l => congrArg (x :: ·) (join_single l)

theorem mem_sortOrd {β} {x : β} (le : β → β → Bool) (l : List β) : x ∈ sortOrd le l ↔ x ∈ l := by
  unfold sortOrd; rw [mem_roundsBy, join_single]

theorem mem_dropRep {β} [DecidableEq β] {x : β} : ∀ (l acc : List β), x ∈ dropRep acc l ↔ x ∈ acc ∨ x ∈ l
  | [], acc => by simp [dropRep]
  | y :: l, acc => by
    unfold dropRep
    split
    · rename_i h
      have hy : y ∈ acc := by
        cases acc with
        | nil => cases h
        | cons z acc => cases h; exact List.mem_cons_self _ _
      rw [mem_dropRep l acc, List.mem_cons]
      constructor
      · rintro (h | h) <;> simp [h]
      · rintro (h | h | h)
        · exact .inl h
        · exact .inl (h ▸ hy)
        · exact .inr h
    · rw [mem_dropRep l (y :: acc), List.mem_cons, List.mem_cons]
      constructor
      · rintro ((h | h) | h) <;> simp [h]
      · rintro (h | h | h) <;> simp [h]

theorem sameList_eq {β} [DecidableEq β] : ∀ {v w : List β}, sameList v w = true → v = w
  | [], [], _ => rfl
  | [], _ :: _, h | _ :: _, [], h => by cases h
  | x :: v, y :: w, h => by
    simp only [sameList, Bool.and_eq_true, decide_eq_true_eq] at h
    rw [h.1, sameList_eq h.2]

theorem sortNat_perm (v : List Nat) : Perm v (sortNat v) := by
  have := mergeAll_perm 64 (v.map fun x => [x])
  rw [join_single] at this; exact this

theorem parity_perm {v w : List Nat} (p : Perm v w) (σ : Assign) : parity σ v = parity σ w := by
  induction p with
  | nil => rfl
  | cons x _ ih => simp only [parity, ih]
  | swap x y l => simp only [parity]; cases σ x <;> cases σ y <;> cases parity σ l <;> rfl
  | trans _ _ h1 h2 => exact h1.trans h2

theorem Con.eval_ordered (c : Con) (σ : Assign) : c.ordered.eval σ = c.eval σ := by
  have key : ∀ f : Form, Form.eval ⟨sortNat f.vars, f.flip⟩ σ = f.eval σ := fun f => by
    unfold Form.eval; rw [← parity_perm (sortNat_perm f.vars)]
  apply Bool.eq_iff_iff.mpr
  unfold Con.eval
  rw [List.any_eq_true, List.any_eq_true]
  constructor
  · rintro ⟨g, hg, e⟩
    rw [Con.ordered, mem_dropRep, mem_sortOrd] at hg
    obtain ⟨f, hf, rfl⟩ := List.mem_map.mp (hg.resolve_left (List.not_mem_nil g))
    exact ⟨f, hf, (key f).symm.trans e⟩
  · rintro ⟨f, hf, e⟩
    refine ⟨⟨sortNat f.vars, f.flip⟩, ?_, (key f).trans e⟩
    rw [Con.ordered, mem_dropRep, mem_sortOrd]
    exact .inr (List.mem_map.mpr ⟨f, hf, rfl⟩)

theorem eval_canon (R : List Con) (σ : Assign) : evalAll (canon R) σ = evalAll R σ := by
  apply Bool.eq_iff_iff.mpr
  rw [evalAll_iff, evalAll_iff]
  constructor
  · intro h c hc
    rw [← Con.eval_ordered]
    refine h _ ?_
    rw [canon, mem_dropRep, mem_sortOrd]
    exact .inr (List.mem_map.mpr ⟨c, hc, rfl⟩)
  · intro h d hd
    rw [canon, mem_dropRep, mem_sortOrd] at hd
    obtain ⟨c, hc, rfl⟩ := List.mem_map.mp (hd.resolve_left (List.not_mem_nil d))
    rw [Con.eval_ordered]; exact h c hc

/-! ### Renaming keeps the count -/

/-- The values of the old variables, given those of the new ones. -/
def pull (ρ : Nat → Nat) (fl : Nat → Bool) (σ : Assign) : Assign := fun v => xor (σ (ρ v)) (fl v)

theorem count_rename {ρ : Nat → Nat} {fl : Nat → Bool} {g : Assign → Bool} {U : List Nat} (hg : DepOn g U)
    (inj : ∀ v ∈ U, ∀ w ∈ U, ρ v = ρ w → v = w) : ∀ (V : List Nat) (σ : Assign), (∀ v ∈ V, v ∈ U) →
    count (V.map ρ) (fun τ => g (pull ρ fl τ)) σ = count V g (pull ρ fl σ)
  | [], _, _ => rfl
  | v :: V, σ, hV => by
    have hv := hV v (List.mem_cons_self _ _)
    have step : ∀ b, count (V.map ρ) (fun τ => g (pull ρ fl τ)) (upd σ (ρ v) b) =
        count V g (upd (pull ρ fl σ) v (xor b (fl v))) := fun b => by
      rw [count_rename hg inj V _ fun w m => hV w (List.mem_cons_of_mem _ m)]
      refine count_irrel hg V _ _ fun u hu _ => ?_
      by_cases e : u = v
      · subst e; simp [pull, upd]
      · have : ρ u ≠ ρ v := fun h => e (inj u hu v hv h)
        simp only [pull, upd, if_neg this, if_neg e]
    show count (V.map ρ) _ (upd σ (ρ v) true) + count (V.map ρ) _ (upd σ (ρ v) false) =
      count V g (upd _ v true) + count V g (upd _ v false)
    rw [step, step]
    cases fl v
    · rfl
    · exact Nat.add_comm _ _

theorem Perm.symm' {V W : List Nat} (p : Perm V W) : Perm W V := by
  induction p with
  | nil => exact .nil
  | cons x _ ih => exact .cons x ih
  | swap x y l => exact .swap y x l
  | trans _ _ h1 h2 => exact .trans h2 h1

theorem Fresh.perm {V W : List Nat} (p : Perm V W) : Fresh V → Fresh W := by
  induction p with
  | nil => exact id
  | cons x p ih => exact fun h => ⟨fun m => h.1 ((p.mem x).mpr m), ih h.2⟩
  | swap x y l =>
    rintro ⟨h1, h2, h3⟩
    refine ⟨fun m => ?_, fun m => h1 (List.mem_cons_of_mem _ m), h3⟩
    cases List.mem_cons.mp m with
    | inl e => exact h1 (e ▸ List.mem_cons_self _ _)
    | inr m => exact h2 m
  | trans _ _ h1 h2 => exact fun h => h2 (h1 h)

theorem Fresh.inj {ρ : Nat → Nat} : ∀ {U : List Nat}, Fresh (U.map ρ) → ∀ v ∈ U, ∀ w ∈ U, ρ v = ρ w → v = w
  | [], _, _, hv, _, _, _ => by cases hv
  | u :: U, h, v, hv, w, hw, e => by
    cases List.mem_cons.mp hv with
    | inl a =>
      cases List.mem_cons.mp hw with
      | inl b => rw [a, b]
      | inr b => subst a; exact absurd (e ▸ List.mem_map_of_mem ρ b) h.1
    | inr a =>
      cases List.mem_cons.mp hw with
      | inl b => subst b; exact absurd (e ▸ List.mem_map_of_mem ρ a) h.1
      | inr b => exact Fresh.inj h.2 v a w b e

theorem Form.eval_rename (a : Array Lit) (f : Form) (σ : Assign) :
    (f.rename a).eval σ = f.eval (pull (fun v => (image a v).var) (fun v => !(image a v).pos) σ) := by
  have key : ∀ (ρ : Nat → Nat) (fl : Nat → Bool) (vs : List Nat),
      parity (pull ρ fl σ) vs = xor (parity σ (vs.map ρ)) (parity fl vs) := fun ρ fl vs => by
    induction vs with
    | nil => rfl
    | cons v vs ih =>
      simp only [parity, List.map_cons, ih, pull]
      cases σ (ρ v) <;> cases fl v <;> cases parity σ (vs.map ρ) <;> cases parity fl vs <;> rfl
  unfold Form.eval Form.rename
  rw [key, Bool.xor_assoc]

theorem evalAll_rename (a : Array Lit) (σ : Assign) : ∀ R : List Con,
    evalAll (R.map (·.map (Form.rename a))) σ =
      evalAll R (pull (fun v => (image a v).var) (fun v => !(image a v).pos) σ)
  | [] => rfl
  | c :: R => by
    have hc : ∀ c : Con, Con.eval (c.map (Form.rename a)) σ =
        Con.eval c (pull (fun v => (image a v).var) (fun v => !(image a v).pos) σ) := fun c => by
      unfold Con.eval
      induction c with
      | nil => rfl
      | cons f c ih => simp only [List.map_cons, List.any_cons, ih, Form.eval_rename]
    show (Con.eval (c.map _) σ && evalAll (R.map _) σ) = (Con.eval c _ && evalAll R _)
    rw [hc, evalAll_rename a σ R]

/-! ### Soundness -/

def Lemma.Holds (L : Lemma) : Prop :=
  Over (upTo L.size) L.cons ∧ ∀ σ, count (upTo L.size) (evalAll L.cons) σ = L.cnt

def EnvOk (E : Array Lemma) : Prop := ∀ (j : Nat) (L : Lemma), E[j]? = some L → L.Holds

theorem useLemma_sound {E : Array Lemma} (hE : EnvOk E) (j : Nat) (images : List Lit) :
    Sound (useLemma E j images) := by
  intro V R k h hf _ σ
  unfold useLemma at h
  split at h
  · cases h
  · rename_i L hL
    simp only at h
    split at h
    · rename_i hc
      cases h
      obtain ⟨over, cnt⟩ := hE j L hL
      rw [Bool.and_eq_true] at hc
      have pV := sortNat_perm V
      rw [← sameList_eq hc.1] at pV
      have p := pV.trans (sortNat_perm _).symm'
      have e : evalAll R = fun τ => evalAll L.cons (pull _ _ τ) := funext fun τ => by
        rw [← eval_canon, ← sameList_eq hc.2, eval_canon, evalAll_rename]
      rw [count_perm p, e, count_rename over.dep (Fresh.inj (hf.perm p)) _ σ fun _ m => m, cnt]
    · cases h

theorem RTree.run_ok {leaf : α → List Nat → List Con → Option Nat} (hl : ∀ a, Sound (leaf a))
    {E : Array Lemma} (hE : EnvOk E) : ∀ {t : RTree α} {V : List Nat} {R : List Con} {k : Nat},
    t.run leaf E V R = some k → Fresh V → Over V R → ∀ σ, count V (evalAll R) σ = k
  | .done, V, R, k, h, _, _, σ => by
    unfold RTree.run at h
    split at h
    · rename_i e; cases h; subst e; exact count_const_true V σ
    · cases h
  | .zero, V, R, k, h, _, _, σ => by
    unfold RTree.run at h
    split at h
    · rename_i e
      cases h
      have hm : ([] : Con) ∈ R := by simpa using e
      have : evalAll R = fun _ => false := funext fun τ => by
        cases e : evalAll R τ
        · rfl
        · exact absurd (evalAll_iff.mp e _ hm) (by simp [Con.eval])
      rw [this]; exact count_const_false V σ
    · cases h
  | .elim x i t, V, R, k, h, hf, ho, σ => by
    unfold RTree.run at h
    split at h
    · rename_i g hg
      simp only at h
      split at h
      · rename_i hc
        obtain ⟨once, hx, hw⟩ := hc
        have hx : x ∈ V := by simpa using hx
        have hm := mem_get hg
        have hw : ∀ c ∈ elimAll g x [] (R.eraseIdx i), ∀ f ∈ c, ∀ v ∈ f.vars, v ≠ x := fun c hc f hf v hv => by
          simpa using Con.within_iff.mp (List.all_eq_true.mp hw c hc) f hf v hv
        have ih := RTree.run_ok hl hE h (hf.filter _) (fun c hc f hf v hv => by
          refine List.mem_filter.mpr ⟨?_, by simpa using hw c hc f hf v hv⟩
          cases elimAll_vars hc hf hv with
          | inl h => exact ho _ hm g (List.mem_cons_self _ _) v h
          | inr h =>
            obtain ⟨d, hd, e, he, hz⟩ := h
            exact ho d (mem_erase (hd.resolve_left (List.not_mem_nil d))) e he v hz) σ
        rw [count_perm (perm_front hf hx), ← ih]
        rw [show evalAll R = fun σ => g.eval σ && evalAll (R.eraseIdx i) σ from funext fun τ => by
          rw [evalAll_erase hg]; simp [Con.eval]]
        refine count_elim (fun m => by simpa using (List.mem_filter.mp m).2) once (fun τ hτ => ?_) (fun τ b => ?_) σ
        · rw [elimAll_eval hτ]; simp [evalAll]
        · exact evalAll_agree fun c hc f hf v hv => by simp [upd, hw c hc f hf v hv]
      · cases h
    · cases h
  | .split f yes no, V, R, k, h, hf, ho, σ => by
    unfold RTree.run at h
    split at h
    · rename_i hv
      have hv : ∀ v ∈ f.vars, v ∈ V := fun v m => by simpa using List.all_eq_true.mp hv v m
      split at h
      · rename_i a b ha hb
        cases h
        have hy := RTree.run_ok hl hE ha hf (fun c hc g hg v m => by
          cases List.mem_cons.mp hc with
          | inl e => subst e; cases List.mem_singleton.mp hg; exact hv v m
          | inr hc => exact ho c hc g hg v m) σ
        have hn := RTree.run_ok hl hE hb hf (fun c hc g hg v m => by
          cases List.mem_cons.mp hc with
          | inl e => subst e; cases List.mem_singleton.mp hg; exact hv v m
          | inr hc => exact ho c hc g hg v m) σ
        rw [← hy, ← hn, ← count_or]
        · congr 1
          funext τ
          show evalAll R τ = ((Con.eval [f] τ && evalAll R τ) || (Con.eval [f.not] τ && evalAll R τ))
          generalize evalAll R τ = r
          simp only [Con.eval, List.any_cons, List.any_nil, Form.eval_not]
          cases f.eval τ <;> simp
        · intro τ
          show ((Con.eval [f] τ && _) && (Con.eval [f.not] τ && _)) = _
          simp only [Con.eval, List.any_cons, List.any_nil, Form.eval_not]
          cases f.eval τ <;> simp
      · cases h
    · cases h
  | .sub i without fails, V, R, k, h, hf, ho, σ => by
    unfold RTree.run at h
    split at h
    · rename_i c hc
      simp only at h
      split at h
      · rename_i a b ha hb
        cases h
        have ho' : Over V (R.eraseIdx i) := fun d hd => ho d (mem_erase hd)
        have hw := RTree.run_ok hl hE ha hf ho' σ
        have hn := RTree.run_ok hl hE hb hf (fun d hd g hg v m => by
          cases List.mem_append.mp hd with
          | inr hd => exact ho' d hd g hg v m
          | inl hd =>
            obtain ⟨e, he, rfl⟩ := List.mem_map.mp hd
            cases List.mem_singleton.mp hg
            exact ho c (mem_get hc) e he v m) σ
        have : count V (evalAll (R.eraseIdx i)) σ = count V (evalAll R) σ +
            count V (evalAll (c.map (fun f => [f.not]) ++ R.eraseIdx i)) σ := by
          rw [← count_or]
          · congr 1
            funext τ
            rw [evalAll_erase hc, evalAll_fails]
            cases c.eval τ <;> simp
          · intro τ
            rw [evalAll_erase hc, evalAll_fails]
            cases c.eval τ <;> simp
        omega
      · cases h
    · cases h
  | .parts vs first second, V, R, k, h, hf, ho, σ => by
    unfold RTree.run at h
    simp only at h
    split at h
    · rename_i hs
      split at h
      · rename_i a b ha hb
        cases h
        have o1 : Over (V.filter (member (table V vs))) (R.filter (·.within (member (table V vs)))) := fun c hc f hf v hv =>
          List.mem_filter.mpr ⟨ho c (List.mem_filter.mp hc).1 f hf v hv,
            Con.within_iff.mp (List.mem_filter.mp hc).2 f hf v hv⟩
        have o2 : Over (V.filter fun v => !member (table V vs) v)
            (R.filter fun c => !c.within (member (table V vs))) := fun c hc f hf v hv =>
          List.mem_filter.mpr ⟨ho c (List.mem_filter.mp hc).1 f hf v hv,
            Con.within_iff.mp (List.all_eq_true.mp hs c hc) f hf v hv⟩
        have h1 := RTree.run_ok hl hE ha (hf.filter _) o1
        have h2 := RTree.run_ok hl hE hb (hf.filter _) o2
        have := (Counts.mk o1.dep h1).and (Counts.mk o2.dep h2) (fun v hv hw => by
          have a := (List.mem_filter.mp hv).2
          have b := (List.mem_filter.mp hw).2
          rw [a] at b; cases b)
        rw [count_perm (perm_partition (member (table V vs)) V), ← this.cnt σ]
        congr 1
        funext τ
        apply Bool.eq_iff_iff.mpr
        simp only [Bool.and_eq_true, evalAll_iff]
        constructor
        · intro h
          exact ⟨fun c hc => h c (List.mem_filter.mp hc).1, fun c hc => h c (List.mem_filter.mp hc).1⟩
        · rintro ⟨h1, h2⟩ c hc
          cases e : c.within (member (table V vs))
          · exact h2 c (List.mem_filter.mpr ⟨hc, by simp [e]⟩)
          · exact h1 c (List.mem_filter.mpr ⟨hc, e⟩)
      · cases h
    · cases h
  | .cube C yes no, V, R, k, h, hf, ho, σ => by
    unfold RTree.run at h
    split at h
    · rename_i hv
      have hv : ∀ f ∈ C, ∀ v ∈ f.vars, v ∈ V := fun f hf v m => by
        simpa using List.all_eq_true.mp (List.all_eq_true.mp hv f hf) v m
      split at h
      · rename_i a b ha hb
        cases h
        rw [count_cube C, RTree.run_ok hl hE ha hf (cubeYes_over hv ho),
          RTree.run_ok hl hE hb hf (cubeNo_over hv ho)]
      · cases h
    · cases h
  | .refute steps, V, R, k, h, hf, ho, σ => Refute.sound steps V R k h hf ho σ
  | .use j images, V, R, k, h, hf, ho, σ => useLemma_sound hE j images V R k h hf ho σ
  | .leaf a, V, R, k, h, hf, ho, σ => hl a V R k h hf ho σ

theorem RTree.sound {leaf : α → List Nat → List Con → Option Nat} (hl : ∀ a, Sound (leaf a))
    {E : Array Lemma} (hE : EnvOk E) (t : RTree α) : Sound (t.run leaf E) :=
  fun _ _ _ h hf ho σ => RTree.run_ok hl hE h hf ho σ

theorem fresh_upTo (n : Nat) : Fresh (upTo n) := fresh_range n

theorem Stated.check_ok {leaf : α → List Nat → List Con → Option Nat} (hl : ∀ a, Sound (leaf a))
    {E : Array Lemma} (hE : EnvOk E) {s : Stated α} {L : Lemma} (h : s.check leaf E = some L) : L.Holds := by
  unfold Stated.check at h
  split at h
  · rename_i hw
    have ho : Over (upTo s.size) s.cons := fun c hc f hf v hv => by
      have := Con.within_iff.mp (List.all_eq_true.mp hw c hc) f hf v hv
      simp only [Bool.and_eq_true, decide_eq_true_eq] at this
      exact List.mem_map.mpr ⟨v - 1, mem_range (by omega), by omega⟩
    split at h
    · rename_i k hk
      cases h
      exact ⟨ho, RTree.run_ok hl hE hk (fresh_upTo _) ho⟩
    · cases h
  · cases h

theorem addLemmas_ok {leaf : α → List Nat → List Con → Option Nat} (hl : ∀ a, Sound (leaf a)) :
    ∀ {ss : List (Stated α)} {E E' : Array Lemma}, EnvOk E → addLemmas leaf ss E = some E' → EnvOk E'
  | [], _, _, hE, h => by cases h; exact hE
  | s :: ss, E, E', hE, h => by
    unfold addLemmas at h
    split at h
    · rename_i L hL
      refine addLemmas_ok hl (fun j M hj => ?_) h
      rw [Array.get?_push] at hj
      by_cases e : j = E.size
      · rw [if_pos e] at hj; cases hj; exact Stated.check_ok hl hE hL
      · rw [if_neg e] at hj; exact hE j M hj
    · cases h

theorem runProof_sound {leaf : α → List Nat → List Con → Option Nat} (hl : ∀ a, Sound (leaf a))
    (ss : List (Stated α)) (t : RTree α) : Sound (runProof leaf ss t) := by
  intro V R k h
  unfold runProof at h
  split at h
  · rename_i E hE
    exact RTree.sound hl (addLemmas_ok hl (fun j L hj => absurd (lt_of_get hj) (Nat.not_lt_zero _)) hE) t V R k h
  · cases h

private def L (v : Nat) : Form := ⟨[v], false⟩
private def N (v : Nat) : Form := ⟨[v], true⟩
private def run := runProof (α := Empty) fun a _ _ => nomatch a
private def p (v : Nat) : Lit := ⟨v, true⟩
private def n (v : Nat) : Lit := ⟨v, false⟩
private def or2 : Stated Empty := ⟨2, [[L 1, L 2]], .sub 0 .done (.elim 1 0 (.elim 2 0 .done))⟩
private def two : List Con := [[N 7, L 5], [L 2, L 9]]
private def V : List Nat := [2, 5, 7, 9]

#guard run [or2] (.parts [2, 9] (.use 0 [p 2, p 9]) (.use 0 [p 5, n 7])) V two = some 9
#guard run [or2] (.parts [2, 9] (.use 0 [p 9, p 2]) (.use 0 [n 7, p 5])) V two = some 9
#guard run [or2] (.parts [2, 9] (.use 0 [p 2, p 9]) (.use 0 [p 5, p 7])) V two = none
#guard run [or2] (.parts [2, 9] (.use 0 [p 2, p 2]) (.use 0 [p 5, n 7])) V two = none
#guard run [or2] (.parts [2, 9] (.use 0 [p 2]) (.use 0 [p 5, n 7])) V two = none
#guard run [or2] (.parts [2, 9] (.use 1 [p 2, p 9]) (.use 0 [p 5, n 7])) V two = none
#guard run [] (.use 0 [p 1, p 2]) [1, 2] [[L 1, L 2]] = none
#guard run [or2] (.use 0 [p 1, p 2]) [1, 2, 3] [[L 1, L 2]] = none
#guard run [or2] (.use 0 [p 1, p 2]) [1, 2] [[L 1, L 2], [L 1]] = none
#guard run [or2] (.use 0 [p 1, p 2]) [1, 2] [[L 2, L 1, L 2], [L 1, L 2]] = some 3
-- a lemma that uses another
#guard run [or2, ⟨4, [[L 1, L 2], [L 3, N 4]], .parts [1, 2] (.use 0 [p 1, p 2]) (.use 0 [p 3, n 4])⟩]
  (.use 1 [p 2, p 5, p 9, n 7]) V two = none
#guard run [or2, ⟨4, [[L 1, L 2], [L 3, N 4]], .parts [1, 2] (.use 0 [p 1, p 2]) (.use 0 [p 3, n 4])⟩]
  (.use 1 [p 2, p 9, p 5, p 7]) V two = some 9
-- a lemma with a variable out of range, and one that uses itself
#guard run [⟨1, [[L 1, L 2]], .sub 0 .done (.elim 1 0 (.elim 2 0 .done))⟩] .done [1] [] = none
#guard run [⟨2, [], .use 0 [p 1, p 2]⟩] .done [1] [] = none
-- parity: flipping two variables of three changes nothing, flipping one does
private def par : Stated Empty := ⟨3, [[⟨[1, 2, 3], false⟩], [L 1, L 2]], .elim 3 0 (.use 0 [p 1, p 2])⟩
#guard run [or2, par] (.use 1 [n 6, n 4, p 5]) [4, 5, 6] [[N 4, N 6], [⟨[4, 5, 6], false⟩]] = some 3
#guard run [or2, par] (.use 1 [n 6, p 4, p 5]) [4, 5, 6] [[L 4, N 6], [⟨[4, 5, 6], false⟩]] = none
#guard run [or2, par] (.use 1 [n 6, p 4, p 5]) [4, 5, 6] [[L 4, N 6], [⟨[4, 5, 6], true⟩]] = some 3

private def neq : List Con := [[L 1, L 2], [N 1, N 2]]
private def one : RTree Empty := .elim 1 0 (.elim 2 0 .done)
private def rest : List RupStep := [⟨[p 1], [0, 2]⟩, ⟨[], [4, 1, 3]⟩]
#guard run [] (.cube [L 1, N 2] one (.cube [N 1, L 2] one (.refute rest))) [1, 2] neq = some 2
-- a case is missing, a case not over the variables
#guard run [] (.cube [L 1, N 2] one (.refute rest)) [1, 2] neq = none
#guard run [] (.cube [L 3] one (.refute rest)) [1, 2] neq = none

end Certify
