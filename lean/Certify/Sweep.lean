-- SPDX-License-Identifier: MIT

/-
Rule `y` of count proofs: sets the variables in a fixed order. After each one, the ways to set the variables
so far that satisfy the same open constraints are merged into one state with their number.
-/
import Certify.Constraint

namespace Certify

/-- The variables, in the order in which they are set. Those left out must be free. -/
structure Sweep where
  order : List Nat

namespace Sweep

/-! ### Tables from states to numbers -/

inductive Table where
  | nil
  | leaf (key num : Nat) (rest : Table)
  | node (l r : Table)

namespace Table

def sum (g : Nat → Nat) : Table → Nat
  | nil => 0
  | leaf k m t => m * g k + t.sum g
  | node l r => l.sum g + r.sum g

def depth : Nat := 24

-- On their own, else they are converted at every call.
def hashMod : Nat := 2305843009213693951
def hashMul : UInt64 := 0x9e3779b97f4a7c15

def hash (k : Nat) : UInt64 := ((k % hashMod).toUInt64 * hashMul) >>> 36

/-- The hash says where to look. A wrong place would only leave states apart. -/
def ins (k m : Nat) : Nat → UInt64 → Table → Table
  | _, _, nil => leaf k m nil
  | 0, h, leaf k' m' t => if k = k' then leaf k' (m + m') t else leaf k' m' (ins k m 0 h t)
  | 0, _, t => leaf k m t
  | d + 1, h, node l r =>
    if h &&& 1 = 0 then node (ins k m d (h >>> 1) l) r else node l (ins k m d (h >>> 1) r)
  | d + 1, h, leaf k' m' t =>
    if k = k' then leaf k' (m + m') t
    else
      let h' := hash k' >>> (depth - (d + 1)).toUInt64
      let old := leaf k' m' t
      if h &&& 1 = 0 then
        if h' &&& 1 = 0 then node (ins k m d (h >>> 1) old) nil else node (leaf k m nil) old
      else
        if h' &&& 1 = 0 then node old (leaf k m nil) else node nil (ins k m d (h >>> 1) old)

theorem sum_ins (g : Nat → Nat) (k m : Nat) : ∀ (d : Nat) (h : UInt64) (t : Table),
    (ins k m d h t).sum g = m * g k + t.sum g
  | 0, _, nil => by simp [ins, sum]
  | d + 1, _, nil => by simp [ins, sum]
  | 0, h, leaf k' m' t => by
    unfold ins; split
    · rename_i e; subst e; simp only [sum, Nat.add_mul]; omega
    · simp only [sum, sum_ins g k m 0 h t]; omega
  | 0, _, node l r => by simp [ins, sum]
  | d + 1, h, node l r => by
    unfold ins; split <;> simp only [sum, sum_ins g k m d] <;> omega
  | d + 1, h, leaf k' m' t => by
    unfold ins; split
    · rename_i e; subst e; simp only [sum, Nat.add_mul]; omega
    · simp only
      split <;> split <;> simp only [sum, sum_ins g k m d] <;> omega

end Table

/-! ### Constraints and states

A state is a number. Bit `sat` says that the constraint is satisfied, bit `p` of a form is the parity
of its variables so far. Both are 0 before the first variable and after the last one. -/

structure SCon where
  sat : Nat
  lits : List (Nat × Bool)
  forms : List (Nat × Form)

def litVal (σ : Assign) (l : Nat × Bool) : Bool := σ l.1 == l.2
def formVal (k : Nat) (σ : Assign) (f : Nat × Form) : Bool := xor (k.testBit f.1) (f.2.eval σ)

namespace SCon

def val (c : SCon) (k : Nat) (σ : Assign) : Bool :=
  k.testBit c.sat || (c.lits.any (litVal σ) || c.forms.any (formVal k σ))

def places (c : SCon) : List Nat := c.sat :: c.forms.map (·.1)

end SCon

def last (x : Nat) (f : Nat × Form) : Bool := f.2.vars.all (· == x)
def odd (x : Nat) (vs : List Nat) : Bool := vs.foldl (fun b v => if v = x then !b else b) false
def without (x : Nat) (vs : List Nat) : List Nat := vs.filter (· != x)

/-- `c` once `x` has its value. -/
def SCon.drop (x : Nat) (c : SCon) : SCon where
  sat := c.sat
  lits := c.lits.filter (·.1 != x)
  forms := (c.forms.filter (!last x ·)).map fun f => (f.1, ⟨without x f.2.vars, f.2.flip⟩)

def bit (p : Nat) : Nat := 1 <<< p
def clear (k p : Nat) : Nat := if k.testBit p then k ^^^ bit p else k

def SCon.hit (x : Nat) (b : Bool) (c : SCon) : Bool := c.lits.any fun l => l.1 == x && l.2 == b

def formHit (x : Nat) (b : Bool) (k : Nat) (f : Nat × Form) : Bool :=
  last x f && xor (k.testBit f.1) (xor (b && odd x f.2.vars) f.2.flip)

def formStep (x : Nat) (b : Bool) (k : Nat) (f : Nat × Form) : Nat :=
  if last x f then clear k f.1 else if b && odd x f.2.vars then k ^^^ bit f.1 else k

def plainStep (x : Nat) (b : Bool) (k : Nat) (c : SCon) : Nat := if c.hit x b then k ||| bit c.sat else k

def mixedStep (x : Nat) (b : Bool) (k : Nat) (c : SCon) : Nat :=
  if k.testBit c.sat || (c.hit x b || c.forms.any (formHit x b k)) then
    c.forms.foldl (fun k f => clear k f.1) k ||| bit c.sat
  else c.forms.foldl (formStep x b) k

def SCon.closed (c : SCon) : Bool := c.lits.isEmpty && c.forms.isEmpty

def closeMask (cs : List SCon) : Nat := cs.foldl (fun a c => if c.closed then a ||| bit c.sat else a) 0

/-- What setting a variable does to a state. -/
structure Layer where
  x : Nat
  yes : Nat
  no : Nat
  mixed : List SCon
  close : Nat
  shift : Nat

def Layer.next (L : Layer) (b : Bool) (k : Nat) : Nat :=
  L.mixed.foldl (mixedStep L.x b) (k ||| if b then L.yes else L.no)

def Layer.put (L : Layer) (b : Bool) (k m : Nat) (t : Table) : Table :=
  let k := L.next b k
  if k &&& L.close = L.close then
    let k := (k ^^^ L.close) >>> L.shift
    t.ins k m Table.depth (Table.hash k)
  else t

def Layer.step (L : Layer) : Table → Table → Table
  | .nil, acc => acc
  | .leaf k m t, acc => L.step t (L.put false k m (L.put true k m acc))
  | .node l r, acc => L.step r (L.step l acc)

/-- Moves the places down by `s`, which keeps the states short. -/
def SCon.slide (s : Nat) (c : SCon) : SCon := ⟨c.sat - s, c.lits, c.forms.map fun f => (f.1 - s, f.2)⟩

/-- How far the places can move, but no small steps. -/
def slack (cs : List SCon) : Nat :=
  let s := match cs with
    | [] => 0
    | c :: _ => c.sat
  if 64 ≤ s && cs.all fun c => c.places.all (s ≤ ·) then s else 0

def hitMask (x : Nat) (b : Bool) (A : List SCon) : Nat := A.foldl (plainStep x b) 0

/-- `A` are the open constraints that are clauses, `B` the others. -/
def go : List Nat → List Nat → List SCon → List SCon → Table → Option Nat
  | [], V, A, B, t => if A.isEmpty && B.isEmpty then
      let free := 2 ^ V.length
      some (t.sum fun _ => free) else none
  | x :: o, V, A, B, t =>
    if V.contains x then
      let A' := A.map (·.drop x)
      let B' := B.map (·.drop x)
      let A2 := A'.filter (!·.closed)
      let B2 := B'.filter (!·.closed)
      let s := slack (A2 ++ B2)
      let L : Layer := ⟨x, hitMask x true A, hitMask x false A, B, closeMask A' ||| closeMask B', s⟩
      go o (V.filter (· ≠ x)) (A2.map (·.slide s)) (B2.map (·.slide s)) (L.step t .nil)
    else none

def asLit (f : Form) : Option (Nat × Bool) :=
  match f.vars with
  | [v] => some (v, !f.flip)
  | _ => none

def place : Nat → List Form → List (Nat × Form)
  | _, [] => []
  | p, f :: c => (p, f) :: place (p + 1) c

def ofCon (p : Nat) (c : Con) : SCon := ⟨p, c.filterMap asLit, place (p + 1) (c.filter (asLit · |>.isNone))⟩

def number : Nat → List Con → List SCon
  | _, [] => []
  | p, c :: R => ofCon p c :: number (p + 1 + (c.filter (asLit · |>.isNone)).length) R

def size : List Con → Nat
  | [] => 0
  | c :: R => 1 + (c.filter (asLit · |>.isNone)).length + size R

def numberTR (p : Nat) (R : List Con) : List SCon := aux [] p R
where aux (acc : List SCon) (p : Nat) : List Con → List SCon
  | [] => acc.reverse
  | c :: R => aux (ofCon p c :: acc) (p + 1 + (c.filter (asLit · |>.isNone)).length) R

theorem numberTR_aux : ∀ (R : List Con) (acc : List SCon) (p : Nat), numberTR.aux acc p R = acc.reverse ++ number p R
  | [], acc, p => by simp [numberTR.aux, number]
  | c :: R, acc, p => by simp [numberTR.aux, number, numberTR_aux R]

@[csimp] theorem number_eq : @number = @numberTR := by
  funext p R; simp [numberTR, numberTR_aux]

def sizeTR (R : List Con) : Nat := R.foldl (fun a c => a + (1 + (c.filter (asLit · |>.isNone)).length)) 0

theorem sizeTR_fold : ∀ (R : List Con) (a : Nat),
    R.foldl (fun a c => a + (1 + (c.filter (asLit · |>.isNone)).length)) a = a + size R
  | [], _ => rfl
  | c :: R, a => by rw [List.foldl_cons, sizeTR_fold R]; simp only [size, Nat.add_assoc]

@[csimp] theorem size_eq : @size = @sizeTR := by
  funext R; simp [sizeTR, sizeTR_fold]

def plain (c : Con) : Bool := c.all (asLit · |>.isSome)

def has (x : Nat) (c : Con) : Bool := c.any fun f => f.vars.any (· == x)

/-- In the order in which they are opened, so that `slide` finds something to do. -/
def arrange : List Nat → List Con → List Con
  | [], R => R
  | x :: o, R => R.filter (has x) ++ arrange o (R.filter (!has x ·))

def run (p : Sweep) (V : List Nat) (R : List Con) : Option Nat :=
  let R := arrange p.order R
  let A := R.filter plain
  let B := R.filter (!plain ·)
  go p.order V (number 0 A) (number (size A) B) (.leaf 0 1 .nil)

/-! ### Updates that stay in their place -/

def Agree (P : List Nat) (k k' : Nat) : Prop := ∀ q ∈ P, k.testBit q = k'.testBit q

def Apart {α : Type} (pos : α → List Nat) : List α → Prop
  | [] => True
  | c :: l => (∀ d ∈ l, ∀ q ∈ pos c, q ∉ pos d) ∧ Apart pos l

theorem Apart.map {α : Type} {pos : α → List Nat} (g : α → α) (sub : ∀ c, ∀ q ∈ pos (g c), q ∈ pos c) :
    ∀ {l : List α}, Apart pos l → Apart pos (l.map g)
  | [], _ => trivial
  | c :: l, h => ⟨fun d hd q hq hq' => by
      obtain ⟨e, he, rfl⟩ := List.mem_map.mp hd
      exact h.1 e he q (sub c q hq) (sub e q hq'), h.2.map g sub⟩

theorem Apart.filter {α : Type} {pos : α → List Nat} (p : α → Bool) :
    ∀ {l : List α}, Apart pos l → Apart pos (l.filter p)
  | [], _ => trivial
  | c :: l, h => by
    simp only [List.filter]
    cases p c
    · exact h.2.filter p
    · exact ⟨fun d hd => h.1 d (List.mem_filter.mp hd).1, h.2.filter p⟩

theorem Apart.append {α : Type} {pos : α → List Nat} : ∀ {l m : List α}, Apart pos l → Apart pos m →
    (∀ c ∈ l, ∀ d ∈ m, ∀ q ∈ pos c, q ∉ pos d) → Apart pos (l ++ m)
  | [], _, _, h, _ => h
  | c :: l, m, h, h', x => ⟨fun d hd => (List.mem_append.mp hd).elim (h.1 d) (x c (List.mem_cons_self _ _) d),
      Apart.append h.2 h' fun c hc => x c (List.mem_cons_of_mem _ hc)⟩

theorem Apart.left {α : Type} {pos : α → List Nat} : ∀ {l m : List α}, Apart pos (l ++ m) → Apart pos l
  | [], _, _ => trivial
  | c :: l, _, h => ⟨fun d hd => h.1 d (List.mem_append.mpr (.inl hd)), h.2.left⟩

theorem Apart.right {α : Type} {pos : α → List Nat} : ∀ {l m : List α}, Apart pos (l ++ m) → Apart pos m
  | [], _, h => h
  | _ :: l, _, h => Apart.right (l := l) h.2

theorem Apart.cross {α : Type} {pos : α → List Nat} : ∀ {l m : List α}, Apart pos (l ++ m) →
    ∀ c ∈ l, ∀ d ∈ m, ∀ q ∈ pos c, q ∉ pos d
  | e :: l, m, h, c, hc, d, hd, q, hq => by
    cases List.mem_cons.mp hc with
    | inl e => subst e; exact h.1 d (List.mem_append.mpr (.inr hd)) q hq
    | inr hc => exact h.2.cross c hc d hd q hq

theorem Apart.same {α : Type} {pos : α → List Nat} : ∀ {l : List α}, Apart pos l →
    ∀ {c d : α}, c ∈ l → d ∈ l → ∀ {q : Nat}, q ∈ pos c → q ∈ pos d → c = d
  | e :: l, h, c, d, hc, hd, q, hq, hq' => by
    cases List.mem_cons.mp hc with
    | inl e1 =>
      cases List.mem_cons.mp hd with
      | inl e2 => rw [e1, e2]
      | inr hd' => subst e1; exact absurd hq' (h.1 d hd' q hq)
    | inr hc' =>
      cases List.mem_cons.mp hd with
      | inl e2 => subst e2; exact absurd hq (h.1 c hc' q hq')
      | inr hd' => exact h.2.same hc' hd' hq hq'

section fold
variable {α : Type} {pos : α → List Nat} {F : Nat → α → Nat}
  (loc : ∀ k c q, q ∉ pos c → (F k c).testBit q = k.testBit q)

theorem fold_other : ∀ (l : List α) (k q : Nat), (∀ c ∈ l, q ∉ pos c) → (l.foldl F k).testBit q = k.testBit q
  | [], _, _, _ => rfl
  | c :: l, k, q, h => by
    rw [List.foldl_cons, fold_other l _ q fun d hd => h d (List.mem_cons_of_mem _ hd),
      loc k c q (h c (List.mem_cons_self _ _))]

/-- Among updates of different places, each one acts as if it were alone. -/
theorem fold_agree (cong : ∀ c k k', Agree (pos c) k k' → Agree (pos c) (F k c) (F k' c)) :
    ∀ {l : List α} (k : Nat), Apart pos l → ∀ c ∈ l, Agree (pos c) (l.foldl F k) (F k c)
  | d :: l, k, h, c, hc => fun q hq => by
    rw [List.foldl_cons]
    cases List.mem_cons.mp hc with
    | inl e =>
      subst e
      exact fold_other loc l _ q fun d hd => h.1 d hd q hq
    | inr hc =>
      rw [fold_agree cong (F k d) h.2 c hc q hq]
      exact cong c _ _ (fun q hq => loc k d q fun m => h.1 c hc q m hq) q hq
end fold

theorem testBit_bit (p q : Nat) : (bit p).testBit q = decide (p = q) := by
  unfold bit
  rw [Nat.testBit_shiftLeft]
  by_cases h : p = q
  · subst h; simp
  · by_cases h' : q ≥ p
    · have e : (1 : Nat).testBit (q - p) = false := by
        cases e : (1 : Nat).testBit (q - p)
        · rfl
        · have := Nat.testBit_one_eq_true_iff_self_eq_zero.mp e; omega
      simp [h, e]
    · simp [h, h']

theorem testBit_clear (k p q : Nat) : (clear k p).testBit q = (k.testBit q && !decide (p = q)) := by
  unfold clear
  split
  · rename_i h
    rw [Nat.testBit_xor, testBit_bit]
    by_cases e : p = q
    · subst e; simp [h]
    · simp [e]
  · rename_i h
    by_cases e : p = q
    · subst e; simp [h]
    · simp [e]

/-! ### One variable -/

theorem parity_last {x : Nat} : ∀ {vs : List Nat}, vs.all (· == x) = true → without x vs = []
  | [], _ => rfl
  | v :: vs, h => by
    simp only [List.all_cons, Bool.and_eq_true] at h
    have := parity_last h.2
    unfold without at *
    rw [List.filter_cons, this]; simp [bne, h.1]

theorem odd_fold (x : Nat) : ∀ (vs : List Nat) (a : Bool),
    vs.foldl (fun b v => if v = x then !b else b) a = xor a (odd x vs)
  | [], a => by simp [odd]
  | v :: vs, a => by
    unfold odd
    simp only [List.foldl_cons]
    rw [odd_fold x vs, odd_fold x vs]
    split <;> cases a <;> cases odd x vs <;> rfl

theorem parity_set (x : Nat) (b : Bool) (σ : Assign) : ∀ vs : List Nat,
    parity (upd σ x b) vs = xor (b && odd x vs) (parity σ (without x vs))
  | [] => by simp [parity, odd, without]
  | v :: vs => by
    have ho : odd x (v :: vs) = xor (decide (v = x)) (odd x vs) := by
      show vs.foldl _ (if v = x then !false else false) = _
      rw [odd_fold]; by_cases e : v = x <;> simp [e]
    rw [ho]
    by_cases e : v = x
    · subst e
      have : without v (v :: vs) = without v vs := by simp [without, List.filter]
      rw [this]
      simp only [parity, parity_set v b σ vs, upd, if_pos rfl]
      cases b <;> cases odd v vs <;> simp
    · have : without x (v :: vs) = v :: without x vs := by simp [without, List.filter_cons, e, bne]
      rw [this]
      simp only [parity, parity_set x b σ vs, upd, if_neg e]
      cases b <;> cases odd x vs <;> cases σ v <;> simp [e]

def dropForm (x : Nat) (f : Nat × Form) : Nat × Form := (f.1, ⟨without x f.2.vars, f.2.flip⟩)

theorem lits_set (x : Nat) (b : Bool) (σ : Assign) : ∀ ls : List (Nat × Bool),
    ls.any (litVal (upd σ x b)) =
      (ls.any (fun l => l.1 == x && l.2 == b) || (ls.filter (·.1 != x)).any (litVal σ))
  | [] => rfl
  | (v, s) :: ls => by
    rw [List.any_cons, List.any_cons, lits_set x b σ ls]
    by_cases e : v = x
    · subst e
      have : ((v, s) :: ls).filter (·.1 != v) = ls.filter (·.1 != v) := by simp [List.filter]
      rw [this]
      have : litVal (upd σ v b) (v, s) = (s == b) := by simp [litVal, upd]; cases s <;> cases b <;> rfl
      rw [this]
      simp [Bool.or_assoc]
    · have : ((v, s) :: ls).filter (·.1 != x) = (v, s) :: ls.filter (·.1 != x) := by
        simp [List.filter_cons, e, bne]
      rw [this, List.any_cons]
      have : litVal (upd σ x b) (v, s) = litVal σ (v, s) := by simp [litVal, upd, e]
      rw [this]
      have : (v == x) = false := by simpa using e
      simp only [this, Bool.false_and, Bool.false_or]
      cases litVal σ (v, s) <;> simp

theorem form_last {x : Nat} {f : Nat × Form} (h : last x f = true) (b : Bool) (k : Nat) (σ : Assign) :
    formVal k (upd σ x b) f = formHit x b k f := by
  unfold formVal formHit Form.eval
  rw [parity_set, parity_last h, h]; simp [parity]

theorem form_keep {x : Nat} {f : Nat × Form} (h : last x f = false) (b : Bool) (k : Nat) (σ : Assign) :
    formVal (formStep x b k f) σ (dropForm x f) = formVal k (upd σ x b) f := by
  unfold formVal formStep Form.eval dropForm
  simp only [h, if_false, parity_set, Bool.false_eq_true]
  split
  · rename_i e; simp only [Nat.testBit_xor, testBit_bit, e]; simp
    cases k.testBit f.1 <;> cases parity σ (without x f.2.vars) <;> cases f.2.flip <;> rfl
  · rename_i e
    have e : (b && odd x f.2.vars) = false := by simpa using e
    rw [e]; simp

abbrev fpos (f : Nat × Form) : List Nat := [f.1]

theorem formStep_loc (x : Nat) (b : Bool) (k : Nat) (f : Nat × Form) (q : Nat) (h : q ∉ fpos f) :
    (formStep x b k f).testBit q = k.testBit q := by
  have h : ¬ f.1 = q := fun e => h (by simp [fpos, e])
  unfold formStep
  split
  · rw [testBit_clear]; simp [h]
  · split
    · rw [Nat.testBit_xor, testBit_bit]; simp [h]
    · rfl

theorem formStep_cong (x : Nat) (b : Bool) (f : Nat × Form) (k k' : Nat) (h : Agree (fpos f) k k') :
    Agree (fpos f) (formStep x b k f) (formStep x b k' f) := fun q hq => by
  have h := h q hq
  unfold formStep
  split
  · rw [testBit_clear, testBit_clear, h]
  · split
    · rw [Nat.testBit_xor, Nat.testBit_xor, h]
    · exact h

theorem clear_fold (fs : List (Nat × Form)) (k q : Nat) (h : ∀ f ∈ fs, q ≠ f.1) :
    (fs.foldl (fun k f => clear k f.1) k).testBit q = k.testBit q :=
  fold_other (pos := fpos) (fun k c q h => by
    have h : ¬ c.1 = q := fun e => h (by simp [fpos, e])
    rw [testBit_clear]; simp [h]) fs k q fun f hf m => h f hf (by simpa [fpos] using m)

structure Good (c : SCon) : Prop where
  own : ∀ f ∈ c.forms, c.sat ≠ f.1
  apart : Apart fpos c.forms

theorem forms_set {fs : List (Nat × Form)} (ha : Apart fpos fs) (x : Nat) (b : Bool) (k : Nat) (σ : Assign)
    (hn : fs.any (formHit x b k) = false) :
    ((fs.filter (!last x ·)).map (dropForm x)).any (formVal (fs.foldl (formStep x b) k) σ) =
      fs.any (formVal k (upd σ x b)) := by
  have val : ∀ f ∈ fs, last x f = false →
      formVal (fs.foldl (formStep x b) k) σ (dropForm x f) = formVal k (upd σ x b) f := fun f hf hl => by
    rw [← form_keep hl]
    unfold formVal
    rw [fold_agree (pos := fpos) (formStep_loc x b) (formStep_cong x b) k ha f hf (dropForm x f).1
      (by simp [fpos, dropForm])]
  apply Bool.eq_iff_iff.mpr
  simp only [List.any_eq_true, List.mem_map, List.mem_filter]
  constructor
  · rintro ⟨_, ⟨f, ⟨hf, hl⟩, rfl⟩, h⟩
    exact ⟨f, hf, by rw [← val f hf (by simpa using hl)]; exact h⟩
  · rintro ⟨f, hf, h⟩
    cases hl : last x f
    · exact ⟨_, ⟨f, ⟨hf, by simp [hl]⟩, rfl⟩, by rw [val f hf hl]; exact h⟩
    · rw [form_last hl] at h
      have : fs.any (formHit x b k) = true := List.any_eq_true.mpr ⟨f, hf, h⟩
      rw [this] at hn; cases hn

theorem mixed_ok {c : SCon} (hg : Good c) (x : Nat) (b : Bool) (k : Nat) (σ : Assign) :
    (c.drop x).val (mixedStep x b k c) σ = c.val k (upd σ x b) := by
  unfold SCon.val
  rw [lits_set]
  show ((mixedStep x b k c).testBit c.sat || _) = _
  by_cases h : (k.testBit c.sat || (c.hit x b || c.forms.any (formHit x b k))) = true
  · have : (mixedStep x b k c).testBit c.sat = true := by
      unfold mixedStep; rw [if_pos h, Nat.testBit_or, testBit_bit]; simp
    rw [this, Bool.true_or]
    simp only [Bool.or_eq_true] at h
    rcases h with h | h | h
    · simp [h]
    · unfold SCon.hit at h; rw [h]; simp
    · obtain ⟨f, hf, hh⟩ := List.any_eq_true.mp h
      have hl : last x f = true := by unfold formHit at hh; exact (Bool.and_eq_true _ _ ▸ hh : _ ∧ _).1
      have : c.forms.any (formVal k (upd σ x b)) = true := List.any_eq_true.mpr ⟨f, hf, by rw [form_last hl]; exact hh⟩
      rw [this]; simp
  · have e : mixedStep x b k c = c.forms.foldl (formStep x b) k := by unfold mixedStep; rw [if_neg h]
    have h : (k.testBit c.sat || (c.hit x b || c.forms.any (formHit x b k))) = false := Bool.eq_false_iff.mpr h
    simp only [Bool.or_eq_false_iff] at h
    have h2 : c.lits.any (fun l => l.1 == x && l.2 == b) = false := h.2.1
    have hs : (mixedStep x b k c).testBit c.sat = k.testBit c.sat := by
      rw [e]
      exact fold_other (pos := fpos) (formStep_loc x b) _ _ _ fun f hf m => hg.own f hf (by simpa [fpos] using m)
    rw [hs, h2, Bool.false_or, e]
    congr 2
    exact forms_set hg.apart x b k σ h.2.2

theorem hit_bits (x : Nat) (b : Bool) (k : Nat) (c : SCon) (q : Nat) :
    (plainStep x b k c).testBit q = (k.testBit q || (c.hit x b && decide (c.sat = q))) := by
  unfold plainStep
  split
  · rename_i h; rw [Nat.testBit_or, testBit_bit, h]; simp
  · rename_i h; simp [h]

theorem plain_loc (x : Nat) (b : Bool) (k : Nat) (c : SCon) (q : Nat) (h : q ∉ c.places) :
    (plainStep x b k c).testBit q = k.testBit q := by
  have h : ¬ c.sat = q := fun e => h (by simp [SCon.places, e])
  rw [hit_bits]; simp [h]

theorem mixed_loc (x : Nat) (b : Bool) (k : Nat) (c : SCon) (q : Nat) (h : q ∉ c.places) :
    (mixedStep x b k c).testBit q = k.testBit q := by
  have h1 : ¬ c.sat = q := fun e => h (by simp [SCon.places, e])
  have h2 : ∀ f ∈ c.forms, q ≠ f.1 := fun f hf e =>
    h (List.mem_cons_of_mem _ (List.mem_map.mpr ⟨f, hf, e.symm⟩))
  unfold mixedStep
  split
  · rw [Nat.testBit_or, testBit_bit, clear_fold _ _ _ h2]; simp [h1]
  · exact fold_other (pos := fpos) (formStep_loc x b) _ _ _ fun f hf m => h2 f hf (by simpa [fpos] using m)

theorem val_agree {c : SCon} {k k' : Nat} (h : Agree c.places k k') (σ : Assign) : c.val k σ = c.val k' σ := by
  unfold SCon.val
  rw [h c.sat (List.mem_cons_self _ _)]
  congr 2
  have : ∀ fs : List (Nat × Form), (∀ f ∈ fs, k.testBit f.1 = k'.testBit f.1) →
      fs.any (formVal k σ) = fs.any (formVal k' σ) := fun fs => by
    induction fs with
    | nil => intro _; rfl
    | cons f fs ih =>
      intro h
      rw [List.any_cons, List.any_cons, ih fun g hg => h g (List.mem_cons_of_mem _ hg)]
      unfold formVal
      rw [h f (List.mem_cons_self _ _)]
  exact this _ fun f hf => h f.1 (List.mem_cons_of_mem _ (List.mem_map.mpr ⟨f, hf, rfl⟩))

theorem plain_ok {c : SCon} (hp : c.forms = []) (x : Nat) (b : Bool) (k : Nat) (σ : Assign) :
    (c.drop x).val (plainStep x b k c) σ = c.val k (upd σ x b) := by
  unfold SCon.val
  rw [lits_set, hit_bits]
  show ((k.testBit c.sat || (c.hit x b && decide (c.sat = c.sat))) || _) = _
  unfold SCon.drop SCon.hit
  simp only [hp, List.filter_nil, List.map_nil, List.any_nil, Bool.or_false, decide_True, Bool.and_true,
    Bool.or_assoc]

def sem (cs : List SCon) (k : Nat) (σ : Assign) : Bool := cs.all (·.val k σ)

theorem sem_iff {cs : List SCon} {k : Nat} {σ : Assign} : sem cs k σ = true ↔ ∀ c ∈ cs, c.val k σ = true := by
  simp [sem, List.all_eq_true]

theorem sem_append (A B : List SCon) (k : Nat) (σ : Assign) : sem (A ++ B) k σ = (sem A k σ && sem B k σ) := by
  apply Bool.eq_iff_iff.mpr
  simp only [Bool.and_eq_true, sem_iff, List.mem_append]
  exact ⟨fun h => ⟨fun c m => h c (.inl m), fun c m => h c (.inr m)⟩, fun h c m => m.elim (h.1 c) (h.2 c)⟩

theorem sem_agree {cs : List SCon} {k k' : Nat} {σ : Assign} (h : ∀ c ∈ cs, Agree c.places k k') :
    sem cs k σ = sem cs k' σ := by
  apply Bool.eq_iff_iff.mpr
  simp only [sem_iff]
  exact ⟨fun g c m => val_agree (h c m) σ ▸ g c m, fun g c m => (val_agree (h c m) σ).symm ▸ g c m⟩

/-- Updates at different places, each right for its own constraint, are right together. -/
theorem sem_fold {F : Nat → SCon → Nat} {g : SCon → SCon} (loc : ∀ k c q, q ∉ c.places → (F k c).testBit q = k.testBit q)
    (sub : ∀ c, ∀ q ∈ (g c).places, q ∈ c.places) {σ τ : Assign} : ∀ {cs : List SCon} (k : Nat),
    Apart SCon.places cs → (∀ c ∈ cs, ∀ k, (g c).val (F k c) σ = c.val k τ) →
    sem (cs.map g) (cs.foldl F k) σ = sem cs k τ
  | [], _, _, _ => rfl
  | c :: cs, k, h, ok => by
    show ((g c).val (cs.foldl F (F k c)) σ && sem (cs.map g) (cs.foldl F (F k c)) σ) = (c.val k τ && sem cs k τ)
    rw [sem_fold loc sub (F k c) h.2 fun d hd => ok d (List.mem_cons_of_mem _ hd),
      ← ok c (List.mem_cons_self _ _) k]
    congr 1
    · exact val_agree (fun q hq => fold_other loc cs _ q fun d hd => h.1 d hd q (sub c q hq)) σ
    · exact sem_agree fun d hd q hq => loc k c q fun m => h.1 d hd q m hq

theorem drop_places (x : Nat) (c : SCon) : ∀ q ∈ (c.drop x).places, q ∈ c.places := fun q hq => by
  cases List.mem_cons.mp hq with
  | inl e => exact e ▸ List.mem_cons_self _ _
  | inr h =>
    obtain ⟨g, hg, rfl⟩ := List.mem_map.mp h
    obtain ⟨f, hf, rfl⟩ := List.mem_map.mp hg
    exact List.mem_cons_of_mem _ (List.mem_map.mpr ⟨f, (List.mem_filter.mp hf).1, rfl⟩)

theorem mask_fold (x : Nat) (b : Bool) : ∀ (A : List SCon) (k a : Nat),
    A.foldl (plainStep x b) (k ||| a) = k ||| A.foldl (plainStep x b) a
  | [], _, _ => rfl
  | c :: A, k, a => by
    simp only [List.foldl_cons]
    rw [← mask_fold x b A]
    congr 1
    apply Nat.eq_of_testBit_eq
    intro q
    rw [hit_bits, Nat.testBit_or, Nat.testBit_or, hit_bits, Bool.or_assoc]

theorem hitMask_ok (x : Nat) (b : Bool) (A : List SCon) (k : Nat) : k ||| hitMask x b A = A.foldl (plainStep x b) k := by
  have := mask_fold x b A k 0
  rw [show k ||| 0 = k from Nat.eq_of_testBit_eq fun q => by simp] at this
  exact this.symm

structure Inv (A B : List SCon) : Prop where
  apart : Apart SCon.places (A ++ B)
  plain : ∀ c ∈ A, c.forms = []
  good : ∀ c ∈ B, Good c

theorem set_ok {A B : List SCon} (h : Inv A B) (x : Nat) (b : Bool) (k : Nat) (σ : Assign) :
    sem ((A ++ B).map (·.drop x)) (B.foldl (mixedStep x b) (k ||| hitMask x b A)) σ = sem (A ++ B) k (upd σ x b) := by
  rw [hitMask_ok, List.map_append, sem_append, sem_append]
  have cr := h.apart.cross
  congr 1
  · rw [← sem_fold (g := (·.drop x)) (plain_loc x b) (drop_places x) k h.apart.left
      fun c hc k => plain_ok (h.plain c hc) x b k σ]
    refine sem_agree fun d hd q hq => ?_
    obtain ⟨c, hc, rfl⟩ := List.mem_map.mp hd
    exact fold_other (mixed_loc x b) B _ q fun e he => cr c hc e he q (drop_places x c q hq)
  · rw [sem_fold (g := (·.drop x)) (mixed_loc x b) (drop_places x) _ h.apart.right
      fun c hc k => mixed_ok (h.good c hc) x b k σ]
    exact sem_agree fun d hd q hq => fold_other (plain_loc x b) A _ q fun e he m => cr e he d hd q m hq

/-! ### Constraints without open variables -/

theorem close_bits (q : Nat) : ∀ (cs : List SCon) (a : Nat),
    (cs.foldl (fun a c => if c.closed then a ||| bit c.sat else a) a).testBit q =
      (a.testBit q || cs.any fun c => c.closed && decide (c.sat = q))
  | [], a => by simp
  | c :: cs, a => by
    rw [List.foldl_cons, close_bits q cs, List.any_cons]
    split
    · rename_i h; rw [Nat.testBit_or, testBit_bit, h]; simp [Bool.or_assoc]
    · rename_i h; simp [h]

theorem closeMask_bit {q : Nat} {A B : List SCon} : (closeMask A ||| closeMask B).testBit q = true ↔
    ∃ c ∈ A ++ B, c.closed = true ∧ c.sat = q := by
  unfold closeMask
  rw [Nat.testBit_or, close_bits, close_bits]
  simp only [Nat.zero_testBit, Bool.false_or, Bool.or_eq_true, List.any_eq_true, Bool.and_eq_true,
    decide_eq_true_eq, List.mem_append]
  constructor
  · rintro (⟨c, h, r⟩ | ⟨c, h, r⟩)
    · exact ⟨c, .inl h, r⟩
    · exact ⟨c, .inr h, r⟩
  · rintro ⟨c, h | h, r⟩
    · exact .inl ⟨c, h, r⟩
    · exact .inr ⟨c, h, r⟩

theorem closed_val {c : SCon} (h : c.closed = true) (k : Nat) (σ : Assign) : c.val k σ = k.testBit c.sat := by
  unfold SCon.closed at h
  unfold SCon.val
  cases hl : c.lits with
  | cons a l => rw [hl] at h; cases h
  | nil =>
    cases hf : c.forms with
    | cons a l => rw [hl, hf] at h; cases h
    | nil => simp

theorem close_yes {A B : List SCon} (ha : Apart SCon.places (A ++ B)) {k M : Nat}
    (hM : M = closeMask A ||| closeMask B) (h : k &&& M = M) (σ : Assign) :
    sem (A.filter (!·.closed) ++ B.filter (!·.closed)) (k ^^^ M) σ = sem (A ++ B) k σ := by
  have bits : ∀ {q}, M.testBit q = true ↔ _ := fun {q} => hM ▸ closeMask_bit (q := q)
  have on : ∀ c ∈ A ++ B, c.closed = true → k.testBit c.sat = true := fun c hc h' => by
    have := bits.mpr ⟨c, hc, h', rfl⟩
    rw [← h, Nat.testBit_and, Bool.and_eq_true] at this
    exact this.1
  have same : ∀ c ∈ A ++ B, c.closed = false → c.val (k ^^^ M) σ = c.val k σ := fun c hc h' =>
    val_agree (fun q hq => by
      rw [Nat.testBit_xor]
      cases e : M.testBit q
      · simp
      · obtain ⟨d, hd, hd', rfl⟩ := bits.mp e
        rw [ha.same hd hc (List.mem_cons_self _ _) hq, h'] at hd'
        cases hd') σ
  apply Bool.eq_iff_iff.mpr
  simp only [sem_iff, List.mem_append, List.mem_filter, Bool.not_eq_true']
  constructor
  · intro g c hc
    cases e : c.closed
    · rw [← same c (List.mem_append.mpr hc) e]
      exact g c (hc.imp (⟨·, e⟩) (⟨·, e⟩))
    · rw [closed_val e]; exact on c (List.mem_append.mpr hc) e
  · intro g c hc
    have hc' : c ∈ A ∨ c ∈ B := hc.imp (·.1) (·.1)
    rw [same c (List.mem_append.mpr hc') (hc.elim (·.2) (·.2))]
    exact g c hc'

theorem close_no {A B : List SCon} {k M : Nat} (hM : M = closeMask A ||| closeMask B) (h : ¬ k &&& M = M)
    (σ : Assign) : sem (A ++ B) k σ = false := by
  cases e : sem (A ++ B) k σ
  · rfl
  · refine absurd (Nat.eq_of_testBit_eq fun q => ?_) h
    rw [Nat.testBit_and]
    cases m : M.testBit q
    · simp
    · obtain ⟨c, hc, hc', rfl⟩ := closeMask_bit.mp (hM ▸ m)
      have := sem_iff.mp e c hc
      rw [closed_val hc'] at this
      rw [this]; rfl

/-! ### The sweep -/

theorem sum_step (L : Layer) (g : Bool → Nat → Nat) (g' : Nat → Nat)
    (put : ∀ b k m acc, (L.put b k m acc).sum g' = m * g b k + acc.sum g') :
    ∀ t acc, (L.step t acc).sum g' = t.sum (fun k => g true k + g false k) + acc.sum g'
  | .nil, acc => by simp [Layer.step, Table.sum]
  | .leaf k m t, acc => by
    simp only [Layer.step, Table.sum]
    rw [sum_step L g g' put t, put, put, Nat.mul_add]; omega
  | .node l r, acc => by
    simp only [Layer.step, Table.sum]
    rw [sum_step L g g' put r, sum_step L g g' put l]; omega

theorem Table.sum_congr {g g' : Nat → Nat} (h : ∀ k, g k = g' k) (t : Table) : t.sum g = t.sum g' := by
  rw [show g = g' from funext h]

theorem count_false {V : List Nat} {f : Assign → Bool} (h : ∀ σ, f σ = false) (σ : Assign) : count V f σ = 0 := by
  rw [show f = fun _ => false from funext h]; exact count_const_false V σ

theorem Good.drop {c : SCon} (h : Good c) (x : Nat) : Good (c.drop x) where
  own f hf := by
    obtain ⟨g, hg, rfl⟩ := List.mem_map.mp hf
    exact h.own g (List.mem_filter.mp hg).1
  apart := Apart.map (pos := fpos) (dropForm x) (fun _ _ h => h) (h.apart.filter _)

theorem Inv.next {A B : List SCon} (h : Inv A B) (x : Nat) :
    Inv ((A.map (·.drop x)).filter (!·.closed)) ((B.map (·.drop x)).filter (!·.closed)) where
  apart := by
    rw [← List.filter_append, ← List.map_append]
    exact (h.apart.map (·.drop x) (drop_places x)).filter _
  plain c hc := by
    obtain ⟨d, hd, rfl⟩ := List.mem_map.mp (List.mem_filter.mp hc).1
    simp [SCon.drop, h.plain d hd]
  good c hc := by
    obtain ⟨d, hd, rfl⟩ := List.mem_map.mp (List.mem_filter.mp hc).1
    exact (h.good d hd).drop x

theorem slack_le (cs : List SCon) : ∀ c ∈ cs, ∀ q ∈ c.places, slack cs ≤ q := fun c hc q hq => by
  unfold slack
  simp only
  generalize (match cs with
    | [] => 0
    | c :: _ => c.sat) = s
  split
  · rename_i h
    simp only [Bool.and_eq_true] at h
    simpa using List.all_eq_true.mp (List.all_eq_true.mp h.2 c hc) q hq
  · exact Nat.zero_le _

theorem slide_places {s : Nat} {c : SCon} (h : ∀ q ∈ c.places, s ≤ q) :
    ∀ q ∈ (c.slide s).places, q + s ∈ c.places := fun q hq => by
  cases List.mem_cons.mp hq with
  | inl e =>
    have := h c.sat (List.mem_cons_self _ _)
    rw [show q + s = c.sat from by rw [e]; exact Nat.sub_add_cancel this]
    exact List.mem_cons_self _ _
  | inr hq =>
    obtain ⟨g, hg, rfl⟩ := List.mem_map.mp hq
    obtain ⟨f, hf, rfl⟩ := List.mem_map.mp hg
    have m : f.1 ∈ c.places := List.mem_cons_of_mem _ (List.mem_map.mpr ⟨f, hf, rfl⟩)
    rw [Nat.sub_add_cancel (h _ m)]; exact m

theorem slide_val {s : Nat} {c : SCon} (h : ∀ q ∈ c.places, s ≤ q) (k : Nat) (σ : Assign) :
    (c.slide s).val (k >>> s) σ = c.val k σ := by
  have bits : ∀ q ∈ c.places, (k >>> s).testBit (q - s) = k.testBit q := fun q hq => by
    rw [Nat.testBit_shiftRight, Nat.add_comm, Nat.sub_add_cancel (h q hq)]
  unfold SCon.val SCon.slide
  simp only
  rw [bits c.sat (List.mem_cons_self _ _)]
  congr 2
  have : ∀ fs : List (Nat × Form), (∀ f ∈ fs, f.1 ∈ c.places) →
      (fs.map fun f => (f.1 - s, f.2)).any (formVal (k >>> s) σ) = fs.any (formVal k σ) := fun fs => by
    induction fs with
    | nil => intro _; rfl
    | cons f fs ih =>
      intro g
      rw [List.map_cons, List.any_cons, List.any_cons, ih fun e he => g e (List.mem_cons_of_mem _ he)]
      unfold formVal
      rw [bits f.1 (g f (List.mem_cons_self _ _))]
  exact this _ fun f hf => List.mem_cons_of_mem _ (List.mem_map.mpr ⟨f, hf, rfl⟩)

theorem slide_sem {s : Nat} {cs : List SCon} (h : ∀ c ∈ cs, ∀ q ∈ c.places, s ≤ q) (k : Nat) (σ : Assign) :
    sem (cs.map (·.slide s)) (k >>> s) σ = sem cs k σ := by
  apply Bool.eq_iff_iff.mpr
  simp only [sem_iff, List.mem_map]
  constructor
  · intro g c hc
    rw [← slide_val (h c hc)]; exact g _ ⟨c, hc, rfl⟩
  · rintro g _ ⟨c, hc, rfl⟩
    rw [slide_val (h c hc)]; exact g c hc

theorem Apart.slide {α : Type} {pos : α → List Nat} {g : α → α} {s : Nat} : ∀ {l : List α},
    (∀ c ∈ l, ∀ q ∈ pos (g c), q + s ∈ pos c) → Apart pos l → Apart pos (l.map g)
  | [], _, _ => trivial
  | c :: l, sub, h => ⟨fun d hd q hq hq' => by
      obtain ⟨e, he, rfl⟩ := List.mem_map.mp hd
      exact h.1 e he (q + s) (sub c (List.mem_cons_self _ _) q hq) (sub e (List.mem_cons_of_mem _ he) q hq'),
      Apart.slide (fun d hd => sub d (List.mem_cons_of_mem _ hd)) h.2⟩

theorem Inv.slide {A B : List SCon} {s : Nat} (h : Inv A B) (le : ∀ c ∈ A ++ B, ∀ q ∈ c.places, s ≤ q) :
    Inv (A.map (·.slide s)) (B.map (·.slide s)) where
  apart := by
    rw [← List.map_append]
    exact h.apart.slide fun c hc => slide_places (le c hc)
  plain c hc := by
    obtain ⟨d, hd, rfl⟩ := List.mem_map.mp hc
    simp [SCon.slide, h.plain d hd]
  good c hc := by
    obtain ⟨d, hd, rfl⟩ := List.mem_map.mp hc
    have l := le d (List.mem_append.mpr (.inr hd))
    have lf : ∀ f ∈ d.forms, s ≤ f.1 := fun f hf =>
      l f.1 (List.mem_cons_of_mem _ (List.mem_map.mpr ⟨f, hf, rfl⟩))
    refine ⟨fun f hf e => ?_, Apart.slide (s := s) (pos := fpos) (fun f hf q hq => ?_) (h.good d hd).apart⟩
    · obtain ⟨g, hg, rfl⟩ := List.mem_map.mp hf
      refine (h.good d hd).own g hg ?_
      have e : d.sat - s = g.1 - s := e
      have := l d.sat (List.mem_cons_self _ _)
      have := lf g hg
      omega
    · have hq : q = f.1 - s := List.mem_singleton.mp hq
      rw [hq, Nat.sub_add_cancel (lf f hf)]; exact List.mem_singleton.mpr rfl

theorem go_ok : ∀ {o V : List Nat} {A B : List SCon} {t : Table} {r : Nat}, go o V A B t = some r →
    Fresh V → Inv A B → ∀ σ, t.sum (fun k => count V (sem (A ++ B) k) σ) = r
  | [], V, A, B, t, r, h, _, _, σ => by
    unfold go at h
    split at h
    · rename_i e
      cases h
      cases A with
      | cons a l => cases e
      | nil =>
        cases B with
        | cons a l => cases e
        | nil => exact Table.sum_congr (fun _ => count_const_true V σ) t
    · cases h
  | x :: o, V, A, B, t, r, h, hf, hi, σ => by
    unfold go at h
    split at h
    · rename_i hx
      have hx : x ∈ V := by simpa using hx
      have sl := slack_le ((A.map (·.drop x)).filter (!·.closed) ++ (B.map (·.drop x)).filter (!·.closed))
      have ih := go_ok h (hf.filter _) ((hi.next x).slide sl) σ
      have hn : x ∉ V.filter (· ≠ x) := fun m => by simpa using (List.mem_filter.mp m).2
      have ap := hi.apart.map (·.drop x) (drop_places x)
      rw [List.map_append] at ap
      rw [sum_step _ (fun b k => count (V.filter (· ≠ x)) (sem (A ++ B) k) (upd σ x b))] at ih
      · rw [← ih]
        simp only [Table.sum, Nat.add_zero]
        exact Table.sum_congr (fun k => count_perm (perm_front hf hx) _ σ) t
      · intro b k m acc
        rw [count_upd σ hn, show (fun τ => sem (A ++ B) k (upd τ x b)) = _ from
          funext fun τ => (set_ok hi x b k τ).symm, List.map_append]
        have en : (B.foldl (mixedStep x b) (k ||| if b = true then hitMask x true A else hitMask x false A)) =
            B.foldl (mixedStep x b) (k ||| hitMask x b A) := by cases b <;> rfl
        unfold Layer.put Layer.next
        simp only [en]
        split
        · rename_i hc
          rw [Table.sum_ins]
          congr 2
          exact congrArg (fun f => count _ f σ) (funext fun τ => by
            rw [← List.map_append, slide_sem sl]; exact close_yes ap rfl hc τ)
        · rename_i hc
          rw [count_false (fun τ => close_no rfl hc τ)]; simp
    · cases h

/-! ### The start -/

theorem place_ge : ∀ (fs : List Form) (p : Nat), ∀ f ∈ place p fs, p ≤ f.1 ∧ f.1 < p + fs.length
  | g :: fs, p, f, h => by
    simp only [List.length_cons]
    cases List.mem_cons.mp h with
    | inl e => subst e; exact ⟨Nat.le_refl _, Nat.lt_add_of_pos_right (Nat.succ_pos _)⟩
    | inr h =>
      have := place_ge fs (p + 1) f h
      exact ⟨Nat.le_of_succ_le this.1, by omega⟩

theorem place_apart : ∀ (fs : List Form) (p : Nat), Apart fpos (place p fs)
  | [], _ => trivial
  | f :: fs, p => ⟨fun d hd q hq hq' => by
      have := place_ge fs (p + 1) d hd
      simp only [fpos, List.mem_singleton] at hq hq'
      omega, place_apart fs (p + 1)⟩

theorem ofCon_good (p : Nat) (c : Con) : Good (ofCon p c) where
  own f hf e := by
    have h := (place_ge _ _ f hf).1
    rw [← e] at h
    exact Nat.lt_irrefl p h
  apart := place_apart _ _

theorem ofCon_places {p : Nat} {c : Con} {q : Nat} (h : q ∈ (ofCon p c).places) :
    p ≤ q ∧ q < p + 1 + (c.filter (asLit · |>.isNone)).length := by
  cases List.mem_cons.mp h with
  | inl e => have e : q = p := e; exact ⟨by omega, by omega⟩
  | inr h =>
    obtain ⟨f, hf, rfl⟩ := List.mem_map.mp h
    have := place_ge _ _ f hf; exact ⟨by omega, by omega⟩

theorem number_places : ∀ (R : List Con) (p : Nat), ∀ s ∈ number p R, ∀ q ∈ s.places, p ≤ q ∧ q < p + size R
  | c :: R, p, s, h, q, hq => by
    unfold size
    cases List.mem_cons.mp h with
    | inl e => subst e; have := ofCon_places hq; exact ⟨by omega, by omega⟩
    | inr h => have := number_places R _ s h q hq; exact ⟨by omega, by omega⟩

theorem number_apart : ∀ (R : List Con) (p : Nat), Apart SCon.places (number p R)
  | [], _ => trivial
  | c :: R, p => ⟨fun d hd q hq hq' => by
      have := ofCon_places hq
      have := number_places R _ d hd q hq'
      omega, number_apart R _⟩

theorem number_mem : ∀ {R : List Con} {p : Nat} {s : SCon}, s ∈ number p R → ∃ c ∈ R, ∃ p, s = ofCon p c
  | c :: R, p, s, h => by
    cases List.mem_cons.mp h with
    | inl e => exact ⟨c, List.mem_cons_self _ _, p, e⟩
    | inr h => obtain ⟨d, hd, r⟩ := number_mem h; exact ⟨d, List.mem_cons_of_mem _ hd, r⟩

theorem place_any (σ : Assign) : ∀ (fs : List Form) (p : Nat), (place p fs).any (formVal 0 σ) = fs.any (·.eval σ)
  | [], _ => rfl
  | f :: fs, p => by
    unfold place
    rw [List.any_cons, List.any_cons, place_any σ fs]
    simp [formVal]

theorem asLit_val {f : Form} {l : Nat × Bool} (h : asLit f = some l) (σ : Assign) : litVal σ l = f.eval σ := by
  obtain ⟨vs, fl⟩ := f
  unfold asLit at h
  split at h
  · rename_i v e
    cases h
    simp only at e
    subst e
    simp only [litVal, Form.eval, parity]
    cases σ v <;> cases fl <;> rfl
  · cases h

theorem split_any (σ : Assign) : ∀ c : Con,
    ((c.filterMap asLit).any (litVal σ) || (c.filter (asLit · |>.isNone)).any (·.eval σ)) = c.any (·.eval σ)
  | [] => rfl
  | f :: c => by
    have ih := split_any σ c
    rw [List.any_cons, ← ih]
    cases h : asLit f with
    | none =>
      rw [List.filterMap_cons_none _ _ h, List.filter_cons, h]
      simp only [Option.isNone_none, if_true, List.any_cons]
      cases f.eval σ <;> simp
    | some l =>
      rw [List.filterMap_cons_some _ _ _ h, List.filter_cons, h]
      simp only [Option.isNone_some, List.any_cons, asLit_val h, Bool.false_eq_true, if_false, Bool.or_assoc]

theorem ofCon_val (p : Nat) (c : Con) (σ : Assign) : (ofCon p c).val 0 σ = c.eval σ := by
  unfold SCon.val ofCon
  rw [place_any, split_any]; simp [Con.eval]

theorem number_sem (σ : Assign) : ∀ (R : List Con) (p : Nat), sem (number p R) 0 σ = evalAll R σ
  | [], _ => rfl
  | c :: R, p => by
    show ((ofCon p c).val 0 σ && sem (number _ R) 0 σ) = (c.eval σ && evalAll R σ)
    rw [ofCon_val, number_sem σ R]

theorem start_inv (A B : List Con) (hA : ∀ c ∈ A, plain c = true) : Inv (number 0 A) (number (size A) B) where
  apart := (number_apart A 0).append (number_apart B _) fun c hc d hd q hq hq' => by
    have := number_places A 0 c hc q hq
    have := number_places B _ d hd q hq'
    omega
  plain s hs := by
    obtain ⟨c, hc, p, rfl⟩ := number_mem hs
    have : c.filter (asLit · |>.isNone) = [] := List.filter_eq_nil.mpr fun f hf => by
      have := List.all_eq_true.mp (hA c hc) f hf
      cases h : asLit f with
      | none => rw [h] at this; cases this
      | some l => simp
    simp only [ofCon, this, place]
  good s hs := by
    obtain ⟨c, _, p, rfl⟩ := number_mem hs
    exact ofCon_good p c

theorem arrange_ok (σ : Assign) : ∀ (o : List Nat) (R : List Con), evalAll (arrange o R) σ = evalAll R σ
  | [], _ => rfl
  | x :: o, R => by
    unfold arrange
    rw [evalAll_append, arrange_ok σ o]
    apply Bool.eq_iff_iff.mpr
    simp only [Bool.and_eq_true, evalAll_iff, List.mem_filter]
    constructor
    · rintro ⟨h1, h2⟩ c hc
      cases e : has x c
      · exact h2 c ⟨hc, by simp [e]⟩
      · exact h1 c ⟨hc, e⟩
    · exact fun h => ⟨fun c hc => h c hc.1, fun c hc => h c hc.1⟩

theorem sound (p : Sweep) : Sound p.run := fun V R r h hf _ σ => by
  have := go_ok h hf (start_inv _ _ fun _ hc => (List.mem_filter.mp hc).2) σ
  simp only [Table.sum, Nat.one_mul, Nat.add_zero] at this
  rw [← this]
  congr 1
  funext τ
  rw [sem_append, number_sem, number_sem, ← arrange_ok τ p.order R]
  apply Bool.eq_iff_iff.mpr
  simp only [Bool.and_eq_true, evalAll_iff, List.mem_filter]
  constructor
  · exact fun h => ⟨fun c hc => h c hc.1, fun c hc => h c hc.1⟩
  · rintro ⟨h1, h2⟩ c hc
    cases e : plain c
    · exact h2 c ⟨hc, by simp [e]⟩
    · exact h1 c ⟨hc, e⟩

/-! ### Tests -/

private def cl (ls : List Int) : Con := ls.map fun l => ⟨[l.natAbs], l < 0⟩
private def eqn (vs : List Nat) (b : Bool) : Con := [⟨vs, !b⟩]

#guard run ⟨[1, 2]⟩ [1, 2, 3] [cl [1, 2]] = some 6
#guard run ⟨[2, 1, 3]⟩ [1, 2, 3] [cl [1, 2]] = some 6
#guard run ⟨[1, 2, 3]⟩ [1, 2, 3] [cl [1, 2], cl [-1, 3], cl [-2, -3]] = some 2
#guard run ⟨[1, 2]⟩ [1, 2] [cl [1], cl [-1, 2], cl [-2]] = some 0
#guard run ⟨[1]⟩ [1, 2] [[]] = some 0
#guard run ⟨[]⟩ [1, 2] [] = some 4
#guard run ⟨[1, 2]⟩ [1, 2] [cl [1, -1], cl [2, 2]] = some 2
-- A variable that is missing, there twice, or unknown.
#guard run ⟨[1]⟩ [1, 2] [cl [1, 2]] = none
#guard run ⟨[1, 1, 2]⟩ [1, 2] [cl [1, 2]] = none
#guard run ⟨[1, 2, 3]⟩ [1, 2] [cl [1, 2]] = none
#guard run ⟨List.range 40⟩ (List.range 40) [eqn (List.range 40) true] = some (2 ^ 39)
-- Long enough for the places to move down, with and without forms.
#guard run ⟨List.range 200⟩ (List.range 200)
  ((List.range 199).map fun i => [⟨[i], true⟩, ⟨[i + 1], false⟩]) = some 201
#guard run ⟨List.range 200⟩ (List.range 200) ((List.range 199).map fun i => eqn [i, i + 1] (i % 3 = 0)) = some 2
#guard run ⟨[1, 2, 3, 4]⟩ [1, 2, 3, 4] [[⟨[1, 2], false⟩, ⟨[3, 4], false⟩]] = some 12
#guard run ⟨[1, 2]⟩ [1, 2] [[⟨[1, 1, 2], false⟩]] = some 2

private def brute (n : Nat) (R : List Con) : Nat :=
  ((List.range (2 ^ n)).filter fun a => evalAll R fun v => a.testBit v).length

-- Pseudorandom constraints with up to three forms of up to three of six variables.
private def rand (s : Nat) : Nat := (s * 1103515245 + 12345) % 2147483648
private def pick (s : Nat) : List Con := Id.run do
  let mut s := s
  let mut R := []
  for _ in [0:5] do
    let mut c := []
    s := rand s
    for _ in [0 : 1 + s / 65536 % 3] do
      s := rand s
      let w := 1 + (s / 65536 % 5) / 2
      let mut vs := []
      for _ in [0:w] do
        s := rand s
        vs := s / 65536 % 6 :: vs
      s := rand s
      c := ⟨vs, s / 65536 % 2 = 0⟩ :: c
    R := c :: R
  return R
#guard (List.range 300).all fun s => run ⟨[3, 0, 5, 1, 4, 2]⟩ (List.range 6) (pick s) = some (brute 6 (pick s))

end Sweep
end Certify
