-- SPDX-License-Identifier: MIT

/-
Rule `v` of count proofs: tries all values of the inputs of a circuit, `2 ^ inner.length` of them at a time:
bit `j` of a number is the value in case `j`. The other variables are defined by gates.
-/
import Certify.Symmetry
import Certify.Define

namespace Certify
namespace Bulk

/-- `out` is the OR of the ANDs in `cubes`, the other way round with `flip`. -/
structure Gate where
  out : Nat
  flip : Bool
  cubes : List (List Form)
deriving DecidableEq, Repr

def Gate.eval (g : Gate) (σ : Assign) : Bool := xor (g.cubes.any fun K => K.all (·.eval σ)) g.flip

inductive Op where
  | input (v : Nat)
  | gate (g : Gate)
  | test (c : Con)

def Op.outs : Op → List Nat
  | .input v => [v]
  | .gate g => [g.out]
  | .test _ => []

def Op.reads : Op → List Nat
  | .input _ => []
  | .gate g => conVars g.cubes
  | .test c => conVars [c]
where conVars := Define.conVars

def Op.holds : Op → Assign → Bool
  | .input _, _ => true
  | .gate g, σ => σ g.out == g.eval σ
  | .test c, σ => c.eval σ

/-- The number of solutions, one case after the other. -/
def spec : List Op → Assign → Nat
  | [], _ => 1
  | .input v :: ops, σ => spec ops (upd σ v true) + spec ops (upd σ v false)
  | .gate g :: ops, σ => spec ops (upd σ g.out (g.eval σ))
  | .test c :: ops, σ => if c.eval σ then spec ops σ else 0

/-! ### Many cases at a time -/

def put {α} (a : Array α) (i : Nat) (x : α) : Array α := if h : i < a.size then a.set ⟨i, h⟩ x else a

def form (A : Array Nat) (ones : Nat) : Form → Nat
  | ⟨[v], false⟩ => A.getD v 0
  | ⟨vs, flip⟩ => vs.foldl (fun x v => x ^^^ A.getD v 0) (if flip then ones else 0)

def andOf (A : Array Nat) (ones : Nat) : List Form → Nat
  | [] => ones
  | [f] => form A ones f
  | f :: fs => form A ones f &&& andOf A ones fs

def orOf (A : Array Nat) (ones : Nat) : List (List Form) → Nat
  | [] => 0
  | [K] => andOf A ones K
  | K :: Ks => andOf A ones K ||| orOf A ones Ks

def anyOf (A : Array Nat) (ones : Nat) : Con → Nat
  | [] => 0
  | [f] => form A ones f
  | f :: fs => form A ones f ||| anyOf A ones fs

def gate (A : Array Nat) (ones : Nat) (g : Gate) : Nat :=
  let x := orOf A ones g.cubes
  if g.flip then x ^^^ ones else x

/-- `C` has a counter for each case, spread over its numbers. -/
def tally : List Nat → Nat → List Nat
  | [], x => [x]
  | c :: C, x => if x = 0 then c :: C else (c ^^^ x) :: tally C (c &&& x)

/-- Adds the solutions of all cases in `alive` to `C`. -/
def runOps (ones : Nat) : List Op → Array Nat → Nat → List Nat → List Nat × Array Nat
  | [], A, alive, C => (tally C alive, A)
  | .input v :: ops, A, alive, C =>
    match runOps ones ops (put A v ones) alive C with
    | (C, A) => runOps ones ops (put A v 0) alive C
  | .gate g :: ops, A, alive, C =>
    let x := gate A ones g
    runOps ones ops (put A g.out x) alive C
  | .test c :: ops, A, alive, C =>
    let alive := alive &&& anyOf A ones c
    if alive = 0 then (C, A) else runOps ones ops A alive C

/-- The number of ones among the lowest `2 ^ w` bits. -/
def pop : Nat → Nat → Nat
  | 0, n => n % 2
  | w + 1, n => if n = 0 then 0 else pop w (n % 2 ^ 2 ^ w) + pop w (n >>> 2 ^ w)

def total (w : Nat) : List Nat → Nat
  | [] => 0
  | c :: C => pop w c + 2 * total w C

/-- The values of `vs` in `2 ^ vs.length` cases. -/
def cases : List Nat → List (Nat × Nat)
  | [] => []
  | v :: vs =>
    let N := 2 ^ vs.length
    (v, (2 ^ N - 1) <<< N) :: (cases vs).map fun p => (p.1, p.2 ||| p.2 <<< N)

def countAll (size : Nat) (inner : List Nat) (ops : List Op) : Nat :=
  let ones := 2 ^ 2 ^ inner.length - 1
  let A := (cases inner).foldl (fun A p => put A p.1 p.2) (mkArray size 0)
  total inner.length (runOps ones ops A ones []).1

/-! ### The proof object -/

/-- `help` are the numbers of constraints that are equivalent to the gate. -/
inductive Step where
  | input (v : Nat)
  | gate (g : Gate) (help : List Nat)
  | test (i : Nat)
deriving DecidableEq, Repr

def fetch (R : Array Con) : List Nat → Option (List Con)
  | [] => some []
  | i :: is => match R[i]?, fetch R is with
    | some c, some H => some (c :: H)
    | _, _ => none

def sameSet (c d : Con) : Bool := c.all d.contains && d.all c.contains

/-- For each `f` of `c` the constraint "`p` or not `f`". -/
def pairs (p : Form) : List Con → Con → Bool
  | [], [] => true
  | h :: H, f :: c => (h == [p, f.not] || h == [f.not, p]) && pairs p H c
  | _, _ => false

/-- An OR of any width: "not `p`, or one of `c`", then the `pairs`. -/
def wide (g : Gate) : List Con → Bool
  | [] => false
  | h :: H =>
    let p : Form := ⟨[g.out], g.flip⟩
    let c := g.cubes.join
    g.cubes == c.map (fun f => [f]) && sameSet h (p.not :: c) && pairs p H c

/-- An AND as an OR. -/
def Gate.dual (g : Gate) : Gate :=
  match g.cubes with
  | [K] => ⟨g.out, !g.flip, K.map fun f => [f.not]⟩
  | _ => g

def equivalent (g : Gate) (H : List Con) : Bool :=
  wide g H || wide g.dual H ||
    let vs := g.out :: Define.conVars H ++ Define.conVars g.cubes
    vs.all (· ≠ 0) && match Define.scopeOf 0 [] vs with
      | some s => Define.allOver (fun σ => evalAll H σ == (σ g.out == g.eval σ)) s fun _ => false
      | none => false

def compile (R : Array Con) : List Step → Option (List Op)
  | [] => some []
  | s :: ss =>
    match compile R ss with
    | none => none
    | some ops =>
      match s with
      | .input v => some (.input v :: ops)
      | .gate g help =>
        match fetch R help with
        | some H => if equivalent g H then some (.gate g :: ops) else none
        | none => none
      | .test i =>
        match R[i]? with
        | some c => some (.test c :: ops)
        | none => none

def Step.used : Step → List Nat
  | .input _ => []
  | .gate _ help => help
  | .test i => [i]

def mark : List Nat → Array Bool → Array Bool
  | [], a => a
  | i :: is, a => mark is (put a i true)

def markAll : List Step → Array Bool → Array Bool
  | [], a => a
  | s :: ss, a => markAll ss (mark s.used a)

/-- The constraints that are not marked, as tests. -/
def rest (a : Array Bool) : List Con → Nat → List Op → List Op
  | [], _, acc => acc
  | c :: R, i, acc => rest a R (i + 1) (if a.getD i false then acc else .test c :: acc)

/-- All variables are known before they are read, and get a value once. -/
def ordered : List Op → Array Bool → Bool
  | [], _ => true
  | op :: ops, K =>
    op.reads.all (K.getD · false) && op.outs.all (fun v => v < K.size && !K.getD v false) &&
      ordered ops (mark op.outs K)

end Bulk

structure Bulk where
  /-- Inputs of which all cases are tried at once; at most `Bulk.limit`. -/
  inner : List Nat
  steps : List Bulk.Step
deriving DecidableEq, Repr

namespace Bulk

def limit : Nat := 26

/-- Constraints that no step names are tested at the end. `counter` gets the number of variables, the inputs and the rest. -/
def runWith (counter : Nat → List Nat → List Op → Option Nat) (b : Bulk) (V : List Nat) (R : List Con) : Option Nat :=
  let size := V.foldl max 0 + 1
  match compile (ofList R) b.steps with
  | none => none
  | some ops =>
    let ops := ops ++ rest (markAll b.steps (mkArray R.length false)) R 0 []
    let all := b.inner.map .input ++ ops
    let outs := all.bind Op.outs
    let isVar := mark V (mkArray size false)
    if ordered all (mkArray size false) = true ∧ outs.length = V.length ∧ outs.all (isVar.getD · false) then
      counter size b.inner ops
    else none

def run : Bulk → List Nat → List Con → Option Nat :=
  runWith fun size inner ops => if inner.length ≤ limit then some (countAll size inner ops) else none

/-! ### Counting the cases -/

def sumTo (f : Nat → Nat) : Nat → Nat
  | 0 => 0
  | n + 1 => sumTo f n + f n

theorem sumTo_congr {f g : Nat → Nat} : ∀ {n : Nat}, (∀ j, j < n → f j = g j) → sumTo f n = sumTo g n
  | 0, _ => rfl
  | n + 1, h => by
    simp only [sumTo, sumTo_congr fun j hj => h j (Nat.lt_succ_of_lt hj), h n (Nat.lt_succ_self n)]

theorem sumTo_add (f g : Nat → Nat) : ∀ n, sumTo (fun j => f j + g j) n = sumTo f n + sumTo g n
  | 0 => rfl
  | n + 1 => by simp only [sumTo, sumTo_add f g n]; omega

theorem sumTo_split (f : Nat → Nat) (n : Nat) : ∀ m, sumTo f (n + m) = sumTo f n + sumTo (fun j => f (n + j)) m
  | 0 => rfl
  | m + 1 => by
    show sumTo f (n + m) + f (n + m) = _
    rw [sumTo_split f n m]; simp only [sumTo]; omega

theorem sumTo_zero : ∀ n, sumTo (fun _ => 0) n = 0
  | 0 => rfl
  | n + 1 => sumTo_zero n

theorem sumTo_double (f : Nat → Nat) : ∀ n, sumTo (fun j => 2 * f j) n = 2 * sumTo f n
  | 0 => rfl
  | n + 1 => by simp only [sumTo, sumTo_double f n]; omega

theorem two_pow_succ (w : Nat) : 2 ^ (w + 1) = 2 ^ w + 2 ^ w := by rw [Nat.pow_succ]; omega

/-- The one in core uses `Classical.choice`. -/
theorem ones_bit : ∀ n i : Nat, (2 ^ n - 1).testBit i = decide (i < n)
  | 0, i => by rw [decide_eq_false (Nat.not_lt_zero i)]; exact Nat.zero_testBit i
  | n + 1, 0 => by
    have := Nat.pos_pow_of_pos n (show 0 < 2 by decide)
    rw [Nat.testBit_zero, two_pow_succ, decide_eq_true (by omega), decide_eq_true (Nat.succ_pos n)]
  | n + 1, i + 1 => by
    have := Nat.pos_pow_of_pos n (show 0 < 2 by decide)
    rw [Nat.testBit_succ, two_pow_succ, show (2 ^ n + 2 ^ n - 1) / 2 = 2 ^ n - 1 by omega, ones_bit n i]
    exact decide_eq_decide.mpr (Nat.succ_lt_succ_iff).symm

theorem pop_eq : ∀ (w n : Nat), pop w n = sumTo (fun j => (n.testBit j).toNat) (2 ^ w)
  | 0, n => by
    show n % 2 = 0 + (n.testBit 0).toNat
    rw [Nat.testBit_zero, Nat.zero_add]
    cases Nat.mod_two_eq_zero_or_one n with
    | inl h => rw [h]; rfl
    | inr h => rw [h]; rfl
  | w + 1, n => by
    unfold pop
    split
    · rename_i e
      subst e
      rw [sumTo_congr (g := fun _ => 0) fun j _ => by rw [Nat.zero_testBit]; rfl, sumTo_zero]
    · rw [pop_eq w, pop_eq w, two_pow_succ w, sumTo_split]
      congr 1
      · exact sumTo_congr fun j hj => by rw [Nat.testBit_mod_two_pow, decide_eq_true hj, Bool.true_and]
      · exact sumTo_congr fun j _ => by rw [Nat.testBit_shiftRight]

theorem total_tally (w : Nat) : ∀ (C : List Nat) (x : Nat),
    total w (tally C x) = total w C + sumTo (fun j => (x.testBit j).toNat) (2 ^ w)
  | [], x => by simp only [tally, total, pop_eq]; omega
  | c :: C, x => by
    unfold tally
    split
    · rename_i e
      subst e
      rw [sumTo_congr (g := fun _ => 0) fun j _ => by rw [Nat.zero_testBit]; rfl, sumTo_zero]; rfl
    · simp only [total, total_tally w C, pop_eq]
      have : sumTo (fun j => (c.testBit j).toNat) (2 ^ w) + sumTo (fun j => (x.testBit j).toNat) (2 ^ w) =
          sumTo (fun j => ((c ^^^ x).testBit j).toNat) (2 ^ w) +
          2 * sumTo (fun j => ((c &&& x).testBit j).toNat) (2 ^ w) := by
        rw [← sumTo_double, ← sumTo_add, ← sumTo_add]
        exact sumTo_congr fun j _ => by
          rw [Nat.testBit_xor, Nat.testBit_and]; cases c.testBit j <;> cases x.testBit j <;> rfl
      omega

/-! ### Arrays -/

theorem put_size {α} (a : Array α) (i : Nat) (x : α) : (put a i x).size = a.size := by
  unfold put; split
  · exact Array.size_set _ _ _
  · rfl

theorem getD_eq {α} (a : Array α) (i : Nat) (d : α) : a.getD i d = (a[i]?).getD d := by
  unfold Array.getD
  split
  · rename_i h; rw [Array.getElem?_eq_getElem _ _ h]; rfl
  · rename_i h; rw [Array.getElem?_len_le a (Nat.le_of_not_lt h)]; rfl

theorem put_same {α} {a : Array α} {i : Nat} (h : i < a.size) (x d : α) : (put a i x).getD i d = x := by
  unfold put
  rw [dif_pos h, getD_eq, Array.getElem?_set_eq]; rfl

theorem put_other {α} (a : Array α) {i j : Nat} (h : i ≠ j) (x d : α) : (put a i x).getD j d = a.getD j d := by
  unfold put
  split
  · rename_i hi; rw [getD_eq, getD_eq, Array.getElem?_set_ne a ⟨i, hi⟩ x h]
  · rfl

/-! ### One step for all cases -/

/-- In the first `N` cases `T`, `A` has the values of the variables in `K`. -/
def Has (N : Nat) (K : Nat → Bool) (A : Array Nat) (T : Nat → Assign) : Prop :=
  ∀ v, K v = true → ∀ j, j < N → (A.getD v 0).testBit j = T j v

section
variable {N ones : Nat} {K : Nat → Bool} {A : Array Nat} {T : Nat → Assign}

theorem fold_bit (h : Has N K A T) {j : Nat} (hj : j < N) : ∀ {vs : List Nat} {x : Nat}, (∀ v ∈ vs, K v = true) →
    (vs.foldl (fun x v => x ^^^ A.getD v 0) x).testBit j = xor (parity (T j) vs) (x.testBit j)
  | [], x, _ => by simp [parity]
  | v :: vs, x, hv => by
    rw [List.foldl_cons, fold_bit h hj fun u m => hv u (List.mem_cons_of_mem _ m), Nat.testBit_xor,
      h v (hv v (List.mem_cons_self _ _)) j hj]
    show _ = xor (xor (T j v) (parity (T j) vs)) _
    cases T j v <;> cases parity (T j) vs <;> cases x.testBit j <;> rfl

variable (h1 : ∀ j, j < N → ones.testBit j = true)

theorem form_bit (h : Has N K A T) (h1 : ∀ j, j < N → ones.testBit j = true) {j : Nat} (hj : j < N) {f : Form}
    (hf : ∀ v ∈ f.vars, K v = true) : (form A ones f).testBit j = f.eval (T j) := by
  unfold form
  split
  · rename_i v
    rw [h v (hf v (List.mem_cons_self _ _)) j hj]
    show _ = xor (xor (T j v) false) false
    cases T j v <;> rfl
  · rename_i vs flip _
    rw [fold_bit h hj hf]
    show _ = xor (parity (T j) vs) flip
    cases flip
    · rw [if_neg Bool.false_ne_true, Nat.zero_testBit]
    · rw [if_pos rfl, h1 j hj]

theorem andOf_bit (h : Has N K A T) (h1 : ∀ j, j < N → ones.testBit j = true) {j : Nat} (hj : j < N) :
    ∀ {F : List Form}, (∀ f ∈ F, ∀ v ∈ f.vars, K v = true) → (andOf A ones F).testBit j = F.all (·.eval (T j))
  | [], _ => h1 j hj
  | [f], hf => by
    show (form A ones f).testBit j = (f.eval (T j) && true)
    rw [form_bit h h1 hj (hf f (List.mem_cons_self _ _)), Bool.and_true]
  | f :: g :: F, hf => by
    show (form A ones f &&& andOf A ones (g :: F)).testBit j = (f.eval (T j) && (g :: F).all (·.eval (T j)))
    rw [Nat.testBit_and, form_bit h h1 hj (hf f (List.mem_cons_self _ _)),
      andOf_bit h h1 hj fun e m => hf e (List.mem_cons_of_mem _ m)]

theorem anyOf_bit (h : Has N K A T) (h1 : ∀ j, j < N → ones.testBit j = true) {j : Nat} (hj : j < N) :
    ∀ {F : Con}, (∀ f ∈ F, ∀ v ∈ f.vars, K v = true) → (anyOf A ones F).testBit j = F.eval (T j)
  | [], _ => Nat.zero_testBit j
  | [f], hf => by
    show (form A ones f).testBit j = (f.eval (T j) || false)
    rw [form_bit h h1 hj (hf f (List.mem_cons_self _ _)), Bool.or_false]
  | f :: g :: F, hf => by
    show (form A ones f ||| anyOf A ones (g :: F)).testBit j = (f.eval (T j) || Con.eval (g :: F) (T j))
    rw [Nat.testBit_or, form_bit h h1 hj (hf f (List.mem_cons_self _ _)),
      anyOf_bit h h1 hj fun e m => hf e (List.mem_cons_of_mem _ m)]

theorem orOf_bit (h : Has N K A T) (h1 : ∀ j, j < N → ones.testBit j = true) {j : Nat} (hj : j < N) :
    ∀ {Ks : List (List Form)}, (∀ F ∈ Ks, ∀ f ∈ F, ∀ v ∈ f.vars, K v = true) →
      (orOf A ones Ks).testBit j = Ks.any fun F => F.all (·.eval (T j))
  | [], _ => Nat.zero_testBit j
  | [F], hf => by
    show (andOf A ones F).testBit j = (F.all (·.eval (T j)) || false)
    rw [andOf_bit h h1 hj (hf F (List.mem_cons_self _ _)), Bool.or_false]
  | F :: G :: Ks, hf => by
    show (andOf A ones F ||| orOf A ones (G :: Ks)).testBit j =
      (F.all (·.eval (T j)) || (G :: Ks).any fun F => F.all (·.eval (T j)))
    rw [Nat.testBit_or, andOf_bit h h1 hj (hf F (List.mem_cons_self _ _)),
      orOf_bit h h1 hj fun e m => hf e (List.mem_cons_of_mem _ m)]

theorem gate_bit (h : Has N K A T) (h1 : ∀ j, j < N → ones.testBit j = true) {j : Nat} (hj : j < N) {g : Gate}
    (hg : ∀ v ∈ Define.conVars g.cubes, K v = true) : (gate A ones g).testBit j = g.eval (T j) := by
  have e := orOf_bit h h1 hj (Ks := g.cubes) fun F hF f hf v hv => hg v (Define.mem_conVars.mpr ⟨F, hF, f, hf, hv⟩)
  unfold gate Gate.eval
  simp only
  split
  · rename_i hc; rw [Nat.testBit_xor, e, h1 j hj, hc]
  · rename_i hc; rw [e, Bool.not_eq_true _ |>.mp hc, Bool.xor_false]

theorem Has.set (h : Has N K A T) {x : Nat} (hx : x < A.size) {n : Nat} {b : Nat → Bool}
    (hn : ∀ j, j < N → n.testBit j = b j) :
    Has N (fun v => K v || [x].contains v) (put A x n) (fun j => upd (T j) x (b j)) := fun v hv j hj => by
  by_cases e : v = x
  · subst e; rw [put_same hx, hn j hj]; simp [upd]
  · rw [put_other _ (Ne.symm e)]
    have : K v = true := by simpa [e] using hv
    rw [h v this j hj]; simp [upd, e]
end

/-- What `ordered` checks. -/
def Ordered : List Op → (Nat → Bool) → Prop
  | [], _ => True
  | op :: ops, K => (∀ v ∈ op.reads, K v = true) ∧ (∀ v ∈ op.outs, K v = false) ∧
      Ordered ops fun v => K v || op.outs.contains v

theorem runOps_ok {w : Nat} : ∀ {ops : List Op} {K : Nat → Bool} {A : Array Nat} {T : Nat → Assign} {alive : Nat} {C : List Nat},
    Ordered ops K → (∀ op ∈ ops, ∀ v ∈ op.outs, v < A.size) → Has (2 ^ w) K A T →
    total w (runOps (2 ^ 2 ^ w - 1) ops A alive C).1 =
      total w C + sumTo (fun j => if alive.testBit j then spec ops (T j) else 0) (2 ^ w) ∧
    (runOps (2 ^ 2 ^ w - 1) ops A alive C).2.size = A.size ∧
    ∀ v, K v = true → (runOps (2 ^ 2 ^ w - 1) ops A alive C).2.getD v 0 = A.getD v 0
  | [], K, A, T, alive, C, _, _, _ => by
    refine ⟨?_, rfl, fun _ _ => rfl⟩
    show total w (tally C alive) = _
    rw [total_tally]
    congr 1
    exact sumTo_congr fun j _ => by cases alive.testBit j <;> rfl
  | .input x :: ops, K, A, T, alive, C, ho, hs, h => by
    have hx := hs _ (List.mem_cons_self _ _) x (List.mem_cons_self _ _)
    have kx := ho.2.1 x (List.mem_cons_self _ _)
    have hs' := fun op m => hs op (List.mem_cons_of_mem _ m)
    have h1 := h.set hx (n := 2 ^ 2 ^ w - 1) (b := fun _ => true) fun j hj => by
      rw [ones_bit]; exact decide_eq_true hj
    have r1 := runOps_ok (alive := alive) (C := C) ho.2.2 (by rw [put_size]; exact hs') h1
    unfold runOps
    simp only
    generalize e : runOps (2 ^ 2 ^ w - 1) ops (put A x (2 ^ 2 ^ w - 1)) alive C = r at r1 ⊢
    obtain ⟨C1, A1⟩ := r
    obtain ⟨t1, s1, k1⟩ := r1
    rw [put_size] at s1
    have keep : ∀ v, K v = true → A1.getD v 0 = A.getD v 0 := fun v hv => by
      rw [k1 v (by simp [hv]), put_other]
      intro e; rw [← e, kx] at hv; cases hv
    have h' : Has (2 ^ w) K A1 T := fun v hv j hj => by rw [keep v hv]; exact h v hv j hj
    have h0 := h'.set (s1 ▸ hx) (n := 0) (b := fun _ => false) fun j _ => Nat.zero_testBit j
    have ⟨t2, s2, k2⟩ := runOps_ok (alive := alive) (C := C1) ho.2.2 (by rw [put_size, s1]; exact hs') h0
    refine ⟨?_, by rw [s2, put_size, s1], fun v hv => ?_⟩
    · show total w (runOps _ ops (put A1 x 0) alive C1).1 = _
      rw [t2, t1, Nat.add_assoc, ← sumTo_add]
      congr 1
      exact sumTo_congr fun j _ => by cases alive.testBit j <;> rfl
    · show (runOps _ ops (put A1 x 0) alive C1).2.getD v 0 = _
      rw [k2 v (by simp [hv]), put_other, keep v hv]
      intro e; rw [← e, kx] at hv; cases hv
  | .gate g :: ops, K, A, T, alive, C, ho, hs, h => by
    have hx := hs _ (List.mem_cons_self _ _) g.out (List.mem_cons_self _ _)
    have kx := ho.2.1 g.out (List.mem_cons_self _ _)
    have h' := h.set hx fun j hj => gate_bit h
      (fun j hj => by rw [ones_bit]; exact decide_eq_true hj) hj ho.1
    have ⟨t, s, k⟩ := runOps_ok (alive := alive) (C := C) ho.2.2
      (by rw [put_size]; exact fun op m => hs op (List.mem_cons_of_mem _ m)) h'
    refine ⟨t, s.trans (put_size _ _ _), fun v hv => (k v (by simp [hv])).trans (put_other _ ?_ _ _)⟩
    intro e; rw [← e, kx] at hv; cases hv
  | .test c :: ops, K, A, T, alive, C, ho, hs, h => by
    have bit : ∀ j, j < 2 ^ w → (anyOf A (2 ^ 2 ^ w - 1) c).testBit j = c.eval (T j) := fun j hj =>
      anyOf_bit h (fun j hj => by rw [ones_bit]; exact decide_eq_true hj) hj
        fun f hf v hv => ho.1 v (Define.mem_conVars.mpr ⟨c, List.mem_cons_self _ _, f, hf, hv⟩)
    have e : sumTo (fun j => if alive.testBit j then spec (.test c :: ops) (T j) else 0) (2 ^ w) =
        sumTo (fun j => if (alive &&& anyOf A (2 ^ 2 ^ w - 1) c).testBit j then spec ops (T j) else 0) (2 ^ w) :=
      sumTo_congr fun j hj => by
        rw [Nat.testBit_and, bit j hj]
        show (if alive.testBit j = true then if c.eval (T j) = true then _ else 0 else 0) = _
        cases alive.testBit j <;> cases c.eval (T j) <;> rfl
    rw [e]
    unfold runOps
    simp only
    split
    · rename_i z
      refine ⟨?_, rfl, fun _ _ => rfl⟩
      rw [z, sumTo_congr (g := fun _ => 0) fun j _ => by rw [Nat.zero_testBit]; rfl, sumTo_zero]; rfl
    · have K' : (fun v => K v || (Op.test c).outs.contains v) = K := funext fun v => by simp [Op.outs]
      have ho2 := ho.2.2
      rw [K'] at ho2
      exact runOps_ok ho2 (fun op m => hs op (List.mem_cons_of_mem _ m)) h

/-! ### Solutions of the steps -/

theorem contains_iff {α} [BEq α] [LawfulBEq α] {l : List α} {a : α} : l.contains a = true ↔ a ∈ l := by simp

theorem count_pull {p f : Assign → Bool} : ∀ {D : List Nat}, (∀ τ, ∀ v ∈ D, ∀ b, p (upd τ v b) = p τ) → ∀ σ,
    count D (fun τ => p τ && f τ) σ = if p σ then count D f σ else 0
  | [], _, σ => by
    show (p σ && f σ).toNat = if p σ then (f σ).toNat else 0
    cases p σ <;> rfl
  | v :: D, h, σ => by
    have ih := count_pull (f := f) fun τ u m b => h τ u (List.mem_cons_of_mem _ m) b
    simp only [count, ih, h σ v (List.mem_cons_self _ _)]
    cases p σ <;> rfl

theorem Ordered.new : ∀ {ops : List Op} {K : Nat → Bool}, Ordered ops K → ∀ op ∈ ops, ∀ v ∈ op.outs, K v = false
  | op :: ops, K, h, o, ho, v, hv => by
    cases List.mem_cons.mp ho with
    | inl e => subst e; exact h.2.1 v hv
    | inr m =>
      have := h.2.2.new o m v hv
      exact ((Bool.or_eq_false_iff _ _).mp this).1

theorem Ordered.later {op : Op} {ops : List Op} {K : Nat → Bool} (h : Ordered (op :: ops) K) {v : Nat}
    (hv : v ∈ ops.bind Op.outs) : K v = false ∧ v ∉ op.outs := by
  obtain ⟨o, m, hv⟩ := List.mem_bind.mp hv
  have ⟨a, b⟩ := (Bool.or_eq_false_iff _ _).mp (h.2.2.new o m v hv)
  exact ⟨a, fun m => by rw [contains_iff.mpr m] at b; cases b⟩

theorem Ordered.fresh : ∀ {ops : List Op} {K : Nat → Bool}, Ordered ops K → Fresh (ops.bind Op.outs)
  | [], _, _ => trivial
  | .input x :: ops, K, h => ⟨fun m => (h.later m).2 (List.mem_cons_self _ _), h.2.2.fresh⟩
  | .gate g :: ops, K, h => ⟨fun m => (h.later m).2 (List.mem_cons_self _ _), h.2.2.fresh⟩
  | .test c :: ops, K, h => h.2.2.fresh

theorem Gate.eval_agree {g : Gate} {σ τ : Assign} (h : ∀ v ∈ Define.conVars g.cubes, σ v = τ v) :
    g.eval σ = g.eval τ := by
  have key : ∀ K : List Form, (∀ f ∈ K, ∀ v ∈ f.vars, σ v = τ v) → K.all (·.eval σ) = K.all (·.eval τ) := by
    intro K
    induction K with
    | nil => intro _; rfl
    | cons f K ih =>
      intro h
      simp only [List.all_cons]
      rw [ih fun e m => h e (List.mem_cons_of_mem _ m)]
      unfold Form.eval
      rw [parity_agree (h f (List.mem_cons_self _ _))]
  have all : ∀ Ks : List (List Form), (∀ F ∈ Ks, ∀ f ∈ F, ∀ v ∈ f.vars, σ v = τ v) →
      (Ks.any fun F => F.all (·.eval σ)) = Ks.any fun F => F.all (·.eval τ) := by
    intro Ks
    induction Ks with
    | nil => intro _; rfl
    | cons F Ks ih =>
      intro h
      simp only [List.any_cons]
      rw [ih fun e m => h e (List.mem_cons_of_mem _ m), key F (h F (List.mem_cons_self _ _))]
  unfold Gate.eval
  rw [all _ fun F hF f hf v hv => h v (Define.mem_conVars.mpr ⟨F, hF, f, hf, hv⟩)]

theorem spec_ok : ∀ {ops : List Op} {K : Nat → Bool}, Ordered ops K → ∀ σ,
    count (ops.bind Op.outs) (fun τ => ops.all (·.holds τ)) σ = spec ops σ
  | [], _, _, _ => rfl
  | .input x :: ops, K, h, σ => by
    show count (x :: ops.bind Op.outs) (fun τ => true && ops.all (·.holds τ)) σ = _
    simp only [Bool.true_and, count, spec_ok h.2.2]; rfl
  | .test c :: ops, K, h, σ => by
    show count (ops.bind Op.outs) (fun τ => c.eval τ && ops.all (·.holds τ)) σ = _
    rw [count_pull (fun τ v hv b => Con.eval_agree fun f hf u hu => ?_), spec_ok h.2.2]; rfl
    have := h.1 u (Define.mem_conVars.mpr ⟨c, List.mem_cons_self _ _, f, hf, hu⟩)
    have e : u ≠ v := fun e => by rw [e, (h.later hv).1] at this; cases this
    simp [upd, e]
  | .gate g :: ops, K, h, σ => by
    have agree : ∀ τ v b, K v = false → g.eval (upd τ v b) = g.eval τ := fun τ v b hv =>
      Gate.eval_agree fun u hu => by
        have : K u = true := h.1 u hu
        have e : u ≠ v := fun e => by rw [e, hv] at this; cases this
        simp [upd, e]
    show count (g.out :: ops.bind Op.outs) (fun τ => (τ g.out == g.eval τ) && ops.all (·.holds τ)) σ = _
    have pull := count_pull (p := fun τ => τ g.out == g.eval τ) (f := fun τ => ops.all (·.holds τ))
      (D := ops.bind Op.outs) fun τ v hv b => by
        have ⟨kv, nv⟩ := h.later hv
        have e : g.out ≠ v := fun e => nv (e ▸ List.mem_cons_self _ _)
        simp only [agree τ v b kv, upd, if_neg e]
    have ko := h.2.1 g.out (List.mem_cons_self _ _)
    simp only [count, pull, agree _ _ _ ko, spec_ok h.2.2]
    show _ = spec ops (upd σ g.out (g.eval σ))
    simp only [upd, if_pos]
    cases g.eval σ <;> simp

theorem mark_get {v : Nat} : ∀ {is : List Nat} {a : Array Bool}, (∀ i ∈ is, i < a.size) →
    (mark is a).getD v false = (a.getD v false || is.contains v)
  | [], a, _ => (Bool.or_false _).symm
  | i :: is, a, h => by
    show (mark is (put a i true)).getD v false = _
    rw [mark_get fun j m => by rw [put_size]; exact h j (List.mem_cons_of_mem _ m)]
    by_cases e : i = v
    · subst e; rw [put_same (h i (List.mem_cons_self _ _))]; simp
    · rw [put_other _ e]; simp [Ne.symm e]

theorem mark_mem {v : Nat} : ∀ {is : List Nat} {a : Array Bool}, (mark is a).getD v false = true →
    a.getD v false = true ∨ v ∈ is
  | [], _, h => .inl h
  | i :: is, a, h => by
    cases mark_mem (is := is) h with
    | inr h => exact .inr (List.mem_cons_of_mem _ h)
    | inl h =>
      by_cases e : i = v
      · exact .inr (e ▸ List.mem_cons_self _ _)
      · rw [put_other _ e] at h; exact .inl h

theorem mark_size : ∀ (is : List Nat) (a : Array Bool), (mark is a).size = a.size
  | [], _ => rfl
  | i :: is, a => (mark_size is _).trans (put_size _ _ _)

theorem ordered_ok : ∀ {ops : List Op} {a : Array Bool}, ordered ops a = true →
    Ordered ops (a.getD · false) ∧ ∀ op ∈ ops, ∀ v ∈ op.outs, v < a.size
  | [], _, _ => ⟨trivial, fun _ m => absurd m (List.not_mem_nil _)⟩
  | op :: ops, a, h => by
    unfold ordered at h
    simp only [Bool.and_eq_true, List.all_eq_true, decide_eq_true_eq, Bool.not_eq_true'] at h
    obtain ⟨⟨hr, ho⟩, h⟩ := h
    have ⟨o, s⟩ := ordered_ok h
    have e : (fun v => (mark op.outs a).getD v false) = fun v => a.getD v false || op.outs.contains v :=
      funext fun v => mark_get fun i m => (ho i m).1
    rw [e] at o
    refine ⟨⟨hr, fun v m => (ho v m).2, o⟩, fun q m v hv => ?_⟩
    cases List.mem_cons.mp m with
    | inl e => subst e; exact (ho v hv).1
    | inr m => have := s q m v hv; rwa [mark_size] at this

/-! ### The first cases -/

def caseOf : List Nat → Nat → Assign → Assign
  | [], _, σ => σ
  | v :: vs, j, σ =>
    if j < 2 ^ vs.length then caseOf vs j (upd σ v false) else caseOf vs (j - 2 ^ vs.length) (upd σ v true)

theorem sum_cases (ops : List Op) : ∀ (vs : List Nat) (σ : Assign),
    sumTo (fun j => spec ops (caseOf vs j σ)) (2 ^ vs.length) = spec (vs.map Op.input ++ ops) σ
  | [], σ => Nat.zero_add _
  | v :: vs, σ => by
    show _ = spec (vs.map .input ++ ops) (upd σ v true) + spec (vs.map .input ++ ops) (upd σ v false)
    rw [← sum_cases ops vs, ← sum_cases ops vs, List.length_cons, two_pow_succ, sumTo_split, Nat.add_comm]
    congr 1
    · exact sumTo_congr fun j _ => by
        rw [caseOf, if_neg (by omega), Nat.add_sub_cancel_left]
    · exact sumTo_congr fun j hj => by
        show spec ops (caseOf (v :: vs) j σ) = _
        rw [caseOf, if_pos hj]

theorem caseOf_other {v : Nat} : ∀ {vs : List Nat} {j : Nat} {σ : Assign}, v ∉ vs → caseOf vs j σ v = σ v
  | [], _, _, _ => rfl
  | w :: vs, j, σ, h => by
    have hw : v ≠ w := fun e => h (e ▸ List.mem_cons_self _ _)
    have hv := fun m => h (List.mem_cons_of_mem _ m)
    unfold caseOf
    split <;> rw [caseOf_other hv] <;> simp [upd, hw]

theorem cases_fst : ∀ vs : List Nat, (cases vs).map (·.1) = vs
  | [] => rfl
  | v :: vs => by
    unfold cases
    simp only [List.map_cons, List.map_map]
    exact congrArg _ (cases_fst vs)

theorem lt_double {x N : Nat} (h : x < 2 ^ N) : x <<< N < 2 ^ (N + N) := by
  rw [Nat.shiftLeft_eq, Nat.pow_add]
  exact Nat.mul_lt_mul_of_pos_right h (Nat.pos_pow_of_pos _ (by decide))

theorem cases_ok : ∀ {vs : List Nat}, Fresh vs → ∀ q ∈ cases vs, q.2 < 2 ^ 2 ^ vs.length ∧
    ∀ σ j, j < 2 ^ vs.length → q.2.testBit j = caseOf vs j σ q.1
  | v :: vs, hf, q, hq => by
    have le : 2 ^ 2 ^ vs.length - 1 < 2 ^ 2 ^ vs.length := Nat.sub_lt (Nat.pos_pow_of_pos _ (by decide)) (by decide)
    unfold cases at hq
    simp only [List.length_cons, two_pow_succ]
    cases List.mem_cons.mp hq with
    | inl e =>
      subst e
      refine ⟨lt_double le, fun σ j hj => ?_⟩
      show Nat.testBit _ j = _
      rw [Nat.testBit_shiftLeft, ones_bit]
      unfold caseOf
      split
      · rename_i h
        rw [caseOf_other hf.1, decide_eq_false (by omega)]; simp [upd]
      · rename_i h
        rw [caseOf_other hf.1, decide_eq_true (by omega), decide_eq_true (by omega)]; simp [upd]
    | inr m =>
      obtain ⟨r, hr, rfl⟩ := List.mem_map.mp m
      have ⟨lt, bits⟩ := cases_ok hf.2 r hr
      refine ⟨Nat.or_lt_two_pow (Nat.lt_of_lt_of_le lt (Nat.pow_le_pow_right (by decide) (Nat.le_add_right _ _)))
        (lt_double lt), fun σ j hj => ?_⟩
      show Nat.testBit _ j = _
      rw [Nat.testBit_or, Nat.testBit_shiftLeft]
      unfold caseOf
      split
      · rename_i h
        rw [decide_eq_false (by omega), Bool.false_and, Bool.or_false]; exact bits _ j h
      · rename_i h
        rw [decide_eq_true (by omega), Bool.true_and, Nat.testBit_lt_two_pow (Nat.lt_of_lt_of_le lt
          (Nat.pow_le_pow_right (by decide) (Nat.le_of_not_lt h))), Bool.false_or]
        exact bits _ _ (by omega)

theorem putAll_size : ∀ (L : List (Nat × Nat)) (A : Array Nat), (L.foldl (fun A p => put A p.1 p.2) A).size = A.size
  | [], _ => rfl
  | p :: L, A => (putAll_size L _).trans (put_size _ _ _)

theorem putAll_other {v : Nat} : ∀ {L : List (Nat × Nat)} {A : Array Nat}, v ∉ L.map (·.1) →
    (L.foldl (fun A p => put A p.1 p.2) A).getD v 0 = A.getD v 0
  | [], _, _ => rfl
  | p :: L, A, h => by
    rw [List.foldl_cons, putAll_other fun m => h (List.mem_cons_of_mem _ m), put_other]
    intro e; exact h (e ▸ List.mem_cons_self _ _)

theorem putAll_get : ∀ {L : List (Nat × Nat)} {A : Array Nat}, Fresh (L.map (·.1)) → (∀ p ∈ L, p.1 < A.size) →
    ∀ p ∈ L, (L.foldl (fun A p => put A p.1 p.2) A).getD p.1 0 = p.2
  | q :: L, A, hf, hs, p, hp => by
    rw [List.foldl_cons]
    cases List.mem_cons.mp hp with
    | inl e => subst e; rw [putAll_other hf.1, put_same (hs p (List.mem_cons_self _ _))]
    | inr m => exact putAll_get hf.2 (fun r hr => by rw [put_size]; exact hs r (List.mem_cons_of_mem _ hr)) p m

theorem Ordered.inputs {ops : List Op} : ∀ {vs : List Nat} {K : Nat → Bool}, Ordered (vs.map .input ++ ops) K →
    Fresh vs ∧ Ordered ops fun v => K v || vs.contains v
  | [], K, h => ⟨trivial, by simpa using h⟩
  | v :: vs, K, h => by
    have ⟨f, o⟩ := Ordered.inputs (vs := vs) h.2.2
    refine ⟨⟨fun m => ?_, f⟩, ?_⟩
    · exact (h.later (List.mem_bind.mpr ⟨.input v, List.mem_append_left _ (List.mem_map_of_mem _ m),
        List.mem_cons_self _ _⟩)).2 (List.mem_cons_self _ _)
    · have e : (fun u => K u || (v :: vs).contains u) = fun u => (K u || (Op.input v).outs.contains u) || vs.contains u :=
        funext fun u => by simp [Op.outs, List.contains_cons, Bool.or_assoc]
      rw [e]; exact o

theorem countAll_ok {size : Nat} {inner : List Nat} {ops : List Op}
    (h : ordered (inner.map .input ++ ops) (mkArray size false) = true) (σ : Assign) :
    countAll size inner ops =
      count ((inner.map Op.input ++ ops).bind Op.outs) (fun τ => (inner.map Op.input ++ ops).all (·.holds τ)) σ := by
  have ⟨ho, hs⟩ := ordered_ok h
  rw [Array.size_mkArray] at hs
  rw [spec_ok ho, ← sum_cases]
  have ⟨hf, ho⟩ := ho.inputs
  have none : ∀ v, (mkArray size false).getD v false = false := fun v => by
    unfold Array.getD
    split
    · exact Array.getElem_mkArray _ _ _
    · rfl
  simp only [none, Bool.false_or] at ho
  have small : ∀ v ∈ inner, v < size := fun v m =>
    hs (.input v) (List.mem_append_left _ (List.mem_map_of_mem _ m)) v (List.mem_cons_self _ _)
  have has : Has (2 ^ inner.length) (inner.contains ·) ((cases inner).foldl (fun A p => put A p.1 p.2) (mkArray size 0))
      (fun j => caseOf inner j σ) := fun v hv j hj => by
    have hv : v ∈ (cases inner).map (·.1) := by rw [cases_fst]; exact contains_iff.mp hv
    obtain ⟨p, hp, rfl⟩ := List.mem_map.mp hv
    rw [putAll_get (by rw [cases_fst]; exact hf) (fun q hq => by
      rw [Array.size_mkArray]
      exact small _ (cases_fst inner ▸ List.mem_map_of_mem _ hq)) p hp]
    exact (cases_ok hf p hp).2 σ j hj
  have r := (runOps_ok (alive := 2 ^ 2 ^ inner.length - 1) (C := []) ho (fun op m v hv => by
    rw [putAll_size, Array.size_mkArray]; exact hs op (List.mem_append_right _ m) v hv) has).1
  unfold countAll
  simp only
  rw [r]
  show 0 + _ = _
  rw [Nat.zero_add]
  exact sumTo_congr fun j hj => by rw [ones_bit, if_pos (decide_eq_true hj)]

/-! ### The steps are equivalent to the constraints -/

theorem sameSet_ok {c d : Con} (h : sameSet c d = true) (σ : Assign) : c.eval σ = d.eval σ := by
  unfold sameSet at h
  simp only [Bool.and_eq_true, List.all_eq_true, contains_iff] at h
  apply Bool.eq_iff_iff.mpr
  simp only [Con.eval, List.any_eq_true]
  exact ⟨fun ⟨f, m, e⟩ => ⟨f, h.1 f m, e⟩, fun ⟨f, m, e⟩ => ⟨f, h.2 f m, e⟩⟩

theorem pairs_ok {p : Form} (σ : Assign) : ∀ {H : List Con} {c : Con}, pairs p H c = true →
    evalAll H σ = c.all fun f => p.eval σ || !f.eval σ
  | [], [], _ => rfl
  | [], _ :: _, h => by cases h
  | _ :: _, [], h => by cases h
  | h :: H, f :: c, e => by
    unfold pairs at e
    simp only [Bool.and_eq_true, Bool.or_eq_true, beq_iff_eq] at e
    show (h.eval σ && evalAll H σ) = _
    rw [pairs_ok σ e.2, List.all_cons]
    congr 1
    cases e.1 with
    | inl e => subst e; simp [Con.eval, Form.eval_not]
    | inr e => subst e; simp [Con.eval, Form.eval_not, Bool.or_comm]

theorem wide_ok {g : Gate} {H : List Con} (h : wide g H = true) (σ : Assign) :
    evalAll H σ = (σ g.out == g.eval σ) := by
  cases H with
  | nil => cases h
  | cons d H =>
    unfold wide at h
    simp only [Bool.and_eq_true, beq_iff_eq] at h
    obtain ⟨⟨hc, hd⟩, hp⟩ := h
    generalize g.cubes.join = c at hc hd hp
    have eg : g.eval σ = xor (c.any (·.eval σ)) g.flip := by
      unfold Gate.eval; rw [hc]
      congr 1
      clear hc hd hp
      induction c with
      | nil => rfl
      | cons f c ih => simp only [List.map_cons, List.any_cons, ih, List.all_cons, List.all_nil, Bool.and_true]
    have ep : (Form.mk [g.out] g.flip).eval σ = xor (σ g.out) g.flip := by simp [Form.eval, parity]
    show (d.eval σ && evalAll H σ) = _
    rw [sameSet_ok hd, pairs_ok σ hp, eg]
    show (((Form.not _).eval σ || c.any (·.eval σ)) && _) = _
    rw [Form.eval_not, ep]
    have : ∀ b : Bool, (c.all fun f => b || !f.eval σ) = (b || !c.any (·.eval σ)) := by
      intro b
      clear hc hd hp eg
      induction c with
      | nil => cases b <;> rfl
      | cons f c ih => simp only [List.all_cons, List.any_cons, ih]; cases b <;> cases f.eval σ <;> simp
    rw [this]
    cases σ g.out <;> cases g.flip <;> cases c.any (·.eval σ) <;> rfl

theorem Gate.dual_ok (g : Gate) (σ : Assign) : (σ g.dual.out == g.dual.eval σ) = (σ g.out == g.eval σ) := by
  unfold Gate.dual
  split
  · rename_i K e
    have : ((K.map fun f => [f.not]).any fun F => F.all (·.eval σ)) = !K.all (·.eval σ) := by
      clear e
      induction K with
      | nil => rfl
      | cons f K ih =>
        simp only [List.map_cons, List.any_cons, ih, List.all_cons, List.all_nil, Bool.and_true, Form.eval_not]
        cases f.eval σ <;> simp
    unfold Gate.eval
    simp only [e, this, List.any_cons, List.any_nil, Bool.or_false]
    cases σ g.out <;> cases K.all (·.eval σ) <;> cases g.flip <;> rfl
  · rfl

theorem equivalent_ok {g : Gate} {H : List Con} (h : equivalent g H = true) (σ : Assign) :
    evalAll H σ = (σ g.out == g.eval σ) := by
  unfold equivalent at h
  cases (Bool.or_eq_true _ _).mp h with
  | inl h =>
    cases (Bool.or_eq_true _ _).mp h with
    | inl h => exact wide_ok h σ
    | inr h => exact (wide_ok h σ).trans (g.dual_ok σ)
  | inr h =>
    simp only [Bool.and_eq_true] at h
    obtain ⟨h0, h⟩ := h
    split at h
    · rename_i s hs
      have t := Define.allOver_ok σ s _ h
      have same : ∀ v ∈ g.out :: Define.conVars H ++ Define.conVars g.cubes,
          Define.restrict s σ (fun _ => false) v = σ v := fun v m =>
        if_pos ((Define.scopeOf_nil hs v).mpr ⟨m, by simpa using List.all_eq_true.mp h0 v m⟩)
      rw [evalAll_agree (τ := σ) fun c hc f hf v hv => same v (List.mem_append_left _ (List.mem_cons_of_mem _
          (Define.mem_conVars.mpr ⟨c, hc, f, hf, hv⟩))),
        Gate.eval_agree (τ := σ) fun v hv => same v (List.mem_append_right _ hv),
        same _ (List.mem_append_left _ (List.mem_cons_self _ _))] at t
      exact eq_of_beq t
    · cases h

theorem fetch_ok {R : Array Con} : ∀ {is : List Nat} {H : List Con}, fetch R is = some H →
    (∀ c ∈ H, c ∈ R.data) ∧ ∀ i ∈ is, ∀ c, R[i]? = some c → c ∈ H
  | [], H, h => by cases h; exact ⟨fun _ m => absurd m (List.not_mem_nil _), fun _ m => absurd m (List.not_mem_nil _)⟩
  | i :: is, H, h => by
    unfold fetch at h
    split at h
    · rename_i d D hd hD
      cases h
      have ⟨a, b⟩ := fetch_ok hD
      constructor
      · intro c m
        cases List.mem_cons.mp m with
        | inl e => subst e; exact Define.array_mem hd
        | inr m => exact a c m
      · intro j m c hc
        cases List.mem_cons.mp m with
        | inl e => subst e; rw [hd] at hc; cases hc; exact List.mem_cons_self _ _
        | inr m => exact List.mem_cons_of_mem _ (b j m c hc)
    · cases h

theorem compile_ok {R : Array Con} (σ : Assign) : ∀ {ss : List Step} {ops : List Op}, compile R ss = some ops →
    (evalAll R.data σ = true → ∀ op ∈ ops, op.holds σ = true) ∧
    ((∀ op ∈ ops, op.holds σ = true) → ∀ s ∈ ss, ∀ i ∈ s.used, ∀ c, R[i]? = some c → c.eval σ = true)
  | [], ops, h => by
    cases h; exact ⟨fun _ _ m => absurd m (List.not_mem_nil _), fun _ _ m => absurd m (List.not_mem_nil _)⟩
  | s :: ss, ops, h => by
    unfold compile at h
    split at h
    · cases h
    · rename_i ops' h'
      have ⟨a, b⟩ := compile_ok σ h'
      have glue : ∀ op : Op, (evalAll R.data σ = true → op.holds σ = true) →
          (op.holds σ = true → ∀ i ∈ s.used, ∀ c, R[i]? = some c → c.eval σ = true) →
          (evalAll R.data σ = true → ∀ q ∈ op :: ops', q.holds σ = true) ∧
          ((∀ q ∈ op :: ops', q.holds σ = true) → ∀ t ∈ s :: ss, ∀ i ∈ t.used, ∀ c, R[i]? = some c → c.eval σ = true) :=
        fun op x y => ⟨fun e q m => (List.mem_cons.mp m).elim (fun e' => e' ▸ x e) (a e q),
          fun e t m => (List.mem_cons.mp m).elim (fun e' => e' ▸ y (e op (List.mem_cons_self _ _)))
            (b (fun q m => e q (List.mem_cons_of_mem _ m)) t)⟩
      split at h
      · cases h; exact glue _ (fun _ => rfl) fun _ i m => absurd m (List.not_mem_nil _)
      · rename_i g help
        split at h
        · rename_i H hH
          split at h
          · rename_i he
            cases h
            have ⟨sub, all⟩ := fetch_ok hH
            refine glue _ (fun e => ?_) fun e i m c hc => ?_
            · show (σ g.out == g.eval σ) = true
              rw [← equivalent_ok he]; exact Define.evalAll_sub sub e
            · have e : (σ g.out == g.eval σ) = true := e
              rw [← equivalent_ok he] at e
              exact evalAll_iff.mp e c (all i m c hc)
          · cases h
        · cases h
      · rename_i i
        split at h
        · rename_i c hc
          cases h
          refine glue _ (fun e => evalAll_iff.mp e c (Define.array_mem hc)) fun e j m d hd => ?_
          cases List.mem_singleton.mp m
          rw [hc] at hd; cases hd; exact e
        · cases h

theorem markAll_mem {i : Nat} : ∀ {ss : List Step} {a : Array Bool}, (markAll ss a).getD i false = true →
    a.getD i false = true ∨ ∃ s ∈ ss, i ∈ s.used
  | [], _, h => .inl h
  | s :: ss, a, h => by
    cases markAll_mem (ss := ss) h with
    | inr h => obtain ⟨t, m, h⟩ := h; exact .inr ⟨t, List.mem_cons_of_mem _ m, h⟩
    | inl h => exact (mark_mem h).imp_right fun m => ⟨s, List.mem_cons_self _ _, m⟩

theorem rest_ok {a : Array Bool} : ∀ {R : List Con} {i : Nat} {acc : List Op},
    (∀ op ∈ rest a R i acc, op ∈ acc ∨ ∃ c ∈ R, op = .test c) ∧
    (∀ op ∈ acc, op ∈ rest a R i acc) ∧
    ∀ j c, R[j]? = some c → a.getD (i + j) false = true ∨ .test c ∈ rest a R i acc
  | [], i, acc => ⟨fun _ m => .inl m, fun _ m => m, fun j c h => by simp at h⟩
  | d :: R, i, acc => by
    have ⟨x, y, z⟩ := rest_ok (a := a) (R := R) (i := i + 1) (acc := if a.getD i false then acc else .test d :: acc)
    refine ⟨fun op m => ?_, fun op m => y op ?_, fun j c h => ?_⟩
    · cases x op m with
      | inr h => obtain ⟨c, m, e⟩ := h; exact .inr ⟨c, List.mem_cons_of_mem _ m, e⟩
      | inl h =>
        split at h
        · exact .inl h
        · cases List.mem_cons.mp h with
          | inl e => exact .inr ⟨d, List.mem_cons_self _ _, e⟩
          | inr h => exact .inl h
    · split
      · exact m
      · exact List.mem_cons_of_mem _ m
    · cases j with
      | zero =>
        have e : d = c := by simpa using h
        subst e
        by_cases ha : a.getD i false = true
        · exact .inl ha
        · exact .inr (y _ (by rw [if_neg ha]; exact List.mem_cons_self _ _))
      | succ j =>
        have := z j c (by simpa using h)
        rwa [Nat.add_right_comm, Nat.add_assoc] at this

theorem ofList_get (R : List Con) (i : Nat) : (ofList R)[i]? = R[i]? := by
  rw [ofList_eq, Array.getElem?_eq_data_get?, List.get?_eq_getElem?]

theorem mem_index {c : Con} : ∀ {R : List Con}, c ∈ R → ∃ i : Nat, R[i]? = some c
  | d :: R, h => by
    cases List.mem_cons.mp h with
    | inl e => subst e; exact ⟨0, by simp⟩
    | inr h => obtain ⟨i, h⟩ := mem_index h; exact ⟨i + 1, by simpa using h⟩

theorem none_marked (n v : Nat) : (mkArray n false).getD v false = false := by
  unfold Array.getD
  split
  · exact Array.getElem_mkArray _ _ _
  · rfl

theorem steps_ok {R : List Con} {inner : List Nat} {ss : List Step} {ops : List Op} (h : compile (ofList R) ss = some ops)
    (σ : Assign) : evalAll R σ = (inner.map Op.input ++
      (ops ++ rest (markAll ss (mkArray R.length false)) R 0 [])).all (·.holds σ) := by
  have ⟨a, b⟩ := compile_ok σ h
  have ⟨x, _, z⟩ := rest_ok (a := markAll ss (mkArray R.length false)) (R := R) (i := 0) (acc := [])
  rw [ofList_eq] at a
  apply Bool.eq_iff_iff.mpr
  rw [List.all_eq_true]
  constructor
  · intro e op m
    cases List.mem_append.mp m with
    | inl m => obtain ⟨_, _, rfl⟩ := List.mem_map.mp m; rfl
    | inr m =>
      cases List.mem_append.mp m with
      | inl m => exact a e op m
      | inr m =>
        cases x op m with
        | inl m => cases m
        | inr h => obtain ⟨c, m', rfl⟩ := h; exact evalAll_iff.mp e c m'
  · intro e
    refine evalAll_iff.mpr fun c m => ?_
    obtain ⟨i, hi⟩ := mem_index m
    cases z i c hi with
    | inr m => exact e _ (List.mem_append_right _ (List.mem_append_right _ m))
    | inl m =>
      rw [Nat.zero_add] at m
      cases markAll_mem m with
      | inl m => rw [none_marked] at m; cases m
      | inr h =>
        obtain ⟨s, hs, hu⟩ := h
        exact b (fun op m => e op (List.mem_append_right _ (List.mem_append_left _ m))) s hs i hu c
          (by rw [ofList_get]; exact hi)

theorem runWith_ok {counter : Nat → List Nat → List Op → Option Nat} (hc : ∀ {size inner ops c},
    ordered (inner.map .input ++ ops) (mkArray size false) = true → counter size inner ops = some c → ∀ σ,
      c = count ((inner.map Op.input ++ ops).bind Op.outs) (fun τ => (inner.map Op.input ++ ops).all (·.holds τ)) σ)
    (b : Bulk) : Sound (b.runWith counter) := by
  intro V R k h hf _ σ
  unfold runWith at h
  simp only at h
  split at h
  · cases h
  · rename_i ops hops
    split at h
    · rename_i ha
      obtain ⟨ho, hl, hv⟩ := ha
      rw [hc ho h σ]
      have p := perm_of_subset (ordered_ok ho).1.fresh hf (fun v m => by
        cases mark_mem (List.all_eq_true.mp hv v m) with
        | inl h => rw [none_marked] at h; cases h
        | inr h => exact h) hl
      rw [count_perm p]
      exact congrArg (fun f => count V f σ) (funext fun τ => steps_ok hops τ)
    · cases h

theorem sound (b : Bulk) : Sound b.run := runWith_ok (fun ho h σ => by
  split at h
  · cases h; exact countAll_ok ho σ
  · cases h) b

private def L (v : Nat) : Form := ⟨[v], false⟩
private def N (v : Nat) : Form := ⟨[v], true⟩
private def xorOf (a b c : Nat) : List Con := [[N a, N b, N c], [N a, L b, L c], [L a, N b, L c], [L a, L b, N c]]
private def andGate (o a b : Nat) : List Con := [[L o, N a, N b], [N o, L a], [N o, L b]]
private def major (o a b c : Nat) : List Con :=
  [(a, b), (a, c), (b, c)].bind fun p => [[N p.1, N p.2, L o], [L p.1, L p.2, N o]]
private def both (o a b : Nat) : Gate := ⟨o, true, [[N a], [N b]]⟩

-- 3 = 1 xor 2, 4 = 1 and 2, 3 or 4
private def half : List Con := xorOf 3 1 2 ++ andGate 4 1 2 ++ [[L 3, L 4]]
private def halfSteps : List Step := [.gate ⟨3, false, [[⟨[1, 2], false⟩]]⟩ [0, 1, 2, 3], .gate (both 4 1 2) [4, 5, 6]]
#guard (Bulk.mk [1, 2] halfSteps).run [1, 2, 3, 4] half = some 3
#guard (Bulk.mk [2] (.input 1 :: halfSteps)).run [4, 1, 2, 3] half = some 3
#guard (Bulk.mk [] ([.input 2, .input 1] ++ halfSteps ++ [.test 7])).run [1, 2, 3, 4] half = some 3
#guard (Bulk.mk [1, 2, 3, 4] []).run [1, 2, 3, 4] half = some 3
#guard (Bulk.mk [] ([1, 2, 3, 4].map .input)).run [1, 2, 3, 4] half = some 3
#guard (Bulk.mk [1, 2, 5] halfSteps).run [1, 2, 3, 4, 5] half = some 6
-- a variable is missing, is there twice, is unknown, is read before it is set
#guard (Bulk.mk [1, 2] halfSteps).run [1, 2, 3, 4, 5] half = none
#guard (Bulk.mk [1, 2, 3] halfSteps).run [1, 2, 3, 4] half = none
#guard (Bulk.mk [1, 2, 6] halfSteps).run [1, 2, 3, 4, 5] half = none
#guard (Bulk.mk [1, 2, 9] halfSteps).run [1, 2, 3, 4, 5] half = none
#guard (Bulk.mk [2] (halfSteps ++ [.input 1])).run [1, 2, 3, 4] half = none
#guard (Bulk.mk [2] (halfSteps.take 1 ++ [.input 1] ++ halfSteps.drop 1)).run [1, 2, 3, 4] half = none
-- a gate that defines itself
#guard (Bulk.mk [1, 2] [.gate ⟨3, false, [[L 3]]⟩ []]).run [1, 2, 3] [] = none
-- the wrong gate, not enough constraints, a number that is not there
#guard (Bulk.mk [1, 2] [.gate ⟨3, true, [[⟨[1, 2], false⟩]]⟩ [0, 1, 2, 3], .gate (both 4 1 2) [4, 5, 6]]).run [1, 2, 3, 4] half = none
#guard (Bulk.mk [1, 2] [.gate ⟨3, false, [[⟨[1, 2], false⟩]]⟩ [0, 1, 2], .gate (both 4 1 2) [4, 5, 6]]).run [1, 2, 3, 4] half = none
#guard (Bulk.mk [1, 2] [.gate ⟨3, false, [[⟨[1, 2], false⟩]]⟩ [0, 1, 2, 3], .gate (both 4 1 2) [4, 5]]).run [1, 2, 3, 4] half = none
#guard (Bulk.mk [1, 2] [.gate ⟨3, false, [[⟨[1, 2], false⟩]]⟩ [0, 1, 2, 3, 9], .gate (both 4 1 2) [4, 5, 6]]).run [1, 2, 3, 4] half = none
-- a parity equation, the majority of three
#guard (Bulk.mk [1, 2, 3] [.gate ⟨4, true, [[⟨[1, 2, 3], false⟩]]⟩ [0]]).run [1, 2, 3, 4] [[⟨[1, 2, 3, 4], false⟩]] = some 8
#guard (Bulk.mk [1, 2, 3] [.gate ⟨4, false, [[L 1, L 2], [L 1, L 3], [L 2, L 3]]⟩ [0, 1, 2, 3, 4, 5]]).run
  [1, 2, 3, 4] (major 4 1 2 3 ++ [[L 4]]) = some 4
#guard (Bulk.mk [1, 2, 3] [.gate ⟨4, false, [[L 1, L 2], [L 1, L 3]]⟩ [0, 1, 2, 3, 4, 5]]).run
  [1, 2, 3, 4] (major 4 1 2 3 ++ [[L 4]]) = none
-- too wide for a truth table
private def few : List Nat := [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18]
private def big : List Con := (N 20 :: few.map L) :: few.map fun v => [N v, L 20]
private def bigGate (flip : Bool) : Gate := ⟨20, flip, few.map fun v => [L v]⟩
private def bigHelp : List Nat := 0 :: few
#guard (Bulk.mk (few.take 8) ((few.drop 8).map .input ++ [.gate (bigGate false) bigHelp])).run (20 :: few) (big ++ [[N 20]]) = some 1
#guard (Bulk.mk (few.take 8) ((few.drop 8).map .input ++ [.gate (bigGate true) bigHelp])).run (20 :: few) big = none
#guard (Bulk.mk (few.take 8) ((few.drop 8).map .input ++ [.gate (bigGate false) few])).run (20 :: few) big = none

private def allOf (flip : Bool) : Gate := ⟨20, flip, [few.map N]⟩
#guard (Bulk.mk (few.take 8) ((few.drop 8).map .input ++ [.gate (allOf true) bigHelp])).run (20 :: few) (big ++ [[N 20]]) = some 1
#guard (Bulk.mk (few.take 8) ((few.drop 8).map .input ++ [.gate (allOf false) bigHelp])).run (20 :: few) big = none

end Bulk
end Certify
