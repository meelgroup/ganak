-- SPDX-License-Identifier: MIT

/-
Rule `D` of count proofs: a search over domains, groups of variables of which exactly one is true, with pairs of
variables that exclude each other. The checker does the search itself, on bit masks.
-/
import Certify.Bulk
import Certify.Blocks

namespace Certify

/-- The numbers of the constraints that are the domains; together they have all variables. -/
structure Domains where
  doms : List Nat
deriving DecidableEq, Repr

namespace Domains

/-! ### Exactly one of a group is true -/

/-- `τ` differs from `σ` only in `U`. -/
def Agree (σ τ : Assign) (U : List Nat) : Prop := ∀ v, v ∉ U → τ v = σ v

def clear (σ : Assign) (d : List Nat) : Assign := fun v => if v ∈ d then false else σ v
def only (σ : Assign) (d : List Nat) (x : Nat) : Assign := fun v => if v ∈ d then decide (v = x) else σ v

def sumOver (g : Nat → Nat) : List Nat → Nat
  | [] => 0
  | x :: l => g x + sumOver g l

theorem sumOver_congr {g h : Nat → Nat} : ∀ {l : List Nat}, (∀ x ∈ l, g x = h x) → sumOver g l = sumOver h l
  | [], _ => rfl
  | x :: l, e => by
    simp only [sumOver, e x (List.mem_cons_self _ _), sumOver_congr fun y m => e y (List.mem_cons_of_mem _ m)]

theorem count_zero {f : Assign → Bool} : ∀ {W : List Nat} {σ : Assign},
    (∀ τ, Agree σ τ W → f τ = false) → count W f σ = 0
  | [], σ, h => by
    show (f σ).toNat = 0
    rw [h σ fun _ _ => rfl]; rfl
  | w :: W, σ, h => by
    have step : ∀ b, count W f (upd σ w b) = 0 := fun b => count_zero fun τ a => h τ fun v hv => by
      have hv := not_or.mp (fun m => hv (List.mem_cons.mpr m))
      rw [a v hv.2]; exact if_neg hv.1
    show count W f (upd σ w true) + count W f (upd σ w false) = 0
    rw [step, step]

theorem agree_upd {σ τ : Assign} {y : Nat} {b : Bool} {U : List Nat} (a : Agree (upd σ y b) τ U) :
    Agree σ τ (y :: U) := fun v hv => by
  have hv := not_or.mp (fun m => hv (List.mem_cons.mpr m))
  rw [a v hv.2]; exact if_neg hv.1

theorem count_none {f : Assign → Bool} {W : List Nat} : ∀ {d : List Nat} {σ : Assign}, (∀ v ∈ d, v ∉ W) → Fresh d →
    (∀ τ, Agree σ τ (d ++ W) → f τ = true → ∀ v ∈ d, τ v = false) → count (d ++ W) f σ = count W f (clear σ d)
  | [], σ, _, _, _ => by
    show count W f σ = _
    exact congrArg _ (funext fun v => (if_neg (List.not_mem_nil v)).symm)
  | y :: d, σ, hd, hf, h => by
    have hy : y ∉ d ++ W := fun m => (List.mem_append.mp m).elim hf.1 (hd y (List.mem_cons_self _ _))
    show count (d ++ W) f (upd σ y true) + count (d ++ W) f (upd σ y false) = _
    have t : count (d ++ W) f (upd σ y true) = 0 := count_zero fun τ a => by
      cases e : f τ with
      | false => rfl
      | true =>
        have := h τ (agree_upd a) e y (List.mem_cons_self _ _)
        rw [a y hy] at this; simp [upd] at this
    rw [t, Nat.zero_add, count_none (fun v m => hd v (List.mem_cons_of_mem _ m)) hf.2
      fun τ a e v m => h τ (agree_upd a) e v (List.mem_cons_of_mem _ m)]
    refine congrArg _ (funext fun v => ?_)
    by_cases hv : v ∈ d
    · simp [clear, hv]
    · by_cases e : v = y
      · subst e; simp [clear, hv, upd]
      · simp [clear, hv, upd, e]

/-- One case for each variable of the group. -/
theorem count_only {f : Assign → Bool} {W : List Nat} : ∀ {d : List Nat} {σ : Assign}, (∀ v ∈ d, v ∉ W) → Fresh d →
    (∀ τ, Agree σ τ (d ++ W) → f τ = true → ∃ x ∈ d, τ x = true) →
    (∀ τ, Agree σ τ (d ++ W) → f τ = true → ∀ a ∈ d, ∀ b ∈ d, τ a = true → τ b = true → a = b) →
    count (d ++ W) f σ = sumOver (fun x => count W f (only σ d x)) d
  | [], σ, _, _, h, _ => count_zero fun τ a => by
    cases e : f τ with
    | false => rfl
    | true => obtain ⟨x, m, _⟩ := h τ a e; cases m
  | y :: d, σ, hd, hf, h, h1 => by
    have hy : y ∉ d ++ W := fun m => (List.mem_append.mp m).elim hf.1 (hd y (List.mem_cons_self _ _))
    have hd' : ∀ v ∈ d, v ∉ W := fun v m => hd v (List.mem_cons_of_mem _ m)
    show count (d ++ W) f (upd σ y true) + count (d ++ W) f (upd σ y false) = _
    have yes : count (d ++ W) f (upd σ y true) = count W f (only σ (y :: d) y) := by
      rw [count_none hd' hf.2 fun τ a e v m => by
        cases hv : τ v with
        | false => rfl
        | true =>
          have ty : τ y = true := by rw [a y hy]; simp [upd]
          have := h1 τ (agree_upd a) e v (List.mem_cons_of_mem _ m) y (List.mem_cons_self _ _) hv ty
          exact absurd (this ▸ m) hf.1]
      refine congrArg _ (funext fun v => ?_)
      by_cases e : v = y
      · subst e; simp [clear, only, hf.1, upd]
      · by_cases hv : v ∈ d <;> simp [clear, only, hv, e, upd]
    have no : count (d ++ W) f (upd σ y false) = sumOver (fun x => count W f (only σ (y :: d) x)) d := by
      rw [count_only hd' hf.2 (fun τ a e => by
          obtain ⟨x, m, hx⟩ := h τ (agree_upd a) e
          cases List.mem_cons.mp m with
          | inl e => subst e; rw [a x hy] at hx; simp [upd] at hx
          | inr m => exact ⟨x, m, hx⟩)
        fun τ a e u mu v mv => h1 τ (agree_upd a) e u (List.mem_cons_of_mem _ mu) v (List.mem_cons_of_mem _ mv)]
      refine sumOver_congr fun x m => congrArg _ (funext fun v => ?_)
      have xy : ¬ y = x := fun e => hf.1 (e ▸ m)
      by_cases e : v = y
      · subst e; simp [only, hf.1, upd, xy]
      · by_cases hv : v ∈ d <;> simp [only, hv, e, upd]
    rw [yes, no]; rfl

/-! ### The search -/

/-- The variables of a domain. The others only help to choose: the first variable, the variables as
bits from there, their number, and one more than the number of domains with an excluded pair. -/
structure Dom where
  vars : List Nat
  low : Nat
  mask : UInt64
  size : UInt64
  links : UInt64

def m1 : UInt64 := 0x5555555555555555
def m2 : UInt64 := 0x3333333333333333
def m4 : UInt64 := 0x0f0f0f0f0f0f0f0f
def h01 : UInt64 := 0x0101010101010101

def ones (x : UInt64) : UInt64 :=
  let x : UInt64 := x - ((x >>> 1) &&& m1)
  let x : UInt64 := (x &&& m2) + ((x >>> 2) &&& m2)
  (((x + (x >>> 4)) &&& m4) * h01) >>> 56

/-- The place of the domain with the fewest values left for its links. Any place would do. -/
def fewest (dead : Nat) : List Dom → (i : Nat) → (best links : UInt64) → (at_ : Nat) → Nat
  | [], _, _, _, j => j
  | d :: l, i, best, links, j =>
    let k := d.size - ones ((dead >>> d.low).toUInt64 &&& d.mask)
    if k * links < best * d.links then fewest dead l (i + 1) k d.links i else fewest dead l (i + 1) best links j

def takeAt : Nat → Dom → List Dom → Dom × List Dom
  | 0, d, l => (d, l)
  | _, d, [] => (d, [])
  | n + 1, d, e :: l => match takeAt n e l with
    | (f, r) => (f, d :: r)

def alive (dead : Nat) : List Nat → List Nat → List Nat
  | [], acc => acc
  | v :: vs, acc => alive dead vs (if dead.testBit v then acc else v :: acc)

def sumAcc (g : Nat → Nat) : List Nat → Nat → Nat
  | [], acc => acc
  | x :: l, acc => sumAcc g l (acc + g x)

/-- Bit `v` of `dead` says that `v` cannot be true, bit `v` of `no[x]` that it cannot be together with `x`. -/
def search (no : Array Nat) : Nat → Nat → List Dom → Nat
  | _, _, [] => 1
  | 0, _, _ :: _ => 0
  | n + 1, dead, d :: l =>
    match takeAt (fewest dead (d :: l) 0 1000 1 0) d l with
    | (d, l) =>
      let vs := alive dead d.vars []
      match l with
      | [] => vs.length
      | l => sumAcc (fun x => search no n (dead ||| no.getD x 0) l) vs 0

theorem sumAcc_eq (g : Nat → Nat) : ∀ (l : List Nat) (acc : Nat), sumAcc g l acc = acc + sumOver g l
  | [], _ => rfl
  | x :: l, acc => by simp only [sumAcc, sumOver, sumAcc_eq g l]; omega

theorem sum_alive (dead : Nat) (g : Nat → Nat) : ∀ (vs acc : List Nat),
    sumOver g (alive dead vs acc) = sumOver (fun x => if dead.testBit x then 0 else g x) vs + sumOver g acc
  | [], acc => (Nat.zero_add _).symm
  | v :: vs, acc => by
    unfold alive
    rw [sum_alive dead g vs]
    show _ = (if dead.testBit v then 0 else g v) + sumOver _ vs + _
    split
    · omega
    · show _ + (g v + sumOver g acc) = _; omega

theorem length_sum : ∀ l : List Nat, l.length = sumOver (fun _ => 1) l
  | [] => rfl
  | x :: l => by simp only [List.length_cons, sumOver, length_sum l]; omega

def flat : List Dom → List Nat
  | [] => []
  | d :: l => d.vars ++ flat l

theorem mem_flat {v : Nat} : ∀ {l : List Dom}, v ∈ flat l ↔ ∃ d ∈ l, v ∈ d.vars
  | [] => by simp [flat]
  | d :: l => by simp [flat, mem_flat (l := l)]

theorem Perm.left (W : List Nat) {A B : List Nat} (p : Perm A B) : Perm (W ++ A) (W ++ B) := by
  induction W with
  | nil => exact p
  | cons x W ih => exact .cons x ih

theorem Perm.middle (x : Nat) : ∀ A B : List Nat, Perm (x :: (A ++ B)) (A ++ x :: B)
  | [], _ => Perm.refl' _
  | a :: A, B => .trans (.swap a x (A ++ B)) (.cons a (Perm.middle x A B))

theorem Perm.swapParts : ∀ A B C : List Nat, Perm (A ++ (B ++ C)) (B ++ (A ++ C))
  | [], _, _ => Perm.refl' _
  | a :: A, B, C => .trans (.cons a (Perm.swapParts A B C)) (Perm.middle a B (A ++ C))

theorem takeAt_ok : ∀ {n : Nat} {d : Dom} {l : List Dom} {e : Dom} {r : List Dom}, takeAt n d l = (e, r) →
    Perm (flat (d :: l)) (flat (e :: r)) ∧ r.length = l.length ∧ ∀ c, c ∈ d :: l ↔ c ∈ e :: r
  | 0, d, l, e, r, h => by
    have h : (d, l) = (e, r) := by cases l <;> exact h
    cases h; exact ⟨Perm.refl' _, rfl, fun _ => Iff.rfl⟩
  | n + 1, d, [], e, r, h => by unfold takeAt at h; cases h; exact ⟨Perm.refl' _, rfl, fun _ => Iff.rfl⟩
  | n + 1, d, c :: l, e, r, h => by
    unfold takeAt at h
    split at h
    rename_i f s hs
    cases h
    obtain ⟨p, len, m⟩ := takeAt_ok hs
    refine ⟨.trans (Perm.left _ p) (Perm.swapParts _ _ _), congrArg (· + 1) len, fun x => ?_⟩
    rw [List.mem_cons, m x]
    simp only [List.mem_cons]
    exact or_left_comm

/-- `a` and `b` exclude each other. -/
def Not2 (no : Array Nat) (a b : Nat) : Prop := (no.getD a 0).testBit b = true

structure Facts (no : Array Nat) (f : Assign → Bool) : Prop where
  symm : ∀ a b, Not2 no a b → Not2 no b a
  excl : ∀ a b, Not2 no a b → ∀ τ : Assign, τ a = true → τ b = true → f τ = false

structure Group (no : Array Nat) (f : Assign → Bool) (d : List Nat) : Prop where
  fresh : Fresh d
  one : ∀ τ : Assign, f τ = true → ∃ x ∈ d, τ x = true
  two : ∀ a ∈ d, ∀ b ∈ d, a ≠ b → Not2 no a b

/-- What `dead` and the values chosen so far (in `σ`) mean. -/
structure Inv (no : Array Nat) (f : Assign → Bool) (σ : Assign) (dead : Nat) (U : List Nat) (L : List (List Nat)) : Prop where
  dead_ok : ∀ v ∈ U, dead.testBit v = true → ∀ τ, Agree σ τ U → τ v = true → f τ = false
  enough : ∀ τ, Agree σ τ U → (∀ v ∈ U, τ v = true → dead.testBit v = false) → (∀ d ∈ L, ∃ x ∈ d, τ x = true) →
    (∀ a ∈ U, ∀ b ∈ U, a ≠ b → τ a = true → τ b = true → ¬ Not2 no a b) → f τ = true

theorem only_agree {σ τ : Assign} {d W : List Nat} {x : Nat} (a : Agree (only σ d x) τ W) : Agree σ τ (d ++ W) :=
  fun v hv => by
    have hv := not_or.mp (fun m => hv (List.mem_append.mpr m))
    rw [a v hv.2]; exact if_neg hv.1

theorem Inv.step {no f σ dead W L d x} (F : Facts no f) (h : Inv no f σ dead (d ++ W) (d :: L))
    (hx : x ∈ d) (live : dead.testBit x = false) (disj : ∀ v ∈ d, v ∉ W) :
    Inv no f (only σ d x) (dead ||| no.getD x 0) W L := by
  have val : ∀ {τ}, Agree (only σ d x) τ W → ∀ v ∈ d, τ v = decide (v = x) := fun a v m => by
    rw [a v (disj v m)]; exact if_pos m
  constructor
  · intro v hv hdead τ a tv
    rw [Nat.testBit_or, Bool.or_eq_true] at hdead
    cases hdead with
    | inl e => exact h.dead_ok v (List.mem_append.mpr (.inr hv)) e τ (only_agree a) tv
    | inr e => exact F.excl x v e τ (by rw [val a x hx]; simp) tv
  · intro τ a hl hone hpair
    have split : ∀ v, v ∈ W → τ v = true → dead.testBit v = false ∧ ¬ Not2 no x v := fun v m t => by
      have := hl v m t
      rw [Nat.testBit_or, Bool.or_eq_false_iff] at this
      exact ⟨this.1, fun e => by rw [Not2, this.2] at e; cases e⟩
    have isx : ∀ v ∈ d, τ v = true → v = x := fun v m t => by
      rw [val a v m] at t; exact of_decide_eq_true t
    refine h.enough τ (only_agree a) (fun v m t => ?_) (fun e m => ?_) fun u mu v mv ne tu tv n => ?_
    · cases List.mem_append.mp m with
      | inl m => exact isx v m t ▸ live
      | inr m => exact (split v m t).1
    · cases List.mem_cons.mp m with
      | inl e => subst e; exact ⟨x, hx, by rw [val a x hx]; simp⟩
      | inr m => exact hone e m
    · cases List.mem_append.mp mu with
      | inl mu =>
        have eu := isx u mu tu
        cases List.mem_append.mp mv with
        | inl mv => exact ne (eu.trans (isx v mv tv).symm)
        | inr mv => exact (split v mv tv).2 (eu ▸ n)
      | inr mu =>
        cases List.mem_append.mp mv with
        | inl mv => exact (split u mu tu).2 (isx v mv tv ▸ F.symm _ _ n)
        | inr mv => exact hpair u mu v mv ne tu tv n

theorem Inv.congr {no f σ dead U U' L L'} (h : Inv no f σ dead U L) (hU : ∀ v, v ∈ U ↔ v ∈ U') (hL : ∀ d, d ∈ L ↔ d ∈ L') :
    Inv no f σ dead U' L' := by
  have ag : ∀ {τ}, Agree σ τ U' → Agree σ τ U := fun a v hv => a v fun m => hv ((hU v).mpr m)
  exact ⟨fun v m e τ a => h.dead_ok v ((hU v).mpr m) e τ (ag a),
    fun τ a h1 h2 h3 => h.enough τ (ag a) (fun v m => h1 v ((hU v).mp m)) (fun d m => h2 d ((hL d).mp m))
      fun a ma b mb => h3 a ((hU a).mp ma) b ((hU b).mp mb)⟩

theorem fresh_append {A B : List Nat} : Fresh (A ++ B) → Fresh A ∧ Fresh B ∧ ∀ v ∈ A, v ∉ B := by
  induction A with
  | nil => exact fun h => ⟨trivial, h, fun _ m => nomatch m⟩
  | cons a A ih =>
    intro h
    obtain ⟨h1, h2, h3⟩ := ih h.2
    refine ⟨⟨fun m => h.1 (List.mem_append.mpr (.inl m)), h1⟩, h2, fun v m => ?_⟩
    cases List.mem_cons.mp m with
    | inl e => exact e ▸ fun m => h.1 (List.mem_append.mpr (.inr m))
    | inr m => exact h3 v m

theorem Fresh.perm {A B : List Nat} (p : Perm A B) : Fresh A → Fresh B := by
  induction p with
  | nil => exact id
  | cons x p ih => exact fun h => ⟨fun m => h.1 ((p.mem x).mpr m), ih h.2⟩
  | swap x y l =>
    intro h
    exact ⟨fun m => (List.mem_cons.mp m).elim (fun e => h.1 (e ▸ List.mem_cons_self _ _)) h.2.1,
      fun m => h.1 (List.mem_cons_of_mem _ m), h.2.2⟩
  | trans _ _ ih1 ih2 => exact fun h => ih2 (ih1 h)

theorem search_ok {no : Array Nat} {f : Assign → Bool} (F : Facts no f) : ∀ {n : Nat} {L : List Dom} {dead : Nat} {σ : Assign},
    L.length ≤ n → Fresh (flat L) → (∀ d ∈ L, Group no f d.vars) → Inv no f σ dead (flat L) (L.map Dom.vars) →
    count (flat L) f σ = search no n dead L
  | n, [], dead, σ, _, _, _, h => by
    have : f σ = true := h.enough σ (fun _ _ => rfl) (fun _ m => nomatch m) (fun _ m => nomatch m) (fun _ m => nomatch m)
    show (f σ).toNat = _
    rw [this]; cases n <;> rfl
  | 0, d :: L, _, _, hn, _, _, _ => absurd hn (Nat.not_succ_le_zero _)
  | n + 1, d :: L, dead, σ, hn, hf, hg, h => by
    unfold search
    split
    rename_i e r ht
    obtain ⟨p, len, mem⟩ := takeAt_ok ht
    have hf : Fresh (e.vars ++ flat r) := Fresh.perm p hf
    obtain ⟨_, fr, disj⟩ := fresh_append hf
    have g := hg e ((mem e).mpr (List.mem_cons_self _ _))
    have h : Inv no f σ dead (e.vars ++ flat r) (e.vars :: r.map Dom.vars) := h.congr (fun v => p.mem v) fun c => by
      show c ∈ (d :: L).map Dom.vars ↔ c ∈ (e :: r).map Dom.vars
      simp only [List.mem_map]
      exact ⟨fun ⟨x, m, q⟩ => ⟨x, (mem x).mp m, q⟩, fun ⟨x, m, q⟩ => ⟨x, (mem x).mpr m, q⟩⟩
    rw [count_perm p]
    show count (e.vars ++ flat r) f σ = _
    rw [count_only disj g.fresh (fun τ _ t => g.one τ t) fun τ _ t a ma b mb ta tb => by
      by_cases ab : a = b
      · exact ab
      · rw [F.excl a b (g.two a ma b mb ab) τ ta tb] at t; cases t]
    have each : sumOver (fun x => count (flat r) f (only σ e.vars x)) e.vars =
        sumOver (fun x => if dead.testBit x then 0 else search no n (dead ||| no.getD x 0) r) e.vars := by
      refine sumOver_congr fun x m => ?_
      cases live : dead.testBit x with
      | true =>
        refine count_zero fun τ a => h.dead_ok x (List.mem_append.mpr (.inl m)) live τ (only_agree a) ?_
        rw [a x (disj x m)]; simp [only, m]
      | false =>
        exact search_ok F (by rw [len]; exact Nat.le_of_succ_le_succ hn) fr
          (fun c m => hg c ((mem c).mpr (List.mem_cons_of_mem _ m))) (h.step F m live disj)
    rw [each]
    split
    · rw [length_sum, sum_alive]
      refine (Nat.add_zero _).symm.trans (congrArg (· + 0) (sumOver_congr fun x _ => ?_))
      split
      · rfl
      · cases n <;> rfl
    · rw [sumAcc_eq, sum_alive, Nat.zero_add]; rfl

/-! ### Small facts -/

theorem zeros (n a : Nat) : (mkArray n 0).getD a 0 = 0 := by
  unfold Array.getD; split
  · exact Array.getElem_mkArray n 0 _
  · rfl

theorem fresh_part {d : List Nat} : ∀ {L : List (List Nat)}, d ∈ L → Fresh L.join → Fresh d
  | e :: L, m, h => by
    obtain ⟨h1, h2, _⟩ := fresh_append (A := e) (B := L.join) h
    cases List.mem_cons.mp m with
    | inl e => exact e ▸ h1
    | inr m => exact fresh_part m h2

theorem contains_mem {d : List Nat} : ∀ {L : List (List Nat)}, L.contains d = true → d ∈ L
  | [], h => by cases h
  | e :: L, h => by
    simp only [List.contains_cons, Bool.or_eq_true, beq_iff_eq] at h
    exact h.elim (fun e => e ▸ List.mem_cons_self _ _) fun h => List.mem_cons_of_mem _ (contains_mem h)

/-! ### Reading the constraints -/

/-- The variables of a clause without negations. -/
def posVars : Con → Option (List Nat)
  | [] => some []
  | ⟨[v], false⟩ :: c => match posVars c with
    | some vs => some (v :: vs)
    | none => none
  | _ => none

/-- "Not both". -/
def pairOf : Con → Option (Nat × Nat)
  | [⟨[a], true⟩, ⟨[b], true⟩] => if a = b then none else some (a, b)
  | _ => none

theorem posVars_eval {σ : Assign} : ∀ {c : Con} {vs : List Nat}, posVars c = some vs →
    (c.eval σ = true ↔ ∃ x ∈ vs, σ x = true)
  | [], vs, h => by cases h; simp [Con.eval]
  | ⟨[v], false⟩ :: c, vs, h => by
    unfold posVars at h
    split at h
    · rename_i ws hw
      cases h
      have ih := posVars_eval (σ := σ) hw
      unfold Con.eval at ih ⊢
      simp only [List.any_cons, Bool.or_eq_true, ih, List.mem_cons]
      have : Form.eval ⟨[v], false⟩ σ = σ v := by simp [Form.eval, parity]
      rw [this]
      constructor
      · intro h
        cases h with
        | inl h => exact ⟨v, .inl rfl, h⟩
        | inr h => obtain ⟨x, m, t⟩ := h; exact ⟨x, .inr m, t⟩
      · intro ⟨x, m, t⟩
        cases m with
        | inl e => exact .inl (e ▸ t)
        | inr m => exact .inr ⟨x, m, t⟩
    · cases h
  | ⟨[], _⟩ :: _, _, h => by cases h
  | ⟨[_], true⟩ :: _, _, h => by cases h
  | ⟨_ :: _ :: _, _⟩ :: _, _, h => by cases h

theorem pairOf_eval {σ : Assign} {c : Con} {a b : Nat} (h : pairOf c = some (a, b)) :
    a ≠ b ∧ (c.eval σ = true ↔ ¬ (σ a = true ∧ σ b = true)) := by
  unfold pairOf at h
  split at h
  · split at h
    · cases h
    · rename_i ne
      cases h
      refine ⟨ne, ?_⟩
      have : ∀ v, Form.eval ⟨[v], true⟩ σ = !σ v := fun v => by simp [Form.eval, parity]
      unfold Con.eval
      simp only [List.any_cons, List.any_nil, Bool.or_false, this]
      cases σ a <;> cases σ b <;> simp
  · cases h

theorem pair_over {V : List Nat} {c : Con} {a b : Nat} (ho : ∀ f ∈ c, ∀ v ∈ f.vars, v ∈ V)
    (h : pairOf c = some (a, b)) : ∀ v, (v = a ∨ v = b) → v ∈ V := by
  unfold pairOf at h
  split at h
  · split at h
    · cases h
    · cases h
      intro v hv
      cases hv with
      | inl e => exact ho _ (List.mem_cons_self _ _) v (e ▸ List.mem_cons_self _ _)
      | inr e => exact ho _ (List.mem_cons_of_mem _ (List.mem_cons_self _ _)) v (e ▸ List.mem_cons_self _ _)
  · cases h

def orBit (A : Array Nat) (a b : Nat) : Array Nat := Bulk.put A a (A.getD a 0 ||| Sweep.bit b)

/-- For each "not both" the two bits. -/
def addPairs : List Con → Array Nat → Option (Array Nat)
  | [], A => some A
  | c :: R, A => match pairOf c with
    | none => addPairs R A
    | some (a, b) => if a < A.size ∧ b < A.size then addPairs R (orBit (orBit A a b) b a) else none

theorem orBit_iff {A : Array Nat} {a b x y : Nat} (h : a < A.size) :
    Not2 (orBit A a b) x y ↔ Not2 A x y ∨ (x = a ∧ y = b) := by
  unfold Not2 orBit
  by_cases e : a = x
  · subst e
    rw [Bulk.put_same h, Nat.testBit_or, Bool.or_eq_true, Sweep.testBit_bit, decide_eq_true_eq]
    exact or_congr Iff.rfl ⟨fun e => ⟨rfl, e.symm⟩, fun e => e.2.symm⟩
  · rw [Bulk.put_other _ e]
    exact ⟨.inl, fun h => h.elim id fun h => absurd h.1.symm e⟩

theorem addPairs_iff {x y : Nat} : ∀ {R : List Con} {A B : Array Nat}, addPairs R A = some B →
    (Not2 B x y ↔ Not2 A x y ∨ ∃ c ∈ R, pairOf c = some (x, y) ∨ pairOf c = some (y, x))
  | [], A, B, h => by cases h; simp
  | c :: R, A, B, h => by
    unfold addPairs at h
    split at h
    · rename_i hc
      rw [addPairs_iff h]
      simp [hc]
    · rename_i a b hc
      split at h
      · rename_i hs
        rw [addPairs_iff h, orBit_iff (by unfold orBit; rw [Bulk.put_size]; exact hs.2), orBit_iff hs.1]
        simp only [List.mem_cons, exists_eq_or_imp, hc, Option.some.injEq, Prod.mk.injEq]
        constructor
        · intro h
          rcases h with ((h | h) | h) | h
          · exact .inl h
          · exact .inr (.inl (.inl ⟨h.1.symm, h.2.symm⟩))
          · exact .inr (.inl (.inr ⟨h.2.symm, h.1.symm⟩))
          · exact .inr (.inr h)
        · intro h
          rcases h with h | (h | h) | h
          · exact .inl (.inl (.inl h))
          · exact .inl (.inl (.inr ⟨h.1.symm, h.2.symm⟩))
          · exact .inl (.inr ⟨h.2.symm, h.1.symm⟩)
          · exact .inr h
      · cases h

def getDoms (A : Array Con) : List Nat → Option (List (List Nat))
  | [] => some []
  | i :: is => match A[i]? with
    | none => none
    | some c => match posVars c, getDoms A is with
      | some vs, some L => some (vs :: L)
      | _, _ => none

theorem getDoms_mem {A : Array Con} {R : List Con} (hA : ∀ {i : Nat} {c : Con}, A[i]? = some c → c ∈ R) :
    ∀ {is : List Nat} {L : List (List Nat)}, getDoms A is = some L → ∀ d ∈ L, ∃ c ∈ R, posVars c = some d
  | [], L, h, d, m => by cases h; cases m
  | i :: is, L, h, d, m => by
    unfold getDoms at h
    split at h
    · cases h
    · rename_i c hc
      split at h
      · rename_i vs L' h1 h2
        cases h
        cases List.mem_cons.mp m with
        | inl e => exact ⟨c, hA hc, e ▸ h1⟩
        | inr m => exact getDoms_mem hA h2 d m
      · cases h

def exclusive (no : Array Nat) (d : List Nat) : Bool :=
  d.all fun a => let x := no.getD a 0; d.all fun b => a == b || x.testBit b

def known (L : List (List Nat)) (c : Con) : Bool :=
  (pairOf c).isSome || match posVars c with
    | some vs => L.contains vs
    | none => false

def maskOf (l : List Nat) : Nat := l.foldl (fun m v => m ||| Sweep.bit v) 0

def dom (no : Array Nat) (masks : List Nat) (d : List Nat) : Dom :=
  let out := d.foldl (fun m v => m ||| no.getD v 0) 0
  let low := d.foldl min (d.headD 0)
  ⟨d, low, d.foldl (fun m v => if v - low < 64 then m ||| 1 <<< (v - low).toUInt64 else m) 0, d.length.toUInt64,
    masks.foldl (fun k m => if out &&& m = 0 then k else k + 1) 1⟩

/-- The excluded pairs and the domains. -/
def read (doms V : List Nat) (R : List Con) : Option (Array Nat × List (List Nat)) :=
  match getDoms (ofList R) doms with
  | none => none
  | some L =>
    match Blocks.takeAll L.join V, addPairs R (mkArray (V.foldl max 0 + 1) 0) with
    | some [], some no => if R.all (known L) = true ∧ L.all (exclusive no) = true then some (no, L) else none
    | _, _ => none

def run (p : Domains) (V : List Nat) (R : List Con) : Option Nat :=
  match read p.doms V R with
  | none => none
  | some (no, L) => some (search no L.length 0 (L.map (dom no (L.map maskOf))))

theorem flat_dom {no ms} : ∀ L : List (List Nat), flat (L.map (dom no ms)) = L.join
  | [] => rfl
  | d :: L => congrArg (d ++ ·) (flat_dom L)

theorem vars_dom {no ms} : ∀ L : List (List Nat), (L.map (dom no ms)).map Dom.vars = L
  | [] => rfl
  | d :: L => congrArg (d :: ·) (vars_dom L)

structure Read (no : Array Nat) (f : Assign → Bool) (V : List Nat) (L : List (List Nat)) : Prop where
  perm : Perm V L.join
  fresh : Fresh L.join
  facts : Facts no f
  groups : ∀ d ∈ L, Group no f d
  inv : ∀ σ, Inv no f σ 0 L.join L

theorem read_ok {doms V : List Nat} {R : List Con} {no : Array Nat} {L : List (List Nat)} (h : read doms V R = some (no, L))
    (hf : Fresh V) (ho : Over V R) : Read no (evalAll R) V L := by
  unfold read at h
  split at h
  · cases h
  · rename_i L hL
    split at h
    · rename_i no ht hp
      split at h
      · rename_i hc
        cases h
        obtain ⟨pm, fr⟩ := Blocks.takeAll_ok ht hf
        rw [List.append_nil] at pm fr
        have iff : ∀ x y, Not2 no x y ↔ ∃ c ∈ R, pairOf c = some (x, y) ∨ pairOf c = some (y, x) := fun x y => by
          rw [addPairs_iff hp]
          refine ⟨fun h => h.elim (fun h => ?_) id, .inr⟩
          unfold Not2 at h
          rw [zeros, Nat.zero_testBit] at h; cases h
        have F : Facts no (evalAll R) := by
          refine ⟨fun a b h => ?_, fun a b h τ ta tb => ?_⟩
          · obtain ⟨c, m, h⟩ := (iff a b).mp h
            exact (iff b a).mpr ⟨c, m, h.symm⟩
          · obtain ⟨c, m, h⟩ := (iff a b).mp h
            cases e : evalAll R τ with
            | false => rfl
            | true =>
              have t := evalAll_iff.mp e c m
              cases h with
              | inl h => exact absurd ⟨ta, tb⟩ ((pairOf_eval h).2.mp t)
              | inr h => exact absurd ⟨tb, ta⟩ ((pairOf_eval h).2.mp t)
        have gr : ∀ d ∈ L, Group no (evalAll R) d := by
          intro d md
          obtain ⟨c, mc, hv⟩ := getDoms_mem (fun h => toArray_mem h) hL _ md
          refine ⟨fresh_part md fr, fun τ e => (posVars_eval hv).mp (evalAll_iff.mp e c mc), fun a ma b mb ne => ?_⟩
          have := List.all_eq_true.mp (List.all_eq_true.mp (List.all_eq_true.mp hc.2 _ md) a ma) b mb
          simp only [Bool.or_eq_true, beq_iff_eq] at this
          exact this.elim (fun e => absurd e ne) id
        have inv : ∀ σ, Inv no (evalAll R) σ 0 L.join L := by
          intro σ
          refine ⟨fun v _ e => (by rw [Nat.zero_testBit] at e; cases e), fun τ _ _ one two => evalAll_iff.mpr fun c mc => ?_⟩
          have hk := List.all_eq_true.mp hc.1 c mc
          unfold known at hk
          cases e : pairOf c with
          | some q =>
            obtain ⟨x, y⟩ := q
            have pe := pairOf_eval (σ := τ) e
            refine pe.2.mpr fun ⟨tx, ty⟩ => ?_
            have n := (iff x y).mpr ⟨c, mc, .inl e⟩
            have inU : ∀ v, (v = x ∨ v = y) → v ∈ L.join := fun v hv => (pm.mem v).mp (pair_over (ho c mc) e v hv)
            exact two x (inU x (.inl rfl)) y (inU y (.inr rfl)) pe.1 tx ty n
          | none =>
            rw [e] at hk
            simp only [Option.isSome, Bool.false_or] at hk
            split at hk
            · rename_i vs hv
              exact (posVars_eval hv).mpr (one vs (contains_mem hk))
            · cases hk
        exact ⟨pm, fr, F, gr, inv⟩
      · cases h
    · cases h

theorem sound (p : Domains) : Sound p.run := by
  intro V R k h hf ho σ
  unfold run at h
  split at h
  · cases h
  · rename_i no L hr
    cases h
    have r := read_ok hr hf ho
    rw [count_perm r.perm, ← flat_dom (no := no) (ms := L.map maskOf)]
    refine search_ok r.facts (by rw [List.length_map]; exact Nat.le_refl _) (by rw [flat_dom]; exact r.fresh) ?_
      (by rw [flat_dom, vars_dom]; exact r.inv σ)
    intro d m
    exact r.groups _ (by rw [← vars_dom (no := no) (ms := L.map maskOf) L]; exact List.mem_map_of_mem _ m)

section
private def pos (l : List Nat) : Con := l.map fun v => ⟨[v], false⟩
private def not2 (a b : Nat) : Con := [⟨[a], true⟩, ⟨[b], true⟩]
private def two := [pos [1, 2], not2 1 2, pos [3, 4], not2 4 3, not2 1 3]
#guard run ⟨[0, 2]⟩ [1, 2, 3, 4] two == some 3
#guard run ⟨[0]⟩ [1, 2, 3, 4] two == none
#guard run ⟨[0, 2]⟩ [1, 2, 3, 4, 5] two == none
#guard run ⟨[0, 1]⟩ [1, 2, 3, 4] [pos [1, 2], pos [3, 4], not2 3 4] == none
#guard run ⟨[0, 2]⟩ [1, 2, 3, 4] (pos [1, 3] :: two) == none
end

end Domains
end Certify
