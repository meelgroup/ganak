import Certify.Bulk

/-! Counting by a search over domains: groups of variables of which exactly one is true, and pairs of
variables that exclude each other. The checker does the search itself, on bit masks. -/

namespace Certify

/-- Together all variables. -/
structure Domains where
  doms : List (List Nat)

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

/-- The variables of a domain, also as a mask. -/
structure Dom where
  vars : List Nat
  mask : Nat

def bits (x : Nat) : Nat := Bulk.pop 10 x

/-- The place of the domain with the fewest values left. Any place would do. -/
def fewest (dead : Nat) : List Dom → (i best at_ : Nat) → Nat
  | [], _, _, j => j
  | d :: l, i, best, j =>
    let k := bits (d.mask &&& dead ^^^ d.mask)
    if k < best then fewest dead l (i + 1) k i else fewest dead l (i + 1) best j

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
    match takeAt (fewest dead (d :: l) 0 (2 ^ 30) 0) d l with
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

end Domains
end Certify
