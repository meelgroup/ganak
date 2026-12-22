import Certify.Con

/-! The tree of counting rules: eliminate, split, subtract, independent parts. -/

namespace Certify

/-- Symmetric difference of ascending lists. -/
def symDiff (acc : List Nat) : List Nat → List Nat → List Nat
  | [], w => acc.reverse ++ w
  | v, [] => acc.reverse ++ v
  | x :: v, y :: w =>
    if x < y then symDiff (x :: acc) v (y :: w)
    else if x = y then symDiff acc v w
    else symDiff (y :: acc) (x :: v) w
termination_by v w => v.length + w.length

/-- `f`, given that `g` is true: without `x` if both have it. -/
def Form.subst (g : Form) (x : Nat) (f : Form) : Form :=
  if f.vars.contains x then ⟨symDiff [] f.vars g.vars, !(xor f.flip g.flip)⟩ else f

/-- Without its constant forms and repetitions; none if it is always true. -/
def norm : Con → Con → Option Con
  | acc, [] => some acc.reverse
  | acc, f :: c =>
    if f.vars = [] then if f.flip then none else norm acc c
    else if acc.contains f then norm acc c
    else if acc.contains f.not then none
    else norm (f :: acc) c

def member (a : Array Bool) (v : Nat) : Bool := a.getD v false
def table (V vs : List Nat) : Array Bool :=
  vs.foldl (fun a v => a.setD v true) (mkArray (V.foldl max 0 + 1) false)

def elimAll (g : Form) (x : Nat) : List Con → List Con → List Con
  | acc, [] => acc.reverse
  | acc, c :: R =>
    match norm [] (c.map (g.subst x)) with
    | some d => elimAll g x (d :: acc) R
    | none => elimAll g x acc R

/-- The number of ways to set the variables `V` so that all of `R` is true. -/
def Tree.run : Tree → List Nat → List Con → Option Nat
  | .done, V, R => if R = [] then some (2 ^ V.length) else none
  | .zero, _, R => if R.contains [] then some 0 else none
  | .elim x i t, V, R =>
    match R[i]? with
    | some [g] =>
      let R' := elimAll g x [] (R.eraseIdx i)
      if occurs x g.vars = 1 ∧ V.contains x ∧ R'.all (·.within (· ≠ x)) then t.run (V.filter (· ≠ x)) R' else none
    | _ => none
  | .split f yes no, V, R =>
    if f.vars.all V.contains then
      match yes.run V ([f] :: R), no.run V ([f.not] :: R) with
      | some a, some b => some (a + b)
      | _, _ => none
    else none
  | .sub i without fails, V, R =>
    match R[i]? with
    | some c =>
      let R' := R.eraseIdx i
      match without.run V R', fails.run V (c.map (fun f => [f.not]) ++ R') with
      | some a, some b => some (a - b)
      | _, _ => none
    | none => none
  | .parts vs first second, V, R =>
    let a := table V vs
    let R1 := R.filter (·.within (member a))
    let R2 := R.filter fun c => !c.within (member a)
    if R2.all (·.within fun v => !member a v) then
      match first.run (V.filter (member a)) R1, second.run (V.filter fun v => !member a v) R2 with
      | some a, some b => some (a * b)
      | _, _ => none
    else none

/-! ### Forms -/

theorem symDiff_parity (σ : Assign) (acc v w : List Nat) :
    parity σ (symDiff acc v w) = xor (parity σ acc) (xor (parity σ v) (parity σ w)) := by
  induction acc, v, w using symDiff.induct with
  | case1 acc w => unfold symDiff; simp [parity_append, parity_reverse, parity]
  | case2 acc v h => 
    cases v with
    | nil => exact absurd rfl h
    | cons x v => unfold symDiff; simp [parity_append, parity_reverse, parity]
  | case3 acc x v y w hlt ih =>
    unfold symDiff; rw [if_pos hlt, ih]; simp only [parity]
    cases σ x <;> cases σ y <;> cases parity σ acc <;> cases parity σ v <;> cases parity σ w <;> rfl
  | case4 acc v y w hlt ih =>
    unfold symDiff; rw [if_neg hlt, if_pos rfl, ih]; simp only [parity]
    cases σ y <;> cases parity σ acc <;> cases parity σ v <;> cases parity σ w <;> rfl
  | case5 acc x v y w hlt hne ih =>
    unfold symDiff; rw [if_neg hlt, if_neg hne, ih]; simp only [parity]
    cases σ x <;> cases σ y <;> cases parity σ acc <;> cases parity σ v <;> cases parity σ w <;> rfl

theorem symDiff_mem {z : Nat} (acc v w : List Nat) (h : z ∈ symDiff acc v w) : z ∈ acc ∨ z ∈ v ∨ z ∈ w := by
  induction acc, v, w using symDiff.induct with
  | case1 acc w => unfold symDiff at h; simp at h; exact h.imp_right .inr
  | case2 acc v hv =>
    cases v with
    | nil => exact absurd rfl hv
    | cons x v => unfold symDiff at h; simp at h; simp; exact h
  | case3 acc x v y w hlt ih =>
    unfold symDiff at h; rw [if_pos hlt] at h
    have := ih h
    simp only [List.mem_cons] at *
    rcases this with (h | h) | h | h | h <;> simp [h]
  | case4 acc v y w hlt ih =>
    unfold symDiff at h; rw [if_neg hlt, if_pos rfl] at h
    have := ih h
    simp only [List.mem_cons] at *
    rcases this with h | h | h <;> simp [h]
  | case5 acc x v y w hlt hne ih =>
    unfold symDiff at h; rw [if_neg hlt, if_neg hne] at h
    have := ih h
    simp only [List.mem_cons] at *
    rcases this with (h | h) | (h | h) | h <;> simp [h]

theorem Form.eval_subst {g : Form} {σ : Assign} (hg : g.eval σ = true) (x : Nat) (f : Form) :
    (g.subst x f).eval σ = f.eval σ := by
  unfold Form.subst
  split
  · unfold Form.eval at *
    simp only [symDiff_parity, parity]
    cases parity σ f.vars <;> cases h2 : parity σ g.vars <;> cases f.flip <;> cases h4 : g.flip <;>
      simp_all
  · rfl

theorem Form.subst_mem {g : Form} {x z : Nat} {f : Form} (h : z ∈ (g.subst x f).vars) : z ∈ f.vars ∨ z ∈ g.vars := by
  unfold Form.subst at h
  split at h
  · have := symDiff_mem [] _ _ h
    simpa using this
  · exact .inl h

def optEval (σ : Assign) : Option Con → Bool
  | some d => Con.eval d σ
  | none => true

theorem norm_eval (σ : Assign) : ∀ (c acc : Con), optEval σ (norm acc c) = (Con.eval acc σ || Con.eval c σ)
  | [], acc => by
    show Con.eval acc.reverse σ = _
    apply Bool.eq_iff_iff.mpr; simp [Con.eval, List.any_eq_true]
  | f :: c, acc => by
    have hc : Con.eval (f :: c) σ = (f.eval σ || Con.eval c σ) := rfl
    unfold norm
    by_cases hv : f.vars = []
    · rw [if_pos hv]
      by_cases hf : f.flip = true
      · rw [if_pos hf]
        have : f.eval σ = true := by simp [Form.eval, hv, hf, parity]
        rw [hc, this]; simp [optEval]
      · rw [if_neg hf]
        have : f.eval σ = false := by simp [Form.eval, hv, hf, parity]
        rw [hc, this, norm_eval σ c acc]; simp
    · rw [if_neg hv]
      by_cases ha : acc.contains f = true
      · rw [if_pos ha]
        have hm : f ∈ acc := by simpa using ha
        rw [hc, norm_eval σ c acc]
        cases hf : f.eval σ
        · simp
        · have : Con.eval acc σ = true := List.any_eq_true.mpr ⟨f, hm, hf⟩
          simp [this]
      · rw [if_neg ha]
        by_cases hn : acc.contains f.not = true
        · rw [if_pos hn]
          have hm : f.not ∈ acc := by simpa using hn
          rw [hc]
          cases hf : f.eval σ
          · have : Con.eval acc σ = true := List.any_eq_true.mpr ⟨_, hm, by rw [Form.eval_not, hf]; rfl⟩
            simp [this, optEval]
          · simp [optEval]
        · rw [if_neg hn, norm_eval σ c (f :: acc), hc]
          show ((f.eval σ || Con.eval acc σ) || _) = _
          cases f.eval σ <;> cases Con.eval acc σ <;> rfl

theorem norm_mem {f : Form} : ∀ {c acc d : Con}, norm acc c = some d → f ∈ d → f ∈ acc ∨ f ∈ c
  | [], acc, d, h, m => by cases h; exact .inl (List.mem_reverse.mp m)
  | g :: c, acc, d, h, m => by
    unfold norm at h
    split at h
    · split at h
      · cases h
      · exact (norm_mem h m).imp_right (List.mem_cons_of_mem _)
    · split at h
      · exact (norm_mem h m).imp_right (List.mem_cons_of_mem _)
      · split at h
        · cases h
        · cases norm_mem h m with
          | inl h =>
            cases List.mem_cons.mp h with
            | inl e => exact .inr (e ▸ List.mem_cons_self _ _)
            | inr h => exact .inl h
          | inr h => exact .inr (List.mem_cons_of_mem _ h)

theorem eval_map_subst {g : Form} {σ : Assign} (hg : g.eval σ = true) (x : Nat) (c : Con) :
    Con.eval (c.map (g.subst x)) σ = Con.eval c σ := by
  unfold Con.eval
  induction c with
  | nil => rfl
  | cons f c ih => simp only [List.map_cons, List.any_cons, Form.eval_subst hg, ih]

theorem evalAll_reverse (R : List Con) (σ : Assign) : evalAll R.reverse σ = evalAll R σ := by
  apply Bool.eq_iff_iff.mpr; simp [evalAll_iff]

theorem elimAll_eval {g : Form} {σ : Assign} (hg : g.eval σ = true) (x : Nat) : ∀ (R acc : List Con),
    evalAll (elimAll g x acc R) σ = (evalAll acc σ && evalAll R σ)
  | [], acc => by simp [elimAll, evalAll_reverse]; simp [evalAll]
  | c :: R, acc => by
    have hn := norm_eval σ (c.map (g.subst x)) []
    rw [eval_map_subst hg] at hn
    have hc : evalAll (c :: R) σ = (c.eval σ && evalAll R σ) := rfl
    unfold elimAll
    split
    · rename_i d hd
      rw [hd] at hn
      have hn : Con.eval d σ = c.eval σ := by simpa [Con.eval, optEval] using hn
      rw [elimAll_eval hg x R (d :: acc), hc]
      show ((Con.eval d σ && evalAll acc σ) && _) = _
      rw [hn]
      cases c.eval σ <;> cases evalAll acc σ <;> rfl
    · rename_i hd
      rw [hd] at hn
      have hn : c.eval σ = true := by simpa [Con.eval, optEval] using hn.symm
      rw [elimAll_eval hg x R acc, hc, hn]; simp

theorem elimAll_vars {g : Form} {x z : Nat} : ∀ {R acc : List Con} {c : Con} {f : Form}, c ∈ elimAll g x acc R →
    f ∈ c → z ∈ f.vars → z ∈ g.vars ∨ ∃ d, (d ∈ acc ∨ d ∈ R) ∧ ∃ e ∈ d, z ∈ e.vars
  | [], acc, c, f, hc, hf, hz => .inr ⟨c, .inl (List.mem_reverse.mp hc), f, hf, hz⟩
  | d :: R, acc, c, f, hc, hf, hz => by
    unfold elimAll at hc
    split at hc
    · rename_i d' hd
      cases elimAll_vars hc hf hz with
      | inl h => exact .inl h
      | inr h =>
        obtain ⟨k, hk, e, he, hz⟩ := h
        cases hk with
        | inr hk => exact .inr ⟨k, .inr (List.mem_cons_of_mem _ hk), e, he, hz⟩
        | inl hk =>
          cases List.mem_cons.mp hk with
          | inr hk => exact .inr ⟨k, .inl hk, e, he, hz⟩
          | inl hk =>
            subst hk
            cases norm_mem hd he with
            | inl h => cases h
            | inr h =>
              obtain ⟨o, ho, rfl⟩ := List.mem_map.mp h
              cases Form.subst_mem hz with
              | inl h => exact .inr ⟨d, .inr (List.mem_cons_self _ _), o, ho, h⟩
              | inr h => exact .inl h
    · cases elimAll_vars hc hf hz with
      | inl h => exact .inl h
      | inr h =>
        obtain ⟨k, hk, r⟩ := h
        exact .inr ⟨k, hk.imp_right (List.mem_cons_of_mem _), r⟩

/-! ### Counting -/

/-- One value of `x` makes `g` true, and then `R` is `R'`, which does not have `x`. -/
theorem count_elim {g : Form} {x : Nat} {V : List Nat} {h h' : Assign → Bool} (hx : x ∉ V)
    (once : occurs x g.vars = 1) (same : ∀ σ, g.eval σ = true → h σ = h' σ)
    (indep : ∀ σ b, h' (upd σ x b) = h' σ) (σ : Assign) :
    count (x :: V) (fun σ => g.eval σ && h σ) σ = count V h' σ := by
  have flips : ∀ τ, g.eval (upd τ x true) = !g.eval (upd τ x false) := fun τ => by
    unfold Form.eval; rw [parity_upd_once once]
    cases parity (upd τ x false) g.vars <;> cases g.flip <;> rfl
  show count V _ (upd σ x true) + count V _ (upd σ x false) = _
  rw [count_upd σ hx, count_upd σ hx, ← count_or]
  · congr 1
    funext τ
    have st := same (upd τ x true)
    have sf := same (upd τ x false)
    rw [indep] at st sf
    have ft := flips τ
    cases ht : g.eval (upd τ x true) <;> cases hf : g.eval (upd τ x false) <;> simp_all
  · intro τ
    have ft := flips τ
    cases ht : g.eval (upd τ x true) <;> cases hf : g.eval (upd τ x false) <;> simp_all

theorem evalAll_fails (R : List Con) (σ : Assign) : ∀ c : Con,
    evalAll (c.map (fun f => [f.not]) ++ R) σ = (!c.eval σ && evalAll R σ)
  | [] => by simp [Con.eval]
  | f :: c => by
    show (Con.eval [f.not] σ && evalAll (c.map _ ++ R) σ) = (!(f.eval σ || Con.eval c σ) && evalAll R σ)
    rw [evalAll_fails R σ c]
    simp only [Con.eval, List.any_cons, List.any_nil, Form.eval_not]
    cases f.eval σ <;> simp

theorem Tree.run_ok : ∀ {t : Tree} {V : List Nat} {R : List Con} {k : Nat}, t.run V R = some k →
    Fresh V → Over V R → ∀ σ, count V (evalAll R) σ = k
  | .done, V, R, k, h, _, _, σ => by
    unfold Tree.run at h
    split at h
    · rename_i e; cases h; subst e; exact count_const_true V σ
    · cases h
  | .zero, V, R, k, h, _, _, σ => by
    unfold Tree.run at h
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
    unfold Tree.run at h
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
        have ih := Tree.run_ok h (hf.filter _) (fun c hc f hf v hv => by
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
    unfold Tree.run at h
    split at h
    · rename_i hv
      have hv : ∀ v ∈ f.vars, v ∈ V := fun v m => by simpa using List.all_eq_true.mp hv v m
      split at h
      · rename_i a b ha hb
        cases h
        have hy := Tree.run_ok ha hf (fun c hc g hg v m => by
          cases List.mem_cons.mp hc with
          | inl e => subst e; cases List.mem_singleton.mp hg; exact hv v m
          | inr hc => exact ho c hc g hg v m) σ
        have hn := Tree.run_ok hb hf (fun c hc g hg v m => by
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
    unfold Tree.run at h
    split at h
    · rename_i c hc
      simp only at h
      split at h
      · rename_i a b ha hb
        cases h
        have ho' : Over V (R.eraseIdx i) := fun d hd => ho d (mem_erase hd)
        have hw := Tree.run_ok ha hf ho' σ
        have hn := Tree.run_ok hb hf (fun d hd g hg v m => by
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
    unfold Tree.run at h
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
        have h1 := Tree.run_ok ha (hf.filter _) o1
        have h2 := Tree.run_ok hb (hf.filter _) o2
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

/-! ### Tests -/

private def xor3 : List Con := [[⟨[1, 2, 3], false⟩]]
private def ors : List Con := [[⟨[1], false⟩, ⟨[2], false⟩], [⟨[3], false⟩, ⟨[4], true⟩]]

#guard Tree.run (.elim 1 0 .done) [1, 2, 3] xor3 = some 4
#guard Tree.run (.elim 4 0 .done) [1, 2, 3, 4] xor3 = none
#guard Tree.run .done [1, 2, 3] xor3 = none
#guard Tree.run .zero [1, 2, 3] xor3 = none
#guard Tree.run .zero [1] [[]] = some 0
-- x1 + x2 = 1 and x1 + x2 = 0
#guard Tree.run (.elim 1 0 .zero) [1, 2] [[⟨[1, 2], false⟩], [⟨[1, 2], true⟩]] = some 0
#guard Tree.run (.elim 1 0 (.elim 2 0 .done)) [1, 2] [[⟨[1, 2], false⟩], [⟨[1, 2], false⟩]] = none
-- x1 or x2: all minus both false
#guard Tree.run (.sub 0 .done (.elim 1 0 (.elim 2 0 .done))) [1, 2] (ors.take 1) = some 3
#guard Tree.run (.parts [1, 2] (.sub 0 .done (.elim 1 0 (.elim 2 0 .done)))
  (.sub 0 .done (.elim 3 0 (.elim 4 0 .done)))) [1, 2, 3, 4] ors = some 9
#guard Tree.run (.parts [1] .done .done) [1, 2, 3, 4] ors = none
#guard Tree.run (.split ⟨[1], false⟩ (.elim 1 0 .done) (.elim 1 0 (.elim 2 0 .done))) [1, 2] (ors.take 1) = some 3
#guard Tree.run (.split ⟨[5], false⟩ .done .done) [1, 2] [] = none

end Certify
