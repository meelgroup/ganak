-- SPDX-License-Identifier: MIT

/-
Weighted counting on a circuit that is already checked: `weigh` goes over its nodes once more. The main theorem is
`checkReverse_weight`. For the CNF that the circuit was made from, see `Arjun.Compiled.weight`.
-/
import Certify.Reverse
import Certify.Indep

namespace Certify

namespace Gauss
theorem add_re (a b : Gauss) : (a + b).re = a.re + b.re := rfl
theorem add_im (a b : Gauss) : (a + b).im = a.im + b.im := rfl
theorem mul_re (a b : Gauss) : (a * b).re = a.re * b.re - a.im * b.im := rfl
theorem mul_im (a b : Gauss) : (a * b).im = a.re * b.im + a.im * b.re := rfl
theorem ext' {a b : Gauss} (h : a.re = b.re) (g : a.im = b.im) : a = b := by
  cases a; cases b; cases h; cases g; rfl

theorem add_comm (a b : Gauss) : a + b = b + a := ext' (Int.add_comm _ _) (Int.add_comm _ _)
theorem add_assoc (a b c : Gauss) : a + b + c = a + (b + c) := ext' (Int.add_assoc _ _ _) (Int.add_assoc _ _ _)
theorem zero_add (a : Gauss) : zero + a = a := ext' (Int.zero_add _) (Int.zero_add _)
theorem add_zero (a : Gauss) : a + zero = a := ext' (Int.add_zero _) (Int.add_zero _)
theorem mul_comm (a b : Gauss) : a * b = b * a := by
  apply ext' <;> simp only [mul_re, mul_im, Int.mul_comm b.re, Int.mul_comm b.im] <;> omega
theorem one_mul (a : Gauss) : one * a = a := by
  apply ext' <;> simp [mul_re, mul_im, one]
theorem zero_mul (a : Gauss) : zero * a = zero := by
  apply ext' <;> simp [mul_re, mul_im, zero]
theorem mul_zero (a : Gauss) : a * zero = zero := by rw [mul_comm, zero_mul]
theorem mul_add (a b c : Gauss) : a * (b + c) = a * b + a * c := by
  apply ext' <;> simp only [mul_re, mul_im, add_re, add_im, Int.mul_add] <;> omega
theorem add_mul (a b c : Gauss) : (a + b) * c = a * c + b * c := by
  rw [mul_comm, mul_add, mul_comm c, mul_comm c]
theorem mul_assoc (a b c : Gauss) : a * b * c = a * (b * c) := by
  apply ext' <;> simp only [mul_re, mul_im, Int.mul_add, Int.mul_sub, Int.add_mul, Int.sub_mul, Int.mul_assoc] <;> omega
theorem mul_left_comm (a b c : Gauss) : a * (b * c) = b * (a * c) := by
  rw [← mul_assoc, mul_comm a, mul_assoc]
theorem add4 (a b c d : Gauss) : a + b + (c + d) = a + c + (b + d) := by
  rw [add_assoc, add_assoc, ← add_assoc b, add_comm b, add_assoc c]
end Gauss

section
variable {w : Weights}
open Gauss

theorem wcount_irrel {f : Assign → Bool} {U : List Nat} (h : DepOn f U) :
    ∀ (V : List Nat) (σ τ : Assign), (∀ v ∈ U, v ∉ V → σ v = τ v) → wcount w V f σ = wcount w V f τ
  | [], σ, τ, e => by
    simp only [wcount]
    rw [h σ τ (fun v hv => e v hv (List.not_mem_nil v))]
  | x :: V, σ, τ, e => by
    simp only [wcount]
    have step : ∀ b, wcount w V f (upd σ x b) = wcount w V f (upd τ x b) := fun b =>
      wcount_irrel h V _ _ (fun v hv hn => by
        by_cases hvw : v = x
        · simp [upd, hvw]
        · simp only [upd, hvw, if_false]
          exact e v hv (by simp [hvw, hn]))
    rw [step, step]

theorem wcount_perm {V W : List Nat} (p : Perm V W) (f : Assign → Bool) : ∀ σ, wcount w V f σ = wcount w W f σ := by
  induction p with
  | nil => intro σ; rfl
  | cons x _ ih => intro σ; simp only [wcount, ih]
  | swap x y l =>
    intro σ
    by_cases h : x = y
    · subst h; rfl
    · simp only [wcount]
      rw [upd_comm σ h true true, upd_comm σ h true false, upd_comm σ h false true, upd_comm σ h false false]
      simp only [mul_add]
      rw [add4, mul_left_comm (w y true) (w x true), mul_left_comm (w y false) (w x true),
        mul_left_comm (w y true) (w x false), mul_left_comm (w y false) (w x false)]
  | trans _ _ ih1 ih2 => intro σ; rw [ih1, ih2]

theorem wcount_or {f g : Assign → Bool} (h : ∀ σ, (f σ && g σ) = false) : ∀ (V : List Nat) (σ : Assign),
    wcount w V (fun σ => f σ || g σ) σ = wcount w V f σ + wcount w V g σ
  | [], σ => by
    have := h σ
    simp only [wcount]
    cases hf : f σ <;> cases hg : g σ <;> simp_all [ofBool, zero_add, add_zero]
  | v :: V, σ => by
    simp only [wcount, wcount_or h V, mul_add]
    exact add4 _ _ _ _

theorem wcount_guard {f g : Assign → Bool} {V : List Nat} (hf : DepOn f V) : ∀ (W : List Nat) (σ : Assign), (∀ x ∈ W, x ∉ V) →
    wcount w W (fun σ => f σ && g σ) σ = if f σ then wcount w W g σ else zero
  | [], σ, _ => by
    simp only [wcount]
    cases hf : f σ <;> cases hg : g σ <;> simp [ofBool]
  | x :: W, σ, hd => by
    have hx : x ∉ V := hd x (List.mem_cons_self _ _)
    have hW : ∀ y ∈ W, y ∉ V := fun y hy => hd y (List.mem_cons_of_mem _ hy)
    simp only [wcount]
    rw [wcount_guard hf W _ hW, wcount_guard hf W _ hW, hf.upd hx, hf.upd hx]
    cases f σ <;> simp [mul_zero, zero_add]

theorem wcount_and {f g : Assign → Bool} {W : List Nat} (hg : DepOn g W) :
    ∀ (V U : List Nat) (σ : Assign), DepOn f U → (∀ x ∈ W, x ∉ U) → (∀ v ∈ V, v ∉ W) →
      wcount w (V ++ W) (fun σ => f σ && g σ) σ = wcount w V f σ * wcount w W g σ
  | [], U, σ, hf, h1, _ => by
    simp only [List.nil_append, wcount]
    rw [wcount_guard hf W σ h1]
    cases hf : f σ <;> simp [ofBool, one_mul, zero_mul]
  | v :: V, U, σ, hf, h1, h2 => by
    have hV : ∀ x ∈ V, x ∉ W := fun x hx => h2 x (List.mem_cons_of_mem _ hx)
    have same : ∀ b, wcount w W g (upd σ v b) = wcount w W g σ := fun b =>
      wcount_irrel hg W _ _ (fun x hx hn => absurd hx hn)
    show w v true * wcount w (V ++ W) _ (upd σ v true) + w v false * wcount w (V ++ W) _ (upd σ v false) = _
    simp only [wcount]
    rw [wcount_and hg V U _ hf h1 hV, wcount_and hg V U _ hf h1 hV, same, same, add_mul, mul_assoc, mul_assoc]

theorem wcount_congr {w' : Weights} {f : Assign → Bool} : ∀ {V : List Nat} {σ : Assign}, (∀ v ∈ V, w v = w' v) →
    wcount w V f σ = wcount w' V f σ
  | [], _, _ => rfl
  | v :: V, σ, h => by
    simp only [wcount, h v (List.mem_cons_self _ _), wcount_congr fun x hx => h x (List.mem_cons_of_mem _ hx)]

theorem wcount_zero {f : Assign → Bool} : ∀ {V : List Nat} {σ : Assign}, count V f σ = 0 → wcount w V f σ = zero
  | [], σ, h => by
    unfold count at h
    unfold wcount
    cases e : f σ
    · rfl
    · rw [e] at h; cases h
  | v :: V, σ, h => by
    unfold count at h
    unfold wcount
    rw [wcount_zero (V := V) (by omega), wcount_zero (V := V) (by omega), mul_zero, mul_zero, zero_add]

theorem projWeight_zero {n P F} (h : projCount n P F = 0) : projWeight n P w F = zero := wcount_zero h

/-! ### The pass over the circuit -/

def weighItem (w : Weights) (P : Nat → Bool) (vals : Array Gauss) : Item → Gauss
  | .lit l => if P l.var then w l.var l.pos else .one
  | .free v => if P v then w v true + w v false else .one
  | .node i => vals.getD i .zero

def weighArc (w : Weights) (P : Nat → Bool) (vals : Array Gauss) : Arc → Gauss → Gauss
  | [], c => c
  | x :: a, c => weighArc w P vals a (weighItem w P vals x * c)

def weighNode (w : Weights) (P : Nat → Bool) (vals : Array Gauss) : Node → Gauss
  | [] => .zero
  | a :: n => weighArc w P vals a .one + weighNode w P vals n

def weighNodes (w : Weights) (P : Nat → Bool) : List Node → Array Gauss → Array Gauss
  | [], vals => vals
  | n :: ns, vals => weighNodes w P ns (vals.push (weighNode w P vals n))

def weigh (w : Weights) (P : Nat → Bool) (ns : List Node) (root : Nat) : Gauss := (weighNodes w P ns #[]).getD root .zero

/-- `T`: what the nodes compute without projected-out literals, `vals`: their weighted counts. -/
structure ValsOk (w : Weights) (P : Nat → Bool) (T : Sem) (infos : Array Stored) (vals : Array Gauss) : Prop where
  size : vals.size = infos.size
  val : ∀ i s, infos[i]? = some s → ∀ σ, wcount w (s.info.1.filter P) (T i) σ = vals.getD i zero

variable {P : Nat → Bool} {S T : Sem} {infos : Array Stored} {vals : Array Gauss}

theorem weighItem_ok (h : ValsOk w P T infos vals) {x : Item} {p : Info} (e : checkItem P infos x = some p) (σ : Assign) :
    wcount w (p.1.filter P) (fun σ => (dropItem P x).eval T σ) σ = weighItem w P vals x := by
  cases x with
  | lit l =>
    cases e
    cases hp : P l.var
    · simp [List.filter, hp, wcount, ofBool, dropItem, Item.eval, weighItem]
    · cases hl : l.pos <;>
        simp [List.filter, hp, wcount, ofBool, dropItem, Item.eval, weighItem, Lit.eval, upd, hl, mul_zero, mul_comm _ one, one_mul, zero_add, add_zero]
  | free v =>
    cases e
    cases hp : P v <;>
      simp [List.filter, hp, wcount, ofBool, dropItem, Item.eval, weighItem, mul_comm _ one, one_mul]
  | node i => obtain ⟨s, hs, rfl⟩ := Option.map_eq_some'.mp e; exact h.val i s hs σ

theorem weighArc_ok (h : InfosOk P S T infos) (hw : ValsOk w P T infos vals) : ∀ {a : Arc} {vs ws : List (List Nat)} {c d : Nat}
    {f g : Assign → Bool} {k : Gauss}, Projects P f g vs.join c → (∀ σ, wcount w (vs.join.filter P) g σ = k) →
      gather P infos a vs c = some (ws, d) → Distinct ws.join →
      ∀ σ, wcount w (ws.join.filter P) (fun σ => g σ && Arc.eval T σ (dropArc P a)) σ = weighArc w P vals a k
  | [], _, _, _, _, f, g, _, _, hk, e, _ => by
    cases e
    have h2 : (fun σ => g σ && Arc.eval T σ (dropArc P [])) = g := by funext σ; simp [Arc.eval, dropArc]
    rw [h2]; exact hk
  | x :: a, vs, ws, c, d, f, g, k, hf, hk, e, hd => by
    unfold gather at e
    split at e
    · rename_i v j hx
      have dis := (gather_distinct e hd).disjoint
      have ok := checkItem_ok h hx
      have := weighArc_ok h hw (vs := v :: vs) (k := weighItem w P vals x * k) (ok.and hf dis) (fun σ => by
        show wcount w ((v ++ vs.join).filter P) _ σ = _
        rw [List.filter_append, wcount_and hf.cnt.dep _ _ σ ok.cnt.dep
          (fun y hy hy' => dis y (List.mem_filter.mp hy').1 (List.mem_filter.mp hy).1)
          (fun y hy hy' => dis y (List.mem_filter.mp hy).1 (List.mem_filter.mp hy').1), hk σ, weighItem_ok hw hx σ]) e hd
      have h2 : (fun σ => g σ && Arc.eval T σ (dropArc P (x :: a))) =
          fun σ => ((dropItem P x).eval T σ && g σ) && Arc.eval T σ (dropArc P a) := by
        funext σ
        show (g σ && ((dropItem P x).eval T σ && Arc.eval T σ (dropArc P a))) = _
        cases g σ <;> cases (dropItem P x).eval T σ <;> rfl
      rw [h2]; exact this
    · cases e

theorem checkArc_weight (h : InfosOk P S T infos) (hw : ValsOk w P T infos vals) {a : Arc} {p : Info}
    (e : checkArc P infos a = some p) (σ : Assign) :
    wcount w (p.1.filter P) (fun σ => Arc.eval T σ (dropArc P a)) σ = weighArc w P vals a one := by
  unfold checkArc at e
  split at e
  · cases e
  · rename_i vs c hg
    simp only at e
    split at e
    · rename_i hasc
      cases e
      have hp := (runs_perm [] vs).trans (mergeAll_perm (runs [] vs).length _)
      have := weighArc_ok h hw (vs := []) Projects.true_ (k := one) (fun _ => rfl) hg ((ascending_distinct hasc).perm hp) σ
      simp only [Bool.true_and] at this
      rw [← this]
      exact (wcount_perm (hp.filter P) _ σ).symm
    · cases e

theorem checkNode_weight (h : InfosOk P S T infos) (hw : ValsOk w P T infos vals) : ∀ {n : Node} {p : Info},
    checkNode P infos n = some p → ∀ σ, wcount w (p.1.filter P) (fun σ => Node.eval T σ (dropNode P n)) σ = weighNode w P vals n
  | [], p, e => by cases e
  | [a], p, e => fun σ => by
    have h2 : (fun σ => Node.eval T σ (dropNode P [a])) = fun σ => Arc.eval T σ (dropArc P a) := by
      funext σ; simp [Node.eval, dropNode]
    rw [h2, checkArc_weight h hw e σ]
    exact (add_zero _).symm
  | a :: b :: n, p, e => fun σ => by
    unfold checkNode at e
    split at e
    · rename_i v c x d ha hn
      split at e
      · rename_i u hu
        split at e
        · rename_i hx
          cases e
          obtain ⟨hv, hp, _, _⟩ := joinVars_ok hu
          show wcount w (u.filter P) (fun σ => Arc.eval T σ (dropArc P a) || Node.eval T σ (dropNode P (b :: n))) σ = _
          rw [← wcount_perm hp, wcount_or (fun σ => ?_), checkArc_weight h hw ha σ]
          · rw [show v.filter P = x.filter P from hv, checkNode_weight h hw hn σ]; rfl
          · cases hae : Arc.eval T σ (dropArc P a)
            · rfl
            · cases hne : Node.eval T σ (dropNode P (b :: n))
              · rfl
              · obtain ⟨d', hd', hde⟩ := List.any_eq_true.mp hne
                obtain ⟨d, hm, rfl⟩ := List.mem_map.mp hd'
                have := exclusive_ok (T := T) (List.all_eq_true.mp hx d hm) σ
                rw [hae, hde] at this
                cases this
        · cases e
      · cases e
    · cases e

theorem getD_push {α} (a : Array α) (x d : α) (i : Nat) : (a.push x).getD i d = if i = a.size then x else a.getD i d := by
  simp only [Array.getD_eq_get?, Array.get?_push]
  split <;> rfl

theorem weighNodes_ok : ∀ {ns : List Node} {S T : Sem} {infos r : Array Stored} {vals : Array Gauss}, InfosOk P S T infos →
    ValsOk w P T infos vals → checkNodes P ns infos = some r →
      ValsOk w P (semFrom (ns.map (dropNode P)) infos.size T) r (weighNodes w P ns vals)
  | [], _, _, _, _, _, _, hw, e => by cases e; exact hw
  | n :: ns, S, T, infos, r, vals, h, hw, e => by
    have full := e
    unfold checkNodes at e
    split at e
    · rename_i p hp
      have ok := checkNodes_ok (ns := [n]) h (r := infos.push (Info.store p)) (by simp only [checkNodes, hp])
      have := weighNodes_ok (S := S.set infos.size fun σ => Node.eval S σ n)
        (T := T.set infos.size fun σ => Node.eval T σ (dropNode P n)) (vals := vals.push (weighNode w P vals n)) ok ?_ e
      · rw [Array.size_push] at this; exact this
      · refine ⟨by rw [Array.size_push, Array.size_push, hw.size], fun i q hq σ => ?_⟩
        rw [Array.get?_push] at hq
        rw [getD_push, hw.size]
        by_cases hi : i = infos.size
        · rw [if_pos hi] at hq
          cases hq
          simp only [Sem.set, if_pos hi, Info.store_info]
          exact checkNode_weight h hw hp σ
        · rw [if_neg hi] at hq
          simp only [Sem.set, if_neg hi]
          exact hw.val i q hq σ
    · cases e

/-- The weighted count of what an accepted circuit computes. -/
theorem checkReverse_weight {n F ns root c H} (h : checkReverse n P F ns root H = some c) (w : Weights) (σ : Assign) :
    wcount w (((List.range n).map (· + 1)).filter P) (projSem P ns root) σ = weigh w P ns root := by
  unfold checkReverse at h
  split at h
  · cases h
  · rename_i infos hi
    split at h
    · cases h
    · rename_i v d hr
      split at h
      · rename_i hc
        obtain ⟨s, hs, hsi⟩ := Option.map_eq_some'.mp hr
        have none : ∀ i (p : Stored), (#[] : Array Stored)[i]? = some p → False := fun i p e =>
          absurd (lt_of_get e) (Nat.not_lt_zero i)
        have := (weighNodes_ok (w := w) (P := P) (S := fun _ _ => false) (T := fun _ _ => false) (infos := #[]) (vals := #[])
          (fun i p e => (none i p e).elim) ⟨rfl, fun i p e => (none i p e).elim⟩ hi).val root s hs σ
        rw [hsi] at this
        rw [← hc.1]; exact this
      · cases h
end

namespace Arjun
open Hide (vars mem_vars)

theorem wcount_upd {w : Weights} {f : Assign → Bool} {x : Nat} {b : Bool} : ∀ {V : List Nat} {σ : Assign}, x ∉ V →
    wcount w V f (upd σ x b) = wcount w V (fun ρ => f (upd ρ x b)) σ
  | [], _, _ => rfl
  | v :: V, σ, h => by
    have hv : x ≠ v := fun e => h (e ▸ List.mem_cons_self _ _)
    have hV : x ∉ V := fun m => h (List.mem_cons_of_mem _ m)
    simp only [wcount, upd_comm σ hv, wcount_upd hV]

theorem projWeight_def (n : Nat) (P : Nat → Bool) (w : Weights) (F : Cnf) :
    projWeight n P w F = wcount w ((vars n).filter P) (existsOver ((vars n).filter (!P ·)) F.eval) (fun _ => false) := rfl

theorem projWeight_congr {n : Nat} {P Q : Nat → Bool} (w : Weights) (F : Cnf) (h : ∀ v ∈ vars n, P v = Q v) :
    projWeight n P w F = projWeight n Q w F := by
  rw [projWeight_def, projWeight_def, List.filter_congr h, List.filter_congr (p := (!P ·)) (q := (!Q ·)) fun v m => congrArg _ (h v m)]

theorem Less.weight {n P Q x} (h : Less n P Q x) {F : Cnf} {w : Weights} (one : ∀ b, w x b = .one)
    (d : ∀ σ τ : Assign, F.eval σ = true → F.eval τ = true → (∀ v ∈ vars n, Q v = true → σ v = τ v) → σ x = τ x) :
    projWeight n P w F = projWeight n Q w F := by
  have hx : x ∉ (vars n).filter Q := fun m => by rw [List.mem_filter, h.after] at m; exact absurd m.2 Bool.false_ne_true
  rw [projWeight_def, wcount_perm (Hide.perm_filter h.after h.before h.same (fresh_vars n) h.mem)]
  simp only [wcount, wcount_upd hx, one, Gauss.one_mul]
  rw [← wcount_or (h.exclusive d), projWeight_def]
  congr 1; funext ρ; exact (h.exists_iff F ρ).symm

theorem Det.projWeight_eq {n : Nat} {F : Cnf} {P Q : Nat → Bool} {w : Weights} (s : Sub n Q P) (d : Det n F Q P)
    (one : ∀ v b, Q v = false → w v b = .one) : projWeight n P w F = projWeight n Q w F := by
  have key : ∀ k, k ≤ n → projWeight n P w F = projWeight n (upTo P Q k) w F := by
    intro k
    induction k with
    | zero => exact fun _ => projWeight_congr w F fun v m => (upTo_zero v m).symm
    | succ k ih =>
      intro hk
      rw [ih (by omega)]
      by_cases h : P (k + 1) = true ∧ Q (k + 1) = false
      · refine (upTo_less (by omega) h.1 h.2).weight (fun b => one _ b h.2) fun σ τ f g a => ?_
        refine d σ τ f g (fun v m q => a v m ?_) _ (mem_vars.mpr ⟨by omega, hk⟩) h.1
        simp [upTo, q, s v m q]
      · exact projWeight_congr w F fun v _ => (upTo_same h v).symm
  rw [key n (Nat.le_refl n)]
  exact projWeight_congr w F (upTo_all s)

/-- Variables outside of the projection have no weight. -/
def inside (P : Nat → Bool) (w : Weights) : Weights := fun v b => if P v then w v b else .one

theorem projWeight_inside (n : Nat) (P : Nat → Bool) (w : Weights) (F : Cnf) :
    projWeight n P (inside P w) F = projWeight n P w F :=
  wcount_congr fun v m => by funext b; unfold inside; rw [if_pos (List.mem_filter.mp m).2]

end Arjun
end Certify
