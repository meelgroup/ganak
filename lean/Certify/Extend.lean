-- SPDX-License-Identifier: MIT

/-
Rule `A` of count proofs: new variables with a definition, `x` is true exactly if all its forms are.
They do not change the count.
-/
import Certify.Define

namespace Certify.Extend

def pos (x : Nat) : Form := ⟨[x], false⟩

def define (x : Nat) (fs : List Form) : List Con := (pos x :: fs.map Form.not) :: fs.map fun f => [(pos x).not, f]

def run : List (Nat × List Form) → List Nat → List Con → Option (List Nat × List Con)
  | [], V, R => some (V, R)
  | (x, fs) :: ds, V, R =>
    if V.contains x = false ∧ (fs.all fun f => f.vars.all V.contains) = true then run ds (x :: V) (define x fs ++ R) else none

theorem pos_eval (x : Nat) (σ : Assign) : (pos x).eval σ = σ x := by
  unfold pos Form.eval; simp [parity]

theorem not_all {p : Form → Bool} : ∀ {fs : List Form}, fs.all p = false → ∃ f ∈ fs, p f = false
  | [], h => by cases h
  | f :: fs, h => by
    cases e : p f with
    | false => exact ⟨f, List.mem_cons_self _ _, e⟩
    | true =>
      rw [List.all_cons, e, Bool.true_and] at h
      obtain ⟨g, m, hg⟩ := not_all h
      exact ⟨g, List.mem_cons_of_mem _ m, hg⟩

theorem define_eval {x : Nat} {σ : Assign} : ∀ {fs : List Form},
    evalAll (define x fs) σ = (σ x == fs.all fun f => f.eval σ) := by
  intro fs
  apply Bool.eq_iff_iff.mpr
  rw [evalAll_iff, beq_iff_eq]
  unfold define
  constructor
  · intro h
    have h1 := h _ (List.mem_cons_self _ _)
    unfold Con.eval at h1
    rw [List.any_cons, pos_eval, Bool.or_eq_true, List.any_eq_true] at h1
    cases hx : σ x with
    | true =>
      refine (List.all_eq_true.mpr fun f m => ?_).symm
      have := h _ (List.mem_cons_of_mem _ (List.mem_map.mpr ⟨f, m, rfl⟩))
      simpa [Con.eval, Form.eval_not, pos_eval, hx] using this
    | false =>
      cases e : fs.all fun f => f.eval σ with
      | false => rfl
      | true =>
        rw [hx] at h1
        cases h1 with
        | inl h => cases h
        | inr h =>
          obtain ⟨g, m, hg⟩ := h
          obtain ⟨f, mf, rfl⟩ := List.mem_map.mp m
          rw [Form.eval_not, List.all_eq_true.mp e f mf] at hg; cases hg
  · intro h c m
    cases List.mem_cons.mp m with
    | inl e =>
      subst e
      unfold Con.eval
      rw [List.any_cons, pos_eval, h]
      cases e : fs.all fun f => f.eval σ with
      | true => rfl
      | false =>
        rw [Bool.false_or, List.any_eq_true]
        obtain ⟨f, mf, hf⟩ := not_all e
        exact ⟨f.not, List.mem_map_of_mem _ mf, by rw [Form.eval_not, hf]; rfl⟩
    | inr m =>
      obtain ⟨f, mf, rfl⟩ := List.mem_map.mp m
      show ((pos x).not.eval σ || (f.eval σ || false)) = true
      rw [Form.eval_not, pos_eval, h]
      cases e : fs.all fun f => f.eval σ with
      | false => rfl
      | true => rw [List.all_eq_true.mp e f mf]; rfl

theorem one_ok {x : Nat} {fs : List Form} {V : List Nat} {R : List Con} (hx : x ∉ V) (hfs : ∀ f ∈ fs, ∀ v ∈ f.vars, v ∈ V)
    (hf : Fresh V) (ho : Over V R) : Define.Keeps V R (x :: V) (define x fs ++ R) := by
  refine ⟨⟨hx, hf⟩, fun c m f mf v hv => ?_, fun σ => ?_⟩
  · have px : ∀ {v}, v ∈ (pos x).vars → v ∈ x :: V := fun h => by
      cases List.mem_singleton.mp h; exact List.mem_cons_self _ _
    cases List.mem_append.mp m with
    | inr m => exact List.mem_cons_of_mem _ (ho c m f mf v hv)
    | inl m =>
      cases List.mem_cons.mp m with
      | inl e =>
        subst e
        cases List.mem_cons.mp mf with
        | inl e => subst e; exact px hv
        | inr mf =>
          obtain ⟨g, mg, rfl⟩ := List.mem_map.mp mf
          exact List.mem_cons_of_mem _ (hfs g mg v hv)
      | inr m =>
        obtain ⟨g, mg, rfl⟩ := List.mem_map.mp m
        cases List.mem_cons.mp mf with
        | inl e => subst e; exact px hv
        | inr mf => cases List.mem_singleton.mp mf; exact List.mem_cons_of_mem _ (hfs _ mg v hv)
  · refine (Define.count_one hx (fun τ => ?_) σ).symm
    have hR : ∀ b, evalAll R (upd τ x b) = evalAll R τ := fun b =>
      Define.evalAll_upd (fun c hc f hf v hv e => hx (by rw [← e]; exact ho c hc f hf v hv)) τ b
    have hF : ∀ b, (fs.all fun f => f.eval (upd τ x b)) = fs.all fun f => f.eval τ := fun b => by
      apply Bool.eq_iff_iff.mpr
      rw [List.all_eq_true, List.all_eq_true]
      have : ∀ f ∈ fs, f.eval (upd τ x b) = f.eval τ := fun f m => by
        unfold Form.eval; rw [parity_upd_other fun h => hx (hfs f m x h)]
      exact ⟨fun h f m => (this f m) ▸ h f m, fun h f m => (this f m).symm ▸ h f m⟩
    rw [evalAll_append, evalAll_append, define_eval, define_eval, hR, hR, hF, hF]
    have : ∀ b, upd τ x b x = b := fun b => if_pos rfl
    rw [this, this]
    cases (fs.all fun f => f.eval τ) <;> cases evalAll R τ <;> rfl

theorem run_ok : ∀ {ds : List (Nat × List Form)} {V V' : List Nat} {R R' : List Con}, run ds V R = some (V', R') →
    Fresh V → Over V R → Define.Keeps V R V' R'
  | [], _, _, _, _, h, hf, ho => by cases h; exact ⟨hf, ho, fun _ => rfl⟩
  | (x, fs) :: ds, V, V', R, R', h, hf, ho => by
    unfold run at h
    split at h
    · rename_i hc
      have hx : x ∉ V := fun m => by have := hc.1; simp [m] at this
      have k := one_ok hx (fun f m v hv => by simpa using List.all_eq_true.mp (List.all_eq_true.mp hc.2 f m) v hv) hf ho
      have r := run_ok h k.1 k.2.1
      exact ⟨r.1, r.2.1, fun σ => (k.2.2 σ).trans (r.2.2 σ)⟩
    · cases h

#guard run [(3, [⟨[1], false⟩, ⟨[2], true⟩])] [1, 2] [] ==
  some ([3, 1, 2], [[⟨[3], false⟩, ⟨[1], true⟩, ⟨[2], false⟩], [⟨[3], true⟩, ⟨[1], false⟩], [⟨[3], true⟩, ⟨[2], true⟩]])
#guard run [(2, [⟨[1], false⟩])] [1, 2] [] == none
#guard run [(3, [⟨[4], false⟩])] [1, 2] [] == none

end Certify.Extend
