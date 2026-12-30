-- SPDX-License-Identifier: MIT

/-
Circuits whose ORs may also differ on variables `O` that the projection `P` determines. The structure is checked for
`O`, that no model is missing for `P`. The main theorem is `checkExt_ok`.
-/
import Certify.Check
import Certify.Indep

namespace Certify
open Hide (vars mem_vars)
open Arjun (Det Sub)

/-- `g` is `f` without the literals outside of `Q`, whatever its ORs differ on. -/
structure Exact (Q : Nat → Bool) (f g : Assign → Bool) (V : List Nat) : Prop where
  dep : DepOn f V
  mono : ∀ σ, f σ = true → g σ = true
  wit : ∀ σ, g σ = true → ∃ τ, (∀ v, v ∉ V ∨ Q v = true → τ v = σ v) ∧ f τ = true

namespace Exact
variable {Q : Nat → Bool}

theorem of_projects {f g V c} (h : Projects Q f g V c) (m : ∀ σ, f σ = true → g σ = true) : Exact Q f g V := ⟨h.dep, m, h.wit⟩

theorem lit (l : Lit) : Exact Q l.eval (fun σ => if Q l.var then l.eval σ else true) [l.var] :=
  of_projects (Projects.lit l) fun σ e => by cases Q l.var <;> simp [e]

theorem perm {f g V W} (h : Exact Q f g V) (p : Perm V W) : Exact Q f g W where
  dep σ τ e := h.dep σ τ (fun v hv => e v ((p.mem v).mp hv))
  mono := h.mono
  wit σ e := by
    obtain ⟨τ, ht, hf⟩ := h.wit σ e
    exact ⟨τ, fun v hv => ht v (hv.imp_left fun hn hm => hn ((p.mem v).mp hm)), hf⟩

theorem and {f g f' g' V W} (h : Exact Q f g V) (h' : Exact Q f' g' W) (hd : ∀ v ∈ V, v ∉ W) :
    Exact Q (fun σ => f σ && f' σ) (fun σ => g σ && g' σ) (V ++ W) where
  dep σ τ e := by
    show (f σ && f' σ) = (f τ && f' τ)
    rw [h.dep σ τ (fun v hv => e v (List.mem_append_of_mem_left _ hv)),
      h'.dep σ τ (fun v hv => e v (List.mem_append_of_mem_right _ hv))]
  mono σ e := by
    simp only [Bool.and_eq_true] at e ⊢
    exact ⟨h.mono σ e.1, h'.mono σ e.2⟩
  wit σ e := by
    simp only [Bool.and_eq_true] at e
    obtain ⟨τ, ht, hf⟩ := h.wit σ e.1
    obtain ⟨ρ, hr, hf'⟩ := h'.wit σ e.2
    refine ⟨fun v => if v ∈ V then τ v else ρ v, fun v hv => ?_, ?_⟩
    · by_cases hm : v ∈ V
      · simp only [if_pos hm]; exact ht v (hv.imp_left fun hn hm => hn (List.mem_append_of_mem_left _ hm))
      · simp only [if_neg hm]; exact hr v (hv.imp_left fun hn hm => hn (List.mem_append_of_mem_right _ hm))
    · simp only [Bool.and_eq_true]
      exact ⟨by rw [h.dep _ τ fun v hv => if_pos hv]; exact hf,
        by rw [h'.dep _ ρ fun v hv => if_neg fun hm => hd v hm hv]; exact hf'⟩

theorem or {f g f' g' V W U} (h : Exact Q f g V) (h' : Exact Q f' g' W) (h1 : ∀ v ∈ V, v ∈ U) (h2 : ∀ v ∈ W, v ∈ U) :
    Exact Q (fun σ => f σ || f' σ) (fun σ => g σ || g' σ) U where
  dep σ τ e := by
    show (f σ || f' σ) = (f τ || f' τ)
    rw [h.dep σ τ (fun v hv => e v (h1 v hv)), h'.dep σ τ (fun v hv => e v (h2 v hv))]
  mono σ e := by
    simp only [Bool.or_eq_true] at e ⊢
    exact e.imp (h.mono σ) (h'.mono σ)
  wit σ e := by
    simp only [Bool.or_eq_true] at e
    cases e with
    | inl e =>
      obtain ⟨τ, ht, hf⟩ := h.wit σ e
      exact ⟨τ, fun v hv => ht v (hv.imp_left fun hn hm => hn (h1 v hm)), by simp [hf]⟩
    | inr e =>
      obtain ⟨τ, ht, hf⟩ := h'.wit σ e
      exact ⟨τ, fun v hv => ht v (hv.imp_left fun hn hm => hn (h2 v hm)), by simp [hf]⟩

end Exact

def InfosExact (Q : Nat → Bool) (S T : Sem) (infos : Array Stored) : Prop :=
  ∀ i s, infos[i]? = some s → Exact Q (S i) (T i) s.info.1

section
variable {O Q : Nat → Bool} {S T : Sem} {infos : Array Stored}

theorem checkItem_exact (h : InfosExact Q S T infos) {x : Item} {p : Info} (e : checkItem O infos x = some p) :
    Exact Q (fun σ => x.eval S σ) (fun σ => (dropItem Q x).eval T σ) p.1 := by
  cases x with
  | lit l =>
    cases e
    have : (fun σ => (dropItem Q (.lit l)).eval T σ) = fun σ => if Q l.var then l.eval σ else true := by
      funext σ; cases hp : Q l.var <;> simp [dropItem, hp, Item.eval]
    rw [this]; exact Exact.lit l
  | free v => cases e; exact Exact.of_projects (Projects.free v) fun _ e => e
  | node i => obtain ⟨s, hs, rfl⟩ := Option.map_eq_some'.mp e; exact h i s hs

theorem gather_exact (h : InfosExact Q S T infos) : ∀ {a : Arc} {vs ws : List (List Nat)} {c d : Nat} {f g : Assign → Bool},
    Exact Q f g vs.join → gather O infos a vs c = some (ws, d) → Distinct ws.join →
      Exact Q (fun σ => f σ && Arc.eval S σ a) (fun σ => g σ && Arc.eval T σ (dropArc Q a)) ws.join
  | [], _, _, _, _, f, g, hf, e, _ => by
    cases e
    have h1 : (fun σ => f σ && Arc.eval S σ []) = f := by funext σ; simp [Arc.eval]
    have h2 : (fun σ => g σ && Arc.eval T σ (dropArc Q [])) = g := by funext σ; simp [Arc.eval, dropArc]
    rw [h1, h2]; exact hf
  | x :: a, vs, ws, c, d, f, g, hf, e, hd => by
    unfold gather at e
    split at e
    · rename_i v k hx
      have := gather_exact (vs := v :: vs) h ((checkItem_exact h hx).and hf (gather_distinct e hd).disjoint) e hd
      have h1 : (fun σ => f σ && Arc.eval S σ (x :: a)) = fun σ => (x.eval S σ && f σ) && Arc.eval S σ a := by
        funext σ
        show (f σ && (x.eval S σ && Arc.eval S σ a)) = _
        cases f σ <;> cases x.eval S σ <;> rfl
      have h2 : (fun σ => g σ && Arc.eval T σ (dropArc Q (x :: a))) =
          fun σ => ((dropItem Q x).eval T σ && g σ) && Arc.eval T σ (dropArc Q a) := by
        funext σ
        show (g σ && ((dropItem Q x).eval T σ && Arc.eval T σ (dropArc Q a))) = _
        cases g σ <;> cases (dropItem Q x).eval T σ <;> rfl
      rw [h1, h2]; exact this
    · cases e

theorem checkArc_exact (h : InfosExact Q S T infos) {a : Arc} {p : Info} (e : checkArc O infos a = some p) :
    Exact Q (fun σ => Arc.eval S σ a) (fun σ => Arc.eval T σ (dropArc Q a)) p.1 := by
  unfold checkArc at e
  split at e
  · cases e
  · rename_i vs c hg
    simp only at e
    split at e
    · rename_i hasc
      cases e
      have hp := (runs_perm [] vs).trans (mergeAll_perm (runs [] vs).length _)
      have := gather_exact h (Exact.of_projects Projects.true_ fun _ e => e) hg ((ascending_distinct hasc).perm hp)
      simp only [Bool.true_and] at this
      exact this.perm hp
    · cases e

theorem checkNode_exact (h : InfosExact Q S T infos) : ∀ {n : Node} {p : Info}, checkNode O infos n = some p →
    Exact Q (fun σ => Node.eval S σ n) (fun σ => Node.eval T σ (dropNode Q n)) p.1
  | [], p, e => by cases e
  | [a], p, e => by
    have h1 : (fun σ => Node.eval S σ [a]) = fun σ => Arc.eval S σ a := by funext σ; simp [Node.eval]
    have h2 : (fun σ => Node.eval T σ (dropNode Q [a])) = fun σ => Arc.eval T σ (dropArc Q a) := by
      funext σ; simp [Node.eval, dropNode]
    rw [h1, h2]; exact checkArc_exact h e
  | a :: b :: n, p, e => by
    unfold checkNode at e
    split at e
    · rename_i v c w d ha hn
      split at e
      · rename_i u hu
        split at e
        · cases e
          obtain ⟨_, _, h1, h2⟩ := joinVars_ok hu
          exact (checkArc_exact h ha).or (checkNode_exact h hn) h1 h2
        · cases e
      · cases e
    · cases e

end

theorem checkNodes_exact {O Q} : ∀ {ns : List Node} {S T : Sem} {infos r : Array Stored}, InfosExact Q S T infos →
    checkNodes O ns infos = some r → InfosExact Q (semFrom ns infos.size S) (semFrom (ns.map (dropNode Q)) infos.size T) r
  | [], _, _, _, _, h, e => by cases e; exact h
  | n :: ns, S, T, infos, r, h, e => by
    unfold checkNodes at e
    split at e
    · rename_i p hp
      have := checkNodes_exact (Q := Q) (S := S.set infos.size fun σ => Node.eval S σ n)
        (T := T.set infos.size fun σ => Node.eval T σ (dropNode Q n)) ?_ e
      · rw [Array.size_push] at this; exact this
      · intro i q hq
        rw [Array.get?_push] at hq
        by_cases hi : i = infos.size
        · rw [if_pos hi] at hq
          cases hq
          simp only [Sem.set, if_pos hi, Info.store_info]
          exact checkNode_exact h hp
        · rw [if_neg hi] at hq
          simp only [Sem.set, if_neg hi]
          exact h i q hq
    · cases e

theorem checkReverse_exact {n O F ns root c H} (h : checkReverse n O F ns root H = some c) (Q : Nat → Bool) :
    ∃ V, Exact Q (sem ns root) (projSem Q ns root) V := by
  unfold checkReverse at h
  split at h
  · cases h
  · rename_i infos hi
    split at h
    · cases h
    · rename_i v d hr
      obtain ⟨s, hs, _⟩ := Option.map_eq_some'.mp hr
      exact ⟨_, checkNodes_exact (S := fun _ _ => false) (T := fun _ _ => false) (infos := #[])
        (fun i p e => absurd (lt_of_get e) (Nat.not_lt_zero i)) hi root s hs⟩

theorem checkExt_ok {n P O F nodes root proof c H} (h : checkExt n P O F nodes root proof H = some c)
    (d : Det n F P O) :
    projCount n O F = c ∧ ∀ σ, projSem O nodes.data root σ = existsOver ((vars n).filter (!O ·)) F.eval σ := by
  have fwd := checkExt_forward h
  obtain ⟨hrev, _⟩ := checkExt_parts h
  have fwdO : ∀ σ, F.eval σ = true → projSem O nodes.data root σ = true := by
    intro σ e
    obtain ⟨_, eP⟩ := checkReverse_exact hrev P
    obtain ⟨_, eO⟩ := checkReverse_exact hrev O
    obtain ⟨τ, a, ht⟩ := eP.wit σ (fwd σ e)
    have agree := d σ τ e (checkReverse_implies hrev τ ht) fun v _ p => (a v (.inr p)).symm
    obtain ⟨V, hp, _, hr⟩ := checkReverse_projects hrev
    rw [hp.cnt.dep σ τ fun v m => agree v (hr v (List.mem_filter.mp m).1) (List.mem_filter.mp m).2]
    exact eO.mono τ ht
  exact ⟨checkReverse_eq hrev fwdO, fun σ => (checkReverse_exists hrev fwdO σ).symm⟩

end Certify
