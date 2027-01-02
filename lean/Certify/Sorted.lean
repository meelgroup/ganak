-- SPDX-License-Identifier: MIT

/-
Ascending lists of variables: what `checkArc` and `joinVars` make of them. For `Words.lean`, which does the same with bits.
-/
import Certify.Circuit

namespace Certify

/-- As `ascending`, but numbers can be there several times. -/
inductive Sorted : List Nat → Prop
  | nil : Sorted []
  | cons {x : Nat} {l : List Nat} : (∀ y ∈ l, x ≤ y) → Sorted l → Sorted (x :: l)

theorem ascending_cons {x : Nat} {l : List Nat} (h : ∀ y ∈ l, x < y) (hl : ascending l = true) : ascending (x :: l) = true := by
  cases l with
  | nil => rfl
  | cons y l => simp only [ascending, Bool.and_eq_true, decide_eq_true_eq]; exact ⟨h y (List.mem_cons_self _ _), hl⟩

theorem ascending_sorted : ∀ {l : List Nat}, ascending l = true → Sorted l
  | [], _ => .nil
  | _ :: _, h => .cons (fun y hy => Nat.le_of_lt (ascending_lt h y hy)) (ascending_sorted (ascending_tail h))

theorem Sorted.ascending : ∀ {l : List Nat}, Sorted l → Distinct l → ascending l = true
  | [], _, _ => rfl
  | x :: l, .cons h s, .cons d e => ascending_cons
      (fun y hy => Nat.lt_of_le_of_ne (h y hy) fun e => d (e ▸ hy)) (s.ascending e)

theorem ascending_ext : ∀ {v w : List Nat}, ascending v = true → ascending w = true → (∀ x, x ∈ v ↔ x ∈ w) → v = w
  | [], [], _, _, _ => rfl
  | [], y :: w, _, _, h => absurd ((h y).mpr (List.mem_cons_self _ _)) (List.not_mem_nil y)
  | x :: v, [], _, _, h => absurd ((h x).mp (List.mem_cons_self _ _)) (List.not_mem_nil x)
  | x :: v, y :: w, hv, hw, h => by
    have e : x = y := by
      cases List.mem_cons.mp ((h x).mp (List.mem_cons_self _ _)) with
      | inl e => exact e
      | inr m =>
        cases List.mem_cons.mp ((h y).mpr (List.mem_cons_self _ _)) with
        | inl e => exact e.symm
        | inr k => exact absurd (ascending_lt hw x m) (Nat.lt_asymm (ascending_lt hv y k))
    subst e
    rw [ascending_ext (ascending_tail hv) (ascending_tail hw) fun z => ?_]
    constructor
    · intro m
      exact (List.mem_cons.mp ((h z).mp (List.mem_cons_of_mem _ m))).resolve_left
        fun e => Nat.lt_irrefl _ (e ▸ ascending_lt hv z m)
    · intro m
      exact (List.mem_cons.mp ((h z).mpr (List.mem_cons_of_mem _ m))).resolve_left
        fun e => Nat.lt_irrefl _ (e ▸ ascending_lt hw z m)

theorem ascending_filter (p : Nat → Bool) : ∀ {l : List Nat}, ascending l = true → ascending (l.filter p) = true
  | [], _ => rfl
  | x :: l, h => by
    have ih := ascending_filter p (ascending_tail h)
    unfold List.filter
    split
    · exact ascending_cons (fun y hy => ascending_lt h y (List.mem_filter.mp hy).1) ih
    · exact ih

theorem Perm.sym {V W : List Nat} (p : Perm V W) : Perm W V := by
  induction p with
  | nil => exact .nil
  | cons x _ ih => exact .cons x ih
  | swap x y l => exact .swap y x l
  | trans _ _ a b => exact .trans b a

theorem merge_sorted (v w : List Nat) (hv : Sorted v) (hw : Sorted w) : Sorted (merge v w) := by
  induction v, w using merge.induct with
  | case1 w => rw [merge]; exact hw
  | case2 v h =>
    cases v with
    | nil => exact absurd rfl h
    | cons x v => rw [merge]; exact hv; simp
  | case3 x v y w h ih =>
    rw [merge, if_pos h]
    cases hv with
    | cons a b =>
      refine .cons (fun z hz => ?_) (ih b hw)
      cases List.mem_append.mp (((merge_perm v (y :: w)).mem z).mpr hz) with
      | inl m => exact a z m
      | inr m =>
        cases List.mem_cons.mp m with
        | inl e => rw [e]; exact h
        | inr m => cases hw with | cons c _ => exact Nat.le_trans h (c z m)
  | case4 x v y w h ih =>
    rw [merge, if_neg h]
    have h : y ≤ x := Nat.le_of_lt (Nat.lt_of_not_le h)
    cases hw with
    | cons a b =>
      refine .cons (fun z hz => ?_) (ih hv b)
      cases List.mem_append.mp (((merge_perm (x :: v) w).mem z).mpr hz) with
      | inr m => exact a z m
      | inl m =>
        cases List.mem_cons.mp m with
        | inl e => rw [e]; exact h
        | inr m => cases hv with | cons c _ => exact Nat.le_trans h (c z m)

theorem pairs_sorted : ∀ {vs : List (List Nat)}, (∀ v ∈ vs, Sorted v) → ∀ v ∈ pairs vs, Sorted v
  | [], h => h
  | [_], h => h
  | v :: w :: vs, h => fun u hu => by
    unfold pairs at hu
    cases List.mem_cons.mp hu with
    | inl e =>
      rw [e]
      exact merge_sorted _ _ (h v (List.mem_cons_self _ _)) (h w (List.mem_cons_of_mem _ (List.mem_cons_self _ _)))
    | inr m => exact pairs_sorted (fun z hz => h z (List.mem_cons_of_mem _ (List.mem_cons_of_mem _ hz))) u m

theorem pairs_length : ∀ vs : List (List Nat), 2 * (pairs vs).length ≤ vs.length + 1
  | [] => by decide
  | [_] => by simp [pairs]
  | _ :: _ :: vs => by have := pairs_length vs; simp only [pairs, List.length_cons]; omega

theorem mergeAll_sorted : ∀ (k : Nat) (vs : List (List Nat)), vs.length ≤ k → (∀ v ∈ vs, Sorted v) → Sorted (mergeAll k vs)
  | 0, [], _, _ | _ + 1, [], _, _ => by unfold mergeAll; exact .nil
  | 0, [v], _, h | _ + 1, [v], _, h => by unfold mergeAll; exact h v (List.mem_cons_self _ _)
  | 0, _ :: _ :: _, l, _ => by simp at l
  | k + 1, v :: w :: vs, l, h => by
    unfold mergeAll
    refine mergeAll_sorted k _ ?_ (pairs_sorted h)
    have := pairs_length (v :: w :: vs)
    simp only [List.length_cons] at this l
    omega

theorem runs_sorted (r : List Nat) (vs : List (List Nat)) (hr : Sorted r) (h : ∀ v ∈ vs, Sorted v) : ∀ v ∈ runs r vs, Sorted v := by
  induction r, vs using runs.induct with
  | case1 r => unfold runs; intro v hv; rw [List.mem_singleton.mp hv]; exact hr
  | case2 r x vs hx ih =>
    unfold runs; rw [if_pos hx]
    refine ih (.cons (fun y hy => ?_) hr) fun v hv => h v (List.mem_cons_of_mem _ hv)
    cases r with
    | nil => cases hy
    | cons z r =>
      have hz : x < z := by simpa using hx
      cases List.mem_cons.mp hy with
      | inl e => rw [e]; exact Nat.le_of_lt hz
      | inr m => cases hr with | cons c _ => exact Nat.le_trans (Nat.le_of_lt hz) (c y m)
  | case3 r x vs hx ih =>
    unfold runs; rw [if_neg hx]
    intro v hv
    cases List.mem_cons.mp hv with
    | inl e => rw [e]; exact hr
    | inr m => exact ih (h _ (List.mem_cons_self _ _)) (fun v hv => h v (List.mem_cons_of_mem _ hv)) v m
  | case4 r w vs hx ih =>
    have e : runs r (w :: vs) = r :: runs w vs := by
      cases w with
      | nil => rfl
      | cons x l => cases l with
        | nil => exact absurd rfl (hx x)
        | cons _ _ => rfl
    rw [e]
    intro v hv
    cases List.mem_cons.mp hv with
    | inl e => rw [e]; exact hr
    | inr m => exact ih (h _ (List.mem_cons_self _ _)) (fun v hv => h v (List.mem_cons_of_mem _ hv)) v m

/-- `checkArc` accepts if no variable is there twice. -/
theorem checkArc_of_gather {P : Nat → Bool} {infos : Array Stored} {a : Arc} {vs : List (List Nat)} {c : Nat}
    (h : gather P infos a [] 1 = some (vs, c)) (d : Distinct vs.join) (s : ∀ v ∈ vs, Sorted v) :
    ∃ v, checkArc P infos a = some (v, c) ∧ ascending v = true ∧ ∀ x, x ∈ v ↔ x ∈ vs.join := by
  have p := (runs_perm [] vs).trans (mergeAll_perm (runs [] vs).length _)
  have asc := (mergeAll_sorted _ _ (Nat.le_refl _) (runs_sorted [] vs .nil s)).ascending (d.perm p.sym)
  refine ⟨_, ?_, asc, fun x => (p.mem x).symm⟩
  unfold checkArc
  rw [h]; dsimp only; rw [if_pos asc]

theorem minus_eq (acc v w : List Nat) (hv : ascending v = true) (hw : ascending w = true) :
    minus acc v w = acc.reverse ++ v.filter fun x => !w.contains x := by
  induction acc, v, w using minus.induct with
  | case1 acc w => unfold minus; simp
  | case2 acc x v ih => unfold minus; rw [ih (ascending_tail hv) rfl]; simp
  | case3 acc x v y w h ih =>
    unfold minus; rw [if_pos h, ih (ascending_tail hv) hw]
    have : (y :: w).contains x = false := by
      cases e : (y :: w).contains x
      · rfl
      · have m : x ∈ y :: w := by simpa using e
        cases List.mem_cons.mp m with
        | inl e => omega
        | inr m => have := ascending_lt hw x m; omega
    rw [List.filter_cons_of_pos _ (by rw [this]; rfl)]; simp
  | case4 acc v y w h ih =>
    unfold minus; rw [if_neg h, if_pos rfl, ih (ascending_tail hv) (ascending_tail hw)]
    rw [List.filter_cons_of_neg _ (by simp)]
    congr 1
    refine List.filter_congr fun x hx => ?_
    have := ascending_lt hv x hx
    have e : x ≠ y := by omega
    simp [e]
  | case5 acc x v y w h e ih =>
    unfold minus; rw [if_neg h, if_neg e, ih hv (ascending_tail hw)]
    congr 1
    refine List.filter_congr fun z hz => ?_
    have : z ≠ y := by
      cases List.mem_cons.mp hz with
      | inl e => omega
      | inr m => have := ascending_lt hv z m; omega
    simp [this]

theorem Distinct.append : ∀ {v w : List Nat}, Distinct v → Distinct w → (∀ x ∈ v, x ∉ w) → Distinct (v ++ w)
  | [], _, _, hw, _ => hw
  | x :: v, w, .cons h hv, hw, d => .cons
      (fun m => (List.mem_append.mp m).elim h (d x (List.mem_cons_self _ _)))
      (hv.append hw fun y hy => d y (List.mem_cons_of_mem _ hy))

theorem joinVars_some {P : Nat → Bool} {v w : List Nat} (hv : ascending v = true) (hw : ascending w = true)
    (h : ∀ x, P x = true → (x ∈ v ↔ x ∈ w)) :
    ∃ u, joinVars P v w = some u ∧ ascending u = true ∧ ∀ x, x ∈ u ↔ x ∈ v ∨ x ∈ w := by
  unfold joinVars
  by_cases e : v = w
  · rw [if_pos e]; subst e; exact ⟨v, rfl, hv, fun _ => or_self_iff.symm⟩
  · rw [if_neg e]
    have f : v.filter P = w.filter P := ascending_ext (ascending_filter P hv) (ascending_filter P hw) fun x => by
      rw [List.mem_filter, List.mem_filter]
      exact ⟨fun ⟨a, b⟩ => ⟨(h x b).mp a, b⟩, fun ⟨a, b⟩ => ⟨(h x b).mpr a, b⟩⟩
    rw [if_pos f]
    have m : minus [] w v = w.filter fun x => !v.contains x := by rw [minus_eq [] w v hw hv]; rfl
    have p := merge_perm v ((minus [] w v).filter (!P ·))
    have a : ascending ((minus [] w v).filter (!P ·)) = true := by
      rw [m]; exact ascending_filter _ (ascending_filter _ hw)
    have mem : ∀ x, x ∈ (minus [] w v).filter (!P ·) ↔ x ∈ w ∧ x ∉ v ∧ P x = false := fun x => by
      rw [m, List.mem_filter, List.mem_filter]; simp [and_assoc]
    refine ⟨_, rfl, (merge_sorted _ _ (ascending_sorted hv) (ascending_sorted a)).ascending ?_, fun x => ?_⟩
    · exact ((ascending_distinct hv).append (ascending_distinct a) fun x hx hm => ((mem x).mp hm).2.1 hx).perm p.sym
    · rw [← p.mem x, List.mem_append, mem x]
      constructor
      · exact fun k => k.imp id And.left
      · intro k
        by_cases hx : x ∈ v
        · exact .inl hx
        · have hw := k.resolve_left hx
          refine .inr ⟨hw, hx, ?_⟩
          cases e : P x
          · rfl
          · exact absurd ((h x e).mpr hw) hx

theorem mem_range {x n : Nat} (h : x < n) : x ∈ List.range n := by
  have key : ∀ (k : Nat) (l : List Nat), (x < k ∨ x ∈ l) → x ∈ List.range.loop k l := by
    intro k
    induction k with
    | zero => intro l h; exact h.resolve_left (Nat.not_lt_zero _)
    | succ k ih =>
      intro l h
      refine ih (k :: l) ?_
      cases h with
      | inr h => exact .inr (List.mem_cons_of_mem _ h)
      | inl h =>
        by_cases e : x = k
        · exact .inr (e ▸ List.mem_cons_self _ _)
        · exact .inl (by omega)
  exact key n [] (.inl h)

theorem of_mem_range {x n : Nat} (h : x ∈ List.range n) : x < n := by
  have key : ∀ (k : Nat) (l : List Nat), x ∈ List.range.loop k l → x < k ∨ x ∈ l := by
    intro k
    induction k with
    | zero => exact fun _ h => .inr h
    | succ k ih =>
      intro l h
      cases ih _ h with
      | inl h => exact .inl (by omega)
      | inr h =>
        cases List.mem_cons.mp h with
        | inl e => exact .inl (by omega)
        | inr h => exact .inr h
  exact (key n [] h).resolve_right fun h => nomatch h

end Certify
