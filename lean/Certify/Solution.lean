-- SPDX-License-Identifier: MIT

/-
Single solutions of a CNF, projected or not: each counts 1, and a clause then excludes its values of the shown variables.
Once the CNF has no solution left, the projection does not matter any more.
-/
import Certify.Hide

namespace Certify
namespace Solution

/-- The variables in `T` are true, the others are false. -/
def assign (n : Nat) (T : List Nat) : Assign :=
  let A := T.foldl (fun A v => A.setD v true) (mkArray (n + 1) false)
  fun v => decide (0 < v ∧ v ≤ n) && A.getD v false

def block (n : Nat) (P : Nat → Bool) (μ : Assign) : Clause := ((Hide.vars n).filter P).map fun v => ⟨v, !μ v⟩

def take (n : Nat) (P : Nat → Bool) (F : Cnf) (T : List Nat) : Option Cnf :=
  let μ := assign n T
  if F.eval μ then some (F ++ [block n P μ]) else none

def takeAll (n : Nat) (P : Nat → Bool) : List (List Nat) → Cnf → Option Cnf
  | [], F => some F
  | T :: Ts, F => match take n P F T with
    | some F => takeAll n P Ts F
    | none => none

theorem count_same {S : List Nat} {f g : Assign → Bool} {ρ : Assign} (h : ∀ τ, ∀ x ∈ S, τ x ≠ ρ x → f τ = g τ)
    {x : Nat} (hx : x ∈ S) : ∀ {V : List Nat} {σ : Assign}, x ∉ V → σ x ≠ ρ x → count V f σ = count V g σ
  | [], σ, _, e => by show (f σ).toNat = (g σ).toNat; rw [h σ x hx e]
  | v :: V, σ, m, e => by
    have key : ∀ b, upd σ v b x ≠ ρ x := fun b => by
      rw [upd, if_neg fun k : x = v => m (k ▸ List.mem_cons_self _ _)]; exact e
    have m := fun k => m (List.mem_cons_of_mem _ k)
    simp only [count, count_same h hx m (key _)]

/-- `f` and `g` differ only at `ρ`, among the settings of `S`. -/
theorem count_except {S : List Nat} {f g : Assign → Bool} {ρ : Assign} (h : ∀ τ, ∀ x ∈ S, τ x ≠ ρ x → f τ = g τ)
    (hf : f ρ = true) (hg : g ρ = false) : ∀ {V : List Nat} {σ : Assign}, (∀ v ∈ V, v ∈ S) → Fresh V →
      (∀ v, v ∉ V → σ v = ρ v) → count V f σ = count V g σ + 1
  | [], σ, _, _, e => by
    rw [show σ = ρ from funext fun v => e v (List.not_mem_nil v)]
    show (f ρ).toNat = (g ρ).toNat + 1
    rw [hf, hg]; rfl
  | v :: V, σ, sub, fr, e => by
    have here : ∀ b, b = ρ v → count V f (upd σ v b) = count V g (upd σ v b) + 1 := fun b hb =>
      count_except h hf hg (fun u m => sub u (List.mem_cons_of_mem _ m)) fr.2 fun u hu => by
        unfold upd
        split
        · rename_i e; rw [e]; exact hb
        · rename_i ne; exact e u fun m => (List.mem_cons.mp m).elim ne hu
    have other : ∀ b, b ≠ ρ v → count V f (upd σ v b) = count V g (upd σ v b) := fun b hb =>
      count_same h (sub v (List.mem_cons_self _ _)) fr.1 (by rw [upd, if_pos rfl]; exact hb)
    simp only [count]
    cases hr : ρ v
    · rw [here false hr.symm, other true (by rw [hr]; decide)]; omega
    · rw [here true hr.symm, other false (by rw [hr]; decide)]; omega

theorem eval_append (F G : Cnf) (σ : Assign) : Cnf.eval (F ++ G) σ = (F.eval σ && Cnf.eval G σ) := by
  refine Bool.eq_iff_iff.mpr ?_
  simp only [Cnf.eval, Bool.and_eq_true, List.all_eq_true, List.mem_append]
  exact ⟨fun h => ⟨fun c m => h c (.inl m), fun c m => h c (.inr m)⟩, fun h c m => m.elim (h.1 c) (h.2 c)⟩

theorem take_ok {n : Nat} {P : Nat → Bool} {F F' : Cnf} {T : List Nat} (h : take n P F T = some F') :
    projCount n P F = projCount n P F' + 1 := by
  unfold take at h
  simp only at h
  split at h
  · rename_i hm
    cases h
    have zero : ∀ v, v ∉ Hide.vars n → assign n T v = false := fun v hv => by
      unfold assign
      rw [decide_eq_false fun e => hv (Hide.mem_vars.mpr e)]; rfl
    revert hm zero
    generalize assign n T = μ
    intro hm zero
    have shown : ∀ {v}, v ∈ (Hide.vars n).filter P ↔ v ∈ Hide.vars n ∧ P v = true := List.mem_filter
    have hidden : ∀ {v}, v ∈ (Hide.vars n).filter P → v ∉ (Hide.vars n).filter (!P ·) := fun m k => by
      have := (List.mem_filter.mp k).2
      rw [(shown.mp m).2] at this; cases this
    have outside : ∀ v, v ∉ (Hide.vars n).filter (!P ·) → μ v = (P v && μ v) := fun v hv => by
      cases hp : P v
      · exact zero v fun m => hv (List.mem_filter.mpr ⟨m, by rw [hp]; rfl⟩)
      · rfl
    refine count_except (S := (Hide.vars n).filter P) (ρ := fun v => P v && μ v) (fun τ x hx ne => ?_) ?_ ?_
      (fun _ m => m) ((fresh_range n).filter P) (fun v hv => ?_)
    · refine Bool.eq_iff_iff.mpr ?_
      rw [existsOver_iff, existsOver_iff]
      refine exists_congr fun υ => and_congr_right fun same => ?_
      rw [eval_append]
      have : Cnf.eval [block n P μ] υ = true := by
        show (Clause.eval _ _ && true) = true
        rw [Bool.and_true]
        refine List.any_eq_true.mpr ⟨_, List.mem_map_of_mem _ hx, ?_⟩
        have ne : υ x ≠ μ x := by
          rw [same x (hidden hx)]; simpa [(shown.mp hx).2] using ne
        show (υ x == !μ x) = true
        revert ne; cases υ x <;> cases μ x <;> decide
      rw [this, Bool.and_true]
    · exact (existsOver_iff _ _).mpr ⟨μ, outside, hm⟩
    · refine Bool.eq_false_iff.mpr fun e => ?_
      obtain ⟨υ, same, e⟩ := (existsOver_iff _ _).mp e
      rw [eval_append] at e
      have e : (Clause.eval (block n P μ) υ && true) = true := ((Bool.and_eq_true _ _).mp e).2
      rw [Bool.and_true] at e
      obtain ⟨l, hl, e⟩ := List.any_eq_true.mp e
      obtain ⟨v, hv, rfl⟩ := List.mem_map.mp hl
      have e : (υ v == !μ v) = true := e
      rw [same v (hidden hv), (shown.mp hv).2] at e
      revert e; cases μ v <;> decide
    · show false = (P v && μ v)
      cases hp : P v
      · rfl
      · exact (zero v fun m => hv (shown.mpr ⟨m, hp⟩)).symm
  · cases h

theorem takeAll_ok {n : Nat} {P : Nat → Bool} : ∀ {Ts : List (List Nat)} {F F' : Cnf}, takeAll n P Ts F = some F' →
    projCount n P F = projCount n P F' + Ts.length
  | [], _, _, h => by cases h; rfl
  | T :: Ts, F, F', h => by
    unfold takeAll at h
    split at h
    · rename_i G hG
      rw [take_ok hG, takeAll_ok h, List.length_cons]; omega
    · cases h

theorem exists_zero {f : Assign → Bool} : ∀ {H : List Nat} {σ : Assign}, count H f σ = 0 → existsOver H f σ = false
  | [], σ, h => by
    have h : (f σ).toNat = 0 := h
    show f σ = false
    revert h; cases f σ <;> decide
  | v :: H, σ, h => by
    have h : count H f (upd σ v true) + count H f (upd σ v false) = 0 := h
    have ⟨a, b⟩ := Nat.add_eq_zero_iff.mp h
    simp only [existsOver, exists_zero a, exists_zero b]; rfl

theorem count_exists_zero {f : Assign → Bool} {H : List Nat} : ∀ {S : List Nat} {σ : Assign}, count (S ++ H) f σ = 0 →
    count S (existsOver H f) σ = 0
  | [], σ, h => by show (existsOver H f σ).toNat = 0; rw [exists_zero (H := H) h]; rfl
  | v :: S, σ, h => by
    have h : count (S ++ H) f (upd σ v true) + count (S ++ H) f (upd σ v false) = 0 := h
    have ⟨a, b⟩ := Nat.add_eq_zero_iff.mp h
    simp only [count, count_exists_zero a, count_exists_zero b]

theorem projCount_zero {n : Nat} {P : Nat → Bool} {F : Cnf} (h : modelCount n F = 0) : projCount n P F = 0 :=
  count_exists_zero ((count_perm (perm_partition P (Hide.vars n)) _ _).symm.trans h)

end Solution
end Certify
