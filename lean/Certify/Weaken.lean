-- SPDX-License-Identifier: MIT

/-
Rule `n` of count proofs: a problem has no solution
if some of its constraints have none.
-/
import Certify.Symmetry

namespace Certify

/-- The constraints with these numbers, in this order. -/
def pickCons (A : Array Con) (acc : List Con) : List Nat → Option (List Con)
  | [] => some acc.reverse
  | i :: is => match A[i]? with
    | some c => pickCons A (c :: acc) is
    | none => none

def Weaken.run (keep : List Nat) (R : List Con) (sub : List Con → Option Nat) : Option Nat :=
  match pickCons (ofList R) [] keep with
  | some S => match sub S with
    | some 0 => some 0
    | _ => none
  | none => none

theorem pickCons_mem {A : Array Con} {P : Con → Prop} (hA : ∀ {i : Nat} {c : Con}, A[i]? = some c → P c) :
    ∀ {keep : List Nat} {acc S : List Con}, pickCons A acc keep = some S → (∀ c ∈ acc, P c) → ∀ c ∈ S, P c
  | [], acc, S, h, ha => by
    cases h; exact fun c m => ha c (List.mem_reverse.mp m)
  | i :: is, acc, S, h, ha => by
    unfold pickCons at h
    split at h
    · rename_i c hc
      refine pickCons_mem hA h fun d m => ?_
      cases List.mem_cons.mp m with
      | inl e => exact e ▸ hA hc
      | inr m => exact ha d m
    · cases h

theorem count_zero_mono {f g : Assign → Bool} (h : ∀ σ, g σ = true → f σ = true) : ∀ {V : List Nat} {σ : Assign},
    count V f σ = 0 → count V g σ = 0
  | [], σ, e => by
    simp only [count] at e ⊢
    cases hg : g σ with
    | false => rfl
    | true => rw [h σ hg] at e; cases e
  | v :: V, σ, e => by
    have e : count V f (upd σ v true) + count V f (upd σ v false) = 0 := e
    show count V g (upd σ v true) + count V g (upd σ v false) = 0
    rw [count_zero_mono h (Nat.eq_zero_of_add_eq_zero_right e), count_zero_mono h (Nat.eq_zero_of_add_eq_zero_left e)]

theorem Weaken.run_ok {keep : List Nat} {V : List Nat} {R : List Con} {sub : List Con → Option Nat} {k : Nat}
    (h : Weaken.run keep R sub = some k) (hs : SubSound V sub) (ho : Over V R) (σ : Assign) :
    count V (evalAll R) σ = k := by
  unfold Weaken.run at h
  split at h
  · rename_i S hS
    split at h
    · rename_i e
      cases h
      have hm : ∀ c ∈ S, c ∈ R := pickCons_mem (P := (· ∈ R)) (fun h => toArray_mem h) hS fun _ m => nomatch m
      exact count_zero_mono (fun τ t => evalAll_iff.mpr fun c m => evalAll_iff.mp t c (hm c m))
        (hs S 0 e (fun c m => ho c (hm c m)) σ)
    · cases h
  · cases h

section
private def x : Con := [⟨[1], false⟩]
private def nx : Con := [⟨[1], true⟩]
private def y : Con := [⟨[2], false⟩]
private def leaf (S : List Con) : Option Nat := if S = [x, nx] then some 0 else if S = [x, y] then some 1 else none
#guard Weaken.run [0, 2] [x, y, nx] leaf == some 0
#guard Weaken.run [0, 1] [x, y, nx] leaf == none
#guard Weaken.run [0, 3] [x, y, nx] leaf == none
#guard Weaken.run [2, 0] [x, y, nx] leaf == none
end

end Certify
