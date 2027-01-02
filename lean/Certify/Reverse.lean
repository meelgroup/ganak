-- SPDX-License-Identifier: MIT

/-
The direction "circuit implies CNF": what `Stream.lean` shows of an accepted circuit, and what follows from it.
Without a proof of the other direction this gives a lower bound of the count.
-/
import Certify.Below
import Certify.Sorted

namespace Certify

def tautology (c : Clause) : Bool := c.any fun l => c.contains l.neg

theorem tautology_ok {c : Clause} (h : tautology c = true) (σ : Assign) : Clause.eval c σ = true := by
  obtain ⟨l, hl, hn⟩ := List.any_eq_true.mp h
  have hn : l.neg ∈ c := by simpa using hn
  cases e : l.eval σ
  · exact Clause.eval_of_mem hn (by rw [Lit.eval_neg, e]; rfl)
  · exact Clause.eval_of_mem hl e

theorem count_mono {f g : Assign → Bool} (h : ∀ σ, f σ = true → g σ = true) :
    ∀ (V : List Nat) (σ : Assign), count V f σ ≤ count V g σ
  | [], σ => by
    have := h σ
    simp only [count]
    cases hf : f σ <;> cases hg : g σ <;> simp_all [Bool.toNat]
  | v :: V, σ => by
    simp only [count]
    exact Nat.add_le_add (count_mono h V _) (count_mono h V _)

/-- What the circuit computes without the literals of projected-out variables. -/
def projSem (P : Nat → Bool) (ns : List Node) : Sem := sem (ns.map (dropNode P))

/-- What the theorems need of an accepted circuit. -/
structure Reverse (n : Nat) (P : Nat → Bool) (F : Cnf) (ns : List Node) (root c : Nat) : Prop where
  checked : ∃ infos s, checkNodes P ns #[] = some infos ∧ infos[root]? = some s ∧ s.info.2 = c ∧
    s.info.1.filter P = ((List.range n).map (· + 1)).filter P ∧ s.info.1.all (fun x => 0 < x && x ≤ n) = true
  implies : ∀ σ, sem ns root σ = true → Cnf.eval F σ = true

theorem Reverse.projects {n P F ns root c} (h : Reverse n P F ns root c) :
    ∃ V, Projects P (sem ns root) (projSem P ns root) V c ∧
      V.filter P = ((List.range n).map (· + 1)).filter P ∧ ∀ v ∈ V, v ∈ (List.range n).map (· + 1) := by
  obtain ⟨infos, s, hi, hs, hc, hf, ha⟩ := h.checked
  have ok := checkNodes_ok (S := fun _ _ => false) (T := fun _ _ => false) (infos := #[])
    (fun i p e => absurd (lt_of_get e) (Nat.not_lt_zero i)) hi
  have hv := ok root s hs
  rw [hc] at hv
  refine ⟨s.info.1, hv, hf, fun x hx => ?_⟩
  have := List.all_eq_true.mp ha x hx
  simp only [Bool.and_eq_true, decide_eq_true_eq] at this
  exact List.mem_map.mpr ⟨x - 1, mem_range (by omega), by omega⟩

theorem Reverse.below (Q : Nat → Bool) {n P F ns root c} (h : Reverse n P F ns root c) :
    ∀ i nd, (ns.map (dropNode Q))[i]? = some nd → Below (0 + i) nd := by
  obtain ⟨_, _, hi, _⟩ := h.checked
  intro i nd hn
  rw [List.getElem?_map] at hn
  obtain ⟨m, hm, rfl⟩ := Option.map_eq_some'.mp hn
  exact (checkNodes_below hi i m hm).drop Q

/-- An accepted circuit never counts too much. -/
theorem Reverse.le {n P F ns root c} (h : Reverse n P F ns root c) :
    c ≤ projCount n P F := by
  obtain ⟨V, hp, hv, hr⟩ := h.projects
  have := hp.cnt.cnt (fun _ => false)
  rw [hv] at this
  rw [← this]
  exact count_mono (hp.to_exists hr h.implies) _ _

/-- What is still missing for the exact count: every model of the CNF is one of the circuit
without the projected-out literals. That is then the CNF with these variables quantified away. -/
theorem Reverse.exists_eq {n P F ns root c} (h : Reverse n P F ns root c)
    (fwd : ∀ σ, Cnf.eval F σ = true → projSem P ns root σ = true) (σ : Assign) :
    existsOver (((List.range n).map (· + 1)).filter (!P ·)) F.eval σ = projSem P ns root σ := by
  obtain ⟨V, hp, _, hr⟩ := h.projects
  exact Bool.eq_iff_iff.mpr ⟨hp.of_exists fwd σ, hp.to_exists hr h.implies σ⟩

theorem Reverse.count_eq {n P F ns root c} (h : Reverse n P F ns root c)
    (fwd : ∀ σ, Cnf.eval F σ = true → projSem P ns root σ = true) : projCount n P F = c := by
  obtain ⟨V, hp, hv, _⟩ := h.projects
  have := hp.cnt.cnt (fun _ => false)
  rw [hv] at this
  unfold projCount
  simp only [funext (Reverse.exists_eq h fwd)]
  exact this

end Certify
