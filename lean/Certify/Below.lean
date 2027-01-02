-- SPDX-License-Identifier: MIT

/-
What the nodes of a circuit compute depends only on the nodes before them.
-/
import Certify.Circuit

namespace Certify

theorem Clause.eval_of_mem {c : Clause} {l : Lit} {σ : Assign} (h : l ∈ c) (e : l.eval σ = true) :
    Clause.eval c σ = true := List.any_eq_true.mpr ⟨l, h, e⟩

theorem Sem.set_other {S : Sem} {k i : Nat} {f : Assign → Bool} (h : i ≠ k) : S.set k f i = S i := by
  simp [Sem.set, h]

theorem Sem.set_self {S : Sem} {k : Nat} {f : Assign → Bool} : S.set k f k = f := by
  simp [Sem.set]

/-- Later nodes do not change what earlier ones compute. -/
theorem semFrom_lt : ∀ {ns : List Node} {k : Nat} {S : Sem} {i : Nat}, i < k → semFrom ns k S i = S i
  | [], _, _, _, _ => rfl
  | n :: ns, k, S, i, h => by
    unfold semFrom
    rw [semFrom_lt (Nat.lt_succ_of_lt h), Sem.set_other (Nat.ne_of_lt h)]

/-- The node uses only nodes before the k-th. -/
def Below (k : Nat) (n : Node) : Prop := ∀ a ∈ n, ∀ j, Item.node j ∈ a → j < k

theorem Arc.eval_agree {S T : Sem} {σ : Assign} : ∀ {a : Arc}, (∀ j, Item.node j ∈ a → S j = T j) →
    Arc.eval S σ a = Arc.eval T σ a
  | [], _ => rfl
  | x :: a, h => by
    show (x.eval S σ && Arc.eval S σ a) = (x.eval T σ && Arc.eval T σ a)
    rw [Arc.eval_agree fun j hj => h j (List.mem_cons_of_mem _ hj)]
    have : x.eval S σ = x.eval T σ := by
      cases x with
      | node j => exact congrFun (h j (List.mem_cons_self _ _)) σ
      | _ => rfl
    rw [this]

theorem Node.eval_agree {S T : Sem} {σ : Assign} {k : Nat} : ∀ {n : Node}, Below k n → (∀ j, j < k → S j = T j) →
    Node.eval S σ n = Node.eval T σ n
  | [], _, _ => rfl
  | a :: n, hb, h => by
    show (Arc.eval S σ a || Node.eval S σ n) = (Arc.eval T σ a || Node.eval T σ n)
    rw [Arc.eval_agree fun j hj => h j (hb a (List.mem_cons_self _ _) j hj),
      Node.eval_agree (fun b hm => hb b (List.mem_cons_of_mem _ hm)) h]

/-- In a circuit with children first, a node computes the OR of its arcs over what its children compute. -/
theorem semFrom_node (σ : Assign) : ∀ {ns : List Node} {k : Nat} {S : Sem},
    (∀ i nd, ns[i]? = some nd → Below (k + i) nd) → ∀ (i : Nat) (nd : Node), ns[i]? = some nd →
      semFrom ns k S (k + i) σ = Node.eval (semFrom ns k S) σ nd
  | [], _, _, _, i, nd, h => by simp at h
  | n :: ns, k, S, hb, i, nd, h => by
    cases i with
    | zero =>
      have hn : n = nd := by simpa using h
      subst hn
      unfold semFrom
      show semFrom ns (k + 1) _ k σ = _
      rw [semFrom_lt (Nat.lt_succ_self _), Sem.set_self]
      refine Node.eval_agree (hb 0 n (by simp)) fun j hj => ?_
      have hj : j < k := hj
      rw [semFrom_lt (Nat.lt_succ_of_lt hj), Sem.set_other (Nat.ne_of_lt hj)]
    | succ i =>
      have := semFrom_node σ (ns := ns) (k := k + 1) (S := S.set k fun σ => Node.eval S σ n)
        (fun i nd h => by
          have := hb (i + 1) nd (by simpa using h)
          rwa [show k + (i + 1) = k + 1 + i by omega] at this) i nd (by simpa using h)
      unfold semFrom
      rw [show k + (i + 1) = k + 1 + i by omega]
      exact this

theorem gather_below {P infos} : ∀ {a : Arc} {vs : List (List Nat)} {c : Nat} {r},
    gather P infos a vs c = some r → ∀ j, Item.node j ∈ a → j < infos.size
  | [], _, _, _, _, _, h => by cases h
  | x :: a, vs, c, r, e, j, h => by
    unfold gather at e
    split at e
    · rename_i hx
      cases List.mem_cons.mp h with
      | inl h => subst h; obtain ⟨_, hs, _⟩ := Option.map_eq_some'.mp hx; exact lt_of_get hs
      | inr h => exact gather_below e j h
    · cases e

theorem checkArc_below {P infos} {a : Arc} {p : Info} (e : checkArc P infos a = some p) :
    ∀ j, Item.node j ∈ a → j < infos.size := by
  unfold checkArc at e
  split at e
  · cases e
  · rename_i hg; exact gather_below hg

theorem checkNode_below {P infos} : ∀ {n : Node} {p : Info}, checkNode P infos n = some p → Below infos.size n
  | [], _, _ => fun _ h => by cases h
  | [a], p, e => fun b hb => by
    cases List.mem_cons.mp hb with
    | inl h => subst h; exact checkArc_below e
    | inr h => cases h
  | a :: b :: n, p, e => fun d hd => by
    unfold checkNode at e
    split at e
    · rename_i ha hn
      cases List.mem_cons.mp hd with
      | inl h => subst h; exact checkArc_below ha
      | inr h => exact checkNode_below hn d h
    · cases e

theorem checkNodes_below {P} : ∀ {ns : List Node} {infos r : Array Stored}, checkNodes P ns infos = some r →
    ∀ i nd, ns[i]? = some nd → Below (infos.size + i) nd
  | [], _, _, _, i, nd, h => by simp at h
  | n :: ns, infos, r, e, i, nd, h => by
    unfold checkNodes at e
    split at e
    · rename_i p hp
      cases i with
      | zero =>
        have hn : n = nd := by simpa using h
        subst hn; exact checkNode_below hp
      | succ i =>
        have := checkNodes_below e i nd (by simpa using h)
        rw [Array.size_push] at this
        rwa [show infos.size + (i + 1) = infos.size + 1 + i by omega]
    · cases e

theorem Below.drop {k : Nat} {n : Node} (P : Nat → Bool) (h : Below k n) : Below k (dropNode P n) := by
  intro a ha j hj
  obtain ⟨b, hb, rfl⟩ := List.mem_map.mp ha
  obtain ⟨x, hx, e⟩ := List.mem_map.mp hj
  refine h b hb j ?_
  cases x with
  | node i => cases e; exact hx
  | free v => cases e
  | lit l => cases hp : P l.var <;> simp [dropItem, hp] at e

end Certify
