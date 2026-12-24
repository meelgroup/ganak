-- SPDX-License-Identifier: MIT

/-
Parity equations as numbers, so that a sum is one `^^^`: bit `v + 1` stands for the variable `v`, bit 0 for true.
An equation holds if an even number of its bits is true.
-/
import Certify.Define

namespace Certify
namespace Equation

/-- Is an odd number of literals true? -/
def odd (σ : Assign) : Clause → Bool
  | [] => false
  | l :: c => xor (l.eval σ) (odd σ c)

/-- An odd number of the literals is true, as an equation. -/
def ofClause (c : Clause) : Nat := c.foldl (fun x l => x ^^^ (1 <<< (l.var + 1)) ^^^ l.pos.toNat ^^^ 1) 1

def sum (E : Array Nat) : List Nat → Nat → Option Nat
  | [], x => some x
  | i :: is, x => match E[i]? with
    | some e => sum E is (x ^^^ e)
    | none => none

def vars (cs : List Clause) : List Nat := cs.bind (·.map Lit.var)

/-- By a truth table: if all of `H` are true, then an odd number of literals of `c`. -/
def follows (H : List Clause) (c : Clause) : Bool :=
  (vars (c :: H)).all (· ≠ 0) && match Define.scopeOf 0 [] (vars (c :: H)) with
    | some s => Define.allOver (fun σ => !Cnf.eval H σ || odd σ c) s fun _ => false
    | none => false

/-- Is an odd number of the bits true? -/
def val (x : Nat) (τ : Nat → Bool) : Bool :=
  if h : x = 0 then false else xor (x.testBit 0 && τ 0) (val (x / 2) fun i => τ (i + 1))
termination_by x
decreasing_by exact Nat.div_lt_self (Nat.pos_of_ne_zero h) (by decide)

theorem val_zero (τ : Nat → Bool) : val 0 τ = false := by rw [val]; rfl

theorem val_step (x : Nat) (τ : Nat → Bool) : val x τ = xor (x.testBit 0 && τ 0) (val (x / 2) fun i => τ (i + 1)) := by
  by_cases h : x = 0
  · subst h
    simp [val_zero]
  · rw [val, dif_neg h]

theorem val_xor : ∀ (n x y : Nat) (τ : Nat → Bool), x + y ≤ n → val (x ^^^ y) τ = xor (val x τ) (val y τ)
  | 0, x, y, τ, h => by
    obtain ⟨rfl, rfl⟩ := Nat.add_eq_zero_iff.mp (Nat.le_zero.mp h)
    rw [show 0 ^^^ 0 = 0 from rfl, val_zero]; rfl
  | n + 1, x, y, τ, h => by
    by_cases h0 : x + y = 0
    · obtain ⟨rfl, rfl⟩ := Nat.add_eq_zero_iff.mp h0
      rw [show 0 ^^^ 0 = 0 from rfl, val_zero]; rfl
    · have half : (x ^^^ y) / 2 = (x / 2) ^^^ (y / 2) := Nat.eq_of_testBit_eq fun i => by
        rw [← Nat.testBit_succ, Nat.testBit_xor, Nat.testBit_xor, Nat.testBit_succ, Nat.testBit_succ]
      rw [val_step, val_step x, val_step y, half, val_xor n _ _ _ (by omega), Nat.testBit_xor]
      generalize val (x / 2) _ = a
      generalize val (y / 2) _ = b
      cases x.testBit 0 <;> cases y.testBit 0 <;> cases τ 0 <;> cases a <;> cases b <;> rfl

theorem val_one (τ : Nat → Bool) : val 1 τ = τ 0 := by
  rw [val_step, show 1 / 2 = 0 from rfl, val_zero, show Nat.testBit 1 0 = true from rfl]; cases τ 0 <;> rfl

theorem val_bit : ∀ (k : Nat) (τ : Nat → Bool), val (1 <<< k) τ = τ k
  | 0, τ => val_one τ
  | k + 1, τ => by
    have e : 1 <<< (k + 1) = 2 * 1 <<< k := by rw [Nat.shiftLeft_eq, Nat.shiftLeft_eq, Nat.pow_succ]; omega
    rw [val_step, e, Nat.mul_div_cancel_left _ (by omega), val_bit k, Nat.testBit_zero, decide_eq_false (by omega)]
    cases τ (k + 1) <;> rfl

/-- The value of each bit. -/
def bits (σ : Assign) : Nat → Bool
  | 0 => true
  | v + 1 => σ v

def Holds (σ : Assign) (e : Nat) : Prop := val e (bits σ) = false

theorem ofClause_val (σ : Assign) (c : Clause) : val (ofClause c) (bits σ) = !odd σ c := by
  have key : ∀ (c : Clause) (x : Nat), val (c.foldl (fun x l => x ^^^ (1 <<< (l.var + 1)) ^^^ l.pos.toNat ^^^ 1) x) (bits σ) =
      xor (val x (bits σ)) (odd σ c) := by
    intro c
    induction c with
    | nil => intro x; show val x _ = xor (val x _) false; rw [Bool.xor_false]
    | cons l c ih =>
      intro x
      rw [List.foldl_cons, ih, val_xor _ _ _ _ (Nat.le_refl _), val_xor _ _ _ _ (Nat.le_refl _),
        val_xor _ _ _ _ (Nat.le_refl _), val_bit, val_one]
      show _ = xor _ (xor (σ l.var == l.pos) (odd σ c))
      show xor (xor (xor (xor _ (σ l.var)) _) true) _ = _
      cases l.pos
      · rw [show val false.toNat (bits σ) = false from val_zero _]
        cases val x (bits σ) <;> cases σ l.var <;> cases odd σ c <;> rfl
      · rw [show val true.toNat (bits σ) = true from val_one _]
        cases val x (bits σ) <;> cases σ l.var <;> cases odd σ c <;> rfl
  rw [ofClause, key, val_one]
  show xor true _ = _
  cases odd σ c <;> rfl

theorem sum_ok {σ : Assign} {E : Array Nat} (hE : ∀ (i e : Nat), E[i]? = some e → Holds σ e) :
    ∀ {is : List Nat} {x y : Nat}, sum E is x = some y → Holds σ x → Holds σ y
  | [], _, _, h, hx => by cases h; exact hx
  | i :: is, x, y, h, hx => by
    unfold sum at h
    split at h
    · rename_i e he
      refine sum_ok hE h ?_
      unfold Holds
      rw [val_xor _ _ _ _ (Nat.le_refl _), hx, hE i e he]; rfl
    · cases h

theorem clause_of_odd {σ : Assign} : ∀ {c : Clause}, odd σ c = true → Clause.eval c σ = true
  | [], h => by cases h
  | l :: c, h => by
    show (l.eval σ || Clause.eval c σ) = true
    cases hl : l.eval σ
    · have h : xor (l.eval σ) (odd σ c) = true := h
      rw [hl, Bool.false_xor] at h
      rw [clause_of_odd h]; rfl
    · rfl

theorem odd_agree {σ τ : Assign} : ∀ {c : Clause}, (∀ l ∈ c, σ l.var = τ l.var) → odd σ c = odd τ c
  | [], _ => rfl
  | l :: c, h => by
    simp only [odd, Lit.eval, h l (List.mem_cons_self _ _), odd_agree fun k m => h k (List.mem_cons_of_mem _ m)]

theorem follows_ok {H : List Clause} {c : Clause} (h : follows H c = true) {σ : Assign}
    (hH : ∀ d ∈ H, Clause.eval d σ = true) : odd σ c = true := by
  unfold follows at h
  obtain ⟨h0, h⟩ := (Bool.and_eq_true _ _).mp h
  split at h
  · rename_i s hs
    have t := Define.allOver_ok σ s _ h
    have same : ∀ d ∈ c :: H, ∀ l ∈ d, Define.restrict s σ (fun _ => false) l.var = σ l.var := fun d hd l hl => by
      have m : l.var ∈ vars (c :: H) := List.mem_bind.mpr ⟨d, hd, List.mem_map_of_mem _ hl⟩
      exact if_pos ((Define.scopeOf_nil hs _).mpr ⟨m, by simpa using List.all_eq_true.mp h0 _ m⟩)
    have hold : Cnf.eval H (Define.restrict s σ fun _ => false) = true := List.all_eq_true.mpr fun d hd => by
      obtain ⟨l, hl, e⟩ := List.any_eq_true.mp (hH d hd)
      refine List.any_eq_true.mpr ⟨l, hl, ?_⟩
      unfold Lit.eval at e ⊢
      rw [same d (List.mem_cons_of_mem _ hd) l hl]; exact e
    rw [hold, odd_agree (same c (List.mem_cons_self _ _))] at t
    simpa using t
  · cases h

end Equation
end Certify
