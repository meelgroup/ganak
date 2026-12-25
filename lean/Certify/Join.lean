-- SPDX-License-Identifier: MIT

/-
Rule `J` of count proofs: a circuit as for rule `v`, but with decision diagrams over its inputs, one for each group of
tests. It goes through the inputs that the groups share, and then multiplies what they count over their own inputs.
-/
import Certify.Bulk
import Certify.Bdd
import Certify.Hide

namespace Certify
namespace Join
open Bdd Bulk

inductive Expr where
  | var (v : Nat)
  | const (b : Bool)
  | ite (a b c : Expr)

def Expr.eval (ρ : Assign) : Expr → Bool
  | .var v => ρ v
  | .const b => b
  | .ite a b c => if a.eval ρ then b.eval ρ else c.eval ρ

/-- `A` has the diagram of each variable. -/
def Expr.run (fuel : Nat) (A : Array Nat) : Expr → Store → Option (Nat × Store)
  | .var v, s => some (A.getD v 0, s)
  | .const b, s => some (b.toNat, s)
  | .ite a b c, s =>
    match a.run fuel A s with
    | none => none
    | some (x, s) => match b.run fuel A s with
      | none => none
      | some (y, s) => match c.run fuel A s with
        | none => none
        | some (z, s) => Bdd.ite fuel x y z s

def ofForm (f : Form) : Expr :=
  f.vars.foldl (fun e v => .ite (.var v) (.ite e (.const false) (.const true)) e) (.const f.flip)
def ofAnd (K : List Form) : Expr := K.foldr (fun f e => .ite (ofForm f) e (.const false)) (.const true)
def ofOr (es : List Expr) : Expr := es.foldr (fun a e => .ite a (.const true) e) (.const false)
def ofGate (g : Gate) : Expr := .ite (ofOr (g.cubes.map ofAnd)) (.const !g.flip) (.const g.flip)

/-- The roots are in reverse. -/
def runOps (fuel : Nat) : List Op → Array Nat → List Nat → Store → Option (List Nat × Store)
  | [], _, rs, s => some (rs, s)
  | .input _ :: _, _, _, _ => none
  | .gate g :: ops, A, rs, s =>
    match (ofGate g).run fuel A s with
    | none => none
    | some (r, s) => if g.out < A.size then runOps fuel ops (put A g.out r) rs s else none
  | .test c :: ops, A, rs, s =>
    match (ofOr (c.map ofForm)).run fuel A s with
    | none => none
    | some (r, s) => runOps fuel ops A (r :: rs) s

def andAll (fuel : Nat) : List Nat → Nat → Store → Option (Nat × Store)
  | [], a, s => some (a, s)
  | r :: rs, a, s => match Bdd.ite fuel r a 0 s with
    | none => none
    | some (a, s) => andAll fuel rs a s

def group (fuel : Nat) : List Nat → List Nat → Store → Option (List Nat × Store)
  | [], rs, s => some (rs, s)
  | k :: ks, rs, s => match andAll fuel (rs.take k) 1 s with
    | none => none
    | some (r, s) => match group fuel ks (rs.drop k) s with
      | none => none
      | some (rs, s) => some (r :: rs, s)

def inputs : List Nat → Nat → Array Nat → Store → Array Nat × Store
  | [], _, A, s => (A, s)
  | v :: vs, l, A, s => match mk l 0 1 s with
    | (r, s) => inputs vs (l + 1) (put A v r) s

end Join

structure Join where
  /-- So many inputs, the first ones, are shared. -/
  shared : Nat
  /-- The tables have `2 ^ bits` places. -/
  bits : Nat
  /-- For each group the number of its tests, the last test first, and of its own inputs. -/
  groups : List (Nat × Nat)
  circuit : Bulk
deriving DecidableEq, Repr

namespace Join
open Bdd Bulk

def counter (j : Join) (size : Nat) (inner : List Nat) (ops : List Op) : Option Nat :=
  let n := inner.length
  let places := 2 ^ min j.bits 24
  let (A, s) := inputs inner 0 (mkArray size 0) ⟨#[⟨n, 0, 0⟩, ⟨n, 0, 0⟩], mkArray places [], mkArray places ⟨0, 0, 0, 0⟩⟩
  match runOps (n + 2) ops A [] s with
  | none => none
  | some (rs, s) => match group (n + 2) (j.groups.map (·.1)) rs s with
    | none => none
    | some (rs, s) =>
      let own := inner.drop j.shared
      (walk s.nodes n (times s.nodes (j.groups.map (·.2)) own j.shared) (inner.take j.shared) 0 rs (mkArray (2 ^ min j.bits 20) none)).map (·.1)

def run (j : Join) : List Nat → List Con → Option Nat := j.circuit.runWith j.counter

/-! ### Soundness -/

theorem ofForm_ok (f : Form) (ρ : Assign) : (ofForm f).eval ρ = f.eval ρ := by
  have key : ∀ (vs : List Nat) (e : Expr), (vs.foldl (fun e v => .ite (.var v) (.ite e (.const false) (.const true)) e) e).eval ρ =
      xor (parity ρ vs) (e.eval ρ) := by
    intro vs
    induction vs with
    | nil => intro e; show _ = xor false _; rw [Bool.false_xor]; rfl
    | cons v vs ih =>
      intro e
      rw [List.foldl_cons, ih]
      simp only [Expr.eval, parity]
      cases ρ v <;> cases parity ρ vs <;> cases e.eval ρ <;> rfl
  rw [ofForm, key]; rfl

theorem ofAnd_ok (ρ : Assign) : ∀ K : List Form, (ofAnd K).eval ρ = K.all (·.eval ρ)
  | [] => rfl
  | f :: K => by
    show (if (ofForm f).eval ρ then (ofAnd K).eval ρ else false) = (f.eval ρ && K.all _)
    rw [ofForm_ok, ofAnd_ok ρ K]; cases f.eval ρ <;> rfl

theorem ofOr_ok {α} (ρ : Assign) {to : α → Expr} {p : α → Bool} (h : ∀ a, (to a).eval ρ = p a) :
    ∀ l : List α, (ofOr (l.map to)).eval ρ = l.any p
  | [] => rfl
  | a :: l => by
    show (if (to a).eval ρ then true else (ofOr (l.map to)).eval ρ) = (p a || l.any p)
    rw [h, ofOr_ok ρ h l]; cases p a <;> rfl

theorem ofGate_ok (g : Gate) (ρ : Assign) : (ofGate g).eval ρ = g.eval ρ := by
  show (if (ofOr (g.cubes.map ofAnd)).eval ρ then !g.flip else g.flip) = xor (g.cubes.any fun K => K.all (·.eval ρ)) g.flip
  rw [ofOr_ok ρ (ofAnd_ok ρ)]
  cases g.cubes.any _ <;> cases g.flip <;> rfl

variable {o : Nat → Nat}

/-- The values of the variables. -/
def vals (o : Nat → Nat) (s : Store) (A : Array Nat) (σ : Assign) : Assign := fun v => den o s.nodes σ (A.getD v 0)

def Below (s : Store) (A : Array Nat) : Prop := ∀ v, A.getD v 0 < s.nodes.size

theorem Below.mono {s t : Store} {A : Array Nat} (h : Below s A) (x : Extends o s.nodes t.nodes) : Below t A :=
  fun v => Nat.lt_of_lt_of_le (h v) x.1

theorem vals_mono {s t : Store} {A : Array Nat} (h : Below s A) (x : Extends o s.nodes t.nodes) (σ : Assign) :
    vals o t A σ = vals o s A σ := funext fun v => x.2 _ (h v) σ

theorem Expr.run_ok {fuel : Nat} {A : Array Nat} : ∀ {e : Expr} {s : Store} {r : Nat} {t : Store}, e.run fuel A s = some (r, t) →
    Good o s → Below s A → Gives o s r t fun σ => e.eval (vals o s A σ)
  | .var v, s, _, _, h, hs, hA => by cases h; exact ⟨hs, .refl _, hA v, fun _ => rfl⟩
  | .const b, s, _, _, h, hs, _ => by
    cases h
    refine ⟨hs, .refl _, Nat.lt_of_lt_of_le (show b.toNat < 2 by cases b <;> decide) hs.1, fun σ => ?_⟩
    cases b
    · exact den_zero
    · exact den_one
  | .ite a b c, s, _, _, h, hs, hA => by
    unfold Expr.run at h
    split at h
    · cases h
    rename_i x s1 h1
    split at h
    · cases h
    rename_i y s2 h2
    split at h
    · cases h
    rename_i z s3 h3
    have ⟨g1, x1, b1, v1⟩ := Expr.run_ok h1 hs hA
    have ⟨g2, x2, b2, v2⟩ := Expr.run_ok h2 g1 (hA.mono x1)
    have ⟨g3, x3, b3, v3⟩ := Expr.run_ok h3 g2 ((hA.mono x1).mono x2)
    have ⟨g, x', b', v'⟩ := ite_ok h g3 (Nat.lt_of_lt_of_le b1 (x2.trans x3).1) (Nat.lt_of_lt_of_le b2 x3.1) b3
    refine ⟨g, ((x1.trans x2).trans x3).trans x', b', fun σ => ?_⟩
    rw [v']; dsimp only
    rw [(x2.trans x3).2 _ b1, x3.2 _ b2, v1, v2, v3]; dsimp only
    rw [vals_mono (hA.mono x1) x2, vals_mono hA x1]
    rfl

/-- All tests hold. -/
def truth : List Op → Assign → Bool
  | [], _ => true
  | .input _ :: _, _ => false
  | .gate g :: ops, σ => truth ops (upd σ g.out (g.eval σ))
  | .test c :: ops, σ => c.eval σ && truth ops σ

theorem both_mono {s t : Store} {rs : List Nat} (h : ∀ r ∈ rs, r < s.nodes.size) (x : Extends o s.nodes t.nodes) (σ : Assign) :
    both o t.nodes rs σ = both o s.nodes rs σ := by
  induction rs with
  | nil => rfl
  | cons r rs ih =>
    show (den o _ σ r && both o _ rs σ) = (den o _ σ r && both o _ rs σ)
    rw [x.2 _ (h r (List.mem_cons_self _ _)), ih fun q m => h q (List.mem_cons_of_mem _ m)]

/-- `rs` in `t` instead of `s`, where they all hold if `φ` does. -/
def Roots (o : Nat → Nat) (s t : Store) (rs : List Nat) (φ : Assign → Bool) : Prop :=
  Good o t ∧ Extends o s.nodes t.nodes ∧ (∀ r ∈ rs, r < t.nodes.size) ∧ ∀ σ, both o t.nodes rs σ = φ σ

theorem below_put {s : Store} {A : Array Nat} {i r : Nat} (hA : Below s A) (hr : r < s.nodes.size) : Below s (put A i r) := fun v => by
  by_cases e : i = v
  · subst e
    by_cases h : i < A.size
    · rw [put_same h]; exact hr
    · rw [put, dif_neg h]; exact hA i
  · rw [put_other _ e]; exact hA v

theorem runOps_ok {fuel : Nat} : ∀ {ops : List Op} {A : Array Nat} {rs : List Nat} {s t : Store} {qs : List Nat},
    runOps fuel ops A rs s = some (qs, t) → Good o s → Below s A → (∀ r ∈ rs, r < s.nodes.size) →
    Roots o s t qs fun σ => both o s.nodes rs σ && truth ops (vals o s A σ)
  | [], _, _, _, _, _, h, hs, _, hr => by
    cases h; exact ⟨hs, .refl _, hr, fun σ => by show _ = (_ && true); rw [Bool.and_true]⟩
  | .input _ :: _, _, _, _, _, _, h, _, _, _ => by cases h
  | .gate g :: ops, A, rs, s, t, qs, h, hs, hA, hr => by
    unfold runOps at h
    split at h
    · cases h
    rename_i r s1 h1
    split at h
    · rename_i ho
      have ⟨g1, x1, b1, v1⟩ := Expr.run_ok h1 hs hA
      have hA1 : Below s1 (put A g.out r) := below_put (hA.mono x1) b1
      have ⟨g2, x2, b2, v2⟩ := runOps_ok h g1 hA1 fun q m => Nat.lt_of_lt_of_le (hr q m) x1.1
      refine ⟨g2, x1.trans x2, b2, fun σ => ?_⟩
      rw [v2]; dsimp only
      rw [both_mono hr x1]
      have : vals o s1 (put A g.out r) σ = upd (vals o s A σ) g.out (g.eval (vals o s A σ)) := funext fun v => by
        unfold upd
        split
        · rename_i e; subst e
          show den o _ σ ((put A g.out r).getD g.out 0) = _
          rw [put_same ho, v1]; exact ofGate_ok g _
        · rename_i e
          show den o _ σ ((put A g.out r).getD v 0) = _
          rw [put_other _ (Ne.symm e)]; exact x1.2 _ (hA v) σ
      rw [this]; rfl
    · cases h
  | .test c :: ops, A, rs, s, t, qs, h, hs, hA, hr => by
    unfold runOps at h
    split at h
    · cases h
    rename_i r s1 h1
    have ⟨g1, x1, b1, v1⟩ := Expr.run_ok h1 hs hA
    have ⟨g2, x2, b2, v2⟩ := runOps_ok h g1 (hA.mono x1) fun q m => (List.mem_cons.mp m).elim (fun e => e ▸ b1)
      fun m => Nat.lt_of_lt_of_le (hr q m) x1.1
    refine ⟨g2, x1.trans x2, b2, fun σ => ?_⟩
    rw [v2]; dsimp only
    rw [vals_mono hA x1]
    show ((den o _ σ r && both o _ rs σ) && _) = (_ && (_ && _))
    rw [both_mono hr x1, v1]; dsimp only
    rw [ofOr_ok _ (fun f => ofForm_ok f _)]
    show ((c.eval _ && _) && _) = _
    cases c.eval (vals o s A σ) <;> cases both o s.nodes rs σ <;> rfl

theorem andAll_ok {fuel : Nat} : ∀ {rs : List Nat} {a : Nat} {s : Store} {b : Nat} {t : Store}, andAll fuel rs a s = some (b, t) → Good o s →
    a < s.nodes.size → (∀ r ∈ rs, r < s.nodes.size) → Gives o s b t fun σ => den o s.nodes σ a && both o s.nodes rs σ
  | [], a, s, _, _, h, hs, ha, _ => by cases h; exact ⟨hs, .refl _, ha, fun σ => by show _ = (_ && true); rw [Bool.and_true]⟩
  | r :: rs, a, s, _, _, h, hs, ha, hr => by
    unfold andAll at h
    split at h
    · cases h
    rename_i a1 s1 h1
    have hr' := fun q m => hr q (List.mem_cons_of_mem _ m)
    have ⟨g1, x1, b1, v1⟩ := ite_ok h1 hs (hr r (List.mem_cons_self _ _)) ha (Nat.lt_of_lt_of_le (by decide) hs.1)
    have ⟨g2, x2, b2, v2⟩ := andAll_ok h g1 b1 fun q m => Nat.lt_of_lt_of_le (hr' q m) x1.1
    refine ⟨g2, x1.trans x2, b2, fun σ => ?_⟩
    rw [v2]; dsimp only
    rw [v1, both_mono hr' x1]; dsimp only
    rw [den_zero]
    show _ = (_ && (den o _ σ r && _))
    cases den o s.nodes σ r <;> cases den o s.nodes σ a <;> simp [both]

theorem all_append (p : Nat → Bool) (A B : List Nat) : (A ++ B).all p = (A.all p && B.all p) := by
  induction A with
  | nil => rfl
  | cons a A ih => show (p a && (A ++ B).all p) = ((p a && A.all p) && _); rw [ih, Bool.and_assoc]

theorem group_ok {fuel : Nat} : ∀ {ks rs : List Nat} {s t : Store} {qs : List Nat}, group fuel ks rs s = some (qs, t) → Good o s →
    (∀ r ∈ rs, r < s.nodes.size) → Roots o s t qs (both o s.nodes rs)
  | [], rs, s, t, qs, h, hs, hr => by cases h; exact ⟨hs, .refl _, hr, fun _ => rfl⟩
  | k :: ks, rs, s, t, qs, h, hs, hr => by
    unfold group at h
    split at h
    · cases h
    rename_i r s1 h1
    split at h
    · cases h
    rename_i qs' s2 h2
    cases h
    have ht : ∀ r ∈ rs.take k, r < s.nodes.size := fun r m => hr r ((List.take_append_drop k rs) ▸ List.mem_append_left _ m)
    have hd : ∀ r ∈ rs.drop k, r < s.nodes.size := fun r m => hr r ((List.take_append_drop k rs) ▸ List.mem_append_right _ m)
    have ⟨g1, x1, b1, v1⟩ := andAll_ok h1 hs (Nat.lt_of_lt_of_le (by decide) hs.1) ht
    have ⟨g2, x2, b2, v2⟩ := group_ok h2 g1 fun q m => Nat.lt_of_lt_of_le (hd q m) x1.1
    refine ⟨g2, x1.trans x2, fun q m => (List.mem_cons.mp m).elim (fun e => e ▸ Nat.lt_of_lt_of_le b1 x2.1) (b2 q), fun σ => ?_⟩
    show (den o _ σ r && both o _ qs' σ) = _
    rw [v2, x2.2 _ b1, v1, both_mono hd x1]; dsimp only
    rw [den_one, Bool.true_and]
    show ((rs.take k).all _ && (rs.drop k).all _) = rs.all _
    rw [← all_append, List.take_append_drop]

theorem inputs_ok {O : List Nat} : ∀ {vs : List Nat} {l : Nat} {A : Array Nat} {s : Store} {B : Array Nat} {t : Store},
    inputs vs l A s = (B, t) → vs = O.drop l → Fresh vs → (∀ v ∈ vs, v < A.size) → Good (O.getD · 0) s → Below s A →
    Good (O.getD · 0) t ∧ Below t B ∧ Extends (O.getD · 0) s.nodes t.nodes ∧ (∀ v, v ∉ vs → B.getD v 0 = A.getD v 0) ∧
      ∀ v ∈ vs, ∀ σ, vals (O.getD · 0) t B σ v = σ v
  | [], _, _, _, _, _, h, _, _, _, hs, hA => by cases h; exact ⟨hs, hA, .refl _, fun _ _ => rfl, fun _ m => nomatch m⟩
  | v :: vs, l, A, s, B, t, h, hO, hf, hv, hs, hA => by
    unfold inputs at h
    split at h
    rename_i r s1 h1
    have two := hs.1
    have ⟨g1, x1, b1, v1⟩ := mk_ok (o := (O.getD · 0)) h1 hs (by omega) (by omega)
    have hv0 := hv v (List.mem_cons_self _ _)
    have at_l : O.getD l 0 = v := by
      have g : (O.drop l)[0]? = some v := by rw [← hO]; simp
      rw [List.getElem?_drop, Nat.add_zero] at g
      rw [List.getD_eq_getElem?, g]; rfl
    have ⟨g2, b2, x2, same, all⟩ := inputs_ok (O := O) h (by rw [Nat.add_comm, ← List.drop_drop, ← hO]; rfl) hf.2
      (fun u m => by rw [put_size]; exact hv u (List.mem_cons_of_mem _ m)) g1 (below_put (hA.mono x1) b1)
    refine ⟨g2, b2, x1.trans x2, fun u hu => ?_, fun u hu σ => ?_⟩
    · rw [same u fun m => hu (List.mem_cons_of_mem _ m), put_other _ fun e : v = u => hu (e ▸ List.mem_cons_self _ _)]
    · cases List.mem_cons.mp hu with
      | inr m => exact all u m σ
      | inl e =>
        subst e
        show den _ _ σ (B.getD u 0) = _
        rw [same u hf.1, put_same hv0, x2.2 _ b1, v1]
        simp only [at_l, den_one, den_zero]
        cases σ u <;> simp

theorem truth_agree : ∀ {ops : List Op} {K : Nat → Bool} {σ τ : Assign}, Ordered ops K → (∀ v, K v = true → σ v = τ v) →
    truth ops σ = truth ops τ
  | [], _, _, _, _, _ => rfl
  | .input _ :: _, _, _, _, _, _ => rfl
  | .gate g :: ops, K, σ, τ, h, e => by
    have ge : g.eval σ = g.eval τ := Gate.eval_agree fun v m => e v (h.1 v m)
    show truth ops _ = truth ops _
    refine truth_agree h.2.2 fun v hv => ?_
    unfold upd
    split
    · exact ge
    · rename_i ne
      cases (Bool.or_eq_true _ _).mp hv with
      | inl k => exact e v k
      | inr k => exact absurd (by simpa [Op.outs] using k) ne
  | .test c :: ops, K, σ, τ, h, e => by
    have ce : c.eval σ = c.eval τ := Con.eval_agree fun f hf v hv =>
      e v (h.1 v (Define.mem_conVars.mpr ⟨c, List.mem_cons_self _ _, f, hf, hv⟩))
    show (_ && truth ops _) = (_ && truth ops _)
    rw [ce, truth_agree h.2.2 fun v hv => e v (by simpa [Op.outs] using hv)]

theorem spec_truth {fuel : Nat} : ∀ {ops : List Op} {A : Array Nat} {rs : List Nat} {s : Store} {m : List Nat × Store},
    runOps fuel ops A rs s = some m → ∀ σ, spec ops σ = (truth ops σ).toNat
  | [], _, _, _, _, _, _ => rfl
  | .input _ :: _, _, _, _, _, h, _ => by cases h
  | .gate g :: ops, A, rs, s, m, h, σ => by
    unfold runOps at h
    split at h
    · cases h
    split at h
    · exact spec_truth h _
    · cases h
  | .test c :: ops, A, rs, s, m, h, σ => by
    unfold runOps at h
    split at h
    · cases h
    show (if c.eval σ then spec ops σ else 0) = (c.eval σ && truth ops σ).toNat
    rw [spec_truth h]; cases c.eval σ <;> rfl

theorem spec_inputs {ops : List Op} (h : ∀ σ, spec ops σ = (truth ops σ).toNat) : ∀ (vs : List Nat) (σ : Assign),
    spec (vs.map .input ++ ops) σ = count vs (truth ops) σ
  | [], σ => h σ
  | v :: vs, σ => by
    show spec (vs.map _ ++ ops) _ + spec (vs.map _ ++ ops) _ = _
    rw [spec_inputs h vs, spec_inputs h vs]; rfl

theorem counter_ok (j : Join) {size : Nat} {inner : List Nat} {ops : List Op} {c : Nat}
    (ho : ordered (inner.map .input ++ ops) (mkArray size false) = true) (h : j.counter size inner ops = some c) (σ : Assign) :
    c = count ((inner.map Op.input ++ ops).bind Op.outs) (fun τ => (inner.map Op.input ++ ops).all (·.holds τ)) σ := by
  have ⟨ho, hsz⟩ := ordered_ok ho
  rw [Array.size_mkArray] at hsz
  have hf := ho.inputs.1
  have hrest := ho.inputs.2
  rw [spec_ok ho]
  unfold counter at h
  simp only at h
  generalize inner.length + 2 = fuel at h
  generalize h1 : inputs _ _ _ _ = as at h
  obtain ⟨A, s1⟩ := as
  simp only at h
  split at h
  · cases h
  rename_i rs s2 h2
  split at h
  · cases h
  rename_i qs s3 h3
  have zero : ∀ v, (mkArray size 0).getD v 0 = 0 := fun v => Hide.getD_mkArray size v 0
  have ⟨g1, b1, _, _, v1⟩ := inputs_ok (O := inner) h1 (by simp) hf
    (fun v m => by
      rw [Array.size_mkArray]
      exact hsz (.input v) (List.mem_append_left _ (List.mem_map_of_mem _ m)) v (List.mem_cons_self _ _))
    ⟨Nat.le_refl 2, fun i e he => by
      have hi := lt_of_get he
      rw [Array.getElem?_eq_getElem _ _ hi, Array.getElem_mkArray] at he
      cases he
      exact ⟨Nat.zero_lt_two, Nat.zero_lt_two, Nat.zero_lt_two, Nat.zero_lt_two, fun σ => by simp only [ite_self]⟩⟩
    (fun v => by rw [zero]; exact Nat.zero_lt_two)
  have ⟨g2, _, b2, v2⟩ := runOps_ok h2 g1 b1 fun _ m => nomatch m
  have ⟨_, _, _, v3⟩ := group_ok h3 g2 b2
  have none : ∀ v, (mkArray size false).getD v false = false := none_marked size
  have value : both (inner.getD · 0) s3.nodes qs = truth ops := funext fun τ => by
    rw [v3, v2]
    show (true && truth ops _) = _
    rw [Bool.true_and]
    exact truth_agree hrest fun v hv => v1 v (by simpa [none] using hv) τ
  have whole : inner.drop j.shared = levels inner j.shared inner.length := by
    rw [levels, List.take_length_le (by rw [List.length_drop]; exact Nat.le_refl _)]
  have memo : Memo.Ok inner s3.nodes (mkArray (2 ^ min j.bits 20) Option.none) := fun i k hk => by
    have hi := lt_of_get hk
    rw [Array.getElem?_eq_getElem _ _ hi, Array.getElem_mkArray] at hk
    cases hk
  obtain ⟨m, hm, rfl⟩ := Option.map_eq_some'.mp h
  obtain ⟨c, M⟩ := m
  have ok := walk_ok (O := inner) (N := s3.nodes) (e := inner.length) (W := inner.drop j.shared) (fun _ _ => times_ok hf whole) hf
    (by rw [List.take_append_drop, levels, List.drop_zero, Nat.sub_zero, List.take_length]) c M hm memo
  have cnt := ok.2.cnt σ
  rw [List.take_append_drop, value] at cnt
  rw [spec_inputs (spec_truth h2)]; exact cnt.symm

theorem sound (j : Join) : Sound j.run := runWith_ok (fun ho h => j.counter_ok ho h) j.circuit

private def L (v : Nat) : Form := ⟨[v], false⟩
private def N (v : Nat) : Form := ⟨[v], true⟩
private def andGate (o a b : Nat) : List Con := [[L o, N a, N b], [N o, L a], [N o, L b]]
private def both' (o a b : Nat) (at_ : Nat) : Bulk.Step := .gate ⟨o, true, [[N a], [N b]]⟩ [at_, at_ + 1, at_ + 2]
-- 4 = 1 and 2, 5 = 1 and 3, not 4, not 5: 1 is shared
private def two : List Con := andGate 4 1 2 ++ andGate 5 1 3 ++ [[N 4], [N 5]]
private def steps : List Bulk.Step := [both' 4 1 2 0, both' 5 1 3 3, .test 7, .test 6]
private def V : List Nat := [1, 2, 3, 4, 5]
#guard (Join.mk 1 4 [(1, 1), (1, 1)] ⟨[1, 2, 3], steps⟩).run V two = some 5
-- all are shared
#guard (Join.mk 3 4 [(1, 0), (1, 0)] ⟨[1, 2, 3], steps⟩).run V two = some 5
#guard (Join.mk 3 0 [(2, 0)] ⟨[3, 2, 1], steps⟩).run V two = some 5
#guard (Join.mk 0 4 [(2, 3)] ⟨[2, 1, 3], steps⟩).run V two = some 5
#guard (Join.mk 1 4 [(1, 2)] ⟨[1, 2, 3], steps⟩).run V two = none
-- a group needs a variable of another one, an input or a gate is missing
#guard (Join.mk 1 4 [(1, 1), (1, 1)] ⟨[1, 3, 2], steps⟩).run V two = none
#guard (Join.mk 0 4 [(1, 2), (1, 1)] ⟨[1, 2, 3], steps⟩).run V two = none
#guard (Join.mk 1 4 [(1, 1)] ⟨[1, 2, 3], steps⟩).run V two = none
#guard (Join.mk 1 4 [(1, 1), (1, 0)] ⟨[1, 2, 3], steps⟩).run V two = none
#guard (Join.mk 2 4 [(2, 0)] ⟨[1, 2], steps⟩).run V two = none
#guard (Join.mk 3 4 [(2, 0)] ⟨[1, 2, 3], steps.drop 1⟩).run V two = none

end Join
end Certify
