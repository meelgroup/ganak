-- SPDX-License-Identifier: MIT

/-
A fast check that a circuit implies all clauses of the CNF: walks down from the root with the clauses
that are still open, instead of going through the whole circuit for each clause.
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

/-! One pass from the root down. A node has a list of clauses, by number, that it must imply.
On each of its arcs, such a clause has a true literal, or is handed to a child of the arc. -/

abbrev Todo := Array (List Nat)

def InTodo (t : Todo) (j x : Nat) : Prop := ∃ l, t[j]? = some l ∧ x ∈ l

def dedup : Marks → List Nat → List Nat → List Nat × Marks
  | m, acc, [] => (acc, m)
  | m, acc, x :: xs => if m.has x then dedup m acc xs else dedup (m.set x) (x :: acc) xs

structure Work where
  clauses : Marks
  lits : Marks
  kids : Marks
  /-- For a variable, 1 + the last seen child that has it, except for `largest`. Only a hint. -/
  owner : Array Nat

def setOwner (j : Nat) (vs : Packed) (o : Array Nat) : Array Nat :=
  vs.each (fun o v => if h : v < o.size then o.set ⟨v, h⟩ (j + 1) else o) o

/-- The child with the most variables. Only a hint: what no other child has must be there, so nobody
has to go through its variables. `Words.keep` leaves out those of the largest, which then have size 0. -/
def largest (infos : Array Stored) : Arc → (best : Option Nat) → (size : Nat) → Option Nat
  | [], best, _ => best
  | .node j :: a, best, size =>
    let s := match infos[j]? with | some p => p.vars.size | none => 0
    if s = 0 then some j else if best.isNone || s > size then largest infos a (some j) s else largest infos a best size
  | _ :: a, best, size => largest infos a best size

def markArc (infos : Array Stored) (main : Option Nat) : Arc → Work → Work
  | [], w => w
  | .lit l :: a, ⟨c, l', k, o⟩ => markArc infos main a ⟨c, l'.set l.code, k, o⟩
  | .free _ :: a, w => markArc infos main a w
  | .node j :: a, ⟨c, l', k, o⟩ =>
    markArc infos main a ⟨c, l', k.set j,
      if main == some j then o else match infos[j]? with | some p => setOwner j p.vars o | none => o⟩

def pick (w : Work) (main : Option Nat) : Clause → Option Nat
  | [] => main
  | l :: c =>
    match w.owner[l.var]? with
    | some (j + 1) => if w.kids.has j then some j else pick w main c
    | _ => pick w main c

/-- `c.any fun l => m.has l.code`, faster. -/
def anyIn (m : Marks) : Clause → Bool
  | [] => false
  | l :: c => m.has l.code || anyIn m c

theorem anyIn_ok {m : Marks} : ∀ {c : Clause}, anyIn m c = true → ∃ l ∈ c, m.has l.code = true
  | l :: c, h => by
    unfold anyIn at h
    cases hl : m.has l.code with
    | true => exact ⟨l, List.mem_cons_self _ _, hl⟩
    | false =>
      rw [hl, Bool.false_or] at h
      obtain ⟨k, hk, e⟩ := anyIn_ok h
      exact ⟨k, List.mem_cons_of_mem _ hk, e⟩

def route (F : Array Clause) (i : Nat) (w : Work) (main : Option Nat) : List Nat → Todo → Option Todo
  | [], t => some t
  | x :: xs, t =>
    match F[x]? with
    | none => none
    | some c =>
      if anyIn w.lits c then route F i w main xs t
      else match pick w main c with
        | none => none
        | some j =>
          if h : j < t.size then
            if w.kids.has j && decide (j < i) then route F i w main xs (t.set ⟨j, h⟩ (x :: t[j])) else none
          else none

def routeArcs (F : Array Clause) (infos : Array Stored) (i : Nat) (xs : List Nat) :
    Node → Work → Todo → Option (Todo × Work)
  | [], w, t => some (t, w)
  | a :: n, ⟨c, l, k, o⟩, t =>
    let main := largest infos a none 0
    let w := markArc infos main a ⟨c, l.clear, k.clear, o⟩
    match route F i w main xs t with
    | none => none
    | some t => routeArcs F infos i xs n w t

def descend (F : Array Clause) (infos : Array Stored) (nodes : Array Node) : Nat → Todo → Work → Bool
  | 0, _, _ => true
  | i + 1, t, ⟨c, l, k, o⟩ =>
    if h : i < t.size then
      match nodes[i]? with
      | none => false
      | some nd =>
        let xs := t[i]
        let t := t.set ⟨i, h⟩ []
        if xs.isEmpty then descend F infos nodes i t ⟨c, l, k, o⟩
        else match dedup c.clear [] xs with
        | (xs, c) =>
          match routeArcs F infos i xs nd ⟨c, l, k, o⟩ t with
          | none => false
          | some (t, w) => descend F infos nodes i t w
    else false

theorem dedup_mem : ∀ {xs acc : List Nat} {m : Marks}, (∀ y, m.has y = true → y ∈ acc) →
    ∀ y, (y ∈ acc ∨ y ∈ xs) → y ∈ (dedup m acc xs).1
  | [], acc, m, _, y, h => by
    cases h with
    | inl h => exact h
    | inr h => cases h
  | x :: xs, acc, m, hm, y, h => by
    unfold dedup
    split
    · rename_i hx
      refine dedup_mem hm y ?_
      cases h with
      | inl h => exact .inl h
      | inr h =>
        cases List.mem_cons.mp h with
        | inl e => exact .inl (e ▸ hm x hx)
        | inr h => exact .inr h
    · refine dedup_mem (fun z hz => ?_) y ?_
      · cases Marks.has_set hz with
        | inl e => exact e ▸ List.mem_cons_self _ _
        | inr e => exact List.mem_cons_of_mem _ (hm z e)
      · cases h with
        | inl h => exact .inl (List.mem_cons_of_mem _ h)
        | inr h =>
          cases List.mem_cons.mp h with
          | inl e => exact .inl (e ▸ List.mem_cons_self _ _)
          | inr h => exact .inr h

theorem InTodo.set {t : Todo} {i j x : Nat} {l : List Nat} (hi : i < t.size) (h : InTodo t j x)
    (hl : i = j → x ∈ l) : InTodo (t.set ⟨i, hi⟩ l) j x := by
  obtain ⟨m, hm, hx⟩ := h
  by_cases e : i = j
  · subst e; exact ⟨l, Array.getElem?_set_eq _ _ _, hl rfl⟩
  · exact ⟨m, by rw [Array.getElem?_set_ne t ⟨i, hi⟩ l e]; exact hm, hx⟩

/-- What the marks of an arc say. -/
def WorkOk (a : Arc) (w : Work) : Prop :=
  (∀ l : Lit, w.lits.has l.code = true → .lit l ∈ a) ∧ ∀ j, w.kids.has j = true → .node j ∈ a

theorem markArc_ok {infos main} {b : Arc} : ∀ {a : Arc} {w : Work}, WorkOk b w → (∀ x ∈ a, x ∈ b) →
    WorkOk b (markArc infos main a w)
  | [], _, h, _ => h
  | .lit l :: a, ⟨_, _, _, _⟩, h, hs => by
    unfold markArc
    refine markArc_ok ⟨fun m hm => ?_, h.2⟩ fun x hx => hs x (List.mem_cons_of_mem _ hx)
    cases Marks.has_set hm with
    | inl e => rw [Lit.code_inj e]; exact hs _ (List.mem_cons_self _ _)
    | inr e => exact h.1 m e
  | .free _ :: a, _, h, hs => by
    unfold markArc
    exact markArc_ok h fun x hx => hs x (List.mem_cons_of_mem _ hx)
  | .node j :: a, ⟨_, _, _, _⟩, h, hs => by
    unfold markArc
    refine markArc_ok ⟨h.1, fun m hm => ?_⟩ fun x hx => hs x (List.mem_cons_of_mem _ hx)
    cases Marks.has_set hm with
    | inl e => rw [e]; exact hs _ (List.mem_cons_self _ _)
    | inr e => exact h.2 m e

/-- Clause number `x` is taken care of on the arc `a`. -/
def Handled (F : Array Clause) (i : Nat) (t : Todo) (a : Arc) (x : Nat) : Prop :=
  ∃ c, F[x]? = some c ∧ ((∃ l ∈ c, Item.lit l ∈ a) ∨ ∃ j, j < i ∧ Item.node j ∈ a ∧ InTodo t j x)

def Grows (t t' : Todo) : Prop := ∀ j x, InTodo t j x → InTodo t' j x

theorem Handled.mono {F i t t' a x} (h : Handled F i t a x) (g : Grows t t') : Handled F i t' a x := by
  obtain ⟨c, hc, h⟩ := h
  refine ⟨c, hc, ?_⟩
  cases h with
  | inl h => exact .inl h
  | inr h => obtain ⟨j, hj, hn, ht⟩ := h; exact .inr ⟨j, hj, hn, g j x ht⟩

theorem route_ok {F i a main} {w : Work} (hw : WorkOk a w) : ∀ {xs : List Nat} {t t' : Todo},
    route F i w main xs t = some t' → Grows t t' ∧ ∀ x ∈ xs, Handled F i t' a x
  | [], _, _, e => by cases e; exact ⟨fun _ _ h => h, fun _ h => by cases h⟩
  | x :: xs, t, t', e => by
    unfold route at e
    split at e
    · cases e
    · rename_i c hc
      split at e
      · rename_i hsat
        obtain ⟨g, h⟩ := route_ok hw e
        refine ⟨g, fun y hy => ?_⟩
        cases List.mem_cons.mp hy with
        | inr hy => exact h y hy
        | inl hy =>
          subst hy
          obtain ⟨l, hl, hm⟩ := anyIn_ok hsat
          exact ⟨c, hc, .inl ⟨l, hl, hw.1 l hm⟩⟩
      · split at e
        · cases e
        · rename_i j _
          split at e
          · rename_i hj
            split at e
            · rename_i hk
              simp only [Bool.and_eq_true, decide_eq_true_eq] at hk
              obtain ⟨g, h⟩ := route_ok hw e
              have g0 : Grows t (t.set ⟨j, hj⟩ (x :: t[j])) := fun k y hy => hy.set hj fun e => by
                subst e
                obtain ⟨l, hl, hy⟩ := hy
                rw [Array.getElem?_eq_getElem _ _ hj] at hl
                cases hl
                exact List.mem_cons_of_mem _ hy
              refine ⟨fun k y hy => g k y (g0 k y hy), fun y hy => ?_⟩
              cases List.mem_cons.mp hy with
              | inr hy => exact h y hy
              | inl hy =>
                subst hy
                exact ⟨c, hc, .inr ⟨j, hk.2, hw.2 j hk.1,
                  g j y ⟨_, Array.getElem?_set_eq _ _ _, List.mem_cons_self _ _⟩⟩⟩
            · cases e
          · cases e

theorem routeArcs_ok {F infos i xs} : ∀ {n : Node} {w w' : Work} {t t' : Todo},
    routeArcs F infos i xs n w t = some (t', w') →
      Grows t t' ∧ ∀ a ∈ n, ∀ x ∈ xs, Handled F i t' a x
  | [], _, _, _, _, e => by cases e; exact ⟨fun _ _ h => h, fun _ h => by cases h⟩
  | a :: n, ⟨c, l, k, o⟩, w', t, t', e => by
    unfold routeArcs at e
    simp only at e
    split at e
    · cases e
    · rename_i t1 h1
      have hw : WorkOk a (markArc infos (largest infos a none 0) a ⟨c, l.clear, k.clear, o⟩) :=
        markArc_ok ⟨fun m hm => absurd hm (by rw [Marks.has_clear]; exact Bool.false_ne_true),
          fun m hm => absurd hm (by rw [Marks.has_clear]; exact Bool.false_ne_true)⟩ fun _ h => h
      obtain ⟨g1, r1⟩ := route_ok hw h1
      obtain ⟨g2, r2⟩ := routeArcs_ok e
      refine ⟨fun j x h => g2 j x (g1 j x h), fun b hb x hx => ?_⟩
      cases List.mem_cons.mp hb with
      | inl e => rw [e]; exact (r1 x hx).mono g2
      | inr hb => exact r2 b hb x hx

theorem descend_ok {F : Array Clause} {infos : Array Stored} {nodes : Array Node} {S : Sem} {σ : Assign}
    (hs : ∀ i nd, nodes[i]? = some nd → S i σ = Node.eval S σ nd) :
    ∀ {i : Nat} {t : Todo} {w : Work}, descend F infos nodes i t w = true →
      ∀ j, j < i → ∀ x, InTodo t j x → S j σ = true → ∀ c, F[x]? = some c → Clause.eval c σ = true
  | 0, _, _, _, _, hj, _, _, _, _, _ => absurd hj (Nat.not_lt_zero _)
  | i + 1, t, ⟨c, l, k, o⟩, h, j, hj, x, hx, hS, cl, hcl => by
    unfold descend at h
    split at h
    · rename_i hi
      split at h
      · cases h
      · rename_i nd hnd
        simp only at h
        split at h
        · rename_i he
          by_cases e : i = j
          · subst e
            obtain ⟨m, hm, hx⟩ := hx
            rw [Array.getElem?_eq_getElem _ _ hi] at hm
            cases hm
            have hn : t[i] = [] := by cases hq : t[i] with | nil => rfl | cons y l => rw [hq] at he; cases he
            rw [hn] at hx; cases hx
          · exact descend_ok hs h j (by omega) x (hx.set hi fun e' => absurd e' e) hS cl hcl
        split at h
        · cases h
        · rename_i t' w' hr
          obtain ⟨g, r⟩ := routeArcs_ok hr
          have ih := descend_ok hs h
          by_cases e : i = j
          · subst e
            obtain ⟨m, hm, hx⟩ := hx
            rw [Array.getElem?_eq_getElem _ _ hi] at hm
            cases hm
            have hx' := dedup_mem (m := c.clear) (acc := []) (xs := t[i])
              (fun y hy => absurd hy (by rw [Marks.has_clear]; exact Bool.false_ne_true)) x (.inr hx)
            rw [hs i nd hnd] at hS
            obtain ⟨a, ha, hae⟩ := List.any_eq_true.mp hS
            obtain ⟨d, hd, hh⟩ := r a ha x hx'
            rw [hcl] at hd; cases hd
            cases hh with
            | inl hh =>
              obtain ⟨m, hm, hma⟩ := hh
              exact Clause.eval_of_mem hm (List.all_eq_true.mp hae _ hma)
            | inr hh =>
              obtain ⟨j, hj, hja, ht⟩ := hh
              exact ih j hj x ht (List.all_eq_true.mp hae _ hja) cl hcl
          · exact ih j (by omega) x (g j x (hx.set hi fun e' => absurd e' e)) hS cl hcl
    · cases h

/-- `test` for all of the list, at most `size` at a time: fewer clauses wait at the nodes. -/
def batches (test : List Nat → Bool) (size : Nat) : Nat → List Nat → Bool
  | 0, xs => test xs
  | k + 1, xs => xs.isEmpty || (test (xs.take size) && batches test size k (xs.drop size))

theorem batches_ok {test : List Nat → Bool} {size : Nat} : ∀ {k : Nat} {xs : List Nat}, batches test size k xs = true →
    ∀ x ∈ xs, ∃ b, x ∈ b ∧ test b = true
  | 0, xs, h, x, hx => ⟨xs, hx, h⟩
  | k + 1, xs, h, x, hx => by
    unfold batches at h
    cases xs with
    | nil => cases hx
    | cons y l =>
      simp only [List.isEmpty_cons, Bool.false_or, Bool.and_eq_true] at h
      rw [← List.take_append_drop size (y :: l)] at hx
      cases List.mem_append.mp hx with
      | inl hx => exact ⟨_, hx, h.1⟩
      | inr hx => exact batches_ok h.2 x hx

/-- `tell` gets the number of elements that are left. -/
def batchesIO (tell : Nat → IO Unit) (test : List Nat → Bool) (size : Nat) :
    (k : Nat) → (xs : List Nat) → IO { r : Bool // r = batches test size k xs }
  | 0, xs => return ⟨test xs, rfl⟩
  | k + 1, xs => do
    tell xs.length
    if h : xs.isEmpty then return ⟨true, by unfold batches; rw [h]; rfl⟩
    else match ht : test (xs.take size) with
      | false => return ⟨false, by unfold batches; rw [ht, Bool.eq_false_iff.mpr h]; rfl⟩
      | true =>
        let ⟨r, e⟩ ← batchesIO tell test size k (xs.drop size)
        return ⟨r, by unfold batches; rw [ht, Bool.eq_false_iff.mpr h, e]; rfl⟩

end Certify
