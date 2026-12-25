-- SPDX-License-Identifier: MIT

/-
The first part of a count proof (lines `a`, `k`, `d`): replaces the clauses of the CNF by other
constraints, for example parity equations, and checks that they are equivalent.
-/
import Certify.Constraint
import Certify.Marks

namespace Certify
namespace Rewrite

def look : List (Nat × Bool) → Assign
  | [], _ => false
  | (w, b) :: a, v => if v = w then b else look a v

/-- Constraint number `i`, from 1. -/
def nth {α} (db : Array α) : Nat → Option α
  | 0 => none
  | i + 1 => db[i]?

/-- Sets the variables `todo` in all ways; the hints that are left over. -/
def walk (db : Array Con) (c : Con) (scope : List Nat) :
    List Nat → List (Nat × Bool) → List Nat → Option (List Nat)
  | [], a, hs =>
    if c.eval (look a) then some hs else
      match hs with
      | [] => none
      | h :: hs =>
        match nth db h with
        | none => none
        | some d => if !d.eval (look a) && d.within (scope.contains ·) then some hs else none
  | x :: xs, a, hs =>
    match walk db c scope xs ((x, true) :: a) hs with
    | none => none
    | some hs => walk db c scope xs ((x, false) :: a) hs

def inRange (n v : Nat) : Bool := decide (0 < v) && decide (v ≤ n)

def addOk (n : Nat) (db : Array Con) (a : Add) : Bool :=
  decide (a.scope.length ≤ 16) && a.con.within (inRange n) && a.con.within (a.scope.contains ·) &&
    match walk db a.con a.scope a.scope [] a.hints with
    | some [] => true
    | _ => false

def addAll (n : Nat) : Array Con → List Add → Option (Array Con)
  | db, [] => some db
  | db, a :: l => if addOk n db a then addAll n (db.push a.con) l else none

def gather (db : Array Con) : List Nat → Marks → List Con → Option (Marks × List Con)
  | [], m, acc => some (m, acc.reverse)
  | k :: ks, m, acc =>
    match nth db k with
    | none => none
    | some c => gather db ks (m.set k) (c :: acc)

def setLits : Marks → Clause → Marks
  | m, [] => m
  | m, l :: c => setLits (m.set l.code) c

/-- `lits` has the literals of `c`: is `c` always true, or constraint `k` false whenever `c` is? -/
def dropOk (db : Array Con) (kept lits : Marks) (c : Clause) (k : Nat) : Bool :=
  if k = 0 then c.any fun l => lits.has l.neg.code
  else kept.has k &&
    match nth db k with
    | none => false
    | some d => (d.within fun v => lits.has (Lit.code ⟨v, true⟩) || lits.has (Lit.code ⟨v, false⟩)) &&
        !d.eval fun v => lits.has (Lit.code ⟨v, false⟩)

def dropAll (cls : Array Clause) (db : Array Con) (kept : Marks) :
    List (Nat × Nat) → Marks → Marks → Option Marks
  | [], _, gone => some gone
  | (i, k) :: l, lits, gone =>
    match nth cls i with
    | none => none
    | some c =>
      let lits := setLits lits.clear c
      if dropOk db kept lits c k then dropAll cls db kept l lits (gone.set i) else none

def upTo (p : Nat → Bool) : Nat → Bool
  | 0 => true
  | i + 1 => p (i + 1) && upTo p i

def run (n : Nat) (F : Cnf) (p : Rewrite) : Option (List Con) :=
  if F.all (·.all fun l => inRange n l.var) then
    match addAll n (ofList (F.map Clause.con)) p.adds with
    | none => none
    | some db =>
      match gather db p.keep (Marks.empty (db.size + 1)) [] with
      | none => none
      | some (kept, R) =>
        let cls := ofList F
        match dropAll cls db kept p.drops (Marks.empty (2 * n + 2)) (Marks.empty (cls.size + 1)) with
        | none => none
        | some gone => if upTo (fun i => kept.has i || gone.has i) cls.size then some R else none
  else none

theorem get_data {α} (a : Array α) (i : Nat) : a[i]? = a.data[i]? := by
  rw [Array.getElem?_eq_data_get?, List.get?_eq_getElem?]

theorem nth_mem {α} {db : Array α} {i : Nat} {c : α} (h : nth db i = some c) : c ∈ db.data := by
  cases i with
  | zero => cases h
  | succ i => exact List.getElem?_mem ((get_data db i).symm.trans h)

theorem walk_ok {db c scope σ} (hdb : ∀ d ∈ db.data, Con.eval d σ = true)
    (hc : c.within (scope.contains ·) = true) : ∀ {todo a hs r}, walk db c scope todo a hs = some r →
    (∀ v ∈ scope, v ∈ todo ∨ look a v = σ v) → c.eval σ = true
  | [], a, hs, r, h, inv => by
    have agree : ∀ d : Con, d.within (scope.contains ·) = true → d.eval (look a) = d.eval σ := by
      intro d hd
      refine Con.eval_agree fun f hf v hv => ?_
      have hm : v ∈ scope := by simpa using Con.within_iff.mp hd f hf v hv
      cases inv v hm with
      | inl m => cases m
      | inr e => exact e
    unfold walk at h
    cases e : c.eval (look a)
    · rw [e] at h
      cases hs with
      | nil => cases h
      | cons i hs =>
        cases hd : nth db i with
        | none => simp [hd] at h
        | some d =>
          simp only [hd] at h
          cases e1 : d.eval (look a)
          · cases e2 : d.within (scope.contains ·)
            · rw [e1, e2] at h; cases h
            · have := hdb d (nth_mem hd)
              rw [← agree d e2, e1] at this; cases this
          · simp [e1] at h
    · rw [← agree c hc]; exact e
  | x :: xs, a, hs, r, h, inv => by
    unfold walk at h
    cases h1 : walk db c scope xs ((x, true) :: a) hs with
    | none => simp [h1] at h
    | some hs' =>
      simp only [h1] at h
      have step : ∀ v ∈ scope, v ∈ xs ∨ look ((x, σ x) :: a) v = σ v := by
        intro v hv
        by_cases e : v = x
        · exact .inr (by simp [look, e])
        · cases inv v hv with
          | inl m => exact .inl ((List.mem_cons.mp m).resolve_left e)
          | inr g => exact .inr (by simp [look, e, g])
      cases e : σ x
      · rw [e] at step; exact walk_ok hdb hc h step
      · rw [e] at step; exact walk_ok hdb hc h1 step

theorem addOk_ok {n db a} (h : addOk n db a = true) : a.con.within (inRange n) = true ∧
    ∀ σ, (∀ d ∈ db.data, Con.eval d σ = true) → a.con.eval σ = true := by
  unfold addOk at h
  simp only [Bool.and_eq_true] at h
  refine ⟨h.1.1.2, fun σ hdb => ?_⟩
  cases e : walk db a.con a.scope a.scope [] a.hints with
  | none => simp [e] at h
  | some r => exact walk_ok hdb h.1.2 e fun v hv => .inl hv

theorem addAll_ok {n} : ∀ {l db db'}, addAll n db l = some db' →
    (∃ ext, db'.data = db.data ++ ext) ∧
    ((∀ d ∈ db.data, Con.within d (inRange n) = true) → ∀ d ∈ db'.data, Con.within d (inRange n) = true) ∧
    ∀ σ, (∀ d ∈ db.data, Con.eval d σ = true) → ∀ d ∈ db'.data, Con.eval d σ = true
  | [], db, db', h => by cases h; exact ⟨⟨[], by simp⟩, id, fun _ => id⟩
  | a :: l, db, db', h => by
    unfold addAll at h
    cases e : addOk n db a
    · simp [e] at h
    · rw [e, if_pos rfl] at h
      have ⟨⟨ext, hx⟩, hr, hs⟩ := addAll_ok h
      have ⟨ar, as⟩ := addOk_ok e
      have push : ∀ {p : Con → Prop}, (∀ d ∈ db.data, p d) → p a.con → ∀ d ∈ (db.push a.con).data, p d := by
        intro p h1 h2 d hd
        rw [Array.push_data] at hd
        cases List.mem_append.mp hd with
        | inl m => exact h1 d m
        | inr m => rw [List.mem_singleton.mp m]; exact h2
      refine ⟨⟨a.con :: ext, by rw [hx, Array.push_data, List.append_assoc]; rfl⟩, fun g => hr (push g ar),
        fun σ g => hs σ (push g (as σ g))⟩

theorem has_empty (s i : Nat) : (Marks.empty s).has i = false := by
  cases h : (Marks.empty s).has i
  · rfl
  · have h := Marks.has_iff.mp h
    have hi := lt_of_get h
    rw [Array.getElem?_eq_getElem _ _ hi] at h
    simp [Marks.empty] at h

theorem gather_ok {db : Array Con} : ∀ {ks m acc kept R}, gather db ks m acc = some (kept, R) →
    (∀ c ∈ acc, c ∈ db.data) → (∀ k, m.has k = true → ∃ c, nth db k = some c ∧ c ∈ acc) →
    (∀ c ∈ R, c ∈ db.data) ∧ ∀ k, kept.has k = true → ∃ c, nth db k = some c ∧ c ∈ R
  | [], m, acc, kept, R, h, ha, hm => by
    cases h
    exact ⟨fun c hc => ha c (List.mem_reverse.mp hc), fun k hk =>
      let ⟨c, h1, h2⟩ := hm k hk
      ⟨c, h1, List.mem_reverse.mpr h2⟩⟩
  | k :: ks, m, acc, kept, R, h, ha, hm => by
    unfold gather at h
    cases e : nth db k with
    | none => simp [e] at h
    | some c =>
      simp only [e] at h
      refine gather_ok h (fun d hd => ?_) fun j hj => ?_
      · cases List.mem_cons.mp hd with
        | inl g => exact g ▸ nth_mem e
        | inr g => exact ha d g
      · cases Marks.has_set hj with
        | inl g => exact ⟨c, g ▸ e, List.mem_cons_self _ _⟩
        | inr g =>
          have ⟨d, h1, h2⟩ := hm j g
          exact ⟨d, h1, List.mem_cons_of_mem _ h2⟩

theorem setLits_has {k : Nat} : ∀ {c : Clause} {m : Marks}, (setLits m c).has k = true →
    m.has k = true ∨ ∃ l ∈ c, k = l.code
  | [], _, h => .inl h
  | l :: c, m, h => by
    cases setLits_has (c := c) h with
    | inl h => exact (Marks.has_set h).elim (fun e => .inr ⟨l, List.mem_cons_self _ _, e⟩) .inl
    | inr h => have ⟨x, h1, h2⟩ := h; exact .inr ⟨x, List.mem_cons_of_mem _ h1, h2⟩

theorem dropOk_ok {db kept lits c k R σ} (hk : ∀ k, kept.has k = true → ∃ c, nth db k = some c ∧ c ∈ R)
    (hl : ∀ l : Lit, lits.has l.code = true → l ∈ c) (h : dropOk db kept lits c k = true)
    (hR : evalAll R σ = true) : Clause.eval c σ = true := by
  cases hf : Clause.eval c σ
  · have no : ∀ l ∈ c, l.eval σ = false := fun l m => by
      cases e : l.eval σ
      · rfl
      · have : Clause.eval c σ = true := List.any_eq_true.mpr ⟨l, m, e⟩
        rw [hf] at this; cases this
    unfold dropOk at h
    by_cases k0 : k = 0
    · rw [if_pos k0] at h
      have ⟨l, m, hn⟩ := List.any_eq_true.mp h
      have h1 := no _ (hl _ hn)
      rw [Lit.eval_neg, no l m] at h1; cases h1
    · rw [if_neg k0, Bool.and_eq_true] at h
      have ⟨d, hd, hdR⟩ := hk k h.1
      have h2 := h.2
      simp only [hd, Bool.and_eq_true] at h2
      have e : (d.eval fun v => lits.has (Lit.code ⟨v, false⟩)) = d.eval σ := by
        refine Con.eval_agree fun f hf v hv => ?_
        have hw := Con.within_iff.mp h2.1 f hf v hv
        cases hn : lits.has (Lit.code ⟨v, false⟩)
        · rw [hn, Bool.or_false] at hw
          have := no _ (hl _ hw)
          cases hs : σ v
          · rfl
          · simp [Lit.eval, hs] at this
        · have := no _ (hl _ hn)
          cases hs : σ v
          · simp [Lit.eval, hs] at this
          · rfl
      have h3 := h2.2
      rw [e, evalAll_iff.mp hR d hdR] at h3; cases h3
  · rfl

theorem dropAll_ok {cls db kept R σ} (hk : ∀ k, kept.has k = true → ∃ c, nth db k = some c ∧ c ∈ R)
    (hR : evalAll R σ = true) : ∀ {l lits gone r}, dropAll cls db kept l lits gone = some r →
    (∀ i, gone.has i = true → ∀ c, nth cls i = some c → Clause.eval c σ = true) →
    ∀ i, r.has i = true → ∀ c, nth cls i = some c → Clause.eval c σ = true
  | [], _, _, _, h, hg => by cases h; exact hg
  | (i, k) :: l, lits, gone, r, h, hg => by
    unfold dropAll at h
    cases e : nth cls i with
    | none => simp [e] at h
    | some c =>
      simp only [e] at h
      cases hd : dropOk db kept (setLits lits.clear c) c k
      · simp [hd] at h
      · rw [hd, if_pos rfl] at h
        refine dropAll_ok hk hR h fun j hj d hjd => ?_
        cases Marks.has_set hj with
        | inr g => exact hg j g d hjd
        | inl g =>
          rw [g, e] at hjd; cases hjd
          refine dropOk_ok hk (fun x hx => ?_) hd hR
          cases setLits_has hx with
          | inl g => rw [Marks.has_clear] at g; cases g
          | inr g => have ⟨y, h1, h2⟩ := g; exact Lit.code_inj h2 ▸ h1

theorem upTo_ok {p : Nat → Bool} : ∀ {n}, upTo p n = true → ∀ i, i < n → p (i + 1) = true
  | 0, _, _, hi => absurd hi (Nat.not_lt_zero _)
  | n + 1, h, i, hi => by
    unfold upTo at h
    rw [Bool.and_eq_true] at h
    cases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ hi) with
    | inl g => exact upTo_ok h.2 i g
    | inr g => rw [g]; exact h.1

theorem range_loop : ∀ (n : Nat) (l : List Nat), Fresh (l.map (· + 1)) → (∀ x ∈ l, n ≤ x) →
    Fresh ((List.range.loop n l).map (· + 1)) ∧ ∀ v, v < n ∨ v ∈ l → v ∈ List.range.loop n l
  | 0, l, h, _ => ⟨h, fun v hv => hv.resolve_left (Nat.not_lt_zero _)⟩
  | n + 1, l, h, g => by
    have ⟨h1, h2⟩ := range_loop n (n :: l)
      ⟨fun m => by
        have ⟨x, hx, e⟩ := List.mem_map.mp m
        have := g x hx
        have e : x + 1 = n + 1 := e
        omega, h⟩
      (fun x hx => (List.mem_cons.mp hx).elim (fun e => e ▸ Nat.le_refl _) fun m => Nat.le_of_succ_le (g x m))
    refine ⟨h1, fun v hv => h2 v ?_⟩
    cases hv with
    | inr m => exact .inr (List.mem_cons_of_mem _ m)
    | inl m =>
      cases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ m) with
      | inl m => exact .inl m
      | inr e => exact .inr (e ▸ List.mem_cons_self _ _)

theorem mem_of_inRange {n v : Nat} (h : inRange n v = true) : v ∈ (List.range n).map (· + 1) := by
  simp only [inRange, Bool.and_eq_true, decide_eq_true_eq] at h
  exact List.mem_map.mpr ⟨v - 1, (range_loop n [] trivial fun _ m => nomatch m).2 _ (.inl (by omega)), by omega⟩

end Rewrite

theorem fresh_range (n : Nat) : Fresh ((List.range n).map (· + 1)) :=
  (Rewrite.range_loop n [] trivial fun _ m => nomatch m).1

open Rewrite in
theorem Rewrite.run_ok {n F p R} (h : Rewrite.run n F p = some R) :
    (∀ σ, evalAll R σ = Cnf.eval F σ) ∧ Over ((List.range n).map (· + 1)) R := by
  unfold Rewrite.run at h
  cases hF : F.all (·.all fun l => inRange n l.var)
  · rw [hF] at h; cases h
  rw [hF, if_pos rfl] at h
  cases ha : addAll n (ofList (F.map Clause.con)) p.adds with
  | none => simp [ha] at h
  | some db =>
  simp only [ha] at h
  cases hg : gather db p.keep (Marks.empty (db.size + 1)) [] with
  | none => simp [hg] at h
  | some q =>
  cases q with | mk kept R' =>
  simp only [hg] at h
  cases hd : dropAll (ofList F) db kept p.drops (Marks.empty (2 * n + 2)) (Marks.empty ((ofList F).size + 1)) with
  | none => simp [hd] at h
  | some gone =>
  simp only [hd] at h
  cases hu : upTo (fun i => kept.has i || gone.has i) (ofList F).size
  · simp [hu] at h
  rw [hu, if_pos rfl] at h
  cases h
  have ⟨⟨ext, hx⟩, hr, hs⟩ := addAll_ok ha
  have ⟨g1, g2⟩ := gather_ok hg (fun _ m => nomatch m) fun k hk => by rw [has_empty] at hk; cases hk
  rw [ofList_eq] at hx hr hs
  constructor
  · intro σ
    apply Bool.eq_iff_iff.mpr
    constructor
    · intro hR
      refine List.all_eq_true.mpr fun c hc => ?_
      have ⟨i, hi, e⟩ := List.getElem_of_mem hc
      have hFi : F[i]? = some c := by rw [List.getElem?_eq_getElem hi, e]
      have hci : nth (ofList F) (i + 1) = some c := by
        show (ofList F)[i]? = some c
        rw [ofList_eq, get_data]; exact hFi
      have := upTo_ok hu i (by rw [ofList_eq]; exact hi)
      cases hk : kept.has (i + 1)
      · rw [hk, Bool.false_or] at this
        exact dropAll_ok g2 hR hd (fun j hj => by rw [has_empty] at hj; cases hj) _ this c hci
      · have ⟨d, h1, h2⟩ := g2 _ hk
        have h1 : db[i]? = some d := h1
        rw [get_data, hx, List.getElem?_append (by simpa using hi), List.getElem?_map, hFi] at h1
        cases h1
        rw [← Clause.eval_con]; exact evalAll_iff.mp hR _ h2
    · intro e
      refine evalAll_iff.mpr fun c hc => hs σ (fun d hd => ?_) c (g1 c hc)
      have ⟨b, hb, eb⟩ := List.mem_map.mp hd
      rw [← eb, Clause.eval_con]; exact List.all_eq_true.mp e b hb
  · intro c hc f hf v hv
    refine mem_of_inRange (Con.within_iff.mp (hr (fun d hd => ?_) c (g1 c hc)) f hf v hv)
    have ⟨b, hb, eb⟩ := List.mem_map.mp hd
    refine eb ▸ Con.within_iff.mpr fun f hf v hv => ?_
    have ⟨l, hl, el⟩ := List.mem_map.mp hf
    rw [← el] at hv
    rw [List.mem_singleton.mp hv]
    exact List.all_eq_true.mp (List.all_eq_true.mp hF b hb) l hl

namespace Rewrite.Test

def cl (l : List Int) : Clause := l.map fun i => ⟨i.natAbs, 0 < i⟩
def xor3 : Cnf := [[1, 2, 3], [1, -2, -3], [-1, 2, -3], [-1, -2, 3]].map cl
def odd3 : Con := [⟨[1, 2, 3], false⟩]
def add3 : Add := ⟨odd3, [1, 2, 3], [4, 3, 2, 1]⟩
def drops3 : List (Nat × Nat) := [(1, 5), (2, 5), (3, 5), (4, 5)]

#guard run 3 xor3 ⟨[add3], [5], drops3⟩ = some [odd3]
#guard run 3 xor3 ⟨[], [1, 2, 3, 4], []⟩ = some (xor3.map Clause.con)
#guard run 3 xor3 ⟨[add3], [5, 1], (drops3.drop 1)⟩ = some [odd3, (cl [1, 2, 3]).con]
#guard run 2 xor3 ⟨[add3], [5], drops3⟩ = none
#guard run 3 xor3 ⟨[add3], [5], (drops3.drop 1)⟩ = none
#guard run 3 xor3 ⟨[add3], [], drops3⟩ = none
#guard run 3 xor3 ⟨[add3], [6], drops3⟩ = none
#guard run 3 xor3 ⟨[add3], [0], drops3⟩ = none
#guard run 3 xor3 ⟨[add3], [5], (1, 0) :: (drops3.drop 1)⟩ = none
#guard run 3 xor3 ⟨[add3], [5], (7, 5) :: drops3⟩ = none
#guard run 3 xor3 ⟨[{ add3 with con := [⟨[1, 2, 3], true⟩] }], [5], drops3⟩ = none
#guard run 3 xor3 ⟨[{ add3 with hints := [4, 3, 2] }], [5], drops3⟩ = none
#guard run 3 xor3 ⟨[{ add3 with hints := [4, 3, 2, 1, 1] }], [5], drops3⟩ = none
#guard run 3 xor3 ⟨[{ add3 with hints := [4, 2, 3, 1] }], [5], drops3⟩ = none
#guard run 3 xor3 ⟨[{ add3 with hints := [5, 5, 5, 5] }], [5], drops3⟩ = none
#guard run 3 xor3 ⟨[{ add3 with scope := [1, 2] }], [5], drops3⟩ = none

#guard run 3 [cl [1, -2], cl [2, 3, -2]] ⟨[], [1], [(2, 0)]⟩ = some [(cl [1, -2]).con]
#guard run 3 [cl [1, -2], cl [1, -2, 3]] ⟨[], [1], [(2, 1)]⟩ = some [(cl [1, -2]).con]
#guard run 3 [cl [1, -2], cl [1, -2, 3]] ⟨[], [2], [(1, 2)]⟩ = none
#guard run 3 [cl [1, -2], cl [1, 3]] ⟨[], [1], [(2, 1)]⟩ = none
#guard run 3 [cl [1, -2], cl [1, 2, 3]] ⟨[], [1], [(2, 1)]⟩ = none
#guard run 3 [cl [1, -2], cl [1, -2, 3]] ⟨[], [1], []⟩ = none
#guard run 1 [cl [1], cl [1]] ⟨[], [], [(1, 2), (2, 1)]⟩ = none
#guard run 1 [cl [1], []] ⟨[], [2], [(1, 2)]⟩ = some [[]]
#guard run 1 [cl [1]] ⟨[⟨[], [1], [1, 1]⟩], [2], [(1, 2)]⟩ = none
#guard run 17 [[]] ⟨[⟨[], List.range 17, List.replicate (2 ^ 17) 1⟩], [2], [(1, 2)]⟩ = none
#guard run 1 [cl [0]] ⟨[], [1], []⟩ = none

end Rewrite.Test
end Certify
