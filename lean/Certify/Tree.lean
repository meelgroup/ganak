import Certify.Reuse
import Certify.Batch
import Certify.Tables
import Certify.Symmetry
import Certify.Weaken
import Certify.Define
import Certify.Sweep
import Certify.Bulk
import Certify.Blocks
import Certify.Domains
import Certify.Color
import Certify.Extend
import Certify.Pigeon
import Certify.Units

/-! The tree of rules of a count proof, with lemmas. -/

namespace Certify

/-- Rules that give one new problem with the same count, see `Define.lean`. -/
inductive Rule where
  | unused (xs : List Nat)
  | define (x : Nat) (help : List Nat) (cons : List Con)
  | replace (out help : List Nat) (cons : List Con)
  | orOf (x i : Nat) (is : List Nat)
  /-- See `Pigeon.lean`. -/
  | pigeons (ps : List Pigeon)
  | twins (ts : List Twin)
  /-- See `Units.lean`. -/
  | units
  /-- See `Extend.lean`. -/
  | extend (ds : List (Nat × List Form))

def Rule.run : Rule → List Nat → List Con → Option (List Nat × List Con)
  | .unused xs => Define.removeVars xs
  | .define x help cons => Define.removeVar x help cons
  | .replace out help cons => Define.replace out help cons
  | .orOf x i is => Define.substOr x i is
  | .pigeons ps => Pigeon.run ps
  | .twins ts => Twin.run ts
  | .units => Units.run
  | .extend ds => Extend.run ds

theorem Rule.run_ok {V V' : List Nat} {R R' : List Con} : ∀ {s : Rule}, s.run V R = some (V', R') → Fresh V → Over V R →
    Define.Keeps V R V' R'
  | .unused _, h, hf, ho => Define.removeVars_ok h hf ho
  | .define .., h, hf, ho => Define.removeVar_ok h hf ho
  | .replace .., h, hf, ho => Define.replace_ok h hf ho
  | .orOf .., h, hf, ho => Define.substOr_ok h hf ho
  | .pigeons _, h, hf, ho => Pigeon.run_ok h hf ho
  | .twins _, h, hf, ho => Twin.run_ok h hf ho
  | .units, h, hf, ho => Units.run_ok h hf ho
  | .extend _, h, hf, ho => Extend.run_ok h hf ho

/-- How the count follows from those of smaller problems. -/
inductive Tree where
  /-- No constraint is left: all variables are free. -/
  | done
  /-- A constraint is false. -/
  | zero
  /-- Constraint `i` is a single form, which gives the value of `x`. -/
  | elim (x i : Nat) (t : Tree)
  /-- The same for many `(x, i)` at once, none of which needs another. -/
  | elims (xs : List (Nat × Nat)) (t : Tree)
  | step (s : Rule) (t : Tree)
  /-- `f` is true, or false. -/
  | split (f : Form) (yes no : Tree)
  /-- Without constraint `i`, minus where it fails. -/
  | sub (i : Nat) (without fails : Tree)
  /-- The constraints over the variables `vs`, times the others. -/
  | parts (vs : List Nat) (first second : Tree)
  /-- All of `C` is true, or not. -/
  | cube (C : List Form) (yes no : Tree)
  /-- The clauses among the constraints have no solution. -/
  | refute (steps : List RupStep)
  /-- Lemma `j`, whose variables become `images`. -/
  | use (j : Nat) (images : List Lit)
  /-- Sums the variables out of tables. -/
  | tables (e : Elim)
  /-- Counts by layers of states. -/
  | sweep (s : Sweep)
  /-- A search over groups of variables of which one is true. -/
  | domains (d : Domains)
  /-- The colorings of a graph, with interchangeable colors. -/
  | color (c : Color)
  /-- Blocks of variables that share a few clauses. -/
  | blocks (b : Blocks)
  /-- Tries all values of some variables, many at a time. -/
  | bulk (b : Bulk)
  /-- Forms of which exactly one is true, by constraint `i`, and that symmetries take to each other. -/
  | orbit (o : Orbit) (i : Nat) (t : Tree)
  /-- At most one is true; `rest` counts that none is. -/
  | orbitRest (o : Orbit) (t rest : Tree)
  /-- Interchangeable forms: in `subs`, subtree `k` counts that the first `k` are true and the others are not. -/
  | binom (o : Binom) (subs : Tree)
  /-- The constraints `keep` have no solution. -/
  | weaken (keep : List Nat) (t : Tree)
  /-- Not a rule but a list of subtrees, of which `run` takes number `nth`. -/
  | pick (first others : Tree)

def Tree.run (E : Array Lemma) :
    Tree → (nth : Nat) → List Nat → List Con → Option Nat
  | .done, _, V, R => if R = [] then some (2 ^ V.length) else none
  | .zero, _, _, R => if R.contains [] then some 0 else none
  | .elim x i t, _, V, R =>
    match R[i]? with
    | some [g] =>
      let R' := elimAll g x [] (R.eraseIdx i)
      if occurs x g.vars = 1 ∧ V.contains x ∧ R'.all (·.within (· ≠ x)) then t.run E 0 (V.filter (· ≠ x)) R' else none
    | _ => none
  | .split f yes no, _, V, R =>
    if f.vars.all V.contains then
      match yes.run E 0 V ([f] :: R), no.run E 0 V ([f.not] :: R) with
      | some a, some b => some (a + b)
      | _, _ => none
    else none
  | .sub i without fails, _, V, R =>
    match R[i]? with
    | some c =>
      let R' := R.eraseIdx i
      match without.run E 0 V R', fails.run E 0 V (c.map (fun f => [f.not]) ++ R') with
      | some a, some b => some (a - b)
      | _, _ => none
    | none => none
  | .parts vs first second, _, V, R =>
    let a := table V vs
    let R1 := R.filter (·.within (member a))
    let R2 := R.filter fun c => !c.within (member a)
    if R2.all (·.within fun v => !member a v) then
      match first.run E 0 (V.filter (member a)) R1, second.run E 0 (V.filter fun v => !member a v) R2 with
      | some a, some b => some (a * b)
      | _, _ => none
    else none
  | .cube C yes no, _, V, R =>
    if C.all fun f => f.vars.all V.contains then
      match yes.run E 0 V (cubeYes C R), no.run E 0 V (cubeNo C R) with
      | some a, some b => some (a + b)
      | _, _ => none
    else none
  | .refute steps, _, V, R => Refute.run steps V R
  | .use j images, _, V, R => useLemma E j images V R
  | .elims xs t, _, V, R =>
    match elimBatch xs V R with
    | some (V', R') => t.run E 0 V' R'
    | none => none
  | .step s t, _, V, R =>
    match s.run V R with
    | some (V', R') => t.run E 0 V' R'
    | none => none
  | .tables e, _, V, R => e.run V R
  | .sweep s, _, V, R => s.run V R
  | .domains d, _, V, R => d.run V R
  | .color c, _, V, R => c.run V R
  | .blocks b, _, V, R => b.run V R
  | .bulk b, _, V, R => b.run V R
  | .orbit o i t, _, V, R => o.run i V R (t.run E 0 V)
  | .orbitRest o t rest, _, V, R => o.runRest V R (t.run E 0 V) (rest.run E 0 V)
  | .binom o subs, _, V, R => o.run V R fun k => subs.run E k V
  | .weaken keep t, _, V, R => Weaken.run keep R (t.run E 0 V)
  | .pick t _, 0, V, R => t.run E 0 V R
  | .pick _ ts, k + 1, V, R => ts.run E k V R

/-- A lemma and the proof of its count. -/
structure Stated where
  size : Nat
  cons : List Con
  proof : Tree

def Stated.check (E : Array Lemma) (s : Stated) : Option Lemma :=
  if s.cons.all (·.within fun v => 0 < v && v ≤ s.size) then
    match s.proof.run E 0 (upTo s.size) s.cons with
    | some k => some ⟨s.size, s.cons, k⟩
    | none => none
  else none

/-- Each lemma may use the earlier ones. -/
def addLemmas : List (Stated) → Array Lemma → Option (Array Lemma)
  | [], E => some E
  | s :: ss, E =>
    match s.check E with
    | some L => addLemmas ss (E.push L)
    | none => none

def runProof (ss : List (Stated)) (t : Tree)
    (V : List Nat) (R : List Con) : Option Nat :=
  match addLemmas ss #[] with
  | some E => t.run E 0 V R
  | none => none

theorem Tree.run_ok {E : Array Lemma} (hE : EnvOk E) : ∀ {t : Tree} {nth : Nat} {V : List Nat} {R : List Con} {k : Nat},
    t.run E nth V R = some k → Fresh V → Over V R → ∀ σ, count V (evalAll R) σ = k
  | .done, _, V, R, k, h, _, _, σ => by
    unfold Tree.run at h
    split at h
    · rename_i e; cases h; subst e; exact count_const_true V σ
    · cases h
  | .zero, _, V, R, k, h, _, _, σ => by
    unfold Tree.run at h
    split at h
    · rename_i e
      cases h
      have hm : ([] : Con) ∈ R := by simpa using e
      have : evalAll R = fun _ => false := funext fun τ => by
        cases e : evalAll R τ
        · rfl
        · exact absurd (evalAll_iff.mp e _ hm) (by simp [Con.eval])
      rw [this]; exact count_const_false V σ
    · cases h
  | .elim x i t, _, V, R, k, h, hf, ho, σ => by
    unfold Tree.run at h
    split at h
    · rename_i g hg
      simp only at h
      split at h
      · rename_i hc
        obtain ⟨once, hx, hw⟩ := hc
        have hx : x ∈ V := by simpa using hx
        have hm := mem_get hg
        have hw : ∀ c ∈ elimAll g x [] (R.eraseIdx i), ∀ f ∈ c, ∀ v ∈ f.vars, v ≠ x := fun c hc f hf v hv => by
          simpa using Con.within_iff.mp (List.all_eq_true.mp hw c hc) f hf v hv
        have ih := Tree.run_ok hE h (hf.filter _) (fun c hc f hf v hv => by
          refine List.mem_filter.mpr ⟨?_, by simpa using hw c hc f hf v hv⟩
          cases elimAll_vars hc hf hv with
          | inl h => exact ho _ hm g (List.mem_cons_self _ _) v h
          | inr h =>
            obtain ⟨d, hd, e, he, hz⟩ := h
            exact ho d (mem_erase (hd.resolve_left (List.not_mem_nil d))) e he v hz) σ
        rw [count_perm (perm_front hf hx), ← ih]
        rw [show evalAll R = fun σ => g.eval σ && evalAll (R.eraseIdx i) σ from funext fun τ => by
          rw [evalAll_erase hg]; simp [Con.eval]]
        refine count_elim (fun m => by simpa using (List.mem_filter.mp m).2) once (fun τ hτ => ?_) (fun τ b => ?_) σ
        · rw [elimAll_eval hτ]; simp [evalAll]
        · exact evalAll_agree fun c hc f hf v hv => by simp [upd, hw c hc f hf v hv]
      · cases h
    · cases h
  | .split f yes no, _, V, R, k, h, hf, ho, σ => by
    unfold Tree.run at h
    split at h
    · rename_i hv
      have hv : ∀ v ∈ f.vars, v ∈ V := fun v m => by simpa using List.all_eq_true.mp hv v m
      split at h
      · rename_i a b ha hb
        cases h
        have hy := Tree.run_ok hE ha hf (fun c hc g hg v m => by
          cases List.mem_cons.mp hc with
          | inl e => subst e; cases List.mem_singleton.mp hg; exact hv v m
          | inr hc => exact ho c hc g hg v m) σ
        have hn := Tree.run_ok hE hb hf (fun c hc g hg v m => by
          cases List.mem_cons.mp hc with
          | inl e => subst e; cases List.mem_singleton.mp hg; exact hv v m
          | inr hc => exact ho c hc g hg v m) σ
        rw [← hy, ← hn, ← count_or]
        · congr 1
          funext τ
          show evalAll R τ = ((Con.eval [f] τ && evalAll R τ) || (Con.eval [f.not] τ && evalAll R τ))
          generalize evalAll R τ = r
          simp only [Con.eval, List.any_cons, List.any_nil, Form.eval_not]
          cases f.eval τ <;> simp
        · intro τ
          show ((Con.eval [f] τ && _) && (Con.eval [f.not] τ && _)) = _
          simp only [Con.eval, List.any_cons, List.any_nil, Form.eval_not]
          cases f.eval τ <;> simp
      · cases h
    · cases h
  | .sub i without fails, _, V, R, k, h, hf, ho, σ => by
    unfold Tree.run at h
    split at h
    · rename_i c hc
      simp only at h
      split at h
      · rename_i a b ha hb
        cases h
        have ho' : Over V (R.eraseIdx i) := fun d hd => ho d (mem_erase hd)
        have hw := Tree.run_ok hE ha hf ho' σ
        have hn := Tree.run_ok hE hb hf (fun d hd g hg v m => by
          cases List.mem_append.mp hd with
          | inr hd => exact ho' d hd g hg v m
          | inl hd =>
            obtain ⟨e, he, rfl⟩ := List.mem_map.mp hd
            cases List.mem_singleton.mp hg
            exact ho c (mem_get hc) e he v m) σ
        have : count V (evalAll (R.eraseIdx i)) σ = count V (evalAll R) σ +
            count V (evalAll (c.map (fun f => [f.not]) ++ R.eraseIdx i)) σ := by
          rw [← count_or]
          · congr 1
            funext τ
            rw [evalAll_erase hc, evalAll_fails]
            cases c.eval τ <;> simp
          · intro τ
            rw [evalAll_erase hc, evalAll_fails]
            cases c.eval τ <;> simp
        omega
      · cases h
    · cases h
  | .parts vs first second, _, V, R, k, h, hf, ho, σ => by
    unfold Tree.run at h
    simp only at h
    split at h
    · rename_i hs
      split at h
      · rename_i a b ha hb
        cases h
        have o1 : Over (V.filter (member (table V vs))) (R.filter (·.within (member (table V vs)))) := fun c hc f hf v hv =>
          List.mem_filter.mpr ⟨ho c (List.mem_filter.mp hc).1 f hf v hv,
            Con.within_iff.mp (List.mem_filter.mp hc).2 f hf v hv⟩
        have o2 : Over (V.filter fun v => !member (table V vs) v)
            (R.filter fun c => !c.within (member (table V vs))) := fun c hc f hf v hv =>
          List.mem_filter.mpr ⟨ho c (List.mem_filter.mp hc).1 f hf v hv,
            Con.within_iff.mp (List.all_eq_true.mp hs c hc) f hf v hv⟩
        have h1 := Tree.run_ok hE ha (hf.filter _) o1
        have h2 := Tree.run_ok hE hb (hf.filter _) o2
        have := (Counts.mk o1.dep h1).and (Counts.mk o2.dep h2) (fun v hv hw => by
          have a := (List.mem_filter.mp hv).2
          have b := (List.mem_filter.mp hw).2
          rw [a] at b; cases b)
        rw [count_perm (perm_partition (member (table V vs)) V), ← this.cnt σ]
        congr 1
        funext τ
        apply Bool.eq_iff_iff.mpr
        simp only [Bool.and_eq_true, evalAll_iff]
        constructor
        · intro h
          exact ⟨fun c hc => h c (List.mem_filter.mp hc).1, fun c hc => h c (List.mem_filter.mp hc).1⟩
        · rintro ⟨h1, h2⟩ c hc
          cases e : c.within (member (table V vs))
          · exact h2 c (List.mem_filter.mpr ⟨hc, by simp [e]⟩)
          · exact h1 c (List.mem_filter.mpr ⟨hc, e⟩)
      · cases h
    · cases h
  | .cube C yes no, _, V, R, k, h, hf, ho, σ => by
    unfold Tree.run at h
    split at h
    · rename_i hv
      have hv : ∀ f ∈ C, ∀ v ∈ f.vars, v ∈ V := fun f hf v m => by
        simpa using List.all_eq_true.mp (List.all_eq_true.mp hv f hf) v m
      split at h
      · rename_i a b ha hb
        cases h
        rw [count_cube C, Tree.run_ok hE ha hf (cubeYes_over hv ho),
          Tree.run_ok hE hb hf (cubeNo_over hv ho)]
      · cases h
    · cases h
  | .refute steps, _, V, R, k, h, hf, ho, σ => Refute.sound steps V R k h hf ho σ
  | .use j images, _, V, R, k, h, hf, ho, σ => useLemma_sound hE j images V R k h hf ho σ
  | .elims xs t, _, V, R, k, h, hf, ho, σ => by
    unfold Tree.run at h
    split at h
    · rename_i V' R' e
      obtain ⟨hf', ho', same⟩ := elimBatch_ok e hf ho
      rw [same σ]
      exact Tree.run_ok hE h hf' ho' σ
    · cases h
  | .step s t, _, V, R, k, h, hf, ho, σ => by
    unfold Tree.run at h
    split at h
    · rename_i V' R' e
      obtain ⟨hf', ho', same⟩ := Rule.run_ok e hf ho
      rw [same σ]
      exact Tree.run_ok hE h hf' ho' σ
    · cases h
  | .tables e, _, V, R, k, h, hf, ho, σ => Elim.sound e V R k h hf ho σ
  | .sweep s, _, V, R, k, h, hf, ho, σ => Sweep.sound s V R k h hf ho σ
  | .domains d, _, V, R, k, h, hf, ho, σ => Domains.sound d V R k h hf ho σ
  | .color c, _, V, R, k, h, hf, ho, σ => Color.sound c V R k h hf ho σ
  | .blocks b, _, V, R, k, h, hf, ho, σ => Blocks.sound b V R k h hf ho σ
  | .bulk b, _, V, R, k, h, hf, ho, σ => Bulk.sound b V R k h hf ho σ
  | .orbit o i t, _, V, R, k, h, hf, ho, σ =>
    Orbit.run_ok h (fun _ _ e o' => Tree.run_ok hE e hf o') hf ho σ
  | .orbitRest o t rest, _, V, R, k, h, hf, ho, σ =>
    Orbit.runRest_ok h (fun _ _ e o' => Tree.run_ok hE e hf o') (fun _ _ e o' => Tree.run_ok hE e hf o') hf ho σ
  | .binom o subs, _, V, R, k, h, hf, ho, σ =>
    Binom.run_ok h (fun _ _ _ e o' => Tree.run_ok hE e hf o') hf ho σ
  | .weaken keep t, _, V, R, k, h, hf, ho, σ =>
    Weaken.run_ok h (fun _ _ e o' => Tree.run_ok hE e hf o') ho σ
  | .pick t _, 0, V, R, k, h, hf, ho, σ => Tree.run_ok (t := t) hE h hf ho σ
  | .pick _ ts, n + 1, V, R, k, h, hf, ho, σ => Tree.run_ok (t := ts) (nth := n) hE h hf ho σ

theorem Tree.sound {E : Array Lemma} (hE : EnvOk E) (t : Tree) : Sound (t.run E 0) :=
  fun _ _ _ h hf ho σ => Tree.run_ok hE h hf ho σ

theorem fresh_upTo (n : Nat) : Fresh (upTo n) := fresh_range n

theorem Stated.check_ok {E : Array Lemma} (hE : EnvOk E) {s : Stated} {L : Lemma} (h : s.check E = some L) : L.Holds := by
  unfold Stated.check at h
  split at h
  · rename_i hw
    have ho : Over (upTo s.size) s.cons := fun c hc f hf v hv => by
      have := Con.within_iff.mp (List.all_eq_true.mp hw c hc) f hf v hv
      simp only [Bool.and_eq_true, decide_eq_true_eq] at this
      exact List.mem_map.mpr ⟨v - 1, mem_range (by omega), by omega⟩
    split at h
    · rename_i k hk
      cases h
      exact ⟨ho, Tree.run_ok hE hk (fresh_upTo _) ho⟩
    · cases h
  · cases h

theorem addLemmas_ok :
    ∀ {ss : List (Stated)} {E E' : Array Lemma}, EnvOk E → addLemmas ss E = some E' → EnvOk E'
  | [], _, _, hE, h => by cases h; exact hE
  | s :: ss, E, E', hE, h => by
    unfold addLemmas at h
    split at h
    · rename_i L hL
      refine addLemmas_ok (fun j M hj => ?_) h
      rw [Array.get?_push] at hj
      by_cases e : j = E.size
      · rw [if_pos e] at hj; cases hj; exact Stated.check_ok hE hL
      · rw [if_neg e] at hj; exact hE j M hj
    · cases h

theorem runProof_sound (ss : List (Stated)) (t : Tree) : Sound (runProof ss t) := by
  intro V R k h
  unfold runProof at h
  split at h
  · rename_i E hE
    exact Tree.sound (addLemmas_ok (fun j L hj => absurd (lt_of_get hj) (Nat.not_lt_zero _)) hE) t V R k h
  · cases h

private def tree (t : Tree) := t.run #[] 0
private def xor3 : List Con := [[⟨[1, 2, 3], false⟩]]
private def ors : List Con := [[⟨[1], false⟩, ⟨[2], false⟩], [⟨[3], false⟩, ⟨[4], true⟩]]

#guard tree (.elim 1 0 .done) [1, 2, 3] xor3 = some 4
#guard tree (.elim 4 0 .done) [1, 2, 3, 4] xor3 = none
#guard tree .done [1, 2, 3] xor3 = none
#guard tree .zero [1, 2, 3] xor3 = none
#guard tree .zero [1] [[]] = some 0
-- x1 + x2 = 1 and x1 + x2 = 0
#guard tree (.elim 1 0 .zero) [1, 2] [[⟨[1, 2], false⟩], [⟨[1, 2], true⟩]] = some 0
#guard tree (.elim 1 0 (.elim 2 0 .done)) [1, 2] [[⟨[1, 2], false⟩], [⟨[1, 2], false⟩]] = none
-- x1 or x2: all minus both false
#guard tree (.sub 0 .done (.elim 1 0 (.elim 2 0 .done))) [1, 2] (ors.take 1) = some 3
#guard tree (.parts [1, 2] (.sub 0 .done (.elim 1 0 (.elim 2 0 .done)))
  (.sub 0 .done (.elim 3 0 (.elim 4 0 .done)))) [1, 2, 3, 4] ors = some 9
#guard tree (.parts [1] .done .done) [1, 2, 3, 4] ors = none
#guard tree (.split ⟨[1], false⟩ (.elim 1 0 .done) (.elim 1 0 (.elim 2 0 .done))) [1, 2] (ors.take 1) = some 3
#guard tree (.split ⟨[5], false⟩ .done .done) [1, 2] [] = none

#guard tree (.elims [(1, 0), (4, 1)] .done) [1, 2, 3, 4] (xor3 ++ [[⟨[2, 4], false⟩]]) = some 4
#guard tree (.elims [(1, 0), (2, 1)] .done) [1, 2, 3, 4] (xor3 ++ [[⟨[2, 4], false⟩]]) = none
#guard tree (.tables ⟨0, [1, 2, 3, 4]⟩) [1, 2, 3, 4] ors = some 9
#guard tree (.tables ⟨0, [1, 2, 3]⟩) [1, 2, 3, 4] ors = none

#guard tree (.sweep ⟨[4, 1, 2, 3]⟩) [1, 2, 3, 4] ors = some 9
#guard tree (.sweep ⟨[1, 2, 3]⟩) [1, 2, 3, 4] ors = none
#guard tree (.step (.unused [3]) (.elims [(1, 0)] .done)) [1, 2, 3] ([⟨[1], false⟩] :: xor3) = some 2
#guard tree (.step (.unused [3]) .done) [1, 2, 3] ([⟨[3], false⟩] :: xor3) = none
#guard tree (.step .units .done) [1, 2, 3, 4] [[⟨[1, 2], false⟩], [⟨[1], true⟩]] = some 4
#guard tree (.step .units .done) [1, 2, 3, 4] ([⟨[1], true⟩] :: xor3) = none
#guard tree (.step .units .zero) [1, 2] [[⟨[1, 2], false⟩], [⟨[1], true⟩], [⟨[2], true⟩]] = some 0

private def three : Orbit := ⟨[[(1, 2, false), (2, 1, false)], [(2, 3, false), (3, 2, false)]], ⟨[1], false⟩,
  [⟨⟨[2], false⟩, 0, 0, [1]⟩, ⟨⟨[3], false⟩, 0, 1, [3, 2]⟩]⟩
private def excl : List Con := [[1, 2], [1, 3], [2, 3]].map (·.map fun v => ⟨[v], true⟩)
private def some3 : Con := [1, 2, 3].map fun v => ⟨[v], false⟩
#guard tree (.orbit three 0 (.tables ⟨0, [1, 2, 3]⟩)) [1, 2, 3] (some3 :: excl) = some 3
#guard tree (.orbit three 1 (.tables ⟨0, [1, 2, 3]⟩)) [1, 2, 3] (some3 :: excl) = none
#guard tree (.orbitRest three (.tables ⟨0, [1, 2, 3]⟩) (.tables ⟨0, [1, 2, 3]⟩)) [1, 2, 3]
  ([⟨[1, 2, 3], true⟩, ⟨[1, 2, 3], false⟩] :: excl) = some 4
private def units : Tree := .elims [(1, 0), (2, 1), (3, 2)] .done
#guard tree (.binom ⟨some3, three.syms⟩ (.pick .done (.pick .done (.pick .done .done)))) [1, 2, 3] [some3] = none
#guard tree (.binom ⟨some3, three.syms⟩ (.pick (.elims [(1, 0), (2, 1), (3, 2)] .zero) (.pick units (.pick units units))))
  [1, 2, 3] [some3] = some 7

private def L (v : Nat) : Form := ⟨[v], false⟩
private def N (v : Nat) : Form := ⟨[v], true⟩
private def run := runProof
private def p (v : Nat) : Lit := ⟨v, true⟩
private def n (v : Nat) : Lit := ⟨v, false⟩
private def or2 : Stated := ⟨2, [[L 1, L 2]], .sub 0 .done (.elim 1 0 (.elim 2 0 .done))⟩
private def two : List Con := [[N 7, L 5], [L 2, L 9]]
private def V : List Nat := [2, 5, 7, 9]

#guard run [or2] (.parts [2, 9] (.use 0 [p 2, p 9]) (.use 0 [p 5, n 7])) V two = some 9
#guard run [or2] (.parts [2, 9] (.use 0 [p 9, p 2]) (.use 0 [n 7, p 5])) V two = some 9
#guard run [or2] (.parts [2, 9] (.use 0 [p 2, p 9]) (.use 0 [p 5, p 7])) V two = none
#guard run [or2] (.parts [2, 9] (.use 0 [p 2, p 2]) (.use 0 [p 5, n 7])) V two = none
#guard run [or2] (.parts [2, 9] (.use 0 [p 2]) (.use 0 [p 5, n 7])) V two = none
#guard run [or2] (.parts [2, 9] (.use 1 [p 2, p 9]) (.use 0 [p 5, n 7])) V two = none
#guard run [] (.use 0 [p 1, p 2]) [1, 2] [[L 1, L 2]] = none
#guard run [or2] (.use 0 [p 1, p 2]) [1, 2, 3] [[L 1, L 2]] = none
#guard run [or2] (.use 0 [p 1, p 2]) [1, 2] [[L 1, L 2], [L 1]] = none
#guard run [or2] (.use 0 [p 1, p 2]) [1, 2] [[L 2, L 1, L 2], [L 1, L 2]] = some 3
-- a lemma that uses another
#guard run [or2, ⟨4, [[L 1, L 2], [L 3, N 4]], .parts [1, 2] (.use 0 [p 1, p 2]) (.use 0 [p 3, n 4])⟩]
  (.use 1 [p 2, p 5, p 9, n 7]) V two = none
#guard run [or2, ⟨4, [[L 1, L 2], [L 3, N 4]], .parts [1, 2] (.use 0 [p 1, p 2]) (.use 0 [p 3, n 4])⟩]
  (.use 1 [p 2, p 9, p 5, p 7]) V two = some 9
-- a lemma with a variable out of range, and one that uses itself
#guard run [⟨1, [[L 1, L 2]], .sub 0 .done (.elim 1 0 (.elim 2 0 .done))⟩] .done [1] [] = none
#guard run [⟨2, [], .use 0 [p 1, p 2]⟩] .done [1] [] = none
-- parity: flipping two variables of three changes nothing, flipping one does
private def par : Stated := ⟨3, [[⟨[1, 2, 3], false⟩], [L 1, L 2]], .elim 3 0 (.use 0 [p 1, p 2])⟩
#guard run [or2, par] (.use 1 [n 6, n 4, p 5]) [4, 5, 6] [[N 4, N 6], [⟨[4, 5, 6], false⟩]] = some 3
#guard run [or2, par] (.use 1 [n 6, p 4, p 5]) [4, 5, 6] [[L 4, N 6], [⟨[4, 5, 6], false⟩]] = none
#guard run [or2, par] (.use 1 [n 6, p 4, p 5]) [4, 5, 6] [[L 4, N 6], [⟨[4, 5, 6], true⟩]] = some 3

private def neq : List Con := [[L 1, L 2], [N 1, N 2]]
private def one : Tree := .elim 1 0 (.elim 2 0 .done)
private def rest : List RupStep := [⟨[p 1], [0, 2]⟩, ⟨[], [4, 1, 3]⟩]
#guard run [] (.cube [L 1, N 2] one (.cube [N 1, L 2] one (.refute rest))) [1, 2] neq = some 2
-- a case is missing, a case not over the variables
#guard run [] (.cube [L 1, N 2] one (.refute rest)) [1, 2] neq = none
#guard run [] (.cube [L 3] one (.refute rest)) [1, 2] neq = none

end Certify
