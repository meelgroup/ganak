-- SPDX-License-Identifier: MIT

/-
Rule `E` of count proofs: many eliminations with parity equations in one pass over the constraints.
Each variable that an equation determines is replaced everywhere.
-/
import Certify.Parity
import Certify.Marks

namespace Certify

/-! ### Sums of many forms -/

def Form.add (f g : Form) : Form := ⟨symDiff [] f.vars g.vars, xor f.flip g.flip⟩

def addPairs : List Form → List Form → List Form
  | acc, [] => acc
  | acc, [f] => f :: acc
  | acc, f :: g :: l => addPairs (f.add g :: acc) l

theorem addPairs_length : ∀ (l acc : List Form), 2 * (addPairs acc l).length ≤ 2 * acc.length + l.length + 1
  | [], acc => by simp only [addPairs, List.length_nil]; omega
  | [f], acc => by simp only [addPairs, List.length_cons, List.length_nil]; omega
  | f :: g :: l, acc => by
    have := addPairs_length l (f.add g :: acc)
    simp only [addPairs, List.length_cons] at *; omega

def sumForms : List Form → Form
  | [] => ⟨[], false⟩
  | [f] => f
  | f :: g :: l => sumForms (addPairs [] (f :: g :: l))
termination_by l => l.length
decreasing_by
  simp_wf
  have := addPairs_length (f :: g :: l) []
  simp only [List.length_cons, List.length_nil] at *; omega

def xorAll (σ : Assign) : List Form → Bool
  | [] => false
  | f :: l => xor (f.eval σ) (xorAll σ l)

theorem Form.eval_add (f g : Form) (σ : Assign) : (f.add g).eval σ = xor (f.eval σ) (g.eval σ) := by
  unfold Form.eval Form.add
  simp only [symDiff_parity, parity]
  cases parity σ f.vars <;> cases parity σ g.vars <;> cases f.flip <;> cases g.flip <;> rfl

theorem addPairs_eval (σ : Assign) : ∀ l acc : List Form,
    xorAll σ (addPairs acc l) = xor (xorAll σ acc) (xorAll σ l)
  | [], acc => by simp [addPairs, xorAll]
  | [f], acc => by simp only [addPairs, xorAll]; cases f.eval σ <;> cases xorAll σ acc <;> rfl
  | f :: g :: l, acc => by
    simp only [addPairs, addPairs_eval σ l, xorAll, Form.eval_add]
    cases f.eval σ <;> cases g.eval σ <;> cases xorAll σ acc <;> cases xorAll σ l <;> rfl

theorem sumForms_eval (σ : Assign) (l : List Form) : (sumForms l).eval σ = xorAll σ l := by
  induction l using sumForms.induct with
  | case1 => unfold sumForms; rfl
  | case2 f => unfold sumForms; simp [xorAll]
  | case3 f g l ih => unfold sumForms; rw [ih, addPairs_eval]; simp [xorAll]

theorem addPairs_mem {z : Nat} : ∀ {l acc : List Form}, (∃ f ∈ addPairs acc l, z ∈ f.vars) →
    (∃ f ∈ acc, z ∈ f.vars) ∨ ∃ f ∈ l, z ∈ f.vars
  | [], acc, h => .inl h
  | [f], acc, ⟨k, hk, hz⟩ => by
    cases List.mem_cons.mp hk with
    | inl e => exact .inr ⟨f, List.mem_cons_self _ _, e ▸ hz⟩
    | inr h => exact .inl ⟨k, h, hz⟩
  | f :: g :: l, acc, h => by
    cases addPairs_mem (l := l) h with
    | inr h => obtain ⟨k, hk, hz⟩ := h; exact .inr ⟨k, List.mem_cons_of_mem _ (List.mem_cons_of_mem _ hk), hz⟩
    | inl h =>
      obtain ⟨k, hk, hz⟩ := h
      cases List.mem_cons.mp hk with
      | inr h => exact .inl ⟨k, h, hz⟩
      | inl e =>
        subst e
        cases (symDiff_mem [] _ _ hz).resolve_left (List.not_mem_nil z) with
        | inl h => exact .inr ⟨f, List.mem_cons_self _ _, h⟩
        | inr h => exact .inr ⟨g, List.mem_cons_of_mem _ (List.mem_cons_self _ _), h⟩

theorem sumForms_mem {z : Nat} (l : List Form) (h : z ∈ (sumForms l).vars) : ∃ f ∈ l, z ∈ f.vars := by
  induction l using sumForms.induct with
  | case1 => unfold sumForms at h; cases h
  | case2 f => unfold sumForms at h; exact ⟨f, List.mem_cons_self _ _, h⟩
  | case3 f g l ih =>
    unfold sumForms at h
    cases addPairs_mem (ih h) with
    | inl h => obtain ⟨k, hk, _⟩ := h; cases hk
    | inr h => exact h

/-! ### The rule -/

/-- For each variable of the batch, the form that gives its value. -/
abbrev Defs := Array (Option Form)

def look (a : Defs) (x : Nat) : Option Form := a.getD x none

def Form.batch (a : Defs) (f : Form) : Form :=
  match f.vars.filterMap (look a) with
  | [] => f
  | gs => sumForms (f :: gs.map Form.not)

/-- The definitions, and which constraints they are. -/
def readDefs (R : Array Con) : List (Nat × Nat) → Defs → Array Bool → Option (Defs × Array Bool)
  | [], a, u => some (a, u)
  | (x, i) :: xs, a, u =>
    match R[i]? with
    | some [g] =>
      if h : x < a.size then
        if occurs x g.vars = 1 ∧ look a x = none then readDefs R xs (a.set ⟨x, h⟩ (some g)) (u.setD i true)
        else none
      else none
    | _ => none

def dropUsed (u : Array Bool) : Nat → List Con → List Con → List Con
  | _, acc, [] => acc.reverse
  | j, acc, c :: R => dropUsed u (j + 1) (if member u j then acc else c :: acc) R

def batchAll (a : Defs) : List Con → List Con → List Con
  | acc, [] => acc.reverse
  | acc, c :: R =>
    match norm [] (c.map (Form.batch a)) with
    | some d => batchAll a (d :: acc) R
    | none => batchAll a acc R

def lone (a : Defs) (x : Nat) : Bool :=
  match look a x with
  | some g => g.vars.all fun y => y == x || (look a y).isNone
  | none => true

/-- Eliminates each `x` with its constraint `i`, for all `(x, i)` of `xs`. -/
def elimBatch (xs : List (Nat × Nat)) (V : List Nat) (R : List Con) : Option (List Nat × List Con) :=
  let A := ofList R
  match readDefs A xs (mkArray (V.foldl max 0 + 1) none) (mkArray A.size false) with
  | none => none
  | some (a, u) =>
    let V' := V.filter fun v => !(look a v).isSome
    let R' := batchAll a [] (dropUsed u 0 [] R)
    if V.all (lone a) ∧ V'.length + xs.length = V.length ∧ R'.all (·.within fun v => !(look a v).isSome) then
      some (V', R')
    else none

/-! ### The arrays -/

theorem look_set {a : Defs} {x y : Nat} {o : Option Form} (h : x < a.size) :
    look (a.set ⟨x, h⟩ o) y = if x = y then o else look a y := by
  unfold look Array.getD
  by_cases hy : y < a.size
  · rw [dif_pos (by rw [Array.size_set]; exact hy), dif_pos hy]
    exact Array.get_set a ⟨x, h⟩ y hy o
  · rw [dif_neg (by rw [Array.size_set]; exact hy), dif_neg hy, if_neg fun e : x = y => hy (e ▸ h)]

theorem look_empty (n x : Nat) : look (mkArray n none) x = none := by
  unfold look Array.getD; split
  · exact Array.getElem_mkArray n none _
  · rfl

theorem member_empty (n x : Nat) : member (mkArray n false) x = false := by
  unfold member Array.getD; split
  · exact Array.getElem_mkArray n false _
  · rfl

theorem member_setD {u : Array Bool} {i j : Nat} (h : member (u.setD i true) j = true) :
    j = i ∨ member u j = true := by
  unfold Array.setD at h
  split at h
  · rename_i hi
    by_cases e : i = j
    · exact .inl e.symm
    · right
      unfold member Array.getD at *
      split at h
      · rename_i hj
        rw [Array.size_set] at hj
        rw [dif_pos hj]
        have := Array.get_set u ⟨i, hi⟩ j hj true
        rw [if_neg e] at this
        exact this.symm.trans h
      · cases h
  · exact .inr h

structure Read (R : List Con) (a : Defs) (u : Array Bool) : Prop where
  defs : ∀ x g, look a x = some g → [g] ∈ R ∧ occurs x g.vars = 1
  used : ∀ j, member u j = true → ∃ x g, look a x = some g ∧ R[j]? = some [g]

theorem readDefs_ok {R : List Con} {a' : Defs} {u' : Array Bool} : ∀ {xs : List (Nat × Nat)} {a : Defs}
    {u : Array Bool}, readDefs (ofList R) xs a u = some (a', u') → Read R a u → Read R a' u'
  | [], a, u, h, r => by cases h; exact r
  | (x, i) :: xs, a, u, h, r => by
    unfold readDefs at h
    split at h
    · rename_i g hg
      have hg : R[i]? = some [g] := by
        rw [ofList_eq, Array.getElem?_eq_data_get?] at hg; simpa using hg
      split at h
      · rename_i hx
        split at h
        · rename_i hc
          refine readDefs_ok h ⟨fun y k hk => ?_, fun j hj => ?_⟩
          · rw [look_set hx] at hk
            by_cases e : x = y
            · rw [if_pos e] at hk; cases hk; exact e ▸ ⟨mem_get hg, hc.1⟩
            · rw [if_neg e] at hk; exact r.defs y k hk
          · cases member_setD hj with
            | inl e => exact ⟨x, g, by rw [look_set hx, if_pos rfl], e ▸ hg⟩
            | inr hj =>
              obtain ⟨y, k, hy, hk⟩ := r.used j hj
              refine ⟨y, k, ?_, hk⟩
              rw [look_set hx, if_neg fun e => ?_]
              · exact hy
              · rw [← e, hc.2] at hy; cases hy
        · cases h
      · cases h
    · cases h

/-! ### The constraints -/

theorem dropUsed_mem {u : Array Bool} {c : Con} : ∀ {R acc : List Con} {j : Nat}, c ∈ dropUsed u j acc R →
    c ∈ acc ∨ c ∈ R
  | [], acc, _, h => .inl (List.mem_reverse.mp h)
  | d :: R, acc, j, h => by
    unfold dropUsed at h
    cases dropUsed_mem h with
    | inr h => exact .inr (List.mem_cons_of_mem _ h)
    | inl h =>
      split at h
      · exact .inl h
      · cases List.mem_cons.mp h with
        | inl e => exact .inr (e ▸ List.mem_cons_self _ _)
        | inr h => exact .inl h

theorem dropUsed_eval {u : Array Bool} {σ : Assign} : ∀ {R acc : List Con} {j : Nat},
    (∀ k c, R[k]? = some c → member u (j + k) = true → c.eval σ = true) →
    evalAll (dropUsed u j acc R) σ = (evalAll acc σ && evalAll R σ)
  | [], acc, _, _ => by simp only [dropUsed, evalAll_reverse]; simp [evalAll]
  | c :: R, acc, j, h => by
    unfold dropUsed
    rw [dropUsed_eval fun k d hd hm => h (k + 1) d (by simpa using hd) (by
      rw [← hm]; congr 1; omega)]
    have hc : evalAll (c :: R) σ = (c.eval σ && evalAll R σ) := rfl
    rw [hc]
    split
    · rename_i hm
      rw [h 0 c (by simp) hm]; simp
    · show ((c.eval σ && evalAll acc σ) && _) = _
      cases c.eval σ <;> cases evalAll acc σ <;> rfl

theorem xorAll_not {σ : Assign} : ∀ {gs : List Form}, (∀ g ∈ gs, g.eval σ = true) →
    xorAll σ (gs.map Form.not) = false
  | [], _ => rfl
  | g :: gs, h => by
    show xor (g.not.eval σ) (xorAll σ (gs.map Form.not)) = false
    rw [Form.eval_not, h g (List.mem_cons_self _ _), xorAll_not fun k m => h k (List.mem_cons_of_mem _ m)]; rfl

theorem Form.batch_eval {a : Defs} {σ : Assign} (h : ∀ x g, look a x = some g → g.eval σ = true) (f : Form) :
    (f.batch a).eval σ = f.eval σ := by
  unfold Form.batch
  split
  · rfl
  · rw [sumForms_eval]
    show xor (f.eval σ) _ = _
    rw [xorAll_not fun g m => ?_]
    · simp
    · obtain ⟨x, _, hx⟩ := (List.mem_filterMap _ _).mp m
      exact h x g hx

theorem Form.batch_mem {a : Defs} {z : Nat} {f : Form} (h : z ∈ (f.batch a).vars) :
    z ∈ f.vars ∨ ∃ x g, look a x = some g ∧ z ∈ g.vars := by
  unfold Form.batch at h
  split at h
  · exact .inl h
  · obtain ⟨k, hk, hz⟩ := sumForms_mem _ h
    cases List.mem_cons.mp hk with
    | inl e => exact .inl (e ▸ hz)
    | inr hk =>
      obtain ⟨g, hg, rfl⟩ := List.mem_map.mp hk
      obtain ⟨x, _, hx⟩ := (List.mem_filterMap _ _).mp hg
      exact .inr ⟨x, g, hx, hz⟩

theorem batchAll_eval {a : Defs} {σ : Assign} (h : ∀ x g, look a x = some g → g.eval σ = true) :
    ∀ R acc : List Con, evalAll (batchAll a acc R) σ = (evalAll acc σ && evalAll R σ)
  | [], acc => by simp only [batchAll, evalAll_reverse]; simp [evalAll]
  | c :: R, acc => by
    have hn := norm_eval σ (c.map (Form.batch a)) []
    have hm : Con.eval (c.map (Form.batch a)) σ = Con.eval c σ := by
      unfold Con.eval
      induction c with
      | nil => rfl
      | cons f c ih => simp only [List.map_cons, List.any_cons, Form.batch_eval h, ih (norm_eval σ _ [])]
    rw [hm] at hn
    have hc : evalAll (c :: R) σ = (c.eval σ && evalAll R σ) := rfl
    unfold batchAll
    split
    · rename_i d hd
      rw [hd] at hn
      have hn : Con.eval d σ = c.eval σ := by simpa [Con.eval, optEval] using hn
      rw [batchAll_eval h R (d :: acc), hc]
      show ((Con.eval d σ && evalAll acc σ) && _) = _
      rw [hn]
      cases c.eval σ <;> cases evalAll acc σ <;> rfl
    · rename_i hd
      rw [hd] at hn
      have hn : c.eval σ = true := by simpa [Con.eval, optEval] using hn.symm
      rw [batchAll_eval h R acc, hc, hn]; simp

theorem batchAll_over {a : Defs} {V : List Nat} (h : ∀ x g, look a x = some g → ∀ v ∈ g.vars, v ∈ V) :
    ∀ {R acc : List Con}, Over V acc → Over V R → Over V (batchAll a acc R)
  | [], acc, ha, _ => fun c hc => ha c (List.mem_reverse.mp hc)
  | c :: R, acc, ha, hr => by
    have hr' : Over V R := fun d hd => hr d (List.mem_cons_of_mem _ hd)
    unfold batchAll
    split
    · rename_i d hd
      refine batchAll_over h (fun e he f hf v hv => ?_) hr'
      cases List.mem_cons.mp he with
      | inr he => exact ha e he f hf v hv
      | inl e =>
        subst e
        obtain ⟨o, ho, rfl⟩ := List.mem_map.mp ((norm_mem hd hf).resolve_left (List.not_mem_nil f))
        cases Form.batch_mem hv with
        | inl hv => exact hr c (List.mem_cons_self _ _) o ho v hv
        | inr hv => obtain ⟨x, g, hx, hv⟩ := hv; exact h x g hx v hv
    · exact batchAll_over h ha hr'

/-! ### Counting -/

/-- `G x` gives the value of `x`, from variables outside of `E`. -/
theorem count_batch {G : Nat → Form} {V : List Nat} {h' : Assign → Bool} : ∀ {E : List Nat} {h : Assign → Bool},
    Fresh E → (∀ x ∈ E, x ∉ V) → (∀ x ∈ E, occurs x (G x).vars = 1) →
    (∀ x ∈ E, ∀ y ∈ E, y ∈ (G x).vars → y = x) →
    (∀ σ, (∀ x ∈ E, (G x).eval σ = true) → h σ = h' σ) →
    (∀ x ∈ E, ∀ σ b, h' (upd σ x b) = h' σ) →
    ∀ σ, count (E ++ V) (fun σ => E.all (fun x => (G x).eval σ) && h σ) σ = count V h' σ
  | [], h, _, _, _, _, same, _, σ => by
    show count V (fun σ => true && h σ) σ = _
    congr 1; funext τ; rw [Bool.true_and]; exact same τ fun _ m => by cases m
  | x :: E, h, hf, hv, once, own, same, indep, σ => by
    have hx := List.mem_cons_self x E
    have up : ∀ {y}, y ∈ E → y ∈ x :: E := List.mem_cons_of_mem _
    have ih := count_batch (V := V) (E := E) (h := h') hf.2 (fun y m => hv y (up m)) (fun y m => once y (up m))
      (fun y m z n => own y (up m) z (up n)) (fun _ _ => rfl) (fun y m => indep y (up m)) σ
    rw [← ih]
    have e : (fun σ => (x :: E).all (fun x => (G x).eval σ) && h σ) =
        fun σ => (G x).eval σ && (E.all (fun x => (G x).eval σ) && h σ) := funext fun τ => by
      simp only [List.all_cons, Bool.and_assoc]
    rw [e]
    refine count_elim (fun m => ?_) (once x hx) (fun τ hτ => ?_) (fun τ b => ?_) σ
    · cases List.mem_append.mp m with
      | inl m => exact hf.1 m
      | inr m => exact hv x hx m
    · cases ha : E.all fun x => (G x).eval τ
      · rfl
      · rw [same τ fun y m => ?_]
        cases List.mem_cons.mp m with
        | inl e => exact e ▸ hτ
        | inr m => exact List.all_eq_true.mp ha y m
    · rw [indep x hx]
      congr 1
      apply Bool.eq_iff_iff.mpr
      have ag : ∀ y ∈ E, (G y).eval (upd τ x b) = (G y).eval τ := fun y m => by
        unfold Form.eval
        rw [parity_upd_other fun n => hf.1 (own y (up m) x hx n ▸ m)]
      simp only [List.all_eq_true]
      exact ⟨fun h y m => ag y m ▸ h y m, fun h y m => (ag y m).symm ▸ h y m⟩

theorem elimBatch_ok {xs : List (Nat × Nat)} {V : List Nat} {R : List Con} {V' : List Nat} {R' : List Con}
    (h : elimBatch xs V R = some (V', R')) (hf : Fresh V) (ho : Over V R) :
    Fresh V' ∧ Over V' R' ∧ ∀ σ, count V (evalAll R) σ = count V' (evalAll R') σ := by
  unfold elimBatch at h
  simp only at h
  split at h
  · cases h
  · rename_i a u hr
    split at h
    · rename_i hc
      obtain ⟨hl, _, hw⟩ := hc
      cases h
      have r := readDefs_ok hr ⟨fun x g h => (by rw [look_empty] at h; cases h),
        fun j h => by rw [member_empty] at h; cases h⟩
      have gv : ∀ x g, look a x = some g → ∀ v ∈ g.vars, v ∈ V := fun x g hg v hv =>
        ho _ (r.defs x g hg).1 g (List.mem_cons_self _ _) v hv
      have xv : ∀ x g, look a x = some g → x ∈ V := fun x g hg => by
        refine gv x g hg x ?_
        by_cases m : x ∈ g.vars
        · exact m
        · have h1 := (r.defs x g hg).2
          have h0 : ∀ l : List Nat, x ∉ l → occurs x l = 0 := by
            intro l; induction l with
            | nil => intro _; rfl
            | cons v l ih =>
              intro m
              unfold occurs
              rw [if_neg fun e : v = x => m (e ▸ List.mem_cons_self _ _), ih fun n => m (List.mem_cons_of_mem _ n)]
          rw [h0 _ m] at h1; cases h1
      have hw : ∀ c ∈ batchAll a [] (dropUsed u 0 [] R), ∀ f ∈ c, ∀ v ∈ f.vars, (!(look a v).isSome) = true :=
        fun c hc => Con.within_iff.mp (List.all_eq_true.mp hw c hc)
      have od : Over V (dropUsed u 0 [] R) := fun c hc =>
        ho c ((dropUsed_mem hc).resolve_left (List.not_mem_nil c))
      have ob := batchAll_over gv (fun c hc => absurd hc (List.not_mem_nil c)) od
      refine ⟨hf.filter _, fun c hc f hf v hv => List.mem_filter.mpr ⟨ob c hc f hf v hv, hw c hc f hf v hv⟩,
        fun σ => ?_⟩
      let G : Nat → Form := fun x => (look a x).getD ⟨[], true⟩
      have hE : ∀ x, x ∈ V.filter (fun v => (look a v).isSome) → look a x = some (G x) := fun x m => by
        have := (List.mem_filter.mp m).2
        show _ = some ((look a x).getD _)
        cases e : look a x with
        | none => rw [e] at this; cases this
        | some g => rfl
      have eE : ∀ x g, look a x = some g → x ∈ V.filter (fun v => (look a v).isSome) ∧ G x = g := fun x g hg =>
        ⟨List.mem_filter.mpr ⟨xv x g hg, by rw [hg]; rfl⟩, by show (look a x).getD _ = g; rw [hg]; rfl⟩
      rw [count_perm (perm_partition (fun v => (look a v).isSome) V)]
      have e : evalAll R = fun σ => (V.filter fun v => (look a v).isSome).all (fun x => (G x).eval σ) &&
          evalAll (dropUsed u 0 [] R) σ := funext fun τ => by
        cases ha : (V.filter fun v => (look a v).isSome).all fun x => (G x).eval τ
        · cases hR : evalAll R τ
          · rfl
          · have : ((V.filter fun v => (look a v).isSome).all fun x => (G x).eval τ) = true :=
              List.all_eq_true.mpr fun x m => by
                have := evalAll_iff.mp hR _ (r.defs x _ (hE x m)).1
                simpa [Con.eval] using this
            rw [ha] at this; cases this
        · rw [dropUsed_eval fun k c hk hm => ?_]
          · simp [evalAll]
          · rw [Nat.zero_add] at hm
            obtain ⟨x, g, hx, hg⟩ := r.used k hm
            rw [hk] at hg; cases hg
            have := List.all_eq_true.mp ha x (eE x g hx).1
            rw [(eE x g hx).2] at this
            simp [Con.eval, this]
      rw [e]
      refine count_batch (G := G) (hf.filter _) (fun x m n => ?_) (fun x m => (r.defs x _ (hE x m)).2)
        (fun x m y n hy => ?_) (fun τ hτ => ?_) (fun x m τ b => ?_) σ
      · have h1 := (List.mem_filter.mp m).2
        have h2 := (List.mem_filter.mp n).2
        rw [h1] at h2; cases h2
      · have h1 := List.all_eq_true.mp hl x (List.mem_filter.mp m).1
        unfold lone at h1
        rw [hE x m] at h1
        have h1 := List.all_eq_true.mp h1 y hy
        rw [hE y n] at h1
        simpa using h1
      · rw [batchAll_eval fun x g hg => ?_]
        · simp [evalAll]
        · have := hτ x (eE x g hg).1
          rwa [(eE x g hg).2] at this
      · refine evalAll_agree fun c hc f hf v hv => ?_
        have h1 := hw c hc f hf v hv
        have : v ≠ x := fun e => by rw [e, hE x m] at h1; cases h1
        simp [upd, this]
    · cases h

/-! ### Tests -/

private def pos (vs : List Nat) : Con := [⟨vs, false⟩]
private def neg (vs : List Nat) : Con := [⟨vs, true⟩]

#guard elimBatch [(1, 0), (2, 1)] [1, 2, 3] [pos [1], neg [2]] = some ([3], [])
#guard elimBatch [(1, 0), (3, 1)] [1, 2, 3, 4] [pos [1, 2], pos [3, 4], pos [1, 3], [⟨[1], false⟩, ⟨[3], true⟩]] =
  some ([2, 4], [pos [2, 4], [⟨[2], true⟩, ⟨[4], false⟩]])
-- three definitions in one form, which becomes false
#guard elimBatch [(1, 1), (2, 3), (3, 0)] [1, 2, 3, 4, 5] [pos [3, 4], neg [1, 4], pos [1, 2, 3, 5], pos [2, 5]] =
  some ([4, 5], [[]])
-- a satisfied constraint goes away
#guard elimBatch [(2, 0)] [1, 2] [pos [1, 2], pos [1, 2]] = some ([1], [])
-- a definition has the variable of another
#guard elimBatch [(1, 0), (2, 1)] [1, 2, 3] [pos [1, 2], pos [2, 3]] = none
#guard elimBatch [(1, 0), (2, 0)] [1, 2, 3] [pos [1, 2], pos [2, 3]] = none
#guard elimBatch [(1, 0), (1, 1)] [1, 2, 3] [pos [1, 2], pos [1, 3]] = none
#guard elimBatch [(1, 0), (1, 0)] [1, 2] [pos [1, 2]] = none
#guard elimBatch [(2, 0)] [1, 3] [pos [2, 3]] = none
#guard elimBatch [(9, 0)] [1, 3] [pos [9]] = none
#guard elimBatch [(3, 0)] [1, 2, 3] [pos [1, 2]] = none
#guard elimBatch [(1, 1)] [1, 2] [pos [1, 2]] = none
#guard elimBatch [(1, 0)] [1, 2] [[⟨[1], false⟩, ⟨[2], false⟩]] = none
#guard elimBatch [(1, 0)] [1, 2] [pos [1, 1, 2]] = none
-- x1 = 1 and x1 = 0
#guard elimBatch [(1, 0)] [1] [pos [1], neg [1]] = some ([], [[]])
#guard elimBatch [] [1, 2] [pos [1, 2]] = some ([1, 2], [pos [1, 2]])

end Certify
