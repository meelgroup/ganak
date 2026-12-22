import Certify.Marks
import Certify.Parity

/-! Rules that remove or replace constraints on a few variables, checked by a truth table, and the
substitution of a variable defined as an OR. -/

namespace Certify
namespace Define

/-- `p` for every setting of `vs`. -/
def allOver (p : Assign → Bool) : List Nat → Assign → Bool
  | [], σ => p σ
  | v :: vs, σ => allOver p vs (upd σ v true) && allOver p vs (upd σ v false)

def conVars (R : List Con) : List Nat := R.bind fun c => c.bind Form.vars

def tableLimit : Nat := 16

/-- The variables other than `x`; none if there are too many for a truth table. -/
def scopeOf (x : Nat) : List Nat → List Nat → Option (List Nat)
  | acc, [] => some acc
  | acc, v :: vs =>
    if v = x ∨ v ∈ acc then scopeOf x acc vs
    else if acc.length < tableLimit then scopeOf x (v :: acc) vs
    else none

/-- The constraints with these numbers, reversed. -/
def picks (R : Array Con) : List Con → List Nat → Option (List Con)
  | acc, [] => some acc
  | acc, i :: is => match R[i]? with
    | some c => picks R (c :: acc) is
    | none => none

/-- The constraints numbered `is` (ascending), and the others. -/
def takeOut : List Con → List Con → Nat → List Nat → List Con → List Con × List Con
  | out, rest, _, _, [] => (out, rest.reverse)
  | out, rest, _, [], c :: R => takeOut out (c :: rest) 0 [] R
  | out, rest, n, i :: is, c :: R =>
    if n = i then takeOut (c :: out) rest (n + 1) is R else takeOut out (c :: rest) (n + 1) (i :: is) R

def fits (D S K : List Con) (x : Nat) (σ : Assign) : Bool :=
  !evalAll S σ || (evalAll D (upd σ x true)).toNat + (evalAll D (upd σ x false)).toNat == (evalAll K σ).toNat

/-- Remove `x` and all constraints with it, put `K` in front. Whenever the constraints `help` (numbered
without the removed ones) are true, `x` must have one value if `K` is true, and none if not. -/
def removeVar (x : Nat) (help : List Nat) (K : List Con) (V : List Nat) (R : List Con) :
    Option (List Nat × List Con) :=
  let D := R.filter fun c => !c.within (· ≠ x)
  let rest := R.filter (·.within (· ≠ x))
  match picks (if help = [] then #[] else ofList rest) [] help with
  | none => none
  | some S =>
    match scopeOf x [] (conVars (D ++ S)) with
    | none => none
    | some s =>
      if V.contains x ∧ K.all (·.within s.contains) ∧ allOver (fits D S K x) s (fun _ => false) then
        some (V.filter (· ≠ x), K ++ rest)
      else none

def same (D S K : List Con) (σ : Assign) : Bool := !evalAll S σ || evalAll D σ == evalAll K σ

/-- Replace the constraints `out` by `K`, equivalent if the constraints `help` (numbered as above) are true. -/
def replace (out help : List Nat) (K : List Con) (V : List Nat) (R : List Con) :
    Option (List Nat × List Con) :=
  let (D, rest) := takeOut [] [] 0 out R
  match picks (if help = [] then #[] else ofList rest) [] help with
  | none => none
  | some S =>
    -- 0 is no variable
    match scopeOf 0 [] (conVars (D ++ S)) with
    | none => none
    | some s =>
      if K.all (·.within s.contains) ∧ (conVars (D ++ S)).all (· ≠ 0) ∧ allOver (same D S K) s (fun _ => false) then
        some (V, K ++ rest)
      else none

/-- `c` with `gs` in place of `p`, and `ng` in place of its flip. -/
def swapIn (p : Form) (gs : List Form) (ng : Form) : Con → Con
  | [] => []
  | f :: c =>
    if f = p then gs ++ swapIn p gs ng c
    else if f = p.not then ng :: swapIn p gs ng c
    else f :: swapIn p gs ng c

def pushNorm (c : Con) (acc : List Con) : List Con :=
  match norm [] c with
  | some d => d :: acc
  | none => acc

def orInto (p : Form) (gs : List Form) (c : Con) (acc : List Con) : List Con :=
  if c.contains p.not then gs.foldl (fun acc g => pushNorm (swapIn p gs g.not c) acc) acc
  else pushNorm (swapIn p gs p c) acc

def orAll (x : Nat) (p : Form) (gs : List Form) : List Con → List Con → List Con
  | acc, [] => acc.reverse
  | acc, c :: R =>
    if c.within (· ≠ x) then orAll x p gs (c :: acc) R else orAll x p gs (orInto p gs c acc) R

/-- For each `g` of `gs` the constraint "`p` or not `g`" is there, at the given number. -/
def backs (R : Array Con) (p : Form) : List Form → List Nat → Bool
  | [], [] => true
  | g :: gs, i :: is =>
    (match R[i]? with
      | some c => c == [p, g.not] || c == [g.not, p]
      | none => false) && backs R p gs is
  | _, _ => false

/-- Constraint `i` is "not `p`, or one of `gs`", those numbered `is` are "`p` or not `g`". So `p` is the OR
of `gs`, and it is replaced everywhere. `p` is the first form with `x`. -/
def substOr (x i : Nat) (is : List Nat) (V : List Nat) (R : List Con) : Option (List Nat × List Con) :=
  match R[i]? with
  | none => none
  | some c =>
    match c.find? (·.vars.contains x) with
    | none => none
    | some np =>
      let p := np.not
      let gs := c.filter (· ≠ np)
      let R' := orAll x p gs [] R
      if occurs x p.vars = 1 ∧ V.contains x ∧ Con.within gs (· ≠ x) ∧ backs (ofList R) p gs is ∧
          R'.all (·.within (· ≠ x)) then some (V.filter (· ≠ x), R')
      else none

/-- Syntactic, for any width: `D` is "not `p`, or one of `gs`" and "`p` or not `g`" for each `g` of `gs`. -/
def isOr (x : Nat) (D : List Con) : Bool :=
  let wide := D.foldl (fun a c => if a.length < c.length then c else a) []
  match wide.find? (·.vars.contains x) with
  | none => false
  | some np =>
    let gs := wide.filter (· ≠ np)
    occurs x np.vars = 1 && Con.within gs (· ≠ x) && D.contains wide &&
      gs.all (fun g => D.any fun c => c == [np.not, g.not] || c == [g.not, np.not]) &&
      D.all fun c => c == wide || match c with
        | [a, b] => (a == np.not && gs.contains b.not) || (b == np.not && gs.contains a.not)
        | _ => false

/-- For all values of its other variables, `D` holds for one of the two values of `x`. -/
def oneValue (x : Nat) (D : List Con) : Bool :=
  isOr x D || match scopeOf x [] (conVars D) with
    | some s => allOver (fits D [] [] x) s fun _ => false
    | none => false

def buckets (stage : Con → Nat) : Array (List Con) → List Con → Option (Array (List Con))
  | a, [] => some a
  | a, c :: R => if h : stage c < a.size then buckets stage (a.set ⟨_, h⟩ (c :: a[stage c])) R else none

def peel (pos : Nat → Nat) : Nat → List Nat → List (List Con) → Option (List Con)
  | j, [], [T] => if T.all (·.within (j ≤ pos ·)) then some T else none
  | j, x :: xs, D :: Ds =>
    if pos x = j ∧ D.all (·.within (j ≤ pos ·)) ∧ oneValue x D then peel pos (j + 1) xs Ds else none
  | _, _, _ => none

def stage (pos : Array Nat) (k : Nat) (c : Con) : Nat :=
  c.foldl (fun m f => f.vars.foldl (fun m v => min m (pos.getD v k)) m) k

/-- Remove the variables `xs` in this order, each with the constraints that then still have it, in time linear
in the size of `R`. -/
def removeVars (xs : List Nat) (V : List Nat) (R : List Con) : Option (List Nat × List Con) :=
  let k := xs.length
  let pos := (xs.foldl (fun (a, i) x => (a.setD x i, i + 1)) (mkArray (V.foldl max 0 + 1) k, 0)).1
  let names := ofList xs
  if V.all (fun v => k ≤ pos.getD v k || names[pos.getD v k]? == some v) then
    match buckets (stage pos k) (mkArray (k + 1) []) R.reverse with
    | none => none
    | some B => match peel (pos.getD · k) 0 xs B.data with
      | some T => some (V.filter (k ≤ pos.getD · k), T)
      | none => none
  else none

/-! ### Truth tables -/

def restrict (s : List Nat) (σ ρ : Assign) : Assign := fun v => if v ∈ s then σ v else ρ v

theorem allOver_ok {p : Assign → Bool} (σ : Assign) : ∀ (s : List Nat) (ρ : Assign), allOver p s ρ = true →
    p (restrict s σ ρ) = true
  | [], ρ, h => by
    have : restrict [] σ ρ = ρ := funext fun v => if_neg (List.not_mem_nil v)
    rw [this]; exact h
  | w :: s, ρ, h => by
    have h := (Bool.and_eq_true _ _).mp h
    have key : ∀ b, σ w = b → restrict (w :: s) σ ρ = restrict s σ (upd ρ w b) := fun b hb => by
      funext v
      unfold restrict upd
      by_cases hv : v ∈ s
      · rw [if_pos hv, if_pos (List.mem_cons_of_mem _ hv)]
      · rw [if_neg hv]
        by_cases e : v = w
        · subst e; rw [if_pos (List.mem_cons_self _ _), if_pos rfl, hb]
        · rw [if_neg e, if_neg fun m => (List.mem_cons.mp m).elim e hv]
    cases hb : σ w
    · rw [key _ hb]; exact allOver_ok σ s _ h.2
    · rw [key _ hb]; exact allOver_ok σ s _ h.1

theorem mem_conVars {R : List Con} {v : Nat} : v ∈ conVars R ↔ ∃ c ∈ R, ∃ f ∈ c, v ∈ f.vars := by
  simp [conVars, List.mem_bind]

theorem scopeOf_mem {x : Nat} : ∀ {l acc s : List Nat}, scopeOf x acc l = some s →
    ∀ v, v ∈ s ↔ v ∈ acc ∨ (v ∈ l ∧ (v ≠ x ∨ v ∈ acc))
  | [], acc, s, h, v => by cases h; simp
  | w :: l, acc, s, h, v => by
    unfold scopeOf at h
    split at h
    · rename_i hw
      rw [scopeOf_mem h v]
      constructor
      · rintro (h | ⟨h, r⟩)
        · exact .inl h
        · exact .inr ⟨List.mem_cons_of_mem _ h, r⟩
      · rintro (h | ⟨h, r⟩)
        · exact .inl h
        · cases List.mem_cons.mp h with
          | inr h => exact .inr ⟨h, r⟩
          | inl e => subst e; exact .inl (r.elim (fun n => hw.resolve_left n) id)
    · rename_i hw
      split at h
      · rw [scopeOf_mem h v]
        constructor
        · rintro (h | ⟨h, r⟩)
          · cases List.mem_cons.mp h with
            | inl e => subst e; exact .inr ⟨List.mem_cons_self _ _, .inl fun e => hw (.inl e)⟩
            | inr h => exact .inl h
          · cases r with
            | inl r => exact .inr ⟨List.mem_cons_of_mem _ h, .inl r⟩
            | inr r =>
              cases List.mem_cons.mp r with
              | inl e => subst e; exact .inr ⟨List.mem_cons_self _ _, .inl fun e => hw (.inl e)⟩
              | inr r => exact .inl r
        · rintro (h | ⟨h, r⟩)
          · exact .inl (List.mem_cons_of_mem _ h)
          · cases List.mem_cons.mp h with
            | inl e => exact .inl (e ▸ List.mem_cons_self _ _)
            | inr h => exact .inr ⟨h, r.imp_right (List.mem_cons_of_mem _)⟩
      · cases h

theorem scopeOf_nil {x : Nat} {l s : List Nat} (h : scopeOf x [] l = some s) (v : Nat) :
    v ∈ s ↔ v ∈ l ∧ v ≠ x := by
  rw [scopeOf_mem h v]; simp

theorem array_mem {R : Array Con} {i : Nat} {c : Con} (h : R[i]? = some c) : c ∈ R.data := by
  by_cases hi : i < R.size
  · rw [getElem?_pos R i hi] at h
    cases h; exact Array.getElem_mem_data R hi
  · rw [getElem?_neg R i hi] at h; cases h

theorem picks_mem {R : Array Con} : ∀ {is : List Nat} {acc S : List Con}, picks R acc is = some S →
    ∀ c ∈ S, c ∈ acc ∨ c ∈ R.data
  | [], acc, S, h, c, m => by cases h; exact .inl m
  | i :: is, acc, S, h, c, m => by
    unfold picks at h
    split at h
    · rename_i d hd
      cases picks_mem h c m with
      | inr h => exact .inr h
      | inl h =>
        cases List.mem_cons.mp h with
        | inr h => exact .inl h
        | inl e =>
          subst e
          exact .inr (array_mem hd)
    · cases h

theorem picks_rest {rest : List Con} {help : List Nat} {S : List Con}
    (h : picks (if help = [] then #[] else ofList rest) [] help = some S) : ∀ c ∈ S, c ∈ rest := fun c m => by
  cases picks_mem h c m with
  | inl h => cases h
  | inr h =>
    split at h
    · cases h
    · rw [ofList_eq] at h; exact h

theorem evalAll_sub {S R : List Con} (h : ∀ c ∈ S, c ∈ R) {σ : Assign} (e : evalAll R σ = true) :
    evalAll S σ = true := evalAll_iff.mpr fun c m => evalAll_iff.mp e c (h c m)

theorem evalAll_filter (p : Con → Bool) (R : List Con) (σ : Assign) :
    evalAll R σ = (evalAll (R.filter fun c => !p c) σ && evalAll (R.filter p) σ) := by
  apply Bool.eq_iff_iff.mpr
  simp only [Bool.and_eq_true, evalAll_iff, List.mem_filter]
  constructor
  · exact fun h => ⟨fun c m => h c m.1, fun c m => h c m.1⟩
  · intro h c m
    cases e : p c
    · exact h.1 c ⟨m, by rw [e]; rfl⟩
    · exact h.2 c ⟨m, e⟩

theorem takeOut_eval (σ : Assign) : ∀ (R out rest : List Con) (n : Nat) (is : List Nat),
    (evalAll (takeOut out rest n is R).1 σ && evalAll (takeOut out rest n is R).2 σ) =
      (evalAll out σ && (evalAll rest σ && evalAll R σ))
  | [], out, rest, n, is => by
    unfold takeOut; simp only [evalAll_reverse]
    show _ = (_ && (_ && true)); rw [Bool.and_true]
  | c :: R, out, rest, n, [] => by
    unfold takeOut; rw [takeOut_eval σ R]
    show (_ && ((c.eval σ && evalAll rest σ) && _)) = (_ && (_ && (c.eval σ && evalAll R σ)))
    cases c.eval σ <;> cases evalAll rest σ <;> rfl
  | c :: R, out, rest, n, i :: is => by
    unfold takeOut
    split
    · rw [takeOut_eval σ R]
      show ((c.eval σ && evalAll out σ) && _) = (_ && (_ && (c.eval σ && evalAll R σ)))
      cases c.eval σ <;> cases evalAll rest σ <;> cases evalAll out σ <;> rfl
    · rw [takeOut_eval σ R]
      show (_ && ((c.eval σ && evalAll rest σ) && _)) = (_ && (_ && (c.eval σ && evalAll R σ)))
      cases c.eval σ <;> cases evalAll rest σ <;> rfl

theorem takeOut_mem {d : Con} : ∀ {R out rest : List Con} {n : Nat} {is : List Nat},
    d ∈ (takeOut out rest n is R).1 ∨ d ∈ (takeOut out rest n is R).2 → d ∈ out ∨ d ∈ rest ∨ d ∈ R
  | [], out, rest, n, is, h => by
    have h : d ∈ out ∨ d ∈ rest.reverse := by unfold takeOut at h; cases is <;> exact h
    exact h.imp_right fun h => .inl (List.mem_reverse.mp h)
  | c :: R, out, rest, n, [], h => by
    unfold takeOut at h
    rcases takeOut_mem h with h | h | h
    · exact .inl h
    · exact .inr ((List.mem_cons.mp h).elim (fun e => .inr (e ▸ List.mem_cons_self _ _)) .inl)
    · exact .inr (.inr (List.mem_cons_of_mem _ h))
  | c :: R, out, rest, n, i :: is, h => by
    unfold takeOut at h
    split at h
    · rcases takeOut_mem h with h | h | h
      · exact (List.mem_cons.mp h).elim (fun e => .inr (.inr (e ▸ List.mem_cons_self _ _))) .inl
      · exact .inr (.inl h)
      · exact .inr (.inr (List.mem_cons_of_mem _ h))
    · rcases takeOut_mem h with h | h | h
      · exact .inl h
      · exact .inr ((List.mem_cons.mp h).elim (fun e => .inr (e ▸ List.mem_cons_self _ _)) .inl)
      · exact .inr (.inr (List.mem_cons_of_mem _ h))

/-! ### Counting -/

theorem count_agree {f g : Assign → Bool} (V : List Nat) (σ : Assign) (h : ∀ τ, f τ = g τ) :
    count V f σ = count V g σ := by rw [show f = g from funext h]

/-- `x` has one value if `h'` is true, and none if not. -/
theorem count_one {x : Nat} {h h' : Assign → Bool} : ∀ {V : List Nat}, x ∉ V →
    (∀ σ, (h (upd σ x true)).toNat + (h (upd σ x false)).toNat = (h' σ).toNat) → ∀ σ,
    count (x :: V) h σ = count V h' σ := by
  intro V hx one σ
  show count V h (upd σ x true) + count V h (upd σ x false) = _
  rw [count_upd σ hx, count_upd σ hx, ← count_or]
  · refine count_agree V σ fun τ => ?_
    have := one τ
    revert this
    cases h (upd τ x true) <;> cases h (upd τ x false) <;> cases h' τ <;> intro e <;>
      first | rfl | exact absurd e (by decide)
  · intro τ
    have := one τ
    revert this
    cases h (upd τ x true) <;> cases h (upd τ x false) <;> cases h' τ <;> intro e <;>
      first | rfl | exact absurd e (by decide)

/-- What a rule with one subtree has to show. -/
def Keeps (V : List Nat) (R : List Con) (V' : List Nat) (R' : List Con) : Prop :=
  Fresh V' ∧ Over V' R' ∧ ∀ σ, count V (evalAll R) σ = count V' (evalAll R') σ

theorem within_ne {c : Con} {x : Nat} : c.within (· ≠ x) = true ↔ ∀ f ∈ c, ∀ v ∈ f.vars, v ≠ x := by
  simp [Con.within_iff]

theorem evalAll_upd {R : List Con} {x : Nat} (h : ∀ c ∈ R, ∀ f ∈ c, ∀ v ∈ f.vars, v ≠ x) (σ : Assign) (b : Bool) :
    evalAll R (upd σ x b) = evalAll R σ :=
  evalAll_agree fun c hc f hf v hv => if_neg (h c hc f hf v hv)

theorem removeVar_ok {x : Nat} {help : List Nat} {K : List Con} {V V' : List Nat} {R R' : List Con}
    (h : removeVar x help K V R = some (V', R')) (hf : Fresh V) (ho : Over V R) : Keeps V R V' R' := by
  unfold removeVar at h
  simp only at h
  split at h
  · cases h
  · rename_i S hS
    split at h
    · cases h
    · rename_i s hs
      split at h
      · rename_i hc
        cases h
        obtain ⟨hx, hK, hall⟩ := hc
        have hx : x ∈ V := by simpa using hx
        have hS := picks_rest hS
        have restx : ∀ c ∈ R.filter (·.within (· ≠ x)), ∀ f ∈ c, ∀ v ∈ f.vars, v ≠ x := fun c hc =>
          within_ne.mp (List.mem_filter.mp hc).2
        have hK : ∀ c ∈ K, ∀ f ∈ c, ∀ v ∈ f.vars, v ∈ s := fun c hc f hf v hv => by
          simpa using Con.within_iff.mp (List.all_eq_true.mp hK c hc) f hf v hv
        have sIn : ∀ v ∈ s, v ∈ V ∧ v ≠ x := fun v hv => by
          have ⟨h1, h2⟩ := (scopeOf_nil hs v).mp hv
          obtain ⟨c, hc, f, hf, hv⟩ := mem_conVars.mp h1
          refine ⟨ho c ?_ f hf v hv, h2⟩
          cases List.mem_append.mp hc with
          | inl h => exact (List.mem_filter.mp h).1
          | inr h => exact (List.mem_filter.mp (hS c h)).1
        have inS : ∀ c ∈ R.filter (fun c => !c.within (· ≠ x)) ++ S, ∀ f ∈ c, ∀ v ∈ f.vars, v ≠ x → v ∈ s :=
          fun c hc f hf v hv n => (scopeOf_nil hs v).mpr ⟨mem_conVars.mpr ⟨c, hc, f, hf, hv⟩, n⟩
        refine ⟨hf.filter _, ?_, fun σ => ?_⟩
        · intro c hc f hf v hv
          refine List.mem_filter.mpr ?_
          cases List.mem_append.mp hc with
          | inl h => exact ⟨(sIn v (hK c h f hf v hv)).1, by simpa using (sIn v (hK c h f hf v hv)).2⟩
          | inr h => exact ⟨ho c (List.mem_filter.mp h).1 f hf v hv, by simpa using restx c h f hf v hv⟩
        · rw [count_perm (perm_front hf hx)]
          refine count_one (fun m => by simpa using (List.mem_filter.mp m).2) (fun τ => ?_) σ
          rw [evalAll_filter (·.within (· ≠ x)) R, evalAll_filter (·.within (· ≠ x)) R,
            evalAll_upd restx, evalAll_upd restx, evalAll_append]
          cases hr : evalAll (R.filter (·.within (· ≠ x))) τ
          · simp only [Bool.and_false]; rfl
          · have t := allOver_ok τ s _ hall
            have eS : evalAll S (restrict s τ fun _ => false) = evalAll S τ := evalAll_agree fun c hc f hf v hv =>
              if_pos (inS c (List.mem_append_right _ hc) f hf v hv (restx c (hS c hc) f hf v hv))
            have eK : evalAll K (restrict s τ fun _ => false) = evalAll K τ := evalAll_agree fun c hc f hf v hv =>
              if_pos (hK c hc f hf v hv)
            have eD : ∀ b, evalAll (R.filter fun c => !c.within (· ≠ x)) (upd (restrict s τ fun _ => false) x b) =
                evalAll (R.filter fun c => !c.within (· ≠ x)) (upd τ x b) := fun b =>
              evalAll_agree fun c hc f hf v hv => by
                unfold upd
                by_cases e : v = x
                · rw [if_pos e, if_pos e]
                · rw [if_neg e, if_neg e]
                  exact if_pos (inS c (List.mem_append_left _ hc) f hf v hv e)
            unfold fits at t
            rw [eS, eK, eD, eD, evalAll_sub hS hr] at t
            simpa using t
      · cases h

theorem replace_ok {out help : List Nat} {K : List Con} {V V' : List Nat} {R R' : List Con}
    (h : replace out help K V R = some (V', R')) (hf : Fresh V) (ho : Over V R) : Keeps V R V' R' := by
  unfold replace at h
  have ev := fun σ => takeOut_eval σ R [] [] 0 out
  have mm := fun d => @takeOut_mem d R [] [] 0 out
  revert h ev mm
  cases takeOut [] [] 0 out R with
  | mk D rest =>
  intro h ev mm
  simp only at h ev mm
  have mm : ∀ d, d ∈ D ∨ d ∈ rest → d ∈ R := fun d m => by
    rcases mm d m with h | h | h
    · cases h
    · cases h
    · exact h
  split at h
  · cases h
  · rename_i S hS
    split at h
    · cases h
    · rename_i s hs
      split at h
      · rename_i hc
        cases h
        obtain ⟨hK, h0, hall⟩ := hc
        have hS := picks_rest hS
        have hK : ∀ c ∈ K, ∀ f ∈ c, ∀ v ∈ f.vars, v ∈ s := fun c hc f hf v hv => by
          simpa using Con.within_iff.mp (List.all_eq_true.mp hK c hc) f hf v hv
        have inS : ∀ c ∈ D ++ S, ∀ f ∈ c, ∀ v ∈ f.vars, v ∈ s := fun c hc f hf v hv => by
          have m := mem_conVars.mpr ⟨c, hc, f, hf, hv⟩
          exact (scopeOf_nil hs v).mpr ⟨m, by simpa using List.all_eq_true.mp h0 v m⟩
        refine ⟨hf, ?_, fun σ => count_agree V σ fun τ => ?_⟩
        · intro c hc f hf v hv
          cases List.mem_append.mp hc with
          | inr h => exact ho c (mm c (.inr h)) f hf v hv
          | inl h =>
            obtain ⟨d, hd, g, hg, hv⟩ := mem_conVars.mp ((scopeOf_nil hs v).mp (hK c h f hf v hv)).1
            exact ho d (mm d ((List.mem_append.mp hd).imp_right (hS d))) g hg v hv
        · have ev : (evalAll D τ && evalAll rest τ) = evalAll R τ := ev τ
          rw [← ev, evalAll_append]
          cases hr : evalAll rest τ
          · rw [Bool.and_false, Bool.and_false]
          · have t := allOver_ok τ s _ hall
            have eS : evalAll S (restrict s τ fun _ => false) = evalAll S τ := evalAll_agree fun c hc f hf v hv =>
              if_pos (inS c (List.mem_append_right _ hc) f hf v hv)
            have eD : evalAll D (restrict s τ fun _ => false) = evalAll D τ := evalAll_agree fun c hc f hf v hv =>
              if_pos (inS c (List.mem_append_left _ hc) f hf v hv)
            have eK : evalAll K (restrict s τ fun _ => false) = evalAll K τ := evalAll_agree fun c hc f hf v hv =>
              if_pos (hK c hc f hf v hv)
            unfold same at t
            rw [eS, eK, eD, evalAll_sub hS hr] at t
            simpa using t
      · cases h

/-! ### Substitution -/

theorem pushNorm_eval (c : Con) (acc : List Con) (σ : Assign) :
    evalAll (pushNorm c acc) σ = (c.eval σ && evalAll acc σ) := by
  have hn := norm_eval σ c []
  unfold pushNorm
  split
  · rename_i d hd
    rw [hd] at hn
    have hn : Con.eval d σ = Con.eval c σ := hn
    show (Con.eval d σ && evalAll acc σ) = _
    rw [hn]
  · rename_i hd
    rw [hd] at hn
    have hn : true = Con.eval c σ := hn
    rw [← hn, Bool.true_and]

theorem pushNorm_mem {c d : Con} {acc : List Con} (h : d ∈ pushNorm c acc) : d ∈ acc ∨ ∀ f ∈ d, f ∈ c := by
  unfold pushNorm at h
  split at h
  · rename_i e he
    cases List.mem_cons.mp h with
    | inr h => exact .inl h
    | inl h => subst h; exact .inr fun f hf => (norm_mem he hf).resolve_left (List.not_mem_nil f)
  · exact .inl h

theorem any_append (σ : Assign) (c d : Con) : Con.eval (c ++ d) σ = (c.eval σ || d.eval σ) := by
  induction c with
  | nil => rfl
  | cons f c ih =>
    show (f.eval σ || Con.eval (c ++ d) σ) = ((f.eval σ || Con.eval c σ) || _)
    rw [ih, Bool.or_assoc]

theorem swapIn_eval {p ng : Form} {gs : List Form} {σ : Assign} (hp : p.eval σ = Con.eval gs σ)
    (hn : ng.eval σ = !p.eval σ) : ∀ c : Con, Con.eval (swapIn p gs ng c) σ = Con.eval c σ
  | [] => rfl
  | f :: c => by
    unfold swapIn
    show _ = (f.eval σ || Con.eval c σ)
    split
    · rename_i e; rw [any_append, swapIn_eval hp hn c, e, hp]
    · split
      · rename_i e
        show (ng.eval σ || Con.eval (swapIn p gs ng c) σ) = _
        rw [swapIn_eval hp hn c, e, Form.eval_not, hn]
      · show (f.eval σ || Con.eval (swapIn p gs ng c) σ) = _
        rw [swapIn_eval hp hn c]

/-- With `p` true, the constraint with a false `ng` in place of `p.not` is the original one. -/
theorem swapIn_none {p ng : Form} {gs : List Form} {σ : Assign} (hp : p.eval σ = Con.eval gs σ) :
    ∀ c : Con, c.contains p.not = false → Con.eval (swapIn p gs ng c) σ = Con.eval c σ
  | [], _ => rfl
  | f :: c, h => by
    have h' : f ≠ p.not ∧ p.not ∉ c := by
      constructor
      · intro e; subst e; simp at h
      · intro m; simp [m] at h
    have hc : c.contains p.not = false := by
      cases e : c.contains p.not
      · rfl
      · exact absurd (by simpa using e) h'.2
    unfold swapIn
    show _ = (f.eval σ || Con.eval c σ)
    split
    · rename_i e; rw [any_append, swapIn_none hp c hc, e, hp]
    · rw [if_neg h'.1]
      show (f.eval σ || Con.eval (swapIn p gs ng c) σ) = _
      rw [swapIn_none hp c hc]

theorem swapIn_weak {p ng : Form} {gs : List Form} {σ : Assign} (hp : p.eval σ = Con.eval gs σ)
    (hn : p.eval σ = false → ng.eval σ = true) : ∀ c : Con,
    Con.eval c σ = true → Con.eval (swapIn p gs ng c) σ = true
  | [], h => h
  | f :: c, h => by
    have h : (f.eval σ || Con.eval c σ) = true := h
    unfold swapIn
    split
    · rename_i e
      rw [e] at h
      rw [any_append, ← hp]
      cases hf : p.eval σ
      · rw [hf] at h; rw [swapIn_weak hp hn c h]; rfl
      · rfl
    · split
      · rename_i e
        show (ng.eval σ || Con.eval (swapIn p gs ng c) σ) = true
        cases hf : f.eval σ
        · rw [hf] at h; rw [swapIn_weak hp hn c h, Bool.or_true]
        · rw [e, Form.eval_not] at hf
          rw [hn (by simpa using hf)]; rfl
      · show (f.eval σ || Con.eval (swapIn p gs ng c) σ) = true
        cases hf : f.eval σ
        · rw [hf] at h; rw [swapIn_weak hp hn c h]; rfl
        · rfl

theorem fold_eval {p : Form} {c : Con} {gs : List Form} (σ : Assign) : ∀ (l : List Form) (acc : List Con),
    evalAll (l.foldl (fun acc g => pushNorm (swapIn p gs g.not c) acc) acc) σ =
      (l.all (fun g => Con.eval (swapIn p gs g.not c) σ) && evalAll acc σ)
  | [], acc => rfl
  | g :: l, acc => by
    show evalAll (l.foldl _ (pushNorm (swapIn p gs g.not c) acc)) σ =
      ((Con.eval (swapIn p gs g.not c) σ && l.all fun g => Con.eval (swapIn p gs g.not c) σ) && _)
    rw [fold_eval σ l, pushNorm_eval]
    cases Con.eval (swapIn p gs g.not c) σ <;> cases l.all (fun g => Con.eval (swapIn p gs g.not c) σ) <;> rfl

theorem orInto_eval {p : Form} {gs : List Form} {σ : Assign} (hp : p.eval σ = Con.eval gs σ) (c : Con)
    (acc : List Con) : evalAll (orInto p gs c acc) σ = (c.eval σ && evalAll acc σ) := by
  unfold orInto
  split
  · rename_i hc
    rw [fold_eval]
    congr 1
    apply Bool.eq_iff_iff.mpr
    rw [List.all_eq_true]
    constructor
    · intro h
      cases hv : p.eval σ
      · exact List.any_eq_true.mpr ⟨p.not, by simpa using hc, by rw [Form.eval_not, hv]; rfl⟩
      · rw [hp] at hv
        obtain ⟨g, hg, hv'⟩ := List.any_eq_true.mp hv
        have := h g hg
        rwa [swapIn_eval hp (by rw [Form.eval_not, hv', hp, hv])] at this
    · intro h g hg
      refine swapIn_weak hp (fun hv => ?_) c h
      rw [hp] at hv
      rw [Form.eval_not]
      cases e : g.eval σ
      · rfl
      · have : Con.eval gs σ = true := List.any_eq_true.mpr ⟨g, hg, e⟩
        rw [hv] at this; cases this
  · rename_i hc
    rw [pushNorm_eval, swapIn_none hp c (by simpa using hc)]

theorem orAll_eval {x : Nat} {p : Form} {gs : List Form} {σ : Assign} (hp : p.eval σ = Con.eval gs σ) :
    ∀ (R acc : List Con), evalAll (orAll x p gs acc R) σ = (evalAll acc σ && evalAll R σ)
  | [], acc => by
    unfold orAll; rw [evalAll_reverse]
    show _ = (_ && true); rw [Bool.and_true]
  | c :: R, acc => by
    show _ = (_ && (c.eval σ && evalAll R σ))
    unfold orAll
    split
    · rw [orAll_eval hp R]
      show ((c.eval σ && evalAll acc σ) && _) = _
      cases c.eval σ <;> cases evalAll acc σ <;> rfl
    · rw [orAll_eval hp R, orInto_eval hp]
      cases c.eval σ <;> cases evalAll acc σ <;> rfl

theorem swapIn_mem {p ng f : Form} {gs : List Form} : ∀ {c : Con}, f ∈ swapIn p gs ng c → f ∈ gs ∨ f = ng ∨ f ∈ c
  | [], h => .inr (.inr h)
  | e :: c, h => by
    have up : f ∈ gs ∨ f = ng ∨ f ∈ c → f ∈ gs ∨ f = ng ∨ f ∈ e :: c :=
      Or.imp_right (Or.imp_right (List.mem_cons_of_mem _))
    unfold swapIn at h
    split at h
    · cases List.mem_append.mp h with
      | inl h => exact .inl h
      | inr h => exact up (swapIn_mem h)
    · split at h
      · cases List.mem_cons.mp h with
        | inl h => exact .inr (.inl h)
        | inr h => exact up (swapIn_mem h)
      · cases List.mem_cons.mp h with
        | inl h => exact .inr (.inr (h ▸ List.mem_cons_self _ _))
        | inr h => exact up (swapIn_mem h)

theorem fold_mem {p : Form} {c d : Con} {gs : List Form} : ∀ {l : List Form} {acc : List Con},
    d ∈ l.foldl (fun acc g => pushNorm (swapIn p gs g.not c) acc) acc →
      d ∈ acc ∨ ∀ f ∈ d, f ∈ gs ∨ (∃ g ∈ l, f = g.not) ∨ f ∈ c
  | [], acc, h => .inl h
  | g :: l, acc, h => by
    cases fold_mem (l := l) h with
    | inr h => exact .inr fun f hf => (h f hf).imp_right (Or.imp_left fun ⟨g, m, e⟩ => ⟨g, List.mem_cons_of_mem _ m, e⟩)
    | inl h =>
      cases pushNorm_mem h with
      | inl h => exact .inl h
      | inr h =>
        exact .inr fun f hf => (swapIn_mem (h f hf)).imp_right (Or.imp_left fun e => ⟨g, List.mem_cons_self _ _, e⟩)

theorem orInto_mem {p : Form} {gs : List Form} {c d : Con} {acc : List Con} (h : d ∈ orInto p gs c acc) :
    d ∈ acc ∨ ∀ f ∈ d, ∀ v ∈ f.vars, v ∈ p.vars ∨ (∃ e ∈ c, v ∈ e.vars) ∨ ∃ g ∈ gs, v ∈ g.vars := by
  unfold orInto at h
  split at h
  · refine (fold_mem h).imp_right fun h f hf v hv => ?_
    rcases h f hf with h | ⟨g, hg, e⟩ | h
    · exact .inr (.inr ⟨f, h, hv⟩)
    · subst e; exact .inr (.inr ⟨g, hg, hv⟩)
    · exact .inr (.inl ⟨f, h, hv⟩)
  · refine (pushNorm_mem h).imp_right fun h f hf v hv => ?_
    rcases swapIn_mem (h f hf) with h | e | h
    · exact .inr (.inr ⟨f, h, hv⟩)
    · subst e; exact .inl hv
    · exact .inr (.inl ⟨f, h, hv⟩)

theorem orAll_mem {x v : Nat} {p : Form} {gs : List Form} : ∀ {R acc : List Con} {d : Con} {f : Form},
    d ∈ orAll x p gs acc R → f ∈ d → v ∈ f.vars →
      d ∈ acc ∨ v ∈ p.vars ∨ (∃ g ∈ gs, v ∈ g.vars) ∨ ∃ c ∈ R, ∃ e ∈ c, v ∈ e.vars
  | [], acc, d, f, h, _, _ => .inl (List.mem_reverse.mp h)
  | c :: R, acc, d, f, h, hf, hv => by
    have up : (∃ c ∈ R, ∃ e ∈ c, v ∈ e.vars) → ∃ c' ∈ c :: R, ∃ e ∈ c', v ∈ e.vars :=
      fun ⟨c, m, r⟩ => ⟨c, List.mem_cons_of_mem _ m, r⟩
    unfold orAll at h
    split at h
    · rcases orAll_mem h hf hv with h | h | h | h
      · cases List.mem_cons.mp h with
        | inl e => subst e; exact .inr (.inr (.inr ⟨d, List.mem_cons_self _ _, f, hf, hv⟩))
        | inr h => exact .inl h
      · exact .inr (.inl h)
      · exact .inr (.inr (.inl h))
      · exact .inr (.inr (.inr (up h)))
    · rcases orAll_mem h hf hv with h | h | h | h
      · refine (orInto_mem h).imp_right fun h => ?_
        rcases h f hf v hv with h | h | h
        · exact .inl h
        · exact .inr (.inr ⟨c, List.mem_cons_self _ _, h⟩)
        · exact .inr (.inl h)
      · exact .inr (.inl h)
      · exact .inr (.inr (.inl h))
      · exact .inr (.inr (.inr (up h)))

theorem backs_ok {R : List Con} {p : Form} {σ : Assign} (hR : evalAll R σ = true) : ∀ {gs : List Form} {is : List Nat},
    backs (ofList R) p gs is = true → ∀ g ∈ gs, g.eval σ = true → p.eval σ = true
  | [], _, _, g, h, _ => by cases h
  | g :: gs, [], h, _, _, _ => by cases h
  | g :: gs, i :: is, h, e, he, hv => by
    unfold backs at h
    have ⟨h1, h2⟩ := (Bool.and_eq_true _ _).mp h
    cases List.mem_cons.mp he with
    | inr he => exact backs_ok hR h2 e he hv
    | inl he =>
      subst he
      split at h1
      · rename_i c hc
        rw [ofList_eq] at hc
        have hc := evalAll_iff.mp hR c (array_mem hc)
        have h1 : c = [p, e.not] ∨ c = [e.not, p] := by simpa using h1
        cases h1 with
        | inl h => subst h; simpa [Con.eval, Form.eval_not, hv] using hc
        | inr h => subst h; simpa [Con.eval, Form.eval_not, hv] using hc
      · cases h1

theorem substOr_ok {x i : Nat} {is : List Nat} {V V' : List Nat} {R R' : List Con}
    (h : substOr x i is V R = some (V', R')) (hf : Fresh V) (ho : Over V R) : Keeps V R V' R' := by
  unfold substOr at h
  split at h
  · cases h
  · rename_i L hL
    split at h
    · cases h
    · rename_i np hnp
      simp only at h
      split at h
      · rename_i hh
        cases h
        obtain ⟨once, hx, hg, hb, hw⟩ := hh
        have hx : x ∈ V := by simpa using hx
        have hcR := mem_get hL
        have hnpc : np ∈ L := List.mem_of_find?_eq_some hnp
        have hw : ∀ c ∈ orAll x np.not (L.filter (· ≠ np)) [] R, ∀ f ∈ c, ∀ v ∈ f.vars, v ≠ x := fun c hc =>
          within_ne.mp (List.all_eq_true.mp hw c hc)
        have hg := within_ne.mp hg
        have npV : ∀ v ∈ np.vars, v ∈ V := ho L hcR np hnpc
        refine ⟨hf.filter _, ?_, fun σ => ?_⟩
        · intro d hd f hf v hv
          refine List.mem_filter.mpr ⟨?_, by simpa using hw d hd f hf v hv⟩
          rcases orAll_mem hd hf hv with h | h | ⟨g, hg, h⟩ | ⟨e, he, g, hg, h⟩
          · cases h
          · exact npV v h
          · exact ho L hcR g (List.mem_filter.mp hg).1 v h
          · exact ho e he g hg v h
        · -- If `R` holds, `p` is the OR.
          have isOr : ∀ τ, evalAll R τ = true → np.not.eval τ = Con.eval (L.filter (· ≠ np)) τ := fun τ hR => by
            cases hv : np.not.eval τ
            · cases e : Con.eval (L.filter (· ≠ np)) τ
              · rfl
              · obtain ⟨g, hg, hv'⟩ := List.any_eq_true.mp e
                rw [backs_ok hR hb g hg hv'] at hv; cases hv
            · obtain ⟨g, hg, hv'⟩ := List.any_eq_true.mp (evalAll_iff.mp hR L hcR)
              refine (List.any_eq_true.mpr ⟨g, List.mem_filter.mpr ⟨hg, ?_⟩, hv'⟩).symm
              have : g ≠ np := fun e => by
                subst e; rw [Form.eval_not, hv'] at hv; cases hv
              simpa using this
          have flips : ∀ τ, np.not.eval (upd τ x true) = !np.not.eval (upd τ x false) := fun τ => by
            unfold Form.eval; rw [parity_upd_once once]
            cases parity (upd τ x false) np.not.vars <;> cases np.not.flip <;> rfl
          have gx : ∀ τ b, Con.eval (L.filter (· ≠ np)) (upd τ x b) = Con.eval (L.filter (· ≠ np)) τ := fun τ b =>
            Con.eval_agree fun f hf v hv => if_neg (hg f hf v hv)
          have one : ∀ τ b, (np.not.eval (upd τ x b) = Con.eval (L.filter (· ≠ np)) τ →
              evalAll R (upd τ x b) = evalAll (orAll x np.not (L.filter (· ≠ np)) [] R) τ) ∧
              (np.not.eval (upd τ x b) ≠ Con.eval (L.filter (· ≠ np)) τ → evalAll R (upd τ x b) = false) :=
            fun τ b => by
              constructor
              · intro e
                rw [← evalAll_upd hw τ b, orAll_eval (by rw [e, gx])]
                exact (Bool.true_and _).symm
              · intro n
                cases e : evalAll R (upd τ x b)
                · rfl
                · exact absurd ((isOr _ e).trans (gx τ b)) n
          rw [count_perm (perm_front hf hx)]
          refine count_one (fun m => by simpa using (List.mem_filter.mp m).2) (fun τ => ?_) σ
          have t := one τ true
          have f := one τ false
          rw [flips τ] at t
          revert t f
          cases np.not.eval (upd τ x false) <;> cases Con.eval (L.filter (· ≠ np)) τ <;> intro t f
          · rw [f.1 rfl, t.2 (by decide)]; exact Nat.zero_add _
          · rw [t.1 rfl, f.2 (by decide)]; exact Nat.add_zero _
          · rw [t.1 rfl, f.2 (by decide)]; exact Nat.add_zero _
          · rw [f.1 rfl, t.2 (by decide)]; exact Nat.zero_add _
      · cases h

/-! ### Many variables at once -/

theorem isOr_ok {x : Nat} {D : List Con} (h : isOr x D = true) (σ : Assign) :
    (evalAll D (upd σ x true)).toNat + (evalAll D (upd σ x false)).toNat = 1 := by
  unfold isOr at h
  simp only at h
  generalize D.foldl _ [] = L at h
  split at h
  · cases h
  · rename_i np hnp
    simp only [Bool.and_eq_true] at h
    obtain ⟨⟨⟨⟨once, hg⟩, hL⟩, hb⟩, hD⟩ := h
    have once : occurs x np.vars = 1 := by simpa using once
    have hL : L ∈ D := by simpa using hL
    have hnpL : np ∈ L := List.mem_of_find?_eq_some hnp
    have hg := within_ne.mp hg
    have flips : ∀ τ, np.eval (upd τ x true) = !np.eval (upd τ x false) := fun τ => by
      unfold Form.eval; rw [parity_upd_once once]
      cases parity (upd τ x false) np.vars <;> cases np.flip <;> rfl
    have gx : ∀ b, Con.eval (L.filter (· ≠ np)) (upd σ x b) = Con.eval (L.filter (· ≠ np)) σ := fun b =>
      Con.eval_agree fun f hf v hv => if_neg (hg f hf v hv)
    have hLe : ∀ τ, Con.eval L τ = (np.eval τ || Con.eval (L.filter (· ≠ np)) τ) := fun τ => by
      apply Bool.eq_iff_iff.mpr
      rw [Bool.or_eq_true]
      constructor
      · intro h
        obtain ⟨g, hg, hv⟩ := List.any_eq_true.mp h
        by_cases e : g = np
        · subst e; exact .inl hv
        · exact .inr (List.any_eq_true.mpr ⟨g, List.mem_filter.mpr ⟨hg, by simpa using e⟩, hv⟩)
      · rintro (h | h)
        · exact List.any_eq_true.mpr ⟨np, hnpL, h⟩
        · obtain ⟨g, hg, hv⟩ := List.any_eq_true.mp h
          exact List.any_eq_true.mpr ⟨g, (List.mem_filter.mp hg).1, hv⟩
    have two : ∀ (a b : Form) (τ : Assign), Con.eval [a, b] τ = (a.eval τ || b.eval τ) := fun a b τ => by
      simp [Con.eval]
    have key : ∀ τ, evalAll D τ = (np.eval τ == !Con.eval (L.filter (· ≠ np)) τ) := fun τ => by
      apply Bool.eq_iff_iff.mpr
      constructor
      · intro h
        have h1 := evalAll_iff.mp h L hL
        rw [hLe] at h1
        cases hp : np.eval τ
        · rw [hp] at h1
          have h1 : Con.eval (L.filter (· ≠ np)) τ = true := h1
          rw [h1]; rfl
        · cases hq : Con.eval (L.filter (· ≠ np)) τ
          · rfl
          · obtain ⟨g, hg, hv⟩ := List.any_eq_true.mp hq
            obtain ⟨c, hc, e⟩ := List.any_eq_true.mp (List.all_eq_true.mp hb g hg)
            have hc := evalAll_iff.mp h c hc
            have e : c = [np.not, g.not] ∨ c = [g.not, np.not] := by simpa using e
            cases e with
            | inl e => rw [e, two, Form.eval_not, Form.eval_not, hp, hv] at hc; cases hc
            | inr e => rw [e, two, Form.eval_not, Form.eval_not, hp, hv] at hc; cases hc
      · intro h
        have back : ∀ a b : Form, a = np.not → b.not ∈ L.filter (· ≠ np) → (a.eval τ || b.eval τ) = true := by
          intro a b ha hb
          rw [ha, Form.eval_not]
          cases hp : np.eval τ
          · rfl
          · cases hv : b.eval τ
            · have : Con.eval (L.filter (· ≠ np)) τ = true :=
                List.any_eq_true.mpr ⟨_, hb, by rw [Form.eval_not, hv]; rfl⟩
              rw [hp, this] at h; cases h
            · rfl
        refine evalAll_iff.mpr fun c hc => ?_
        have hc := List.all_eq_true.mp hD c hc
        rw [Bool.or_eq_true] at hc
        cases hc with
        | inl e =>
          have e : c = L := by simpa using e
          rw [e, hLe]
          revert h
          cases np.eval τ <;> cases Con.eval (L.filter (· ≠ np)) τ <;> intro h <;> first | rfl | cases h
        | inr e =>
          split at e
          · rename_i a b
            rw [two]
            rw [Bool.or_eq_true, Bool.and_eq_true, Bool.and_eq_true] at e
            cases e with
            | inl e => exact back a b (by simpa using e.1) (by simpa using e.2)
            | inr e => rw [Bool.or_comm]; exact back b a (by simpa using e.1) (by simpa using e.2)
          · cases e
    rw [key, key, gx, gx, flips]
    cases np.eval (upd σ x false) <;> cases Con.eval (L.filter (· ≠ np)) σ <;> rfl

theorem oneValue_ok {x : Nat} {D : List Con} (h : oneValue x D = true) (σ : Assign) :
    (evalAll D (upd σ x true)).toNat + (evalAll D (upd σ x false)).toNat = 1 := by
  unfold oneValue at h
  rw [Bool.or_eq_true] at h
  cases h with
  | inl h => exact isOr_ok h σ
  | inr h =>
    split at h
    · rename_i s hs
      have t := allOver_ok σ s _ h
      have eD : ∀ b, evalAll D (upd (restrict s σ fun _ => false) x b) = evalAll D (upd σ x b) := fun b =>
        evalAll_agree fun c hc f hf v hv => by
          unfold upd
          by_cases e : v = x
          · rw [if_pos e, if_pos e]
          · rw [if_neg e, if_neg e]
            exact if_pos ((scopeOf_nil hs v).mpr ⟨mem_conVars.mpr ⟨c, hc, f, hf, hv⟩, e⟩)
      unfold fits at t
      rw [eD, eD] at t
      simpa [evalAll] using t
    · cases h

/-- With no `x` in `D`, both values are possible or none. -/
theorem oneValue_occurs {x : Nat} {D : List Con} (h : oneValue x D = true) : ∃ c ∈ D, ∃ f ∈ c, x ∈ f.vars := by
  apply Decidable.byContradiction
  intro n
  have e := evalAll_upd (R := D) (x := x) (fun c hc f hf v hv e => n ⟨c, hc, f, hf, e ▸ hv⟩) fun _ => false
  have := oneValue_ok h fun _ => false
  rw [e, e] at this
  revert this
  cases evalAll D fun _ => false <;> decide

def evalSets (Ds : List (List Con)) (σ : Assign) : Bool := Ds.all (evalAll · σ)

theorem evalSets_set {c : Con} {σ : Assign} : ∀ {l : List (List Con)} {i : Nat} (h : i < l.length),
    evalSets (l.set i (c :: l[i])) σ = (c.eval σ && evalSets l σ)
  | [], i, h => absurd h (Nat.not_lt_zero i)
  | D :: l, 0, _ => by
    show ((c.eval σ && evalAll D σ) && evalSets l σ) = (c.eval σ && (evalAll D σ && evalSets l σ))
    exact Bool.and_assoc _ _ _
  | D :: l, i + 1, h => by
    show (evalAll D σ && evalSets (l.set i (c :: l[i]'(Nat.lt_of_succ_lt_succ h))) σ) =
      (c.eval σ && (evalAll D σ && evalSets l σ))
    rw [evalSets_set (Nat.lt_of_succ_lt_succ h)]
    cases c.eval σ <;> cases evalAll D σ <;> rfl

theorem buckets_eval {stage : Con → Nat} (σ : Assign) : ∀ {R : List Con} {a B : Array (List Con)},
    buckets stage a R = some B → evalSets B.data σ = (evalAll R σ && evalSets a.data σ)
  | [], a, B, h => by cases h; rfl
  | c :: R, a, B, h => by
    unfold buckets at h
    split at h
    · rename_i hi
      rw [buckets_eval σ h]
      show (_ && evalSets (a.data.set (stage c) (c :: a.data[stage c])) σ) = ((c.eval σ && evalAll R σ) && _)
      rw [evalSets_set hi]
      cases c.eval σ <;> cases evalAll R σ <;> rfl
    · cases h

theorem evalSets_replicate (σ : Assign) : ∀ n, evalSets (List.replicate n []) σ = true
  | 0 => rfl
  | n + 1 => evalSets_replicate σ n

/-- Every constraint of the buckets is one of `R`, or was there before. -/
theorem buckets_mem {stage : Con → Nat} {P : Con → Prop} : ∀ {R : List Con} {a B : Array (List Con)},
    buckets stage a R = some B → (∀ c ∈ R, P c) → (∀ D ∈ a.data, ∀ c ∈ D, P c) → ∀ D ∈ B.data, ∀ c ∈ D, P c
  | [], a, B, h, _, ha => by cases h; exact ha
  | c :: R, a, B, h, hR, ha => by
    unfold buckets at h
    split at h
    · rename_i hi
      refine buckets_mem h (fun d m => hR d (List.mem_cons_of_mem _ m)) fun D hD d hd => ?_
      have hD : D ∈ a.data.set (stage c) (c :: a.data[stage c]) := hD
      cases List.mem_or_eq_of_mem_set hD with
      | inl m => exact ha D m d hd
      | inr e =>
        subst e
        cases List.mem_cons.mp hd with
        | inl e => exact e ▸ hR c (List.mem_cons_self _ _)
        | inr m => exact ha _ (List.getElem_mem _ _ hi) d m
    · cases h

theorem all_within {pos : Nat → Nat} {j : Nat} {D : List Con} (h : D.all (·.within (j ≤ pos ·)) = true) :
    ∀ c ∈ D, ∀ f ∈ c, ∀ v ∈ f.vars, j ≤ pos v := fun c hc f hf v hv => by
  simpa using Con.within_iff.mp (List.all_eq_true.mp h c hc) f hf v hv

theorem peel_late {pos : Nat → Nat} : ∀ {xs : List Nat} {j : Nat} {Ds : List (List Con)} {T : List Con},
    peel pos j xs Ds = some T → ∀ D ∈ Ds, ∀ c ∈ D, ∀ f ∈ c, ∀ v ∈ f.vars, j ≤ pos v
  | [], j, Ds, T, h, D, hD => by
    unfold peel at h
    split at h
    · split at h
      · rename_i hw
        cases List.mem_singleton.mp hD; exact all_within hw
      · cases h
    · rename_i e; cases e
    · cases h
  | x :: xs, j, Ds, T, h, D, hD => by
    unfold peel at h
    split at h
    · rename_i e; cases e
    · rename_i e
      cases e
      split at h
      · rename_i hc
        cases List.mem_cons.mp hD with
        | inl e => subst e; exact all_within hc.2.1
        | inr m => exact fun c hc f hf v hv => Nat.le_of_succ_le (peel_late h D m c hc f hf v hv)
      · cases h
    · cases h

theorem peel_ok {pos : Nat → Nat} {V : List Nat} (hf : Fresh V) : ∀ {xs : List Nat} {j : Nat}
    {Ds : List (List Con)} {T : List Con}, peel pos j xs Ds = some T →
    (∀ v ∈ V, ∀ i, i < xs.length → pos v = j + i → xs[i]? = some v) →
    (∀ D ∈ Ds, Over V D) →
    T ∈ Ds ∧ (∀ c ∈ T, ∀ f ∈ c, ∀ v ∈ f.vars, j + xs.length ≤ pos v) ∧
      ∀ σ, count (V.filter (j ≤ pos ·)) (evalSets Ds) σ = count (V.filter (j + xs.length ≤ pos ·)) (evalAll T) σ
  | [], j, Ds, T, h, _, _ => by
    unfold peel at h
    split at h
    · split at h
      · rename_i hw
        cases h
        refine ⟨List.mem_singleton.mpr rfl, all_within hw, fun σ => count_agree _ σ fun τ => ?_⟩
        show (_ && true) = _
        rw [Bool.and_true]
      · cases h
    · rename_i e _ _; cases e
    · cases h
  | x :: xs, j, [], T, h, _, _ => by
    cases h
  | x :: xs, j, D :: Ds, T, h, hn, ho => by
    have h : (if pos x = j ∧ D.all (·.within (j ≤ pos ·)) ∧ oneValue x D then peel pos (j + 1) xs Ds else none) =
      some T := h
    split at h
    · rename_i hc
      obtain ⟨hx, _, one⟩ := hc
      have hlen : j + (x :: xs).length = j + 1 + xs.length := by rw [List.length_cons]; omega
      have ih := peel_ok hf h
        (fun v hv i hi e => by
          have := hn v hv (i + 1) (by rw [List.length_cons]; omega) (by omega)
          simpa using this)
        fun D' m => ho D' (List.mem_cons_of_mem _ m)
      rw [hlen]
      refine ⟨List.mem_cons_of_mem _ ih.1, ih.2.1, fun σ => ?_⟩
      have hxV : x ∈ V := by
        obtain ⟨c, hc, f, hf, hv⟩ := oneValue_occurs one
        exact ho D (List.mem_cons_self _ _) c hc f hf x hv
      have hxF : x ∈ V.filter (j ≤ pos ·) := List.mem_filter.mpr ⟨hxV, by simp [hx]⟩
      have eV : (V.filter (j ≤ pos ·)).filter (· ≠ x) = V.filter (j + 1 ≤ pos ·) := by
        rw [List.filter_filter]
        refine List.filter_congr fun v hv => ?_
        apply Bool.eq_iff_iff.mpr
        simp only [decide_eq_true_eq]
        constructor
        · intro ⟨h1, h2⟩
          by_cases e : pos v = j
          · have := hn v hv 0 (Nat.succ_pos _) e
            have e : x = v := by simpa using this
            exact absurd e.symm h1
          · omega
        · intro h
          exact ⟨fun e => by rw [e, hx] at h; omega, by omega⟩
      rw [count_perm (perm_front (hf.filter _) hxF), eV, ← ih.2.2 σ]
      refine count_one (fun m => by have := (List.mem_filter.mp m).2; simp [hx] at this; omega) (fun τ => ?_) σ
      have rest : ∀ b, evalSets Ds (upd τ x b) = evalSets Ds τ := fun b => by
        apply Bool.eq_iff_iff.mpr
        have e : ∀ E ∈ Ds, evalAll E (upd τ x b) = evalAll E τ := fun E hE =>
          evalAll_upd (fun c hc f hf v hv e => by
            have := peel_late h E hE c hc f hf v hv
            rw [e, hx] at this; omega) τ b
        simp only [evalSets, List.all_eq_true]
        exact ⟨fun h E hE => by rw [← e E hE]; exact h E hE, fun h E hE => by rw [e E hE]; exact h E hE⟩
      show ((evalAll D (upd τ x true) && evalSets Ds (upd τ x true))).toNat +
        ((evalAll D (upd τ x false) && evalSets Ds (upd τ x false))).toNat = _
      rw [rest, rest]
      have := oneValue_ok one τ
      revert this
      cases evalAll D (upd τ x true) <;> cases evalAll D (upd τ x false) <;> cases evalSets Ds τ <;> decide
    · cases h

theorem removeVars_ok {xs V V' : List Nat} {R R' : List Con} (h : removeVars xs V R = some (V', R'))
    (hf : Fresh V) (ho : Over V R) : Keeps V R V' R' := by
  unfold removeVars at h
  simp only at h
  generalize (xs.foldl _ (_, 0)).1 = pos at h
  split at h
  · rename_i hn
    split at h
    · cases h
    · rename_i B hB
      split at h
      · rename_i T hT
        cases h
        have hR : ∀ D ∈ B.data, Over V D := by
          have := buckets_mem (P := fun c => ∀ f ∈ c, ∀ v ∈ f.vars, v ∈ V) hB
            (fun c hc => ho c (List.mem_reverse.mp hc)) (fun D hD c hc => by
              have : D = [] := (List.mem_replicate.mp hD).2
              rw [this] at hc; cases hc)
          exact fun D hD c hc => this D hD c hc
        have p := peel_ok hf hT (fun v hv i hi e => by
          have := List.all_eq_true.mp hn v hv
          rw [Bool.or_eq_true, ofList_eq] at this
          cases this with
          | inl h => have h := of_decide_eq_true h; omega
          | inr h =>
            have h : (Array.mk xs)[pos.getD v xs.length]? = some v := by simpa using h
            rw [e, Nat.zero_add] at h
            have hi' : i < (Array.mk xs).size := hi
            rw [Array.getElem?_eq_getElem _ _ hi'] at h
            rw [List.getElem?_eq_getElem hi]; exact h) hR
        rw [Nat.zero_add] at p
        refine ⟨hf.filter _, fun c hc f hf v hv => List.mem_filter.mpr
          ⟨hR R' p.1 c hc f hf v hv, by simpa using p.2.1 c hc f hf v hv⟩, fun σ => ?_⟩
        rw [← p.2.2 σ]
        have all : V.filter (0 ≤ pos.getD · xs.length) = V := List.filter_eq_self.mpr fun v _ => by simp
        rw [all]
        refine count_agree V σ fun τ => ?_
        rw [buckets_eval τ hB, evalAll_reverse]
        have : evalSets (mkArray (xs.length + 1) ([] : List Con)).data τ = true := evalSets_replicate τ _
        rw [this, Bool.and_true]
      · cases h
  · cases h

/-- How a rule is used: count what it leaves. -/
theorem Keeps.sound {V V' : List Nat} {R R' : List Con} {k : Nat} (s : Keeps V R V' R')
    (h : ∀ σ, count V' (evalAll R') σ = k) (σ : Assign) : count V (evalAll R) σ = k := by
  rw [s.2.2 σ, h σ]

/-! ### Tests -/

section
private def con (l : List Int) : Con := l.map fun v => ⟨[v.natAbs], v < 0⟩
private def xorCon (vs : List Nat) (flip : Bool := false) : Con := [⟨vs, flip⟩]

-- 3 = 1 AND 2, and (3 or 4)
private def andGate : List Con := [con [-3, 1], con [-3, 2], con [3, -1, -2], con [3, 4]]

#guard removeVar 3 [] [] [1, 2, 3] (andGate.take 3) = some ([1, 2], [])
#guard removeVar 3 [] [con [1, 4], con [2, 4]] [1, 2, 3, 4] andGate = some ([1, 2, 4], [con [1, 4], con [2, 4]])
#guard removeVar 3 [] [] [1, 2, 3, 4] andGate = none
#guard removeVar 3 [] [con [1, 4]] [1, 2, 3, 4] andGate = none
#guard removeVar 3 [] [] [1, 2, 3] (andGate.take 2) = none
#guard removeVar 5 [] [] [1, 2, 3] (andGate.take 3) = none
-- `x` in no constraint has two values
#guard removeVar 5 [] [] [1, 5] [con [1]] = none
-- 3 = 1 only if 2 is true
#guard removeVar 3 [0] [] [1, 2, 3] [con [2], con [-3, 1, -2], con [3, -1, -2]] = some ([1, 2], [con [2]])
#guard removeVar 3 [] [] [1, 2, 3] [con [2], con [-3, 1, -2], con [3, -1, -2]] = none
#guard removeVar 3 [1] [] [1, 2, 3] [con [2], con [-3, 1, -2], con [3, -1, -2]] = none
-- Never both values, and the new constraint must not have the removed variable.
#guard removeVar 3 [] [con [1]] [1, 3] [con [3], con [1, -3]] = some ([1], [con [1]])
#guard removeVar 3 [] [con [3]] [1, 3] [con [3], con [1, -3]] = none
#guard removeVar 17 [] [] ((List.range 17).map (· + 1)) [xorCon ((List.range 17).map (· + 1))] =
  some ((List.range 16).map (· + 1), [])
#guard removeVar 18 [] [] ((List.range 18).map (· + 1)) [xorCon ((List.range 18).map (· + 1))] = none

private def xorGate : List Con := [con [1, 2, 3], con [5, 1], con [1, -2, -3], con [-1, 2, -3], con [-1, -2, 3]]
#guard replace [0, 2, 3, 4] [] [xorCon [1, 2, 3]] [1, 2, 3, 5] xorGate =
  some ([1, 2, 3, 5], [xorCon [1, 2, 3], con [5, 1]])
#guard replace [0, 2, 3, 4] [] [xorCon [1, 2, 3] true] [1, 2, 3, 5] xorGate = none
#guard replace [0, 2, 3] [] [xorCon [1, 2, 3]] [1, 2, 3, 5] xorGate = none
#guard replace [1] [0] [] [1, 2] [con [1], con [1, 2]] = some ([1, 2], [con [1]])
#guard replace [1] [] [] [1, 2] [con [1], con [1, 2]] = none
#guard replace [0] [] [con [1, 7]] [1, 2] [con [1], con [1, 2]] = none

#guard substOr 3 2 [0, 1] [1, 2, 3, 4] andGate = some ([1, 2, 4], [con [1, 4], con [2, 4]])
#guard substOr 3 2 [1, 0] [1, 2, 3, 4] andGate = none
#guard substOr 3 2 [0] [1, 2, 3, 4] andGate = none
#guard substOr 3 3 [0, 1] [1, 2, 3, 4] andGate = none
#guard substOr 3 0 [2] [1, 2, 3, 4] andGate = none
-- 3 = 1 OR 2, once with each sign
#guard substOr 3 0 [1, 2] [1, 2, 3, 4, 5] [con [-3, 1, 2], con [3, -1], con [3, -2], con [3, 4], con [-3, 5]] =
  some ([1, 2, 4, 5], [con [1, 2, 4], con [-1, 5], con [-2, 5]])
-- 3 is also in an XOR
#guard substOr 3 0 [1, 2] [1, 2, 3, 4] [con [-3, 1, 2], con [3, -1], con [3, -2], xorCon [3, 4]] = none
-- (3 xor 4) = 1 OR 2
#guard substOr 3 0 [1, 2] [1, 2, 3, 4]
  [[⟨[3, 4], true⟩, ⟨[1], false⟩, ⟨[2], false⟩], [⟨[3, 4], false⟩, ⟨[1], true⟩], [⟨[2], true⟩, ⟨[3, 4], false⟩]] =
  some ([1, 2, 4], [])

-- 4 = 1 xor 3 after 3 = 1 AND 2, not the other way round
private def chain : List Con := andGate.take 3 ++ [xorCon [1, 3, 4], con [5, 1]]
#guard removeVars [4, 3] [1, 2, 3, 4, 5] chain = some ([1, 2, 5], [con [5, 1]])
#guard removeVars [3, 4] [1, 2, 3, 4, 5] chain = none
#guard removeVars [4, 3, 5] [1, 2, 3, 4, 5] chain = none
#guard removeVars [4, 3, 3] [1, 2, 3, 4, 5] chain = none
#guard removeVars [4, 9] [1, 2, 3, 4, 5] chain = none
#guard removeVars [] [1, 2] [con [1], con [2]] = some ([1, 2], [con [1], con [2]])
private def wideOr (n : Nat) : List Con :=
  (⟨[n + 1], true⟩ :: (List.range n).map fun i => ⟨[i + 1], false⟩) ::
    (List.range n).map fun i => [⟨[n + 1], false⟩, ⟨[i + 1], true⟩]
#guard removeVars [41] ((List.range 41).map (· + 1)) (wideOr 40) = some ((List.range 40).map (· + 1), [])
#guard removeVars [41] ((List.range 41).map (· + 1)) ((wideOr 40).take 40) = none
#guard removeVars [41] ((List.range 41).map (· + 1)) ((wideOr 40).eraseIdx 0) = none
#guard removeVars [41] ((List.range 41).map (· + 1)) ([⟨[41], false⟩, ⟨[1], false⟩] :: wideOr 40) = none

-- The count stays the same.
private def cnt (V : List Nat) (R : List Con) : Nat := count V (evalAll R) fun _ => false
#guard cnt [1, 2, 3, 4] andGate = 5 ∧ cnt [1, 2, 4] [con [1, 4], con [2, 4]] = 5
end

end Define
end Certify
