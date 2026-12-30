-- SPDX-License-Identifier: MIT

/-
The checks of Check.lean and CountCheck.lean in small pieces, so that the program can show how far it is and
say which step is wrong. Theorems say that the pieces give the same answer.
-/
import Certify.Check
import Certify.CountCheck
import Certify.WhyNot

namespace Certify

abbrev Rest := List Step × Db × Marks

/-- Why `rup` fails, for hints with their numbers. -/
def whyNot (m : Marks) : List (Nat × Clause) → String
  | [] => "no conflict after the last hint"
  | (i, c) :: cs =>
    match c.filter (fun l => !m.has l.neg.code) with
    | [] => "conflict"
    | u :: us => if us.all (· == u) then whyNot (m.set u.code) cs
      else s!"hint {i}, {showLits c}, is not a unit: {showLits (u :: us)} is left"

def noHint (db : Db) (hints : List Nat) : String :=
  match hints.find? fun i => match db[i]? with | some (some _) => false | _ => true with
  | some i => s!"hint {i} does not exist"
  | none => "a hint does not exist"

def whyNotAdd (db : Db) (m : Marks) (c : Clause) (hints : List Nat) : String :=
  match lookup db hints with
  | none => noHint db hints
  | some cs => s!"{showLits c} does not follow from its hints: {whyNot (assume m.clear c) (hints.zip cs)}"

def badId (id : Nat) : String := s!"step {id}: its ID is not larger than all before it"

/-- At most this many steps: the answer (`none`: accepted, else what is wrong), or what is left to do. -/
def someSteps (n : Nat) (nodes : Nat → Option Node) (root : Option Nat) : Nat → List Step → Db → Marks → Sum (Option String) Rest
  | 0, ss, db, m => .inr (ss, db, m)
  | _ + 1, [], _, _ => .inl (some "the proof does not end in the empty clause")
  | k + 1, .add id c hints :: ss, db, m =>
    match rupIds db (assume m.clear c) hints with
    | (false, m) => .inl (some s!"step {id}: {whyNotAdd db m c hints}")
    | (true, m) => if c.isEmpty then .inl none else match insert db id c with
        | none => .inl (some (badId id))
        | some db => someSteps n nodes root k ss db m
  | k + 1, .define id i j :: ss, db, m =>
    match nodes i with
    | none => .inl (some s!"step {id}: the circuit has no node {i + 2}")
    | some nd =>
      match nd[j]? with
      | none => .inl (some s!"step {id}: node {i + 2} has no arc {j}")
      | some a =>
        if a.all (itemInRange n) then match insert db id (⟨n + 1 + i, true⟩ :: a.filterMap (negItem n)) with
          | none => .inl (some (badId id))
          | some db => someSteps n nodes root k ss db m
        else .inl (some s!"step {id}: arc {j} of node {i + 2} has a variable that is not in the CNF")
  | k + 1, .notRoot id :: ss, db, m =>
    match root with
    | none => .inl (some s!"step {id}: there is no root")
    | some r =>
      match insert db id [⟨n + 1 + r, false⟩] with
      | none => .inl (some (badId id))
      | some db => someSteps n nodes root k ss db m
  | k + 1, .delete ids :: ss, db, m => someSteps n nodes root k ss (remove db ids) m

/-- If the steps so far are fine and the rest, `t`, is, then all are. -/
def Fine (n : Nat) (nodes : Nat → Option Node) (root : Option Nat) (t : List Step) : Sum (Option String) Rest → Prop
  | .inl e => e = none
  | .inr (ss, db, m) => runSteps n nodes root (ss ++ t) db m = true

theorem someSteps_more {n : Nat} {nodes nodes' : Nat → Option Node} {root : Option Nat} {t : List Step}
    (sub : ∀ i nd, nodes i = some nd → nodes' i = some nd) :
    ∀ (k : Nat) (ss : List Step) (db : Db) (m : Marks), Fine n nodes' root t (someSteps n nodes root k ss db m) →
      runSteps n nodes' root (ss ++ t) db m = true
  | 0, _, _, _, h => h
  | _ + 1, [], _, _, h => by cases h
  | k + 1, .add id c hints :: ss, db, m, h => by
    unfold someSteps at h
    rw [List.cons_append]
    unfold runSteps
    cases hr : rupIds db (assume m.clear c) hints with
    | mk ok m' =>
      rw [hr] at h
      cases ok with
      | false => cases h
      | true =>
        dsimp only at h ⊢
        cases hc : List.isEmpty c with
        | true => rfl
        | false =>
          simp only [hc, Bool.false_or, if_neg Bool.false_ne_true] at h ⊢
          cases hi : insert db id c with
          | none => rw [hi] at h; cases h
          | some db => rw [hi] at h; exact someSteps_more sub k _ _ _ h
  | k + 1, .define id i j :: ss, db, m, h => by
    unfold someSteps at h
    rw [List.cons_append]
    unfold runSteps
    cases hn : nodes i with
    | none => rw [hn] at h; cases h
    | some nd =>
      rw [hn] at h
      rw [sub i nd hn]
      dsimp only at h ⊢
      cases ha : nd[j]? with
      | none => rw [ha] at h; cases h
      | some a =>
        rw [ha] at h
        dsimp only at h ⊢
        cases hr : a.all (itemInRange n) with
        | false => simp only [hr] at h; cases h
        | true =>
          simp only [hr, Bool.true_and, if_true] at h ⊢
          cases hi : insert db id (⟨n + 1 + i, true⟩ :: a.filterMap (negItem n)) with
          | none => rw [hi] at h; cases h
          | some db => rw [hi] at h; exact someSteps_more sub k _ _ _ h
  | k + 1, .notRoot id :: ss, db, m, h => by
    unfold someSteps at h
    rw [List.cons_append]
    unfold runSteps
    cases root with
    | none => cases h
    | some r =>
      dsimp only at h ⊢
      cases hi : insert db id [⟨n + 1 + r, false⟩] with
      | none => rw [hi] at h; cases h
      | some db => rw [hi] at h; exact someSteps_more sub k _ _ _ h
  | k + 1, .delete ids :: ss, db, m, h => by
    unfold someSteps at h
    rw [List.cons_append]
    unfold runSteps
    exact someSteps_more sub k _ _ _ h

theorem someSteps_ok {n : Nat} {nodes : Nat → Option Node} {root : Option Nat} {t : List Step} (k : Nat) (ss : List Step) (db : Db) (m : Marks) :
    Fine n nodes root t (someSteps n nodes root k ss db m) → runSteps n nodes root (ss ++ t) db m = true :=
  someSteps_more (fun _ _ h => h) k ss db m

/-- Where the steps of a proof come from, a few at a time, so that they need not be in memory all at once. -/
structure Source (At : Type) where
  start : At
  /-- No steps: the end. -/
  next : At → IO (List Step × At)

/-- What is wrong, `none` if nothing: then the steps that were read are a refutation. -/
partial def stepsIO {At : Type} (n : Nat) (nodes : Nat → Option Node) (root : Option Nat) (src : Source At) (a : At) (db : Db) (m : Marks) :
    IO { e : Option String // e = none → ∃ ss, runSteps n nodes root ss db m = true } := do
  let (ss, a) ← src.next a
  if ss.isEmpty then return ⟨some "the proof does not end in the empty clause", fun h => nomatch h⟩
  match h : someSteps n nodes root ss.length ss db m with
  | .inl e => return ⟨e, fun he => ⟨ss ++ [], someSteps_ok _ ss db m (by rw [h]; exact he)⟩⟩
  | .inr (rest, db', m') =>
    let ⟨e, he⟩ ← stepsIO n nodes root src a db' m'
    match rest, h with
    | [], h => return ⟨e, fun h0 => let ⟨t, ht⟩ := he h0; ⟨ss ++ t, someSteps_ok _ ss db m (by rw [h]; exact ht)⟩⟩
    | _ :: _, _ => return ⟨some "internal error", fun h => nomatch h⟩ -- cannot happen, all steps were done

def lemmasIO (tell : Nat → IO Unit) : (ss : List Stated) → (E : Array Lemma) → IO { r : Option (Array Lemma) // r = addLemmas ss E }
  | [], E => return ⟨some E, rfl⟩
  | s :: ss, E => do
    match h : s.check E with
    | some L =>
      let k := E.size + 1
      let E' := E.push L
      tell k
      let ⟨r, e⟩ ← lemmasIO tell ss E'
      return ⟨r, by rw [e, addLemmas, h]⟩
    | none => return ⟨none, by rw [addLemmas, h]⟩

/-- `tell` gets the number of lemmas done. -/
def checkCountIO (tell : Nat → IO Unit) (n : Nat) (F : Cnf) (p : CountProof) : IO { r : Option Nat // r = checkCount n F p } := do
  match h : Rewrite.run n F p.rewrite with
  | none => return ⟨none, by simp only [checkCount, h]⟩
  | some R =>
    let ⟨E, e⟩ ← lemmasIO tell p.lemmas #[]
    IO.lazyPure fun _ => ⟨E.bind fun E => p.tree.run E 0 (upTo n) R, by
      simp only [checkCount, h]; rw [e]; show _ = runProof _ _ _ _; unfold runProof; cases addLemmas p.lemmas #[] <;> rfl⟩

def countIO (tell : Nat → IO Unit) (n : Nat) (P : Nat → Bool) (F : Cnf) (p : CountProof) :
    IO { r : Option Nat // r = checkProjCount n P F p } := do
  match h : Solution.takeAll n P p.solutions F with
  | none => return ⟨none, by simp only [checkProjCount, h]⟩
  | some F =>
    let u := unproject n P F p.hide
    let ⟨r, e⟩ ← checkCountIO tell n (u.getD F) p
    return ⟨addSolutions u.isSome p.solutions.length r, by simp only [checkProjCount, h, e]⟩

/-- The number of models of the CNF, projected to `P`, see `check_sound`, or what is wrong. `tell`: see `checkNodesIO`. -/
def checkExtIO {At : Type} (tell : String → Nat → Nat → IO Unit) (n : Nat) (P O : Nat → Bool) (F : Cnf) (nodes : Array Node) (root : Nat)
    (src : Source At) : IO { r : Except String Nat // ∀ c, r = .ok c → ∃ proof H, checkExt n P O F nodes root proof H = some c } := do
  let ⟨reverse, h⟩ ← checkReverseIO tell n O F nodes.data root
  match reverse, h with
  | none, _ => return ⟨.error (whyNotReverse n O F nodes root), fun _ e => nomatch e⟩
  | some c, h =>
    match hF : inRange n F with
    | false => return ⟨.error "the CNF has a variable that is out of range", fun _ e => nomatch e⟩
    | true =>
      let ⟨seen, hs⟩ : { a // a = ofList (nodes.data.map (dropNode P)) } := ⟨ofList (dropNodes P nodes.data), by rw [dropNodes_eq]⟩
      let ⟨e, he⟩ ← stepsIO n (seen[·]?) (some root) src src.start (inputs F)
        (Marks.empty (2 * (n + nodes.size) + 4))
      match e with
      | none => return ⟨.ok c, fun d hd => by
          cases hd
          obtain ⟨proof, hp⟩ := he rfl
          obtain ⟨H, h⟩ := h c rfl
          exact ⟨proof, H, by rw [hs] at hp; simp only [checkExt, h, hF, hp]; rfl⟩⟩
      | some m => return ⟨.error m, fun _ e => nomatch e⟩

/-- For a circuit that is just "false". -/
def unsatIO {At : Type} (n : Nat) (F : Cnf) (src : Source At) :
    IO { e : Option String // e = none → ∀ P, projCount n P F = 0 } := do
  let ⟨e, he⟩ ← stepsIO 0 (fun _ => none) none src src.start (inputs F) (Marks.empty (2 * n + 2))
  return ⟨e, fun h P => let ⟨_, hp⟩ := he h; checkUnsat_sound hp⟩

/-! What was checked, by kind -/

def Tree.kind : Tree → String × List Tree
  | .done => ("free", []) | .zero => ("contradiction", [])
  | .elims _ t => ("elimination", [t])
  | .step s t => (match s with
      | .unused _ | .define .. => "removed definition" | .replace .. => "replacement"
      | .pigeons _ => "pigeonhole" | .twins _ => "equal forms" | .units => "propagation" | .extend _ => "definition", [t])
  | .split _ a b => ("split", [a, b]) | .sub _ a b => ("subtraction", [a, b])
  | .parts _ a b => ("parts", [a, b])
  | .refute _ => ("refutation", []) | .use .. => ("lemma use", []) | .tables _ => ("tables", [])
  | .sweep _ => ("sweep", []) | .domains _ => ("domain search", []) | .color _ => ("coloring", []) | .blocks _ => ("blocks", []) | .bulk _ => ("all inputs", [])
  | .join _ => ("decision diagrams", [])
  | .orbit _ _ t => ("symmetry", [t]) | .orbitRest _ a b => ("symmetry", [a, b])
  | .binom _ t => ("symmetry", [t]) | .weaken _ t => ("weakening", [t])
  | .pick a b => ("", [a, b])

partial def countKinds : List Tree → List (String × Nat) → List (String × Nat)
  | [], acc => acc
  | t :: ts, acc =>
    let (k, sub) := t.kind
    countKinds (sub ++ ts) (if k = "" then acc else bump k acc)
where bump (k : String) : List (String × Nat) → List (String × Nat)
  | [] => [(k, 1)]
  | (j, c) :: l => if j = k then (j, c + 1) :: l else (j, c) :: bump k l

end Certify
