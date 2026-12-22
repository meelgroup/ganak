import Certify.Check
import Certify.CountCheck

/-! The checks in pieces, to show how far they are. The theorems say that the pieces give the same answer. -/

namespace Certify

abbrev Rest := List Step × Db × Marks

/-- At most this many steps: the answer, or what is left to do. -/
def someSteps (n : Nat) (nodes : Array Node) (root : Option Nat) : Nat → List Step → Db → Marks → Sum Bool Rest
  | 0, ss, db, m => .inr (ss, db, m)
  | _ + 1, [], _, _ => .inl false
  | k + 1, .add id c hints :: ss, db, m =>
    match lookup db hints with
    | none => .inl false
    | some cs =>
      match rup (assume m.clear c) cs with
      | (false, _) => .inl false
      | (true, m) => if c.isEmpty then .inl true else match insert db id c with
          | none => .inl false
          | some db => someSteps n nodes root k ss db m
  | k + 1, .define id i j :: ss, db, m =>
    match nodes[i]? with
    | none => .inl false
    | some nd =>
      match nd[j]? with
      | none => .inl false
      | some a =>
        if a.all (itemInRange n) then match insert db id (⟨n + 1 + i, true⟩ :: a.filterMap (negItem n)) with
          | none => .inl false
          | some db => someSteps n nodes root k ss db m
        else .inl false
  | k + 1, .notRoot id :: ss, db, m =>
    match root with
    | none => .inl false
    | some r =>
      match insert db id [⟨n + 1 + r, false⟩] with
      | none => .inl false
      | some db => someSteps n nodes root k ss db m
  | k + 1, .delete ids :: ss, db, m => someSteps n nodes root k ss (remove db ids) m

def finish (n : Nat) (nodes : Array Node) (root : Option Nat) : Sum Bool Rest → Bool
  | .inl b => b
  | .inr (ss, db, m) => runSteps n nodes root ss db m

theorem someSteps_eq {n : Nat} {nodes : Array Node} {root : Option Nat} : ∀ (k : Nat) (ss : List Step) (db : Db) (m : Marks),
    finish n nodes root (someSteps n nodes root k ss db m) = runSteps n nodes root ss db m
  | 0, _, _, _ => rfl
  | _ + 1, [], _, _ => rfl
  | k + 1, .add id c hints :: ss, db, m => by
    unfold someSteps runSteps
    cases lookup db hints with
    | none => rfl
    | some cs =>
      dsimp only
      cases rup (assume m.clear c) cs with
      | mk ok m' => cases ok with
        | false => rfl
        | true =>
          dsimp only
          cases List.isEmpty c with
          | true => rfl
          | false =>
            simp only [Bool.false_or, if_neg Bool.false_ne_true]
            cases insert db id c with
            | none => rfl
            | some db => exact someSteps_eq k _ _ _
  | k + 1, .define id i j :: ss, db, m => by
    unfold someSteps runSteps
    cases nodes[i]? with
    | none => rfl
    | some nd =>
      dsimp only
      cases nd[j]? with
      | none => rfl
      | some a =>
        dsimp only
        cases a.all (itemInRange n) with
        | false => rfl
        | true =>
          simp only [Bool.true_and, if_true]
          cases insert db id (⟨n + 1 + i, true⟩ :: a.filterMap (negItem n)) with
          | none => rfl
          | some db => exact someSteps_eq k _ _ _
  | k + 1, .notRoot id :: ss, db, m => by
    unfold someSteps runSteps
    cases root with
    | none => rfl
    | some r =>
      dsimp only
      cases insert db id [⟨n + 1 + r, false⟩] with
      | none => rfl
      | some db => exact someSteps_eq k _ _ _
  | k + 1, .delete ids :: ss, db, m => by
    unfold someSteps runSteps
    exact someSteps_eq k _ _ _

/-- Tells `left` how many steps are left. -/
partial def stepsIO (n : Nat) (nodes : Array Node) (root : Option Nat) (left : Nat → IO Unit) (total : Nat)
    (ss : List Step) (db : Db) (m : Marks) : IO { b : Bool // b = runSteps n nodes root ss db m } := do
  let size := 4096
  match h : someSteps n nodes root size ss db m with
  | .inl b => return ⟨b, by rw [← someSteps_eq size, h]; rfl⟩
  | .inr (ss', db', m') =>
    left (total - size)
    let ⟨b, e⟩ ← stepsIO n nodes root left (total - size) ss' db' m'
    return ⟨b, by rw [e, ← someSteps_eq size ss, h]; rfl⟩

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
def countIO (tell : Nat → IO Unit) (n : Nat) (F : Cnf) (p : CountProof) : IO { r : Option Nat // r = checkCount n F p } := do
  match h : Rewrite.run n F p.rewrite with
  | none => return ⟨none, by rw [checkCount, h]⟩
  | some R =>
    let ⟨E, e⟩ ← lemmasIO tell p.lemmas #[]
    IO.lazyPure fun _ => ⟨E.bind fun E => p.tree.run E 0 (upTo n) R, by
      rw [checkCount, h, e]; show _ = runProof _ _ _ _; unfold runProof; cases addLemmas p.lemmas #[] <;> rfl⟩

def checkIO (left : Nat → IO Unit) (n : Nat) (P : Nat → Bool) (F : Cnf) (nodes : Array Node) (root : Nat)
    (proof : List Step) : IO { r : Option Nat // r = check n P F nodes root proof } := do
  match h : checkReverse n P F nodes.data root with
  | none => return ⟨none, by rw [check, h]⟩
  | some c =>
    let ⟨b, e⟩ ← stepsIO n (ofList (nodes.data.map (dropNode P))) (some root) left proof.length proof (inputs F)
      (Marks.empty (2 * (n + nodes.size) + 4))
    return ⟨if inRange n F && b then some c else none, by rw [check, h, e]⟩

def unsatIO (left : Nat → IO Unit) (n : Nat) (F : Cnf) (proof : List Step) : IO { b : Bool // b = checkUnsat n F proof } :=
  stepsIO 0 #[] none left proof.length proof (inputs F) (Marks.empty (2 * n + 2))

/-! What was checked, by kind -/

def Tree.kind : Tree → String × List Tree
  | .done => ("free", []) | .zero => ("contradiction", [])
  | .elim _ _ t | .elims _ t => ("elimination", [t])
  | .step s t => (match s with
      | .unused _ | .define .. => "removed definition" | .replace .. | .orOf .. => "replacement"
      | .pigeons _ => "pigeonhole" | .twins _ => "equal forms" | .units => "propagation" | .extend _ => "definition", [t])
  | .split _ a b => ("split", [a, b]) | .sub _ a b => ("subtraction", [a, b])
  | .parts _ a b => ("parts", [a, b]) | .cube _ a b => ("split on several", [a, b])
  | .refute _ => ("refutation", []) | .use .. => ("lemma use", []) | .tables _ => ("tables", [])
  | .sweep _ => ("sweep", []) | .domains _ => ("domain search", []) | .color _ => ("coloring", []) | .blocks _ => ("blocks", []) | .bulk _ => ("all inputs", [])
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
