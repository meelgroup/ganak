-- SPDX-License-Identifier: MIT

/-
Finds out why `checkReverse` rejected a circuit, for the error message.
Only messages: nothing here is proven or has to be trusted.
-/
import Certify.Reverse

namespace Certify

def showLits (c : Clause) : String :=
  "[" ++ " ".intercalate (c.map fun l => (if l.pos then "" else "-") ++ toString l.var) ++ "]"

def whyNotArc (P : Nat → Bool) (infos : Array Stored) (a : Arc) : String :=
  match a.find? fun x => (checkItem P infos x).isNone with
  | some (.node i) => s!"its child {i + 2} does not come before it"
  | some _ => "it has a variable that it must not have"
  | none => "two parts of an AND share a variable"

def whyNotNode (P : Nat → Bool) (infos : Array Stored) (nd : Node) : String := Id.run do
  if nd.isEmpty then return "it is an OR without arcs"
  for a in nd do
    if (checkArc P infos a).isNone then return whyNotArc P infos a
  let mut rest := nd
  for a in nd do
    rest := rest.drop 1
    if !rest.all (exclusive P a) then return "two arcs of an OR do not exclude each other"
  return "the arcs of an OR are not over the same variables"

def whyNotReverse (n : Nat) (P : Nat → Bool) (F : Cnf) (nodes : Array Node) (root : Nat) : String := Id.run do
  let mut infos : Array Stored := #[]
  for nd in nodes do
    match checkNode P infos nd with
    | some i => infos := infos.push (Info.store i)
    | none => return s!"node {infos.size + 2} of the circuit is wrong: {whyNotNode P infos nd}"
  match infos[root]?.map Stored.info with
  | none => return "the circuit does not have its root node"
  | some (v, _) =>
    if let some x := v.find? fun x => x = 0 || x > n then return s!"the circuit has variable {x}, the CNF only {n}"
    let seen := v.foldl (fun (a : Array Bool) x => a.setD x true) (mkArray (n + 1) false)
    for x in [1:n + 1] do
      if P x && !seen.getD x false then return s!"the circuit does not have variable {x}"
    let mut k := 1
    for c in F do
      if !implies nodes.toList root c then return s!"the circuit has a model that violates clause {k} of the CNF, {showLits c}"
      k := k + 1
    return "the circuit does not fit the CNF"

end Certify
