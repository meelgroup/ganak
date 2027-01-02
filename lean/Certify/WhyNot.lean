-- SPDX-License-Identifier: MIT

/-
Finds out why a node was rejected, for the error message.
Only messages: nothing here is proven or has to be trusted.
-/
import Certify.Words

namespace Certify

def showLits (c : Clause) : String :=
  "[" ++ " ".intercalate (c.map fun l => (if l.pos then "" else "-") ++ toString l.var) ++ "]"

/-- `k`: the words of a set of variables. -/
def whyNotArc (R : Table Words.Fast) (k : Nat) (a : Arc) : String :=
  match a.find? fun | .node j => (R.find j).isNone | .lit l => k ≤ l.var / 63 | .free v => k ≤ v / 63 with
  | some (.node j) => s!"its child {j + 2} does not come before it, or was deleted"
  | some _ => "it has a variable that the CNF does not have"
  | none => "two parts of an AND share a variable"

def whyNotNode (P : Nat → Bool) (R : Table Words.Fast) (k : Nat) (nd : Node) : String := Id.run do
  if nd.isEmpty then return "it is an OR without arcs"
  for a in nd do
    if (Words.arc P R a (mkArray k 0) 1).isNone then return whyNotArc R k a
  let mut rest := nd
  for a in nd do
    rest := rest.drop 1
    if !rest.all (exclusive P a) then return "two arcs of an OR do not exclude each other"
  return "the arcs of an OR are not over the same variables"

end Certify
