import Certify

open Certify

def fail (m : String) : IO UInt32 := do
  IO.println s!"s NOT CERTIFIED\nc {m}"
  return 1

/-- Usage: certify CNF CIRCUIT, the circuit as printed by `bdnnf dump`. -/
def main (args : List String) : IO UInt32 := do
  let [cnf, circ] := args | IO.eprintln "Usage: certify <cnf> <output of bdnnf dump>"; return 2
  match parseCnf (← IO.FS.readFile cnf), parseDump (← IO.FS.readFile circ) with
  | .error e, _ => IO.eprintln s!"{cnf}: {e}"; return 2
  | _, .error e => IO.eprintln s!"{circ}: {e}"; return 2
  | .ok (n, F), .ok d =>
    -- the constants, as circuits of their own
    let (nodes, root) := match d.root with
      | some 1 => ([[[]]], 0)
      | some r => (d.nodes.toList, r - 2)
      | none => ([], 0)
    if d.root = some 0 then
      IO.println "s CERTIFIED LOWER BOUND\nc s lower bound 0"
      return 0
    match checkReverse n F nodes root with
    | none => fail "the circuit is malformed, or has a model that the CNF does not have"
    | some c =>
      IO.println s!"s CERTIFIED LOWER BOUND\nc s lower bound {c}"
      return 0
