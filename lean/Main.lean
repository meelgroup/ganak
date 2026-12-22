import Certify
import Certify.CountCheck
import Certify.CountParse

open Certify

def reject (m : String) : IO UInt32 := do
  IO.println s!"s NOT CERTIFIED\nc {m}"
  return 1

def accept (c : Nat) : IO UInt32 := do
  IO.println s!"s CERTIFIED\nc s exact arb int {c}"
  return 0

def lower (c : Nat) : IO UInt32 := do
  IO.println s!"s CERTIFIED LOWER BOUND\nc s lower bound {c}"
  return 0

def orDie {α} (file : String) (r : Parse α) : IO α :=
  match r with
  | .ok a => return a
  | .error e => throw (IO.userError s!"{file}: {e}")

def usage : String := "Usage: certify <cnf> <circuit> [proof]
       certify --count <cnf> <counting proof>

The circuit is the output of `bdnnf dump`, the proof can be binary or text. With a proof, prints the exact model count of the
CNF, without one a lower bound; a `c p show` line in the CNF makes it the projected count. An answer after \"s CERTIFIED\" is right by `check_sound`,
`checkUnsat_sound` (exact) or `checkReverse_le` (lower bound).

With --count there is no circuit, and only the count is certified: \"s CERTIFIED COUNT\" is right by `checkCount_sound`.
The CNF must not be projected."

def run (cnf circ : String) (proof : Option String) : IO UInt32 := do
  let inp ← orDie cnf (parseCnf (← IO.FS.readFile cnf))
  let (n, F, shown) := (inp.vars, inp.cnf, inp.shown)
  let P := inProj shown
  let d ← orDie circ (parseDump (← IO.FS.readFile circ))
  let steps ← match proof with
    | none => pure none
    | some p => do
      let b ← IO.FS.readBinFile p
      let steps ← if isBinary b then pure (parseBinary b) else parseProof <$> IO.FS.readFile p
      pure (some (← orDie p steps))
  let some root := d.root | reject "the circuit has no root"
  if root = 0 then
    match steps with
    | none => lower 0
    | some steps => if checkUnsat n F steps then accept 0 else reject "the proof does not refute the CNF"
  else
    -- a circuit that is just "true" has no node
    let (nodes, root, steps) :=
      if root = 1 then
        let m := F.length
        (#[[[]]], 0, steps.map fun _ => [.define (m + 1) 0 0, .notRoot (m + 2), .add (m + 3) [] [m + 1, m + 2]])
      else (d.nodes, root - 2, steps)
    match steps with
    | none =>
      match checkReverse n P F nodes.toList root with
      | some c => lower c
      | none => reject "the circuit is malformed, or has a model that the CNF does not have"
    | some steps =>
      match check n P F nodes root steps with
      | some c => accept c
      | none =>
        if (checkReverse n P F nodes.toList root).isSome then reject "the proof is wrong or incomplete"
        else reject "the circuit is malformed, or has a model that the CNF does not have"

def runCount (cnf proof : String) : IO UInt32 := do
  let inp ← orDie cnf (parseCnf (← IO.FS.readFile cnf))
  let P := inProj inp.shown
  if !(List.range inp.vars).all fun v => P (v + 1) then
    return ← reject "the CNF is projected, which --count does not support"
  let p ← orDie proof (parseCountProof (← IO.FS.readFile proof))
  match checkCount inp.vars inp.cnf p with
  | some c =>
    IO.println s!"s CERTIFIED COUNT\nc s exact arb int {c}"
    return 0
  | none =>
    if (Rewrite.run inp.vars inp.cnf p.rewrite).isSome then reject "the tree does not count the constraints"
    else reject "the constraints do not follow from the CNF, or do not imply it"

def guarded (x : IO UInt32) : IO UInt32 :=
  tryCatch x fun e => do
    IO.eprintln s!"{e}"
    return 2

def main : List String → IO UInt32
  | ["--count", cnf, proof] => guarded (runCount cnf proof)
  | [cnf, circ] => guarded (run cnf circ none)
  | [cnf, circ, proof] => guarded (run cnf circ (some proof))
  | _ => do
    IO.eprintln usage
    return 2
