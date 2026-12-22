import Certify
import Certify.CountCheck
import Certify.CountParse
import Certify.Progress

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

/-- A CNF, unpacked by `gzip` if its name says so. -/
def readCnf (file : String) : IO Input := do
  if !file.endsWith ".gz" then return ← orDie file (parseCnf (← IO.FS.readFile file))
  let r ← IO.Process.output { cmd := "gzip", args := #["-dc", "--", file] }
  if r.exitCode ≠ 0 then throw (IO.userError s!"{file}: gzip failed: {r.stderr}")
  orDie file (parseCnf r.stdout)

/-- Reads a file that is binary or text. -/
def readEither {α} (file : String) (isBin : ByteArray → Bool) (bin : ByteArray → Parse α) (text : String → Parse α) : IO α := do
  let b ← IO.FS.readBinFile file
  if isBin b then return ← orDie file (bin b)
  match String.fromUTF8? b with
  | some s => orDie file (text s)
  | none => throw (IO.userError s!"{file}: neither text nor a binary file of ganak")

/-- Milliseconds as seconds. -/
def secs (ms : Nat) : String :=
  let r := toString (ms % 1000 / 10)
  s!"{ms / 1000}.{if r.length < 2 then "0" ++ r else r}"

def perSec (k ms : Nat) : Nat := k * 1000 / max ms 1

def say (m : String) : IO Unit := do
  IO.println s!"c o [certify] {m}"
  (← IO.getStdout).flush

/-- Prints what `state` has at 2, 4, .. 64 s, then every minute. -/
partial def ticker (start : Nat) (state : IO.Ref String) (next : Nat) : IO Unit := do
  IO.sleep 100
  let ms := (← IO.monoMsNow) - start
  if ms < 1000 * next then ticker start state next
  else
    say s!"{← state.get} T: {secs ms}"
    ticker start state (if next < 64 then 2 * next else next + 60)

def timed {α} (x : IO α) : IO (α × Nat) := do
  let t ← IO.monoMsNow
  let a ← x
  return (a, (← IO.monoMsNow) - t)

/-- `k` things of a kind and how many per second. -/
def rate (k : Nat) (what : String) (ms : Nat) : String := s!"{k} {what} ({perSec k ms}/s)"

def stepStats (steps : List Step) (ms : Nat) : IO Unit := do
  let (adds, hints, defs, dels) := steps.foldl (init := (0, 0, 0, 0)) fun (a, h, f, d) => fun
    | .add _ _ hs => (a + 1, h + hs.length, f, d)
    | .define .. => (a, h, f + 1, d)
    | .notRoot _ => (a, h, f, d)
    | .delete ids => (a, h, f, d + ids.length)
  say s!"checked {rate steps.length "steps" ms}: {rate adds "derived clauses" ms}, {rate hints "hints" ms}, {defs} definition clauses, {dels} deletions"

def usage : String := "Usage: certify <cnf> <circuit> [proof]
       certify --count <cnf> <counting proof>

The circuit is from `ganak --compile C --uncompressed`, or the output of `bdnnf dump`. The proof can be binary or text.
A CNF that ends in .gz is unpacked with `gzip`. With a proof, prints the exact model count of the
CNF, without one a lower bound; a `c p show` line in the CNF makes it the projected count. An answer after \"s CERTIFIED\" is right by `check_sound`,
`checkUnsat_sound` (exact) or `checkReverse_le` (lower bound).

With --count there is no circuit, and only the count is certified: \"s CERTIFIED COUNT\" is right by `checkCount_sound`.
The CNF must not be projected."

def run (cnf circ : String) (proof : Option String) : IO UInt32 := do
  let start ← IO.monoMsNow
  let state ← IO.mkRef "reading"
  let _ ← IO.asTask (prio := .dedicated) (ticker start state 2)
  let inp ← readCnf cnf
  let (n, F, shown) := (inp.vars, inp.cnf, inp.shown)
  let P := inProj shown
  let d ← readEither circ isCircuit parseCircuit parseDump
  let steps ← match proof with
    | none => pure none
    | some p => some <$> readEither p isBinary parseBinary parseProof
  let readMs := (← IO.monoMsNow) - start
  state.set "circuit against the CNF"
  let total := (steps.map List.length).getD 0
  let left := fun k => state.set s!"steps {total - k}/{total}"
  let report := fun (ms : Nat) => do
    say s!"checked {F.length} clauses, {d.nodes.size} nodes, {d.nodes.foldl (fun k nd => k + nd.length) 0} arcs"
    if let some steps := steps then stepStats steps ms
    say s!"time: reading {secs readMs}, checking {secs ms}"
  let some root := d.root | reject "the circuit has no root"
  if root = 0 then
    match steps with
    | none => lower 0
    | some steps =>
      match ← timed (unsatIO left n F steps) with
      | (⟨none, _⟩, ms) =>
        report ms
        accept 0
      | (⟨some e, _⟩, _) => reject e
  else
    -- a circuit that is just "true" has no node
    let (nodes, root, steps) :=
      if root = 1 then
        let m := F.length
        (#[[[]]], 0, steps.map fun _ => [.define (m + 1) 0 0, .notRoot (m + 2), .add (m + 3) [] [m + 1, m + 2]])
      else (d.nodes, root - 2, steps)
    match steps with
    | none =>
      match ← timed (IO.lazyPure fun _ => checkReverse n P F nodes.toList root) with
      | (some c, ms) =>
        report ms
        lower c
      | (none, _) => reject "the circuit is malformed, or has a model that the CNF does not have"
    | some steps =>
      match ← timed (checkIO left n P F nodes root steps) with
      | (⟨.ok c, _⟩, ms) =>
        report ms
        accept c
      | (⟨.error e, _⟩, _) => reject e

def runCount (cnf proof : String) : IO UInt32 := do
  let start ← IO.monoMsNow
  let state ← IO.mkRef "reading"
  let _ ← IO.asTask (prio := .dedicated) (ticker start state 2)
  let inp ← readCnf cnf
  let P := inProj inp.shown
  if !(List.range inp.vars).all fun v => P (v + 1) then
    return ← reject "the CNF is projected, which --count does not support"
  let p ← orDie proof (parseCountProof (← IO.FS.readFile proof))
  let readMs := (← IO.monoMsNow) - start
  let total := p.lemmas.length
  let tell := fun k => state.set (if k = total then s!"lemmas {k}/{total}, main tree" else s!"lemmas {k}/{total}")
  tell 0
  match ← timed (countIO tell inp.vars inp.cnf p) with
  | (⟨some c, _⟩, ms) =>
    let kinds := countKinds (p.tree :: p.lemmas.map (·.proof)) []
    say s!"checked {inp.cnf.length} clauses, {p.rewrite.adds.length} derived constraints, {rate total "lemmas" ms}, {rate (kinds.foldl (· + ·.2) 0) "rules" ms}"
    say s!"rules: {", ".intercalate (kinds.map fun (k, c) => s!"{k} {c}")}"
    say s!"time: reading {secs readMs}, checking {secs ms}"
    IO.println s!"s CERTIFIED COUNT\nc s exact arb int {c}"
    return 0
  | (⟨none, _⟩, _) =>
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
