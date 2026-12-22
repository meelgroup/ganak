-- SPDX-License-Identifier: MIT

/-
The program `certify`: reads the files, runs the checker and prints the result, the progress and the errors.
The theorems are about the functions that it calls, `checkIO`, `unsatIO`, `checkReverse` and `countIO`.
-/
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

/-- What a file starts like, if known. -/
def kind (b : ByteArray) : Option String :=
  let starts := fun (m : ByteArray) => (b.extract 0 m.size).data == m.data
  if isCircuit b || starts "bdnnf ".toUTF8 then some "a circuit"
  else if isBinary b then some "a proof for a circuit"
  else if starts "count ".toUTF8 then some "a proof for --count"
  else if starts "p cnf".toUTF8 || starts "c ".toUTF8 then some "a CNF"
  else none

def failFile {α} (file m : String) : IO α := throw (IO.userError s!"{file}: {m}")

/-- Reads a file once (it can be a pipe). `want`: the `kind` it must not differ from. -/
def readBytes (file want : String) : IO ByteArray := do
  let b ← tryCatch (IO.FS.readBinFile file) fun e => failFile file ((toString e).splitOn "\n").head!
  if let some k := kind b then
    if k ≠ want then throw (IO.userError s!"{file} is {k}, not {want}")
  return b

def text {α} (file : String) (b : ByteArray) (parse : String → Parse α) : IO α :=
  match String.fromUTF8? b with
  | some s => orDie file (parse s)
  | none => failFile file "not a text file, and not a binary file of ganak"

def readCnf (file : String) : IO Input := do
  let b ← readBytes file "a CNF"
  if (b.extract 0 2).data != #[0x1f, 0x8b] then return ← text file b parseCnf
  -- through stdin, or gzip wants the name to end in .gz
  let r ← IO.Process.output { cmd := "sh", args := #["-c", "gzip -dc < \"$1\"", "sh", file] }
  if r.exitCode ≠ 0 then failFile file s!"gzip failed: {r.stderr.trim}"
  orDie file (parseCnf r.stdout)

/-- Milliseconds as seconds. -/
def secs (ms : Nat) : String :=
  let r := toString (ms % 1000 / 10)
  s!"{ms / 1000}.{if r.length < 2 then "0" ++ r else r}"

/-- 0: only the answer and errors. -/
initialize verb : IO.Ref Nat ← IO.mkRef 1

def say (m : String) : IO Unit := do
  if (← verb.get) = 0 then return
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

/-- `k` things of a kind and how many per second, unless it was too fast to tell. -/
def rate (k : Nat) (what : String) (ms : Nat) : String :=
  s!"{k} {what}" ++ if ms < 100 then "" else s!" ({k * 1000 / ms}/s)"

def stepStats (steps : List Step) (ms : Nat) : IO Unit := do
  let (adds, hints, defs, dels) := steps.foldl (init := (0, 0, 0, 0)) fun (a, h, f, d) => fun
    | .add _ _ hs => (a + 1, h + hs.length, f, d)
    | .define .. => (a, h, f + 1, d)
    | .notRoot _ => (a, h, f, d)
    | .delete ids => (a, h, f, d + ids.length)
  say s!"checked {rate steps.length "steps" ms}: {rate adds "derived clauses" ms}, {rate hints "hints" ms}, {defs} definition clauses, {dels} deletions"

def usage : String := "Usage: certify [--verb 0] <cnf> <circuit> <proof>    proves the exact count
       certify [--verb 0] <cnf> <circuit>            only a lower bound
       certify [--verb 0] --count <cnf> <proof>      a proof without a circuit

The files are from 'ganak --compile <circuit> --uncompressed --certify <proof>',
for --count from 'ganak --certify <proof>'. The CNF can be gzipped.
With a 'c p show' line in the CNF, the count is the projected one.
--verb 0: print only the answer and errors.
Exit code: 0 certified, 1 not certified, 2 a file or an argument is wrong."

def run (cnf circ : String) (proof : Option String) : IO UInt32 := do
  let start ← IO.monoMsNow
  let state ← IO.mkRef "reading"
  let _ ← IO.asTask (prio := .dedicated) (ticker start state 2)
  let inp ← readCnf cnf
  let (n, F, shown) := (inp.vars, inp.cnf, inp.shown)
  let P := inProj shown
  let b ← readBytes circ "a circuit"
  let d ← if isCircuit b then orDie circ (parseCircuit b) else text circ b parseDump
  let steps ← match proof with
    | none => pure none
    | some p => do
      let b ← readBytes p "a proof for a circuit"
      some <$> if isBinary b then orDie p (parseBinary b) else text p b parseProof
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
      | (none, _) => reject (whyNotReverse n P F nodes root)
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
  let p ← text proof (← readBytes proof "a proof for --count") parseCountProof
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

def wrongArgs (m : String) : IO UInt32 := do
  IO.eprintln s!"{m}\n{usage}"
  return 2

partial def start (count : Bool) (files : List String) : List String → IO UInt32
  | "-h" :: _ | "--help" :: _ => do
    IO.println usage
    return 0
  | "--count" :: as => start true files as
  | "--verb" :: as =>
    match as with
    | v :: as => match v.toNat? with
      | some v => do
        verb.set v
        start count files as
      | none => wrongArgs s!"--verb needs a number, not '{v}'"
    | [] => wrongArgs "--verb needs a number"
  | a :: as => if a.startsWith "-" then wrongArgs s!"unknown option {a}" else start count (files ++ [a]) as
  | [] =>
    match count, files with
    | true, [cnf, proof] => runCount cnf proof
    | false, [cnf, circ] => run cnf circ none
    | false, [cnf, circ, proof] => run cnf circ (some proof)
    | _, _ => wrongArgs "wrong number of files"

def main (args : List String) : IO UInt32 :=
  tryCatch (start false [] args) fun e => do
    IO.eprintln s!"{e}"
    return 2
