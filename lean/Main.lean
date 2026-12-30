-- SPDX-License-Identifier: MIT

/-
The program `certify`: reads the files, runs the checker and prints the result, the progress and the errors.
The theorems are about the functions that it calls, `Arjun.compiledIO`, `Arjun.compiledUnsatIO`, `Arjun.preIO`, `Arjun.certifiedIO`,
`checkReverseIO` and `countIO`.
-/
import Certify
import Certify.CountCheck
import Certify.CountParse
import Certify.Progress
import Certify.ArjunCircuit
import Certify.ArjunIO

open Certify

def reject (m : String) : IO UInt32 := do
  IO.println s!"s NOT CERTIFIED\nc {m}"
  return 1

def accept (c : Nat) : IO UInt32 := do
  IO.println s!"s CERTIFIED\nc s exact arb int {c}"
  return 0

def fractionOf (a : Int) (d : Nat) : String :=
  let g := max 1 (a.natAbs.gcd d)
  let a := (if a < 0 then "-" else "") ++ toString (a.natAbs / g)
  if d / g = 1 then a else s!"{a}/{d / g}"

/-- `z`: the `projWeight` of the input. -/
def acceptWeighted (w : Weighting) (n : Nat) (P : Nat → Bool) (z : Gauss) : IO UInt32 := do
  let z := w.scale * z
  let d := w.total n P
  let im := if z.im = 0 then "" else s!" + {fractionOf z.im d}i"
  IO.println s!"s CERTIFIED\nc s exact arb frac {fractionOf z.re d}{im}"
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
  if isCircuit b then some "a circuit"
  else if isProof b then some "a proof for a circuit"
  else if Arjun.isProofFile b then some "a proof of arjun"
  else if starts "count ".toUTF8 then some "a proof for --count"
  else if starts "p cnf".toUTF8 || starts "c ".toUTF8 then some "a CNF"
  else none

def failFile {α} (file m : String) : IO α := throw (IO.userError s!"{file}: {m}")

def named {α} (file : String) (x : IO α) : IO α :=
  tryCatch x fun e => failFile file ((toString e).splitOn "\n").head!

/-- `want`: the `kind` that the file must not differ from. -/
def checkKind (file want : String) (b : ByteArray) : IO Unit := do
  if let some k := kind b then
    if k ≠ want then throw (IO.userError s!"{file} is {k}, not {want}")

/-- Reads a file once (it can be a pipe). -/
def readBytes (file want : String) : IO ByteArray := do
  let b ← named file (IO.FS.readBinFile file)
  checkKind file want b
  return b

/-- Gives the next bytes of a file, about as many as asked for, none at its end. -/
abbrev More := Nat → IO ByteArray

def progress (what : String) (k total : Nat) : String := s!"{what} {k}/{total} ({100 * k / max 1 total}%)"

/-- The size of a file, and how to read it from its start, as often as needed. A pipe is kept in memory for that. -/
def reopenable (file : String) : IO (Nat × IO More) := do
  let info ← named file (System.FilePath.metadata file)
  if info.type == .file then
    return (info.byteSize.toNat, do
      let h ← named file (IO.FS.Handle.mk file .read)
      return fun k => named file (h.read k.toUSize))
  let b ← named file (IO.FS.readBinFile file)
  return (b.size, do
    let rest ← IO.mkRef b
    return fun _ => rest.swap .empty)

/-- Where a proof is read: the bytes that are in memory, and the place in them. -/
abbrev Pos := ByteArray × At

/-- The next steps, none at the end. `b`: what was read of the file and is not used up, from `a` on. -/
partial def nextSteps (file : String) (p : Proof) (more : More) (b : ByteArray) (a : At) : IO (Array Step × Pos) := do
  let (ss, a) ← orDie file (p.read b a)
  if !ss.isEmpty then return (ss, b, a)
  let new ← more (max 65536 b.size)
  let b := b.extract a.i b.size ++ new
  let a := { a with i := 0 }
  if !new.isEmpty then nextSteps file p more b a
  else if b.isEmpty then return (#[], b, a)
  else failFile file tooEarly

/-- Reads the proof for the first time. The second result reads it again, a few steps at a time. -/
def readProof (file : String) (tell : String → IO Unit) : IO (Proof × IO (Source Pos)) := do
  let (size, reopen) ← reopenable file
  let file1 ← reopen
  let seen ← IO.mkRef 0
  let more : More := fun k => do
    let b ← file1 k
    seen.modify (· + b.size)
    tell (progress "reading the proof, bytes" (← seen.get) size)
    return b
  let b0 ← more 65536
  checkKind file "a proof for a circuit" b0
  let p ← orDie file (openProof b0 size)
  let p ← count p more b0 p.start
  return (p, do
    let more ← reopen
    return { start := (← more 65536, p.start), next := fun (b, a) => do
      tell (progress "steps" (a.last - p.start.last) p.steps)
      let (ss, r) ← nextSteps file p more b a
      return (p.withDeletes ss, r) })
where
  count (p : Proof) (more : More) (b : ByteArray) (a : At) : IO Proof := do
    let mut p := p
    let mut b := b
    let mut a := a
    repeat
      -- `p` must not be shared: its array is changed in place
      let (q, at_) := p.skim b a
      p := q
      let new ← more (max 65536 b.size)
      if new.isEmpty then break
      b := b.extract at_.i b.size ++ new
      a := { at_ with i := 0 }
    return p

/-! A circuit that is read as a stream -/

structure Frame where
  kind : UInt8
  nodes : Nat
  bytes : ByteArray

/-- What is known of a circuit before it is checked. Wrong numbers only make the check fail. -/
structure Outline where
  size : Nat
  vars : Nat
  nodes : Nat
  root : Nat

partial def readExactly (h : IO.FS.Handle) (k : Nat) (b : ByteArray := .empty) : IO (Option ByteArray) := do
  if b.size = k then return some b
  let new ← h.read (k - b.size).toUSize
  if new.isEmpty then return none
  readExactly h k (b ++ new)

/-- The variables, with the handle after the header. `none`: not such a file, or it is damaged. -/
def readHeader (h : IO.FS.Handle) : IO (Option Nat) := do
  let some b ← readExactly h 16 | return none
  let .ok 2 := u32 b 8 | return none
  let .ok k := u32 b 12 | return none
  if !isCircuit b then return none
  let some b ← readExactly h k | return none
  let .ok (n, _) := number b 0 | return none
  return some n

def readFrame (h : IO.FS.Handle) : IO (Option Frame) := do
  let some b ← readExactly h 20 | return none
  let .ok nodes := u32 b 4 | return none
  let .ok size := u32 b 8 | return none
  if b.get! 1 ≠ 0 then return none
  let some bytes ← readExactly h (size + 4) | return none
  return some ⟨b.get! 0, nodes, bytes⟩

/-- `none`: better keep it in memory. That gives better messages too, if something is wrong. -/
def outline (file : String) : IO (Option Outline) := do
  let info ← named file (System.FilePath.metadata file)
  if info.type != .file then return none
  let h ← named file (IO.FS.Handle.mk file .read)
  let some vars ← readHeader h | return none
  let mut nodes := 0
  let mut deletes := 0
  repeat
    let some f ← readFrame h | return none
    if f.kind = 1 then nodes := nodes + f.nodes
    else if f.kind = 4 then deletes := deletes + 1
    else if f.kind ≠ 2 then return none
    else
      let root : Parse Nat := do
        let mut j := 0
        for _ in [0:3] do j := (← number f.bytes j).2
        return (← number f.bytes j).1
      let .ok root := root | return none
      if root < 2 || (deletes = 0 && nodes > 20000) then return none
      return some ⟨info.byteSize.toNat, vars, nodes, root - 2⟩
  return none

/-- The pieces of the circuit, one frame at a time. -/
def pieces (file : String) (o : Outline) : IO (IO (List Stream.Piece)) := do
  let h ← named file (IO.FS.Handle.mk file .read)
  let _ ← readHeader h
  let items : Items := ⟨objects litItem (2 * o.vars + 2) o.size, objects .free (o.vars + 1) o.size⟩
  let seen ← IO.mkRef 2
  return do
    let some f ← readFrame h | return []
    if f.kind = 1 then
      let self ← seen.get
      seen.set (self + f.nodes)
      orDie file (nodePieces items f.bytes self f.nodes)
    else if f.kind = 4 then orDie file (deletePieces f.bytes)
    else return []

def text {α} (file : String) (b : ByteArray) (parse : String → Parse α) : IO α :=
  match String.fromUTF8? b with
  | some s => orDie file (parse s)
  | none => failFile file "not a text file"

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
partial def ticker (start : Nat) (state : IO.Ref String) (stop : IO.Ref Bool) (next : Nat) : IO Unit := do
  IO.sleep 10
  if ← stop.get then return
  let ms := (← IO.monoMsNow) - start
  if ms < 1000 * next then ticker start state stop next
  else
    say s!"{← state.get} T: {secs ms}"
    ticker start state stop (if next < 64 then 2 * next else next + 60)

/-- Runs `x` with a ticker, which has to be over before `main` is: it may not run while Lean shuts down. -/
def withTicker (start : Nat) (state : IO.Ref String) (x : IO UInt32) : IO UInt32 := do
  let stop ← IO.mkRef false
  let t ← IO.asTask (prio := .dedicated) (ticker start state stop 2)
  try x finally
    stop.set true
    let _ ← IO.wait t

def timed {α} (x : IO α) : IO (α × Nat) := do
  let t ← IO.monoMsNow
  let a ← x
  return (a, (← IO.monoMsNow) - t)

/-- `k` things of a kind and how many per second, unless it was too fast to tell. -/
def rate (k : Nat) (what : String) (ms : Nat) : String :=
  s!"{k} {what}" ++ if ms < 100 then "" else s!" ({k * 1000 / ms}/s)"

def stepStats (p : Proof) (ms : Nat) : IO Unit :=
  say s!"checked {rate p.steps "steps" ms}: {rate p.adds "derived clauses" ms}, {rate p.hints "hints" ms}, {p.defs} definition clauses, {p.dels} deletions"

def usage : String := "Usage: certify [--verb 0] <cnf> <circuit> <proof>    proves the exact count
       certify [--verb 0] <cnf> <circuit> <proof> <proof of arjun>    also the definitions
       certify [--verb 0] <cnf> <circuit>            only a lower bound
       certify [--verb 0] --count <cnf> <proof>      a proof without a circuit
       certify [--verb 0] --arjun <cnf> <proof>      arjun kept the projected models

The files are from 'ganak --compile <circuit> --uncompressed --certify <proof>', which also writes
<proof>.arjun, unless '--arjun 0' is given,
for --count from 'ganak --certify <proof>', for --arjun from 'arjun --certify <proof>'. The CNF can be gzipped.
With a 'c p show' line in the CNF, the count is the projected one. With weights ('c p weight') it is the weighted one,
which needs a circuit and its proof.
--verb 0: print only the answer and errors.
Exit code: 0 certified, 1 not certified, 2 a file or an argument is wrong."

def arjunStats (what : String) (s : Arjun.Stats) : IO Unit :=
  say s!"{what}: {rate s.steps "steps" s.ms}, {rate s.hints "hints" s.ms}, {s.lits} literals, T: {secs s.ms}"

def reportArjun (inp : Input) (r : Arjun.Result) : IO Unit := do
  say s!"input: {inp.vars} variables, {inp.cnf.length} clauses; output: {r.out.length} clauses, {r.defs.length} definitions"
  arjunStats "input implies output" r.fwd
  say s!"definitions: T: {secs r.defsMs}"
  arjunStats "output and definitions imply input" r.bwd
  say s!"clauses of the input: T: {secs r.coverMs}"

def reportChanges (log : List Arjun.Change) : IO Unit := do
  for x in log.reverse do
    arjunStats x.what x.stats
    say s!"  what was to be shown: T: {secs x.coverMs}"

def runArjun (cnf proof : String) : IO UInt32 := do
  let start ← IO.monoMsNow
  let state ← IO.mkRef "reading"
  withTicker start state do
  let inp ← readCnf cnf
  let b ← readBytes proof "a proof of arjun"
  let readMs := (← IO.monoMsNow) - start
  let tell := fun part k => state.set (progress s!"{part}, bytes" k b.size)
  match ← timed (Arjun.certifiedIO tell inp.vars (inProj inp.shown) inp.cnf b) with
  | (.ok r, ms) =>
    reportChanges r.before.log
    reportArjun inp r.main
    reportChanges r.after.log
    say s!"count of the input = 2^{r.free} * count of the output on {((List.range inp.vars).filter fun v => r.after.now (v + 1)).length} variables"
    say s!"time: reading {secs readMs}, checking {secs ms}"
    IO.println "s CERTIFIED PREPROCESSING"
    return 0
  | (.error e, _) => reject e

/-- `none` if it is not accepted: then `run` finds out why, with everything in memory. -/
def runStream (start : Nat) (state : IO.Ref String) (inp : Input) (circ : String) (proof : Option String) (o : Outline) : IO (Option UInt32) := do
  let n := inp.vars
  let P := inProj inp.shown
  match hF : inRange n inp.cnf with
  | false => return none
  | true =>
  let next ← pieces circ o
  let report := fun (p : Option Proof) (readMs ms : Nat) => do
    say s!"checked {inp.cnf.length} clauses, {o.nodes} nodes, as a stream"
    if let some p := p then stepStats p ms
    say s!"time: reading {secs readMs}, checking {secs ms}"
  match proof with
  | none =>
    let readMs := (← IO.monoMsNow) - start
    match ← timed (Stream.reverseIO (fun k => state.set (progress "nodes" k o.nodes)) n P inp.cnf o.root next) with
    | (⟨.ok c, _⟩, ms) => report none readMs ms; lower c
    | _ => return none
  | some file =>
    let (p, again) ← readProof file state.set
    let readMs := (← IO.monoMsNow) - start
    match ← timed (do Arjun.streamedIO (fun _ => pure ()) (Arjun.Pre.self (P := P) hF) o.nodes o.root next (← again)) with
    | (⟨.ok c, _⟩, ms) => report (some p) readMs ms; accept c
    | _ => return none

def run (cnf circ : String) (proof arjun : Option String) : IO UInt32 := do
  let start ← IO.monoMsNow
  let state ← IO.mkRef "reading"
  withTicker start state do
  let inp ← readCnf cnf
  let n := inp.vars
  let P := inProj inp.shown
  if inp.weights.isSome && proof.isNone then failFile cnf "the CNF has weights: the proof of the circuit is needed too"
  if inp.weights.isNone && arjun.isNone then
    if let some o ← outline circ then
      if let some code ← runStream start state inp circ proof o then return code
      say "not accepted as a stream, now with the whole circuit in memory"
  state.set "reading the circuit"
  let circBytes ← readBytes circ "a circuit"
  let (nodes, root, defsAt) ← orDie circ (parseCircuit circBytes)
  if defsAt ≠ 0 && arjun.isNone then failFile circ "the circuit has definitions: the proof of arjun is needed too"
  let cdefs ← if defsAt = 0 then pure [] else orDie circ (Arjun.readCircuitDefs circBytes n defsAt)
  let proof ← match proof with
    | none => pure none
    | some p => some <$> readProof p state.set
  let readMs := (← IO.monoMsNow) - start
  let tell := fun what k total => state.set (progress what k total)
  match hF : inRange n inp.cnf with
  | false => failFile cnf "a variable is out of range"
  | true =>
  let pre : Arjun.Pre n P inp.cnf ← match arjun with
    | none => pure (.self hF)
    | some f =>
      let b ← readBytes f "a proof of arjun"
      match ← Arjun.preIO (fun part k => state.set (progress s!"arjun: {part}, bytes" k b.size)) n P inp.cnf b with
      | .error e => return ← reject s!"{f}: {e}"
      | .ok (pre, r, log) =>
        reportArjun inp r
        reportChanges log
        pure pre
  let F := pre.out
  let report := fun (ms : Nat) => do
    say s!"checked {F.length} clauses, {nodes.size} nodes, {nodes.foldl (fun k nd => k + nd.length) 0} arcs"
    if let some (p, _) := proof then stepStats p ms
    say s!"time: reading {secs readMs}, checking {secs ms}"
  if root = 0 then
    match proof with
    | none => lower 0
    | some (_, again) =>
      match ← timed (do Arjun.compiledUnsatIO pre (← again)) with
      | (⟨none, h⟩, ms) =>
        report ms
        match inp.weights with
        | none => accept 0
        | some w =>
          let z : { z // projWeight n P w.weights inp.cnf = z } := ⟨.zero, projWeight_zero (h rfl)⟩
          acceptWeighted w n P z.val
      | (⟨some e, _⟩, _) => reject e
  else
    -- a circuit that is just "true" has no node, and its proof no steps
    let m := F.length
    let always : Source Pos :=
      ⟨(.empty, ⟨0, m, 0⟩), fun a => return ([.define (m + 1) 0 0, .notRoot (m + 2), .add (m + 3) [] [m + 1, m + 2]], a)⟩
    let (nodes, root, proof) := if root = 1 then (#[[[]]], 0, proof.map fun (p, _) => (p, pure always)) else (nodes, root - 2, proof)
    match proof with
    | none =>
      match ← timed (checkReverseIO tell n pre.proj F nodes.toList root) with
      | (⟨some c, _⟩, ms) =>
        report ms
        lower c
      | (⟨none, _⟩, _) => reject (whyNotReverse n pre.proj F nodes root)
    | some (_, again) =>
      match ← timed (do Arjun.compiledIO tell pre cdefs nodes root (← again)) with
      | (⟨.ok c, h⟩, ms) =>
        report ms
        match inp.weights with
        | none => accept c
        | some w =>
          state.set "weighted count"
          say s!"models: {c}"
          let t ← IO.monoMsNow
          let z : { z // projWeight n P w.weights inp.cnf = z } := ⟨_, (h c rfl).weight w.weights⟩
          let r ← acceptWeighted w n P z.val
          say s!"weighted count: T: {secs ((← IO.monoMsNow) - t)}"
          return r
      | (⟨.error e, _⟩, _) => reject e

def runCount (cnf proof : String) : IO UInt32 := do
  let start ← IO.monoMsNow
  let state ← IO.mkRef "reading"
  withTicker start state do
  let inp ← readCnf cnf
  let P := inProj inp.shown
  if inp.weights.isSome then failFile cnf "the CNF has weights: these are only for a circuit"
  let p ← text proof (← readBytes proof "a proof for --count") parseCountProof
  let readMs := (← IO.monoMsNow) - start
  let total := p.lemmas.length
  let hides := p.hide.length
  let tell := fun k => state.set (if k = total then s!"lemmas {k}/{total}, main tree" else s!"lemmas {k}/{total}")
  tell 0
  match ← timed (countIO tell inp.vars P inp.cnf p) with
  | (⟨some c, _⟩, ms) =>
    let kinds := countKinds (p.tree :: p.lemmas.map (·.proof)) []
    say s!"checked {inp.cnf.length} clauses, {p.rewrite.adds.length} derived constraints, {rate total "lemmas" ms}, {rate (kinds.foldl (· + ·.2) 0) "rules" ms}"
    if !p.solutions.isEmpty then say s!"{p.solutions.length} solutions counted on their own"
    if hides > 0 then say s!"projection removed in {hides} steps"
    say s!"rules: {", ".intercalate (kinds.map fun (k, c) => s!"{k} {c}")}"
    say s!"time: reading {secs readMs}, checking {secs ms}"
    IO.println s!"s CERTIFIED COUNT\nc s exact arb int {c}"
    return 0
  | (⟨none, _⟩, _) =>
    match Solution.takeAll inp.vars P p.solutions inp.cnf with
    | none => reject "a solution is wrong, or it is there twice"
    | some F =>
    let u := unproject inp.vars P F p.hide
    let F := u.getD F
    if u.isNone && (p.tree matches .refute _) = false then reject "the steps to remove the projection are wrong, or a hidden variable is left"
    else if (Rewrite.run inp.vars F p.rewrite).isSome then reject "the tree does not count the constraints"
    else reject "the constraints do not follow from the CNF, or do not imply it"

def wrongArgs (m : String) : IO UInt32 := do
  IO.eprintln s!"{m}\n{usage}"
  return 2

partial def start (mode : String) (files : List String) : List String → IO UInt32
  | "-h" :: _ | "--help" :: _ => do
    IO.println usage
    return 0
  | "--count" :: as => start "count" files as
  | "--arjun" :: as => start "arjun" files as
  | "--verb" :: as =>
    match as with
    | v :: as => match v.toNat? with
      | some v => do
        verb.set v
        start mode files as
      | none => wrongArgs s!"--verb needs a number, not '{v}'"
    | [] => wrongArgs "--verb needs a number"
  | a :: as => if a.startsWith "-" then wrongArgs s!"unknown option {a}" else start mode (files ++ [a]) as
  | [] =>
    match mode, files with
    | "count", [cnf, proof] => runCount cnf proof
    | "arjun", [cnf, proof] => runArjun cnf proof
    | "", [cnf, circ] => run cnf circ none none
    | "", [cnf, circ, proof] => run cnf circ (some proof) none
    | "", [cnf, circ, proof, arjun] => run cnf circ (some proof) (some arjun)
    | _, _ => wrongArgs "wrong number of files"

def main (args : List String) : IO UInt32 :=
  tryCatch (start "" [] args) fun e => do
    IO.eprintln s!"{e}"
    return 2
