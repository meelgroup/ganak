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

/-- Can be a pipe. -/
def reader (file : String) : IO More := do
  let h ← named file (IO.FS.Handle.mk file .read)
  return fun k => named file (h.read k.toUSize)

/-- `k` bytes, or fewer at the end of the file. -/
partial def exactly (more : More) (k : Nat) (b : ByteArray := .empty) : IO ByteArray := do
  if k ≤ b.size then return b
  let new ← more (k - b.size)
  if new.isEmpty then return b
  exactly more k (b ++ new)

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

structure Counts where
  steps : Nat := 0
  adds : Nat := 0
  hints : Nat := 0
  defs : Nat := 0
  dels : Nat := 0

def Counts.add (c : Counts) : Step → Counts
  | .add _ _ hs => { c with steps := c.steps + 1, adds := c.adds + 1, hints := c.hints + hs.length }
  | .define .. => { c with steps := c.steps + 1, defs := c.defs + 1 }
  | .notRoot _ => { c with steps := c.steps + 1 }
  | .delete is => { c with steps := c.steps + 1, dels := c.dels + is.length }

/-- The steps of a proof for a CNF with `n` variables, a few at a time. -/
def openSteps (file : String) (n : Nat) (seen : IO.Ref Counts) : IO (Source Pos) := do
  let more ← reader file
  let b ← exactly more 64
  checkKind file "a proof for a circuit" b
  let p ← orDie file (openProof b n)
  return { start := (b, p.start), next := fun (b, a) => do
    let (ss, r) ← nextSteps file p more b a
    seen.modify fun c => ss.foldl Counts.add c
    return (ss.toList, r) }

/-! The circuit: one block after the other, none is kept. -/

structure Frame where
  kind : UInt8
  nodes : Nat
  /-- With the 4 bytes after it. -/
  bytes : ByteArray

def nextFrame (file : String) (more : More) : IO Frame := do
  let b ← exactly more 20
  if b.size < 20 then failFile file tooEarly
  if b.get! 1 ≠ 0 then failFile file "the circuit is compressed, run ganak with --uncompressed"
  let nodes ← orDie file (u32 b 4)
  let size ← orDie file (u32 b 8)
  if 2 ^ 28 < size then failFile file "a block of the circuit has more than 256 MB"
  let bytes ← exactly more (size + 4)
  if bytes.size < size + 4 then failFile file tooEarly
  return ⟨b.get! 0, nodes, bytes⟩

structure Circuit where
  /-- None at the end. -/
  next : IO (List Stream.Piece)
  nodes : IO.Ref Nat
  /-- 0: false, 1: true, else the number of a node, from 2. Known at the end. -/
  root : IO.Ref (Option Nat)
  defs : IO.Ref (Option (List Arjun.Def))

partial def openCircuit (file : String) (n : Nat) : IO Circuit := do
  let more ← reader file
  let b ← exactly more 16
  checkKind file "a circuit" b
  if !isCircuit b then failFile file "not a circuit"
  if (← orDie file (u32 b 8)) ≠ 2 then failFile file "unknown version of the circuit format"
  let head ← exactly more (← orDie file (u32 b 12))
  let (k, _) ← orDie file (number head 0)
  let items : Items := ⟨objects litItem (2 * k + 2) n, objects .free (k + 1) n⟩
  let nodes ← IO.mkRef 0
  let root ← IO.mkRef none
  let defs ← IO.mkRef none
  let deletes ← IO.mkRef false
  let rec next : IO (List Stream.Piece) := do
    if (← root.get).isSome then return []
    let f ← nextFrame file more
    match f.kind with
    | 1 =>
      let i ← nodes.get
      if 0 < i && !(← deletes.get) then
        failFile file "the circuit does not say which nodes are not used any more: run 'bdnnf trim' on it and its proof"
      nodes.set (i + f.nodes)
      let ps ← orDie file (nodePieces items f.bytes (i + 2) f.nodes)
      if ps.isEmpty then next else return ps
    | 4 =>
      deletes.set true
      let ps ← orDie file (deletePieces f.bytes)
      if ps.isEmpty then next else return ps
    | 3 =>
      defs.set (some (← orDie file (Arjun.readCircuitDefs f.bytes k 0)))
      next
    | 2 =>
      let r ← orDie file do
        let mut j := 0
        for _ in [0:3] do j := (← number f.bytes j).2
        return (← number f.bytes j).1
      root.set (some r)
      let i ← nodes.get
      if r = 0 then return [] else if r = 1 then return [.node [[]], .root i] else return [.root (r - 2)]
    | _ => failFile file "unknown kind of block"
  return { next, nodes, root, defs }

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

def stepStats (c : Counts) (ms : Nat) : IO Unit :=
  say s!"checked {rate c.steps "steps" ms}: {rate c.adds "derived clauses" ms}, {rate c.hints "hints" ms}, {c.defs} definition clauses, {c.dels} deletions"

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

def run (cnf circ : String) (proof arjun : Option String) : IO UInt32 := do
  let start ← IO.monoMsNow
  let state ← IO.mkRef "reading"
  withTicker start state do
  let inp ← readCnf cnf
  let n := inp.vars
  let P := inProj inp.shown
  if inp.weights.isSome && proof.isNone then failFile cnf "the CNF has weights: the proof of the circuit is needed too"
  let c ← openCircuit circ n
  let seen ← IO.mkRef {}
  let src ← proof.mapM fun p => openSteps p n seen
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
  let readMs := (← IO.monoMsNow) - start
  let tell := fun k => do state.set s!"nodes {k}, steps {(← seen.get).steps}"
  let report := fun (ms : Nat) => do
    say s!"checked {pre.out.length} clauses, {← c.nodes.get} nodes"
    if proof.isSome then stepStats (← seen.get) ms
    say s!"time: reading {secs readMs}, checking {secs ms}"
  let defs := do
    let ds ← c.defs.get
    if ds.isSome && arjun.isNone then failFile circ "the circuit has definitions: the proof of arjun is needed too"
    return ds.getD []
  let first ← c.next
  if first.isEmpty then
    match src with
    | none => lower 0
    | some src =>
      match ← timed (Arjun.compiledUnsatIO pre src) with
      | (⟨none, h⟩, ms) =>
        report ms
        match inp.weights with
        | none => accept 0
        | some w =>
          let z : { z // projWeight n P w.weights inp.cnf = z } := ⟨.zero, projWeight_zero (h rfl)⟩
          acceptWeighted w n P z.val
      | (⟨some e, _⟩, _) => reject e
  else
    let first ← IO.mkRef first
    let next := do
      let ps ← first.swap []
      if ps.isEmpty then c.next else return ps
    match src with
    | none =>
      match ← timed (Stream.reverseIO tell n pre.proj pre.out next) with
      | (⟨.ok x, _⟩, ms) =>
        let _ ← defs
        report ms
        lower x.count
      | (⟨.error e, _⟩, _) => reject e
    | some src =>
      -- the proof of a circuit that is just "true" has no steps
      let m := pre.out.length
      let src := if (← c.root.get) == some 1 then { src with next := fun a =>
        return ([.define (m + 1) 0 0, .notRoot (m + 2), .add (m + 3) [] [m + 1, m + 2]], a) } else src
      match ← timed (Arjun.compiledIO tell pre (inp.weights.map (·.weights)) next defs src) with
      | (⟨.ok (x, _), _⟩, ms) =>
        report ms
        match inp.weights with
        | none => accept x.count
        | some w =>
          say s!"models: {x.count}"
          acceptWeighted w n P x.weight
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
