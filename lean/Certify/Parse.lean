-- SPDX-License-Identifier: MIT

/-
Reads the CNF, the circuit (binary or the text of `bdnnf dump`) and its proof (binary or text).
Only the CNF reader has to be trusted: a circuit or proof that is read wrongly can only be rejected.
-/
import Certify.Basic
import Certify.Forward

namespace Certify

abbrev Parse := Except String

def int (s : String) : Parse Int :=
  match s.toInt? with
  | some i => .ok i
  | none => .error s!"not a number: {s}"

def nat (s : String) : Parse Nat :=
  match s.toNat? with
  | some i => .ok i
  | none => .error s!"not a number: {s}"

def lit (s : String) : Parse Lit := do
  let i ← int s
  if i = 0 then .error "0 is not a literal"
  return ⟨i.natAbs, i > 0⟩

def words (l : String) : List String := l.split Char.isWhitespace |>.filter (· ≠ "")

structure Input where
  vars : Nat
  cnf : Cnf
  /-- The variables of the `c p show` line, if there is one. -/
  proj : Option (List Nat) := none
deriving DecidableEq

def Input.shown (i : Input) : Option (Array Bool) :=
  i.proj.map fun vs => vs.foldl (fun a v => a.setD v true) (mkArray (i.vars + 1) false)

/-- Apart from `shown`, or each lookup would build the table anew. -/
def inProj (shown : Option (Array Bool)) (v : Nat) : Bool :=
  match shown with
  | none => true
  | some a => a.getD v false

def showLine (n : Nat) (ws : List String) : Parse (List Nat) := do
  let vs ← ws.mapM nat
  if vs.getLast? ≠ some 0 then .error "the 'c p show' line does not end in 0"
  if vs.dropLast.any fun v => v = 0 || v > n then .error "bad variable in the 'c p show' line"
  return vs.dropLast

/-- DIMACS, strict: the header must be there and be right. -/
def parseCnf (s : String) : Parse Input := do
  let mut head : Option (Nat × Nat) := none
  let mut cls : Array Clause := #[]
  let mut cl : Array Lit := #[]
  let mut shown : Option (List String) := none
  for l in s.splitOn "\n" do
    let ws := words l
    match ws with
    | [] => continue
    | "c" :: "p" :: "show" :: vs =>
      if shown.isSome then .error "two 'c p show' lines"
      shown := some vs
      continue
    | "c" :: "ind" :: _ => .error "'c ind' is not supported, use 'c p show'"
    | w :: _ => if w.startsWith "c" then continue
    match head with
    | none =>
      match ws with
      | ["p", "cnf", n, m] => head := some (← nat n, ← nat m)
      | _ => .error s!"no header before: {l}"
    | some (n, _) =>
      for w in ws do
        if (← int w) = 0 then
          cls := cls.push cl.toList
          cl := #[]
        else
          let x ← lit w
          if x.var > n then .error s!"variable too large: {l}"
          cl := cl.push x
  match head with
  | none => .error "no header"
  | some (n, m) =>
    if cl.size ≠ 0 then .error "the last clause does not end in 0"
    if cls.size ≠ m then .error s!"{cls.size} clauses, but the header says {m}"
    let proj ← match shown with
      | none => pure none
      | some vs => some <$> showLine n vs
    return { vars := n, cnf := cls.toList, proj }

structure Dump where
  nodes : Array Node := #[]
  /-- 0: false, 1: true, i + 2: node i. -/
  root : Option Nat := none

/-- A child: nothing to add for "true"; nodes are numbered from 2. -/
def child (s : String) : Parse Arc :=
  if s = "T" then .ok []
  else if s = "F" then .error "an arc to false"
  else do
    let i ← nat s
    if i < 2 then .error s!"bad node: {s}"
    return [.node (i - 2)]

def andArc : List String → Parse Arc
  | ws => do
    let mut a : Array Item := #[]
    let mut part := 0
    for w in ws do
      if w = "units" then part := 1
      else if w = "free" then part := 2
      else if part = 0 then a := a ++ (← child w).toArray
      else if part = 1 then a := a.push (.lit (← lit w))
      else a := a.push (.free (← nat w))
    return a.toList

def orArcs (ws : List String) : Parse Node := do
  let mut arcs : Array Arc := #[]
  let mut a : Array Item := #[]
  let mut done := false
  let mut arrow := false
  for w in ws do
    if w = ";" then
      if !done then .error "an arc without a child"
      arcs := arcs.push a.toList
      a := #[]
      done := false
    else if done then .error "text after an arc's child"
    else if arrow then
      a := a ++ (← child w).toArray
      arrow := false
      done := true
    else if w = "->" then arrow := true
    else a := a.push (.lit (← lit w))
  if !done then .error "an arc without a child"
  return (arcs.push a.toList).toList

/-- The output of `bdnnf dump`. -/
def parseDump (s : String) : Parse Dump := do
  let mut d : Dump := {}
  for l in s.splitOn "\n" do
    match words l with
    | [] | "bdnnf" :: _ | "meta" :: _ | "props" :: _ => continue
    | ["root", r] =>
      if d.root.isSome then .error "two roots"
      d := { d with root := some (← if r = "F" then .ok 0 else if r = "T" then .ok 1 else nat r) }
    | id :: kind :: ws =>
      if (← nat id) ≠ d.nodes.size + 2 then .error s!"node out of order: {l}"
      let n ← match kind with
        | "and" => do pure [← andArc ws]
        | "or" => orArcs ws
        | _ => .error s!"unknown line: {l}"
      d := { d with nodes := d.nodes.push n }
    | _ => .error s!"unknown line: {l}"
  return d

/-- `lits 0 hints 0` -/
def upToZero (ws : List String) : Parse (List String × List String) :=
  match ws.span (· ≠ "0") with
  | (a, _ :: b) => .ok (a, b)
  | _ => .error "no 0 at the end"

/-- LRAT, with two more kinds of lines: `id n NODE ARC 0` is the clause "node or not its arc"
(nodes numbered from 2 as in the circuit, arcs from 0), `id r 0` is "the root is false". -/
def parseStep (l : String) : Parse (Option Step) := do
  match words l with
  | [] => return none
  | _ :: "d" :: ws =>
    let (ids, rest) ← upToZero ws
    if rest ≠ [] then .error s!"text after the end: {l}"
    return some (.delete (← ids.mapM nat))
  | [id, "n", node, arc, "0"] =>
    let i ← nat node
    if i < 2 then .error s!"bad node: {l}"
    return some (.define (← nat id) (i - 2) (← nat arc))
  | [id, "r", "0"] => return some (.notRoot (← nat id))
  | id :: ws =>
    let (c, rest) ← upToZero ws
    let (hints, rest) ← upToZero rest
    if rest ≠ [] then .error s!"text after the end: {l}"
    return some (.add (← nat id) (← c.mapM lit) (← hints.mapM nat))

def parseProof (s : String) : Parse (List Step) := do
  let mut steps : Array Step := #[]
  let mut line := 0
  for l in s.splitOn "\n" do
    line := line + 1
    match parseStep l with
    | .error e => .error s!"line {line}: {e}"
    | .ok x => if let some x := x then steps := steps.push x
  return steps.toList

def magic : ByteArray := "GNKPROOF".toUTF8

def isBinary (b : ByteArray) : Bool := (b.extract 0 8).data == magic.data

/-- The number at `i`, and where the next one starts. At most 10 bytes. -/
def varint (b : ByteArray) : (fuel i shift acc : Nat) → Parse (Nat × Nat)
  | 0, _, _, _ => .error "number too large"
  | f + 1, i, shift, acc =>
    if i < b.size then
      let x := (b.get! i).toNat
      let acc := acc + (x &&& 127) <<< shift
      if x < 128 then .ok (acc, i + 1) else varint b f (i + 1) (shift + 7) acc
    else .error "the file ends too early"

def number (b : ByteArray) (i : Nat) : Parse (Nat × Nat) := varint b 10 i 0 0

/-- `d` is a zigzag-coded difference to the last node mentioned. -/
def nextNode (last d : Nat) : Parse Nat := do
  let x := if d % 2 = 0 then last + d / 2 else last - (d / 2 + 1)
  if x < 2 then .error "bad node"
  return x

/-- A list of IDs: odd for a clause of the CNF, else the distance from `now`. -/
def idList (b : ByteArray) (now i : Nat) : Parse (List Nat × Nat) := do
  let (k, i) ← number b i
  let mut i := i
  let mut ids : Array Nat := #[]
  for _ in [0:k] do
    let (h, j) ← number b i
    i := j
    ids := ids.push (if h % 2 = 1 then h / 2 else now - h / 2)
  return (ids.toList, i)

/-- The binary form of a proof, `spec-proof.md`. Nothing has to be trusted here: a proof
that is read wrongly can only be rejected. -/
def parseBinary (b : ByteArray) : Parse (List Step) := do
  let (n, i) ← number b 8
  let (m, i) ← number b i
  let mut i := i
  let mut last := m
  let mut node := 0
  let mut steps : Array Step := #[]
  while i < b.size do
    let (x, j) ← number b i
    i := j
    let rest := x / 4
    match x % 4 with
    | 0 =>
      last := last + 1
      let mut c : Array Lit := #[]
      for _ in [0:rest] do
        let (l, j) ← number b i
        i := j
        let mut v := l / 4
        if l % 2 = 1 then
          node ← nextNode node v
          v := n + node - 1
        c := c.push ⟨v, l / 2 % 2 = 0⟩
      let (hints, j) ← idList b last i
      i := j
      steps := steps.push (.add last c.toList hints)
    | 1 =>
      last := last + 1
      node ← nextNode node rest
      let (arc, j) ← number b i
      i := j
      steps := steps.push (.define last (node - 2) arc)
    | 2 =>
      last := last + 1
      steps := steps.push (.notRoot last)
    | _ =>
      let (ids, j) ← idList b (last + 1) i
      i := j
      steps := steps.push (.delete ids)
  return steps.toList

/-! ### The circuit file itself, `spec-bdnnf.md`. As with the proof, nothing has to be trusted here. -/

def circuitMagic : ByteArray := ⟨#[0x89, 0x42, 0x44, 0x4E, 0x4E, 0x46, 0x0D, 0x0A]⟩

def isCircuit (b : ByteArray) : Bool := (b.extract 0 8).data == circuitMagic.data

def u32 (b : ByteArray) (i : Nat) : Parse Nat :=
  if i + 4 ≤ b.size then
    .ok ((List.range 4).foldl (fun x k => x + (b.get! (i + k)).toNat <<< (8 * k)) 0)
  else .error "the file ends too early"

/-- An ascending list, stored as its gaps. -/
def gaps (b : ByteArray) (i : Nat) : Parse (Array Nat × Nat) := do
  let (k, j) ← number b i
  let mut i := j
  let mut last := 0
  let mut a : Array Nat := #[]
  for t in [0:k] do
    let (x, j) ← number b i
    i := j
    last := if t = 0 then x else last + x + 1
    a := a.push last
  return (a, i)

def litItem (c : Nat) : Item := .lit ⟨c / 2, c % 2 = 0⟩

/-- A child of node `self`, how far back. -/
def childAt (b : ByteArray) (self i : Nat) : Parse (Arc × Nat) := do
  let (r, i) ← number b i
  if r = 0 then .error "an arc to false"
  if r = 1 then return ([], i)
  if self < r + 1 then .error "bad node"
  return ([.node (self - r - 1)], i)

def readNode (b : ByteArray) (self i : Nat) : Parse (Node × Nat) := do
  let (tag, j) ← number b i
  let (k, j) ← number b j
  let mut i := j
  if tag = 1 then
    let mut arcs : Array Arc := #[]
    for _ in [0:k] do
      let (ls, j) ← gaps b i
      let (c, j) ← childAt b self j
      i := j
      arcs := arcs.push ((ls.map litItem).toList ++ c)
    return (arcs.toList, i)
  if tag % 4 ≠ 0 || tag ≥ 16 then .error "unknown kind of node"
  let mut a : Array Item := #[]
  for _ in [0:k] do
    let (c, j) ← childAt b self i
    i := j
    a := a ++ c.toArray
  if tag / 4 % 2 = 1 then
    let (ls, j) ← gaps b i
    i := j
    a := a ++ ls.map litItem
  if tag / 8 % 2 = 1 then
    let (vs, j) ← gaps b i
    i := j
    a := a ++ vs.map Item.free
  return ([a.toList], i)

def parseCircuit (b : ByteArray) : Parse Dump := do
  if (← u32 b 8) ≠ 2 then .error "unknown version of the circuit format"
  let mut i := 16 + (← u32 b 12)
  let mut nodes : Array Node := #[]
  while i + 20 ≤ b.size do
    let kind := b.get! i
    if b.get! (i + 1) ≠ 0 then
      .error "the circuit is compressed. Convert it with 'bdnnf dump CIRCUIT CIRCUIT.txt' and check CIRCUIT.txt with the same proof, or run ganak with --uncompressed"
    let size ← u32 b (i + 8)
    let mut j := i + 20
    if kind = 2 then
      for _ in [0:3] do j := (← number b j).2
      return { nodes, root := some (← number b j).1 }
    if kind ≠ 1 then .error "the circuit has definitions"
    for _ in [0:← u32 b (i + 4)] do
      let (n, k) ← readNode b (nodes.size + 2) j
      j := k
      nodes := nodes.push n
    if j ≠ i + 20 + size then .error "a block of nodes has the wrong size"
    i := j + 4
  .error "the file ends too early"

end Certify
