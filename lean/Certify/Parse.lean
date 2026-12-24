-- SPDX-License-Identifier: MIT

/-
Reads the CNF, the circuit and its proof.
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

def magic : ByteArray := "GNKPROOF".toUTF8

def isProof (b : ByteArray) : Bool := (b.extract 0 8).data == magic.data

def tooEarly : String := "the file ends too early"

/-- The number at `i`, and where the next one starts. At most 10 bytes. -/
def varint (b : ByteArray) : (fuel i unit acc : Nat) → Parse (Nat × Nat)
  | 0, _, _, _ => .error "number too large"
  | f + 1, i, unit, acc =>
    if i < b.size then
      let x := (b.get! i).toNat
      let acc := acc + (x % 128) * unit
      if x < 128 then .ok (acc, i + 1) else varint b f (i + 1) (unit * 128) acc
    else .error tooEarly

def number (b : ByteArray) (i : Nat) : Parse (Nat × Nat) := varint b 10 i 1 0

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

/-- Where the reader is in a proof: the next byte, the last ID and the last node mentioned. -/
structure At where
  i : Nat
  last : Nat
  node : Nat := 0

/-- `f 0`, `f 1`, ... once each. Readers take their literals from such a table, so that a literal is one object
however often it is in the file. The file has `size` bytes, a wrong `k` must not cost memory. -/
def objects {α} (f : Nat → α) (k size : Nat) : Array α := (Array.range (min k (8 * size + 8))).map f

@[inline] def shared {α} (t : Array α) (f : Nat → α) (i : Nat) : α := if h : i < t.size then t[i] else f i

def codeLit (c : Nat) : Lit := ⟨c / 2, c % 2 = 0⟩

/-- Reads one step of a proof, `spec-proof.md`, for a CNF with `n` variables. Nothing has to be trusted here:
a proof that is read wrongly can only be rejected. -/
def readStep (b : ByteArray) (n : Nat) (lits : Array Lit) (a : At) : Parse (Step × At) := do
  let (x, start) ← number b a.i
  let rest := x / 4
  let id := a.last + 1
  match x % 4 with
  | 0 =>
    let mut i := start
    let mut node := a.node
    let mut before := 0
    let mut c : Array Lit := #[]
    for _ in [0:rest] do
      let (l, j) ← number b i
      i := j
      let mut v := before + l / 4
      if l % 2 = 0 then
        before := v
      else
        node ← nextNode node (l / 4)
        v := n + node - 1
      c := c.push (shared lits codeLit (2 * v + l / 2 % 2))
    let (hints, j) ← idList b id i
    return (.add id c.toList hints, ⟨j, id, node⟩)
  | 1 =>
    let node ← nextNode a.node rest
    let (arc, i) ← number b start
    return (.define id (node - 2) arc, ⟨i, id, node⟩)
  | 2 => return (.notRoot id, { a with i := start, last := id })
  | _ =>
    let (ids, i) ← idList b id start
    return (.delete ids, { a with i })

/-- What is known about a proof. Its steps are read twice and never kept: first for `count`, then to check them. -/
structure Proof where
  vars : Nat
  lits : Array Lit
  start : At
  /-- For each step, except deletions, the last step that uses its clause, 0 if none does. Not for the clauses
  of the CNF, they stay in memory anyway. -/
  lastUse : Array Nat := #[]
  steps : Nat := 0
  adds : Nat := 0
  hints : Nat := 0
  defs : Nat := 0
  dels : Nat := 0

/-- From the start of a file that has `size` bytes. -/
def openProof (b : ByteArray) (size : Nat) : Parse Proof := do
  if !isProof b then .error "not a proof for a circuit"
  let (n, i) ← number b 8
  let (m, i) ← number b i
  return { vars := n, lits := objects codeLit (2 * n + 2) size, start := { i, last := m } }

/-- The place of a clause in `lastUse`, none for one of the CNF. -/
def Proof.place (p : Proof) (id : Nat) : Option Nat := if id ≤ p.start.last then none else some (id - p.start.last - 1)

/-- All steps that are complete in `b`, which is a part of the file. -/
def Proof.read (p : Proof) (b : ByteArray) (a : At) : Parse (Array Step × At) := do
  let mut a := a
  let mut out : Array Step := #[]
  while a.i < b.size do
    match readStep b p.vars p.lits a with
    | .ok (s, a') =>
      a := a'
      out := out.push s
    | .error e => if e == tooEarly then break else throw e
  return (out, a)

def Proof.count (p : Proof) (ss : Array Step) : Proof := Id.run do
  let mut use := p.lastUse
  let mut p := { p with lastUse := #[], steps := p.steps + ss.size }
  for s in ss do
    if s matches .delete _ then pure () else use := use.push 0
    match s with
    | .add id _ hs =>
      for h in hs do
        if let some k := p.place h then use := use.setD k id
      p := { p with adds := p.adds + 1, hints := p.hints + hs.length }
    | .define .. => p := { p with defs := p.defs + 1 }
    | .notRoot _ => pure ()
    | .delete ids => p := { p with dels := p.dels + ids.length }
  return { p with lastUse := use }

/-- After each step the deletion of the clauses that no later step uses. -/
def Proof.withDeletes (p : Proof) (ss : Array Step) : List Step := Id.run do
  let mut out : Array Step := #[]
  for s in ss do
    out := out.push s
    let (id, hints) ← match s with
      | .add id _ hs => (id, hs)
      | .define id .. | .notRoot id => (id, [])
      | .delete _ => continue
    -- the clause itself: used by none
    let old := (id :: hints).filter fun h => ((p.place h).bind (p.lastUse[·]?)) == some (if h = id then 0 else id)
    if !old.isEmpty then out := out.push (.delete old)
  return out.toList

/-! ### The circuit, `spec-bdnnf.md`. As with the proof, nothing has to be trusted here. -/

def circuitMagic : ByteArray := ⟨#[0x89, 0x42, 0x44, 0x4E, 0x4E, 0x46, 0x0D, 0x0A]⟩

def isCircuit (b : ByteArray) : Bool := (b.extract 0 8).data == circuitMagic.data

def u32 (b : ByteArray) (i : Nat) : Parse Nat :=
  if i + 4 ≤ b.size then
    .ok ((List.range 4).foldl (fun x k => x + (b.get! (i + k)).toNat <<< (8 * k)) 0)
  else .error tooEarly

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

def litItem (c : Nat) : Item := .lit (codeLit c)

/-- One object for each literal and each free variable, see `objects`. -/
structure Items where
  lits : Array Item
  frees : Array Item

/-- A child of node `self`, how far back. -/
def childAt (b : ByteArray) (self i : Nat) : Parse (Arc × Nat) := do
  let (r, i) ← number b i
  if r = 0 then .error "an arc to false"
  if r = 1 then return ([], i)
  if self < r + 1 then .error "bad node"
  return ([.node (self - r - 1)], i)

def readNode (items : Items) (b : ByteArray) (self i : Nat) : Parse (Node × Nat) := do
  let (tag, j) ← number b i
  let (k, j) ← number b j
  let mut i := j
  if tag = 1 then
    let mut arcs : Array Arc := #[]
    for _ in [0:k] do
      let (ls, j) ← gaps b i
      let (c, j) ← childAt b self j
      i := j
      arcs := arcs.push ((ls.map (shared items.lits litItem)).toList ++ c)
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
    a := a ++ ls.map (shared items.lits litItem)
  if tag / 8 % 2 = 1 then
    let (vs, j) ← gaps b i
    i := j
    a := a ++ vs.map (shared items.frees .free)
  return ([a.toList], i)

/-- The nodes, the root, and where the definitions are, 0 if there are none. Root 0: false, 1: true, i + 2: node i. -/
def parseCircuit (b : ByteArray) : Parse (Array Node × Nat × Nat) := do
  if !isCircuit b then .error "not a circuit"
  if (← u32 b 8) ≠ 2 then .error "unknown version of the circuit format"
  let n := (← number b 16).1
  let items : Items := ⟨objects litItem (2 * n + 2) b.size, objects .free (n + 1) b.size⟩
  let mut i := 16 + (← u32 b 12)
  let mut nodes : Array Node := #[]
  let mut defs := 0
  while i + 20 ≤ b.size do
    let kind := b.get! i
    if b.get! (i + 1) ≠ 0 then
      .error "the circuit is compressed, run ganak with --uncompressed"
    let size ← u32 b (i + 8)
    let mut j := i + 20
    if kind = 2 then
      for _ in [0:3] do j := (← number b j).2
      return (nodes, (← number b j).1, defs)
    if kind = 3 then
      defs := j
      i := j + size + 4
      continue
    if kind ≠ 1 then .error "unknown kind of block"
    for _ in [0:← u32 b (i + 4)] do
      let (n, k) ← readNode items b (nodes.size + 2) j
      j := k
      nodes := nodes.push n
    if j ≠ i + 20 + size then .error "a block of nodes has the wrong size"
    i := j + 4
  .error tooEarly

end Certify
