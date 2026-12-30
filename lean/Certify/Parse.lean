-- SPDX-License-Identifier: MIT

/-
Reads the CNF, the circuit and its proof.
Only the CNF reader has to be trusted: a circuit or proof that is read wrongly can only be rejected.
-/
import Certify.Basic
import Certify.Forward
import Certify.Stream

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

/-- The weights: that of a literal is its number in `num` over the one in `den`, which is the same for both literals of a
variable. A variable that is not there has weight 1. What is counted is multiplied by `scale / scaleDen`. -/
structure Weighting where
  num : Array (Gauss × Gauss)
  den : Array Nat
  scale : Gauss := .one
  scaleDen : Nat := 1
deriving DecidableEq

def Weighting.weights (w : Weighting) : Weights := fun v b =>
  let (p, n) := w.num.getD v (.one, .one)
  if b then p else n

/-- The denominator of each term of `projWeight`, as a term has one literal of each variable of the projection. -/
def Weighting.total (w : Weighting) (n : Nat) (P : Nat → Bool) : Nat :=
  (((List.range n).map (· + 1)).filter P).foldl (fun d v => d * w.den.getD v 1) w.scaleDen

structure Input where
  vars : Nat
  cnf : Cnf
  /-- The variables of the `c p show` line, if there is one. -/
  proj : Option (List Nat) := none
  /-- If the CNF is weighted. -/
  weights : Option Weighting := none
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

/-! ### Weights -/

/-- A number of Ganak's weights, `sign digits`, then `.digits` or `/digits`, then `e sign digits` unless there was a `/`.
Gives the numerator, the denominator and what comes after it. -/
def fraction (cs : List Char) : Parse (Int × Nat × List Char) := do
  let (neg, cs) := sign cs
  let (a, _, cs) ← digits cs
  let (a, d, frac, cs) ← match cs with
    | '.' :: cs => do
      let (b, k, cs) ← digits cs
      pure (a * 10 ^ k + b, 10 ^ k, false, cs)
    | '/' :: cs => do
      let (b, _, cs) ← digits cs
      if b = 0 then .error "division by 0 in a weight"
      pure (a, b, true, cs)
    | _ => pure (a, 1, false, cs)
  let (a, d, cs) ← match cs with
    | 'e' :: cs | 'E' :: cs => do
      if frac then .error "a weight with both '/' and an exponent"
      let (eneg, cs) := sign cs
      let (e, _, cs) ← digits cs
      if e > 100000 then .error "the exponent of a weight is too large"
      pure (if eneg then (a, d * 10 ^ e, cs) else (a * 10 ^ e, d, cs))
    | _ => pure (a, d, cs)
  let g := max 1 (a.gcd d)
  return (if neg then -((a / g : Nat) : Int) else (a / g : Nat), d / g, cs)
where
  sign : List Char → Bool × List Char
    | '-' :: cs => (true, cs)
    | '+' :: cs => (false, cs)
    | cs => (false, cs)
  digits (cs : List Char) : Parse (Nat × Nat × List Char) :=
    let ds := cs.takeWhile Char.isDigit
    if ds.isEmpty then .error "a weight is not a number"
    else .ok (ds.foldl (fun n c => 10 * n + (c.toNat - '0'.toNat)) 0, ds.length, cs.dropWhile Char.isDigit)

/-- `a` or `a+bi`, then the 0 that ends the line. Gives the numerator and the denominator. -/
def weight (s : String) : Parse (Gauss × Nat) := do
  let skip := fun (cs : List Char) => cs.dropWhile Char.isWhitespace
  let (a, d, cs) ← fraction (skip s.data)
  let (z, cs) ← match skip cs with
    | '+' :: cs => im a d 1 (skip cs)
    | '-' :: cs => im a d (-1) (skip cs)
    | cs => pure ((⟨a, 0⟩, d), cs)
  if (skip cs).takeWhile (!Char.isWhitespace ·) ≠ ['0'] || !(skip ((skip cs).drop 1)).isEmpty then
    .error s!"wrong weight, or no 0 at the end: {s}"
  return z
where
  im (a : Int) (d : Nat) (sign : Int) (cs : List Char) : Parse ((Gauss × Nat) × List Char) := do
    let (b, e, cs) ← fraction cs
    match cs.dropWhile Char.isWhitespace with
    | 'i' :: cs => return ((⟨a * e, sign * b * d⟩, d * e), cs)
    | _ => .error "no 'i' after the imaginary part of a weight"

/-- `ws`: the literals and their weights, in the order of the file. The first weight `w` of a variable makes that of its
other literal `1 - w`, later ones replace it. -/
def weighting (n : Nat) (ws : List (Lit × Gauss × Nat)) (scale : Gauss × Nat) : Parse Weighting := do
  let mut t : Array (Option ((Gauss × Nat) × (Gauss × Nat))) := mkArray (n + 1) none
  for (l, z, d) in ws do
    if l.var > n then .error s!"variable too large in a weight: {l.var}"
    let (p, q) := (t.getD l.var none).getD (((⟨d - z.re, -z.im⟩, d)), (⟨d - z.re, -z.im⟩, d))
    t := t.setD l.var (some (if l.pos then ((z, d), q) else (p, (z, d))))
  let common := t.map fun
    | none => ((Gauss.one, Gauss.one), 1)
    | some ((a, d), (b, e)) =>
      let m := d.lcm e
      let times := fun (z : Gauss) (k : Nat) => (⟨z.re * k, z.im * k⟩ : Gauss)
      ((times a (m / d), times b (m / e)), m)
  return { num := common.map (·.1), den := common.map (·.2), scale := scale.1, scaleDen := scale.2 }

/-- What comes after the first `k` words of a line. -/
def afterWords : Nat → String → String
  | 0, s => s
  | k + 1, s => afterWords k (s.trimLeft.dropWhile (!Char.isWhitespace ·))

/-- DIMACS, strict: the header must be there and be right. -/
def parseCnf (s : String) : Parse Input := do
  let mut head : Option (Nat × Nat) := none
  let mut cls : Array Clause := #[]
  let mut cl : Array Lit := #[]
  let mut shown : Option (List String) := none
  let mut ws : Array (Lit × Gauss × Nat) := #[]
  let mut scale : Option (Gauss × Nat) := none
  let mut weighted := false
  for l in s.splitOn "\n" do
    let line := words l
    match line with
    | [] => continue
    | "c" :: "p" :: "show" :: vs =>
      if shown.isSome then .error "two 'c p show' lines"
      shown := some vs
      continue
    | "c" :: "p" :: "weight" :: x :: _ =>
      weighted := true
      ws := ws.push (← lit x, ← weight (afterWords 4 l))
      continue
    | "c" :: "p" :: "weight" :: _ => .error s!"a weight without a literal: {l}"
    | "c" :: "MUST" :: "MULTIPLY" :: "BY" :: _ =>
      scale := some (← weight (afterWords 4 l))
      continue
    | "c" :: "t" :: t :: _ =>
      if t = "wmc" || t = "wpmc" || t = "pwmc" then weighted := true
      continue
    | "c" :: "ind" :: _ => .error "'c ind' is not supported, use 'c p show'"
    | w :: _ => if w.startsWith "c" then continue
    match head with
    | none =>
      match line with
      | ["p", "cnf", n, m] => head := some (← nat n, ← nat m)
      | _ => .error s!"no header before: {l}"
    | some (n, _) =>
      for w in line do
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
    let weights ← if weighted || scale.isSome then some <$> weighting n ws.toList (scale.getD (.one, 1)) else pure none
    return { vars := n, cnf := cls.toList, proj, weights }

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

/-! Reading without making objects. Where these fail, they say so, and the slow functions find out what is wrong. -/

def fastRest (b : ByteArray) : (fuel i : Nat) → (shift acc : UInt64) → UInt64
  | 0, _, _, _ => 0
  | f + 1, i, shift, acc =>
    if i < b.size then
      let x := (b.get! i).toUInt64
      let acc := acc ||| ((x &&& 127) <<< shift)
      if x < 128 then (acc <<< 4) ||| (shift / 7 + 1) else fastRest b f (i + 1) (shift + 7) acc
    else 0

/-- The number at `i`, times 16, plus how many bytes it has. 0: too long or cut. -/
@[inline] def fast (b : ByteArray) (i : Nat) : UInt64 :=
  if i < b.size then
    let x := (b.get! i).toUInt64
    if x < 128 then (x <<< 4) ||| 1 else fastRest b 7 (i + 1) 7 (x &&& 127)
  else 0

@[inline] def value (r : UInt64) : Nat := (r >>> 4).toNat
@[inline] def after (i : Nat) (r : UInt64) : Nat := i + (r &&& 15).toNat

/-- Where the next `k` numbers end, 0 if they do not. -/
def skipNumbers (b : ByteArray) : (fuel k i : Nat) → Nat
  | _, 0, i => i
  | 0, _, _ => 0
  | f + 1, k + 1, i => if i < b.size then skipNumbers b f (if (b.get! i) < 128 then k else k + 1) (i + 1) else 0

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

/-- As `idList`, after the length. The place is 0 if it fails. -/
def fastIds (b : ByteArray) (now : Nat) : (k i : Nat) → Array Nat → Array Nat × Nat
  | 0, i, ids => (ids, i)
  | k + 1, i, ids =>
    let r := fast b i
    if r == 0 then (ids, 0) else
      let h := value r
      fastIds b now k (after i r) (ids.push (if h % 2 = 1 then h / 2 else now - h / 2))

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

/-- The literals of a step: `before` is the last variable of the CNF, `node` the last node. -/
def fastLits (b : ByteArray) (n : Nat) (lits : Array Lit) : (k i before node : Nat) → Array Lit → Array Lit × Nat × Nat
  | 0, i, _, node, c => (c, i, node)
  | k + 1, i, before, node, c =>
    let r := fast b i
    if r == 0 then (c, 0, 0) else
      let l := value r
      let i := after i r
      let d := l / 4
      let neg := l / 2 % 2
      if l % 2 = 0 then
        let v := before + d
        fastLits b n lits k i v node (c.push (shared lits codeLit (2 * v + neg)))
      else
        let node := if d % 2 = 0 then node + d / 2 else node - (d / 2 + 1)
        if node < 2 then (c, 0, 0) else fastLits b n lits k i before node (c.push (codeLit (2 * (n + node - 1) + neg)))

/-- A step with literals. -/
def fastStep (b : ByteArray) (n : Nat) (lits : Array Lit) (a : At) : Option (Step × At) :=
  let r := fast b a.i
  if r == 0 || value r % 4 != 0 then none else
    let (c, i, node) := fastLits b n lits (value r / 4) (after a.i r) 0 a.node #[]
    if i = 0 then none else
      let r := fast b i
      if r == 0 then none else
        let id := a.last + 1
        let (hs, i) := fastIds b id (value r) (after i r) #[]
        if i = 0 then none else some (.add id c.toList hs.toList, ⟨i, id, node⟩)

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

/-- What is known about a proof. Its steps are read twice and never kept: first for `skim`, then to check them. -/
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
    match fastStep b p.vars p.lits a with
    | some (s, a') =>
      a := a'
      out := out.push s
    | none =>
      match readStep b p.vars p.lits a with
      | .ok (s, a') =>
        a := a'
        out := out.push s
      | .error e => if e == tooEarly then break else throw e
  return (out, a)

def useIds (b : ByteArray) (base id : Nat) : (k i : Nat) → Array Nat → Array Nat × Nat
  | 0, i, use => (use, i)
  | k + 1, i, use =>
    let r := fast b i
    if r == 0 then (use, 0) else
      let h := value r
      let c := if h % 2 = 1 then h / 2 else id - h / 2
      useIds b base id k (after i r) (if c ≤ base then use else use.setD (c - base - 1) id)

structure Skim where
  at_ : At
  use : Array Nat
  steps : Nat := 0
  adds : Nat := 0
  hints : Nat := 0
  defs : Nat := 0
  dels : Nat := 0

/-- Goes through as many steps as are complete, only to know when each clause is used last. Says nothing about a wrong step:
the second reading does. `at_.node` is not known. -/
def skim (b : ByteArray) (base : Nat) : (fuel : Nat) → Skim → Skim
  | 0, s => s
  | f + 1, ⟨a, use, steps, adds, hints, defs, dels⟩ =>
    let r := fast b a.i
    if r == 0 then ⟨a, use, steps, adds, hints, defs, dels⟩ else
    let x := value r
    let i := after a.i r
    let id := a.last + 1
    if x % 4 = 0 then
      let i := skipNumbers b b.size (x / 4) i
      if i = 0 then ⟨a, use, steps, adds, hints, defs, dels⟩ else
      let r := fast b i
      if r == 0 then ⟨a, use, steps, adds, hints, defs, dels⟩ else
      let k := value r
      let i := after i r
      -- all of it is there, so that no hint is counted for a step that is read again
      if skipNumbers b b.size k i = 0 then ⟨a, use, steps, adds, hints, defs, dels⟩ else
      let (use, i) := useIds b base id k i (use.push 0)
      if i = 0 then ⟨a, use.pop, steps, adds, hints, defs, dels⟩
      else skim b base f ⟨⟨i, id, 0⟩, use, steps + 1, adds + 1, hints + k, defs, dels⟩
    else if x % 4 = 1 then
      let i := skipNumbers b b.size 1 i
      if i = 0 then ⟨a, use, steps, adds, hints, defs, dels⟩
      else skim b base f ⟨⟨i, id, 0⟩, use.push 0, steps + 1, adds, hints, defs + 1, dels⟩
    else if x % 4 = 2 then skim b base f ⟨⟨i, id, 0⟩, use.push 0, steps + 1, adds, hints, defs, dels⟩
    else
      let r := fast b i
      if r == 0 then ⟨a, use, steps, adds, hints, defs, dels⟩ else
      let i := skipNumbers b b.size (value r) (after i r)
      if i = 0 then ⟨a, use, steps, adds, hints, defs, dels⟩
      else skim b base f ⟨⟨i, a.last, 0⟩, use, steps + 1, adds, hints, defs, dels + value r⟩

def Proof.skim (p : Proof) (b : ByteArray) (a : At) : Proof × At :=
  let ⟨v, l, s, use, steps, adds, hints, defs, dels⟩ := p
  let r := Certify.skim b s.last b.size ⟨a, use, steps, adds, hints, defs, dels⟩
  (⟨v, l, s, r.use, r.steps, r.adds, r.hints, r.defs, r.dels⟩, r.at_)

/-- Those that are used for the last time in step `id`. -/
def dying (use : Array Nat) (base id : Nat) : List Nat → List Nat
  | [] => []
  | h :: hs => if h > base && use.getD (h - base - 1) 0 = id then h :: dying use base id hs else dying use base id hs

/-- After each step the deletion of the clauses that no later step uses. -/
def Proof.withDeletes (p : Proof) (ss : Array Step) : List Step := Id.run do
  let mut out : Array Step := #[]
  for s in ss do
    out := out.push s
    let (id, hints) ← match s with
      | .add id _ hs => (id, hs)
      | .define id .. | .notRoot id => (id, [])
      | .delete _ => continue
    let old := dying p.lastUse p.start.last id hints
    -- the clause itself: used by none
    let old := if p.lastUse.getD (id - p.start.last - 1) 1 = 0 then id :: old else old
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

/-- The `k` nodes of a frame, the first is node `self`. -/
def nodePieces (items : Items) (b : ByteArray) (self k : Nat) : Parse (List Stream.Piece) := do
  let mut j := 0
  let mut ps : Array Stream.Piece := .mkEmpty k
  for x in [0:k] do
    let (n, i) ← readNode items b (self + x) j
    j := i
    ps := ps.push (.node n)
  if j + 4 ≠ b.size then .error "a block of nodes has the wrong size"
  return ps.toList

def deletePieces (b : ByteArray) : Parse (List Stream.Piece) := do
  let (k, i) ← number b 0
  let mut j := i
  let mut last := 0
  let mut ps : Array Stream.Piece := #[]
  for _ in [0:k] do
    let (gap, i) ← number b j
    let (more, i) ← number b i
    j := i
    if last + gap < 2 || more > 8 * b.size + 2 ^ 32 then .error "a wrong block of deletions"
    ps := ps.push (.delete (last + gap - 2) (more + 1))
    last := last + gap + more + 1
  return ps.toList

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
    if kind = 3 || kind = 4 then
      if kind = 3 then defs := j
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
