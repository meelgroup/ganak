-- SPDX-License-Identifier: MIT

/-
Reads count proofs, the text format of spec-count-proof.md.
Nothing has to be trusted here: a proof that is read wrongly can only be rejected.
-/
import Certify.CountCheck
import Certify.Constraint
import Certify.Parse

namespace Certify
namespace CountParse

/-- Reads from the byte at the given place, and says where to go on. -/
abbrev Reader (α : Type) := ByteArray → Nat → Parse (α × Nat)

def isSpace (c : UInt8) : Bool := c = 32 || (9 ≤ c && c ≤ 13)

def skipSpace (b : ByteArray) (i : Nat) : Nat :=
  if h : i < b.size then if isSpace (b.get ⟨i, h⟩) then skipSpace b (i + 1) else i else i
termination_by b.size - i

def wordEnd (b : ByteArray) (i : Nat) : Nat :=
  if h : i < b.size then if isSpace (b.get ⟨i, h⟩) then i else wordEnd b (i + 1) else i
termination_by b.size - i

/-- What is wrong at `i`, with the line and at most 20 bytes of the word there. -/
def unexpected {α} (b : ByteArray) (i : Nat) (want : String) : Parse α :=
  let i := skipSpace b i
  let line := (b.extract 0 i).foldl (fun n c => if c = 10 then n + 1 else n) 1
  let e := min (wordEnd b i) (i + 20)
  let word := String.mk ((b.extract i e).toList.map fun c => Char.ofNat c.toNat)
  .error s!"line {line}: {want} expected, not {if word = "" then "the end" else word}"

def digits (b : ByteArray) (i acc : Nat) : Nat × Nat :=
  if h : i < b.size then
    let c := b.get ⟨i, h⟩
    if 48 ≤ c && c ≤ 57 && acc < 2 ^ 31 then digits b (i + 1) (10 * acc + (c - 48).toNat) else (acc, i)
  else (acc, i)
termination_by b.size - i

def atEnd (b : ByteArray) (i : Nat) : Bool := i ≥ b.size || isSpace (b.get! i)

/-- A number below 2^31. -/
def readNat : Reader Nat := fun b i =>
  let i := skipSpace b i
  let (x, j) := digits b i 0
  if i < j && atEnd b j && x < 2 ^ 31 then .ok (x, j) else unexpected b i "a number"

def readPos : Reader Nat := fun b i => do
  let (x, j) ← readNat b i
  if x = 0 then unexpected b i "a number above 0"
  return (x, j)

/-- A word of one letter, 0 at the end of the file. -/
def readLetter : Reader UInt8 := fun b i =>
  let i := skipSpace b i
  if i ≥ b.size then .ok (0, i)
  else if atEnd b (i + 1) then .ok (b.get! i, i + 1)
  else unexpected b i "a rule"

/-- Numbers up to a 0. Like the other loops here without `do`, which would not make it a tail call. -/
partial def readList (b : ByteArray) (i : Nat) (acc : Array Nat := #[]) : Parse (List Nat × Nat) :=
  match readNat b i with
  | .error e => .error e
  | .ok (x, i) => if x = 0 then .ok (acc.toList, i) else readList b i (acc.push x)

def ascending : List Nat → Bool
  | x :: y :: l => x < y && ascending (y :: l)
  | _ => true

def readForm : Reader Form := fun b i => do
  let (flip, j) ← readNat b i
  if flip > 1 then unexpected b i "0 or 1"
  let (vars, k) ← readList b j
  if !ascending vars then unexpected b j "ascending variables"
  return (⟨vars, flip = 1⟩, k)

partial def readForms (b : ByteArray) (i n : Nat) (acc : Array Form := #[]) : Parse (Con × Nat) :=
  if n = 0 then .ok (acc.toList, i)
  else match readForm b i with
    | .error e => .error e
    | .ok (f, i) => readForms b i (n - 1) (acc.push f)

def readCon : Reader Con := fun b i => do
  let (n, i) ← readNat b i
  readForms b i n

def readHeader (b : ByteArray) : Parse Nat := do
  let i := skipSpace b 0
  if (b.extract i (wordEnd b i)).data ≠ "count".toUTF8.data then unexpected b i "'count 1'"
  let (v, j) ← readNat b (i + 5)
  if v ≠ 1 then unexpected b (i + 5) "version 1"
  return j

def readInt : Reader Int := fun b i =>
  let i := skipSpace b i
  if i < b.size && b.get! i = '-'.toUInt8 then
    match readPos b (i + 1) with
    | .ok (v, j) => if skipSpace b (i + 1) = i + 1 then .ok (-(v : Int), j) else unexpected b i "a literal"
    | .error e => .error e
  else match readNat b i with
    | .ok (v, j) => .ok (v, j)
    | .error e => .error e

partial def readLits (b : ByteArray) (i : Nat) (acc : Array Lit := #[]) : Parse (Clause × Nat) :=
  match readInt b i with
  | .error e => .error e
  | .ok (x, i) => if x = 0 then .ok (acc.toList, i) else readLits b i (acc.push ⟨x.natAbs, 0 < x⟩)

def readLit : Reader Lit := fun b i =>
  let i := skipSpace b i
  let minus := i < b.size && b.get! i = '-'.toUInt8
  match readPos b (if minus then i + 1 else i) with
  | .ok (v, j) => .ok (⟨v, !minus⟩, j)
  | .error _ => unexpected b i "a literal"

partial def readSolutions (b : ByteArray) (i : Nat) (acc : Array (List Nat) := #[]) : Parse (List (List Nat) × Nat) :=
  match readLetter b i with
  | .error e => .error e
  | .ok (c, j) =>
    if c = 'M'.toUInt8 then match readList b j with
      | .error e => .error e
      | .ok (vars, j) => readSolutions b j (acc.push vars)
    else .ok (acc.toList, i)

/-- A step that removes the projection, none at the first other line. -/
def readHide : Reader (Option Hide.Step) := fun b i => do
  let (c, j) ← readLetter b i
  if c = 'R'.toUInt8 then
    let (k, j) ← readPos b j
    let (l, j) ← readPos b j
    let (x, j) ← readPos b j
    return (some (.resolve k l x), j)
  else if c = 'B'.toUInt8 then
    let (c, j) ← readLits b j
    let (hints, j) ← readList b j
    return (some (.add c hints), j)
  else if c = 'X'.toUInt8 then
    let (k, j) ← readPos b j
    let (p, j) ← readLit b j
    let (hints, j) ← readList b j
    return (some (.delete k p hints), j)
  else if c = 'V'.toUInt8 then
    let (x, j) ← readPos b j
    let (help, j) ← readList b j
    return (some (.reveal x help), j)
  else return (none, i)

partial def readHides (b : ByteArray) (i : Nat) (acc : Array Hide.Step := #[]) : Parse (List Hide.Step × Nat) :=
  match readHide b i with
  | .error e => .error e
  | .ok (none, i) => .ok (acc.toList, i)
  | .ok (some s, i) => readHides b i (acc.push s)

inductive Line where
  | add (a : Add)
  | keep (ids : List Nat)
  | drop (n m : Nat)
  /-- The tree starts here. -/
  | tree

def readLine : Reader Line := fun b i => do
  let (c, j) ← readLetter b i
  if c = 'a'.toUInt8 then
    let (con, j) ← readCon b j
    let (scope, j) ← readList b j
    let (hints, j) ← readList b j
    return (.add { con, scope, hints }, j)
  else if c = 'k'.toUInt8 then
    let (ids, j) ← readList b j
    return (.keep ids, j)
  else if c = 'd'.toUInt8 then
    let (n, j) ← readPos b j
    let (m, j) ← readNat b j
    return (.drop n m, j)
  else return (.tree, i)

partial def readLines (b : ByteArray) (i : Nat) (adds : Array Add) (keep : Option (List Nat))
    (drops : Array (Nat × Nat)) : Parse (Rewrite × Nat) :=
  match readLine b i with
  | .error e => .error e
  | .ok (.add a, j) => readLines b j (adds.push a) keep drops
  | .ok (.drop n m, j) => readLines b j adds keep (drops.push (n, m))
  | .ok (.keep ids, j) =>
    if keep.isSome then unexpected b i "only one 'k'" else readLines b j adds (some ids) drops
  | .ok (.tree, j) =>
    match keep with
    | some keep => .ok ({ adds := adds.toList, keep, drops := drops.toList }, j)
    | none => unexpected b i "'a', 'k' or 'd'"

def readPair : Reader (Option (Nat × Nat)) := fun b i => do
  let (x, i) ← readNat b i
  if x = 0 then return (none, i)
  let (k, i) ← readNat b i
  return (some (x, k), i)

partial def readPairs (b : ByteArray) (i : Nat) (acc : Array (Nat × Nat) := #[]) : Parse (List (Nat × Nat) × Nat) :=
  match readPair b i with
  | .error e => .error e
  | .ok (none, i) => .ok (acc.toList, i)
  | .ok (some p, i) => readPairs b i (acc.push p)

partial def readNats (b : ByteArray) (i n : Nat) (acc : Array Nat := #[]) : Parse (List Nat × Nat) :=
  if n = 0 then .ok (acc.toList, i)
  else match readNat b i with
    | .error e => .error e
    | .ok (x, i) => readNats b i (n - 1) (acc.push x)

/-- Hint 0 is a constraint, so the number of hints comes first. -/
def readStep : Reader RupStep := fun b i => do
  let j := skipSpace b i
  let kind := if j < b.size then b.get! j else 0
  let (make, i) := if kind = 'x'.toUInt8 then (RupStep.equation, j + 1) else if kind = 's'.toUInt8 then (.sum, j + 1) else (.clause, i)
  let (c, i) ← readLits b i
  let (k, i) ← readNat b i
  let (hints, i) ← readNats b i k
  return (make c hints, i)

partial def readSteps (b : ByteArray) (i n : Nat) (acc : Array RupStep := #[]) : Parse (List RupStep × Nat) :=
  if n = 0 then .ok (acc.toList, i)
  else match readStep b i with
    | .error e => .error e
    | .ok (s, i) => readSteps b i (n - 1) (acc.push s)

def readSwap : Reader (Nat × Nat × Bool) := fun b i => do
  let (v, i) ← readPos b i
  let (l, i) ← readInt b i
  if l = 0 then unexpected b i "a literal"
  return ((v, l.natAbs, l < 0), i)

/-- `n` things. -/
partial def readMany {α} (one : Reader α) (b : ByteArray) (i n : Nat) (acc : Array α := #[]) : Parse (List α × Nat) :=
  if n = 0 then .ok (acc.toList, i)
  else match one b i with
    | .error e => .error e
    | .ok (x, i) => readMany one b i (n - 1) (acc.push x)

def readSym : Reader (List (Nat × Nat × Bool)) := fun b i => do
  let (n, i) ← readNat b i
  readMany readSwap b i n

def readCase (before : Nat) : Reader Case := fun b i => do
  let (form, i) ← readForm b i
  let (back, i) ← readNat b i
  let (sym, i) ← readNat b i
  let (excl, i) ← readNats b i before
  return ({ form, back, sym, excl }, i)

partial def readCases (b : ByteArray) (i n : Nat) (acc : Array Case := #[]) : Parse (List Case × Nat) :=
  if n = 0 then .ok (acc.toList, i)
  else match readCase (acc.size + 1) b i with
    | .error e => .error e
    | .ok (c, i) => readCases b i (n - 1) (acc.push c)

partial def readCons (b : ByteArray) (i n : Nat) (acc : Array Con := #[]) : Parse (List Con × Nat) :=
  if n = 0 then .ok (acc.toList, i)
  else match readCon b i with
    | .error e => .error e
    | .ok (c, i) => readCons b i (n - 1) (acc.push c)

def readCounted : Reader (List Nat) := fun b i => do
  let (n, i) ← readNat b i
  readNats b i n

def readPigeonRow : Reader (Nat × List Nat) := fun b i => do
  let (k, i) ← readNat b i
  let (cols, i) ← readList b i
  return ((k, cols), i)

def readPigeon : Reader Pigeon := fun b i => do
  let (width, i) ← readNat b i
  let (last, i) ← readNat b i
  let (full, i) ← readNat b i
  if full > 1 then unexpected b i "0 or 1"
  let (n, i) ← readNat b i
  let (rows, i) ← readMany readPigeonRow b i n
  let (excl, i) ← readCounted b i
  return ({ width, last, full := full = 1, rows, excl }, i)

/-- The steps of a `Bulk`, up to a 0. -/
partial def readBulk (b : ByteArray) (i : Nat) (acc : Array Bulk.Step := #[]) : Parse (List Bulk.Step × Nat) :=
  let step : Parse (Option Bulk.Step × Nat) := do
    let (c, j) ← readNat b i
    match c with
    | 0 => return (none, j)
    | 1 =>
      let (x, j) ← readPos b j
      return (some (.input x), j)
    | 2 =>
      let (out, j) ← readPos b j
      let (flip, k) ← readNat b j
      if flip > 1 then unexpected b j "0 or 1"
      let (n, k) ← readNat b k
      let (cubes, k) ← readCons b k n
      let (help, k) ← readCounted b k
      return (some (.gate { out, flip := flip = 1, cubes } help), k)
    | 3 =>
      let (r, j) ← readNat b j
      return (some (.test r), j)
    | _ => unexpected b i "0, 1, 2 or 3"
  match step with
  | .error e => .error e
  | .ok (none, i) => .ok (acc.toList, i)
  | .ok (some s, i) => readBulk b i (acc.push s)

def readTwin : Reader Twin := fun b i => do
  let (f, i) ← readForm b i
  let (g, i) ← readForm b i
  let (j, i) ← readNat b i
  let (k, i) ← readNat b i
  let (via, i) ← readNat b i
  let (hints, i) ← readCounted b i
  return ({ a := f, b := g, i := j, j := k, via, hints }, i)

/-- One rule of the tree, `done` in place of its subtrees. -/
def readRule : Reader Tree := fun b i => do
  let (c, j) ← readLetter b i
  if c = 't'.toUInt8 then return (.done, j)
  else if c = 'f'.toUInt8 then return (.zero, j)
  else if c = 's'.toUInt8 then
    let (f, j) ← readForm b j
    return (.split f .done .done, j)
  else if c = 'm'.toUInt8 then
    let (k, j) ← readNat b j
    return (.sub k .done .done, j)
  else if c = 'p'.toUInt8 then
    let (vs, j) ← readList b j
    return (.parts vs .done .done, j)
  else if c = 'E'.toUInt8 then
    let (xs, j) ← readPairs b j
    return (.elims xs .done, j)
  else if c = 'z'.toUInt8 then
    let (n, j) ← readNat b j
    let (ss, j) ← readSteps b j n
    return (.refute ss, j)
  else if c = 'c'.toUInt8 then
    let (k, j) ← readNat b j
    let (ls, j) ← readLits b j
    return (.use k ls, j)
  else if c = 'b'.toUInt8 then
    let (cut, j) ← readNat b j
    let (order, j) ← readList b j
    return (.tables { cut, order }, j)
  else if c = 'y'.toUInt8 then
    let (order, j) ← readList b j
    return (.sweep { order }, j)
  else if c = 'D'.toUInt8 then
    let (doms, j) ← readCounted b j
    return (.domains { doms }, j)
  else if c = 'K'.toUInt8 then
    let (doms, j) ← readCounted b j
    return (.color { doms }, j)
  else if c = 'i'.toUInt8 then
    let (n, j) ← readNat b j
    let (blocks, j) ← readMany (fun b i => readList b i) b j n
    return (.blocks { blocks }, j)
  else if c = 'v'.toUInt8 then
    let (inner, j) ← readList b j
    let (steps, j) ← readBulk b j
    return (.bulk { inner, steps }, j)
  else if c = 'J'.toUInt8 then
    let (shared, j) ← readNat b j
    let (bits, j) ← readNat b j
    let (n, j) ← readNat b j
    let (groups, j) ← readMany (fun b i => do
      let (tests, i) ← readNat b i
      let (own, i) ← readNat b i
      return ((tests, own), i)) b j n
    let (inner, j) ← readList b j
    let (steps, j) ← readBulk b j
    return (.join { shared, bits, groups, circuit := { inner, steps } }, j)
  else if c = 'o'.toUInt8 then
    let (k, j) ← readNat b j
    let (n, j) ← readNat b j
    let (syms, j) ← readMany readSym b j n
    let (first, j) ← readForm b j
    let (n, j) ← readNat b j
    let (others, j) ← readCases b j n
    let o : Orbit := { syms, first, others }
    return (if k = 0 then .orbitRest o .done .done else .orbit o (k - 1) .done, j)
  else if c = 'h'.toUInt8 then
    let (n, j) ← readPos b j
    let (forms, j) ← readForms b j n
    let (swaps, j) ← readMany readSym b j (n - 1)
    return (.binom { forms, swaps } .done, j)
  else if c = 'n'.toUInt8 then
    let (keep, j) ← readCounted b j
    return (.weaken keep .done, j)
  else if c = 'g'.toUInt8 then
    let (xs, j) ← readList b j
    return (.step (.unused xs) .done, j)
  else if c = 'u'.toUInt8 then
    let (x, j) ← readPos b j
    let (help, j) ← readCounted b j
    let (n, j) ← readNat b j
    let (cons, j) ← readCons b j n
    return (.step (.define x help cons) .done, j)
  else if c = 'w'.toUInt8 then
    let (out, j) ← readCounted b j
    let (help, j) ← readCounted b j
    let (n, j) ← readNat b j
    let (cons, j) ← readCons b j n
    return (.step (.replace out help cons) .done, j)
  else if c = 'U'.toUInt8 then return (.step .units .done, j)
  else if c = 'j'.toUInt8 then
    let (n, j) ← readNat b j
    let (ts, j) ← readMany readTwin b j n
    return (.step (.twins ts) .done, j)
  else if c = 'A'.toUInt8 then
    let (n, j) ← readNat b j
    let (ds, j) ← readMany (fun b i => do
      let (x, i) ← readPos b i
      let (fs, i) ← readCon b i
      return ((x, fs), i)) b j n
    return (.step (.extend ds) .done, j)
  else if c = 'x'.toUInt8 then
    let (n, j) ← readNat b j
    let (ps, j) ← readMany readPigeon b j n
    return (.step (.pigeons ps) .done, j)
  else unexpected b i "a rule of the tree"

def arity : Tree → Nat
  | .done | .zero | .refute .. | .use .. | .tables .. | .sweep .. | .domains .. | .color .. | .blocks .. | .bulk .. | .join .. => 0
  | .elims .. | .step .. | .orbit .. | .weaken .. => 1
  | .binom o _ => o.forms.length + 1
  | _ => 2

/-- The rules in the order of the file, up to the end of a tree; `left` subtrees are still to come. -/
partial def readRules (b : ByteArray) (i left : Nat) (acc : Array Tree) : Parse (Array Tree × Nat) :=
  if left = 0 then .ok (acc, i)
  else match readRule b i with
    | .error e => .error e
    | .ok (r, i) => readRules b i (left - 1 + arity r) (acc.push r)

def picks : List Tree → Tree
  | [] => .done
  | [t] => t
  | t :: ts => .pick t (picks ts)

/-- From the last rule to the first, with the finished subtrees that have no parent yet. -/
def build : Tree → List Tree → List Tree
  | .elims xs _, t :: l => .elims xs t :: l
  | .split f _ _, t :: u :: l => .split f t u :: l
  | .sub i _ _, t :: u :: l => .sub i t u :: l
  | .parts vs _ _, t :: u :: l => .parts vs t u :: l
  | .step s _, t :: l => .step s t :: l
  | .weaken k _, t :: l => .weaken k t :: l
  | .orbit o i _, t :: l => .orbit o i t :: l
  | .orbitRest o _ _, t :: u :: l => .orbitRest o t u :: l
  | .binom o _, l => .binom o (picks (l.take (o.forms.length + 1))) :: l.drop (o.forms.length + 1)
  | r, l => r :: l

def readTree : Reader Tree := fun b i => do
  let (rules, i) ← readRules b i 1 #[]
  match rules.foldr build [] with
  | [t] => return (t, i)
  | _ => .error "the tree is broken"

def readLemma : Reader (Option Stated) := fun b i => do
  let (c, j) ← readLetter b i
  if c ≠ 'l'.toUInt8 then return (none, i)
  let (size, j) ← readNat b j
  let (n, j) ← readNat b j
  let (cons, j) ← readCons b j n
  let (proof, j) ← readTree b j
  return (some { size, cons, proof }, j)

partial def readLemmas (b : ByteArray) (i : Nat) (acc : Array Stated := #[]) : Parse (List Stated × Nat) :=
  match readLemma b i with
  | .error e => .error e
  | .ok (none, i) => .ok (acc.toList, i)
  | .ok (some l, i) => readLemmas b i (acc.push l)

end CountParse

open CountParse in
def parseCountProof (s : String) : Parse CountProof := do
  let b := s.toUTF8
  let i ← readHeader b
  let (solutions, i) ← readSolutions b i
  let (hide, i) ← readHides b i
  let (rewrite, i) ← readLines b i #[] none #[]
  let (lemmas, i) ← readLemmas b i
  let (tree, i) ← readTree b i
  if skipSpace b i < b.size then unexpected b i "the end"
  return { solutions, hide, rewrite, lemmas, tree }

namespace CountParse
deriving instance DecidableEq for Hide.Step, Add, Rewrite, RupStep, Elim, Sweep, Domains, Color, Blocks, Bulk, Join, Rule, Case, Orbit, Binom, Tree, Stated

private def ok (s : String) (p : Rewrite) (t : Tree) (ls : List Stated := []) (hs : List Hide.Step := [])
    (ms : List (List Nat) := []) : Bool :=
  match parseCountProof s with
  | .ok q => ms = q.solutions && hs = q.hide && p = q.rewrite && ls = q.lemmas && t = q.tree
  | .error _ => false

private def bad (s msg : String) : Bool :=
  match parseCountProof s with
  | .ok _ => false
  | .error e => e = msg

#guard ok "count 1 k 0 t" ⟨[], [], []⟩ .done
#guard ok "\ncount 1\r\na 2 0 1 3 0 1 0 1 2 3 0 4 5 0\n\na 0 0 0\nk 3 1 0\nd 2 0\nd 4 1\nf\n"
  ⟨[⟨[⟨[1, 3], false⟩, ⟨[], true⟩], [1, 2, 3], [4, 5]⟩, ⟨[], [], []⟩], [3, 1], [(2, 0), (4, 1)]⟩ .zero
#guard ok "count 1\nk 0\ns 1 2 7 0\nE 3 0 0\nt\nm 4\np 5 1 0\nf\nt\nE 6 1 0\nf\n" ⟨[], [], []⟩
  (.split ⟨[2, 7], true⟩ (.elims [(3, 0)] .done) (.sub 4 (.parts [5, 1] .zero .done) (.elims [(6, 1)] .zero)))

#guard ok "count 1 k 0 l 2 1 1 0 1 2 0 b 3 1 2 0 l 0 0 t E 5 0 7 3 0 s 1 2 0 c 0 3 -4 0 z 2 1 -2 0 2 0 3 0 1 4"
  ⟨[], [], []⟩ (.elims [(5, 0), (7, 3)] (.split ⟨[2], true⟩ (.use 0 [⟨3, true⟩, ⟨4, false⟩])
    (.refute [.clause [⟨1, true⟩, ⟨2, false⟩] [0, 3], .clause [] [4]])))
  [⟨2, [[⟨[1, 2], false⟩]], .tables ⟨3, [1, 2]⟩⟩, ⟨0, [], .done⟩]

#guard ok "count 1 R 1 2 3 B -3 1 0 4 0 X 1 -3 2 0 V 3 0 k 0 t" ⟨[], [], []⟩ .done []
  [.resolve 1 2 3, .add [⟨3, false⟩, ⟨1, true⟩] [4], .delete 1 ⟨3, false⟩ [2], .reveal 3 []]
#guard ok "count 1 M 0 M 2 3 0 V 3 0 k 0 z 3 x 1 -2 0 1 0 s 1 0 2 0 1 0 0" ⟨[], [], []⟩ (.refute [.equation [⟨1, true⟩, ⟨2, false⟩] [0],
  .sum [⟨1, true⟩] [0, 1], .clause [] []]) [] [.reveal 3 []] [[], [2, 3]]
#guard bad "count 1\nB 1 x 0 0\nk 0\nt" "line 2: a number expected, not x"
#guard bad "count 1\nk 0\nV 3 0\nt" "line 3: a rule of the tree expected, not V"

#guard bad "" "line 1: 'count 1' expected, not the end"
#guard bad "k 0\nt" "line 1: 'count 1' expected, not k"
#guard bad "count1 k 0 t" "line 1: 'count 1' expected, not count1"
#guard bad "count 2\nk 0\nt" "line 1: version 1 expected, not 2"
#guard bad "count 1\nt" "line 2: 'a', 'k' or 'd' expected, not t"
#guard bad "count 1\nk 0\nk 0\nt" "line 3: only one 'k' expected, not k"
#guard bad "count 1\nk 1" "line 2: a number expected, not the end"
#guard bad "count 1\nk 0" "line 2: a rule of the tree expected, not the end"
#guard bad "count 1\nk 0\nd 0 1\nt" "line 3: a number above 0 expected, not 0"
#guard bad "count 1\nk 0\ns 0 1 0\nt\n" "line 5: a rule of the tree expected, not the end"
#guard bad "count 1\nk 0\nt\nt" "line 4: the end expected, not t"
#guard bad "count 1\nc hello\nk 0\nt" "line 2: 'a', 'k' or 'd' expected, not c"
#guard bad "count 1\nk 0\nt\nk 0" "line 4: the end expected, not k"
#guard bad "count 1\nk 0\nsplit 0 1 0\nt\nt" "line 3: a rule expected, not split"
#guard bad "count 1\nk 0\ne 1 0\nt" "line 3: a rule of the tree expected, not e"
#guard bad "count 1\nk 0\ns 2 1 0\nt\nt" "line 3: 0 or 1 expected, not 2"
#guard bad "count 1\nk 0\ns 0 2 1 0\nt\nt" "line 3: ascending variables expected, not 2"
#guard bad "count 1\nk 0\ns 0 1 1 0\nt\nt" "line 3: ascending variables expected, not 1"
#guard bad "count 1\nk -1 0\nt" "line 2: a number expected, not -1"
#guard bad "count 1\nk 1x 0\nt" "line 2: a number expected, not 1x"
#guard bad "count 1\nk 2147483648 0\nt" "line 2: a number expected, not 2147483648"
#guard bad "count 1\nk 99999999999999999999999 0\nt" "line 2: a number expected, not 99999999999999999999"
#guard bad "count 1\na 2 0 1 0\nk 0\nt" "line 3: a number expected, not k"
#guard ok "count 1 k 0 o 3 1 2 1 2 2 -1 0 1 0 1 1 2 0 0 0 7 o 0 0 0 1 0 0 t h 2 0 1 0 0 2 0 1 1 2 t f t"
  ⟨[], [], []⟩ (.orbit ⟨[[(1, 2, false), (2, 1, true)]], ⟨[1], false⟩, [⟨⟨[2], true⟩, 0, 0, [7]⟩]⟩ 2
    (.orbitRest ⟨[], ⟨[1], false⟩, []⟩ .done
      (.binom ⟨[⟨[1], false⟩, ⟨[2], false⟩], [[(1, 2, false)]]⟩ (.pick .done (.pick .zero .done)))))
#guard ok "count 1 k 0 g 3 2 0 u 5 1 0 1 1 0 2 0 w 2 0 3 0 0 y 4 1 0" ⟨[], [], []⟩
  (.step (.unused [3, 2]) (.step (.define 5 [0] [[⟨[2], false⟩]]) (.step (.replace [0, 3] [] []) (.sweep ⟨[4, 1]⟩))))
#guard ok "count 1 k 0 x 1 2 1 0 2 0 1 2 0 5 2 0 1 7 t" ⟨[], [], []⟩ (.step (.pigeons [⟨2, 1, false, [(0, [1, 2]), (5, [2])], [7]⟩]) .done)
#guard ok "count 1 k 0 U U t" ⟨[], [], []⟩ (.step .units (.step .units .done))
#guard ok "count 1 k 0 A 1 3 2 0 1 0 1 2 0 t" ⟨[], [], []⟩ (.step (.extend [(3, [⟨[1], false⟩, ⟨[2], true⟩])]) .done)
#guard ok "count 1 k 0 D 2 0 3" ⟨[], [], []⟩ (.domains ⟨[0, 3]⟩)
#guard ok "count 1 k 0 K 2 0 3" ⟨[], [], []⟩ (.color ⟨[0, 3]⟩)
#guard ok "count 1 k 0 i 2 1 2 0 3 0" ⟨[], [], []⟩ (.blocks ⟨[[1, 2], [3]]⟩)

#guard ok "count 1 k 0 j 1 0 3 0 1 1 0 4 5 2 2 7 8 t" ⟨[], [], []⟩ (.step (.twins [⟨⟨[3], false⟩, ⟨[1], true⟩, 4, 5, 2, [7, 8]⟩]) .done)
#guard bad "count 1\nk 0\nc 0 - 1 0" "line 3: a literal expected, not -"
#guard bad "count 1\nk 0\nl 1 0 t" "line 3: a rule of the tree expected, not the end"
end CountParse

end Certify
