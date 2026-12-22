import Certify.Con
import Certify.Parse

/-! The text format of `spec-count-proof.md`. Nothing has to be trusted here: a proof that is read
wrongly can only be rejected. -/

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

/-- One rule of the tree, `done` in place of its subtrees. -/
def readRule : Reader Tree := fun b i => do
  let (c, j) ← readLetter b i
  if c = 't'.toUInt8 then return (.done, j)
  else if c = 'f'.toUInt8 then return (.zero, j)
  else if c = 'e'.toUInt8 then
    let (x, j) ← readPos b j
    let (k, j) ← readNat b j
    return (.elim x k .done, j)
  else if c = 's'.toUInt8 then
    let (f, j) ← readForm b j
    return (.split f .done .done, j)
  else if c = 'm'.toUInt8 then
    let (k, j) ← readNat b j
    return (.sub k .done .done, j)
  else if c = 'p'.toUInt8 then
    let (vs, j) ← readList b j
    return (.parts vs .done .done, j)
  else unexpected b i "a rule of the tree"

def arity : Tree → Nat
  | .done | .zero => 0
  | .elim .. => 1
  | _ => 2

/-- The rules in the order of the file, up to the end of a tree; `left` subtrees are still to come. -/
partial def readRules (b : ByteArray) (i left : Nat) (acc : Array Tree) : Parse (Array Tree × Nat) :=
  if left = 0 then .ok (acc, i)
  else match readRule b i with
    | .error e => .error e
    | .ok (r, i) => readRules b i (left - 1 + arity r) (acc.push r)

/-- From the last rule to the first, with the finished subtrees that have no parent yet. -/
def build : Tree → List Tree → List Tree
  | .elim x i _, t :: l => .elim x i t :: l
  | .split f _ _, t :: u :: l => .split f t u :: l
  | .sub i _ _, t :: u :: l => .sub i t u :: l
  | .parts vs _ _, t :: u :: l => .parts vs t u :: l
  | r, l => r :: l

end CountParse

open CountParse in
def parseCountProof (s : String) : Parse (Rewrite × Tree) := do
  let b := s.toUTF8
  let i ← readHeader b
  let (p, i) ← readLines b i #[] none #[]
  let (rules, i) ← readRules b i 1 #[]
  if skipSpace b i < b.size then unexpected b i "the end"
  match rules.foldr build [] with
  | [t] => return (p, t)
  | _ => .error "the tree is broken"

namespace CountParse
deriving instance DecidableEq for Add, Rewrite, Tree

private def ok (s : String) (p : Rewrite) (t : Tree) : Bool :=
  match parseCountProof s with
  | .ok (q, u) => p = q && t = u
  | .error _ => false

private def bad (s msg : String) : Bool :=
  match parseCountProof s with
  | .ok _ => false
  | .error e => e = msg

#guard ok "count 1 k 0 t" ⟨[], [], []⟩ .done
#guard ok "\ncount 1\r\na 2 0 1 3 0 1 0 1 2 3 0 4 5 0\n\na 0 0 0\nk 3 1 0\nd 2 0\nd 4 1\nf\n"
  ⟨[⟨[⟨[1, 3], false⟩, ⟨[], true⟩], [1, 2, 3], [4, 5]⟩, ⟨[], [], []⟩], [3, 1], [(2, 0), (4, 1)]⟩ .zero
#guard ok "count 1\nk 0\ns 1 2 7 0\ne 3 0\nt\nm 4\np 5 1 0\nf\nt\ne 6 1\nf\n" ⟨[], [], []⟩
  (.split ⟨[2, 7], true⟩ (.elim 3 0 .done) (.sub 4 (.parts [5, 1] .zero .done) (.elim 6 1 .zero)))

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
#guard bad "count 1\nk 0\ne 0 0\nt" "line 3: a number above 0 expected, not 0"
#guard bad "count 1\nk 0\ns 2 1 0\nt\nt" "line 3: 0 or 1 expected, not 2"
#guard bad "count 1\nk 0\ns 0 2 1 0\nt\nt" "line 3: ascending variables expected, not 2"
#guard bad "count 1\nk 0\ns 0 1 1 0\nt\nt" "line 3: ascending variables expected, not 1"
#guard bad "count 1\nk -1 0\nt" "line 2: a number expected, not -1"
#guard bad "count 1\nk 1x 0\nt" "line 2: a number expected, not 1x"
#guard bad "count 1\nk 2147483648 0\nt" "line 2: a number expected, not 2147483648"
#guard bad "count 1\nk 99999999999999999999999 0\nt" "line 2: a number expected, not 99999999999999999999"
#guard bad "count 1\na 2 0 1 0\nk 0\nt" "line 3: a number expected, not k"
end CountParse

end Certify
