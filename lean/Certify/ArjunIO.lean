-- SPDX-License-Identifier: MIT

/-
Reads a proof of `arjun --certify` while checking it with Arjun.lean, shows how far it is and says what is wrong.
The reader need not be trusted: `arjunIO` only gives an output that `Preprocessed` was proved for.
-/
import Certify.Arjun
import Certify.CountParse
import Certify.Progress

namespace Certify
namespace Arjun
open CountParse

structure Stats where
  steps : Nat := 0
  hints : Nat := 0
  lits : Nat := 0
  ms : Nat := 0

structure Result where
  out : Cnf
  defs : List Def
  fwd : Stats
  bwd : Stats
  defsMs : Nat
  coverMs : Nat

def lineOf (b : ByteArray) (i : Nat) : Nat := (b.extract 0 i).foldl (fun n c => if c = 10 then n + 1 else n) 1

def isProofFile (b : ByteArray) : Bool := (b.extract 0 6).data == "arjun ".toUTF8.data

def readHeader (b : ByteArray) : Parse Nat := do
  if !isProofFile b then .error "not a proof from arjun --certify"
  let (v, i) ← readNat b 6
  if v ≠ 1 then .error s!"version {v} of the format, only 1 is known"
  return i

/-- Why a step was not accepted. -/
def whyNotStep (db : Db) (size id : Nat) (c : Clause) (hints : List Nat) : String :=
  if id < db.size then badId id
  else match lookup db hints with
  | none => s!"step {id}: {noHint db hints}"
  | some cs => s!"step {id}: {showLits c} does not follow from its hints: {whyNot (assume (Marks.empty size) c) (hints.zip cs)}"

def isDigit (b : ByteArray) (i : Nat) : Bool := i < b.size && 48 ≤ b.get! i && b.get! i ≤ 57

def readStep : Reader (Nat × Clause × List Nat) := fun b i => do
  let (id, i) ← readPos b i
  let (c, i) ← readLits b i
  let (hints, i) ← readList b i
  return ((id, c, hints), i)

structure Loop (I : Assign → Prop) where
  i : Nat
  db : Good I
  m : Marks
  s : Stats
  /-- At a line that is not a step. -/
  done : Bool

/-- At most `k` steps from `i` on. Without `do`, which would not make it a tail call. -/
def derive {I : Assign → Prop} (b : ByteArray) (size : Nat) : Nat → Nat → Good I → Marks → Stats → Except String (Loop I)
  | 0, i, db, m, s => .ok ⟨i, db, m, s, false⟩
  | k + 1, i, db, m, s =>
    let i := skipSpace b i
    if !isDigit b i then .ok ⟨i, db, m, s, true⟩ else
    match readStep b i with
    | .error e => .error e
    | .ok ((id, c, hints), j) =>
      if c.any (2 * ·.var + 1 ≥ size) then .error s!"line {lineOf b i}: step {id}: unknown variable in {showLits c}" else
      match db.add m id c hints with
      | .error e => .error s!"line {lineOf b i}: {e}"
      | .ok (db, m) => derive b size k j db m
        { s with steps := s.steps + 1, hints := s.hints + hints.length, lits := s.lits + c.length }

partial def deriveIO {I : Assign → Prop} (tell : Nat → IO Unit) (b : ByteArray) (size : Nat) (i : Nat) (db : Good I) (m : Marks)
    (s : Stats) : IO (Except String (Loop I)) := do
  tell i
  match derive b size 4096 i db m s with
  | .error e => return .error e
  | .ok r => if r.done then return .ok r else deriveIO tell b size r.i r.db r.m r.s

/-- The `n` and `d` lines. `top`: the largest variable so far. -/
partial def readDefs (b : ByteArray) (i top : Nat) (acc : Array Def := #[]) : Parse (List Def × Nat) :=
  let i := skipSpace b i
  if i ≥ b.size then .ok (acc.toList, i) else
  let kind := b.get! i
  if kind = 'n'.toUInt8 then
    match readLits b (i + 1) with
    | .error e => .error e
    | .ok (ls, i) => readDefs b i (top + 1) (acc.push (.node (top + 1) ls))
  else if kind = 'd'.toUInt8 then
    match readLits b (i + 1) with
    | .error e => .error e
    | .ok ([⟨v, true⟩, l], j) => readDefs b j top (acc.push (.var v l))
    | .ok _ => unexpected b i "a variable and a literal after 'd'"
  else .ok (acc.toList, i)

def readIds (b : ByteArray) (i : Nat) (letter : Char) (what : String) : Parse (List Nat × Nat) :=
  let i := skipSpace b i
  if i < b.size && b.get! i = letter.toUInt8 then readIdList (i + 1) #[] else unexpected b i s!"a step or '{letter}', {what},"
where
  readIdList (i : Nat) (acc : Array Nat) : Parse (List Nat × Nat) := do
    let (k, i) ← readNat b i
    let (ids, i) ← readNats b i k acc
    return (ids, i)

def fail {α} (part m : String) : Except String α := .error s!"{part}: {m}"

/-- `tell` gets the part of the check and how many bytes of the proof are done. -/
def arjunIO (tell : String → Nat → IO Unit) (n : Nat) (P : Nat → Bool) (F : Cnf) (b : ByteArray) :
    IO (Except String { r : Result // Preprocessed n P F r.out r.defs }) := do
  let fwd := "input implies output"
  let bwd := "output and definitions imply input"
  let i ← match readHeader b with
    | .error e => return .error e
    | .ok i => pure i
  match hF : inRange n F with
  | false => return .error "the CNF has a variable that is out of range"
  | true =>
  let t0 ← IO.monoMsNow
  let size := 2 * n + 2
  let ⟨i, db, _, s1, _⟩ ← match ← deriveIO (tell fwd) b size i (Good.ofCnf F) (Marks.empty size) {} with
    | .error e => return fail fwd e
    | .ok r => pure r
  let (ids, j) ← match readIds b i 'o' "the clauses of the output" with
    | .error e => return fail fwd e
    | .ok r => pure r
  match hG : gather db.1 ids #[] with
  | none => return fail fwd s!"line {lineOf b i}: the output: {(noHint db.1 ids).replace "hint" "clause"}"
  | some G =>
  let t1 ← IO.monoMsNow
  tell "definitions" j
  match hr : inRange n G with
  | false => return fail "definitions" "the output has a variable that is not in the input"
  | true =>
  let (ds, k) ← match readDefs b j n with
    | .error e => return fail "definitions" e
    | .ok r => pure r
  match hd : checkOutput n P G ds with
  | .error e => return fail "definitions" s!"after line {lineOf b i}: {e}"
  | .ok top =>
  let db := Good.ofOutput G ds
  let t2 ← IO.monoMsNow
  let size := 2 * top + 2
  let ⟨i, db, m, s2, _⟩ ← match ← deriveIO (tell bwd) b size k db (Marks.empty size) {} with
    | .error e => return fail bwd e
    | .ok r => pure r
  let (ids', j) ← match readIds b i 'i' "the clauses of the input" with
    | .error e => return fail bwd e
    | .ok r => pure r
  let t3 ← IO.monoMsNow
  tell "clauses of the input" j
  match hc : covers db.1 1 m F ids' with
  | some e => return fail bwd s!"line {lineOf b i}: {e}"
  | none =>
  if skipSpace b j < b.size then return .error s!"line {lineOf b (skipSpace b j)}: there is something after the end of the proof"
  let t4 ← IO.monoMsNow
  let r : Result := { out := G, defs := ds, fwd := { s1 with ms := t1 - t0 }, bwd := { s2 with ms := t3 - t2 }, defsMs := t2 - t1, coverMs := t4 - t3 }
  return .ok ⟨r, preprocessed hF hr hG hd hc⟩

end Arjun
end Certify
