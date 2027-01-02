-- SPDX-License-Identifier: MIT

/-
Reads a proof of `arjun --certify` while checking it with Arjun.lean, shows how far it is and says what is wrong.
The reader need not be trusted: `arjunIO` only gives an output that `Preprocessed` was proved for.
-/
import Certify.Arjun
import Certify.ArjunCircuit
import Certify.CountParse
import Certify.Progress

namespace Certify
namespace Arjun
open CountParse
open Hide (vars)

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
  | none => s!"step {id}: {noHint (Db.there db) hints}"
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

/-- From the clauses of the input to those of the output, both ways, and where the proof goes on. `tell` gets the part of
the check and how many bytes of the proof are done. -/
def mainIO (tell : String → Nat → IO Unit) (n : Nat) (P : Nat → Bool) (F : Cnf) (b : ByteArray) (i : Nat) :
    IO (Except String (Nat × { r : Result // Preprocessed n P F r.out r.defs })) := do
  let fwd := "input implies output"
  let bwd := "output and definitions imply input"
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
  | none => return fail fwd s!"line {lineOf b i}: the output: {(noHint (Db.there db.1) ids).replace "hint" "clause"}"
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
  match hc : covers (s!"clause {·} of the input") db.1 1 m F ids' with
  | some e => return fail bwd s!"line {lineOf b i}: {e}"
  | none =>
  let t4 ← IO.monoMsNow
  let r : Result := { out := G, defs := ds, fwd := { s1 with ms := t1 - t0 }, bwd := { s2 with ms := t3 - t2 }, defsMs := t2 - t1, coverMs := t4 - t3 }
  return .ok (j, ⟨r, preprocessed hF hr hG hd hc⟩)

def atEnd (b : ByteArray) (i : Nat) : Except String Unit :=
  if skipSpace b i < b.size then .error s!"line {lineOf b (skipSpace b i)}: there is something after the end of the proof" else .ok ()

/-! ### Changes of the projection -/

/-- What was done to the projection of a CNF, the last one first, and with what factor. -/
structure Change where
  what : String
  stats : Stats
  coverMs : Nat

structure Changes (n : Nat) (P : Nat → Bool) (F : Cnf) where
  now : Nat → Bool
  free : Nat
  log : List Change
  ok : projCount n P F = 2 ^ free * projCount n now F

def Changes.none {n P F} : Changes n P F := ⟨P, 0, [], (Nat.one_mul _).symm⟩

theorem again {a b c k l : Nat} (h : a = 2 ^ k * b) (h' : b = 2 ^ l * c) : a = 2 ^ (k + l) * c := by
  rw [h, h', Nat.pow_add, Nat.mul_assoc]

/-- The LRAT lines of a section, and the numbers of the `e` line after them. -/
def sectionIO {I : Assign → Prop} (tell : Nat → IO Unit) (b : ByteArray) (size i : Nat) (db : Good I) :
    IO (Except String (Loop I × List Nat × Nat)) := do
  match ← deriveIO tell b size i db (Marks.empty size) {} with
  | .error e => return .error e
  | .ok r => match readIds b r.i 'e' "what was to be shown" with
    | .error e => return .error e
    | .ok (ids, j) => return .ok (r, ids, j)

/-- That `small` determines `big`. -/
def detIO (tell : String → Nat → IO Unit) (part : String) {n F} (hF : inRange n F = true) (b : ByteArray) (i : Nat)
    (small big : Nat → Bool) : IO (Except String (Nat × Nat × Stats × Nat × PLift (Det n F small big))) := do
  let t0 ← IO.monoMsNow
  let gone := missing n small big
  match ← sectionIO (tell part) b (4 * n + 4) i (Good.ofCnf (twice n small F)) with
  | .error e => return fail part e
  | .ok (r, ids, j) =>
  let t1 ← IO.monoMsNow
  let gones := ofList gone
  let name := fun k => s!"that variable {gones.getD ((k - 1) / 2) 0} is determined by the others"
  match hc : covers name r.db.1 1 r.m ((missing n small big).bind (equal n)) ids with
  | some e => return fail part s!"line {lineOf b r.i}: {e}"
  | none => return .ok (j, gone.length, { r.s with ms := t1 - t0 }, (← IO.monoMsNow) - t1, ⟨change_ok hF hc⟩)

/-- The projection of a `q` line. -/
def readProj (n : Nat) (b : ByteArray) (i : Nat) : Parse (List Nat × Nat) := do
  let (k, j) ← readNat b i
  let (vs, j) ← readNats b j k
  match vs.find? fun v => v = 0 || v > n with
  | some v => .error s!"line {lineOf b i}: there is no variable {v}"
  | none => return (vs, j)

/-- A `q` line: the new projection. -/
def changeIO (tell : String → Nat → IO Unit) {n P F} (hF : inRange n F = true) (b : ByteArray) (i : Nat) (c : Changes n P F) :
    IO (Except String (Nat × Changes n P F)) := do
  let part := "change of the projection"
  match readProj n b i with
  | .error e => return fail part e
  | .ok (vs, j) =>
  let new := inSet (ofVars n vs)
  match h : outside n new c.now with
  | none =>
    match ← detIO tell part hF b j new c.now with
    | .error e => return .error e
    | .ok (j, k, s, ms, ⟨d⟩) =>
      return .ok (j, ⟨new, c.free, ⟨s!"projection: {k} determined variables dropped, {vs.length} left", s, ms⟩ :: c.log,
        by rw [← Det.projCount_eq (outside_none h) d]; exact c.ok⟩)
  | some v =>
    match h' : outside n c.now new with
    | none =>
      match ← detIO tell part hF b j c.now new with
      | .error e => return .error e
      | .ok (j, k, s, ms, ⟨d⟩) =>
        return .ok (j, ⟨new, c.free, ⟨s!"projection: {k} determined variables added, {vs.length} now", s, ms⟩ :: c.log,
          by rw [Det.projCount_eq (outside_none h') d]; exact c.ok⟩)
    | some w => return fail part s!"line {lineOf b i}: variable {v} is new, but {w} is gone: one line can only add or only drop"

/-- The classes of the `f` lines: of each variable, and the first variable of each. -/
partial def readClasses (n : Nat) (b : ByteArray) (i : Nat) (cls : Array Nat) (reps : Array Nat) : Parse (Array Nat × Array Nat × Nat) := do
  let i := skipSpace b i
  if !(i < b.size && b.get! i = 'f'.toUInt8) then return (cls, reps, i)
  let (vs, j) ← readList b (i + 1)
  let x :: _ := vs | .error s!"line {lineOf b i}: a variable expected"
  let mut cls := cls
  for v in vs do
    if v > n then .error s!"line {lineOf b i}: there is no variable {v}"
    if cls.getD v 0 ≠ 0 then .error s!"line {lineOf b i}: variable {v} is there twice"
    cls := cls.setD v reps.size
  readClasses n b j cls (reps.push x)

/-- The `f` lines: variables that are free. -/
def freeIO (tell : String → Nat → IO Unit) {n P F} (b : ByteArray) (i : Nat) (c : Changes n P F) :
    IO (Except String (Nat × Changes n P F)) := do
  let part := "free variables"
  let t0 ← IO.monoMsNow
  let (a, reps, i) ← match readClasses n b i (mkArray (n + 1) 0) #[0] with
    | .error e => return fail part e
    | .ok r => pure r
  match hw : wrongClass n c.now (classOf n a) (firstOf reps) with
  | some v => return fail part s!"before line {lineOf b i}: variable {v} is in the projection, but not the first on its line"
  | none =>
  match ← sectionIO (tell part) b (2 * n + 2) i (Good.ofCnf F) with
  | .error e => return fail part e
  | .ok (r, ids, j) =>
  let t1 ← IO.monoMsNow
  match hc : covers (s!"flipped clause {·}") r.db.1 1 r.m (flipped (classOf n a) F) ids with
  | some e => return fail part s!"line {lineOf b r.i}: {e}"
  | none =>
  let t2 ← IO.monoMsNow
  let k := ((vars n).filter fun v => c.now v && classOf n a v != 0).length
  return .ok (j, ⟨notFree c.now (classOf n a), c.free + k,
    ⟨s!"projection: {k} free variables dropped", { r.s with ms := t1 - t0 }, t2 - t1⟩ :: c.log, again c.ok (free_ok hw hc)⟩)

partial def changesIO (tell : String → Nat → IO Unit) {n P F} (hF : inRange n F = true) (b : ByteArray) (i : Nat) (c : Changes n P F) :
    IO (Except String (Nat × Changes n P F)) := do
  let i := skipSpace b i
  let next := if i < b.size then b.get! i else 0
  let r ← if next = 'q'.toUInt8 then changeIO tell hF b (i + 1) c
    else if next = 'f'.toUInt8 then freeIO tell b i c
    else return .ok (i, c)
  match r with
  | .error e => return .error e
  | .ok (j, c) => changesIO tell hF b j c

/-- A whole proof: `count` is what it shows, `main` that the definitions are right for the projection that Puura had. -/
structure Certified (n : Nat) (P : Nat → Bool) (F : Cnf) where
  before : Changes n P F
  main : Result
  after : Changes n before.now main.out
  pre : Preprocessed n before.now F main.out main.defs

def Certified.free {n P F} (c : Certified n P F) : Nat := c.before.free + c.after.free

theorem Certified.count {n P F} (c : Certified n P F) :
    projCount n P F = 2 ^ c.free * projCount n c.after.now c.main.out :=
  again c.before.ok (by rw [c.pre.projCount_eq]; exact c.after.ok)

def certifiedIO (tell : String → Nat → IO Unit) (n : Nat) (P : Nat → Bool) (F : Cnf) (b : ByteArray) :
    IO (Except String (Certified n P F)) := do
  match readHeader b with
  | .error e => return .error e
  | .ok i =>
  match hF : inRange n F with
  | false => return .error "the CNF has a variable that is out of range"
  | true =>
  match ← changesIO tell hF b i .none with
  | .error e => return .error e
  | .ok (i, before) =>
  match ← mainIO tell n before.now F b i with
  | .error e => return .error e
  | .ok (i, ⟨main, pre⟩) =>
  match hG : inRange n main.out with
  | false => return .error "the output has a variable that is not in the input"
  | true =>
  match ← changesIO tell hG b i .none with
  | .error e => return .error e
  | .ok (i, after) =>
  match atEnd b i with
  | .error e => return .error e
  | .ok () => return .ok { before, main, after, pre }

/-- A variable of the projection that has a definition. -/
def definedIn (O : Nat → Bool) (ds : List Def) : Option Def := ds.find? fun
  | .var v _ => O v
  | .node .. => false

theorem definedIn_none {O : Nat → Bool} {ds : List Def} (h : definedIn O ds = none) (v : Nat) (l : Lit) (m : Def.var v l ∈ ds) :
    O v = false := by simpa using List.find?_eq_none.mp h _ m

/-- A proof for a circuit: the projection can only change by an extension at the end. -/
def preIO (tell : String → Nat → IO Unit) (n : Nat) (P : Nat → Bool) (F : Cnf) (b : ByteArray) :
    IO (Except String (Pre n P F × Result × List Change)) := do
  match readHeader b with
  | .error e => return .error e
  | .ok i =>
  match ← mainIO tell n P F b i with
  | .error e => return .error e
  | .ok (i, ⟨r, ok⟩) =>
  let i := skipSpace b i
  if i < b.size && b.get! i = 'q'.toUInt8 then
    let part := "extension of the projection"
    match readProj n b (i + 1) with
    | .error e => return fail part e
    | .ok (vs, j) =>
    let new := inSet (ofVars n vs)
    match hs : outside n P new, hd : definedIn new r.defs, hG : inRange n r.out with
    | some v, _, _ => return fail part s!"line {lineOf b i}: variable {v} is gone"
    | _, some d, _ => return fail part s!"line {lineOf b i}: a variable has a definition: {d.show}"
    | _, _, false => return fail part "the output has a variable that is not in the input"
    | none, none, true =>
    match ← detIO tell part hG b j P new with
    | .error e => return .error e
    | .ok (j, k, s, ms, ⟨d⟩) =>
    match atEnd b j with
    | .error e => return .error e
    | .ok () => return .ok (⟨new, r.out, r.defs, outside_none hs, d, ok.widen (definedIn_none hd)⟩, r,
        [⟨s!"projection: {k} determined variables added, {vs.length} now", s, ms⟩])
  else
    match atEnd b i with
    | .error e => return .error e
    | .ok () => return .ok (⟨P, r.out, r.defs, fun _ _ p => p, fun _ _ _ _ a => a, ok⟩, r, [])

end Arjun
end Certify
