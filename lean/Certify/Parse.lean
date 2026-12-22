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

/-- DIMACS, strict: the header must be there and be right. -/
def parseCnf (s : String) : Parse (Nat × Cnf) := do
  let mut head : Option (Nat × Nat) := none
  let mut cls : Array Clause := #[]
  let mut cl : Array Lit := #[]
  for l in s.splitOn "\n" do
    let ws := words l
    match ws with
    | [] => continue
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
    return (n, cls.toList)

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
  for l in s.splitOn "\n" do
    if let some x ← parseStep l then steps := steps.push x
  return steps.toList

end Certify
