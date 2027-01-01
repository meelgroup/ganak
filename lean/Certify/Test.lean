-- SPDX-License-Identifier: MIT

/-
Unit tests of the checker: small CNFs, circuits and proofs, right and wrong ones.
They run during `lake build`, which fails if one of them does.
-/
import Certify.ArjunCircuit
import Certify.ArjunIO
import Certify.CountCheck
import Certify.Check
import Certify.Parse

namespace Certify.Test

def p (v : Nat) : Lit := ⟨v, true⟩
def n (v : Nat) : Lit := ⟨v, false⟩
def all (_ : Nat) : Bool := true

/-! ### Marks -/
#guard ((Marks.empty 4).set 2).has 2
#guard !((Marks.empty 4).set 2).has 1
#guard !((Marks.empty 4).set 2).clear.has 2
#guard !((Marks.empty 4).set 9).has 9
#guard !(Marks.empty 4).has 0

/-! ### rup -/
def follows (c : Clause) (hints : List Clause) : Bool := (rup (assume (Marks.empty 20) c) hints).1
#guard follows [p 2] [[p 1], [n 1, p 2]]
#guard follows [] [[p 1], [n 1]]
#guard follows [p 2] [[n 1, p 2], [p 1]]
#guard follows [p 3] [[p 1], [p 2], [n 1, n 2, p 3]]
#guard !follows [p 3] [[n 1, n 2, p 3], [p 1], [p 2]] -- the first hint is not unit yet
#guard !follows [p 2] [[p 1]] -- no conflict
#guard !follows [p 3] [[p 1, p 2], [n 1], [n 2, p 3]]
#guard follows [p 1] [[p 1, p 1]]
#guard !follows [] []

/-! ### merging and structure -/
#guard mergeAll 64 [[3], [1, 5], [2], [4]] = [1, 2, 3, 4, 5]
#guard mergeAll 0 [[3], [1]] = [3, 1]
#guard ascending [1, 2, 5]
#guard !ascending [1, 1]
#guard checkArc all #[] [.lit (n 3), .free 1] = some ([1, 3], 2)
#guard checkArc all #[] [.lit (p 1), .lit (p 1)] = none
#guard checkArc all #[Info.store ([1, 2], 3), Info.store ([2, 4], 3)] [.node 0, .node 1] = none -- share variable 2
#guard checkArc all #[Info.store ([1, 2], 3), Info.store ([4], 2)] [.node 1, .node 0] = some ([1, 2, 4], 6)
#guard checkArc all #[] [.node 0] = none
#guard checkNode all #[] [[.lit (p 1), .free 2], [.lit (n 1), .lit (p 2)]] = some ([1, 2], 3)
#guard checkNode all #[] [[.lit (p 1)], [.lit (p 1)]] = none -- not exclusive
#guard checkNode all #[] [[.lit (p 1)], [.lit (n 1), .free 2]] = none -- other variables
#guard checkNode all #[] [] = none

/-! ### `1 ∨ 2` as a circuit: node 0 is `1 (free 2) ; -1 2` -/
def F : Cnf := [[p 1, p 2]]
def nodes : List Node := [[[.lit (p 1), .free 2], [.lit (n 1), .lit (p 2)]]]
/-- Two components, each `a ∨ b`, under an AND. -/
def two : List Node :=
  [[[.lit (p 1), .free 2], [.lit (n 1), .lit (p 2)]],
    [[.lit (p 3), .free 4], [.lit (n 3), .lit (p 4)]],
    [[.node 0, .node 1]]]

def only (vs : List Nat) (v : Nat) : Bool := vs.contains v

/-! ### the table: 64 places at first -/
def numbers (k : Nat) : Table Nat := (List.range k).foldl (fun t i => t.add (3 * i) i) .empty
#guard (List.range 1000).all fun i => (numbers 1000).find (3 * i) == some i && (numbers 1000).find (3 * i + 1) == none
#guard ((numbers 100).erase 3).find 3 = none && ((numbers 100).erase 3).find 6 = some 2 && ((numbers 100).erase 4).used = 100
#guard ((List.range 5000).foldl (fun t i => (t.add i i).erase (i - 5)) (.empty : Table Nat)).slots.size = 64 -- only what is in it counts
/-- Random adding and erasing with at most `most` in it, compared with a list after each. -/
def likeList (most range steps : Nat) : Bool := Id.run do
  let mut t : Table Nat := .empty
  let mut l : List (Nat × Nat) := []
  let mut r := 1
  for s in [0:steps] do
    r := (r * 1103515245 + 12345) % 2147483648
    let i := r / 65536 % range
    if l.any (·.1 == i) then
      t := t.erase i; l := l.filter (·.1 != i)
    else if l.length < most then
      t := t.add i s; l := (i, s) :: l
    if t.used != l.length || !(List.range range).all fun j => t.find j == (l.find? (·.1 == j)).map (·.2) then return false
  return true
#guard likeList 31 70 3000
#guard likeList 150 400 1500
def far : Marks := ((Marks.empty 4 2).set 9).set 11
#guard far.has 9 && far.has 11 && !far.has 7 && !far.has 8 && !far.clear.has 9 && !(far.clear.set 11).has 9 && (far.clear.set 11).has 11

/-! ### sets of variables as bits. Variables 62, 63 and 126 are at the ends of words. -/
def words (P : Nat → Bool) (n : Nat) (ns : List Node) : Option (List Nat × Nat) :=
  let r := ns.foldl (fun r nd => r.bind fun (i, t, _) => (Words.node P t (n / 63 + 1) nd).map fun f => (i + 1, t.add i f, some f)) (some (0, Table.empty, none))
  r.bind fun (_, _, f) => f.map fun f => (Words.list f.vars, f.count)
#guard words all 4 two = some ([1, 2, 3, 4], 9)
#guard words all 126 [[[.lit (p 62), .free 63], [.lit (n 62), .lit (p 63)]], [[.free 126]], [[.node 1, .node 0]]] = some ([62, 63, 126], 6)
#guard words all 126 [[[.free 63]], [[.lit (p 63)]], [[.node 0, .node 1]]] = none -- share variable 63
#guard words all 126 [[[.free 126]], [[.lit (p 126), .node 0]]] = none
#guard words all 126 [[[.lit (p 1), .free 63], [.lit (n 1), .free 126]]] = none -- other variables
#guard words (· != 126) 126 [[[.lit (p 1), .free 63], [.lit (n 1), .free 63, .free 126]]] = some ([1, 63, 126], 4)
#guard words all 2 [[[.lit (p 1)], [.lit (p 1)]]] = none -- not exclusive
#guard words (only [2]) 2 [[[.lit (p 1), .free 2], [.lit (n 1), .free 2]]] = none -- 1 is not shown
#guard words all 2 [[[.lit (p 2), .lit (p 1)], [.free 2, .lit (n 1)]]] = some ([1, 2], 3) -- literals out of order
#guard words all 62 [[[.free 63]]] = none
#guard words all 62 [[[.node 0]]] = none
#guard Words.full all 63 #[2 ^ 63 - 2, 1]
#guard !Words.full all 63 #[2 ^ 63 - 1, 1] -- there is no variable 0
#guard !Words.full all 62 #[2 ^ 63 - 2, 1]
#guard !Words.full all 63 #[2 ^ 63 - 4, 1]
#guard Words.full (· != 1) 63 #[2 ^ 63 - 4, 1]

/-! ### the stream -/
def streamed (P O : Nat → Bool) (n : Nat) (F : Cnf) (w : Option Weights) (ps : List Stream.Piece) : Except String Stream.Found := do
  let c := Stream.conf n P O F w
  let (_, s) ← Stream.feed c 100 ps (Stream.start 2)
  Stream.finish c s
def pieces (ns : List Node) (root : Nat) : List Stream.Piece := ns.map (.node ∘ .ofNode) ++ [.root root]
def stream (n : Nat) (F : Cnf) (ps : List Stream.Piece) : Option Nat := (streamed all all n F none ps).toOption.map (·.count)
def reverse (n : Nat) (P : Nat → Bool) (F : Cnf) (ns : List Node) (root : Nat) : Option Nat :=
  (streamed P P n F none (pieces ns root)).toOption.map (·.count)
#guard reverse 2 all F nodes 0 = some 3
#guard reverse 3 all F nodes 0 = none -- variable 3 is missing
#guard reverse 2 all F nodes 1 = none
#guard reverse 2 all [[p 1]] nodes 0 = none -- has a model that the CNF lacks
#guard reverse 2 all [[p 1, p 2], [p 1, n 1]] nodes 0 = some 3 -- tautology
#guard reverse 4 all [[p 1, p 2], [p 3, p 4]] two 2 = some 9
#guard reverse 4 all [[p 1, p 2, p 3], [p 1, n 1]] two 2 = some 9
#guard reverse 4 all [[p 1, p 2], [n 3, p 4]] two 2 = none
#guard reverse 4 all [] two 1 = none -- 1 and 2 are missing
#guard reverse 4 all [] two 3 = none -- no such node
#guard stream 4 [] (two.map (.node ∘ .ofNode)) = none -- no root
#guard stream 4 [] (pieces two 2 ++ [.root 2]) = none
#guard stream 4 [] (two.map (.node ∘ .ofNode) ++ [.delete 0 2, .root 2]) = some 9
#guard stream 4 [] (two.map (.node ∘ .ofNode) ++ [.delete 0 3, .root 2]) = none -- the root is deleted
#guard stream 4 [] ((pieces two 2).take 2 ++ [.delete 1 1] ++ (pieces two 2).drop 2) = none -- used later
#guard stream 4 [] ((pieces two 2).take 2 ++ [.delete 2 (10 ^ 30)] ++ (pieces two 2).drop 2) = some 9 -- not there yet
-- 64 clauses and more, over two words, and all with one literal
def many : Cnf := (List.range 130).map fun _ => [p 1, p 2]
#guard reverse 4 all many two 2 = some 9
#guard reverse 4 all (many ++ [[p 1]]) two 2 = none
#guard reverse 4 all ([n 1] :: many) two 2 = none
#guard Stream.look #[some (4, #[#[]]), none] 4 = some #[#[]]
#guard Stream.look #[some (4, #[#[]]), none] 2 = none
#guard Stream.ready 2 false [.delete #[1], .define 5 1 0, .define 6 2 0, .notRoot 7] 0 = 2
#guard Stream.ready 3 false [.define 6 2 0, .notRoot 7, .delete #[1]] 0 = 1 && Stream.ready 3 true [.define 6 2 0, .notRoot 7, .delete #[1]] 0 = 3

#guard (nodes ++ two).all fun nd => (Flat.ofNode nd).node = nd && ((Flat.ofNode nd).dropF (only [1])).node = dropNode (only [1]) nd

/-! ### the whole check. Clause 1 is the input, node 0 is variable 3. -/
def check (n : Nat) (P : Nat → Bool) (F : Cnf) (ns : List Node) (root : Nat) (proof : List Step) : Option Nat :=
  if runSteps n (fun i => (ns.map (dropNode P))[i]?) (some root) proof (given F) (Marks.empty (2 * n + 2) 3) then reverse n P F ns root else none
def _root_.Certify.Step.lits (id : Nat) (c : Clause) (hints : List Nat) : Step := .add id (.ofClause c) (ofList hints)
def proof : List Step :=
  [.define 2 0 0, .define 3 0 1, .lits 4 [p 3, n 1] [2], .lits 5 [p 3] [4, 1, 3], .notRoot 6, .lits 7 [] [5, 6]]
#guard check 2 all F nodes 0 proof = some 3
#guard (Codes.ofClause [p 1, n 2]).lits = [p 1, n 2] && (defClause 2 1 [.lit (p 1), .free 2, .node 0]).lits = [p 4, n 1, n 3]
def flat (F : Cnf) (c : Clause) (hints : List Nat) : Bool := (Certify.follows (given F) (.empty 20) (.ofClause c) (ofList hints)).1
#guard flat [[p 1, p 2], [n 1, p 2]] [p 2] [1, 2]
#guard flat [[p 1, p 2, p 2]] [p 1, p 2] [1] && flat [[p 2, p 2], [n 2]] [] [1, 2] -- a literal twice
#guard !flat [[p 1, p 2], [n 1, p 2]] [p 2] [1] && !flat [[p 1, p 2]] [] [1] && !flat [[p 1]] [p 1] [] && !flat [[p 1]] [p 1] [2]
#guard check 2 all F nodes 0 proof.dropLast = none
#guard check 2 all F nodes 0 [] = none
#guard check 2 all F nodes 0 (.delete #[1] :: proof) = none
#guard check 2 all F nodes 0 (.define 2 0 2 :: (proof.drop 1)) = none -- no such arc
#guard check 2 all F nodes 0 (.define 2 1 0 :: (proof.drop 1)) = none -- no such node
#guard check 1 all F nodes 0 proof = none
/-- `1 2` alone has too few models of `1 ∨ 2`. -/
def small : List Node := [[[.lit (p 1), .lit (p 2)]]]
#guard reverse 2 all F small 0 = some 1
#guard check 2 all F small 0 [.define 2 0 0, .notRoot 3, .lits 4 [] [2, 3]] = none
#guard checkUnsat 1 [[p 1], [n 1]] [.lits 3 [] [1, 2]]
#guard !checkUnsat 1 [[p 1], [n 1]] []
#guard !checkUnsat 1 [[p 1], [n 1]] [.notRoot 3, .lits 4 [] [1, 2]]

/-- As the program does it: the pieces and the steps one at a time. -/
def sideBySide (ps : List Stream.Piece) (ss : List Step) : IO String := do
  let ps ← IO.mkRef ps
  let circ := ps.modifyGet fun ps => (ps.take 1, ps.drop 1)
  let src : Source (List Step) := ⟨ss, fun ss => return (ss.take 1, ss.drop 1)⟩
  let ⟨r, _⟩ ← Stream.checkedIO (fun _ => pure ()) 2 all all F none circ src
  return match r with | .ok x => s!"{x.count}" | .error e => e
/-- info: "3" -/
#guard_msgs in #eval sideBySide (pieces nodes 0) proof
/-- info: "step 2: the circuit has no node 3" -/
#guard_msgs in #eval sideBySide (pieces nodes 0) (.define 2 1 0 :: proof)
/-- info: "the circuit has no root" -/
#guard_msgs in #eval sideBySide (nodes.map (.node ∘ .ofNode)) proof
/-- info: "the proof does not end in the empty clause" -/
#guard_msgs in #eval sideBySide (pieces nodes 0) proof.dropLast
/-- info: "node 2 of the circuit is wrong: two parts of an AND share a variable" -/
#guard_msgs in #eval sideBySide (pieces [[[.lit (p 1), .free 1]]] 0) proof
/-- info: "step 4: hint 2 does not exist" -/
#guard_msgs in #eval sideBySide (pieces nodes 0) (proof.take 2 ++ .delete #[2] :: proof.drop 2)

/-! ### projection -/
#guard projCount 2 (only [1]) F = 2
#guard projCount 3 (only [2, 3]) [[p 1, p 2], [n 1, p 3]] = 3
#guard projCount 2 (only []) F = 1
#guard projCount 2 (only []) [[p 1], [n 1]] = 0
#guard minus [] [1, 2, 4, 5] [2, 3, 5] = [1, 4]
#guard joinVars (only [1]) [1, 3] [1, 2] = some [1, 2, 3]
#guard joinVars (only [1, 2]) [1, 3] [1, 2] = none
#guard checkNode (only [1]) #[] [[.lit (p 1), .free 2], [.lit (n 1), .lit (p 2)]] = some ([1, 2], 2)
#guard checkNode (only [2]) #[] [[.lit (p 1), .free 2], [.lit (n 1), .lit (p 2)]] = none -- 1 is not shown
#guard checkArc (only []) #[] [.lit (p 1), .lit (p 1)] = none -- shares a variable
-- the arcs differ in the projected-out variables
def wide : List Node := [[[.lit (p 1), .free 3], [.lit (n 1), .lit (p 2)]]]
#guard reverse 3 (only [1]) F wide 0 = some 2
#guard reverse 3 all F wide 0 = none
#guard reverse 2 (only [1]) F wide 0 = none -- there is no variable 3
def projProof : List Step := [.define 2 0 0, .define 3 0 1, .lits 4 [p 3] [2, 3], .notRoot 5, .lits 6 [] [4, 5]]
#guard check 2 (only [1]) F nodes 0 projProof = some 2
#guard check 2 all F nodes 0 projProof = none
#guard check 2 (only [2]) F nodes 0 projProof = none
-- `1` alone lacks the model where 1 is false
#guard reverse 2 (only [1]) F [[[.lit (p 1), .free 2]]] 0 = some 1
#guard check 2 (only [1]) F [[[.lit (p 1), .free 2]]] 0 [.define 2 0 0, .notRoot 3, .lits 4 [] [2, 3]] = none
#guard (check 2 (only []) F [[[.lit (p 1), .free 2]]] 0 [.define 2 0 0, .notRoot 3, .lits 4 [] [2, 3]]) = some 1

/-! ### packed lists -/
def fewBytes : Packed → Nat → Bool
  | .bytes b, k => b.size ≤ k + 4
  | .plain _, _ => false
def packs (l : List Nat) : Bool := (pack l).each (fun a x => x :: a) [] = l && fewBytes (pack l) l.length && (pack l).list = l
#guard packs [] && packs [0] && packs [1, 2, 3] && packs [5, 132, 133, 260, 100000] && packs (List.range 300)
#guard (pack [3, 3, 2]).list = [3, 3, 2] -- not ascending, kept as it is

/-! ### joining single variables -/
#guard runs [] [[5], [3], [1], [4, 6], [2], [7]] = [[1, 3, 5], [2, 4, 6], [7]]

/-! ### parsers -/
def good {α} : Parse α → Bool | .ok _ => true | .error _ => false
def cnfIs (r : Input) : Parse Input → Bool | .ok q => q = r | .error _ => false
#guard cnfIs ⟨2, [[p 1, n 2], [p 2]], none, none⟩ (parseCnf "c x\np cnf 2 2\n1 -2 0 2\n0\n")
#guard good (parseCnf "p cnf 1 1\n0\n") -- the empty clause
#guard !good (parseCnf "1 0\n")
#guard !good (parseCnf "p cnf 1 1\n2 0\n")
#guard !good (parseCnf "p cnf 1 2\n1 0\n")
#guard !good (parseCnf "p cnf 1 1\n1\n")
#guard !good (parseCnf "p cnf 1 1\nx 0\n")
#guard !good (parseCnf "")
#guard cnfIs ⟨3, [[p 1]], some [3, 1], none⟩ (parseCnf "c p show 3 1 0\np cnf 3 1\n1 0\n")
#guard cnfIs ⟨3, [[p 1]], some [], none⟩ (parseCnf "p cnf 3 1\n1 0\nc p show 0\n")

/-! ### weights -/
def weightIs (s : String) (z : Gauss) (d : Nat) : Bool := match weight s with | .ok x => x = (z, d) | .error _ => false
#guard weightIs "0.30 0" ⟨3, 0⟩ 10
#guard weightIs " -2/4 0 " ⟨-1, 0⟩ 2
#guard weightIs "+15e-1 0" ⟨3, 0⟩ 2
#guard weightIs "1.5E+2 0" ⟨150, 0⟩ 1
#guard weightIs "1/2 - 3i 0" ⟨1, -6⟩ 2
#guard weightIs "0 + -1/3i 0" ⟨0, -1⟩ 3
#guard weightIs "0 0" ⟨0, 0⟩ 1
#guard ["0.3", "0.3 1", "1 2 0", "1/0 0", "x 0", ".5 0", "1/2e3 0", "1+2 0", "1+i 0", "1 0 0", "1 00", "1e200000 0"].all fun s => !(weight s).isOk

/-- The count of the CNF with the weights in `s`: by the definition, and by the circuit. -/
def weighed (s : String) (ns : List Node) (root : Nat) : Option ((Gauss × Gauss) × Nat) :=
  match parseCnf s with
  | .error _ => none
  | .ok i => i.weights.bind fun w =>
    let P := inProj i.shown
    (streamed P P i.vars i.cnf (some (Arjun.inside P w.weights)) (pieces ns root)).toOption.map fun x =>
      ((projWeight i.vars P w.weights i.cnf, x.weight), w.total i.vars P)
#guard weighed "c p weight 1 0.3 0\nc p weight 2 2 0\nc p weight -2 1/2 0\np cnf 2 1\n1 2 0\n" nodes 0 = some ((⟨43, 0⟩, ⟨43, 0⟩), 20)
#guard weighed "c t wmc\np cnf 2 1\n1 2 0\n" nodes 0 = some ((⟨3, 0⟩, ⟨3, 0⟩), 1)
#guard weighed "c p show 1 0\nc p weight 1 0.3 0\nc p weight 2 5 0\np cnf 2 1\n1 2 0\n" nodes 0 = some ((⟨10, 0⟩, ⟨10, 0⟩), 10)
#guard weighed "p cnf 2 1\n1 2 0\n" nodes 0 = none
#guard !good (parseCnf "c p weight 3 0.3 0\np cnf 2 1\n1 2 0\n")
#guard !good (parseCnf "c p weight 1 0.3\np cnf 2 1\n1 2 0\n")
#guard (List.range 5).map (inProj (Input.shown ⟨3, [], some [3, 1], none⟩)) = [false, true, false, true, false]
#guard !good (parseCnf "p cnf 1 0\nc p show 1\n")
#guard !good (parseCnf "p cnf 1 0\nc p show 2 0\n")
#guard !good (parseCnf "p cnf 1 0\nc p show 0 1 0\n")
#guard !good (parseCnf "p cnf 1 0\nc p show -1 0\n")
#guard !good (parseCnf "p cnf 1 0\nc p show 1 0\nc p show 1 0\n")
#guard !good (parseCnf "p cnf 1 0\nc ind 1 0\n")

/-- The nodes of one block, the first is node 2, and the 4 bytes after it. -/
def block (k : Nat) (bs : List UInt8) : Parse (List Stream.Piece) := nodePieces ⟨(bs ++ [0, 0, 0, 0]).toArray⟩ 2 k
def nodesAre (nodes : List Node) : Parse (List Stream.Piece) → Bool
  | .ok ps => (ps.map fun | .node nd => nd.node | _ => []) = nodes
  | .error _ => false
-- 2 or 1 -> T ; -1 2 -> T, 3 and 2 units -4 free 3
#guard nodesAre [[[.lit (p 1)], [.lit (n 1), .lit (p 2)]], [[.node 0, .lit (n 4), .free 3]]]
  (block 2 [1, 2, 1, 2, 1, 2, 3, 0, 1, 12, 1, 2, 1, 9, 1, 3])
#guard !good (block 2 [1, 2, 1, 2, 0, 2, 3, 0, 1, 12, 1, 2, 1, 9, 1, 3]) -- an arc to false
#guard !good (block 2 [1, 2, 1, 2, 1, 2, 3, 0, 1, 12, 1, 3, 1, 9, 1, 3]) -- there is no node 1
#guard !good (block 2 [1, 2, 1, 2, 1, 2, 3, 0, 1, 2, 1, 2]) -- unknown kind
#guard !good (block 2 [1, 2, 1, 2, 1, 2, 3, 0, 1, 12, 1, 2, 1, 9, 1, 3, 0]) -- a byte too many
def deletions (bs : List UInt8) : Parse (List (Nat × Nat)) := do
  return (← deletePieces ⟨bs.toArray⟩).map fun | .delete i k => (i, k) | _ => (0, 0)
#guard (deletions [2, 3, 1, 1, 0]).toOption = some [(1, 2), (4, 1)] -- nodes 3 and 4, and 6
#guard !good (deletions [1, 1, 0]) && !good (deletions [2, 3, 1])

-- 2 clauses in the CNF, whose variables are 1 and 2
def steps (b : ByteArray) : Parse (List Step) := do
  let p ← openProof b b.size
  let (ss, a) ← p.read b p.start
  if a.i < b.size then .error tooEarly
  return ss.toList
def bin (bs : List UInt8) : Parse (List Step) := steps ⟨magic.data ++ bs.toArray⟩
def binProof : List UInt8 := [2, 2, 17, 0, 8, 4, 6, 2, 3, 5, 2, 3, 2, 3, 5, 0, 2, 4, 2]
def binProofIsRight : Parse (List Step) → Bool
  | .ok [.define 3 0 0, .add 4 c #[1, 2], .notRoot 5, .delete #[1, 2], .add 6 #[] #[4, 5]] => c.lits = [p 1, n 2]
  | _ => false
def shorter : Parse (List Step) → Bool
  | .ok steps => steps.length < 5
  | .error _ => true
#guard !good (steps "3 1 0 1 0".toUTF8) && !good (steps ⟨#[]⟩)
#guard binProofIsRight (bin binProof)
#guard (List.range (binProof.length - 1)).all fun k => shorter (bin (binProof.take (k + 1)))
-- nodes 4 and 3 are the variables 5 and 4; there is no node 1
def nodeLits : Parse (List Step) → Bool
  | .ok [.add 1 c #[]] => c.lits = [p 5, n 4]
  | _ => false
#guard nodeLits (bin [2, 0, 8, 33, 7, 0])
#guard !good (bin [2, 0, 9, 0])
#guard !good (bin [2, 0, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 1])

/-! ### Proofs of arjun: 1 2 are the inputs of the AND gate 3, which 4 negates -/

def arjunCnf : String := "p cnf 4 5\n-1 -2 3 0\n1 -3 0\n2 -3 0\n3 4 0\n1 -1 4 0\nc p show 1 2 0\n"
def arjun (cnf proof : String) : IO String := do
  let .ok inp := parseCnf cnf | return "bad cnf"
  match ← Arjun.preIO (fun _ _ => pure ()) inp.vars (inProj inp.shown) inp.cnf proof.toUTF8 with
  | .ok (pre, r, _) => return s!"{r.out.length} clauses, {r.defs.length} definitions" ++ (if pre.proj 3 then ", 3 added" else "")
  | .error e => return e
def arjunProof (defs last : String) : String := s!"arjun 1\no 0\n{defs}{last}"
def andDefs : String := "n 1 2 0\nd 3 5 0\nd 4 -3 0\n"
def backwards : String := "8 1 -3 0 1 4 0\n9 2 -3 0 2 4 0\n10 -1 -2 3 0 3 5 0\n"

/-- info: "0 clauses, 3 definitions" -/
#guard_msgs in #eval arjun arjunCnf (arjunProof andDefs (backwards ++ "i 5 10 8 9 7 0\n"))
/-- info: "output and definitions imply input: line 8: step 10: [-1 -2 3] does not follow from its hints: no conflict after the last hint" -/
#guard_msgs in #eval arjun arjunCnf (arjunProof andDefs "8 1 -3 0 1 4 0\n9 2 -3 0 2 4 0\n10 -1 -2 3 0 3 0\ni 5 10 8 9 7 0\n")
/-- info: "output and definitions imply input: line 6: a step or 'i', the clauses of the input, expected, not the end" -/
#guard_msgs in #eval arjun arjunCnf (arjunProof andDefs "")
/-- info: "output and definitions imply input: line 9: clause 4 of the input: clause 6 has a literal that is not in it" -/
#guard_msgs in #eval arjun arjunCnf (arjunProof andDefs (backwards ++ "i 5 10 8 9 6 0\n"))
/-- info: "output and definitions imply input: line 9: clause 1 of the input is not a tautology" -/
#guard_msgs in #eval arjun arjunCnf (arjunProof andDefs (backwards ++ "i 5 0 8 9 7 0\n"))
/-- info: "definitions: after line 2: definition 2: variable 2 is in the projection" -/
#guard_msgs in #eval arjun arjunCnf (arjunProof "n 1 2 0\nd 2 5 0\n" "i 0\n")
/-- info: "definitions: after line 2: definition 3: variable 3 is in the output, or was used or defined before" -/
#guard_msgs in #eval arjun arjunCnf (arjunProof "n 1 2 0\nd 4 3 0\nd 3 5 0\n" "i 0\n")
/-- info: "definitions: after line 2: definition 1: variable 3 is defined by 3, which is itself or not there" -/
#guard_msgs in #eval arjun arjunCnf (arjunProof "d 3 -3 0\n" "i 0\n")
/-- info: "input implies output: line 2: step 6: [1] does not follow from its hints: hint 4, [3 4], is not a unit: [3 4] is left" -/
#guard_msgs in #eval arjun arjunCnf "arjun 1\n6 1 0 4 0\no 1 6\ni 0\n"

/-! Changes of the projection: 3 is the AND of 1 and 2, 4 and 5 are equal and free -/

def indepCnf : String := "p cnf 5 5\n-1 -2 3 0\n1 -3 0\n2 -3 0\n4 -5 0\n-4 5 0\nc p show 1 2 3 4 0\n"
def indep (proof : String) : IO String := do
  let .ok inp := parseCnf indepCnf | return "bad cnf"
  match ← Arjun.certifiedIO (fun _ _ => pure ()) inp.vars (inProj inp.shown) inp.cnf proof.toUTF8 with
  | .ok r => return s!"2^{r.free}, {r.main.out.length} clauses, on {((List.range inp.vars).filter fun v => r.after.now (v + 1)).map (· + 1)}"
  | .error e => return e
/-- 3 is dropped. The copy of 3 is 9, that of 4 is 10 -/
def dropAnd (ids : String) : String := s!"arjun 1\nq 3 1 2 4\n11 -3 9 0 2 3 6 0\n12 3 -9 0 7 8 1 0\ne {ids}\n"
def dropFree (line : String) : String := s!"{line}\ne 2 5 4\n"
def sameOut : String := "o 5 1 2 3 4 5\ni 5 1 2 3 4 5\n"
def addAnd : String := "q 3 1 2 3\n11 -3 9 0 2 3 6 0\n12 3 -9 0 7 8 1 0\ne 2 11 12\n"

/-- info: "2^0, 5 clauses, on [1, 2, 4]" -/
#guard_msgs in #eval indep (dropAnd "2 11 12" ++ sameOut)
/-- info: "2^1, 5 clauses, on [1, 2]" -/
#guard_msgs in #eval indep (dropAnd "2 11 12" ++ dropFree "f 4 5 0" ++ sameOut)
/-- info: "2^1, 5 clauses, on [1, 2, 3]" -/
#guard_msgs in #eval indep (dropAnd "2 11 12" ++ dropFree "f 4 5 0" ++ sameOut ++ addAnd)
/-- info: "change of the projection: line 5: there are only 1 numbers, there is none for that variable 3 is determined by the others" -/
#guard_msgs in #eval indep (dropAnd "1 11" ++ sameOut)
/-- info: "change of the projection: line 5: that variable 3 is determined by the others: clause 12 has a literal that is not in it" -/
#guard_msgs in #eval indep (dropAnd "2 12 11" ++ sameOut)
/-- info: "change of the projection: line 3: there are only 0 numbers, there is none for that variable 3 is determined by the others" -/
#guard_msgs in #eval indep ("arjun 1\nq 2 1 2\ne 0\n" ++ sameOut)
/-- info: "change of the projection: line 2: variable 5 is new, but 2 is gone: one line can only add or only drop" -/
#guard_msgs in #eval indep ("arjun 1\nq 2 1 5\ne 0\n" ++ sameOut)
/-- info: "change of the projection: line 2: there is no variable 6" -/
#guard_msgs in #eval indep ("arjun 1\nq 2 1 6\ne 0\n" ++ sameOut)
/-- info: "free variables: before line 3: variable 4 is in the projection, but not the first on its line" -/
#guard_msgs in #eval indep ("arjun 1\n" ++ dropFree "f 5 4 0" ++ sameOut)
/-- info: "free variables: line 3: variable 5 is there twice" -/
#guard_msgs in #eval indep ("arjun 1\nf 4 5 0\nf 5 0\ne 0\n" ++ sameOut)
/-- info: "free variables: line 3: flipped clause 1: clause 5 has a literal that is not in it" -/
#guard_msgs in #eval indep ("arjun 1\nf 4 0\ne 2 5 4\n" ++ sameOut)
/-- info: "free variables: line 3: flipped clause 1: clause 2 has a literal that is not in it" -/
#guard_msgs in #eval indep ("arjun 1\nf 1 0\ne 2 2 1\n" ++ sameOut)
/-- info: "line 4: there is something after the end of the proof" -/
#guard_msgs in #eval indep ("arjun 1\n" ++ sameOut ++ "o 0\n")

/-! An extension in a proof for a circuit: 3 has to stay in the output -/

def extCnf : String := "p cnf 3 3\n-1 -2 3 0\n1 -3 0\n2 -3 0\nc p show 1 2 0\n"
def extended (q : String) : String := s!"arjun 1\no 3 1 2 3\ni 3 1 2 3\n{q}\n7 -3 7 0 2 3 4 0\n8 3 -7 0 5 6 1 0\ne 2 7 8\n"
/-- info: "3 clauses, 0 definitions, 3 added" -/
#guard_msgs in #eval arjun extCnf (extended "q 3 1 2 3")
/-- info: "extension of the projection: line 4: variable 2 is gone" -/
#guard_msgs in #eval arjun extCnf (extended "q 2 1 3")
/-- info: "extension of the projection: line 10: a variable has a definition: 3 := [5]" -/
#guard_msgs in #eval arjun arjunCnf (arjunProof andDefs (backwards ++ "i 5 10 8 9 7 0\nq 3 1 2 3\ne 0\n"))

end Certify.Test

/-- info: 'Certify.checkCount_sound' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.checkCount_sound
/-- info: 'Certify.checkProjCount_sound' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.checkProjCount_sound
/-- info: 'Certify.Checked.sound' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Checked.sound
/-- info: 'Certify.Arjun.preprocessed' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.preprocessed
/-- info: 'Certify.Arjun.Preprocessed.projCount_eq' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.Preprocessed.projCount_eq
/-- info: 'Certify.Arjun.compiled' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.compiled
/-- info: 'Certify.Arjun.compiledIO' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.compiledIO
/-- info: 'Certify.Arjun.Certified.count' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.Certified.count
/-- info: 'Certify.Arjun.certifiedIO' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.certifiedIO
-- a partial function hides what is below it
/-- info: 'Certify.Stream.Goes.feed' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Stream.Goes.feed
/-- info: 'Certify.Stream.Goes.steps' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Stream.Goes.steps
/-- info: 'Certify.Stream.Goes.last' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Stream.Goes.last
/-- info: 'Certify.Stream.Rests.feed' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Stream.Rests.feed
/-- info: 'Certify.Stream.Rests.last' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Stream.Rests.last
/-- info: 'Certify.Stream.reverseIO' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Stream.reverseIO
/-- info: 'Certify.Arjun.Compiled.weight' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.Compiled.weight
/-- info: 'Certify.Arjun.change_ok' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.change_ok
/-- info: 'Certify.Arjun.free_ok' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.free_ok
/-- info: 'Certify.Arjun.Det.projCount_eq' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.Det.projCount_eq
/-- info: 'Certify.Arjun.preIO' depends on axioms: [propext, Quot.sound] -/
#guard_msgs in #print axioms Certify.Arjun.preIO
