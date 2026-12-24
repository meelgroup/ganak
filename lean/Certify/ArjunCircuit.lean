-- SPDX-License-Identifier: MIT

/-
A circuit of `ganak --compile` that was made from the output of Arjun. The main theorem `compiled`: the circuit has
the projected models of the input, and its definitions make each model of it one of the input.
-/
import Certify.Arjun
import Certify.Parse
import Certify.Progress

namespace Certify
namespace Arjun

/-- What there is to know about a circuit with the definitions `ds`, and `c`, its count. -/
structure Compiled (n : Nat) (P : Nat → Bool) (F : Cnf) (nodes : Array Node) (root : Nat) (ds : List Def) (c : Nat) : Prop where
  count : projCount n P F = c
  equiv : ∀ σ, projSem P nodes.data root σ = existsOver (((List.range n).map (· + 1)).filter (!P ·)) F.eval σ
  /-- A model of the circuit is one of the input once the defined variables have the values of their definitions. -/
  defs : ∀ σ, sem nodes.data root σ = true → ∃ τ, F.eval τ = true ∧ (∀ d ∈ ds, d.holds τ) ∧
    ∀ v, v ≤ n → (P v = true ∨ v = 0 ∨ ∀ l, Def.var v l ∉ ds) → τ v = σ v
  bwd : ∀ τ, sem nodes.data root τ = true → (∀ d ∈ ds, d.holds τ) → F.eval τ = true

theorem check_implies {n P F nodes root proof c} (h : check n P F nodes root proof = some c) (σ : Assign)
    (e : sem nodes.data root σ = true) : F.eval σ = true := by
  unfold check at h
  split at h
  · cases h
  · rename_i hrev; exact checkReverse_implies hrev σ e

theorem compiled {n P F G nodes root proof ds c} (h : Preprocessed n P F G ds)
    (k : check n P G nodes root proof = some c) : Compiled n P F nodes root ds c where
  count := by rw [h.projCount_eq]; exact check_sound k
  equiv := fun σ => by rw [check_equiv k σ, h.exists_eq]
  defs := fun σ e => by
    obtain ⟨τ, g, d, a⟩ := h.defs σ (check_implies k σ e)
    exact ⟨τ, h.bwd τ g d, d, a⟩
  bwd := fun τ e => h.bwd τ (check_implies k τ e)

/-! ### The definitions of the circuit: they have to be those of the proof, with the new variables first -/

def Def.isNode : Def → Bool
  | .node .. => true
  | .var .. => false

/-- The first place where two lists differ. A tail call, unlike `=`. -/
def differ : Nat → List Def → List Def → Option Nat
  | _, [], [] => none
  | k, a :: as, b :: bs => if a = b then differ (k + 1) as bs else some k
  | k, _, _ => some k

theorem differ_ok : ∀ {k : Nat} {as bs : List Def}, differ k as bs = none → as = bs
  | _, [], [], _ => rfl
  | _, [], _ :: _, h => by cases h
  | _, _ :: _, [], h => by cases h
  | k, a :: as, b :: bs, h => by
    unfold differ at h
    split at h
    · rename_i e; rw [e, differ_ok h]
    · cases h

def nodesFirst (ds : List Def) : List Def := ds.filter (·.isNode) ++ ds.filter (!·.isNode)

theorem mem_nodesFirst {ds : List Def} {d : Def} : d ∈ nodesFirst ds ↔ d ∈ ds := by
  unfold nodesFirst
  rw [List.mem_append, List.mem_filter, List.mem_filter]
  constructor
  · rintro (h | h) <;> exact h.1
  · intro h
    cases e : d.isNode
    · exact .inr ⟨h, rfl⟩
    · exact .inl ⟨h, rfl⟩

theorem Compiled.mono {n P F nodes root ds ds' c} (h : Compiled n P F nodes root ds c)
    (e : ∀ d, d ∈ ds' ↔ d ∈ ds) : Compiled n P F nodes root ds' c where
  count := h.count
  equiv := h.equiv
  defs := fun σ s => by
    obtain ⟨τ, f, d, a⟩ := h.defs σ s
    refine ⟨τ, f, fun x m => d x ((e x).mp m), fun v hv hp => a v hv ?_⟩
    exact hp.imp id (Or.imp id fun k l m => k l ((e _).mpr m))
  bwd := fun τ s d => h.bwd τ s fun x m => d x ((e x).mpr m)

/-- The block of definitions, `spec-bdnnf.md`, of a circuit with `n` variables. `n + 1` is true, then the AND nodes. -/
def readCircuitDefs (b : ByteArray) (n i : Nat) : Parse (List Def) := do
  let ref := fun (r : Nat) =>
    let k := r / 2
    (⟨if k = 0 then n + 1 else if k ≤ n then k else k + 1, r % 2 = 0⟩ : Lit)
  let (k, j) ← number b i
  let mut i := j
  let mut ds : Array Def := #[.node (n + 1) []]
  for x in [0:k] do
    let (l, j) ← number b i
    let (r, j) ← number b j
    i := j
    ds := ds.push (.node (n + 2 + x) [ref l, ref r])
  let (k, j) ← number b i
  i := j
  for _ in [0:k] do
    let (v, j) ← number b i
    let (r, j) ← number b j
    i := j
    ds := ds.push (.var v (ref r))
  return ds.toList

def Def.show : Def → String
  | .node v ls => s!"{v} := AND {showLits ls}"
  | .var v l => s!"{v} := {showLits [l]}"

/-- Are the definitions of the circuit those of the proof? Else where they differ. -/
def sameDefs (ds cs : List Def) : Option String :=
  (differ 0 (nodesFirst ds) cs).map fun k =>
    s!"definition {k + 1} of the circuit is {what k cs}, but in the proof of arjun it is {what k (nodesFirst ds)}"
where
  what (k : Nat) (l : List Def) : String := ((l.get? k).map Def.show).getD "nothing"

theorem sameDefs_ok {ds cs : List Def} (h : sameDefs ds cs = none) (d : Def) : d ∈ cs ↔ d ∈ ds := by
  unfold sameDefs at h
  rw [← differ_ok (Option.map_eq_none'.mp h)]
  exact mem_nodesFirst

/-- What the circuit was made from: the output of Arjun, or the CNF itself. -/
structure Pre (n : Nat) (P : Nat → Bool) (F : Cnf) where
  out : Cnf
  defs : List Def
  ok : Preprocessed n P F out defs

def Pre.self {n P F} (h : inRange n F = true) : Pre n P F where
  out := F
  defs := []
  ok := {
    fwd := fun _ e => e
    bwd := fun _ e _ => e
    defs := fun σ e => ⟨σ, e, fun _ m => absurd m (List.not_mem_nil _), fun _ _ _ => rfl⟩
    range := h }

/-- As `checkIO`, for the CNF that Arjun got. `cs`: the definitions of the circuit. -/
def compiledIO {At : Type} {n P F} (tell : String → Nat → Nat → IO Unit) (pre : Pre n P F) (cs : List Def) (nodes : Array Node)
    (root : Nat) (src : Source At) : IO { r : Except String Nat // ∀ c, r = .ok c → Compiled n P F nodes root cs c } := do
  match h : sameDefs pre.defs cs with
  | some e => return ⟨.error e, fun _ e => nomatch e⟩
  | none =>
    let ⟨r, k⟩ ← checkIO tell n P pre.out nodes root src
    return ⟨r, fun c e => let ⟨_, hc⟩ := k c e; (compiled pre.ok hc).mono (sameDefs_ok h)⟩

/-- For a circuit that is just "false". -/
def compiledUnsatIO {At : Type} {n P F} (pre : Pre n P F) (src : Source At) :
    IO { e : Option String // e = none → projCount n P F = 0 } := do
  let ⟨e, k⟩ ← unsatIO n pre.out src
  return ⟨e, fun h => by rw [pre.ok.projCount_eq]; exact k h P⟩

end Arjun
end Certify
