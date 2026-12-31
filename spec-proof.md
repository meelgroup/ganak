# Proof format

What `ganak --certify` writes: a proof that a circuit
([spec-bdnnf.md](spec-bdnnf.md)) has every model of a CNF. `bdnnf dump-proof` prints it
as text. The steps are those of
[LRAT](https://www.cs.utexas.edu/~marijn/publications/lrat.pdf).

A proof derives clauses, one per step, until the empty one. Clause IDs: the CNF's clauses are
1..m in the order of the file, then the steps, growing. Variables: 1..n are the CNF's, node i of
the circuit (numbered from 2, as in `bdnnf dump`) is n + i - 1.

## Steps

| Text | Binary | Clause |
|---|---|---|
| `ID LITS 0 HINTS 0` | `4 * number of LITS`, LITS, IDs | LITS, by unit propagation over the clauses in HINTS, in that order |
| `ID n NODE ARC 0` | `4 * NODE + 1`, ARC | the node, or not its arc: `NODE or not l1 or not l2 ...` over the arc's children and those of its literals that are on the projection. Arcs are numbered from 0, an AND node has only arc 0 |
| `ID r 0` | `2` | the root is false |
| `ID d IDS 0` | `3`, IDs | none, the clauses are deleted. ID is the last one used |

Once the proof is complete, `ganak --certify` drops the steps and circuit nodes that nothing needs, and deletes each clause
that is not one of the CNF right after the last step that uses it (but nothing after the last step), so that a checker
keeps only the clauses still in use. With `--certifytrim 0` it does not, and `bdnnf trim` does it later. A proof
belongs to its own circuit only: dropping nodes changes their numbers.

An always true circuit (root `T`) needs no steps, an always false one (`F`) no `n` or `r`.

## Binary form

The 8 bytes `GNKPROOF`, n, m, then the steps up to the end of the file. All numbers are varints
as in BDNNF: 7 bits per byte, low bits first, the high bit set if more bytes follow.

- The ID of a step is not stored, it is one more than the last.
- NODE is the difference to the node mentioned last (at first 0), zigzag: d >= 0 is 2d, d < 0 is
  -2d - 1. Nodes in LITS count as mentioned.
- LITS: sorted, the CNF's variables first. A variable is 4 times its difference to the variable before it
  in this step (at first 0), a node is `4 * NODE + 1`. Plus 2 if negated.
- IDs: how many, then for each a clause c of the CNF as `2c + 1`, any other as
  `2 * (ID of this step - c)`; in a deletion, of the next step.
