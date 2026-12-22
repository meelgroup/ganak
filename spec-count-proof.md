# Count proof format

What `ganak --certify P in.cnf` writes when it counts without a circuit. A checker in Lean
(`certify --count in.cnf P`) prints the count it proves. Only the count is certified.

Text, tokens separated by white space. A *form* is `FLIP v1 v2 .. 0`: true if an odd number of its
variables is true, the other way round if FLIP is 1. A *constraint* is `N` and then N forms: at least
one of them is true. So a literal v is `0 v 0`, -v is `1 v 0`, and a parity equation is one form.

`count 1` comes first, then the constraints that replace the CNF. Constraints are numbered from 1: the clauses in
the order of the file, then each `a`.

| Line | Meaning |
|---|---|
| `a CONSTRAINT SCOPE 0 HINTS 0` | follows from earlier constraints. Set the variables in SCOPE in order, first true, then false; each time all are set and the constraint is false, the next number in HINTS is an earlier constraint that is false too |
| `k NUMBERS 0` | once, the new constraints |
| `d N M` | clause N is not kept: kept constraint M is false whenever N is; M = 0 if N is always true |

Then the tree, each rule before its subtrees. Variables V (at first 1..n), constraints R (at first those of
`k`, in order), numbered from 0:

| Line | Meaning | Subtrees |
|---|---|---|
| `t` | R is empty: 2^(size of V) | |
| `f` | R has the constraint with no form: 0 | |
| `e X I` | constraint I is a single form g with X in it: remove X from V and I from R, replace each form f with X by "f xor g, flipped", then normalize | 1 |
| `s FORM` | [FORM] in front of R, plus [flipped FORM] in front of R | 2 |
| `m I` | without constraint I, minus: without I, and in front of it, in order, [flipped f] for each form f of I | 2 |
| `p VARS 0` | the constraints that have only VARS, over these; times the others, over the other variables | 2 |

To normalize a constraint: go through its forms, drop those that are always false or already there; if one is
always true or the flip of an earlier one, drop the constraint. The variables in a form are ascending.
