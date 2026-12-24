# Count proof format

What `ganak --certify P in.cnf` writes when it counts without a circuit. A checker in Lean
(`certify --count in.cnf P`) prints the count it proves. Only the count is certified.

Text, tokens separated by white space. A *form* is `FLIP v1 v2 .. 0`: true if an odd number of its
variables is true, the other way round if FLIP is 1. A *constraint* is `N` and then N forms: at least
one of them is true. So a literal v is `0 v 0`, -v is `1 v 0`, and a parity equation is one form.

`count 1` comes first. Then come solutions, `M X1 X2 .. 0`: these variables are true, the others false. Each counts 1, and adds
a clause at the end of the CNF: a shown variable (ascending) has another value. If the rest then proves that the CNF has no
solution left, the projection need not be removed.

If the CNF is projected, then come steps that turn it into a CNF over the same variables whose
plain model count is the projected one. Clauses are numbered from 1, in the order of the file, then the new ones.
Variables that are not in `c p show` are hidden until a `V` shows them.

| Line | Meaning |
|---|---|
| `R I J X` | new clause: I without X, then the literals of J that are not in it, without -X |
| `B LITERALS 0 HINTS 0` | new clause. Its first literal p is on a hidden variable. With every clause that has -p, the last one first, it clashes on another variable, or the next number in HINTS is a clause with only literals of the two, none on p's variable |
| `X I P HINTS 0` | delete clause I, which has the literal P, for the same reason |
| `V X HELP 0` | show X. Of the clauses with X, and those in HELP, take those whose other variables are shown, without X: they have no solution, which the checker finds by unit propagation and splitting. So X has at most one value |

At the end no variable is hidden. The clauses that are left, in this order, are the CNF for all that follows.

Then the constraints that replace the CNF. Constraints are numbered from 1: the clauses, then each `a`.

| Line | Meaning |
|---|---|
| `a CONSTRAINT SCOPE 0 HINTS 0` | follows from earlier constraints. Set the variables in SCOPE in order, first true, then false; each time all are set and the constraint is false, the next number in HINTS is an earlier constraint that is false too |
| `k NUMBERS 0` | once, the new constraints |
| `d N M` | clause N is not kept: kept constraint M is false whenever N is; M = 0 if N is always true |

Then the lemmas, numbered from 0: `l SIZE N CONSTRAINTS` and a tree say how many solutions the N constraints have over
the variables 1..SIZE. A tree can use the lemmas before it.

Then the tree, each rule before its subtrees. Variables V (at first 1..n), constraints R (at first those of
`k`, in order), numbered from 0:

| Line | Meaning | Subtrees |
|---|---|---|
| `t` | R is empty: 2^(size of V) | |
| `f` | R has the constraint with no form: 0 | |
| `s FORM` | [FORM] in front of R, plus [flipped FORM] in front of R | 2 |
| `E X I X I .. 0` | each constraint I is a single form g with X in it, and with no other X of this line: remove the X from V and the I from R, replace each form f with X by "f xor g, flipped", then normalize | 1 |
| `U` | all units, until there is none left: while a constraint is a single form with one variable, put its value in everywhere, normalize, remove the variable. The order stays. If a constraint becomes false, V stays and the new R is just the constraint with no form | 1 |
| `m I` | without constraint I, minus: without I, and in front of it, in order, [flipped f] for each form f of I | 2 |
| `p VARS 0` | the constraints that have only VARS, over these; times the others, over the other variables | 2 |
| `z N STEPS` | no solution: N steps `LITERALS 0 K HINTS` (K hints), each a clause that follows by unit propagation from the constraints or steps in HINTS, in order; the last one is empty. Constraints with an equation of several variables cannot be used. Steps are numbered on from R. Two other kinds of steps are about equations, which are numbered on their own, from 0: `x LITERALS 0 K HINTS`, an odd number of the literals is true, by a truth table over the clauses in HINTS (at most 16 variables), and `s LITERALS 0 K EQUATIONS`, a clause: the sum of the equations says that an odd number of its literals is true | |
| `c J LITERALS 0` | lemma J, whose variable i becomes the i-th literal, gives exactly V and R (the order does not matter) | |
| `b K X1 X2 .. 0` | sum the variables out of tables in this order; the other variables have no constraint. A new table has at most 20 variables. If K >= 3, first, for each constraint of R in order: while it has more than K forms, replace its first K-1 by one new variable, true exactly if one of them is, in front of the rest. New variables are numbered on from the largest in V | |
| `y X1 X2 .. 0` | set the variables in this order, all partial assignments at once, and merge those that leave the same: the same satisfied constraints among those with set and unset variables, and the same parities in their equations. The other variables have no constraint | |
| `D N I1 .. IN` | the N constraints I1 .. are domains: clauses without negations, any two of whose variables exclude each other. Together they have each variable once. All other constraints are "not both" of two variables. The checker counts by a search | |
| `K N I1 .. IN` | the same, where the domains are the vertices of a graph, all with the same number of variables: the i-th variable of each is the i-th color. Two vertices exclude either no pair, or the pairs with the same color. The checker colors them in this order and keeps the colors of those that still have uncolored neighbors, renamed by first occurrence | |
| `i N BLOCKS` | N blocks `X1 X2 .. 0` of variables, each in a good order for a sweep. The clauses that are inside no block are shared: inclusion-exclusion over them. Variables in no block have no constraint. Clauses only | |
| `v INNER 0 STEPS 0` | go through all values of the inputs, those in INNER (at most 26) in parallel. STEPS, in order: `1 X`, the next input; `2 X FLIP N CUBES K HELP`, a gate: X = FLIP xor the OR of N cubes, each the AND of forms (written like a constraint), equivalent to the K constraints HELP by a truth table (at most 16 variables) or as an OR or AND of any width; `3 I`, test constraint I now. Constraints in no step are tested at the end. All variables of V must be an input or a gate | |
| `J SHARED BITS N K1 O1 .. KN ON INNER 0 STEPS 0` | the same circuit, counted with decision diagrams. INNER has all inputs, in the order of the diagrams, and STEPS only gates and tests, as for `v`. There are N groups of tests: the first has the last K1 tests, and so on. The first SHARED inputs may be in all groups. After them each group has its own inputs, O1 for the first, that no other group needs, so the counts over them are multiplied. BITS: size of the checker's tables, only for speed | |
| `g X1 X2 .. 0` | remove the variables in this order, each with the constraints that then have it: those must give it exactly one value, whatever their other variables are. Checked by a truth table (at most 16 other variables), or as an OR or AND of any width | 1 |
| `u X N HELP K CONSTRAINTS` | remove X and the constraints with it, put the K given ones in front. Where the N constraints HELP (numbered after the removal) are true, X has exactly one value if the new ones are true, and none otherwise. At most 16 other variables | 1 |
| `w M OUT N HELP K CONSTRAINTS` | replace the M constraints OUT (ascending) by the K given ones, in front; equivalent where HELP is true, as for `u` | 1 |
| `A N DEFS` | N new variables. DEF is `X K FORMS`: X is not in V, and true exactly if all K forms, over V, are. In front of R, for each in turn: the constraint "X, or not one of the forms", then "not X, or f" for each form f | 1 |
| `x N CLIQUES` | pigeonhole: CLIQUE is `W L F M ROWS H EXCL`. ROW: `I C1 .. Ck 0`, constraint I and the column, 1..W, of each of its k forms. EXCL has H numbers: for each row, each form in it, and each form of the same column in the rows before (the closest row first, each row in order), a constraint of R by which both cannot be true. If W < M there is no solution: the new constraint is the empty one. Otherwise W = M, and the new ones are: for each of the last L rows, the last one first, and each two of its forms f, g in different columns, in order, [flipped f, flipped g]; and if F is 1, for each column from W to 1, its forms, those of the last row first. In front of R go the new constraints of the last clique, then of the one before it, .. | 1 |
| `j N TWINS` | equal forms. TWIN is `A B I J P H HINTS`, forms A and B: constraint I has B, and A excludes its other forms; constraint J has A, and B excludes its other forms. HINTS has H numbers: for each of these other forms, those of I first, a constraint by which it and A (for J: B) cannot be true. This gives the equation "A xor B, flipped", and if P > 0, to that is added the one of twin P (from 1, an earlier one). All equations go in front of R, in order | 1 |
| `o I N SYMS FORM M CASES` | symmetric cases. SYM: `K` and then K times `V L`, variable V becomes literal L; it has to map V and R to themselves. The first case is that FORM is true. CASE: `FORM B S EXCL`: symmetry S (from 0) maps the case B before the last one to this case; EXCL has one number for each earlier case, the last one first: a constraint of R by which both cannot be true. Constraint I-1 says that one of them is true. The count is M+1 times that with [FORM] in front of R | 1 |
| `o 0 ..` | the same, without a constraint I: plus the count where none is true, with [flipped form] for each case in front of R | 2 |
| `n K I1 .. IK` | the count is 0 because it already is with only these K constraints, in this order | 1 |
| `h M FORMS SYMS` | M interchangeable forms: SYM i (M-1 of them) swaps form i and i+1. Subtree t = 0..M: the first t are true, the others false, in front of R; it counts binomial(M, t) times | M+1 |

To normalize a constraint: go through its forms, drop those that are always false or already there; if one is
always true or the flip of an earlier one, drop the constraint. The variables in a form are ascending.
