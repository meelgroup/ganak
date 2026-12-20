# Counting label sets

A positive row can require at least one selected label while allowing
additional labels. Replacing such a row by an exactly-one variable without
a proof changes the count.

`decode.hpp` recovers a consistent signed orientation and checks incidence
before counting. One representation consists of aligned layers of a common
conflict graph. Each row selects a subset that must intersect its eligible
labels. Adjacent rows select disjoint sets. Another representation uses
verified capacity bounds and reconstructs cells and label conflicts. Unit
requirements can restrict the eligible labels of proved singletons.

For q labels, a clique of q nonempty pairwise disjoint sets assigns one
distinct label to each row. This supplies an anchor for the global label
permutation. A related proof sums the lower bounds from positive scopes
and the upper bounds from at-most-one cliques. If both families have
balanced incidence and the sums coincide, every bound is tight. The
decoder checks the actual constraints before it removes redundant choices.

`anchor.hpp` propagates exclusions from the anchor and separates the
remaining components. An unresolved row retains the multiplicity of
allowed nonempty subsets. Restrictions on the names of the labels are
carried to the final permutation count.

For two certified transverse clique partitions, `transfer.hpp` can instead
count decompositions into matchings. The method verifies the additional
conflicts and the symmetry of the compressed states. It admits orders
through nine and at most three compatible groups of degree at most four.
An unsupported transfer can fall back to the anchor method.

Both routes pass their remaining label restrictions to
`permutations.hpp`. The transfer method checks that all restricted cells
are mutually adjacent, so they occupy distinct slots. Every complete
assignment uses all q labels. Its q! renamings therefore form one orbit.
The same permutation count used for the anchor prices this orbit, including
the multiplicity of unrestricted labels.

This path applies to ordinary unweighted inputs with at most 4,096
variables, 100,000 clauses, 256 rows in the decoded problem and 64 labels.
`--relationwork` defaults to 400 million units across the raw and inlined
encodings. Set it to zero to disable the path, including its use on
independent components. `tests/relations.cpp` checks relabeling, mutations,
small exhaustive counts and the boundary of the work allowance.
