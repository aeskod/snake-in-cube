# How the exhaustive upper bound works

The upper bound is a computer-assisted proof. The calculation starts with two files,
[snake.c](snake.c) and [weights.h](weights.h). It regenerates the local configurations
and every index used for pruning. It reads no saved layouts, solver output, or witness.

## 1. Encode the eight octants

Split the grid after coordinate 2 on each axis. In each 3 × 3 × 3 octant, count
coordinates from its outer corner toward the center of the large cube. Thus each
coordinate is 0, 1 or 2 and the local bit index is x + 3y + 9z. The three bits of
the octant index indicate whether global x, y or z equals 5 minus the local
coordinate. Neighbors across a cut differ in one bit of the octant index.

On each inward face record a 9-bit occupancy mask A and a mask C of occupied
cells that use an edge across that face. Number bits by u + 3v with the two
remaining axes in their original order. The face label is 512A + C. Across an
interface the two octants have the same local coordinates along the face. An
edge is mandatory at *every* overlap. Therefore the exact matching rule is

    C = C' = A & A'.

This enforces induced adjacency across octants. Inside one octant all adjacencies
are already determined by its occupancy mask.

## 2. Account for the available cost

Each label has an integer weight w. The header stores the nondefault weights
up to transposition. Unlisted labels have weight W. The values were selected
using linear optimization, but validity follows from the checks below and does
not depend on the optimizer or on optimality of the weights.

    S = 10,000,000     B = 146,057,865     E = 2,432,391     W = 7,500,000

For an octant with k occupied cells and e endpoints of the full path, define its
cost r. For each interface between two octants define its cost j.

    r = B - k S + e E - w₁ - w₂ - w₃
    j = w + w'

In a path on T vertices every weight cancels once. Exactly two endpoints contribute
E, so the sum of all eight octant costs and twelve interface costs is fixed.

    L = 8B + 2E - T S = 23,327,702  for T = 115.

The program verifies the following facts before the global search.

1. The function check_weights verifies the weight range, symmetry under
   transposition and j ≥ 0 for each of the 512² possible occupancy pairs, using
   the matching rule above.
2. For k below ceil((B − 3W − L) / S), even B − kS − 3W exceeds L.
   In particular, k ≤ 10 is impossible at T = 115. These octants also have
   positive cost. The cutoff is recomputed for T = 114.
3. For every remaining locally admissible configuration, record checks
   r ≥ 0 **before** discarding configurations with r > L. Any violation aborts
   the program. Only this verified nonnegativity justifies pruning by L.

## 3. Generate all necessary octants

- **grow** branches on including each of the 27 cells. Skip only branches that
  cannot reach the size cutoff or would create degree greater than two. The
  bitsets one and two mark sites with at least one and at least two selected neighbors.
- **finish** starts a flood from all selected vertices with local degree below
  two. A component missed by the flood would be a cycle, which a path cannot
  contain. A cell away from the three inward faces has no neighbors outside the
  octant, so its degree must already be one or two.
- **attach** tries all subsets of available outward directions at every
  unsaturated face cell. With local degree d, the number of outward edges must
  be 2 − d or 1 − d. The second choice accounts for an endpoint. At most two
  endpoints are allowed. Two adjacent crossings on the same face would force
  an occupied square and hence a cycle. All other retained choices reach record.

A real path restricted to one octant satisfies every test above. Disconnected
local forests are allowed. Reflections of the large cube and permutations of
its axes preserve costs. A permutation may transpose face coordinates, which is
why the transpose check is needed.

## 4. Choose a first half without losing solutions

Take the two halves normal to z. Their internal costs sum to at most L, because
the four interfaces between them have nonnegative cost. By reflection, choose
the front half with internal cost at most L/2. Within it choose, by reflection
in y, an x-parallel row of cost at most L/4. This row includes the two octants
and their common interface. Reflect x to put its cheaper octant first.
Its cost is at most L/8.

    p — q
    |   |
    r — s

The function search tests every eligible p and every compatible q under these
bounds. Equal costs are allowed. If the row cost is h, consider the cost of r
including its interface to p, and that of s including its interface to q.
Their sum is at most L/2 − h, so the smaller is at most (L/2 − h)/2. The
function third tries both orders of the first row, allowing either extension
to be the cheaper one. The function close_front checks both interfaces of s
and the full half cost. All comparisons are on integers. The program independently
counts eligible first octants during generation and checks that search visited
that number.

## 5. Bound and complete the remaining four octants

The cost of a candidate extension includes its own cost and all interfaces
to assigned neighbors. Costs between unassigned octants may be left out of
a lower bound. Every bound is maintained separately for e = 0, 1, 2 endpoints.

- **least** takes the minimum extension cost against one fixed neighboring
  label. The same table works on any axis by permuting the axes and preserving
  the order of the other two.
- **mat** takes the minimum against two fixed labels. The function prepare_pairs
  first minimizes r + w₁ + w₂ for each pair of the candidate's own face labels.
  It then minimizes over compatible labels on one axis, then the other, and
  adds the two neighbors' weights. For an x,z pair interchange x and y,
  transposing the z label. For an x,y pair rename x,y,z to y,z,x, transposing
  both labels. These transformations are in key_z and key_xy.
- For three assigned neighbors, the maximum of the three two-neighbor bounds
  is still a lower bound. For several unassigned octants, minimize the sum of
  their bounds over all allocations of the remaining endpoint count.

The function back picks a first rear position by estimated list size, then
tries all matching candidates there. The function second fills its two
neighbors. Finally last checks the remaining size, endpoint count and all
three interfaces. Lists keyed only by crossing masks are used to narrow
the candidates, followed by the full matching rule. Early exits from sorted
lists are by nondecreasing cost.

For each complete assignment, connected floods the selected cells in the
original 6 × 6 × 6 grid. All vertices have degree two except exactly two of
degree one, so connectivity is equivalent to being one path. At T = 115
there are already zero complete assignments before the flood. At T = 114
the program emits one connected path for a separate check.

## 6. Conclusion and scope

The [recorded counts](../README.md#reference-runs) are for regression testing.
The proof requires the exhaustive run to finish with the stated result.
A timeout, interrupted process, allocation failure or certificate error gives
no exclusion. The implementation uses 32-bit costs, 64-bit visit counters and
a single search thread. No floating-point comparisons enter the proof.

The independent path validator proves existence at 114. A longer induced path
would have an induced prefix of exactly 115 vertices. Its absence proves that
the maximum is 114 vertices, or 113 edges.
