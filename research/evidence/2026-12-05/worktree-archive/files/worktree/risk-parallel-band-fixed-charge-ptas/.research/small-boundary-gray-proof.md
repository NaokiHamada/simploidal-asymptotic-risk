# Gray traversal of a complete-bipartite cover boundary

For the local states and conditional exact formula, see
small-boundary-tight-cover-draft.rst. For one shore S of cardinality s,
enumerate its excluded sets in binary reflected Gray order. Map Gray
bit j to some hub v_j, j starting from zero. At step t from 1 through
2^s−1, the unique changed bit is the position of the least significant
one in t: Gray(t) xor Gray(t−1) equals 1 << v_2(t). This follows by
taking the difference of t xor (t>>1) and its preceding value: if the
least significant one of t is in position j, the binary difference is
the mask with its bottom j+1 bits set, whose xor with its own one-bit
shift leaves exactly bit j. The count of t in this range with v_2(t)=j
is 2^(s−j−1). This counts transitions, not the initially visited empty
state.

Let d(v) count edges from hub v into private components. Starting from
the empty excluded set, maintain the actual excluded hub mask, the
current forced private mask for each component, and the total cover
cost at these masks. A hub flip changes the hub part by +1 or −1. It
can alter the forced status only of its private neighbors. For each
such neighbor u, intersect its precomputed boundary mask with the
new excluded mask. Set or clear u's bit in its component's forced
mask accordingly. Add the difference between the two table costs.
Updates to multiple bits of a single component telescope, so either
updating one by one or grouping by piece gives the same new total.
This invariant avoids tracking the count when several excluded hubs
share a private neighbor. Recover the best state by a final pass
over the private cover tables. For compatibility keep the old
minimization key (total cost, excluded mask in the original sorted
hub indexing), independent of the order used to visit the masks.

The exact number of private-spoke visits for a schedule is
sum_j 2^(s−j−1) d(v_j). Match low degree to high toggle frequency.
For any adjacent out-of-order degrees x>y and frequencies f>=g,
swapping saves (f-g)(x-y)>=0. Therefore the increasing degree
schedule minimizes the number of visits. Among equal degrees use
the hub label as a deterministic tiebreaker. In a recognized complete
bipartite boundary, d(v)=degree_H(v)-size(opposite shore), so no
adjacency list scan is needed to obtain a key.

For fixed word-sized masks, this gives exact total iterations
2^a+2^b, with the empty set examined once for each shore; there are
2^a+2^b−1 distinct states. Fully prepared runtime is linear in
2^a+2^b + sum of the two schedules' private-spoke visits, plus one
linear-time pass to recover the argmins. It differs from evaluating
all local responses at every boundary state. The table setup and
incidence storage are independent of the number of boundary states.

An explicit work quote in the prototype includes: the old paid
discovery quote q, a deterministic ranking quote
J=8h+2*(choose(a,2)+choose(b,2)), existing 12*(V+E) setup,
160 V_private for tables, 2V+6 E_spoke for indexing incidences,
12*(2^a+2^b) for Gray states, and 16 times the exact spoke visits
for forced-mask and cost updates. Ranking uses a fixed-comparison
selection sort per shore and J must fit the remaining borrowed
discovery credit. The compact per-piece tables are deferred until
the full quote fits alongside the protected row reconstruction
allowance. As k<=4, 8*(k+1)*2^k <=160k, so the quote needs no extra
piece scan to sum the old table bounds. The package should use the
original streaming plan with its original debit whenever that quote
already fits. The Gray reserve is considered only on otherwise
underfunded plans; its refusal preserves the generic fallback and
its meter. The coefficients are traversal-work charges in the
package's accounting model and do not imply a wall-clock bound.

Exact scratch results: K12,12 with the 24 mixed private cliques has
8192 states and 24840 visits. The old quote 1598024 exceeds the
default cap; Gray quote 516576 preserves reconstruction. Public
max_additional_rows=184 gives total 1048 and 183 is infeasible,
both on original labels and after Random(3). With only the scratch
recognizer cap raised, K13,13 with 26 private cliques has 16384
states and 39436 visits, Gray quote 850360, additional budget 199
and total 1135; cap 198 is infeasible, both labelings. This latter
measurement does not change the intended 24-hub production scope.
The 28-hub variant still exceeds the default budget.

Scratch parity with the previous stream uses the identical chosen
vertex sets, chosen excluded mask, and exact meter at funded old
quotes. The independent step oracle checked 160 edited graphs,
including vertices with multiple boundary neighbors, recomputing
every state's optimum directly from its forced-mask tables. One
unit below the Gray quote refuses and exact admission leaves a test
reconstruction reserve of 53 untouched.


For the s=12 and s=13 public examples the row total can also be
certified without either traversal. If all left hubs are selected,
the right-only triangles at indices 1,4,7,10 have four disjoint
port triples. If all right hubs are selected, the left-only triangles
at 0,3,6,9 give four disjoint triples. Thus in either case at least
four additional selections are needed beyond s boundary hubs and
5s private clique cover vertices. Selecting all left hubs and
R_1,R_4,R_7,R_10 attains 6s+4. The same fractional dual certificate
in the boundary draft applies. The exact additional budget is
15s+4, giving 184 at s=12 and 199 at s=13.
