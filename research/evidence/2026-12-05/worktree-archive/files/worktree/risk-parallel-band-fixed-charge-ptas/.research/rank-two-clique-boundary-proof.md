# Clique port reduction on an arbitrary boundary

Let B be a supplied boundary of a finite undirected graph. Every connected
component after deleting B is a clique C_i, of size k_i, and every private
vertex has exactly one neighbor in B. Write P_i for the nonempty set of
distinct neighbors of C_i in B. Prices are one. The boundary may have any
adjacency. Fix a vertex cover S of the original boundary. Private clique i
requires k_i-1 choices if P_i meets S: omit one private vertex with a chosen
port. Otherwise every private vertex must be chosen because its spoke is
uncovered at the hub. Thus the cost over the private baseline sum(k_i-1)
is |S| plus the number of missed P_i. Adding one hub from each missed P_i
produces a simultaneous hitting set for all original boundary edges and all
P_i at no larger cost. Conversely, a simultaneous hitting set incurs no
private penalty. This proves that the optimum is exactly
sum(k_i-1) + tau({original boundary edges} union {P_i}).

If each P_i has one or two distinct hubs, select all singleton ports F.
All edges incident to F are covered. On B-F, add the remaining port pairs
as ordinary edges and retain all surviving original boundary edges.
Duplicates are immaterial. If this residual augmented graph is bipartite,
its exact vertex-cover size equals its maximum matching size, even if
F disconnected it. The original graph's optimum is therefore the private
baseline plus |F| plus that matching size. Recover the private clique
solutions by omitting one vertex with a selected port from each clique.
Bipartiteness is a test on the augmented residual graph. The unaugmented
boundary can contain an odd cycle through F; an added edge may also
introduce an odd cycle in a previously bipartite residual graph.

## Private recognition and optional work

The PyTorch-BSF candidate uses the legacy paid degree partition when the
private degrees are exactly {3,4}, and enables the new rank-two plan only
for 33–34 hubs, where the 2f61502 previous complete-bipartite plan refuses
on its static size check. On each private component the existing scanner
checks at most four vertices and exactly one boundary incidence per vertex.
For k in {3,4}, each vertex's degree is then at most k, and equality in
the degree sum k^2 implies every private edge. The scanner stores each
vertex's unique port and the bitwise union; rejecting more than two
distinct ports uses that union without any extra edge scan.

The original adjacency is never changed. The local discovery credit is
4E, the same paid cap for avoiding the generic connected component
decomposition. The existing partition pays V units. The new planner
pays twice the hub count for its label maps, one scan of each private row
and one unit per private vertex, and one unit per private clique to
decode its one or two port bits. It charges 3h+3A to collect forced hubs,
filter remaining candidates, make the added neighbor map, and initialize
scans; A counts pair occurrences, before removing repeats or original
adjacencies. Finally the coloring pass charges 1+len(original row)+
len(added row) before each surviving hub. Because it walks original
and added rows together and skips the forced endpoints, it counts the
residual edges exactly, even for disconnected surviving components.
There is no full compressed edge list before admission. Structural /
work refusal leaves the real solver meter and generic input unchanged.

After discovery needs q units, admit only when the remaining solver
allowance minus the protected row reconstruction reserve covers
q+12(V+E)+(r+2e)bit_length(r)+M(r,e), with r surviving hubs,
e counted residual augmented edges, and the existing certified
bipartite matching upper bound M. Charge this setup before materializing
the residual edge list and use the existing metered matching solver.
The broad linear setup includes the second surviving incidence pass,
matching input building, and recovery. Each synthetic edge comes from a
private clique with at least three private edges, so the augmented graph
has no more edges than the original graph. Only one local bounded probe
takes place and accepted matching calls still preserve the reconstruction
reserve.

## Exact public fixture

Use the balanced 17 by 17 complete bipartite hub graph minus its diagonal
matching. For each i attach a private triangle and a private four-clique.
Their vertices have repeated individual spokes to the pair L_i,R_i.
For the triangle at i=0 instead give all vertices the single port L0, and
for the triangle at i=1 instead give all vertices the single port R1.
The four-cliques still add all missing diagonal pairs. After forcing L0
and R1 the quotient is K16,16. It has cover size 16, hence the boundary
cost is 18 and the private baseline is 85. The complete tight graph has
153 vertices, and its cover minimum is 103. With uniform row demand three,
all-3/2 is an optimal fractional witness: give each original hub edge
dual weight 1/16, each internal triangle edge 1/2, each internal
four-clique edge 1/3, and each spoke zero. Every vertex has dual degree
one. The exact integer row increment is 153+103=256. Eight degree-one
vertex faces per block make the total 1480, with unit chart weights for
each original edge and target 29/32.

On immutable package predecessor 2f61502 both caps 256 and 255 exhaust
the existing public search, on original and Random(3) labels. The new
route obtains 1480 and exact infeasibility, respectively, on both
labelings. The proved sample uses discovery 1680 of 2176, residual
r=32/e=256, full bound 17916 and actual debit 13844. At cap 256 the
public path preserves reconstruction reserve 1992. The old protected
matcher, cliques, Gray and general hitting routes through 32 hubs
retain their prior dispatch. Wider sparse variants were verified only
in an exploratory prototype.


