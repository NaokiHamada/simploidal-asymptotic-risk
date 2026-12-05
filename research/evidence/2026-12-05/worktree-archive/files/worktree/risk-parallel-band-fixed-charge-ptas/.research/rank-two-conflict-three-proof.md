# Conditioning rank-two boundary covers on a small conflict cover

Let G be the augmented graph of the rank-two clique-port reduction, after
all singleton ports have been selected and removed. Suppose the surviving
original boundary admits a bipartite coloring c. Define the conflict graph
D to contain exactly the added edges uv with c(u)=c(v). Any vertex cover X
of D is a bipartizing deletion set of G, since every edge of G-X has
opposite colors. This is a sufficient, coloring-dependent certificate:
other colorings of disconnected parts or other deletion sets may also work.

For each excluded pivot set U subseteq X, discard U if it contains an
edge of G. Otherwise select (X-U) union N_G(U), with repeated vertices
counted once. The remaining uncovered subgraph is induced by
V(G) \ (X union N_G(U)) and is bipartite under c. A minimum cover of G is
the least total size among the forced sets plus minimum bipartite covers
of these residual graphs. Every original cover has an excluded pivot
set U and must contain the specified forced vertices.
Conversely, each described completion covers edges involving pivots and
all other edges. The already forced singleton ports and positive private
clique baseline are added once after the boundary solve.

If the first uncovered conflict edge is uv, every cover of D extending
the pivots selected so far contains u or v. Recurse on either endpoint
with one fewer slot, accepting when no conflict is uncovered. This tests
whether D has a cover of size at most k. It visits at most 2^(k+1)-1
nodes and scans at most that many copies of the conflict list. Hence
with k=3 and m conflicts, extraction takes at most 15(1+m) charged
visits after the list is materialized, charging every visited node
and every inspected constraint. Prior apex and pair recipes keep their
earlier success path; the bounded extraction is attempted on their
failure. Work exhaustion leaves the generic solve allowance intact.

For up to R=2^k compatible or discarded conditions, compute a state
(excluded, forced neighbors) for each subset by successively appending
a copy with one pivot excluded. This adds R-1 masks/unions, with a
fixed quote for each, and the implementation charges each condition
before checking its assignments. Exact body edge count is total edge
count minus the sum of pivot degrees plus the number of edges between
pivots. The all-included condition is the whole bipartite body; all
other residuals are induced subgraphs of it. One-shore conditions
are edgeless. Any other edge counts are computed in one co-iteration
over the body, at work at most the body incidence scan plus R times
its edge count. No matching state is materialized during that probe.

Reserve the full production setup and matching budget before starting
any matching. Let n be the post-singleton boundary size, s the incidence
work of scanning the body rows, e_0 the entire body's edge count, r the
number of compatible conditions being evaluated, and let J index the
nonempty condition graphs, with widths n_j and edge counts e_j. In
addition to the existing discovery/setup quote, a sufficient working
quote from the implementation is

2nr + [if J nonempty: n + s + |J|e_0 + sum_J e_j]
+ sum_J ((n_j+2e_j)bit_length(n_j) + M(n_j,e_j)),

where M is the existing matching phase bound. Reconstruction remains
reserved separately. No real solve debit occurs if the quote fails.

Example A uses the 17-by-17 rank-two clique-port family with singleton
ports L0 and R1 from the earlier note. Replace the triangular pair ports
at indices 2,4,6,8 by (L2,L3),(L3,L4),(R2,R3),(R4,R5), leaving all
four-clique spokes intact. After forcing the two singleton ports the
crossing support is K16,16. The conflicts are a left length-two path
and a right two-edge matching with disjoint endpoints. Their union
requires three pivots, including a shared left endpoint. A crossing
cover contains a full shore. Choosing the full right shore and L3
is the minimum further choice, of size 17; the full left requires
at least two more right hubs. Thus the augmented boundary costs
19 including the two singleton ports, and the entire tight cover
costs 19+85=104. The same all-3/2 dual certificate uses only original
crossing edges and private clique edges. It gives an integer optimum
of 153+104=257 additional rows and total 1481 with 8 floors per block.

Example B replaces the triangular pair ports at indices 2,4,6,8,10
by (L2,L3),(L3,L4),(L4,L5),(L5,L6),(L6,L2). Their C5 needs a conflict
cover of size three although its maximum packing size is two. The
restored K16,16 after singleton removal has a perfect matching.
Selecting its whole left shore covers every conflict, so this case
needs 153 + 18 + 85 = 256 additional rows and total 1480.

Both examples are recoverable when the certificate and all conditional
matching states fit the finite allowance. Public labeled scope is
the existing bounded recognized rank-two clique boundary. The proof of
conditioning itself works for any supplied conflict-cover bound k.



Exact PyTorch-BSF source c14c5639759a3d4a3ca555a74754e2116bdb165d
on parent 57667214f383ee5ad818e2d2085ae91f7e40597e passed the
following original / Random(3) pairs. Example A discovery
was 2145 / 2144 against credit 2176, and the accepted actual
cover debit was 14815 / 14587. Its adjacent caps are 257 and 256.
Example B discovery used 2160 / 2156, also against 2176, with
actual debits 14620 / 14872 and adjacent caps 256 and 255.
Both exact base public paths reached the work limit at both caps,
whereas both new below-cap calls report mathematical infeasibility.
The ordinary, apex, and pair routes on both labelings and both
adjacent caps produced twelve identical public result, witness
and meter traces across the two source trees. Independent brute
checks verified exact bounded extraction on all 32768 labeled
six-vertex conflict graphs and the full conditioned solve on
303 randomly constructed bipartite boundaries with
three-vertex synthetic conflict covers.
