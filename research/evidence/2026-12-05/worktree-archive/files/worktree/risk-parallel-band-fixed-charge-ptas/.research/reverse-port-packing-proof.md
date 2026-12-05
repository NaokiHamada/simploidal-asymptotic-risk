# Reverse packing as a second exact port certificate

Build the inclusion-minimal antichain of distinct port sets as in the
clique-port hitting proof. Hitting the antichain is equivalent to hitting
every port set, since each redundant set contains a minimal set and a
duplicate imposes the same condition. Keep its existing discovery order.

For any ordering, accepting an edge only when it is disjoint from
the already accepted edges constructs a disjoint packing. Its size
is a lower bound for every hitting set. The ordinary order gives a
lower bound l. Run the deterministic hitting heuristic until all sets
are hit or l vertices have been selected. Stop immediately on a complete
certificate. Otherwise try one reverse packing on the *original*
antichain, not only its presently unhit part. When its size l' does not
exceed l, this retry adds no new certificate. When l' exceeds l,
continue the same partial hitting sequence until all sets are hit
or l' vertices have been selected. A completed hit set then has
minimum size by the independent l' packing lower bound. Failure to
obtain equality leaves the instance undecided. The reduction requires
both shore optima before comparing the total covers.

The additional packing scan costs exactly one charged visit per
minimal port set. A resumed hitting iteration consumes one visit per
incidence of an unhit port set and then charges for its count map and
unhit-set filtering, as in the original heuristic. There are at most
l'-l additional iterations. For the same read-only 4E discovery allowance,
charge the reverse scan and resumed visits before executing them;
exhaustion leaves the publicly used solver meter and fallback graph
unchanged. Prior certificates still terminate before the extra scan.
Neither port normalization nor the first hitting prefix is duplicated.

For the public 32-hub example take balanced shores of size 16. On each
shore the six same-shore triples, in construction order, are
(0,1,2), (0,3,4), (1,5,6), (7,8,9), (10,11,12), and (13,14,15).
Attach one private triangle for each triple, and one private four-clique
with the same triple plus port (triple[-1]+1) mod 16.
Every private vertex attaches to exactly one hub. The last five triples
are disjoint, and selecting ports 0,1,7,10,13 hits all six triples,
therefore all the larger supersets. Both shore optima are five, even
though starting at (0,1,2) and continuing greedily gives only four
disjoint triples. The exact vertex cover size is 16+5+60=81.
The all-3/2 fractional row witness has the usual dual supported on the
complete bipartite hub graph and the internal clique edges. There are
116 row blocks, so the integer increment is 116+81=197, and the final
total with eight face floors per block is 1125.

On exact package predecessor 6bfad1ee2bf610960e70246e8127649f6082268e,
the original public label order hit the work limit at caps 197 and 196.
With the second certificate it returns total 1125 and exact infeasibility,
respectively. Random(3) relabeling already admits the original
certificate and yields the same counts and solve debit with the retry.
The direct graph discovery quote is 1638 of 1792 allowed units for
the original order, and 1581 of 1792 for the prefunded relabeling.


Actual public meter replay against the separate 6bf and 527 worktrees
finds 448 tight edges. At cap 197 the original labels enter the new
certificate with 919711 available and 1519 reserved for row
reconstruction. It debits 8406, namely discovery 1638 plus
12*(116+448), leaving the reserve protected. The Random(3) labels
enter with 926618 available and debit 8349 on both commits, retaining
the identical selected vertices and counts. At cap 196 the
reconstruction reserve is 1516, with the same cover debits.
