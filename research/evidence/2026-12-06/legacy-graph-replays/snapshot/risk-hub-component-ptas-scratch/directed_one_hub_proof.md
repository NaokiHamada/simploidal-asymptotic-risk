
# One shared hub: symmetric interval algorithm and directed boundary

## Symmetric exact algorithm and FPTAS

Delete the single hub \(r\). Each remaining private component may have arbitrary topology, and all its contacts are to \(r\). Assume at most \(L\) eligible positive-fee sites in each component; open zero-fee sites in advance. Margins, symmetric edge caps, and fees may be rational. The hub's own opening is paid only at the end.

For a component, use an artificial root with zero diagonal and let its symmetric degree from that component be \(t\in[0,r_r]\). Equivalently, an external parent load supplies \(r_r-t\), so the parent-bridge interval theorem applies to any family of local opening sets. At each integer cost budget, enumerate all allowed local subsets of at most the fixed site bound, test their ordinary doubled transports, and optimize the artificial root margin to get their endpoint intervals. For this optimization the two root margins can vary in \([0,r_r]\); they are automatically equal because the nonroot sums agree. This is a rational bounded circulation. The nonempty intervals at each budget have a single interval as their union, and these budget-indexed intervals are nested.

Merge two groups by taking the sum interval at every at-most-budget split and the union across splits. All feasible splits contain a common interval from the minimum nonempty budget of each group, so the union is one interval. Retain its extrema. At the hub, try its own closed/open degree band and its cost, and intersect that band with the remaining budget sum interval. Choose loads and budget splits back through the tables; at each component recover an opening mode whose interval contains its chosen artificial root load, then solve its doubled network and symmetrize.

With integer opening costs and cap \(H\), the arithmetic cost is polynomial in the input length, \(2^L\), and \(H+1\), independent of numeric margin magnitudes. There are at most \(2^L\) flow endpoint problems per component and \(O(m(H+1)^2)\) interval merge operations for \(m\) components. Uniform fees use unit artificial costs and \(H\le n\), then evaluate original fees. Arbitrary rational nonnegative fees use the geometric threshold and fee rounding of the forest FPTAS (R215) with this cost-budget oracle. The true zero and infeasible cases use exact zero-budget opening tests, and reconstructed candidates are compared at original fees. This gives an FPTAS for fixed \(L\).

## Directed counterexample, equal clone margins

The following is a directed bipartite transport on labels. Each label has a left and a right clone, with equal stated margin, and each displayed non-diagonal arc goes from the left clone of its tail to the right clone of its head. Equal clone margins and a shared diagonal load at a label force equality of its incoming and outgoing non-diagonal totals.

For one component use a shared root \(r\), private vertices \(a,k,d,j\), directed cycle \(r\to a\to k\to d\to r\), and two arcs \(k\leftrightarrow j\). All displayed capacities and all four private clone margins are \(w>0\). Only \(a,j\) can buy a diagonal, at unit fee and cap \(w\), with no free diagonal. Vertices \(k,d\) have free diagonal cap \(w\) and no paid cap. The root has no diagonal. Its load through this component will be \(t\).

Conservation forces all four cycle arcs to carry \(t\), and both \(j,k\) arcs to carry some \(s\). The cap on the throughput at \(k\) gives \(t+s\le w\). Closing \(a\) forces \(t=w\), and closing \(j\) forces \(s=w\). Thus at most one opening forces one of exactly two possibilities:
- open \(a\): \(s=w,t=0\);
- open \(j\): \(t=w,s=0\).

Both are feasible; diagonal remainders are between zero and their capacities. Thus the budget-one port set is \(\{0,w\}\), even though the underlying support is bipartite and the private component is connected. The balanced parent-load parameter \(w-t\) has the same gap.

For subset sum, take one component for each positive integer \(w_i\), identify their roots, and give both root clones margin \(B\) and no diagonal. Use budget \(m\) for \(m\) items. Every component needs an opening and therefore gets exactly one. The global root constraint is \(\sum_i t_i=B\), so the two choices encode the subset equality. Targets outside the total item range are trivial no cases. In range, opening both choices per component gives a solution: choose \(t_i\in[0,w_i]\) summing to \(B\), set \(s_i=0\), and fill diagonal remainders. Thus the optimum is at most \(2m\). The integer certificate is from ordinary integral transportation. An FPTAS would recover the exact optimum at \(\varepsilon=1/(2m+1)\).

The gap survives strictly positive reverse capacities \(\eta<1/3\) when \(w=1\). Add reverse capacity \(\eta\) to all four cycle arcs. If \(a\) is closed, its incoming load from \(k\) is at most \(\eta\), so root outflow is at least \(1-\eta\). If \(j\) is closed it saturates both non-diagonal margins at \(k\); root traffic can use only the two-cycles with \(a,d\), each bounded by \(\eta\). Hence the root load is at most \(2\eta\), and both original endpoint witnesses remain.

For the reduction with general positive integer weights, choose \(\eta=1/(4m+1)\). The closed-\(j\) range is \([0,2\eta]\). The closed-\(a\) range is contained in \([w_i-\eta,w_i+\eta]\), using the outgoing root capacities. Both closed are impossible because \(k\) is then full with \(j\) and \(a\) can return at most \(\eta\) to the root. At budget \(m\), the exact integer \(B\) differs from the corresponding integer subset sum by less than one, so it equals it. Original witnesses remain valid. Scaling by \(4m+1\) gives positive integer capacities on both orientations of a symmetric support, though the two directions have unequal capacities.

## Unequal clone margins

For a private component let \(P_L,P_R\) be its total left and right margins. If root outflow and inflow are \(x,y\), then
\[
 x-y=P_R-P_L
\]
by summing the internal transport rows and columns. A balanced local port is possible only when the private totals agree. This condition is local. For example a root of margins \((1,1)\) can carry a unit into a private component consisting of a single vertex with margins \((0,1)\), and take a unit from a separate component with margins \((1,0)\). Use symmetric unit edge capacities and no diagonals. The global transport saturates, but neither component has a balanced port.

Even if private total differences cancel *inside every component* and all directions have symmetric capacities, unequal clone margins can encode the directed counterexample. Replace a directed arc \(u\to v\) of cap \(w\) by the three symmetric cap-\(w\) edges \(u-P-Q-v\). Give \(P\) margins \((0,w)\) and \(Q\) margins \((w,0)\), with no diagonals. The only surviving flows on those edges are \(u\to P,Q\to P,Q\to v\). Their exact margins force \(u\to P=Q\to v\), with \(Q\to P\) carrying the remainder up to \(w\). This is an exact simulation of the original orientation. The two new vertices have cancelling imbalances, and their fees add no decisions. Keeping the original symmetric \(k,j\) edge and applying the gadget to each cycle arc retains bipartiteness, since the replacement has odd length. The reduction and gap therefore hold for symmetric edge capacities on this unequal-margin model with nonnegative (possibly zero) clone margins.

## Directed pseudopolynomial integer-load algorithm

Allow arbitrary directed capacities and possibly unequal clone margins, all integral, and rational fees. With a shared hub and bounded eligible sites per private component, enumerate local opening modes. For each mode, let both root clone margins be variables within their respective global upper limits and give the local root no diagonal. All private margins are exact. This is a bounded transportation/circulation polytope, and the projected root outflow \(x\) is an interval with integral endpoints. Its return flow is forced to be \(y=x-(P_R-P_L)\). Compute the interval endpoints by two ordinary bounded flow optimizations. Thus for all integer \(x\) up to the hub's left margin, store the cheapest local mode whose interval contains it. Each feasible integer \(x\) and the forced integer \(y\) have an integral witness by the same network integrality.

Use min-plus convolution over the aggregate integer outflow. The aggregate incoming outflow difference is the sum of the known private shifts, so no second state is required. Test both root margins using one diagonal remainder and pay the root fee if needed. If the total left and right margins differ there is no saturation. Traceback picks each local port and mode and reconstructs its fixed-margin transport.

For \(m\) components, mode bound \(2^L\), and hub left margin \(U\), the convolutions take \(O(m(U+1)^2)\) arithmetic operations, in addition to \(O(m2^L(U+1))\) naive interval tabulation and polynomial endpoint computations per mode. Rational fees have polynomial-size sums. This extends the weak classification of the directed reduction to its stated bounded-site integer family.

## Exact replay

Run check_directed_one_hub.py. The simple max-flow checker accepts directed arcs and separate clone margins with exact arithmetic. It compares subset enumeration and the single-outflow DP on 243 original targets and 80 additional directed cases (22 feasible). It also checks 25 target cases for positive asymmetric reverse caps and the symmetric-cap unequal-clone simulation, including binary-wide weights, and explicitly tests the imbalance cancellation and gap.
