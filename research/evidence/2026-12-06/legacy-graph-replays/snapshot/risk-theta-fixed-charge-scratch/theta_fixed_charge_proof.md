# Two-port path relations and the theta block

## Scope and result

Work with symmetric edge loads and rational finite caps. An edge without an explicit cap can use the smaller endpoint margin. At each internal path vertex, the allowed degree band is indexed by an at-most integer budget \(0,\ldots,H\). Nonempty bands are nested, with larger budgets giving supersets. Empty bands and forbidden modes are allowed. Ordinary uniform charges give such tables. Descendant block messages give them as well.

For each total budget, the two external loads of a path have a union representation with \(O(1+m^2(H+1)^3)\) pieces, where \(m\) is the number of internal vertices. Each piece has either an open input interval and two affine output bounds, or one input value and an output interval. The representation is computable in time polynomial in the binary input and \(H+1\).

Consequently, combining three internally vertex-disjoint paths between two hubs has a binary-polynomial algorithm for uniform opening fees. More generally a theta block accepts nested local degree-band tables with an integer budget cap \(H\). Given these tables it can serve as a local oracle in the block algorithm, including when the articulation is internal to one of the paths.

## First partition by activation

Let \(x_0=x\) and \(x_m=y\) be the external edge loads of the path, with \(x_i\geq0\). For every budget split at internal vertex \(i\), let \(a\) be the preceding prefix budget and \(b\) the local band budget, so \(a+b=k\). Let \([L,U]\) be that local degree band and \(C_i\) its output edge cap. Such a split can have a nonempty output interval exactly when the prefix can supply an input \(x_{i-1}\) in \([\max(0,L-C_i),U]\).

Thus the activation domain of the split, as a set of \(x\), is the parent-load interval on the auxiliary prefix path rooted at its first vertex. The last vertex has the displayed fixed degree band at zero cost, and the other vertices retain their budget tables. The nested-band forest recurrence gives this domain for every \(a\). Intersect with the common input cap. There are \(O(m(H+1)^2)\) domains and hence activation endpoints. These endpoints are integral after scaling the rational input by a common denominator since the forest operations are sums, differences, minima and maxima.

At fixed \(x\), the attainable output union at a prefix state is one interval. This is the nested-band forest theorem with the input load subtracted from the first degree band and the remaining lower bound clipped to zero. Thus at each state and \(x\) the candidate output intervals can be combined by taking their minimum lower bound and maximum upper bound. Scanning all split domains precomputes the active candidate lists, which are fixed at every state on any open activation cell.

## Sign and cap partition

Put \(z_i=(-1)^i x_i\). The degree condition gives a difference band \(z_i-z_{i-1}\in[A,B]\), where \([A,B]=[L,U]\) for even \(i\) and \([-U,-L]\) for odd \(i\). Write the signed cap interval as \([c_i,d_i]\). For a preceding state interval \([\ell_a(x),h_a(x)]\), the candidate is
\[
  [\max(c_i,\ell_a(x)+A),\ \min(d_i,h_a(x)+B)].
\]
Taking extrema over nonempty candidates gives
\[
  \ell_{i,k}(x)=\max\{c_i,\min_{\text{active splits}}(\ell_a(x)+A)\},\qquad
  h_{i,k}(x)=\min\{d_i,\max_{\text{active splits}}(h_a(x)+B)\}.
\]
The cap can be pulled outside because it is the same for every candidate at the stage.

On one open activation cell both uncapped extrema are continuous and nondecreasing, by induction from \(\ell=h=x\). They are piecewise of the form constant or \(x+\text{constant}\), with integral constants in scaled units. Minima and maxima only switch families when one of these two types meets the other. The same applies to the comparison of an uncapped extremum with its cap. Use the predicate “uncapped extremum at least the cap” and a consistent equality branch for each recurrence. Each of the at most \(2m(H+1)\) predicates changes at most once on the cell, and a change inside the cell occurs at an integer. Locate it by binary search on the integers strictly inside the cell. A predicate true throughout can contribute a redundant split at the first tested integer. This does not change feasibility or the count bound. If the cell has no integers inside, no interior switch is possible.

Refine the cell by all such switch points at all stages and budgets. In an open refined cell every cap choice is fixed. A lower state is now a constant or a minimum of translated earlier lower states, so it has the form \(\min(c,x+d)\), possibly with one term absent. An upper state similarly has the form \(\max(c',x+d')\). This follows by moving each common translation into the earlier two terms, and taking the minimum or maximum of the respective constants and offsets. For a chosen final budget, at most two additional kink splits make the lower and upper output affine. Reflect the signed output if needed to recover \(y=x_m\).

Evaluate the original recurrence separately at every activation, cap-refinement and output-kink endpoint. This gives the exact singleton slices there, including feasible states or values that do not occur in either adjacent open cell. A path with no internal vertices is the single relation \(x=y\) within the edge cap.

The number of open refined cells and singleton slices per budget is \(O(1+m^2(H+1)^3)\). One recurrence evaluation checks \(O(m(H+1)^2)\) splits, and cap changes use a logarithmic number of exact evaluations in the scaled input width. The auxiliary forest calls and the symbolic two-term recurrences also use polynomially many operations. A common input denominator has bit length bounded by the sum of input denominator lengths; offsets and constants here are formed by bounded path-length sums and differences. Thus the piece construction is polynomial in the binary data and \(H+1\), with no scan through the scaled width.

## Theta budget decision and witness

Take one piece for each of the three paths and a split of the budget among the paths and the two hubs. For ordinary uniform fees this means choosing the modes at the two hubs and splitting the remaining budget. For nested-band hubs choose a local budget and its band instead. The six endpoint loads have just the three selected piece constraints and the two hub degree bands, each of which constrains the sum of its three incident port loads.

For strict input cell bounds introduce one common slack \(0\leq\delta\leq1\), and tighten every strict inequality by \(\delta\). Feasibility of an open cell is exactly positive maximum slack. If there is no strict inequality, use ordinary feasibility. All variables are bounded. In fixed dimension, these are polynomial-time exact rational tests, for example by enumerating independent active equations at vertices and evaluating the feasible rational candidates. There are polynomially many tuples of pieces and budget splits as the number of paths and hubs is fixed.

Each feasible tuple supplies rational port loads. At those loads use the forest recurrence on each path to recover the budget choices and edge loads, subtracting both prescribed boundary loads from their incident internal vertices. If a path has only one internal vertex, subtract both from that same vertex. The hub constraints then give the required degrees, and the diagonal remainders recover a symmetric transport. Search the smallest feasible budget monotonically. For uniform fees use \(H\leq n\).

For a theta block in the articulation decomposition, this is the local feasibility and witness oracle. It accepts a relaxed or a prescribed articulation degree at a hub or an internal path vertex. The true descendant bridge interval still has integral endpoints after common scaling, so a rational relaxed witness load can be rounded down to an integral feasible load for endpoint searches. A fixed-dimensional rational witness increases the denominator bit length by at most a constant after clearing the common denominator in its right-hand sides; local forest witness recovery adds no denominator. This suffices when one theta block replaces one cycle block in the cactus computation.

## Nonconvex example

Use two internal vertices with margin two, no free diagonal, offered capacity one, and internal and external edge caps all one. With one opening, \((x,y)=(0,1)\) and \((1,0)\) are feasible by choosing the opening on the side with external load zero and using internal load one. Their midpoint is infeasible because a closed vertex needs degree two and can receive at most \(1+1/2\). Thus one convex polygon does not suffice, despite every fixed-input output fiber being an interval.

## Independent checks

Run check_theta_fixed_charge.py in this scratch directory with bridge_oracle.py beside it. The independent oracle enumerates opening subsets and uses exact Fraction doubled max flow.

- 110 ordinary paths, 12,462 exact port pairs, with 55 additional signed-cap split points.
- 28 paths with nested moving lower and upper bounds, 1,504 exact port pairs checked against exhaustive local budget allocations.
- 32 theta exact minimum-budget comparisons. There are also 96 smaller budget probes and one separate theta with a direct edge.
- The theta combination is independently solved using strict rational Fourier–Motzkin elimination, while the uncut baseline uses opening subset enumeration and exact doubled flow.
- The displayed nonconvex example is replayed after multiplication by \(2^{150}+1\).
