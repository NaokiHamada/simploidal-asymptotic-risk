# Weighted greedy for unrestricted full opening

Let a symmetric bipartite hub–leaf support have equal row and column margins at each vertex, with hub margins \(H_j\) and leaf margins \(r_i\). Hub diagonals are absent. Closed leaf \(i\) has free diagonal cap \(c_i\ge0\). An eligible leaf can pay its nonnegative rational fee once to raise its diagonal cap to \(r_i\). Hub–leaf edge capacities \(C_{ji}\) are finite nonnegative rationals. Unlimited edge capacities can first be clipped to \(\min(H_j,r_i)\), and unlimited closed diagonal capacity can be treated as \(c_i=r_i\).

For each set of fixed choices, averaging with the transpose gives a symmetric witness whenever a witness exists. The associated hub–leaf transportation must saturate the hub supplies, and its column sum at each leaf must lie between a chosen lower bound and the fixed upper bound \(r_i\). The lower bound is \(l_i=(r_i-c_i)_+\) for a closed leaf, and zero for an opened leaf. Each individual edge remains capped at \(C_{ji}\).

Two flow checks characterize the transportation. The upper-only maximum flow must saturate the hubs, and the lower-only flow, with leaf sink caps given by the chosen lower bounds, must saturate those sink arcs. To combine the checks, retain a lower-only saturating flow, raise the leaf sink caps to \(r_i\) and augment to the full hub total guaranteed by the upper-only check. Simple source-to-sink residual paths do not pass through the sink before terminating, so they never reverse an already satisfied leaf sink arc. Remaining leaf margin is placed on its diagonal.

## Opening relief is monotone submodular

For a closed set \(C\), let \(F(C)\) be maximum flow in the fixed source–hub–leaf network whose leaf sink arc is capped at \(l_i\) for \(i\in C\) and zero elsewhere. Write
\[
 D(C)=\sum_{i\in C}l_i-F(C).
\]
This is the deficit of the lower-only test. Adding closed sites can increase \(F\) by at most the sum of their lower bounds, since flow into these sites can be removed path by path. Thus \(D\) is monotone.

For the submodularity of \(F\), let \(X\) be a source-side vertex set containing the source and excluding the sink, and let \(g(X)\) be the fixed cut capacity omitting leaf sink arcs. Then
\[
 F(C)=\min_X\left(g(X)+\sum_{i\in C\cap X}l_i\right).
\]
For closed sets \(C,T\), take respective minimizers \(X,Y\), and use \(X\cap Y\) for \(C\cup T\) and \(X\cup Y\) for \(C\cap T\). The fixed cut function is submodular. The remaining indicator inequality holds for each leaf independently,
\[
 {\bf1}_{i\in C\cap X}+{\bf1}_{i\in T\cap Y}
 \ge {\bf1}_{i\in(C\cup T)\cap(X\cap Y)}
      +{\bf1}_{i\in(C\cap T)\cap(X\cup Y)}.
\]
It follows that \(F(C)+F(T)\ge F(C\cup T)+F(C\cap T)\). Therefore \(D\) is supermodular, as a modular term less a submodular term. With \(C_0\) the initially closed set, the gain \(D(C_0)-D(C_0\setminus A)\) is monotone submodular on additional eligible openings \(A\). Ineligible sites always remain in the closed set.

## Weighted greedy and the harmonic bound

Open all zero-fee eligible leaves and use that as the initial choice. Test upper-only feasibility and test lower-only feasibility after opening all eligible leaves. If either fails, the instance is infeasible. Otherwise repeatedly choose an eligible leaf with positive deficit drop minimizing its fee divided by that drop, until the deficit reaches zero.

For rational input let \(L\) be any common positive denominator that makes the flows integral after scaling, for example the least common multiple of the data denominators. Let \(Q=L D(C_0)\) be the initial integer deficit. If \(Q=0\), the initial choice is already optimal. If \(Q>0\), let \(P\) be the minimum additional cost. At an integer residual deficit \(R>0\), adding an optimal set to the current openings would eliminate \(R\). By diminishing returns, the sum of those openings' current marginal gains is at least \(R\). Their fees sum to at most \(P\), so the chosen ratio is at most \(P/R\), with gains measured in scaled units. When the deficit falls to \(R'\), the incurred fee is at most
\[
 P\frac{R-R'}R\le P\sum_{s=R'+1}^R\frac1s.
\]
Summing gives total cost at most \(H_QP\le(1+\log Q)P\). This is a bound in the numeric scaled deficit. The fixed-charge theorem does not replace \(Q\) by the number of sites or hubs. Greedy uses at most a quadratic number of exact max-flow calls in the number of leaves, and denominator clearing has polynomial bit length. The proof here gives a direct bound for this specific relief function. [Wolsey, An Analysis of the Greedy Algorithm for the Submodular Set Covering Problem](https://doi.org/10.1007/BF02579435)

## Exact checks

The independent checker enumerates all closed subsets and verifies supermodularity pairwise on 160 seeded rational arbitrary-profile instances. It compares the two flow checks to full clone saturation for all eligible opening sets. Of the 160 instances, 52 are feasible. For these the checker independently enumerates the actual minimum weighted fee, verifies the greedy ratio inequality at every step and verifies the harmonic inequality. Greedy is strictly more expensive than optimum on two seeded cases.

