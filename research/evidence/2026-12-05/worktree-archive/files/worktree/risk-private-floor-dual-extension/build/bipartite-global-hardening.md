# Global hardening certificate for bipartite soft covers

Scratch follow-up to sufficient local hardening. Let the combined hard and soft pair support be bipartite, with shores L,R, nonnegative vertex prices w, and nonnegative uncovered penalties λ on the soft edges. Prescribed hard edges must be covered. An additive cost constant K is carried through unchanged.

## Flow characterization

The integer optimum, minus K, equals the maximum of Σ_e z_e over nonnegative edge flows with

\[
\sum_{e\ni v} z_e\le w_v,\qquad z_e\le\lambda_e\quad(e\text{ soft}).
\]

Hard edges have no upper capacity other than those implied by their endpoints. For any prescribed subset of soft edges to harden, the exact minimum stays equal if and only if some maximum flow in the model with the designated capacities removed obeys the original capacities of those edges. In particular an arbitrary maximum in the loosened model can violate a cap even when an alternate maximum obeys it.

To see the optimum formula, linearize hinges by nonnegative slack y_e and the constraint x_u+x_v+y_e≥1. For hard edges the slack column is absent. Nonnegative primal variables can be truncated at one without harm, so upper bounds can be omitted in dualizing. The edge-by-vertex incidence matrix becomes the transpose of an oriented node–arc matrix upon signing one shore. It is totally unimodular, and appending the single-entry soft slack columns preserves this property. With integral right-hand sides the primal has an integral optimal solution in the box, even for rational or real costs. LP duality gives the formula. The equality characterization follows from containment of feasible dual sets and attainment.

There is an equivalent direct min-cut proof and implementation: arcs s→L and R→t have the vertex prices, and each internal edge is directed from L to R with capacity λ if soft and a number larger than the sum of all vertex prices if hard. A cut chooses left vertices on the sink side and right vertices on the source side. The soft internal arcs crossing it are exactly the uncovered pairs, and a minimum never crosses a hard arc (all selected is a feasible comparison). This also proves the integer equality without TU. The standard max-flow/min-cut result used here goes back to [Ford and Fulkerson, Maximal Flow Through a Network](https://doi.org/10.4153/CJM-1956-045-5).

For uniform soft penalties λ, the sharp common threshold for hardening all soft edges can also be read from cuts. Let F* be the all-hard optimum minus K. For a cut with A⊆L and B⊆R on the source side and no crossing hard arc, write c=w(L\A)+w(B), and k equal to the number of soft arcs from A to R\B. Its capacity is c+kλ. Cuts with k=0 already have capacity at least F* because they remain available in the all-hard problem. Thus the required λ is the maximum of zero and (F*−c)/k over k>0 cuts with no hard crossing. This characterizes a threshold; it does not require enumeration of cuts to decide preservation for a supplied λ.

## Two sharp classes and conjugate matching certificates

For unit prices in a d-regular bipartite graph, d≥1, with all pairs soft at uniform λ, both shores have the same size n. Giving every edge flow min(λ,1/d) is feasible and attains n min(dλ,1). No flow can exceed n by vertex capacities or n d λ by total edge capacity. Therefore hardening all edges preserves the optimum precisely at λ≥1/d, which is strictly below the local threshold one when d>1. At λ<1/d the empty cover pays n d λ and is optimal; when λ≥1/d a whole shore is optimal at n.

For a mixed connected example use K_{n,n}, 1≤p<n. Declare all edges incident to p of the left vertices hard and all other edges soft with uniform cap λ. If m=min(λ,1/n), give each edge in the hard rows flow 1/n and each soft arc flow m. Every right load is p/n+(n−p)m≤1, and the resulting flow has value p+(n−p)min(1,nλ). The left capacities and row caps bound every flow by exactly that value. The all-hard optimum is n, hence the same sharp threshold 1/n survives even though soft and hard edges share the entire right shore. Below threshold a primal witness selects the p hard left vertices only.

A combinatorial form holds more generally at integral reciprocals. Set unit vertex prices, uniform soft cap 1/r for positive integer r, and harden all edges. Let ν be the maximum matching cardinality in the combined graph. The capped optimum is ν exactly when there exist r maximum matchings of the combined graph such that no soft edge occurs in more than one of them. Hard edges may repeat. If those matchings exist, average their incidence vectors for a cap-respecting optimal flow. Conversely multiply the network capacities by r. An integral maximum flow of value rν gives a bipartite multigraph in which degrees are at most r and each soft edge has at most one copy. Its edges decompose into r matchings: complete it to an r-regular bipartite multigraph by balancing the shores with dummy vertices and pairing slack degrees across them, and remove perfect matchings one by one using Hall's condition. Restrict to the original graph. Since each matching has size at most ν and the total is rν, each is maximum. This yields explicit combinatorial certificates; it does not assert that arbitrary preselected maximum matchings can be made compatible without a flow computation.

## Scope limitation

Bipartiteness is essential for transfer to the integer model. For a triangle with all edges soft, unit vertex prices, and λ=1/2, every edge flow can be 1/2. This respects every original cap and maximizes the LP dual both before and after hardening, at cost 3/2. The soft integer optimum is 3/2 by leaving all vertices unselected, while the hard integer optimum is two. Thus the uncapped dual certificate concerns the hinge LP generally, and is also an integer certificate in the bipartite case.

## Verification

Run `python build/bipartite-global-hardening-check.py` from the scratch worktree. It independently compares integer enumeration, exact max flow, and cut-threshold certificates, and checks the reciprocal-cap matching criterion on small mixed examples.

