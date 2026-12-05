# Which positive vertex-cover child tables occur?

Scratch follow-up to signed separator message realization. Use only real edge rows x_u+x_v≥1 on distinct vertices in the unit box, and strictly positive vertex prices. The selected port bit is one. A child table counts private prices alone, plus an optional additive constant; port prices are accounted for by the parent. A port-only edge means an edge assigned to this child whose two ends are ports.

## Characterization up to additive constants

A possible finite support D consists exactly of the covers of the graph of assigned port-only edges. With no such edges it is the full Boolean cube. For any such support, possible finite costs are precisely the coordinatewise nonincreasing functions on D, modulo an additive constant. These tables can all be obtained in an enclosing instance whose all-half vector is the unique relaxed optimum. With rational costs they can be obtained on a unit-price graph up to a positive common integer scale and an additive constant. No unary pins or loops are allowed, so neither an empty support nor a forced port is possible in this setting.

Necessity of the support statement follows by selecting every private vertex, which extends any state covering the port-only edges. If selected ports are enlarged, child edges incident to ports only become easier. Every formerly feasible private selection stays feasible. Child prices exclude port prices, giving the claimed monotonicity.

The additive constant is essential if literal positive price sums are required. For instance, full-support costs 2,0,0,0 on 00,01,10,11 are monotone but cannot occur exactly. If the all-selected boundary has child cost zero, strictly positive prices force the private graph to have no edges. Then the cost at any boundary is the sum of prices of private vertices adjacent to at least one omitted port, a weighted coverage function. In the example neither singleton omitted port can force positive cost, so omitting both cannot cost two. The sufficiency below gives a positive actual child price equal to the desired shape plus a constant; it does not classify all exact absolute baselines at which that shape can occur.

## Positive selector construction

Write x as the set of selected ports. For each s∈D add a private selector vertex adjacent to just the ports in s. Add all edges among selectors, forming a clique. When D has fewer than three states use repeated private selectors with identical attachment sets and costs until the clique has k≥3 vertices. This includes n=0, whose sole state is empty. List the selector types as s_1,…,s_k and put f_i=f(s_i), w_i=M−f_i>0, W=Σ_i w_i.

Given x∈D, the private vertices omitted from a cover form an independent set, hence at most one selector can be omitted, and it must have s_i⊆x. A copy of x is eligible, and every eligible s_i has f(s_i)≥f(x). The largest omitted price is therefore M−f(x), giving an exact conditioned child price W−M+f(x). Repeating a selector affects W but not the maximum reward. It is also possible to omit any state with a smaller state of equal cost, provided at least one minimal witness for each such comparison is retained. For any x follow such comparisons down to a retained state; its eligible reward is still M−f(x). Add copies if necessary to retain k≥3.

For sufficiently large M give the edge ij of the clique dual weight

\[
y_{ij}=\frac{w_i+w_j-W/(k-1)}{k-2}.
\]

Its sums at clique vertices equal w_i, since Σ_{j≠i}(w_i+w_j)=(k−2)w_i+W. All these weights are strictly positive if

\[
M>\max_i f_i,qquad
M>\max_{i<j}\frac{(k-1)(f_i+f_j)-\sum_a f_a}{k-2}.
\]

Nonnegative multipliers on the clique rows then certify the all-half cost W/2 and strict positivity forces all these rows tight in any optimum. The clique has a triangle, so those equations determine all private coordinates to be one-half.

For each port give that port and two new parent-private vertices unit prices and connect them in a triangle. The integer optimized parent cost is two for each triangle, whether the port is zero or one. Give these triangle edges dual multiplier one-half. Give both the port-only child edges and selector–port edges multiplier zero. The positive clique and parent triangle duals together certify the full all-half optimum and its uniqueness. Every row is tight at that optimum. In particular the original rounding is exactly the positive edge cover problem. If n=0 the parent is empty and the clique argument alone applies.

## Unit-price realization

Choose rational M as above when f is rational, and multiply only the private selector weights by a positive integer Q so each w_i'=Qw_i is a positive integer. The parent triangles keep unit prices and their conditioned cost is unchanged. Replace selector i by w_i' independent twins with its port adjacencies, and add every edge between different twin groups. An independent private set lies entirely in one group, and if that group is eligible its full size can be omitted. The conditioned unit child price is Q(W−M+f(x)), exactly up to the same scale and offset. Put multiplier Q y_ij/(w_i' w_j') on each twin edge between groups i and j. The incident sum at a twin in group i is Qw_i/w_i'=1. Every such edge receives strictly positive weight. Choosing a vertex in each of three groups gives a triangle, which fixes those values to one-half in a relaxed optimum; cross edges then fix every remaining twin. Combined with the unchanged parent triangles, the full all-half minimizer stays unique. The blowup uses QW private vertices and a potentially quadratic edge count, so this is a realizability result and not a polynomial size claim in the bit lengths of rational weights.

## Two examples

A rational example with a genuine support constraint has two ports and one port-only edge. Give f(01)=3/2, f(10)=1, and f(11)=1/2. Taking M=3 gives private clique prices 3/2,2,5/2, positive dual, and child baseline W−M=3. Scaling the private prices by two gives unit twin groups of sizes 3,4,5. The actual child counts are 9,8,7 respectively, the parent cost is four, the integer optimum is 11 and the unique relaxed half-vector costs 9.

A cut obstruction uses the primary example θ_1100 of [Živný, Cohen, and Jeavons, Theorem 22 and Corollary 19](https://doi.org/10.1016/j.dam.2009.07.001). Its value is −1 at 0000 and 1111, +1 at 1100, and zero elsewhere. Put f(x)=θ_1100(x)−|x|. Along any one-bit inclusion θ increases by at most one, so this table is nonincreasing. An affine term remains affine under every flip, and changes neither second differences nor the six Sep conditions. The ordinary polarity has a violating Sep value one, and every pair has some strictly negative slice, so only no flip or the global complement admits submodularity. Neither gives cut representability.

For an explicit small unit graph retain selectors for empty, all two-port subsets except 1100, all triples, and the full set. The omitted singleton states and 1100 have the same cost as empty. With M=0, the retained positive integer rewards are one price-one selector, five price-two selectors, four price-three selectors, and one price-five selector. Thus k=11 and W=28; the minimum sum of two distinct weights is 3>28/10, so the dual above is strictly positive. The complete multipartite graph has 28 private unit vertices, and the four parent triangles contribute 12 vertices including the ports. The realized child table is 28+f. The full integer optimum is 31, the unique relaxed optimum is the all-half vector of cost 20, and the four-port child table still fails cut representability under every polarity. This concerns the conditioned table: the standalone integer instance with constant conditioned parent cost has an optimum at all selected ports by monotonicity. In an enclosing positive rounding graph, different parent conditions can of course create a nonconstant tradeoff.

## Verification

Run `python build/positive-cover-message-check.py` in the scratch worktree. The checker compares weighted and unweighted conditioned costs with exhaustive cover enumeration, and verifies the rational dual sums, positivity, and uniqueness of the half-vector through the strict row system.

