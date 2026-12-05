
# Fixed-charge loading with hubs and bounded positive-fee sites

## Data and decomposition

Consider a symmetric loading core with nonnegative rational residual margins, symmetric edge capacities, and nonnegative rational fixed opening fees. Let a hub set \(H\) of size \(h\) be supplied. Remove \(H\) from the non-diagonal graph and use its connected components. A component owns its internal edges and all its edges to hubs. Each hub-to-hub edge is a separate zero-charge piece with the same load at its two endpoints. Add both port contributions if appropriate, without identifying distinct incident edges. Caps may be clipped to incident margins.

At an eligible zero-fee vertex always permit the opened capacity. Ineligible vertices remain closed. Assume at most \(L\) eligible positive-fee vertices in each component. Component size and topology are otherwise unrestricted. In particular a component of at most \(L\) vertices meets the hypothesis. A bound on its internal edge count implies a vertex bound by connectedness; isolated vertices have size one. With bounded \(h\), vertex bounds in a simple graph also bound incident edge counts. If parallel edges are allowed, they can be replaced by one edge with the sum of caps, clipped to the margins; recover its individual loads by splitting the total within those caps.

More generally, the proof needs lists of allowed component opening modes, with efficient enumeration and polynomial-size rational local flow descriptions. The lists must contain the modes of some global optimum to give the approximation guarantee. The union used after rounding must be an allowed operation in the original problem.

## Extended relaxation without configuration vertices

Enumerate the hub opening modes. For every component \(C\) and local opening mode \(S\), let \(P_{C,S}\) be the rational polytope of its nonnegative edge loads with internal vertex degree bands for \(S\). Its port vector \(b_C(x)\) is the vector of contributions to the hub degrees. Put \(c(S)=\sum_{v\in S}p_v\) for positive-fee sites. Each polytope is bounded by edge caps.

Use a selector \(\lambda_{C,S}\ge0\) and a vector of scaled edge loads \(f_{C,S}\) for every allowed mode. If the local inequalities are \(A_{C,S}x\le d_{C,S}\), impose \(A_{C,S} f_{C,S}\le d_{C,S}\lambda_{C,S}\), including nonnegativity and scaled edge upper bounds. Thus \(f_{C,S}=0\) whenever \(\lambda_{C,S}=0\), and \(f_{C,S}/\lambda_{C,S}\in P_{C,S}\) when the selector is positive. Require selectors to sum to one in each component. Require the sums of the port vectors \(b_C(f_{C,S})\) to obey the chosen hub bands. Minimize \(\sum_{C,S}c(S)\lambda_{C,S}\) plus fixed hub fees.

A hub-to-hub edge can use one mode with no cost and its variable common load. Empty local mode polytopes cannot have positive selectors. The formulation has size at most \(2^{O(L)}\) times a polynomial in the original input for each hub choice. Local polytope vertex enumeration is unnecessary. Use an optimal extreme solution of rational linear programming, for example by lexicographically optimizing on its successive optimum faces.

## Rank, active constraints, and port incidence

At an extreme point, let \(\mathcal S_C\) be the positive modes of \(C\), \(k_C=|\mathcal S_C|\), and \(p_{C,S}=b_C(f_{C,S}/\lambda_{C,S})\). Mark the active hub coordinates, counting a hub only once even if both of its bounds are equal. Choose one reference mode \(S_0\) in each support. The vectors
\[
   p_{C,S}-p_{C,S_0},\qquad S\in\mathcal S_C\setminus\{S_0\},
\]
projected to the active hub coordinates, are linearly independent. In fact, any dependence provides a perturbation of selectors summing to zero in every component and preserving the active hub loads. Change each scaled flow by its fixed normalized witness times the selector change. Both signs are feasible for sufficiently small steps, since all affected selectors are positive and every inactive hub bound is slack. This contradicts extremality.

Consequently \(\sum_C(k_C-1)\) is at most the active rank, at most \(h\). The same reasoning holds for any subset of components. For a global upper bound, use the dimension \(r\) of the span of all same-component differences of feasible port vectors over all its modes. Mode and hub restrictions can only lower the relevant rank. This span can be found by rational local linear optimization: for each component choose a reference port, and test a basis of functionals orthogonal to the currently found span for larger or smaller values in any mode. A differing optimum contributes a new direction. At most \(h\) such expansions are needed per component.

The subset bound also implies Hall's condition for assigning one token to every supported nonreference mode and matching tokens to distinct active ports incident to their component. If only the mixed components are charged once, this gives an a posteriori additive bound by the maximum-weight matching of mixed components to active hubs, with an upper fee budget per component as its weight. Static rank may also drop if port vectors obey known conserved linear forms. Connectivity alone does not force such conservation.

A strengthening accounts for continuous directions as well. Let \(F_{C,S}\) be the minimal face containing the normalized local witness. Add all its affine tangent dimensions to the number of extra modes. The hub-load map on these combined directions is injective at an extreme point, by the same perturbation argument. Indeed, a supported mode's pair \((\lambda,f)\) can move along \((\delta\lambda,z\,\delta\lambda+\lambda v)\) with \(z=f/\lambda\) and \(v\) tangent to the minimal face. Its new normalized witness is \(z+\gamma v\) for a sufficiently small signed \(\gamma\), so it stays feasible. This can reduce the mixed-mode budget when a continuous piece is interior, even though it does not strengthen the universal worst-case bound.

## Rounding and the approximation scheme

Open the union of supported modes in each component and keep the sum of its scaled flows. Every normalized supported flow is feasible after opening that union, and degree bands are convex. Ports stay fixed. Writing \(\bar c_C=\sum_S\lambda_{C,S}c(S)\), the excess fee of the union is bounded by
\[
  c\!\left(\bigcup_{S\in\mathcal S_C} S\right)-\bar c_C
  \le \sum_{S\in\mathcal S_C}(1-\lambda_{C,S})c(S).
\]
Thus if every supported mode is at most \(\tau\), its excess is at most \((k_C-1)\tau\). A component whose mode was fixed incurs zero excess. Therefore the total excess of the \(\tau\)-cheap components is at most \(r\tau\), rather than \(rL\tau\).

With unit fees and at most \(L\) selectable vertices per component, the deterministic additive count bound is \(rL\). An optimum promised to open at most \(L\) positive-fee sites per component is enough: enumerate local subsets of size at most \(L\). Although the rounded union can then exceed \(L\), the same bound holds by the inequality above using per-mode costs at most \(L\). The promise concerns an optimum of the unrestricted problem and is not a cap imposed on the returned solution.

For arbitrary nonnegative fees, if \(r=0\) rounding is exact. Otherwise enumerate threshold candidates zero and all mode fees. Guess at most \(\lfloor r/\varepsilon\rfloor\) exceptional components and one exact opening mode for each. Restrict remaining modes to cost at most \(\tau\). For a true optimum choose \(\tau\) as the largest listed fee at most \(\varepsilon\operatorname{OPT}/r\); guess exactly those components above that threshold. Their count satisfies the enumeration bound by summing their costs. All other optimum modes survive because their actual fees are candidates. The LP is at most OPT, and its rounded fee is at most \(\operatorname{OPT}+r\tau\le(1+\varepsilon)\operatorname{OPT}\). Compare returned witnesses in original fees. If OPT is zero, the threshold zero and no exceptions suffice. Infeasibility is exact when all local modes are enumerated (or under the optimum-menu promise).

The uniform additive algorithm is fixed-parameter in \(h,L\): \(2^{O(h+L)}\operatorname{poly}(N)\) time with binary input length \(N\). The weighted PTAS has enumeration bounded by
\(2^{O(h+L(1+r/\varepsilon))} N^{O(1+r/\varepsilon)}\)
with bounded positive-fee sites, apart from polynomial rational LP work. If using the size-\(L\) optimum promise, mode lists can instead be \(N^{O(L)}\), which remains polynomial for fixed \(L,r,\varepsilon\).

## Sharpness and scope checks

1. For each of \(h\) hubs, attach one independent interior point of margin \(q\), no free diagonal, offered capacity \(q\) at fee \(\tau\), and an edge cap \(q\). Give each hub margin \(q-1\) and no diagonal. Every interior point must open. The LP mixes closed port \(q\) and open port zero with weights \(1-1/q\) and \(1/q\), respectively. The LP fee is \(h\tau/q\), the true fee \(h\tau\), and the supports use \(h\) independent hub directions. The loss approaches \(h\tau=r\tau\) with integer transport data, already with \(L=1\).

2. The incidence graph can be connected and still have full rank \(h\): one interior point of margin one with optional full diagonal and one unit-cap edge to each hub has port simplex containing zero and all unit vectors. Thus \(h-\text{number of incidence components}\) is not a universal rank bound. It is valid when each component has fixed total port load, because then every difference sums to zero in each incidence-connected class. A corresponding signed conservation law gives the same kind of drop.

3. A hard local opening cap does not survive union rounding. Take the single length-four item path with weight two from the subset-sum gadget and require both hub loads to be one. Under a cap of one opening it is infeasible: the two single-open modes have port pairs \((0,2)\) and \((2,0)\). Their half-half mixture is relaxation-feasible. The union opens two, as permitted in the original unrestricted problem. Thus a mode menu may represent a search restriction containing an optimum, but a separate hard cap must be preserved explicitly.

4. The previous length-four band is a special case with two hubs, three interior vertices and two eligible paid sites per component, so its no-FPTAS consequence still bounds the parameterized approximation statement.
