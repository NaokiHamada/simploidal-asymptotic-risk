# Full opening with finitely many leaf capacity vectors

Let \(J\) be a set of \(h\) hubs and \(I\) a set of leaves. Every label has equal row and column margins. Hubs have margins \(H_j\), no diagonals and no hub–hub edges. Leaf \(i\) has margin \(r_i\), free diagonal cap \(c_i\), and reciprocal capacity vector \(C_i=(C_{ji}:j\in J)\). A full opening at an eligible leaf raises its diagonal cap to \(r_i\). There are \(G\) distinct vectors, called profiles. Zero capacities, ineligible sites, and nonnegative rational fees are allowed.

## Fixed-mode flows and profile sorting

Let \(l_i=(r_i-c_i)_+\) and \(u_i=\min(r_i,\sum_j C_{ji})\). Opening replaces the active lower \(l_i\) by zero. Transpose averaging gives one symmetric load on every hub–leaf edge. Hub degrees must equal \(H_j\), while leaves have permitted degree intervals \([b_i,u_i]\) for the active lowers \(b_i\). A feasible load assignment lifts by setting the leaf diagonal to the residual margin. Leaves with \(l_i>u_i\) must open; reject if any are ineligible.

For \(S\subseteq J\), put \(C_i(S)=\sum_{j\in S}C_{ji}\) and \(H(S)=\sum_{j\in S}H_j\). With \(b_i\le u_i\), the two cut families are

\[
 H(S)\le \sum_i\min(u_i,C_i(S)),\qquad
 H(S)\ge \sum_i(b_i-C_i(J\setminus S))_+.
\]

To derive them, use source–hub capacities \(H_j\), hub–leaf capacities \(C_{ji}\), and leaf–sink capacities \(k_i\). Fixing the source side hubs to \(S\) leaves independent choices at the leaves, so the best cut has capacity \(H(J\setminus S)+\sum_i\min(k_i,C_i(S))\). The first family tests for a flow of value \(H(J)\) at \(k=u\); the second tests for a flow of value \(\sum_i b_i\) at \(k=b\) and then complements the hub set. Necessity of the lower test also follows by trimming any feasible leaf load to exactly its lower. For sufficiency raise the caps of a lower-saturating flow to \(u\), then use simple source–sink augmenting paths. No path uses a residual arc leaving the sink, so leaf inflows never fall. The first test ensures all hub arcs saturate on termination. This is an exact lifting algorithm over rationals and gives an integral loading for integer data.

Given an optional opening count \(k_g\) for every profile \(g\), its maximum simultaneous reductions of every lower-cut obstruction are attained by opening the \(k_g\) eligible leaves of largest \(l_i\) there. For each fixed threshold \(t=C_i(J\setminus S)\) within that profile, the reduction \((l_i-t)_+\) is nondecreasing in \(l_i\). The upper test is fixed. For uniform fees, enumerate the at most \(\prod_g(n_g+1)\le (|I|+1)^G\) count tuples, where \(n_g\) is the number of optional eligible sites of that profile, and test their prefix patterns by lower max flow. The best tuple minimizes the total count plus forced openings. For each fixed \(G\), this is polynomial even when \(h\) is part of the input. The same argument works when each profile has a common fee, possibly different between profiles. Thresholds should be compared inside profiles: for leaf vectors \((1,3),(3,1)\), closed lowers \(3,2\), and hub margins \((1/2,3)\), opening only the smaller lower works, while opening only the larger leaves a required hub 1 load of at least one.

## Fixed-number of integer variables formulation

First check the mode-independent upper flow and open every forced eligible leaf; retain ineligible leaves closed. Let \(p_i\in[0,1]\) for each optional eligible opening, and fix \(p_i=1\) if forced open or \(p_i=0\) if ineligible. For each profile use one integer variable \(k_g\) and the equation \(\sum_{i\text{ optional in }g}p_i=k_g\). Introduce continuous directed lower-test edge loads \(f_{ji}\) satisfying

\[
 0\le f_{ji}\le(1-p_i)C_{ji},\qquad
 \sum_j f_{ji}=(1-p_i)l_i,\qquad
 \sum_i f_{ji}\le H_j.
\]

An original feasible opening pattern yields a feasible mixed integer point because it gives a lower-saturating flow on the closed leaves and needs no lower flow on the open ones. Conversely, for fixed fractional \(p\) the lower-test cut expression is exactly

\[
 \sum_i(1-p_i)(l_i-C_i(J\setminus S))_+\le H(S),
\]

by the leaf-wise best cut, since min and positive part commute with the nonnegative factor \(1-p_i\). Order the optional leaves by decreasing \(l_i\) inside each profile. For any one lower-cut threshold their reduction values \(a_i=(l_i-t)_+\) are ordered the same way. With \(\sum_i p_i=k_g\) integral, replacing fractional openings by the first \(k_g\) gets at least \(\sum_i p_i a_i\). Indeed the omitted fractional mass in the first \(k_g\) equals the selected fractional mass outside it, and every first-part reduction is at least every second-part reduction. This replacement simultaneously reduces every cut obstruction, so the result is an original feasible opening pattern at the same counts. The objective is preserved when each profile has one common fee. For uniform fees minimize \(\sum_g k_g\), adding the forced count. For rational profile fees, clear objective denominators and use the weighted integer count sum.

There are at most \(G\) integer variables and \(O(h|I|+h+|I|)\) continuous variables and constraints. Multiplying a constraint by the product of its rational denominators gives polynomial bit length. Thus this is also an exact algorithm by fixed-integer-dimension mixed integer linear programming, applying Lenstra's §5 feasibility theorem and binary searching an integer cost bound. The count solution dictates the sorted prefixes, after which the maximum-flow witness recovery applies. [Lenstra, *Integer Programming with a Fixed Number of Variables*, 1983, §5](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf#page=10)

It matters that the fractional model scales incoming capacities along with the lower demand. For two identical leaves with \(l_i=r_i=2\), capacity vector \((1,1)\), and hub margins \((1/2,2)\), the count-one fractional choice \(p_i=1/2\) could send one unit to each leaf using hub 2 alone if hub–leaf capacities stayed unscaled. The true count-one problem cannot meet the remaining closed leaf's required load of one at hub 1. The displayed scaled model rules out this fractional point. With margins \((1,1)\) instead, this same fractional choice is feasible with all four edge loads \(1/2\) and rounds to a feasible original count-one witness.

## Fixed \(h,G\) and nonuniform fees

Open true-zero eligible sites initially and keep their charges and the forced true charges together as a constant. Optional \(l_i=0\) can be omitted. For all \(S\subseteq J\), group the lower constraints by their *whole* profile threshold vector \((C_g(J\setminus S):1\le g\le G)\); within such a group keep the smallest \(H(S)\). A single individual profile threshold cannot be used for this deduplication because another profile may change its threshold. Subtract fixed reductions and express each inequality as a nonnegative residual deficit in opening relief.

For each profile separately partition its optional leaves by intervals between its distinct thresholds, assigning a threshold boundary to the interval ending there. Those thresholds include zero and the total capacity of the vector. Every optional \(l_i\) is at most that total. There are at most \(G(2^h-1)\) nonempty interval groups overall. Within a group and for any lower-cut coordinate, either the entire group contributes no relief or choosing \(k\) leaves with sum \(s\) of their \(l_i\) gives relief \(s-kt\) for its profile threshold \(t\). Thus maximizing \(s\) among choices of the same count and at most the same integer budget weakly improves every coordinate. Each group's exact-count and at-most-budget knapsack table stores this maximal \(s\) and a predecessor. Combining counts and budget allowances over the constant number of groups checks all retained inequalities and decides a trial budget. For \(g\) groups, \(m\) optional leaves and fee bound \(B\), one can build the tables in \(O((m+1)^2(B+1))\) arithmetic operations and combine them in \(O(2^h(m+1)^g(B+1)^{g-1})\), assigning the last budget as the remainder. The alternative using exact rather than at-most fees can directly pick the least price at the expense of another budget factor.

For rational fees first test the optional all-closed and all-open choices. They handle exact zero optional cost and infeasibility. Otherwise the positive residual optimum \(B_*\) lies between the smallest optional positive fee and the sum of all optional fees. Double guesses from the former through the first at least the latter. For each guess \(X\), set \(s=\varepsilon X/(2m)\), round fees down to \(\lfloor p_i/s\rfloor\), and solve the least feasible integer budget at most \(\lfloor2m/\varepsilon\rfloor\). Here \(p_i\) denotes a true fee, independent of the earlier fractional opening notation. The first guess at least \(B_*\) is at most \(2B_*\); the true optimum fits the rounded bound, and the resulting true optional cost is at most \(B_*+ms\le(1+\varepsilon)B_*\). Retain the least true-cost reconstructed answer across guesses, including positive fees rounded to zero, and add back the unavoidable true constant. This gives an FPTAS for fixed \(h,G\); the number of guesses, arithmetic precision, objective reconstruction and transportation lifting are polynomial in the input bit length, with dependence on \(1/\varepsilon\) polynomial for those fixed parameters.

The exact checker `check_capacity_profiles_full_open.py` ran on 205 cases with up to six hubs and three profiles. It compared both directional flow tests and all profile threshold inequalities with the reciprocal full model across 2,695 fixed opening modes. It checked 1,815 fractional grid points whose optional profile counts were integers (1,606 feasible), and their prefix lift, plus 612 exact integer-budget comparisons and two FPTAS precisions against the exact enumerated optimal fees.
