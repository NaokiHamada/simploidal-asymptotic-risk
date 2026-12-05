# Full opening at leaves with any number of per-hub capacities

Let \(J\) be a set of \(h\ge1\) hubs and \(I\) a set of leaves. Both clone margins agree at every label. Hub \(j\) has margin \(H_j\), no diagonal and a reciprocal capacity \(C_j\) to each leaf. There are no edges within a shore. Leaf \(i\) has margin \(r_i\) and free diagonal cap \(c_i\); opening an eligible leaf increases the diagonal cap to \(r_i\). All data and nonnegative fees may be rational. Zero capacities and ineligible sites are permitted.

## Witness criterion by two ordinary maximum flows

Fix an opening set. Averaging a feasible transportation with its transpose preserves caps, margins and the opening mode. Thus write each hub–leaf symmetric edge load once. Its vertex constraints require total \(H_j\) at hub \(j\) and total in \([b_i,u_i]\) at leaf \(i\), where \(u_i=\min(r_i,\sum_{j\in J}C_j)\) and \(b_i=(r_i-c_i)_+\) if closed, else zero. Any such loads give a transportation by using them in both directions and filling the leaf diagonal with its remaining margin. There is no further consistency condition between clones.

For \(S\subseteq J\), write \(H(S)=\sum_{j\in S}H_j\) and \(C(S)=\sum_{j\in S}C_j\). Suppose \(b_i\le u_i\) for all leaves. The exact feasibility criterion is

\[
\begin{aligned}
 H(S)&\le \sum_{i\in I}\min(u_i,C(S)),\\
 H(S)&\ge \sum_{i\in I}(b_i-C(J\setminus S))_+
\end{aligned}
\qquad(S\subseteq J).
\]

Use a directed network with arc capacities \(H_j\) from the source to hubs, \(C_j\) from hub \(j\) to each leaf, and \(k_i\) from leaf \(i\) to the sink. With source-side hubs fixed to \(S\), each leaf independently chooses the cheaper cut side and the minimum cut value for this choice is \(H(J\setminus S)+\sum_i\min(k_i,C(S))\). Taking \(k=u\), asking for value \(H(J)\) yields the first family. Taking \(k=b\), asking for value \(\sum_i b_i\) yields the second after complementing \(S\). This proves necessity because a feasible load assignment saturates hub supplies under \(u\), and trimming the flows arriving at each leaf to its lower \(b_i\) saturates all leaf lower arcs without exceeding hub supplies.

For sufficiency start with a flow saturating \(k=b\), increase the leaf arc capacities to \(u\) and augment to a maximum flow. A simple source-to-sink augmenting path never uses a residual arc leaving the sink, so it never decreases the flow on any leaf-to-sink arc. The first test ensures that the final value saturates every hub arc. The final flow still respects every leaf lower and lifts by the diagonal construction above. Edmonds–Karp is one polynomial implementation with rational data, keeping the lower saturation invariant. Integer data permit integer witnesses.

## One fee for every opening, with any number of hubs

Write \(l_i=(r_i-c_i)_+\). Each \(l_i>u_i\) forces an opening, and if such a leaf is ineligible there is no solution. Remove forced leaves from the choice of optional openings while retaining their zero active lower and current upper. The upper test is now independent of all remaining choices. In the lower inequalities, opening leaf \(i\) removes \((l_i-t)_+\) at every threshold \(t=C(J\setminus S)\). This quantity is nondecreasing in \(l_i\), so at any given number \(k\) of optional openings the \(k\) largest eligible \(l_i\) maximize every removed sum simultaneously. The feasible prefix predicate is monotone. One upper max-flow test and a binary search over sorted prefixes using ordinary lower max-flow tests give a polynomial algorithm in the full input size even if \(h\) is variable. A final augmentation gives a load witness. This also handles fee zero, when a minimum-count solution certainly attains minimum fee.

## Fixed number of hubs and nonuniform fees

Preopen all true-zero eligible sites, in addition to the necessary openings, and record their total true cost as \(F\). Check the baseline and the all-open completion for immediate optimality or infeasibility respectively. Discard optional sites with \(l_i=0\), since they have no effect. For each distinct threshold \(t=C(J\setminus S)\), keep the smallest of the right-side requirements \(H(S)\) in \(\sum_i(b_i-t)_+\le H(S)\). This defines one residual deficit per distinct threshold, namely its baseline excess clipped at zero. Enumerating the \(2^h\) hub subsets is allowed here because \(h\) is fixed.

Order the distinct thresholds, including zero and \(C(J)\). Any remaining optional site has \(0<l_i\le u_i\le C(J)\). Group them by the interval between consecutive thresholds, assigning the upper boundary of an interval to that interval. There are at most \(2^h-1\) nonempty groups. Within a group, the removal at any threshold is either always zero or is \(l_i-t\) for all its leaves. Thus choosing exactly \(k\) leaves with summed lower \(s\) gives a vector of removals whose coordinates are zero or \(s-kt\). A larger \(s\) at the same \(k\) weakly improves all the constraints. If \(C(J)=0\), there are no positive optional lower bounds.

For integer fee bound \(B\), each group has a 0–1 knapsack table with states exact chosen count \(k\) and fee at most \(b\le B\), storing the largest attainable sum \(s\) and a representative. Run the standard item-layer recurrence, including for zero integer prices. Combine the groups by enumerating their counts and allowances summing to the trial budget, then comparing the attained removal vector with its required deficits. If there are \(g\) nonempty groups and \(m\) optional leaves, tables use \(O((m+1)^2(B+1))\) arithmetic operations, and a decision uses \(O(2^h(m+1)^g(B+1)^{g-1})\) operations, where the final group's allowance is the remaining budget. For \(g=0\) the baseline test suffices. The existence predicate is monotone in the integer budget, so binary search recovers a least-cost rounded solution. Equivalently, use states of exact rather than allowed fee and take the cheapest feasible combined state among totals up to \(B\), at the cost of an extra budget factor in the combination bound.

To approximate arbitrary nonnegative rational fees, let \(p_{\min},P\) be the smallest and sum of the remaining positive fees. The preceding completion tests either terminate or show the positive residual optimum \(B_*\) belongs to \([p_{\min},P]\). Try guesses \(G=p_{\min}2^j\) through the first one at least \(P\), setting scale \(s=\varepsilon G/(2m)\), rounded price \(\lfloor p_i/s\rfloor\), and bound \(B=\lfloor2m/\varepsilon\rfloor\). For a guess in \([B_*,2B_*]\), the true optimum fits the integer bound, and a least rounded-fee witness has true optional fee at most \(B_*+ms\le(1+\varepsilon)B_*\). Compare successful witnesses by original fees, including original positive fees that round to zero. Adding \(F\ge0\) preserves the guarantee, and the transportation witness uses the original exact capacities and margins.

The bound depends polynomially on \(1/\varepsilon\) and input length for each fixed \(h\). The number of guesses is \(O(1+\log(P/p_{\min}))\), polynomial in fee encoding length. Geometric sums, thresholds, and true fee sums use denominators dividing products of original denominators, with polynomial bit length. Scaling and rounding also uses rational data of polynomial bit length. The scheme detects exact infeasibility and handles true optimum zero before scaling.

The exact checker `check_many_hub_full_open.py` compared both cut families with their separate ordinary maximum flow tests and compared their conjunction against the full doubled transportation model on 245 rational instances with three to six hubs and 3,273 opening modes. It also tested sorted uniform prefixes, 688 grouped integer budget queries, and two FPTAS precision values per problem instance against exact enumeration.
