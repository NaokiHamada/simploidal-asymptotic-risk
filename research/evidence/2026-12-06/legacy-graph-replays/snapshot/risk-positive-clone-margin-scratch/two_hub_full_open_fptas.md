# Nonuniform fees with full opening and per-hub constant capacities

There are two hubs with equal row and column margins \(x,y\) respectively and no hub diagonals. Every leaf has equal row and column margin \(r_i\) and reciprocal edge capacity \(C_j\) to hub \(j\). At leaf \(i\) the free diagonal capacity is \(c_i\), and a full opening increases that capacity to \(r_i\) for a nonnegative fee \(p_i\) if eligible. All data can be exact nonnegative rationals. Values \(c_i>r_i\) are equivalent to \(c_i=r_i\). Zero edge capacities, ineligible sites, and zero fees are allowed. The objective is minimum fee for exact saturation.

## Geometry and preprocessing

In a fixed opening mode, transpose averaging permits symmetric transportation. Set \(u_i=\min(r_i,C_1+C_2)\) and \(l_i=(r_i-c_i)_+\). The total edge load at leaf \(i\) is in \([L_i,u_i]\), where \(L_i=l_i\) if closed and zero if open. If \(l_i>u_i\), opening is forced and infeasibility follows if the leaf is ineligible. Select forced openings at their actual fees, along with all eligible zero-fee leaves, and keep their true total fee \(F\) as a constant. Opening additional sites cannot remove feasible flow. Forced zero-fee sites contribute zero to \(F\).

With \(T=x+y\), set \(L=\sum_iL_i\), \(U=\sum_i u_i\), \(A_j=\sum_i(L_i-C_j)_+\), and \(V_j=\sum_i\min(C_j,u_i)\). A mode with \(L_i\le u_i\) for every \(i\) is feasible precisely when

\[
 L\le T\le U,\qquad A_2\le x\le V_1,\qquad A_1\le y\le V_2.
\]

For a witness, start the edge totals \(t_i=L_i\) and distribute \(T-L\) by filling available pieces below both capacity thresholds, between them, then above both. This simultaneously minimizes each \(Q_j=\sum_i(t_i-C_j)_+\) to \(\max(A_j,T-V_j)\): for each threshold the procedure prioritizes the entire available portion below it. The first hub load can then be any value in \([Q_2,T-Q_1]\) by adding per-leaf intervals \([(t_i-C_2)_+,\min(t_i,C_1)]\). Allocating the prescribed total across these intervals and setting each diagonal to \(r_i-t_i\) recovers a feasible rational transportation witness. The upper inequalities are mode-independent and are checked once.

After preprocessing the closed positive-fee eligible leaves number \(m\). Their openings have release vectors \((l_i,(l_i-C_1)_+,(l_i-C_2)_+)\). Hence exact feasibility reduces to meeting three residual deficits, each clipped below at zero, against componentwise sums of releases. Test baseline feasibility directly and return it if it works. This includes the case of a strictly positive optimum equal to the unavoidable fee \(F\). Test feasibility with all optional sites open and report infeasibility if that fails. If neither event holds, there is at least one optional positive-fee site and the residual optimum \(B_*\) is strictly positive.

## Exact integer fee budget

Let \(a=\min(C_1,C_2)\), \(b=\max(C_1,C_2)\). Reorder the last two release coordinates to thresholds \(a,b\) together with their deficits. Partition the optional leaves into three groups \(l_i\le a\), \(a<l_i\le b\), and \(b<l_i\). At fixed cardinality \(k\) and with sum \(s\) of the chosen \(l_i\), the three group release vectors are

\[
 (s,0,0),\qquad (s,s-ka,0),\qquad (s,s-ka,s-kb),
\]

respectively. Each coordinate is nondecreasing in \(s\) for fixed \(k\). The first group does not require a cardinality index. Equal or zero thresholds cause empty groups or zero threshold terms without changing the formulas.

For nonnegative integer fees and integer fee bound \(H\), run a 0–1 knapsack in each group. For each exact cardinality \(k\) and cost at most \(h\), record the largest attainable \(s\) and a representative, separately recording unattainability. The recurrence copies the skip value or appends the current item to a previous-layer state of cardinality \(k-1\) and budget \(h-p_i\); rounded zero-cost items still use the previous item layer. Drop \(k\) in the first group. Discard fees larger than \(H\). Build all tables in \(O((m+1)^2(H+1))\) arithmetic operations. For a trial cost bound \(h\le H\), enumerate the two nontrivial cardinalities and budget allowances \(h_1,h_2,h_3\) summing to \(h\). It suffices to enumerate \(h_1,h_2\), using the remainder as \(h_3\), because all tables concern cost at most their allowance. Each combined state checks the three release inequalities. Replacing each feasible selection by its maximum-\(s\) state with the same allowance and cardinality can only increase its release. These combinations decide feasibility in \(O((m+1)^2(H+1)^2)\) arithmetic operations. The feasible predicate is monotone in \(h\), allowing binary search of the least integer objective within \([0,H]\). Store predecessors for reconstruction. The arithmetic operation counts do not depend on the magnitude of the geometric data.

## Scaling rational fees

For \(0<\varepsilon\le1\), let \(p_{\min}\) and \(P\) be the minimum and total of the remaining positive fees. Baseline and all-open tests ensure \(p_{\min}\le B_*\le P\). Try guesses \(G=p_{\min}2^j\) from \(j=0\) through the first guess at least \(P\). For each use scale \(s=\varepsilon G/(2m)\), integer prices \(\lfloor p_i/s\rfloor\), and maximum integer budget \(H=\lfloor 2m/\varepsilon\rfloor\). Use the integer-budget algorithm to minimize the rounded cost within \(H\); skip any guess with no feasible mode. A positive fee rounded to zero is still charged at its exact original value when evaluating the reconstructed mode. Compare successful guesses by those true fees.

The first guess at least \(B_*\) is at most \(2B_*\). Its scaled budget contains a true optimum since \(\sum_{i\in S_*}\lfloor p_i/s\rfloor\le B_*/s\le G/s\). For the rounded minimizer \(S\),

\[
 \sum_{i\in S}p_i
 \le s\sum_{i\in S}\lfloor p_i/s\rfloor + ms
 \le B_*+ms
 \le (1+\varepsilon)B_*.
\]

Adding the forced constant \(F\ge0\) preserves the approximation factor. True objective zero is handled exactly by the preprocessing tests. The witness always uses the unrounded transportation constraints.

The number of guesses is \(O(1+\log(P/p_{\min}))\), polynomial in the fee encoding bits. The rational release sums are sums of original lower bounds and thresholds, with integer counts at most \(m\). They can share a product of the input denominators, whose bit length is at most their total encoding length. The true fee checks have the same property. Every guess and scaled floor has bit length polynomial in the encoded data and \(\varepsilon\); the doubling exponent is bounded by the input bit length plus \(O(\log(m+1))\). The budget \(H\) is \(O(m/\varepsilon)\), giving a fully polynomial approximation scheme.

The standalone checker `check_two_hub_full_open_fptas.py` ran 187 cases at each of three precisions, including rational capacities and nonuniform fees, ineligible forced failure, zero fees, positive unavoidable fees, zero edge capacities, and a fee ratio of \(2^{156}\). It also ran 1,397 integer-budget decisions and compared every result to exact transportation-flow subset enumeration.
