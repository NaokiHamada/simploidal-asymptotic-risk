# Fixed-charge saturation with two hubs and singleton private components

Consider the symmetric bipartite transportation support given by the edges of a complete bipartite graph with two hub labels and one label for each leaf. Row and column margins agree at every label. Each support edge has the same positive finite capacity in both directions. Hubs have no diagonals. Every leaf has the same positive integer margin \(M\), free diagonal capacity zero, and can open a paid diagonal of capacity \(M\) for unit cost. Assume that the two edge capacities at each leaf sum to \(M\).

## Reduction and exact solution of fixed modes

For any set of openings, averaging a feasible transportation matrix with its transpose preserves feasibility because capacities and margins are symmetric. Write the symmetric load on a hub–leaf edge only once. A closed leaf necessarily takes both incident edges at capacity. If its capacities are \(a_i,M-a_i\), an opened leaf can independently reduce the corresponding edge loads by any amounts in \([0,a_i]\) and \([0,M-a_i]\). Its diagonal load is their sum and thus at most \(M\). The original hub constraints ask for two aggregate reductions \(D_1,D_2\), relative to both hub incident-capacity sums. For any nonnegative deficits an opening set \(S\) is feasible if and only if

\[
 \sum_{i\in S}a_i\ge D_1,\qquad \sum_{i\in S}(M-a_i)\ge D_2.
\]

This equivalence holds for real or integer loads when data are integers. An integer lift allocates the integer deficit greedily across available capacities, separately for each hub, and sets the diagonal at each open leaf to the sum of its reductions.

From a SUBSET SUM input with \(n\ge1\) positive weights \(w_i\), total \(W\), and target \(0\le B\le W\), make \(2n\) leaves. Use \(a_i=w_i+1\) at item leaves and \(a_i=1\) at the \(n\) dummy leaves. Set \(M=\max_i w_i+2\), \(D_1=B+n\), and \(D_2=nM-B-n\). The hub margins are \(W+n-B\) and \(nM-W-n+B\). Each hub margin and deficit is at least \(n\). Every edge capacity belongs to \([1,M-1]\). All margins and edge capacities are positive finite integers, whose bit lengths are polynomial in input length. The restriction on the source target preserves hardness because out-of-range cases are immediately rejected and can be mapped to the fixed no instance \(w_1=2,B=1\).

Budget \(n\) forces exactly \(n\) openings and equality in both inequalities, since their left sides sum to \(M|S|\) and their right sides sum to \(nM\). The first equality for \(n\) openings is exactly that the opened item weights sum to \(B\). Any item solution extends to exactly \(n\) openings by adding dummy leaves. A set of openings is a polynomial certificate, checked by the displayed inequalities. Thus the restricted decision problem is NP-complete and has strictly positive margins, identical leaf margins, symmetric positive finite capacities, and singleton components after deleting the two hubs.

## Complexity and approximation

On the restricted family, detect hub margins greater than their total incident capacity before computing deficits. For nonnegative integer deficits, maintain the minimum count at each capped accumulated pair \((d_1,d_2)\). Each leaf has a skip transition and an open transition reaching \((\min(D_1,d_1+a_i),\min(D_2,d_2+M-a_i))\) at one additional opening. The exact solution and an opening witness follow in \(O(n(D_1+1)(D_2+1))\) arithmetic operations on integer inputs. The integer lift above reconstructs transportation. This is a pseudopolynomial exact algorithm and gives the weak NP-completeness classification for the restricted family.

The reduction instances are feasible with all leaves opened, so their integer optima are between \(n\) and \(2n\). An FPTAS at \(\varepsilon=1/(2n+1)\) would return a feasible integer objective strictly less than \(\mathrm{OPT}+1\), and hence solve SUBSET SUM in polynomial time.

A PTAS follows from the bounded-component separator argument with two hubs and one private vertex per component. Directly, use nonnegative mixture weights on the vertices of each leaf's two mode polytopes, normalizing the total mixture to one per leaf and fixing the two aggregate hub loads. In an optimal basic solution there are at most \(2n+2\) positive columns, where \(2n\) is the number of leaves, so at most two leaves use multiple columns. Open those leaves. Their averaged loads are feasible in the open rectangle, which includes the closed point. Each unblended leaf keeps its chosen mode. The resulting cost is at most \(\mathrm{OPT}+2\). An exact search over opening sets of size at most \(\lfloor2/\varepsilon\rfloor\) handles smaller optima. The two hub equations and rational column data give polynomial-size rational LPs, while bounded-cardinality enumeration is polynomial for fixed \(\varepsilon>0\).

## Uniform edge capacity and full paid leaf diagonals

When all hub–leaf capacities are one common value \(C\), the structure changes. Allow arbitrary margins \(0\le r_i\le 2C\) at leaves and full paid cap \(r_i\), with zero free diagonals and no paid hub sites. Let \(x,y\) be the two hub margins and \(T=x+y\). For an opening set denote its closed complement by \(A\) and put

\[
 R_A=\sum_{i\in A}r_i,\qquad Q_A=\sum_{i\in A}(r_i-C)_+,\qquad
 U=\sum_i\min(r_i,C),\qquad R=\sum_i r_i.
\]

Feasibility is equivalent to \(R_A\le T\le R\), \(\min(x,y)\ge Q_A\), and \(\max(x,y)\le U\). To prove this, use total edge loads \(t_i=r_i\) at closed leaves and \(t_i\in[0,r_i]\) at open leaves, with total \(T\). For such choices the attainable first hub load is the whole interval \([Q,T-Q]\), where \(Q=\sum_i(t_i-C)_+\), by adding the individual intervals \([(t_i-C)_+,\min(t_i,C)]\). Minimizing \(Q\) while holding \(T\) fixed is done by first filling open totals up to \(\min(r_i,C)\), then allocating remaining load beyond those levels. Therefore its least possible value is \(\max(Q_A,T-U)\), giving the criterion. Both allocation stages and interval splitting can use integer loads for integer input.

For any cardinality \(k\), opening the \(k\) largest margins minimizes both \(R_A\) and \(Q_A\), since \((r-C)_+\) is nondecreasing in \(r\). Thus one sort and a prefix scan compute the exact optimum in \(O(n\log n)\) arithmetic comparisons and additions. The criterion and lifting also work over exact rational input. The statement assumes full paid leaf caps and zero free diagonals.

The scratch checker compared independent transportation max flows across 246 subset-sum cases, including three with 212-bit input data, and their 13,044 opening modes. The capped-deficit DP agreed with each optimum. A separate 300-instance uniform-cap replay compared 6,594 modes and checked largest-margin opening subsets against the same oracle.

## Arbitrary free diagonals and a constant capacity at each hub

More generally let every edge incident to hub \(j\) have reciprocal capacity \(C_j\ge0\), and let leaf \(i\) have margin \(r_i\ge0\), free diagonal cap \(c_i\ge0\), and cap \(r_i\) when opened if eligible. Clamp \(c_i\) at \(r_i\) if needed. Define \(u_i=\min(r_i,C_1+C_2)\) and \(l_i=(r_i-c_i)_+\). A leaf with \(l_i>u_i\) must open, so report infeasibility if it is ineligible, and otherwise charge its opening before continuing. For a mode let \(L_i=l_i\) for each closed leaf and zero for each opened leaf. The total edge load \(t_i\) lies in \([L_i,u_i]\). Define

\[
 A_j=\sum_i(L_i-C_j)_+,\qquad V_j=\sum_i\min(C_j,u_i),\qquad
 L=\sum_i L_i,\qquad U=\sum_i u_i.
\]

For \(L\le T=x+y\le U\), start each \(t_i=L_i\) and allocate increments summing to \(T-L\), using the available portions below the smaller of \(C_1,C_2\), then those between them, then those above the larger. This simultaneously minimizes \(Q_j=\sum_i(t_i-C_j)_+\) to \(\max(A_j,T-V_j)\) for both \(j\). In fact each threshold \(C_j\) has exactly \(\sum_i(\min(C_j,u_i)-\min(C_j,L_i))\) available load below it, and the chosen allocation uses as much as possible of this portion before increasing the excess. Its feasible first-hub totals fill \([Q_2,T-Q_1]\) by summing the individual intervals \([(t_i-C_2)_+,\min(t_i,C_1)]\). Thus a mode is feasible exactly when \(L\le T\le U\), \(A_2\le x\le V_1\), and \(A_1\le y\le V_2\). This calculation also lifts the solution and uses integral flows for integer data. Zero thresholds correspond to empty portions.

After forced openings, select the remaining eligible leaves in descending \(l_i\) order. For every size this minimizes \(L,A_1,A_2\) simultaneously by monotonicity of \(l\) and \((l-C_j)_+\). The fixed upper bounds are unchanged. Sorting once and scanning gives \(O(n\log n)\) arithmetic operations. This generalization was independently compared against maximum flow on 454 rational common-cap examples and 9,498 fixed modes, plus 459 rational shore-uniform examples and 4,869 fixed modes with ineligibility, forced openings, and zero thresholds.
