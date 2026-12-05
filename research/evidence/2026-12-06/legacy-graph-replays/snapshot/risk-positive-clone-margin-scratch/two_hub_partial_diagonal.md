# Common edge capacities and partial paid diagonals

Use two hubs with margins \(x,y\), no hub diagonals, and \(N\) private leaves, each adjacent to both hubs. All off-diagonal edges have one common reciprocal capacity \(C\). Leaf \(i\) has margin \(r_i\), free diagonal capacity \(c_i\), and extra opening capacity \(b_i\) if eligible. Row and column margins agree at every label. Opening fees are one. The transportation matrix for any fixed mode can be averaged with its transpose. The symmetric leaf edge total \(t_i\) then ranges between the active lower \(L_i=(r_i-c_i-b_i1_{\{i\text{ opened}\}})_+\) and upper \(u_i=\min(r_i,2C)\).

For a fixed mode, write \(T=x+y\), \(L=\sum_iL_i\), \(U=\sum_i u_i\), \(A=\sum_i(L_i-C)_+\), and \(V=\sum_i\min(C,u_i)\). Feasibility is exactly

\[
L_i\le u_i\quad(1\le i\le N),\qquad L\le T\le U,\qquad A\le\min(x,y),\qquad \max(x,y)\le V.
\]

To see this, first take \(t_i=L_i\), then allocate the required increase \(T-L\) to available portions below \(C\) before going above \(C\). This minimizes \(\sum_i(t_i-C)_+\) to \(Q=\max(A,T-V)\). The first hub load with these totals fills the interval \([Q,T-Q]\) by adding the leaf intervals \([(t_i-C)_+,\min(t_i,C)]\). The conditions above follow. All allocations can be integral when the data are integral. Filling a leaf's diagonal with the difference \(r_i-t_i\) lifts the symmetric edge loads to a transportation witness.

## Reduction

Take \(n\ge1\) positive integer SUBSET SUM weights \(w_i\), total \(W\), and target \(0\le B\le W\). Let \(a_i=w_i+1\) for the \(n\) item leaves and \(a_i=1\) for \(n\) dummies. Put \(P=\sum_i a_i=W+2n\), \(D=B+n\), and \(C=2(\max_i w_i+2)\). For each leaf implement the two active lowers

\[
l_i=C+a_i,\qquad l_i'=2a_i,
\]

by either of the following data. Both use the partial paid increment \(b_i=C-a_i\).

| Variant | Leaf margin \(r_i\) | Free diagonal \(c_i\) |
| --- | --- | --- |
| Zero free diagonals | \(C+a_i\) | \(0\) |
| Equal leaf margins | \(2C\) | \(C-a_i\) |

Every \(b_i\) is positive and \(c_i+b_i<r_i\). The leaf bound \(u_i\) is at least \(l_i\), and \(l_i'<C\). Choose hub margins

\[
x=nC+2D,\qquad y=P-D=W+n-B.
\]

All margins are positive integers and all capacities have polynomial bit length. Indeed \(n\le D\le n(C/2-1)\), \(n\le y\le P\le nC/2<x\), and \(x<2nC=V\). The upper total constraint also holds, since \(T=nC+P+D<2nC+P\le U\).

The all-closed values of \(L\) and \(A\) are \(2nC+P\) and \(P\), respectively. Their deficits are therefore \(nC-D\) and \(D\). Opening leaf \(i\) reduces these values by \(C-a_i\) and \(a_i\), respectively. The two reductions always sum to \(C\), so budget \(n\) forces exactly \(n\) openings and exactly meets each deficit. Its selected \(a_i\) sum is \(D\), which means the selected genuine weight sum is \(B\). Conversely pad any subset-sum witness to \(n\) leaves with dummies. Targets outside the allowed range are immediately rejected and can map to the fixed no instance \(w_1=2,B=1\). Feasibility of an opening set by the inequalities is a polynomial certificate.

All leaves opened is feasible. The upper constraints have already been checked, the residual above-\(C\) term is zero, and the total lower is \(2P\le nC+P+D=T\). Hence the reduction optima lie in \([n,2n]\). An FPTAS with \(\varepsilon=1/(2n+1)\) would yield a feasible cost strictly below \(\mathrm{OPT}+1\), giving the exact answer in polynomial time.

## Pseudopolynomial exact algorithm

The same algorithm applies to general integer data in this common-cap model without hub diagonals. Open every leaf with closed lower greater than its upper. Reject if any such leaf is ineligible or its open lower still exceeds its upper. Charge the forced openings, apply the mode-independent upper tests, and calculate the nonnegative residual deficits \(d_1=(L-T)_+\) and \(d_2=(A-\min(x,y))_+\) at this baseline. Each remaining eligible leaf gives a nonnegative release vector, the difference between the closed and open lower and the difference between their positive parts above \(C\). A two-dimensional capped-deficit DP stores the minimum optional opens for clipped released amounts, with one skip and one open transition per leaf. Its time is \(O(N(d_1+1)(d_2+1))\) arithmetic operations. Predecessor recovery selects an exact opening set, and the preceding leaf allocations produce an integral witness. This establishes weak NP-completeness for the claimed restrictions. The existing two-hub singleton-separator PTAS applies as well.
