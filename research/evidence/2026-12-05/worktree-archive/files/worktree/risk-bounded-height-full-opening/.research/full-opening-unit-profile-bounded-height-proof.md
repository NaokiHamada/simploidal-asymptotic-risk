# One hub with unit capacities and rational activation fees

Take an X3C instance with a nonempty universe U of size m, M≥1 distinct triples T_1,…,T_M, and each element in some triple. A missing element can be recognized in polynomial time. For exact-cover hardness one may use this restricted class, or map a missing element to a fixed covered-universe instance with no exact cover. X3C is the problem of choosing disjoint triples that cover U. [Garey and Johnson, Computers and Intractability, problem SP2](https://archive.org/details/computersintract0000gare)

Choose distinct primes p_e > max(M,3), one for each element. All can have polynomial magnitude. For a short elementary bound, with K=max(M,3)+m, the central binomial coefficient gives
\[
 \frac{2^{2s}}{2s+1}\le {2s\choose s}\le (2s)^{\pi(2s)}.
\]
The first inequality follows because the largest of the 2s+1 binomial coefficients is central. For the second, the exponent of p in the central coefficient is at most floor(log_p(2s)), since each floor-difference in the factorial valuation is 0 or 1. With s=K^2, this shows that π(2K²)≥K for K sufficiently large. The finitely many smaller cases have a fixed constant bound. There are at most max(M,3) primes at or below that threshold, so the first m primes above it can be found by a polynomial-size sieve.

Make optional weights \(w_i=\sum_{e\in T_i}1/p_e\) for the triples and optional weights \(w_e=1-1/p_e\) for the element fillers. Each weight is strictly between zero and one. A triple weight has denominator dividing the product of three polynomially bounded primes, and its reduced numerator is smaller than its denominator. Filler weights have just one of these primes as denominator. These per-number bounds are preserved by complementation.

If a subset of the weights sums to m, write t_e for its number of selected triples containing e, and f_e∈{0,1} for the filler choice. Its sum is
\[
 \sum_e f_e+\sum_e(t_e-f_e)/p_e.
\]
Multiply its equality to m by the product of the p_e and reduce modulo an individual p_e. The only possible remaining term forces t_e≡f_e mod p_e. Since 0≤t_e≤M<p_e and f_e∈{0,1}, one has t_e=f_e at every element. The sum is now the number of selected fillers. Equality to m therefore forces every filler and an exact cover of U. Conversely the fillers together with any exact cover sum to m.

Create one optional leaf of margin and opening fee w for each weight. Give it a separate complementary ineligible leaf of margin 1−w. All margins apply to both clones at their vertices. Each leaf's edge to the sole hub has symmetric capacity 1. Every free diagonal is zero, the hub has no diagonal, and opening an eligible leaf makes its full diagonal available. With N=M+m optional/ineligible pairs, the all-closed lower bound totals N, and the hub margin is H=N−m=M>0. The upper flow can supply H since total leaf margin is N, each individual leaf margin is below 1, and edges have capacity 1. The lower flow can serve all closed leaves exactly when their total margin is at most H, because there is just one hub. Equivalently the opened weights must sum to at least m. A constructive witness starts with each closed edge at its leaf margin, then sends enough remaining hub supply to arbitrary open leaves up to their margins. Allocate each open leaf's remaining margin on its diagonal. Opening every eligible leaf works because the weights sum to m+sum_e(d_e−1)/p_e≥m, where d_e is its incidence count.

The fee of an opening set is its weight sum. Thus fee at most m and feasibility are simultaneously possible exactly when the X3C cover exists. All per-input numerators and denominators, including the integer fee cap, are polynomially bounded even if encoded in unary separately. The exact decision problem is in NP by summing rationals and checking a proposed mode, or by clone max flow. This establishes NP-completeness with that bounded-height input restriction. It does not require exponentially large individual numbers.

A common denominator can still be exponential in size as a number, although it has polynomial bit length. Exact optimum fees can have exponentially small arithmetic spacing, so the reduction does not rule out a fee-approximation FPTAS. In this one-hub case it is minimum knapsack with exact rational relief and fee. Cost rounding with maximum exact rational relief in each table entry, as in the existing full-opening one-hub FPTAS, is compatible with the hardness. No separation between the optimum fees of yes and no instances is used here.



## Optional restrictions

Every leaf may be eligible. Give each complementary leaf fee \(m+1\), which rules out opening it under the fee cap \(m\), and keep the original amounts for the optional weights. Every eligible opening can still be taken, and exact decision is unchanged.

To give the sole hub margin exactly one, divide every margin, fee and fee cap by \(H=M\). Keep unit edge capacities since each scaled leaf margin is at most one. The original and scaled feasible choices correspond both ways since capacity on a leaf edge already follows from that leaf's clone margins. Scaling increases each denominator by at most the polynomial factor \(M\).

Even before scaling, the denominators of the filler fees are the distinct primes \(p_e\). Thus their common denominator is at least \(\prod_e p_e\), which is exponential in \(m\) as a number. [Primary reduction to X3C in Garey and Johnson, Section 3.1.2 and SP2](https://perso.limos.fr/~palafour/PAPERS/PDF/Garey-Johnson79.pdf)

