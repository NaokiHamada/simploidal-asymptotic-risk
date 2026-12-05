# Unrestricted capacity profiles encode Set Cover

Take a symmetric complete bipartite hub–leaf support. Every vertex has the same row and column clone margin at that vertex. The hub–leaf capacities are symmetric and every hub diagonal has capacity zero. A closed leaf diagonal has capacity zero; an opened one has capacity equal to the leaf margin and costs one. Feasibility means simultaneous saturation of all row and column margins in the capacitated clone matrix.

For every Set Cover instance on a nonempty universe of \(h\) elements with \(n\) sets whose union is the universe, there is such an instance with minimum opening count equal to the minimum cover size. All margins and all hub–leaf capacities are strictly positive integers. All leaves can be given one common margin with one additional hub. With a fixed opening count, the same construction identifies minimum closed lower-demand deficit with maximum coverage.

## Construction and saturation equivalence

Pad by one empty set if needed so that \(n\ge 2\). Put \(B=n+1\), and give each element \(j\) one hub and each set \(S_i\) one leaf. Set
\[
 C_{ji}=\begin{cases}
 B & j\in S_i,\\
 1 & j\notin S_i,
 \end{cases}
 \qquad
 r_i=\sum_{j=1}^h C_{ji},
 \qquad
 H_j=\sum_{i=1}^n C_{ji}-B.
\]
If element \(j\) occurs in \(d_j\ge1\) sets, \(H_j=(d_j-1)B+n-d_j>0\). The leaf and hub margins are \(r_i\) and \(H_j\). All capacities and margins are polynomially bounded in the size of the incidence input.

Transpose averaging gives a symmetric clone witness for each feasible fixed choice of open leaves. In a symmetric witness, a closed leaf must saturate every incident hub–leaf edge because the sum of those capacities equals its margin. At hub \(j\), the entries across the open leaves must consequently drop by a total of \(B\) from their capacities. If none of the opened sets contains \(j\), their capacities sum to at most \(n<B\), so the hub margin is impossible. Conversely, if the opened sets cover the universe, choose one opened set containing each element \(j\). Decrease its edge at hub \(j\) by \(B\) and leave every other hub–leaf edge at its capacity. Assign the symmetric transpose and place each opened leaf's total decrease on its diagonal. The decrease is at most the leaf margin, and all simultaneous row and column margins are satisfied.

A balancing hub gives identical positive leaf margins. Take any integer \(R>\max_i r_i\), give the new edge at each leaf capacity \(R-r_i>0\), change all leaf margins to \(R\), and assign the new hub margin \(\sum_i(R-r_i)\). Its diagonal is zero, so its edges are saturated in any feasible witness. Removing them recovers the old instance, and conversely every old witness can extend by filling those edges. Dividing the whole instance by \(R\) gives unit leaf margins with rational input.

The decision problem is in NP by guessing the opening set and checking a capacitated clone flow in polynomial time. The construction gives strong NP-completeness already with identical leaf margins, unit activation fees, and all integer capacities and margins polynomially bounded. Its exact preservation of opening count also transfers the Set Cover lower bound of \((1-\varepsilon)\log h\) for every fixed \(0<\varepsilon<1\), under \(\mathrm P\ne\mathrm{NP}\). Here the cited hardness is formulated in instance size, and the universe size \(h\) is at most that size. Ordinary Set Cover greedy gives \(H_h\) on the constructed family from the known incidence data. [Dinur and Steurer, Analytical Approach to Parallel Repetition, Corollary 1.5 and Section 6.2](https://www.dsteurer.org/paper/productgames.pdf)

## Fixed-cardinality lower-demand deficit

For opening set \(A\), send flow from the hubs to the closed leaves, with hub supplies bounded by \(H_j\), the same edge capacities \(C_{ji}\), and sink capacity \(r_i\) at each closed leaf. Define \(D(A)\) as the total closed margin less the maximum flow. The leaf sink capacities impose no additional restriction because each equals the total incident capacity. Each hub independently sends \(\min(H_j,\sum_{i\notin A}C_{ji})\). Thus
\[
 D(A)=\sum_{j=1}^h\left(B-\sum_{i\in A}C_{ji}\right)_+
     =(B-k)\left(h-\left|\bigcup_{i\in A}S_i\right|\right) \quad (|A|=k).
\]
The balancing hub contributes zero by construction. Thus at each fixed \(k\), best deficit equals \(B-k\) times the minimum number of uncovered elements. The same optimum holds with an at-most-\(k\) opening limit, because opening more leaves cannot increase the deficit. The equality concerns the deficit and its exact optimum, and by itself makes no multiplicative approximation statement about the deficit.

## Exact checks

The independent checker compares all opening sets against capacitated max flow on the directed clone network, separately checks the deficit formula by hub-to-leaf max flow, and constructs and validates each feasible symmetric witness. It covers all 343 admissible ordered three-set, three-element incidence matrices, and 120 seeded families, in both margin variants. The total is 8,344 opening modes and 3,682 constructive witnesses. These totals exclude the explicit hand case shown separately in the output.

