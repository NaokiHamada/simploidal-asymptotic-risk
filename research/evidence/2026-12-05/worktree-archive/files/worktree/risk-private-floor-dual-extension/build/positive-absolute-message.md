# Absolute conditioned prices of a positive vertex-cover child

Scratch follow-up to the characterization modulo constants. No real half-optimality hypothesis is imposed here. Choose strictly positive prices on private vertices of a loop-free graph, and count only the price of selected private vertices. Endpoint sets of edges assigned wholly to ports determine the feasible boundary D as before. No hard unary rows are used in this statement. There is a conceptual analogy with preserving optima by contraction of equal state signatures in [Krauthgamer and Rika, Mimicking Networks and Succinct Representations of Terminal Cuts](https://arxiv.org/abs/1207.6246); minimum vertex-cover costs below use a different saturated graph and an explicit treatment of private constants.

## Exact universal LP

Let D be a nonempty feasible port support, represented by the assigned port-only edges (or check it is such a support before the procedure). Index a private vertex by each nonconstant selected-pattern p:D→{0,1}. The pattern of a port i is its actual selection in the states of D; ports remain distinct, even if their patterns coincide. Join each pair of distinct private patterns, and each private pattern and port, just when at least one of the pair is selected at every state in D. Keep the prescribed port-only edges. Let W_x={p:p(x)=1} denote the designated private cover at state x. It is feasible by construction.

Use a nonnegative price w_p for each private pattern and a nonnegative scalar c. Then a finite table f on D is realizable with its absolute values if and only if the following LP is feasible:

\[
c+\sum_{p\in W_x} w_p=f(x) \quad(x\in D),
\qquad
c+\sum_{p\in T}w_p\ge f(x)
\quad(x\in D,\;T\text{ any private cover conditioned on }x).
\]

There are at most 2^{|D|}−2 private pattern vertices and |D|·2^{2^{|D|}−2} cover inequalities (for nonempty D). Listing maximal independent sets can reduce the cover list when useful, without ensuring a polynomial-size LP. The theorem concerns the explicit table and can require an extremely large graph.

**Necessity.** For each state x choose one optimum private cover in an actual realizing graph. Give each original private vertex the bit pattern of its membership in these covers. Merge vertices of each common nonconstant pattern into a vertex whose price is their total. Two such vertices of the same pattern cannot share an original edge, since some designated optimum omits both. Nonconstant groups retain all their compatible edges, initially just those inherited from the graph. Original always-selected vertices are removed and their total price moved to c. This handles edges among them and their incident edges, which will always be covered when lifting a solution. Original never-selected vertices can also be removed. Each incident edge has an always-selected private neighbor or a port selected in every state of D, otherwise the designated covers would not have been feasible.

Any conditioned cover of this quotient lifts to a feasible original one by taking its groups in whole, restoring all always-selected private vertices and omitting the never-selected ones. Thus its cost including c is at least f(x). The designated cover attains f(x). Add any missing compatibility edges and new distinct pattern vertices of weight zero to obtain the universal graph. The designated W_x is feasible and unchanged in cost. A universal cover restricts to a cover of the old quotient at the same cost, yielding the inequalities.

**Sufficiency.** The two LP conditions certify the conditioned price with the constant. Remove zero-priced private vertices and their incident edges: any cover of the remaining graph lifts by selecting the removed vertices for free, with no change of optimum. If c>0 realize it as an isolated private edge with both endpoint prices c; every minimum cover of that edge costs c independent of the ports. If c=0 omit it. All kept physical prices are then strictly positive, and no additive offset is left in the objective.

For minimum nonnegative shift use the same LP with f(x)+t in place of f(x), t≥0, and minimize t. If f is nonincreasing in selected ports and the support has the right form, feasibility follows from the earlier selector-clique realization modulo a constant; an additional isolated edge can adjust the shift upward to make it nonnegative. A finite nonnegative minimum of this feasible polyhedron is attained. Hence the set of possible shifts is the closed ray [t_min,∞). If t_min>0, any optimal solution of the displayed LP has c=0, since otherwise reducing both t and c by their common positive minimum gives a smaller feasible shift. For rational inputs the minimum and a realizing weighted graph can be rational. This LP is not a characterization for literal unit prices.

## Useful shape inequalities on omitted ports

Let g(A) be the price given omitted port set A. Allowed omitted sets are the independent sets in the port-only support graph. Enlarging omissions weakly increases g. If A∪B is allowed, the union of conditioned optimum private covers for A and B is feasible at A∪B, giving

\[
g(A\cup B)\le g(A)+g(B).
\]

With three allowed states, the coordinatewise majority T=maj(A,B,C) is allowed by closure of the positive port clauses. The private majority set of three conditioned covers is feasible at T. An internal edge omitted by that majority would have both ends omitted in one of the three covers. A neighbor of any port in T was selected in at least two of the three covers. Each private vertex of the majority costs at most half its accumulated price in the three covers. Therefore

\[
2g(\mathrm{maj}(A,B,C))\le g(A)+g(B)+g(C).
\]

More generally for q allowed omitted states choose the private vertices appearing at least r times, where 1≤r≤(q+1)/2, and let T be the ports omitted at least r times. If T is allowed, the same argument gives r g(T)≤Σ_j g(A_j). Internal edge coverage follows since two missing endpoints would have at most 2(r−1)<q appearances in total, whereas each original cover picks at least one. This yields lower bounds on the shift t when q>r directly from the inequalities. No sufficiency of these inequalities is claimed at general arity.

If g(∅)=0, positive private prices mean the private graph is edgeless. The absolute cost is then the weight of the union of private neighbor sets of omitted ports, a weighted coverage function. Conversely such a coverage function is realized by independent private vertices with the given port adjacencies.

## Small exact characterizations and examples

For two ports with full support let (a,b,c,d) denote g(∅),g({1}),g({2}),g({1,2}). Precisely the inequalities 0≤a≤min(b,c), max(b,c)≤d, and d≤b+c are necessary and sufficient. To see sufficiency put B=b−a, C=c−a, D'=d−a. When D'≤B+C use an isolated private edge of price a on each end to give the baseline, and independent private vertices with both port neighbors at price B+C−D' and single neighbors 1 and 2 at prices D'−C and D'−B. Drop zero-price terms. When D'>B+C put e=D'−B−C>0. Use a private edge of two price-e endpoints, attaching one endpoint only to port 1 and the other only to port 2. Its costs are (e,e,e,2e). Add the constant a−e via an isolated edge, and independent single-neighbor vertices at prices B,C. All prices are nonnegative because d≤b+c, and zeros can be dropped. Thus for a monotone real table on these four states the minimum nonnegative shift is max(0,−a,d−b−c).

For g=(0,0,0,2), the prior zero-baseline obstruction, the exact minimum shift is 2. Its shifted table (2,2,2,4) is realized by just a price-two private edge with different single-port attachments. The same graph shows minimum shift one for g=(1,1,1,3), an obstruction at a positive baseline.

To see that pair subadditivity is insufficient beyond two ports, use three unconstrained ports and g(A)=3/2 for all proper A, with g({1,2,3})=5/2. This is monotone and satisfies every union inequality. The majority of the three pairs is the full set, violating the majority inequality. Its minimum nonnegative shift is at least one-half. Equality is realized by a unit-price private triangle with each vertex attached to its own port: it costs two unless all three ports are omitted, which forces cost three. Thus the exact shift is one-half. With the full support and g(∅)=0, another monotone, subadditive obstruction is g(A)=1 for nonempty proper A, g({1,2,3})=2. It violates both the coverage submodularity and the majority inequality.

## Verification

Run `python build/positive-absolute-message-check.py` with SciPy available. It tests the universal LP and exact rational certificates on small tables and contrasts the two inequalities on the three-port example.

