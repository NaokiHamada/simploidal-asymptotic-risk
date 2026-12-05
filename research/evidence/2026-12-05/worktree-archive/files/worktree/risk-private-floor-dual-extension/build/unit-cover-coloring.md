# Unit-price cover messages encode graph coloring

Scratch follow-up to the unit-price recognition and scale gaps. The result concerns integer conditioned vertex-cover prices at an absolute baseline. There is no hypothesis on half-optimality.

## Omission table

Let H be any finite simple graph on n vertices and m edges, with an arbitrary orientation of each edge for bookkeeping. Make one port X_i per vertex, one Y_ij per oriented edge, and a port Z. In the graph of *allowed omitted pairs*, join each Y_ij only to X_i and X_j, and Z to every other port. The actual prescribed port-only positive edges are all complementary pairs. The allowed omitted sets are cliques of the omitted-pair graph. Without Z these are the empty set, singleton ports, and the two incidence pairs per edge. With Z they are exactly these sets with Z adjoined. Thus there are 2(1+n+3m) finite table entries.

Define g on these sets: the empty state costs zero, non-Z singletons cost two, the incidence pair {X_i,Y_ij} costs two while {X_j,Y_ij} costs three, and every allowed set containing Z costs four. All these tables are weighted-realizable with positive rational prices. To see this take r=max(2,ceil(log2(n+1))) and independent private atoms indexed by v∈F₂^r, each at price 4/2^r. Select n distinct nonzero linear forms ℓ_i. Attach X_i to atoms where ℓ_i(v)=1, copy this attachment to Y_ij for its first endpoint i, and attach Z to every atom. Each linear form is balanced, and any two distinct such forms are linearly independent, so each pair has exactly 2^{r−2} common one states. The forced neighbor unions therefore have the stated prices. There are O(n+1) atoms.

## Recognition at unit scale and at fixed scales

For every positive integer t, let J_t have as vertices the 2t-subsets of a fixed 4t-element set, joining two sets if their intersection has size t. The table t g is unit-price realizable exactly when H admits a homomorphism to J_t.

Indeed zero cost at the empty omission forces the private graph edgeless, as a nonempty private edge would have positive minimum cover cost. For any port V, let N(V) be its private neighbors. The anchor state {Z} forces |N(Z)|=4t; the state {Z,V} forces N(V)⊆N(Z) for all other ports. Each N(X_i) has size 2t. The incidence pair with cost 2t forces N(Y_ij)=N(X_i), because both have size 2t. The pair of cost 3t forces |N(X_j)∩N(X_i)|=t. Thus these X-neighborhoods define the homomorphism. Conversely take an independent private set of 4t unit vertices indexed by the universe of J_t, give the ports exactly the prescribed neighborhoods from a homomorphism, copy the first endpoint to each edge port, and give Z all private neighbors. Check singletons and incidence pairs by their union cardinalities. Every feasible state containing Z forces all 4t private vertices, including the triples. This realizes t g exactly.

For t=1 the six two-subsets of four points split into the three complementary pairs. Two sets have intersection one exactly when their complementary classes differ. Hence J_1 is K_{2,2,2}, homomorphically equivalent to K_3, and unit-price recognition in this family is equivalent to three-colorability. The NP-completeness uses for example the classical [Stockmeyer planar 3-colorability hardness](https://doi.org/10.1145/1008293.1008294). A recognition certificate within the family is the list of the X-neighborhoods of size two, with at most four actual private vertices needed. The reduction is polynomial when the table is encoded by the finite entries and prescribed pure-port graph. Explicitly writing all infinite entries on the Boolean cube would be exponential in the number of ports, and is not the encoding for this statement.

For each fixed t the same reduction gives NP-completeness even for this scaled family by the [Hell–Nešetřil fixed loopless target theorem](https://doi.org/10.1016/0095-8956(90)90132-J). The target J_t has a triangle: partition the universe into four t-element blocks A,B,C,D and use A∪B,A∪C,A∪D. Hence it is nonbipartite and loopless. For fixed t the certificate per port has constant size and all listed costs are bounded constants. This does not assert NP membership for a scale encoded in binary and supplied as part of the input, or for general table recognition beyond this family.

A triangle H is feasible at t=1, using for example {1,2}, {1,3}, {1,4}. For H=K_4, t=1 fails and t=2 is feasible by choosing four distinct nonzero forms on F₂³ and using its eight atoms as unit-price vertices. Isolated vertices of H impose no edge condition and do not affect the equivalence.

## Verification

Run `python build/unit-cover-coloring-check.py` in the scratch worktree. It exhaustively checks small base graphs by independent graph color certificates and J_1 homomorphism search, checks the finite-field certificate on every listed state, and explicitly validates the triangle and K4 scale cases.

