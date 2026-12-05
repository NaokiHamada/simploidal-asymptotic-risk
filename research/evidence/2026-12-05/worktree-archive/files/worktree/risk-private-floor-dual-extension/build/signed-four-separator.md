# Four effective bits: exact cut recognition and a small construction

Scratch follow-up to single-polarity and long-adhesion compression. The finite four-variable characterization is due to [Živný, Cohen, and Jeavons, *The Expressive Power of Binary Submodular Functions*](https://doi.org/10.1016/j.dam.2009.07.001), journal Theorems 16 and 22 and Corollary 19. The arXiv version uses different theorem numbering. The point here is to use this known criterion and its fan cone as an explicit recognizer and network constructor for a separator table, including infeasible entries.

## Exact finite test

For a nonempty extended separator table, first polarize using the earlier support and finite-extension XOR tests, on the representative coordinates after any certified grouping and pins. Reject if those tests fail. If four free coordinates remain, test one polarized finite Hamming extension F; the earlier invariance theorem allows any consistent polarity. Write its Möbius coefficients as

\[
a_A=\sum_{B\subseteq A}(-1)^{|A\setminus B|}F(1_B),\qquad
F(x)=\sum_{A\subseteq[4]} a_A\prod_{j\in A}x_j.
\]

Its 24 submodularity inequalities, four per pair {i,j}, are

\[
a_{ij},\quad a_{ij k}+a_{ij},\quad a_{ij\ell}+a_{ij},\quad
a_{ij}+a_{ij k}+a_{ij\ell}+a_{1234}\ \le 0,
\]

where {k,ℓ} is the complement pair. In addition check the six ordered Sep inequalities

\[
a_{ij}+a_{k\ell}+a_{ijk}+a_{ij\ell}\le0.
\]

The complementary pair plays a different role in its two orders: both ij with kl and kl with ij must be tested. Theorem 22 proves these conditions sufficient and necessary for a finite Boolean table to be expressible by binary submodular costs. Those costs are exactly cut terms with unaries and constants after minimization over hidden variables. Thus the test is exact for finite graph representability. If successful, combine the finite network with the hard support representation from the Hamming extension theorem. Cases of fewer free coordinates can use the corresponding ternary or binary representation.

## Constructing an admitted network

Theorem 16 provides a fan cone. To avoid dependent affine directions, use just the eleven coefficients indexed by subsets of size at least two. Generate each upper fan by a nonempty family of distinct pairwise incomparable subsets I_1,…,I_r of [4] such that every pair union equals U, the union of the family. Singletons in this family enumeration mean a family with one set, of any size. Its value is −2 if x contains U, −1 if x contains some I_j but not U, and zero otherwise. Equivalently its polynomial is

\[
(r-2)\prod_{i\in U}x_i-\sum_j\prod_{i\in I_j}x_i .
\]

Include the lower fans by complementing all bits. The constant empty-family fan is unnecessary after affine normalization. Deduplicate the eleven-coordinate vectors and omit zero vectors. Direct mask enumeration finds 86 upper families including affine ones and 96 distinct nonzero projected vectors after both polarities. These are all candidate generators, not a claim about the number of extreme rays. Build an eleven-row feasibility LP with a nonnegative multiplier for each vector and equality to the interaction coefficients of F; reconstruct the remaining affine part separately. By conic Carathéodory one can use at most eleven nonzero fan multipliers (a linear dependence among more active generators permits reducing their support while preserving the sum). For rational tables the feasibility witness and coefficients may be rational, and no LP is needed to recognize a table via the inequalities above.

Here is a small explicit network per generator. For r=1, a negative product uses one auxiliary. For r=2, the expression is the sum of two negative products, using at most two auxiliaries. For r≥3, the missing blocks B_j=U\I_j are nonempty and pairwise disjoint, since any pair union is U. Let K=U∖(⋃_j B_j) denote the common coordinates. For each singleton missing block let z_j be its sole visible bit. For a larger block introduce a bit z_j with hard arcs z_j→x_i for all i in B_j. With a trigger bit t minimize

\[
t\left(r-2-\sum_j z_j+2\sum_{i\in K}(1-x_i)\right).
\]

Each proxy appears with coefficient −t, so for fixed t it may be set to the largest feasible value, the product of its block. If a common coordinate is zero, the bracket is nonnegative. Otherwise it equals the number of unsatisfied missing blocks minus two. The minimized costs are therefore exactly the fan's −2, −1, or zero. Every quadratic coefficient is nonpositive. There are at most two auxiliaries overall in arity four, since at most one among three or more disjoint nonempty blocks can contain multiple coordinates. For a lower fan complement every visible and hidden bit, equivalently reverse the cut with terminal exchange. Thus at most 22 auxiliaries suffice using this direct fan construction for admitted four-bit terms, without seeking the smallest network. All hard arcs, including those enforcing the finite support, use the existing capacity threshold relative to the combined finite arcs. Some admitted terms need much less; for example a negative fourfold product uses one auxiliary.

In a bag with adhesions of at most four effective bits, these tests extend the termwise compression route. One cut evaluates a branch when all its reduced tables have compatible polarities and pass the finite test. If a term fails, full-interface refinement still works, subject to the existing available deletion set; this is not an infeasibility certificate or a claim that different terms cannot cancel. Certified grouping is only needed to avoid forming an initially larger table. Local network bounds count extra nodes per admitted term and do not include the cost of obtaining the child values.

### Preferred small constructor from the published version

The final journal version of [Ramalingam, Russell, Ladický, and Torr](https://doi.org/10.1016/j.dam.2016.11.022), Theorem 2 and Fig. 4 ([author manuscript](https://www.robots.ox.ac.uk/~tvg/publications/2017/DAMFinal.pdf)), gives a sharper two-auxiliary realization. Do not take the arXiv's fixed-threshold-only wording: the journal uses a forward pattern (choose z_f=1 when at least three visible bits are one) and a second pattern chosen from 19: the backward pattern (choose one when at least two are one), plus 18 intermediate patterns obtained by excluding either a single two-element state or two two-element states sharing one element. The exclusions leave all higher-cardinality states selected.

This yields at most 19 tiny feasibility problems. For a candidate pair of patterns, write an unrestricted constant and six unary coefficients, and 15 nonpositive pair coefficients on the four visible and two auxiliary bits. Require the resulting quadratic to equal the target at the prescribed auxiliary assignment for each visible state, and to be at least the target at the other three auxiliary assignments. That is 22 coefficients, 16 equalities, 48 value inequalities and the coefficient sign conditions. The primary theorem guarantees at least one template for every table passing Sep and submodularity. Conversely any exact feasible quadratic certifies the network, independently of that guarantee. It converts to arcs directly, and the hard support indicator for an extended table needs no further auxiliary. The fan LP remains a constructive alternative with its own simpler per-generator proof.

In the exact replay the 19-template approach yielded rational verified quadratics for all 96 normalized fans and 328 further distinct nonzero admitted tables. Six individual fan directions and 34 tested tables in total were handled by intermediate templates after numerical infeasibility of the default template. The implemented test uses exact verification of positive witnesses and does not present numerical infeasibility alone as a proof.


## A genuine signed rounding obstruction

The primary paper's θ_1100 has entry −1 at 0000 and 1111, entry +1 at 1100, and zero elsewhere. It is submodular. Its Möbius coefficients include a_12=0, a_34=−1, a_134=a_234=1. The Sep inequality for ij=34, kl=12 has left side 1. The pair graph of strictly negative slices is connected (in fact each pair has such a slice), so only no flip or the simultaneous global flip can make this full table submodular. Complementing all bits preserves cut representability and maps this table to θ_0011. Thus neither polarity gives a cut. The example also occurs as the child message of an actual signed convex rounding instance, rather than requiring an arbitrary unrelated cost table.

Use four port bits x, two private reward bits u,v, and four mismatch reward bits y_i. The implications u→(x_i=0) and v→(x_i=1) for all i allow the two endpoint bonuses. Write ℓ_i(x_i) for the mismatch literal with respect to t=1100, so ℓ_i=1−x_i for i=1,2 and ℓ_i=x_i for i=3,4. Impose y_i→ℓ_i and pairwise at-most-one clauses among the y_i. The child pays 1−u−v−Σ_i y_i. Conditioned on x, the best reward from u,v is one exactly at either endpoint, and from the y_i it is one exactly outside t. The child table is therefore θ_1100.

In the real unit box use linear signed gate rows (corresponding literal)−(reward bit)≥0, and y_i+y_j≤1. Give the parent the linear affine cost Σ_i ℓ_i. Give each endpoint implication row multiplier 1/4 and each mismatch gate multiplier one. Summing those rows yields the whole cost 1+Σ_iℓ_i−u−v−Σ_i y_i, including its constant. Thus the half-vector, tight on every row, is an optimal relaxed point with cost zero. After conditioning on integral ports the total cost is θ_1100(x)+d_H(x,t), whose minimum is one. The four-bit nonrepresentability is specifically of the conditioned child, or equivalently of that table plus a modular parent cost.

For a simple admitted example, give a private positive triangle unit costs and attach each of four port bits positively to every private vertex. Its conditional cost is 3−pqrs, representable with one auxiliary, and it is genuinely quartic. In the earlier central matching construction use a shore of size 4r partitioned into port quadruples, with one such attached triangle each, and an opposite shore of the same size. The integer optimum is 6r and the half-vector relaxed optimum is 11r/2, by matching and triangle lower bounds. Every root port state satisfies the central clauses after selecting the opposite shore, yet one cut suffices at the root instead of enumerating the 2^(4r) compatible interface states.

## Verification

Run `python build/signed-four-separator-check.py` with SciPy available. The checker audits the fan numbers and gadgets by exact enumeration, compares the coefficient test to the fan feasibility system, exactly certifies the recovered rational fan witnesses, and independently enumerates the signed obstruction and its half-vector lower bound.


