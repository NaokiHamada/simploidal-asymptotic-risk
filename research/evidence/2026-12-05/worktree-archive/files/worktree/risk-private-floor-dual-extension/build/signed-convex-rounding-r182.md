# Exact convex rounding for bounded signed two-variable rows

Scratch theorem for R182. All variables and edges below are finite in number. Every row joins two distinct coordinates, signs are in `{+1,-1}`, and parallel rows are allowed. The feasible region is

\[
P=\{x\in\prod_i[\ell_i,u_i]:s_{ei}x_i+s_{ej}x_j\ge d_e\text{ for every row }e=ij\},
\]

where the finite bounds and right-hand sides are integers. The separable objective is \(H(x)=\sum_i H_i(x_i)\), with each \(H_i\) convex, continuous on its interval, and affine between consecutive integers. A fixed coordinate incurs no rounding variable or derivative in a nonzero direction.

## Theorem

Every vertex of \(P\) is half-integral. When \(P\) is nonempty, there exists a half-integral relaxed minimizer. For any such minimizer \(z\), minimizing \(H\) over the integer points of \(P\) is equivalent to minimizing it over integer points of

\[
P\cap\prod_i[\lfloor z_i\rfloor,\lceil z_i\rceil].
\]

In particular, a nonempty relaxed region with no feasible rounding in this box has no global integer feasible point. The rounding problem is a linear objective on the satisfying assignments of a signed 2-CNF formula. Its literals and the exact criterion for a cut formulation are given below.

### Half-integral vertices and optima

In a connected component of the multigraph of tight two-variable rows, each tight equation expresses an adjacent coordinate as

\[
x_j=-s_{ei}s_{ej}x_i+s_{ej}d_e.
\]

Propagating on a spanning tree expresses every coordinate as \(\pm x_a+k_i\), with \(k_i\) integral. If any coordinate is tight at a bound, \(x_a\) and then the whole component are integral. Otherwise, substitute the expressions into each remaining tight equation. The coefficient on \(x_a\) is \(0,2\), or \(-2\). A nonzero coefficient forces \(2x_a\) integral. If every coefficient vanishes, the tree multipliers give a nonzero perturbation supported in that component preserving all active equations. Slack inequalities and slack bounds remain feasible for sufficiently small steps in both directions, contradicting extremality. This argument also covers isolated vertices and parallel rows.

If \(P\) is nonempty, compactness and continuity give a minimizer. Intersect \(P\) with a closed integer-coordinate cell containing the minimizer. The objective is affine on the cell and attains its minimum at a vertex of the intersection. All the new bounds are integral, so the argument above applies.

### Clamping and feasible direction

For an arbitrary integer feasible vector \(y\), let \(q_i\) be its coordinatewise clamp to \([\lfloor z_i\rfloor,\lceil z_i\rceil]\), and set \(r=y-q\). For any row, use signed coordinates \(Z_i=s_{ei}z_i\), \(Y_i=s_{ei}y_i\), \(Q_i=s_{ei}q_i\), and \(R_i=s_{ei}r_i\) at its two endpoints. Reflection commutes with clamping because \(s_{ei}[\lfloor z_i\rfloor,\lceil z_i\rceil]=[\lfloor Z_i\rfloor,\lceil Z_i\rceil]\), interpreting interval multiplication as its image set.

The row becomes the lower sum bound \(X_i+X_j\ge d_e\). The sum of the two lower rounding endpoints is at least \(d_e\), except possibly when both endpoints are fractional and the row is tight. Indeed, fractional parts are in \(\{0,1/2\}\), the right-hand side is integral, and the floor loss is at most one. In that sole exception the lower sum is \(d_e-1\), and the only violating rounding uses both lower endpoints. If the clamp used those endpoints, both original integer coordinates \(Y_i,Y_j\) would be at most their clamps, which would violate the row for \(y\). This proves \(q\in P\).

To prove \(r\) is a feasible direction at \(z\), only tight rows and bounds need inspection. On a tight row, \(Z_i,Z_j\) are either both integral or both fractional. In the integral case \(Q_i+Q_j=d_e\), so \(R_i+R_j\ge0\). In the fractional case, suppose \(R_i=-t<0\). Then \(Y_i=\lfloor Z_i\rfloor-t\) and feasibility of \(y\) gives \(Y_j\ge\lceil Z_j\rceil+t\), so \(R_j\ge t\). The same argument holds with endpoints exchanged. If neither residual is negative their sum is nonnegative. At a tight lower or upper coordinate bound \(z_i\) is integral, \(q_i=z_i\), and \(r_i\) points inward because \(y_i\) respects that bound. Thus \(z+\epsilon r\in P\) for all sufficiently small positive \(\epsilon\).

For integral \(z_i\), convexity compares the one-sided directional derivative \(H_i'(z_i;r_i)\) with the secant from \(q_i=z_i\) to \(y_i=q_i+r_i\). For fractional \(z_i\), the slope on its rounding interval is a supporting slope at either endpoint, so the same comparison holds. This also applies at an endpoint of the original domain, since all secants and directions used are within it. Consequently

\[
H(y)-H(q)\ \ge\ \sum_i H_i'(z_i;r_i)
=H'(z;r)\ \ge\ 0,
\]

where the final inequality follows from relaxed optimality. Clamping therefore maps every integer feasible point to a feasible local rounding of no greater cost. This proves both the optimization and feasibility conclusions.

### Exact weighted clauses

For each fractional coordinate, let \(b_i=1\) choose its upper endpoint. The signed-coordinate upper-endpoint literal for a row is \(L_{ei}=b_i\) when \(s_{ei}=+1\) and \(L_{ei}=\neg b_i\) when \(s_{ei}=-1\). Exactly the tight rows with two fractional endpoints can constrain the rounding, each by \(L_{ei}\lor L_{ej}\). The total cost is

\[
\sum_i H_i(\lfloor z_i\rfloor)+\sum_{i:\ z_i\notin\mathbb Z}c_i b_i,\qquad
c_i=H_i(\lceil z_i\rceil)-H_i(\lfloor z_i\rfloor).
\]

The weights can have either sign. Integer infeasibility reduces to ordinary 2-SAT infeasibility, independent of the objective weights. Time linear in the formula size suffices for this feasibility test via strongly connected components of the implication graph. Minimum weight is a separate question. The all-positive clauses already contain general minimum-weight vertex cover: on \([0,1]^V\), minimize the balanced linear objective \(\sum_i\deg(i)x_i\) with rows \(x_i+x_j\ge1\). The half-vector is a relaxed optimum because this objective equals the sum of the constrained edge sums. The exact rounding problem is minimum degree-weighted vertex cover, and on regular graphs the weights agree. More directly, for arbitrary weights the signed clause format itself contains ordinary weighted vertex cover.

### Cut criterion and its limitation at a fractional vertex

Choose polarities \(\eta_i\in\{-1,1\}\), with \(p_i=b_i\) if \(\eta_i=1\) and \(p_i=1-b_i\) otherwise. Every clause becomes an implication exactly when

\[
\eta_i\eta_j=-s_{ei}s_{ej}\quad\text{on every clause edge}.
\]

This condition can be tested by propagating the signs in each component. Equivalently, the product of the right-hand sides must equal \(+1\) around every cycle of the clause multigraph, including a two-edge parallel cycle. A clause \(p_i\lor\neg p_j\) is represented by a directed hard arc \(j\to i\), with the source side encoding \(p=1\). If \(c_i'=\eta_i c_i\), give the arc \(i\to t\) capacity \(c_i'\) for \(c_i'>0\), or \(s\to i\) capacity \(-c_i'\) for \(c_i'<0\). The additive objective constant consists of the original floor cost, \(\sum_{i:\eta_i=-1}c_i\), and \(\sum_{i:c_i'<0}c_i'\). A hard capacity strictly greater than \(\sum_i |c_i|\) suffices because either uniform polarized assignment has finite terminal cost at most that sum and violates no implication.

These equations for the polarities are also the equations for a preserving perturbation at the tight rows. At a vertex with fractional coordinates, every connected fractional tight component therefore has an inconsistent cycle. No active bound pins a fractional coordinate, and no tight integer-RHS row joins an integral and fractional coordinate. Thus a balanced fractional component would supply a nonzero two-sided perturbation, contradicting extremality. The raw clause formula of a genuinely fractional vertex never admits this direct all-clause polarity. This includes the fractional cell vertices used in the optimum existence proof. A nonvertex half-integral minimizer or a formula simplified by fixing forced coordinates can admit the cut.

The criterion becomes exact for the whole feasible set after forced-coordinate elimination. Suppose the formula is satisfiable, substitute all globally forced truth values, and drop the satisfied clauses. The remaining variables each attain both values somewhere in the feasible set. If a same-positive clause survives in some chosen polarities, two feasible assignments can be chosen with a respective zero endpoint, so their coordinatewise meet violates the clause. A same-negative clause gives a join violation using respective ones. Conversely, implications are preserved by both meet and join. Therefore for any polarity of the remaining variables the feasible set is meet/join closed exactly when every remaining clause is an implication. Finite hard source-side cuts are closed under union and intersection, and projecting away auxiliary nodes preserves that property. Hence this is also necessary for an exact feasible-set representation by hard cuts with that polarity and optional auxiliary nodes. Fixed variables can be pinned back by terminal hard arcs. This completeness claim concerns representation of the feasible set, with no claim about algorithms that only recover its optimum. Satisfiability and direct polarity testing are linear. Eliminating every globally forced coordinate may require additional implication-reachability work.

A sufficient condition independent of the chosen witness is that the same polarity equations hold for the entire input signed graph. The tight propagation proof then makes all cell vertices integral, so the optimum can already be chosen integral. The cut criterion is more selective after forced-coordinate elimination.

## Exact examples

1. **Infeasible integer system.** On \([0,1]^2\), use \(x+y\ge1\), \(-x-y\ge-1\), \(x-y\ge0\), and \(-x+y\ge0\). Their real feasible region is the singleton \((1/2,1/2)\), and each of its four roundings violates a different clause.
2. **Fractional vertex and strict rounding gap.** On \([0,1]^3\), take \(x+y\ge1\), \(y+z\ge1\), and \(x+z\ge1\) and minimize \(x+y+z\). The relaxed optimum \((1/2,1/2,1/2)\) costs \(3/2\). The integer optimum costs \(2\). The three positive clauses have an inconsistent polarity cycle.
3. **Odd support with an exact cut.** On \([0,1]^3\), take \(x-y\ge0\), \(y+z\ge1\), and \(-x-z\ge-1\), minimizing \(x+z\). The rows force \(x=y=1-z\), so the half-vector is optimal and has feasible roundings \((0,0,1)\) and \((1,1,0)\), both of cost \(1\). The sole underlying cycle has odd length, while the polarity \((+,+,-)\) gives three implications.
4. **A fractional vertex with a cut after elimination.** On \([0,1]^3\), take \(x+y\ge1\), \(x-y\ge0\), \(x+z\ge1\), and \(y+z\ge1\), minimizing \(2x+y+z\). The half-vector is a vertex and attains relaxed cost \(2\), since \(2x\ge1\) and \(y+z\ge1\). The first two clauses force \(b_x=1\). The remaining constraint \(b_y\lor b_z\) is a cut after flipping one endpoint. Both feasible integer minima cost \(3\).

## Verification

Run `python build/signed-convex-rounding-r182-check.py`. The checker uses exact rational linear solves to enumerate vertices of integer-bounded convex cells, and independently enumerates integer feasible points, roundings, and binary meet/join closure. The proof above applies without restrictions on graph size or on the tested objective slopes.

