# Separator-tree cuts with binary child tables

Scratch follow-up to the blockwise theorem at `4423bccc6194f8598044e345953548778da1f00c`. The input is the signed Boolean rounding problem: a finite weighted sum of unary costs, and signed clauses on distinct variables. A vertex polarity means replacing its original state \(b_v\) by \(p_v=b_v\) or \(p_v=1-b_v\). The graph is the simple clause support; all parallel signed clauses remain in the formula.

## A basic result for any supplied tree decomposition

Let \(B\) denote a bag of a rooted tree decomposition of the support graph. An adhesion \(A_{BD}=B\cap D\) is the intersection across a tree edge. Let \(U_B=\bigcup_{D\sim B}A_{BD}\), and let \(A_B\) be the adhesion to the parent (empty at the root). Assign each original unary cost to any one bag containing its variable and every clause to any one bag containing both of its endpoints. The same graph edge may have parallel clauses of different signs. Each clause remains assigned just once; assigning all its parallels together is permitted.

Suppose each bag is supplied a deletion set \(S_B\) such that all owned clauses avoiding this set have consistent polarities. Then the optimum or infeasibility can be computed by at most

\[
\sum_B 2^{|S_B\cup U_B|}
\]

local min-cuts. Each bag sends its parent a table \(M_B\) indexed by the original values on \(A_B\), with infeasible entries \(+\infty\). To compute the whole table, enumerate assignments on \(S_B\cup U_B\) once, extending every parent state in that enumeration. For each assignment every child table is fixed. The remaining owned clauses restrict to balanced binary clauses and unary pins, which have the usual cut representation. Add the finite child table entries as fixed constants and discard branches with any infeasible fixed entry. The root table has only one state.

Correctness follows from the connected-occurrence property of a tree decomposition. Removing a tree edge divides the bag tree into two parts whose variable sets intersect exactly on the adhesion. Thus conditioned child subproblems can be combined independently once their shared values are fixed by the current bag. A bag minimizes the sum of its owned costs and child table entries, subject to its owned clauses and any prescribed parent values. Every original term is counted exactly once even when several child adhesions overlap. Saving the chosen bag assignment for each finite table entry and tracing its agreement states recursively returns an exact witness. The bound counts local cuts, with table construction, lookup, polarity checks, and exact rational arithmetic as additional work. In particular the table for an adhesion of size \(a\) can have \(2^a\) entries.

## Compressing tables when adhesions have size at most two

A binary table has values \(f_{ij}\in\mathbb R\cup\{+\infty\}\) in the chosen polarized coordinates. An empty finite support proves infeasibility. Otherwise this table admits a hard/soft directed cut representation, up to unary costs and a constant, exactly when

\[
f_{00}+f_{11}\le f_{01}+f_{10}.
\]

Use extended-real addition in this inequality. With four finite entries put \(\delta=f_{01}+f_{10}-f_{00}-f_{11}\). Then

\[
f(p,q)=f_{00}+(f_{10}-f_{00})p+(f_{11}-f_{10})q
             +\delta\,\mathbf1_{p=0,q=1}.
\]

The last term is an arc from \(q\) to \(p\) of capacity \(\delta\). For a proper nonempty finite support the inequality is equivalent to closure under coordinatewise meet and join. A support that fixes one coordinate is represented by unary pins. If both coordinates vary, its only proper closed possibilities are \(\{00,11\}\), \(\{00,01,11\}\), and \(\{00,10,11\}\), represented respectively by two opposite hard implications or a single hard implication. On each proper allowed support an affine modular function can reproduce all its finite values: any at most three distinct vertices of the Boolean square are affinely independent. Necessity follows from submodularity of directed cut cost and its preservation under minimization over auxiliary cut nodes. In detail, take minimizing extensions of the two crossed states when both are feasible and apply the cut inequality to their meet and join. If either crossed state is infeasible, the extended inequality is automatic.

Simultaneously flipping both coordinates leaves the inequality equivalent, because it exchanges the two diagonal entries and the two off-diagonal entries. Hence each table restricts the XOR of its two flips to an allowed subset of \(\{0,1\}\), computed by testing one representative per parity. A single allowed parity is a labeled edge. Both allowed parities need no constraint. An empty allowed parity set is an obstruction to this termwise cut representation, with a logically infeasible table distinguished by its empty finite support. Polarity requirements of owned signed clauses are labeled edges as in the blockwise theorem. Solve the joint equations by propagation. Pair tables sharing endpoints may optionally be added entrywise before testing, including the indicator tables of owned binary clauses on that pair. This can weaken the sufficient termwise criterion while preserving the objective and clause semantics.

## Cut count with compression and fallback

At each bag start by assigning \(T_B=S_B\cup A_B\), processing each such assignment once across all parent states. Restrict all child tables and owned clauses accordingly. A zero-arity finite table is a constant. A one-arity table is an ordinary unary cost, with a hard pin for its sole finite state and infeasibility if both states are impossible. Remaining two-arity tables are eligible for the parity test above.

If the joint parity test succeeds, perform one local cut for the branch. This accounts for every remaining child adhesion without enumerating its states. In the cut, add all fixed and affine constants separately, convert each negative unary coefficient \(\lambda\) on \(p=1\) into capacity \(-\lambda\) on the source-to-vertex arc and the constant \(\lambda\), and use ordinary vertex-to-sink arcs for positive coefficients. Let \(W\) be the sum of all finite arc capacities, including the binary soft arcs. Use a hard capacity \(M>W\). Any feasible assignment gives network cost at most \(W\), and an assignment violating a hard constraint gives cost at least \(M\). This test concerns network cost alone, independently of the signed constants. Conflicting pins are detected by the same test or by inspection.

If the parity test fails, refine that branch by assigning the remaining variables in \(U_B\setminus T_B\) and use the basic result. Parity failure alone does not justify declaring the branch infeasible. In this refinement all child tables become constants and the supplied original clause deletion set suffices. Therefore the unconditional bound remains \(2^{|S_B\cup U_B|}\) per bag. If every branch is compressed or detected infeasible before a cut, the bound improves to \(2^{|S_B\cup A_B|}\). More precisely each compressed branch contributes one cut and each refined branch contributes at most \(2^{|U_B\setminus T_B|}\); they cover disjoint sets of starting assignments. In particular a successful compressed root with \(S_B=\varnothing\) uses at most one cut irrespective of its number of child adhesions. Local capacity arithmetic and the size of the network depend on the total number of remaining child terms as well as the number of owned clauses.

## A 2-connected example with many compatible adhesions

Take a central positive crown graph on \(a_i,b_i\), \(1\le i\le m\): start from \(K_{m,m}\) and remove the \(m\) port-pair edges \(a_i b_i\). All central prices are one, and \(m\ge3\). For each index attach a private positive triangle on \(y_i,z_i,w_i\) with prices \((2,2,1)\) and the two edges \(a_i y_i\) and \(b_i z_i\). An edge means the positive clause on its endpoints. The bag tree is a star: one central bag and one five-vertex child per private triangle with adhesion \(\{a_i,b_i\}\). The simple support is 2-connected. The crown contains the spanning alternating cycle given by the two matchings with cyclic shifts one and two, so removing one vertex leaves the central graph connected. At least one attachment of each remaining private piece also survives.

The private triangles are vertex-disjoint, so any global polarity deletion set has size at least \(m\). Deleting all \(w_i\) attains this: the remaining private paths have odd length between opposite central shores and the graph is bipartite. At each child, deleting its one \(w_i\) suffices. The child table on the original adhesion bits, listing entries \((00,01,10,11)\), is \((4,3,3,3)\). Both boundary bits zero force \(y_i=z_i=1\); each other boundary state permits choosing one price-two vertex and \(w_i\). A raw child table is strictly supermodular, becoming submodular upon flipping exactly one of the two adhesion bits. Thus every child table is compatible with the single central bipartition polarity. The expensive state \(a_i=b_i=0\) is feasible at the center by selecting all its other vertices, so the soft penalty cannot be dropped as a redundant term on the central feasible set. The root cut absorbs all \(m\) binary terms in one network, whereas a full-refinement algorithm would enumerate \(2^{2m}\) distinct root-interface assignments. Even among those assignments, \(2^{m+1}+m-1\) satisfy the central hard clauses: the omitted vertices are an independent set contained in either shore, or consist of the two ends of one omitted port-pair edge. Thus early removal of central-infeasible assignments still leaves exponentially many states for this full-interface enumeration. The entire compressed solve uses at most \(8m+1\) cuts. These counts describe the specified methods. In particular, a fully fixed feasible enumeration state can be evaluated without running a network.

The integer optimum is \(4m\): the shifted perfect matching in the crown requires at least \(m\) selected vertices, and each triangle costs at least \(3\). Selecting the whole \(a\) shore and every \(z_i,w_i\) attains both bounds and covers the attachment edges. These are actual rounding clauses from the bounded real system \(x_u+x_v\ge1\), \(x\in[0,1]^{5m}\), at its half-vector. That vector has cost \(7m/2\), certified by a unit-weight shifted matching on the center and row multipliers \(3/2,1/2,1/2\) on the private triangle edges \(y_i z_i,y_i w_i,z_i w_i\). Attachment edge multipliers are zero, and every row is tight at the half-vector.

## Verification

Run `python build/signed-separator-rounding-check.py`. The scratch checker compares exact rational-network cuts with direct global enumeration for small signed systems, including contradictory child polarity requirements and infeasible states. It checks every table with four entries drawn from \(\{-2,0,3,+\infty\}\) under all admissible polarities and fixed-coordinate configurations, then studies the compatible-adhesion example at greater scale. The compressed cut bound counts candidates, so in individual instances full refinement can make fewer actual min-cut calls after rejecting impossible assignments before network construction.



