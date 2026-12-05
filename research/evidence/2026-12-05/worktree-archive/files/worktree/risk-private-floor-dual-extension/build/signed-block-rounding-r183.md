# Blockwise polarity deletion for exact signed rounding

Scratch follow-up to R182. Consider Boolean variables \(b_v\), an additive objective \(C+\sum_v c_vb_v\), and clauses each consisting of a disjunction of two signed literals on distinct variables. The weights may be negative. The simple support graph joins the two variables of every clause. Keep every signed clause on its support edge even when several share endpoints.

For every block \(B\) of the support graph, suppose we are given a deletion set \(S_B\) of its vertices. A bridge is a two-vertex block. Assume that the clauses of \(B\) avoiding \(S_B\) admit polarities \(\eta_v\in\{+1,-1\}\) with

\[
\eta_u\eta_v=-s_{eu}s_{ev}
\]

for each remaining clause \(e\) on \(u,v\), where \(s=+1\) denotes a positive literal. Different blocks can use different polarities at a shared variable. This is a checkable hypothesis on the supplied sets. Finding such sets is a separate problem.

## Theorem

The exact weighted optimum and one minimizing assignment, or infeasibility, can be found by local cuts on the blocks. In a connected component with edges, root the block–cut tree at any block. The root uses at most \(2^{|S_B|}\) cuts. A nonroot block with parent articulation \(a\) uses at most

\[
2^{|S_B|+\mathbf{1}_{a\notin S_B}}
\]

cuts across both parent states. The optimum over the whole formula is the sum of its connected-component optima and \(C\), with infeasibility if any component is infeasible. Isolated variables are minimized directly.

## Exact messages and ownership

Write the vertex cost as \(w_v(t)=c_vt\) for truth value \(t\), or use any finite pair of costs \(w_v(0),w_v(1)\). Give every non-articulation vertex to its sole block. Put an articulation's cost exclusively at its articulation node, and assign every clause to the block of its support edge. Message states are always the original truth values, independent of any block's cut polarity.

For an articulation \(v\) with child blocks \(D\), define

\[
A_v(t)=w_v(t)+\sum_D M_D(t).
\]

Here \(M_D(t)\) is the optimal cost below block \(D\) conditional on its parent articulation taking \(t\). It excludes the cost and all other subtrees of the parent articulation. Use \(+\infty\) for an infeasible state. For a nonroot block \(B\), compute \(M_B(t)\) by fixing the parent articulation to \(t\), imposing the clauses of \(B\), and minimizing the sum of the non-articulation costs in \(B\) and the tables \(A_v(b_v)\) of its child articulations. A root block uses the same minimization with no parent. This is valid by induction: distinct child subtrees have disjoint owned variables and clauses, and they meet the block only in their own boundary values. Hence for any block assignment one can combine their conditional minimizers, and conversely any feasible assignment restricts to one such family. Every cost is included exactly once. Storing a minimizing local assignment for each finite message state and tracing the selected states down the tree reconstructs a global witness. Any chosen ties give a valid minimizer.

## Realizing a local conditional minimization

For each fixed parent state, enumerate the assignments on \(S_B\) compatible with it. Clauses incident to a fixed coordinate become satisfied, become a unary requirement, or prove the branch infeasible. The remaining binary clauses avoid \(S_B\), so they have the given consistent polarities (restricted to remaining variables). Interpret them as hard implications after polarization. A finite unary cost pair is represented by subtracting its smaller value as a constant and using one terminal arc for the difference. If exactly one unary state is infeasible, charge the finite state's cost as a constant and pin that state by a hard terminal arc. If both states are infeasible, or an already fixed state is infeasible, discard the branch. Accumulate all finite fixed-coordinate costs directly. A fixed parent articulation carries zero cost.

Let \(W\) be the sum of the finite unary cost differences in this network. Use any hard capacity \(M>W\) for each hard arc, including unary requirements. A feasible assignment gives a cut of capacity at most \(W\). An infeasible assignment crosses at least one hard arc and has capacity at least \(M\), since capacities are nonnegative. Thus min-cut value below \(M\) is exactly the optimum finite network cost, and value at least \(M\) means this branch is infeasible. Separately retained constants can be negative and have no effect on this test. Two literals on the same support edge may give repeated or opposing implications. Keep all hard constraints. In particular, parity must be checked against all remaining clauses, including a possible inconsistent two-edge signed cycle.

There are at most \(2^{|S_B|}\) ways to fix the deletion set of the root. For a nonroot block the number across both parent states is at most \(2^{|S_B|+1}\) if the parent is outside the set, and at most \(2^{|S_B|}\) if the set assignment already includes the parent. Conflicting branches can be rejected without cutting. The block structure and supplied residual polarities can be built or validated with linear graph work. Per candidate, all constraint filtering, unary arithmetic, and network construction need a linear number of local operations in addition to a cut on at most \(|B|+2\) nodes and \(m_B+O(|B|)\) arcs, where \(m_B\) is the number of clauses in the block. This is a bound on counts of local operations and cut instances. Exact arithmetic cost depends on the input weights and resulting message values.

## A chain with large global deletion and small block deletion

For \(r\ge1\), make pairwise vertex-disjoint triangles on triples \((a_i,b_i,c_i)\), join \(c_i\) to \(a_{i+1}\) for each adjacent pair, and put the positive clause \(u\lor v\) on every edge. Use unit weights. One global polarity deletion set must hit every triangle because the three positive clauses force an inconsistent product around that cycle. The triangles are vertex-disjoint, so at least \(r\) deletions are required. Deleting \(a_i\) from each triangle achieves \(r\), leaving a forest.

Locally each triangle needs only one deletion, and every bridge needs zero. Root at the first triangle and choose \(S_B=\{a_i\}\) for the \(i\)-th triangle. For each nonroot triangle \(a_i\) is its parent articulation, so at most two cuts are needed per triangle across both boundary states, and each bridge uses at most two. This gives at most \(4r-2\) cuts of constant-size blocks. Enumerating all assignments of a single global minimum deletion set would visit \(2^r\) assignments if done exhaustively. This compares enumeration counts, without imposing a lower bound on algorithms that prune or decompose.

Every triangle requires two selected vertices, so the integer optimum is at least \(2r\). Selecting \(a_i,c_i\) achieves this and satisfies all bridges. The clauses arise from an actual R182 rounding instance: use \(x_u+x_v\ge1\) on each edge with \(x\in[0,1]^{3r}\) and linear unit prices. Summing the triangle inequalities gives a relaxed lower bound \(3r/2\), attained by the half-vector, at which all rows are tight.

## Verification

Run `python build/signed-block-rounding-r183-check.py`. The scratch checker implements exact rational cuts by augmenting paths and compares decomposition results and reconstructed witnesses against direct enumeration of every global assignment on small cases. It also checks the triangle chain for larger lengths without enumerating its global assignments.

