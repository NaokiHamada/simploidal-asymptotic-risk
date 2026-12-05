# Which child tables occur in signed half-vector rounding?

Scratch follow-up to the four-bit separator obstruction. The feasibility side is classical: bijunctive Boolean relations are exactly the majority-closed Boolean relations. See Jeavons, Cohen, and Gyssens, *Closure Properties of Constraints*, JACM 44(4), 1997, Proposition 5.4 and Example 5.8 ([paper copy](https://www.lix.polytechnique.fr/~richoux/teaching/Jeavons-Cohen-Gyssens-97%20-%20Closure%20Properties%20of%20Contraints.pdf)). The result below asks for the exact numerical child table and a genuine real half-vector optimum in the enclosing problem.

## Characterization

A table f from n Boolean ports to real values or positive infinity is the child separator message of a bounded signed two-variable rounding instance at an optimal all-half real point if and only if its finite support D is closed under coordinatewise ternary majority. The empty support satisfies this condition vacuously. In the sufficiency construction all rows have distinct endpoints, coefficients ±1, and integer right-hand sides. Child costs are affine, and every finite entry is realized exactly. There is a parent containing the port variables and only parent-private variables whose optimized cost is zero for each integer port assignment. The real all-half point can be made the unique optimum. For rational tables the construction uses rational objectives.

## Necessity and support constraints

At an all-half witness, the relevant signed rows give 2-CNF clauses. Each clause is majority-closed: if the majority falsifies both literals, each literal is false in at least two of the three feasible inputs, so one of those inputs falsifies both. Intersections preserve closure. A projection also preserves closure by taking witnesses of three projected states in the subtree and then taking their majority. All child feasible assignments have finite affine cost, and the assignments are finite in number, so the finite support of the minimal child cost is precisely the projection.

Conversely, for a majority-closed nonempty D use pair clauses excluding missing pair projections and unit clauses excluding missing unary values. These constraints describe D. If a proposed state matches every relevant unary and pair projection, an induction constructs a witness matching it on any k-subset. For k≥3 take witnesses matching that subset after dropping each of three distinct coordinates in turn. Their majority matches the entire subset. This proves correctness in all dimensions. One may simplify by removing fixed coordinates before imposing pair clauses, retaining their indicated pins. In the signed row implementation replace each unit literal ℓ by (ℓ∨d) and (ℓ∨¬d) with a fresh private dummy. The pair forces the unit on integer points but at the half-vector both rows are tight and feasible. In real coordinates these two rows are ℓ(x)+d≥1 and ℓ(x)+1−d≥1. If the port is one-half, the dummy is forced to one-half. There is no required pin when all states of a port occur.

## Constructing the numerical entries and the half optimum

Suppose n≥1 and D is nonempty. Choose M>max_D f, write w_s=M−f(s)>0 and W=Σ_s w_s, and give each s∈D one new private bit t_s. Write ℓ_{s,i}(x_i)=x_i if s_i=1, and 1−x_i otherwise. Impose the child rows

\[
t_s+\ell_{s,i}(x_i)\ge1\qquad(s\in D,\;1\le i\le n).
\]

Together with the support rows above, charge the child the affine cost M−W+Σ_s w_s t_s. At an integral state x∈D, all nonmatching t_s must be one. The unique matching t_x may be zero and costs less at zero. The conditioned child value is therefore M−w_x=f(x). No feasible integer child extends a state outside D. This uses one selector for every supported state and O(n|D|+n²) rows. The size bound is in terms of an explicit table and does not imply efficiency for a compact description of a large support.

A direct affine parent cost can certify a relaxed half optimum by charging a weighted sum of selected gate literals. The following alternative preserves the whole integer table after the parent is optimized, and gives uniqueness in the relaxation. For each selector choose one index i(s), and put A_i=Σ_{s:i(s)=i}w_s. Add each parent-private bit q_i with rows q_i≥x_i and q_i≥1−x_i. For fixed δ>0 give the parent cost Σ_i(A_i+δ)(q_i−1). At integer ports the constraints force q_i=1, so the conditioned parent cost is exactly zero. At all-half the full cost is M−W−nδ/2. At every feasible real point the excess above this value is

\[
\sum_{s\in D} w_s\bigl(t_s+q_{i(s)}-1\bigr)
+\delta\sum_i(q_i-1/2).
\]

Both parts are nonnegative by the chosen gate and the two rows for each q_i. All rows are tight and feasible at the half-vector. Equality forces each q_i=1/2 and thence each port x_i=1/2, each t_s=1/2, and every unit-clause dummy equal to one-half. Thus the all-half point is the unique relaxed optimum. Every row at it becomes exactly the indicated signed rounding clause.

If n=0 and D is nonempty, the sole finite entry is a constant and no variables or rows are needed. If D is empty, give the child two extra bits constrained to be both equal and complementary, using the four clauses that exclude all their paired integral states. The real constraints force them both to one-half while no integer state extends any port assignment. The parent may still use q_i≥x_i, q_i≥1−x_i with positive prices δ and offsets to force a unique all-half real optimum, or omit the parent when n=0.

The numerical table has the stated offsets, as allowed by affine costs. In fact every nonzero variable coefficient in the construction is already positive. If every physical variable needs a strictly positive price coefficient, for each remaining zero-priced port or dummy add a private copy constrained to sum to one with it in the bag owning its price. Give both a positive coefficient of equal size and subtract their common constant contribution in that same bag. The two signed rows imposing the equality are half-tight and the new point remains unique. This does not turn the rows into positive covering rows: literal signs, real half feasibility, additive constants, and the split between child and parent costs all belong to the abstract model. No claim is made that all such tables arise in a fixed production geometry or with only positive pair-cover constraints.

## Example

Take two ports and D={00,01,11} with respective costs 2,−1,4. The support row is x_2≥x_1. With M=5 the private weights are 3,6,1. Give their gate bounds the first parent index, so A_1=10,A_2=0. With δ=1, the child values are exact and the integer parent corrections vanish. The real all-half point uniquely costs −6; the integer optimum is −1 at port state 01. As an impossible support, three-bit even parity cannot occur: the majority of 110,101,011 is 111.

## Verification

Run `python build/signed-message-realization-check.py` in the scratch worktree. It audits majority/projection equivalence on all supports of three bits, independently evaluates conditioned child costs and the parent correction, and checks selected bounded real relaxations using exact routines.

