# A dual-capacity test for private floors on a fixed core

Let the core have integer edge demands d and integer lower bounds a.
Write P(a) for the set of real vectors satisfying the demands and
bounds. The root price w_i is positive. Components outside the core
are bipartite, have integer floors and demands, and attach to at most
one core vertex. Private prices are positive rationals.

Let G_i(k) sum the conditional real minima of the components attached
to i. It is finite, convex, nonincreasing, and piecewise affine, and
it is constant at L_i from the first plateau f_i >= a_i onward.
Unattached components contribute a constant. A vertex without
attachments has G_i = L_i = 0 and f_i = a_i.

## Fixed-core real theorem

Raising the real floors to m_i = f_i leaves the full real optimum
unchanged if and only if the raised-core linear program has an optimal
dual with floor weights satisfying

    lambda_i <= -G_i'(f_i-)    for every f_i > a_i.

At an unchanged floor the ordinary dual feasibility constraints apply.
The criterion asks for one optimal dual satisfying the inequalities.

### Proof, also applicable to integer interpolation

Let Gamma_i be a finite, convex, nonincreasing piecewise-affine
function on [a_i, infinity) that equals L_i from m_i onward. At a
genuinely raised floor put S_i = -Gamma_i'(m_i-). The reduced problem
is the linear minimum of sum_i w_i k_i on P(m), plus sum_i L_i.
Using free variables with all floors explicit, a dual uses nonnegative
edge weights y and floor weights lambda with

    sum_{e incident to i} y_e + lambda_i = w_i.

Its objective is sum_e d_e y_e + sum_i m_i lambda_i.

Suppose an optimal reduced dual satisfies lambda_i <= S_i at raised
floors. The subgradient interval at a raised floor is [-S_i, 0], so

    Gamma_i(k_i) >= L_i - lambda_i (k_i - m_i)    for all k_i >= a_i.

At an original floor this inequality follows from the constant
Gamma_i and k_i >= m_i. Add the root costs and use the edge
inequalities to obtain a lower bound equal to the reduced optimum
plus the private constants. A raised optimum attains it.

Conversely suppose the full and raised optima agree. A raised optimum
k* then minimizes the full convex objective on P(a). Express Gamma_i
as the maximum of its finitely many affine pieces A_ij+B_ij k_i on
its domain and add an epigraph variable for each such maximum.
The optimal dual of this linear program has nonnegative weights y
on core edges, eta_i on original floors, and alpha_ij on the affine
pieces. The alpha weights at each i sum to one, and the root equation is

    sum_{e incident to i} y_e + eta_i - sum_j B_ij alpha_ij = w_i.

Complementarity makes alpha_ij zero for inactive pieces at k_i*.
Set lambda_i = eta_i - sum_j B_ij alpha_ij, which is nonnegative and
satisfies the reduced capacity equation. At a raised floor eta_i is
zero. When k_i*=m_i, the active slopes lie in [-S_i,0], giving the cap
on lambda_i. At k_i*>m_i all active slopes are zero, since Gamma_i
is constant in a neighborhood. A negative active slope would place
its affine function above that constant just to the left. The original
floor is then slack too, so lambda_i=0. These facts, including the
slack-floor case when m_i=a_i, give reduced floor complementarity.
Core edge complementarity is unchanged. Thus y,lambda is an optimal
reduced dual satisfying the caps.

For the original weighted private dual, one can also lift a capped
dual directly. For each attachment attaining f_i, let s_B be the
magnitude of its left plateau slope and take a corresponding
conditional optimum at f_i. Mix each of these with its internal
optimum using the common fraction lambda_i/sum_B s_B. Their combined
root-edge load is lambda_i, which replaces the reduced floor load.
Restoring the original right-hand sides adds f_i lambda_i to their
aggregate value. This can use multiple attachments.

## Integer interpolation theorem

Take m_i = ceil(f_i). At an integer root k the private minimum G_i(k)
is attained at integer counts. A bipartition sign switch makes the
private edge rows oriented incidence rows, and adjoining coordinate
bounds preserves total unimodularity. Let Gamma_i interpolate the
successive integer values of G_i by straight segments. These segments
have nondecreasing slopes by convexity, and the resulting Gamma_i
is constant from m_i onward. Its left-slope magnitude at a raised floor is

    Delta_i = G_i(m_i-1) - G_i(m_i).

An optimal dual of the raised-core LP with lambda_i <= Delta_i
at every raised floor suffices for exact integer floor reduction
on any core. The condition is necessary on a bipartite core.

### Convex clamping lemma

Suppose H_i is convex and affine between consecutive integers, and
z is a half-integral optimum of sum_i H_i(k_i) over the real covering
polyhedron with integer demands and floors. Some integer optimum
then lies in the coordinate intervals [floor(z_i),ceil(z_i)].

Take an integer feasible y and clamp it to these intervals, giving q.
Write l_i=floor(z_i), u_i=ceil(z_i), and r=y-q. On an edge where both
lower endpoints fail the demand, both z endpoints are fractional,
the edge is tight at z, and its demand is l_i+l_j+1. If both clamped
endpoints equaled their lower endpoints, the original y failed the
same edge. Hence q is feasible.

The direction r is feasible from z for a sufficiently small positive
step. At a tight floor z_i is integer and r_i>=0. A tight edge cannot
have exactly one fractional endpoint. When both endpoints are integer,
r_i+r_j is the nonnegative original slack of y. When both are fractional,
a negative r_i=-t means y_i=l_i-t, so feasibility of y implies
y_j>=u_j+t and r_j>=t. Nonnegative directions at both endpoints also
respect the edge. All other rows have positive slack at z.

At a fractional z_i the affine-cell slope is a subgradient at either
cell endpoint, so convexity gives H_i(y_i)-H_i(q_i) >= H_i'(z_i;r_i),
where the right side is the one-sided directional derivative. At
integer z_i, q_i=z_i and this inequality is the convex secant bound.
The derivative sum is nonnegative by optimality along r. Clamping
therefore gives a feasible integer vector at weakly lower cost.

An interpolated convex objective attains a half-integral real
minimum whenever it attains any minimum. Choose a closed
integer-coordinate cell containing an optimum and minimize the
objective, which is affine there, at a vertex of that cell polytope.
A tight edge has equation k_i+k_j=d_ij. An active coordinate bound,
including an upper bound or a singleton cell, gives an integer
anchor. An unanchored tight component at a vertex cannot be bipartite,
since alternating perturbations would preserve all tight constraints
and, for a small step, all slack constraints. An odd cycle forces twice
an anchor to be integer. Propagate these integers or half-integers
through the tight component.

### Applying the lemma and proving bipartite necessity

For the interpolation Gamma_i, the real theorem gives a real
minimum satisfying the integer raised floors m when the capped
dual exists. In an integer-coordinate cell of the raised problem
take a half-integral minimum z, which also minimizes the unraised
relaxation. Apply clamping with H_i(k)=w_i k+Gamma_i(k). Both rounding
endpoints of z_i are at least m_i, so an original integer optimum
satisfies the raised floors.

For bipartite necessity, the interpolation relaxation has an integer
optimum. Truncate each coordinate at an integer B_i at least as large
as a_i, m_i, and every incident core demand. This preserves optima:
reducing an excessive coordinate to B_i still meets all incident
edges, its private term is constant, and its row price decreases.
Introduce increments z_it in [0,1] with k_i=a_i+sum_t z_it, one for
each integer interval [t,t+1] up to B_i. Give an increment the linear
price w_i+G_i(t+1)-G_i(t). At a fixed k_i the minimum fills the earliest
increments first, since their prices are nondecreasing, and reproduces
the interpolated objective. The core constraints see only the sums.

Switching signs on a core bipartition makes the core-edge rows
oriented incidence rows. The increments repeat columns of this
matrix. Repeating columns and adjoining their unit bounds preserve
total unimodularity. With integer right-hand sides the linear optimum
can be taken integral, so the original interpolation and integer
values agree. The reduced linear relaxation is integral as well by
bipartite incidence and the integer raised floors. Equality of the
two integer values then implies continuous equality and yields the
capped dual by the real theorem.

## Exact examples

1. A core edge x+y>=1 has prices 2 and 3/2. Attach a private unit-price
   leaf with demand one to x, with zero floors. The proposed floor
   is x>=1, and S_x=Delta_x=1. Both original and raised minima are 2
   in both domains at (x,y)=(1,0). A reduced edge dual of 3/2 gives
   lambda_x=1/2, while edge dual zero gives lambda_x=2, also optimal.
   The example distinguishes existence from a test on an arbitrary
   optimal dual, and the root fails the universal test. With y
   priced at 1/2 instead, the original minima are 3/2, the raised
   minima are 2, and every optimal dual has lambda_x>=3/2.

2. On a unit-price triangle with unit demands, attach one leaf of
   price 1/2 and demand one to x. All floors are zero. Both integer
   optima cost 2. The original interpolated relaxation has optimum
   7/4 at the all-half core vector. On the unit cube it is a constant
   1/2 plus the linear objective with prices (1/2,1,1). Edge weights
   1/4,1/4 on the x edges and 3/4 on the opposite edge certify its
   linear minimum 5/4. Truncation at one preserves the full optimum.
   The raised real minimum is 2, so no optimal raised dual meets
   the interpolation cap. Integer necessity can therefore fail on a
   nonbipartite core.

3. Two private leaves priced 1/2 and attached by demand one to an
   isolated unit-price root share plateau one. The floor dual
   weight is one, and both private block slopes of magnitude 1/2
   are needed in the lift.

## Real breakpoints

For fixed k the conditional private dual is compact, so G_i is the
maximum of finitely many affine functions with nonpositive slopes.
The local covering face at which private cost equals its internal
minimum is nonempty. Minimizing the root count on that face attains
f_i at a vertex of the full local covering polyhedron, hence it is
half-integral. A similar argument gives half-integrality of every
interior breakpoint, including for the sum of attachments at one
root. Choose a slope beta strictly between its one-sided derivatives.
The supporting line of slope beta touches at exactly that root count.
The linear local objective private cost minus beta times root count
exposes it on an optimal face containing a vertex. Thus the required
left-slope magnitude at a raised real floor is also the exact
two-value test 2[G_i(f_i-1/2)-G_i(f_i)].

## Exact enumeration evidence

Run weighted-private-floor-fixed-core-r181-check.py in this scratch
directory. It independently enumerates rational vertices of the
capped core dual and compares them with the covering objective on
its half-integer and integer grids. The 1,200 seeded cases use
one to three core vertices with nonzero floors where applicable,
and weighted leaves and private pairs. They include 1,032 bipartite
and 168 nonbipartite cores, with 874 genuinely raised cases.
All real capped-dual equivalences and bipartite integer equivalences
agreed. The 106 accepted nonbipartite integer cases retained their
integer optimum. Clamping changed 115 integer witnesses without
changing their costs. The named triangle independently checks
failure of integer necessity.

A separate loop uses exact basic solutions for 60 weighted,
three-private-vertex paths with demands to both sides. It compares
the supporting-face threshold with the first plateau, checks
conditional integrality against integer enumeration, and checks
quarter-grid affinity inside each half-integer interval and the
common price lattice for the resulting slopes.
