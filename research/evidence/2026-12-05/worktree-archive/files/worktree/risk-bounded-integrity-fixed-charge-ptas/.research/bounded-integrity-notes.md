# R232 fixed-hub extension audit

The checked local baseline is 22c6df80397bac8f118e0a43f21e1595e0e83b1a.
The source results are prop-finite-design-short-path-band-ptas and
cor-finite-design-short-path-band-weighted-ptas.

## Decomposition and finite descriptions

Fix a set H of h hubs. Assign every non-diagonal edge to one block and keep
each nonhub vertex in exactly one block with all its incident edges.
Hub-only edges may be singleton blocks. Isolated vertices off H are singleton
private blocks, even with no edges. If each component of the simple
support after deleting H has at most B edges, it has at most B+1 vertices.
With h fixed, attachment edges increase its edge bound by at most h(B+1).
The same argument permits directly supplied bounded-edge pieces with
disjoint private vertex sets.

Keep the original rational margins and one shared diagonal capacity at each
site. An absent capacity bound on an arc u to v may be replaced by the
smaller of its row and column margins. This preserves all saturated
transports by nonnegativity, including when all incidences of a hub lie in
different blocks. In the symmetric model use the smaller incident residual
margin after averaging a transport with its transpose. This argument
requires finite margins.

For each fixed hub opening mode, retain every allowed internal opening mode
of each piece. If the local dimension is bounded, exact vertices come from
all independent systems of tight equations. An empty local mode has no
vertices. A zero-dimensional feasible mode gives one column, including an
isolated site with no non-diagonal edges. The port vector sums every
incidence to a hub. The same hub can occur more than once in a piece.

The formulation with scaled local loads avoids explicit vertex enumeration.
Give each mode a nonnegative weight and use its local equality, inequality
and capacity rows scaled by that weight. The finite capacity bound forces
all scaled loads to zero when the weight vanishes. The sum of mode weights
in each piece is one. Hub balance is imposed globally, and each hub
diagonal and hub fee is accounted once. The formulation has a polynomial-size
rational description even for large pieces if each piece has at most a fixed
number of eligible positive-fee sites. Preopening all zero-fee eligible
diagonals is valid by monotone feasibility.

## Support and fees

For a feasible extreme point, fix the normalized local witness of every
positive mode. A change in positive weights that preserves piece sums and
hub loads rescales these witnesses, preserving all local constraints.
For sufficiently small perturbations both signs are feasible. Hence total
positive modes in excess of one per piece are at most the effective port
rank. Symmetric loads give rank at most h. For directed loads with h at least
one, private row and column balance implies that each piece has a fixed
total port outflow minus total port inflow. This constant vanishes on
weight perturbations that preserve the piece sum. Therefore rank is at
most 2h minus 1. No equal-clone assumption is needed for this dependency.
Hub diagonals contribute the same value to both sides.

Open the union of supported private modes and take the weighted mean of
their feasible normalized loads. Diagonal capacity is monotone, so local
feasibility survives and all global port loads are preserved. If low modes
have fees at most tau, the increase on a piece with s supported modes is
at most (s minus 1) times tau, since the union fee is at most the sum of the
mode fees and the mean fee was already paid. If the piece is fixed to one
exceptional mode, its increase is zero. Thus total increase is at most
rank times tau, and in the weighted PTAS it is sufficient to guess at most
floor(rank/epsilon) exceptional pieces. Rank zero gives exact optimization.
For positive rank an optimum of zero is recovered at threshold zero.

A sharp directed example uses two hubs of margin two, private sites a,b,c
of margin two with fee one for a diagonal of capacity two, and one rigid
private site d of margin one with no diagonal. The arc groups are the three
routes H0 to a to H1, H1 to b to H0, H0 to c to H0, and the reciprocal pair
between H1 and d. All arcs may be uncapped. Hub equalities force one unit
on each of the first three routes. Their closed modes send two units and
their open modes send zero to two. The relaxation costs 3/2 and must mix
two positive modes on each of the three pieces. An actual optimum costs
three. This attains the directed 2h minus 1 bound even for homogenized
mode variables.

## Independent replay

Run bounded-integrity-check.py with Python and scipy. The independent
original optimum oracle enumerates paid sets, then tests each by Fraction
max-flow on the doubled network. The other methods form a mode-column
LP with exact local vertex enumeration or a homogenized LP. HiGHS supplies
candidate primal, dual, and Farkas values. The checker accepts those values
only after fully rational feasibility and matching objectives, or a fully
rational infeasibility certificate. The additional 120-bit fee example uses
a direct rational column lower bound and an explicit feasible solution.

The output is bounded-integrity-final.txt. It records a three-band
integrality gap, a genuinely branched shared-hub example, rational finite
and unlimited capacities, exact zero and small positive optima, an
infeasible cut and isolated vertices, a component returning to the same
hub, a hub-only edge, directed asymmetry with equal and unequal clone
margins, sharp directed rank, and a larger piece with 20 free sites.
