# Separator extension of the short parallel path theorem

Base R 22c6df8. Checked statements at prop-finite-design-short-path-band-ptas and cor-finite-design-short-path-band-weighted-ptas using the local review-risk-proof skill.

## Domains

Let H be h vertices of the underlying simple support. Each component of G-H
has at most L vertices. The groups are the private components, with all their
incident offdiagonal variables and all their private diagonal variables, plus
one group for the hub-only variables. On a directed arc u→v the load is
nonnegative, with a fixed finite rational cap or no cap. The finite
prescribed rational row and column margins r_u and c_v need not agree for
each v. Clip the arc to min(r_u,c_v); clip diagonals similarly. Fixed hub
opening modes fix their diagonal bounds. Each private opening mode has
bounded rational polytope with one row margin and one column margin fixed
per private vertex; each diagonal interval is enlarged when its vertex
opens. Parallel arcs with mode-independent caps or lower/upper intervals can
be aggregated using summed bounds and recovered by distributing the aggregate
load inside those bounds. Vertex costs are nonnegative rational and each
opened vertex in a group pays once.

## Rounding

Enumerate vertices of each bounded local mode polytope via independent active
rows, covering singleton and lower-dimensional feasible polytopes. There
are a constant number of rows/variables/modes per group; all vertex bit
lengths and the number of columns are polynomial. Mix columns per group
with the hub margin constraints and minimize fees for each fixed hub opening
mode. The hub-only group also has a bounded polytope and no variable fee.
The symmetric variant can use one total-load coordinate per hub and the
symmetric degree bands, rather than two directed margin coordinates.

At an optimal extreme point, if group i has s_i positive columns, the
support-preserving space for the group sums has dimension Σ_i(s_i−1).
All hub row and column contributions restrict at most q=2h−1 independent
directions when h>0. Indeed each group's sum of its hub row contributions
minus its hub column contributions is minus the sum of private row margins
minus column margins, fixed across all of its columns. It is zero in the
hub-only group. Thus preserving group sums already preserves the same one
total balance relation on the hub loads. In general the bound is
q=max(0,2h−1) for directed transport and q=h using symmetric degree bands.
An extreme point therefore has Σ_i(s_i−1)≤q. Enumerating hub modes and
choosing the cheapest rounded witness also handles infeasibility exactly.

Open the union of supported modes in each group and average its loads;
opening only enlarges the diagonal intervals and all equalities/arc bounds
are linear. Hub row and column loads are exactly preserved. Group modes
never mixed by the guesses below have unchanged fee. Integer directed
transport, if desired with integer margins/caps, can be recovered for the
rounded opening set by a single fixed-mode integral flow; directed rational
transport itself is already certified by the averaging step.

Uniform opening-count additive overhead is qL. For weighted fees an
unfixed group whose supported columns have fees f_j≤τ pays in its union
at most Σ_j f_j. Relative to the relaxed fee this adds at most
Σ_j (1−λ_j) f_j ≤ (s_i−1)τ. Thus weighted overhead is qτ, independent of L.
For ε>0 and q>0 guess threshold from {0}∪{all group mode fees}, and fix ≤⌊q/ε⌋
exceptional private groups to exact modes. The optimum-based guess uses
largest listed threshold ≤ε OPT/q and fixes groups whose mode fee exceeds
ε OPT/q. All other optimal modes are allowed, the overhead is ≤ε OPT,
and all combinations give exact detection of infeasibility and zero
optimum. When q=0 direct union is exact. This argument only requires that
union modes enlarge local feasibility and group fees are additive
nonnegative vertex fees.

## Vertex integrity and capacity consequences

For integrity at most k, a separator can be found even if omitted. Guess
L in 0..k and, with at most k−L deletions, branch on the L+1 vertices of a
connected set in any surviving overlong component, found by a truncated
traversal. At least one must be deleted. This takes O((k+1)^(k+1) poly(n))
work and leads to the PTAS for fixed k and epsilon. For L=0 every vertex
must be deleted; an empty topology and isolated vertices are allowed.
Parallel length-four paths have integrity at most five. The existing
weak hardness construction therefore rules out an FPTAS at fixed
integrity five unless P=NP. With integral margins bounded by U, constant
dimensions and directed fixed-mode network integrality give a direct
pseudopolynomial DP over the at most 2h hub marginal coordinates in
[0,U], using enumerated local integral load assignments.

