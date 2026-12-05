# One directed hub with connected fee prefixes

The scratch baseline is 1367208. This audit extends the local mode intervals
of cor-finite-design-directed-one-hub-fixed-charge-grid.
It applies to directed nonnegative rational capacities and finite margins,
including unequal clone margins.

## Local interval and global budget

For a private component C write d = sum over C of row margin minus column
margin. If the hub sends x to C, it receives x+d, by conservation on C.
Restrict x to [max(0,-d), min(A_r,B_r-d)], which contains every feasible
global witness. If this band is empty the component is infeasible. For fixed
private openings, the feasible values of x form an interval or are empty.
At the hub copy, set the left and right margins to the top x and top x+d.
Use a temporary diagonal for the shared unused amount. Its two extrema can
be optimized by residual flow, and reflecting them about the top x gives
the desired endpoints. Recover the local witness by fixing both clone
margins directly to x and x+d. A component off the hub has x=0 if feasible,
and then necessarily d=0.

First check equality of total original row and column margins. This gives
sum_C d_C = B_r-A_r. The actual hub diagonal is A_r minus the sum of x's
and therefore fills the unused incoming margin as well. For each hub mode
with cap D and fee f, intersect the final budget-k interval with
[max(0,A_r-D), A_r] using component budget k-f.

A component is regular if the union at each distinct actual feasible mode
fee threshold is connected or empty. Include all modes at that threshold
before testing the union. Regular budget intervals are nested. Guess one
mode per exceptional component. Its single interval appears once its fee
is allowed and then remains unchanged. Interval sums for nonempty budget
splits all contain the sum from the least individually feasible prefix and
component budgets. Track the endpoints and reconstruct from a split whose
sum interval contains the chosen value. At a private component choose one
listed mode containing its load and recover by exact bounded flow.

## Full-mode fee scaling

Preopen zero-price sites by monotonicity. All-open flow and zero-price-only
flow check infeasibility and exact zero. For the positive case, the old
all-open site-threshold search supplies M <= OPT <= nM. This search is
separate from the interval DP. For each guess U in the doubling sequence,
keep only complete modes of true fee at most U, then round each full fee
down in units eps U/(2n). A sublevel of rounded fees is still an original
fee prefix after taking the minimum with U. Removing individual sites in
this DP can disrupt that property. The hub is one further full mode. The
same argument bounds total rounding loss by n times the unit because at
most one mode is chosen per nonempty component and a single mode at the hub.
With p charged sites per component, t exceptional components, and explicit
local intervals, the exception enumeration costs at most 2^(pt) times the
ordinary budget DP. In particular fixed p also permits t logarithmic in
input size, if desired as a scope remark.

## Minimal site-rounding counterexample

Use eight sites r,a,b,c,u,f,g,d. All rows and columns agree. Margins are
two at r,a,b,c,u and one at f,g,d. The ordinary directed arcs are
r to a to u to c to r, a bypass r to c, and reciprocal pairs b,c and f,u
and g,u and r,d. They may all be uncapped. The diagonals of c and u are free
up to two. Eligible paid diagonal caps are two at a,b and one at f,g.
Fees at a,b are eight and the fees at f,g are 18/5 and 23/5. The hub and d
have no diagonal. The d piece is rigid and consumes one hub unit.

On the main piece, an open a with closed b has x=0. Opening a and b allows
the whole interval [0,2] using the bypass. A closed a uses two units
through u and c, so b,f,g must all open and x=2. Thus the true feasible
prefixes on the main piece are empty below eight, {0} until sixteen, and
[0,2] thereafter. For eps=1/2 and U=32, the scaling unit equals one and all
listed modes remain allowed. Site floors admit {a} and {b,f,g} at budget
15, but exclude {a,b}. Their union is {0,2}. Using its hull would accept
the impossible load one and incorrectly solve the full instance within
budget 15. Full-mode rounding needs budget 16 and recovers the exact
original optimum of 16.

Four paid sites are minimal even for abstract mode families whose intervals
are monotone under adding openings. If a rounded prefix were disconnected,
a feasible omitted mode U would have true cost at most the largest true
cost among admitted feasible modes, attained by an admitted mode T.
Subset comparisons and one-for-one swaps preserve fee order after site
floors. With at most three sites, the only remaining possibility is a
complementary singleton and pair. An omitted pair cannot outrank an
admitted singleton, since the floor of a sum is at least the sum of its
floors. If the omitted mode is a singleton, the admitted complementary
pair contains every admitted mode. Its one interval contains their union,
a contradiction. Zero-fee sites may be preopened.

## Validation

Run one-hub-finite-mode-check.py with Python. The replay is self-contained
and computes all quantities over Fraction without numerical LP. A separate
per-opening-set transportation max-flow supplies the original optimum
oracle. All cut inequalities independently verify 540 local interval
endpoints and infeasible modes. The 120 seeded cases include 60 exact
integer-budget checks and 60 rational cases checked at two tolerances.
Six further cases combine two exceptional pieces and a regular rigid
component. Unequal clone margins, positive hub and off-hub fees,
unlimited and finite caps, and the false budget-15 hull are explicitly
checked. See one-hub-finite-mode-final.txt.
