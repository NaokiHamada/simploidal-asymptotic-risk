Exact reading counts with unequal site costs
============================================

For a square unisolvent design at prescribed sites, let
:math:`\ell_i` denote the cardinal polynomial for site :math:`i`.
Under independent errors and fixed site variances :math:`\sigma_i^2`,
averaging :math:`n_i` readings at each site gives integrated risk

.. math::
   R(n)=\sum_{i=1}^p\frac{a_i}{n_i},
   \qquad a_i=\sigma_i^2\int\ell_i^2\,d\mu.

Assume the coefficients are positive. Even when the sites are
already chosen, differing per-reading costs change the integer
allocation. For example, with costs :math:`(2,3)`, coefficients
:math:`(3,4)`, and total budget eight, the baseline of one
reading per site leaves three units. The next gain per unit
cost is larger at the first site, but spending all three units
at the second site gives the lower risk.

The same reciprocal objective arises in stratified sampling.
Wright's account of Kadane's sequential rule gives optimality
at the cost actually spent by the rule. Bretthauer, Ross and Shetty
study a broader stratified allocation model using several integer
optimization methods, including dynamic programming.
The fixed-site problem here asks for the optimum under a specified
budget ceiling and gives an explicit search window around the
continuous allocation.
`Wright (2019) <https://www.census.gov/library/working-papers/2019/adrm/RRS2019-03.html>`_.
`Bretthauer, Ross and Shetty (1999) <https://www.sciencedirect.com/science/article/pii/S0377221798001805>`_.

.. prf:theorem:: Budget-independent window for integer reading counts
   :label: thm-heterogeneous-fixed-site-counts

   Let :math:`c_1,\ldots,c_p` be positive integer reading
   prices and :math:`B\ge S=\sum_i c_i` an integer budget.
   Let :math:`x` minimize :math:`\sum_i a_i/x_i` over
   :math:`x_i\ge1` and :math:`\sum_i c_i x_i\le B`.
   Every integer minimizer :math:`n` subject to the same
   constraints satisfies :math:`|n_i-x_i|<S` for every
   site. As a result, an exact allocation can be found
   by dynamic programming with a residual budget of at most
   :math:`S^2`, independent of :math:`B`.

.. prf:proof::

   If :math:`B=S`, both problems require one reading per
   site. Otherwise the continuous optimum uses the whole
   budget because the objective decreases in each coordinate.
   With multiplier :math:`\lambda>0`, it satisfies

   .. math::
      x_i=\max\left\{1,\sqrt{\frac{a_i}{\lambda c_i}}\right\},
      \qquad \sum_i c_i x_i=B.

   The magnitude of the derivative per unit price is
   :math:`a_i/(c_i z^2)` at count :math:`z`.
   It is strictly below :math:`\lambda` for
   :math:`z>x_i`, including sites clamped at one.
   It is strictly above :math:`\lambda` for
   :math:`1\le z<x_i`.

   Let :math:`d_i=n_i-x_i` and
   :math:`u=B-\sum_i c_i n_i`. Optimality of :math:`n`
   gives :math:`0\le u<\min_i c_i`, since at otherwise
   affordable sites one more reading strictly reduces risk.
   Hence :math:`\sum_i c_i d_i=-u`.
   If :math:`d_i\ge c_j` and :math:`d_j\le-c_i`,
   exchange :math:`c_j` readings from site :math:`i`
   for :math:`c_i` readings at site :math:`j`. This
   preserves total cost and leaves both counts on their
   original sides of the continuous optima. By integrating
   the derivative bounds over the two changes, the gain
   at :math:`j` exceeds the loss at :math:`i`.
   Thus the two inequalities cannot both hold at the optimum.

   Put :math:`C=\max_i c_i`. If :math:`d_i\ge C`,
   the exchange shows :math:`d_j>-c_i` for all
   :math:`j\ne i`. The weighted balance gives
   :math:`d_i<S-c_i` for :math:`p\ge2`.
   If :math:`d_j\le-C`, the exchange shows
   :math:`d_i<c_j` for all :math:`i\ne j`, so the
   same balance gives
   :math:`-d_j<u/c_j+S-c_j<S`.
   For :math:`|d_i|<C` the desired bound holds directly.
   The one-site case has :math:`n_1=\lfloor x_1\rfloor`,
   so the bound holds there as well.

   Set
   :math:`L_i=\max\{1,\lceil x_i-S\rceil\}`
   and :math:`U_i=\lfloor x_i+S\rfloor`.
   It suffices to choose the additional counts
   :math:`t_i=n_i-L_i\in[0,U_i-L_i]` with
   :math:`\sum_i c_i t_i\le B-\sum_i c_i L_i`.
   The residual budget is at most :math:`S^2` since
   :math:`0\le x_i-L_i\le S`. Minimize the sum of
   :math:`a_i/(L_i+t_i)` by successively adding sites
   and recording the best value for each residual budget.

If all costs share a common integer divisor, dividing the costs by
that divisor and rounding the scaled budget down preserves integer
feasibility and reduces :math:`S`. An approximation to the continuous
solution with certified absolute error at most one in each coordinate
can be used by widening each window by one before rounding its bounds.
The residual budget then remains bounded by :math:`S(S+2)`.
One way to certify the approximation for rational coefficients is to
divide all ratios :math:`a_i/c_i` by their largest value and use
dyadic lower approximations of their square roots :math:`w_i`.
The largest weight equals one exactly. Solve
:math:`\sum_i c_i\max(1,w_i z)=B` with the approximate
weights by the piecewise-linear formula. At both the true and
approximate roots :math:`1\le z\le B`. If each weight error is
at most :math:`\delta`, then the budget functions differ by at
most :math:`SB\delta` there. Above one the exact budget function
has slope at least one because a weight equals one. The roots
thus differ by at most :math:`SB\delta`, and the count error
is at most :math:`(S+1)B\delta`. Dyadic square-root truncation
can achieve this tolerance by integer square roots.

The window's dependence on the sum of the prices is necessary up
to an additive constant. With prices :math:`(1,C)`,
coefficients :math:`(1,4C)`, and budget :math:`2C` for
integer :math:`C\ge2`, the continuous optimum is
:math:`(1,2-1/C)`. The expensive site can receive only one
reading in the integer solution, so that solution is
:math:`(C,1)`. The first count differs by
:math:`C-1=S-2` even though the cost vector has no common
divisor greater than one.

Reducing the number of dynamic-programming comparisons
------------------------------------------------------

For one site of price :math:`c`, process budgets with a fixed residue
modulo :math:`c`. If :math:`D(k)` is the previous value at the
:math:`k`-th budget in that residue, the new value at index
:math:`j` is the row minimum of

.. math::
   M_{j,k}=D(k)+\frac{a}{L+j-k},
   \qquad 0\le j-k\le U-L.

The second term is convex in :math:`j-k`. Therefore for
:math:`j<j'` and :math:`k<k'` the matrix satisfies the
Monge inequality :math:`M_{j,k}+M_{j',k'}\le
M_{j,k'}+M_{j',k}` whenever the cross terms on the right
are finite. In that case the two left entries are also in
the feasible band. Indeed their differences lie between
the two cross differences. The smallest minimizing column
is nondecreasing in the row index: a reversed pair of
minimizers would force equality in the inequality and make
the smaller column a minimizer in the earlier row as well.
Every row has at least the feasible choice :math:`k=j`,
because the budgets are upper bounds on spending.

Computing the middle row minimum and restricting the two
recursive searches to columns on either side of that minimizer
takes :math:`O(K\log(2K))` comparisons for a residue class
of length :math:`K`. At each recursion depth the column search
intervals partition the columns up to shared endpoints.
Summing over residue classes and sites gives
:math:`O(pS^2\log(2S))` comparisons. The computation uses
the same recurrence as the simple dynamic program and recovers
counts by recording one minimizing predecessor for each state.

Dependence on the prices
------------------------

The decision problem is weakly NP-hard with integer prices
and rational risk coefficients encoded in binary. Given a
Subset Sum instance with weights :math:`c_i` and target
:math:`T`, use budget :math:`S+T`, coefficients
:math:`a_i=2c_i`, and risk threshold :math:`2S-T`.
The baseline of one reading per site has risk :math:`2S`.
The first additional reading at a site reduces risk by
exactly its price, while every later reading reduces risk
by strictly less than its price. Hence the risk threshold
is attained if and only if the extra spending is exactly
:math:`T` and every site receives at most one additional
reading. Such counts correspond to a subset of the given
weights summing to :math:`T`. The coefficient restriction
:math:`a_i=2c_i` can be realized at any unisolvent design
with positive cardinal norms by scaling the independent
reading variances.

The replay checks the restricted and unrestricted recurrences
against enumeration on small exact rational examples, and
uses the same restricted-budget computation on a much larger budget.

.. code-block:: console

   python -m tools.risk_research.heterogeneous_fixed_site_counts_demo
