Costed allocations with existing readings and caps
==================================================

Extra observations can be assigned to a square interpolation
design after earlier readings have already been paid for.
The existing counts give lower bounds on the final counts.
Per-site repeat limits give upper bounds. The price-dependent
search window from :doc:`heterogeneous_fixed_site_counts`
continues to hold with both constraints.

.. prf:theorem:: Exact allocation with lower and upper count bounds
   :label: thm-capped-heterogeneous-site-counts

   Let :math:`c_i` be positive integer costs and :math:`a_i>0`
   be the coefficients in :math:`\sum_i a_i/n_i`.
   Suppose :math:`n_i\in[\ell_i,u_i]` with positive integer
   lower bounds :math:`\ell_i` and integer or infinite upper
   bounds :math:`u_i`. The total cost is at most :math:`B`,
   with :math:`B\ge\sum_i c_i\ell_i`.
   For the continuous optimum :math:`x` and every integer
   optimum :math:`n`, one has

   .. math::
      |x_i-n_i|<S,\qquad S=\sum_i c_i .

   An exact integer optimizer can therefore use a dynamic program
   whose residual budget is at most :math:`S^2`. The size bound
   is independent of both the total budget and the counts already
   available at the sites.

.. prf:proof::

   The cases where only the lower counts fit or where all upper
   counts fit are immediate. Otherwise the continuous optimum
   spends the budget and satisfies

   .. math::
      x_i=\min\{u_i,\max\{\ell_i,w_i z\}\},
      \qquad w_i=\sqrt{a_i/c_i},\qquad \sum_i c_i x_i=B

   for a scalar :math:`z>0`. The derivative magnitude per
   unit cost is below :math:`z^{-2}` at counts strictly above
   :math:`x_i` that remain feasible, and above
   :math:`z^{-2}` at feasible counts strictly below :math:`x_i`.
   At a clamped coordinate one of the two comparisons is vacuous.
   Thus the same two-site exchange as in
   :prf:ref:`thm-heterogeneous-fixed-site-counts` still improves
   the objective when a donor can decrease to its continuous
   optimum and a receiver can increase to its optimum without
   crossing either. The exchange respects both box constraints.

   Put :math:`d_i=n_i-x_i` and
   :math:`r=B-\sum_i c_i n_i\ge0`.
   If :math:`d_i\ge\max_j c_j`, no other coordinate can
   satisfy :math:`d_j\le-c_i` by the exchange. Weighted
   balance gives :math:`d_i<S-c_i` when there is another
   coordinate. If :math:`d_j\le-\max_i c_i`, the same
   exchange implies :math:`d_i<c_j` for the other
   coordinates. In this case site :math:`j` is below its
   upper bound, so optimality also gives :math:`r<c_j`.
   The weighted balance gives
   :math:`-d_j<r/c_j+S-c_j<S`. All smaller deviations
   are already below :math:`S`. With one site the
   integer optimum is the continuous optimum rounded down.

   Use
   :math:`L_i=\max\{\ell_i,\lceil x_i-S\rceil\}`
   and :math:`U_i=\min\{u_i,\lfloor x_i+S\rfloor\}`
   in the dynamic program. The residual budget is at most
   :math:`S^2` because :math:`0\le x_i-L_i\le S`.

Certifying a continuous reference when some sites saturate
------------------------------------------------------------

Approximate each positive weight with relative error at most
:math:`\eta`, using lower dyadic weights
:math:`(1-\eta)w_i\le\widetilde w_i\le w_i`.
The clipped budget is a nondecreasing piecewise-linear
function of :math:`z`. Its breakpoints are
:math:`\ell_i/\widetilde w_i` and
:math:`u_i/\widetilde w_i` when the upper bound is finite.
Sorting the breakpoints gives a rational approximation
:math:`\widetilde x` to the clipped allocation.

Take the smallest scalar root for each budget. If the exact root
is :math:`z`, the approximate root lies in
:math:`[z,z/(1-\eta)]` by monotonicity and comparison of
the clipped budget functions at these two endpoints.
Clipping to a fixed positive interval preserves the resulting
multiplicative bounds on each count. Hence

.. math::
   |x_i-\widetilde x_i|\le \frac{\eta}{1-\eta}\frac{B}{c_i}.

Choosing :math:`\eta\le 1/(2B+2)` makes the count error
less than one. Widening the search windows by one around
:math:`\widetilde x` then preserves the integer optimum.
This argument applies when the largest-weight coordinate is
already saturated.

For an additional-spending limit after earlier observations,
set :math:`\ell_i` to the existing reading counts and add
their total cost to the limit to get :math:`B`.
The comparison of future spending then reduces exactly to
the same problem. This matters for unequal prices because
increasing the cost allowance can shift an unconstrained
optimum away from a site that already has observations.

The replay compares the capped dynamic program with enumeration,
and checks an allocation with large existing counts.

.. code-block:: console

   python -m tools.risk_research.capped_heterogeneous_site_counts_demo
