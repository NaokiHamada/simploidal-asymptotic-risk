Exponential accuracy for validation across charts
=================================================

A fixed number of independent site tests has a product miss
probability. Retaining that product instead of replacing each
factor by a linear exposure bound gives an optimal count rule
for high-confidence validation. The same calculation gives a
lower bound for adaptive allocation when opening a site is
necessary to observe its omitted status.

Let :math:`\alpha_i>0` be chart weights of sum one, :math:`c_i>0`
be site costs, and let :math:`0<\varepsilon<1` be the target
weighted omitted mass. A site on chart :math:`i` is omitted
with probability :math:`\rho_i`. Sites are independent. Suppose
its test emits a confirmation with probability at least
:math:`\pi_i\rho_i`, where :math:`0<\pi_i\le1`. Confirmations
at preassigned distinct sites are independent. With :math:`n_i`
planned sites, acceptance requires seeing no confirmation and
therefore has probability at most

.. math::

   \exp\!\left(-\sum_i n_i h_i(\rho_i)\right),\qquad
   h_i(r)=-\log(1-\pi_i r).

For :math:`\pi_i=r=1`, the value is infinite. Terms on charts
with zero planned sites contribute zero. The same upper bound
on acceptance applies when a hard budget can instead cause an
inconclusive outcome, as in :doc:`shared_validation_geometry_budget`.
Control null false rejection and budget exhaustion separately.

.. prf:theorem:: Optimal exponent for independent confirmations
   :label: thm-exponential-omission-allocation

   Let :math:`\gamma>0` be the solution of

   .. math::

      \sum_i\alpha_i r_i^*=\varepsilon,\qquad
      r_i^*=\min\left\{1,\frac{1-e^{-\gamma c_i}}{\pi_i}\right\}.

   Among continuous nonnegative counts of total cost at most
   :math:`B`, the largest worst-case exponent over
   :math:`\sum_i\alpha_i\rho_i\ge\varepsilon` equals
   :math:`B\gamma`. An attaining allocation assigns counts
   proportional to :math:`\alpha_i e^{-\gamma c_i}/\pi_i`
   on charts where :math:`r_i^*<1` and zero elsewhere.
   With integer counts and :math:`B>\sum_i c_i`, applying this
   allocation at cost :math:`B-\sum_i c_i` and rounding up
   guarantees an exponent of at least
   :math:`(B-\sum_i c_i)\gamma` at cost at most :math:`B`.

.. prf:proof::

   The left side of the equation for :math:`\gamma` starts at
   zero, increases strictly whenever it is below one, and tends
   to one. This gives a unique positive solution. At the
   resulting omitted fractions, the exponent for any feasible
   design is at most :math:`B\gamma` because
   :math:`h_i(r_i^*)\le\gamma c_i` for every chart.

   Put :math:`A=\{i:r_i^*<1\}`, which is nonempty, and
   use the specified count allocation with proportionality
   constant :math:`t` chosen to exhaust the budget. On these
   charts :math:`n_i h_i'(r_i^*)=t\alpha_i`. By convexity,
   any feasible omitted vector has exponent at least

   .. math::

      \sum_{i\in A}n_i h_i(r_i^*)+
                       t\sum_{i\in A}\alpha_i(\rho_i-r_i^*).

   The second term is nonnegative because the omitted-mass
   constraint holds and :math:`\rho_i-r_i^*\le0` off
   :math:`A`. The first term is :math:`B\gamma` by budget
   exhaustion and equality of :math:`h_i(r_i^*)` and
   :math:`\gamma c_i` on :math:`A`. Rounding up preserves
   every exponent and costs at most one extra site per chart.

When :math:`\pi_i=1` for every chart, no chart saturates
for :math:`\varepsilon<1`. The exponent-optimal plan always
uses every chart in the continuous proxy. Its allocation can
assign very small shares to expensive charts. For small tolerance
and fixed prices and confirmation probabilities, expansion at
zero gives

.. math::

   \gamma\sim\frac{\varepsilon}{\sum_i\alpha_i c_i/\pi_i}.

For perfect confirmations this recovers the small-tolerance
cost scale in :doc:`general_omission_budget`. At larger tolerance,
using the exact exponent can give a different plan.

Adaptive lower bound when a hit is the only observation
-------------------------------------------------------

Consider the oracle which reports one Bernoulli outcome per
opened site with probability exactly :math:`\pi_i\rho_i`,
and never reports a hit under the null. An adaptive method may
choose the next chart, stop early or randomize. It pays
:math:`c_i` for each site and has a hard budget :math:`B`.
If its null probability of failing to accept is at most
:math:`a`, its probability of accepting at the vector
:math:`r^*` above is at least

.. math::

   (1-a)e^{-\gamma B}.

Indeed, conditional on the method's random seed, follow its
null path with all zero outcomes. If it accepts on this path,
its probability of seeing that same transcript at :math:`r^*`
is the product of the zero-outcome probabilities along the
path. Every term is at least :math:`e^{-\gamma c_i}`. The
product is at least :math:`e^{-\gamma B}` by the hard budget.
Average over seeds on which the method accepts under the null.
Thus adaptive allocation cannot improve the exponent of the
fixed schedules in this oracle, up to the rounding charge.
An inconclusive result counts as a null failure to accept in
this comparison.

With :math:`\pi_i=1`, this observation model reveals the
true omitted label at each first read. It also provides a
lower bound on noisy validation when the retained and omitted
reading models are fixed and can be simulated conditional on
that label. Charge the oracle only the site opening and first
reading. The simulator can produce the subsequent noisy
readings on that site and maintain the original algorithm's
budget. The oracle result then lower-bounds the error of the
noisy method at those cheaper site costs. In the noisy upper
bound, the site-test costs and confirmation probabilities
come from the actual read protocol.

Using the exponent when sites also fit geometry
-----------------------------------------------

For a worst-case miss bound of :math:`e^{-K}`, a geometry
criterion :math:`\sum_i g_i/n_i` can use the full constraint

.. math::

   J(n)=\min_{\substack{0\le\rho_i\le1\\
                      \sum_i\alpha_i\rho_i\ge\varepsilon}}
                      \sum_i n_i h_i(\rho_i)\ge K.

This is a convex constraint on the counts since :math:`J`
is a pointwise minimum of functions linear in the counts.
The sharp unrestricted certificate charge is :math:`K/\gamma`
by :prf:ref:`thm-exponential-omission-allocation`.
Every budget strictly above that admits positive counts
throughout. To see this, choose an exponent-optimal plan at
an intermediate budget, then spend a positive amount on
its zero-count charts. Adding counts cannot reduce :math:`J`.
At the sharp charge itself, positive counts are possible
exactly when no chart strictly saturates, in the sense that
:math:`h_i(r_i^*)<\gamma c_i`. If any chart satisfies that
strict inequality, a positive count there would make the
value at :math:`r^*` smaller than :math:`K`. When there is
no strict inequality, the proof's derivative-matching
allocation can include all charts, even a chart whose
omitted fraction is exactly one at a finite derivative.

For positive counts the omitted vector minimizing :math:`J`
is unique. Its components follow from a single threshold
in the convex inner problem. For :math:`s>0` set

.. math::

   \rho_i(s)=\max\left(0,\min\left(1,
                \frac{1-n_i\pi_i/(s\alpha_i)}{\pi_i}\right)\right).

The threshold makes :math:`\sum_i\alpha_i\rho_i(s)=\varepsilon`.
This follows by minimizing :math:`n_i h_i(\rho_i)-s\alpha_i\rho_i`
independently on each interval. The weighted sum is continuous
and nondecreasing, from zero to one. If its threshold is not
unique, the omitted vector is unchanged. Thus first-order
methods for the continuous geometry problem can evaluate
:math:`J` by a scalar search. Its count gradient is
:math:`(h_i(\rho_i(s)))_i`, using uniqueness of the inner
minimizer. A fixed finite threshold gives finite values on
all charts. Alternatively, duality gives a smooth-count
certificate by substituting any threshold :math:`s` into
:math:`s\varepsilon+\sum_i[n_i h_i(\rho_i(s))-s\alpha_i\rho_i(s)]`,
which is at most :math:`J(n)` and equals it at a balancing
threshold.

Replaying the allocation
------------------------

.. code-block:: console

   python -m tools.risk_research.exponential_omission_allocation_demo

The script uses chart weights :math:`(0.5,0.3,0.2)`, site
costs :math:`(1,2,5)` and budget 400. It calculates each plan's
worst-case exponent independently by minimizing the convex
omission objective. The linear comparison optimizes the lower
bound obtained by replacing :math:`h_i(r)` by :math:`\pi_i r`.

.. list-table:: Worst-case minus log of the miss bound
   :header-rows: 1

   * - Omission tolerance
     - Confirmation probabilities
     - Continuous optimum
     - Linear plan
     - Rounded exponent plan
   * - 0.02
     - 1, 1, 1
     - 3.8684
     - 3.8481
     - 3.8200
   * - 0.475
     - 1, 1, 1
     - 145.4564
     - 122.5348
     - 143.6359
   * - 0.65
     - 0.9, 0.8, 0.6
     - 196.3438
     - 188.4094
     - 192.9077

The second row assigns a positive count to the most expensive
chart under exact exponents. The third row drops that chart
because its confirmation probability limits the benefit of
sampling it. The scripts check both the exponent and the cost
of the rounded schedules.
