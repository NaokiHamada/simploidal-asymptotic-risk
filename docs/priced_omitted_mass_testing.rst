Testing omitted support with priced site openings
=================================================

The advantage of adaptive repeats changes when opening a
site has a cost in addition to reading it. In the setting
of :doc:`adaptive_omitted_mass_testing`, charge one unit
per reading and :math:`p\ge0` per opened site. Let
:math:`B` be the total budget and let
:math:`L=\lfloor B/(p+1)\rfloor` be the largest number
of sites that can each receive one reading. The per-site
cap is :math:`M`. The latent support hypotheses and
the Gaussian reading variance stay as in that chapter.

.. prf:theorem:: Priced adaptive and predetermined separation
   :label: thm-priced-omitted-mass-testing

   Suppose :math:`L` is sufficiently large and
   :math:`M\ge C_0\log L`. To test omitted mass
   with both errors at most one quarter, the
   adaptive threshold has order
   :math:`1/L`, and the predetermined threshold
   has order

   .. math::

      \frac{p+\log L}{B}.

   These orders are uniform over the opening
   price. In particular, the ratio of the two
   thresholds is of order
   :math:`(p+\log L)/(p+1)`.

.. prf:proof::

   In the adaptive test of
   :prf:ref:`thm-adaptive-omitted-mass-testing`,
   choose the target site count
   :math:`n=\lfloor c L\rfloor` for a
   small fixed constant, now charging
   each new site along with its readings.
   The null probability of an upper
   crossing is at most one eighth
   using threshold :math:`\log(16n)`.
   Under the null, the expected charge
   for each preassigned site is at
   most :math:`p+C_1` because its two
   lower-crossing times have bounded
   expected maximum. Thus
   :math:`n(p+C_1)\le B/8`
   for a sufficiently small
   :math:`c`, uniformly over :math:`p`.
   Markov's inequality bounds the
   chance of exceeding the hard
   budget by one eighth. An omitted
   site has a probability at least
   one half of giving a rejection
   before the cap for sufficiently
   large :math:`C_0`. Acceptance
   means all preassigned site tests
   finished without any crossing,
   hence its alternative probability
   is at most :math:`(1-\rho/2)^n`.

   For the adaptive lower bound,
   couple the point null and the
   two-point alternative as before.
   No policy opens more than
   :math:`L` sites receiving a
   reading, so the total variation
   is at most :math:`L\rho`.
   Pure openings without readings
   provide no information in this
   observation model.

   For a predetermined upper bound,
   take common depth
   :math:`\lceil C_2\log L\rceil`
   at :math:`\lfloor B/(p+\lceil C_2\log L\rceil)\rfloor`
   sites. Apply the site-mean
   threshold from
   :prf:ref:`thm-adaptive-omitted-mass-testing`.
   The same Gaussian union bound
   uses at most :math:`L` sites
   and gives the desired null error.
   Under the alternative the number
   of sites is of order
   :math:`B/(p+\log L)` as
   :math:`L\to\infty`, uniformly
   over :math:`p`. Independent
   omitted-site detection then
   gives the power condition.

   For the predetermined lower bound,
   split at depth
   :math:`m_0=\sigma^2\log L/[2(b-a)^2]`.
   The deep-site contamination
   probability is at most
   :math:`\rho B/(p+m_0)`. On shallow
   sites the same site-mean
   chi-square bound gives sum
   at most :math:`L^{3/2}\rho^2`.
   If
   :math:`\rho\le c_2(p+\log L)/B`,
   the first term is small for
   sufficiently small :math:`c_2`.
   The second tends to zero uniformly
   because
   :math:`(p+\log L)/B\le(1+\log L)/L`.
   The inequalities hold for every
   predetermined schedule, including
   independent randomization. The
   two-point testing bound follows.

If the effective repeat cap :math:`H=\min(M,\lfloor B-p\rfloor)`
is between one and :math:`\log L`, the exponent-scale theorem
:prf:ref:`thm-sublogarithmic-omitted-mass` also holds with
:math:`L` replacing :math:`N`. The common-depth test at
depth :math:`H` can use at least
:math:`\lfloor L/H\rfloor` sites because
:math:`p+H\le H(p+1)`. The lower bound can reveal depth-:math:`H`
means at all :math:`L` prospective sites. The same
moment-matching and witness arguments therefore apply.

When site openings dominate the necessary repeat depth,
both schedules spend most of their budget reaching fresh
sites and the gap in detectable mass is bounded. With
cheap openings the high-cap logarithmic advantage of
adaptive validation remains.


Replaying the effect of opening prices
--------------------------------------

The simulation uses 16,384 cost units, repeat cap 96
and the same point-mixture fixture as the unpriced
comparison. The adaptive target site count is
:math:`\lfloor B/(p+16)\rfloor`. Common-depth testing uses
:math:`\lfloor B/(p+96)\rfloor` sites. All opening
and reading costs are charged.

.. code-block:: console

   python -m tools.risk_research.priced_omitted_mass_demo

.. list-table:: Rejections out of 256 trials at omitted mass 0.003, seed 7812605
   :header-rows: 1

   * - Opening price
     - Adaptive target sites
     - Fixed-depth sites
     - Adaptive rejections
     - Fixed-depth rejections
   * - 0
     - 1024
     - 170
     - 239
     - 109
   * - 32
     - 341
     - 128
     - 145
     - 86
   * - 256
     - 60
     - 46
     - 38
     - 31

For omitted mass zero the two tests each rejected at
most four times in every row. At omitted mass 0.01 and
opening price 256 the rejection counts were 101 and
100. This replay uses one common-depth comparator and
one choice of adaptive site target at each price.


Choosing which chart to validate
--------------------------------

Now suppose a validation query can name one of
:math:`r` charts. Opening a site on chart
:math:`i` has price :math:`p_i` and one
reading costs one. The chart's null and omitted
intervals have fixed margin and Gaussian noise,
with uniform constants in the per-site sequential
test. Let :math:`\alpha_i>0`, of sum one, be
the prescribed weights of the charts in the
support target. Denote the chart's omitted mass
by :math:`\rho_i` and test the joint null
against :math:`\sum_i\alpha_i\rho_i\ge\varepsilon`
for :math:`0<\varepsilon\le1`.

Write :math:`c_i=p_i+1` for the charge for
opening a site and taking its first reading.
Assume :math:`M\ge C_0\log(B+2)` so that
per-site sequential confirmation can be
implemented. This setting uses labelled
chart queries. It does not require the chart
assignment to be inferred from the validation
responses.

.. prf:theorem:: Optimal adaptive allocation across priced charts
   :label: thm-priced-multichart-omitted-mass

   Define the unique smallest :math:`t_\varepsilon`
   for which

   .. math::

      \sum_i\alpha_i\min(1,t_\varepsilon c_i)
                  \ge\varepsilon.

   With hard budget :math:`B`, a test with
   both errors at most one quarter exists if
   :math:`B t_\varepsilon\ge C` and is
   impossible if
   :math:`B t_\varepsilon\le c`, with
   constants uniform over the number of charts,
   their weights, and opening prices.

   If no chart saturates at the threshold
   :math:`t_\varepsilon`, the required
   budget is of order
   :math:`\sum_i\alpha_i c_i/\varepsilon`.
   In general, an optimal allocation for
   the continuous count criterion
   concentrates on charts with
   :math:`t_\varepsilon c_i\le1`.

.. prf:proof::

   Optimize the guaranteed expected number
   of contaminating sites in the continuous
   count model,

   .. math::

      G(B,\varepsilon)=
      \max_{\substack{x_i\ge0\\\sum_i c_i x_i\le B}}
      \min_{\substack{0\le\rho_i\le1\\
                       \sum_i\alpha_i\rho_i\ge\varepsilon}}
                       \sum_i x_i\rho_i.

   The domains are compact convex polytopes.
   Bilinear minimax interchanges the two
   optimizations. For a fixed contaminating
   vector the outer optimum is
   :math:`B\max_i\rho_i/c_i`.
   A prescribed value :math:`t` can bound
   that maximum precisely when the weighted
   omitted mass can be made at least
   :math:`\varepsilon` subject to the
   coordinate bounds
   :math:`\rho_i\le\min(1,tc_i)`.
   This gives
   :math:`G(B,\varepsilon)=Bt_\varepsilon`.
   If :math:`S=\{i:t_\varepsilon c_i\le1\}`,
   the allocation with
   :math:`x_i\propto\alpha_i` on :math:`S`
   and zero elsewhere attains that value
   after normalization to the budget.
   Indeed the adverse weighted mass on
   :math:`S` is at least
   :math:`\varepsilon-\sum_{i\notin S}\alpha_i =t_\varepsilon\sum_{i\in S}\alpha_i c_i`.
   This argument also covers
   :math:`\varepsilon=1`, when
   :math:`S` is the cheapest-chart class.

   For the lower bound fix the joint null
   with the latent point at its positive
   interval edge on every chart. For an
   arbitrary policy, let :math:`x_i` be
   the expected number of opened and
   measured sites of chart :math:`i`
   under that null. These counts satisfy
   the budget constraint. For a vector
   :math:`\rho`, contaminate each chart's
   latent law by that fraction of mass at
   its omitted positive point. Couple
   the histories with the null up to
   the first contaminated opened site.
   Conditional on the full null
   transcript, the contamination labels
   for its opened sites can be assigned
   independently at their respective
   chart rates. Thus total variation
   is at most :math:`\sum_i x_i\rho_i`.
   An adverse feasible vector with
   the value of the inner minimization
   bounds this above by
   :math:`G(B,\varepsilon)`.

   For the upper bound take the
   maximizing :math:`x` in the
   count criterion and write
   :math:`X=\sum_i x_i`. Plan
   :math:`n=\lfloor c_0 X\rfloor`
   site queries. Pick their charts
   independently with probabilities
   :math:`x_i/X`. Use the same two
   sequential walks at each site
   with a global confirmation
   threshold :math:`\log(16n)`.
   Stop and reject also if the
   budget would be exceeded.
   Under every joint null the
   site charge has expectation
   bounded by a fixed multiple of
   :math:`c_i` on chart :math:`i`,
   so the expected planned
   charge is at most order
   :math:`c_0 B`. A sufficiently
   small :math:`c_0` controls
   cost-overrun error. The union
   probability of a false upper
   crossing is at most one eighth.
   For any alternative, a random
   query confirms omitted mass
   with probability at least
   :math:`(2X)^{-1}\sum_i x_i\rho_i`.
   Finishing every query without
   confirmation occurs with
   probability at most
   :math:`\exp(-c_2\sum_i x_i\rho_i)`
   whenever :math:`G(B,\varepsilon)`
   is sufficiently large, which also
   ensures enough planned sites after
   rounding. Thus both errors can
   be controlled with the prescribed
   total budget.

The allocation can be obtained by sorting the opening
prices and solving a monotone piecewise linear equation.
A very expensive chart drops out of the optimal
allocation once its entire weighted mass can be charged
against the target omission tolerance. Until any chart
saturates, the chart query probabilities equal the target
weights.


The replay also checks an exact three-chart allocation.
Let chart weights be :math:`(1/2,3/10,1/5)` and
first-reading charges :math:`(1,5,25)`.
For tolerances :math:`1/10,1/2,4/5` the thresholds
are respectively :math:`1/70,3/20,3/5`.
The resulting chart query probabilities are
:math:`(1/2,3/10,1/5)`, :math:`(5/8,3/8,0)` and
:math:`(1,0,0)`. The last two choices reallocate
effort after the cap of one on some chart-specific
omitted masses becomes binding.


Passive chart labels
--------------------

A different oracle opens sites from a fixed chart
mixture with known probabilities :math:`\pi_i`.
The chart label becomes available with the first
reading, which is charged together with a common
opening price :math:`p`. The policy can choose the
repeat count at the site, while each new site's
chart is sampled from the mixture. Repeatedly
opening sites cannot select a chart without cost
in this oracle.

Let the target weights still be :math:`\alpha_i`.
Define the least omitted mass in the observation
mixture consistent with the target alternative by

.. math::

   h_\pi(\varepsilon)=
     \min_{\substack{0\le\rho_i\le1\\
                     \sum_i\alpha_i\rho_i\ge\varepsilon}}
                  \sum_i\pi_i\rho_i.

Fill the chart fractions in increasing order of
:math:`\pi_i/\alpha_i` until the target tolerance
is reached. This gives the displayed minimum by
the fractional knapsack calculation. With
:math:`L=\lfloor B/(p+1)\rfloor` and a
logarithmic repeat cap, the sharp adaptive
criterion is :math:`L h_\pi(\varepsilon)` of
constant order.

For the lower bound use the minimizing
contamination vector and couple to the point null
on each chart. Among the first :math:`L`
preassigned opens the probability of encountering
a contaminating site is at most
:math:`L h_\pi(\varepsilon)`. This bounds
total variation even with adaptive within-site
repeats. For the upper bound plan order
:math:`L` independent opens and apply the
chart's sequential test when its label becomes
available. Uniform drift and variance constants
give a bounded expected null reading charge
per site. The same global threshold and
budget-exhaustion rule control null error.
Each planned site confirms omitted mass with
probability at least
:math:`h_\pi(\varepsilon)/2` under any
alternative, giving the power bound.

In particular, if :math:`\pi=\alpha`, the
criterion reduces to
:math:`L\varepsilon`. If some chart has
zero observation probability and can carry the
whole target omission, then
:math:`h_\pi(\varepsilon)=0` and the target
cannot be tested. This distinction separates
choosing a chart in a query from remeasuring
sites after observing their chart labels.


For the same three-chart weights as above, the replay uses
passive mixture probabilities :math:`(4/5,3/20,1/20)`.
The three target tolerances then give visible omitted masses
:math:`1/40,1/5,17/25`, respectively. The small observation
weight of the last chart makes it the first place to hide
omitted mass.
