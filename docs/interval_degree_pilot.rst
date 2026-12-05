An optimal curvature pilot for interval degree selection
========================================================

Suppose the mean on an interval is :math:`f(t)=\ell(t)+\gamma h(t)`,
with :math:`\ell` an unknown affine function and
:math:`h(t)=2t(1-t)`. A pilot measures :math:`f` at chosen
coordinates with independent Gaussian errors of known variance
:math:`\sigma^2>0`. Each reading costs one call and coordinates
can be chosen adaptively. After the pilot, the fitting design uses
independent readings. The degree threshold in
:prf:ref:`thm-finite-design-quadratic-degree-budget` makes
:math:`|\gamma|` the relevant signal.

An exact Gaussian comparison
----------------------------

.. prf:theorem:: Minimax scalar experiment for the curvature pilot
   :label: thm-interval-degree-pilot-gaussian

   At a budget :math:`N` divisible by four, the minimax experiment
   for a loss depending only on :math:`\gamma` and the final
   decision is a single Gaussian observation with mean
   :math:`\gamma` and variance :math:`16\sigma^2/N`.
   A fixed design attains it by using :math:`N/4` readings
   at each endpoint and :math:`N/2` at the midpoint. For any
   other budget the same Gaussian experiment is a lower bound
   on minimax risk, and the largest multiple of four within
   the budget supplies an upper bound when it is positive.

.. prf:proof::

   Let :math:`\overline Y_0,\overline Y_{1/2},\overline Y_1` be
   the three sample means. The contrast
   :math:`2\overline Y_{1/2}-\overline Y_0-\overline Y_1`
   has mean :math:`\gamma` for every affine nuisance function
   because :math:`h(1/2)=1/2`. Independence gives variance
   :math:`16\sigma^2/N` at the stated counts.

   For a lower bound, restrict the affine nuisance function
   to :math:`-\gamma/4`. At any query the mean is then
   :math:`\gamma(h(t)-1/4)`. Suppose instead that
   :math:`G_i\sim N(\gamma/4,\sigma^2)` can be read independently
   for :math:`i=1,\ldots,N`. To simulate a query at
   :math:`t_i` chosen from the simulated history, set
   :math:`w_i=4h(t_i)-1\in[-1,1]` and return

   .. math::

      w_iG_i+\sqrt{1-w_i^2}\,Z_i,
      \qquad Z_i\sim N(0,\sigma^2)

   with independent :math:`Z_i`. Conditional on the simulated
   past, its mean and variance match the intended query. Thus
   every adaptive transcript in the restricted subfamily can
   be simulated from the independent :math:`G_i`. Their mean is
   sufficient for :math:`\gamma`, and four times that mean has
   variance :math:`16\sigma^2/N`. This bounds the minimax risk
   of any pilot for the full nuisance class. The contrast
   achieves the bound at the stated budgets.

An exact two-sided degree decision
----------------------------------

Fix :math:`0\le a<b`. Choose affine when
:math:`|\gamma|\le a` and quadratic when :math:`|\gamma|\ge b`,
with no loss specified in between. At budgets divisible by four let
:math:`X` be the scalar observation in the theorem and write
:math:`V=16\sigma^2/N`. The minimax rule selects quadratic
if :math:`|X|>c`, where :math:`c` is the unique solution of

.. math::

   \Pr_{a}(|X|>c)=\Pr_{b}(|X|\le c).

The common value is the minimax probability of choosing the wrong
degree. For a threshold rule, the worst errors occur at
:math:`|\gamma|=a` and :math:`|\gamma|=b` because the folded
Gaussian variable increases stochastically with :math:`|\gamma|`.
For a lower bound, averaging either sign at each boundary gives the
ratio of the two folded densities, proportional to
:math:`\cosh(bx/V)/\cosh(ax/V)` for :math:`x\ge0`.
It is strictly increasing for :math:`x>0` since
:math:`b\tanh(bx/V)>a\tanh(ax/V)`. Thresholds therefore give
the efficient testing curve for these two mixtures. Equalizing the
two errors minimizes their maximum. Both cases remain true when
:math:`a=0`.

Near the optimal fitting threshold
----------------------------------

At fitting budget :math:`B` divisible by four, the degrees tie at
:math:`|\gamma|=\sigma\sqrt{6/B}`. Fix
:math:`0\le u<\sqrt6<v` and consider the two signals
:math:`u\sigma/\sqrt B` and :math:`v\sigma/\sqrt B`,
which favor different degrees. A pilot of :math:`N` readings
has worst error at least

.. math::

   \Phi\!\left(-\frac{(v-u)\sqrt{N/B}}8\right).

This follows by restricting to the positive pair and using their
Gaussian midpoint test in the information lower bound. If
:math:`N=o(B)`, the lower bound tends to one half. To guarantee
error at most :math:`\alpha<1/2` on this pair requires

.. math::

   N\ \ge\ \frac{64B[\Phi^{-1}(1-\alpha)]^2}{(v-u)^2}.

The comparison charges the pilot separately from the fit. Its
limitation concerns curvature differences on the scale of the
finite-budget degree threshold.

Curvature pilots on a graph with shared endpoints
-------------------------------------------------

Let a finite graph have an interval chart on each edge, with distinct
endpoints and at least one incident edge at every vertex. Observations
on an edge have unknown endpoint means and one curvature, as above.
Means at a shared vertex are identified. For prescribed positive
weights :math:`w_e`, minimize the weighted sum of the variances of
linear unbiased curvature estimates. Normalize the coefficient per unit
noise variance and factor out the number of readings.

.. prf:theorem:: Globally optimal curvature pilot on an interval graph
   :label: thm-interval-degree-pilot-graph

   The unique optimal probability design places mass on every vertex
   and on one interior site per edge. For a site vector
   :math:`t=(t_e)_e`, use :math:`\tau_{v,e}=t_e` at the endpoint
   with coordinate zero and :math:`\tau_{v,e}=1-t_e` at the other
   endpoint. Define

   .. math::

      c_v(t)=\sum_{e\ni v}\frac{w_e}{4\tau_{v,e}^2},
      \qquad
      c_e(t)=\frac{w_e}{4t_e^2(1-t_e)^2}.

   The sites are found by minimizing the strictly convex function

   .. math::

      L(t)=\sum_v\sqrt{c_v(t)}+\sum_e\sqrt{c_e(t)}

   over :math:`0<t_e<1`. Give each site mass proportional to the
   corresponding square root. The variance coefficient is :math:`L(t)^2`
   at the minimizing sites.

.. prf:proof::

   With one interior site on each edge, its curvature estimate is the
   site mean minus the affine interpolation of the two vertex means,
   divided by :math:`h(t_e)`. The squared response of this contrast
   to independent site means gives the displayed :math:`c_v,c_e`.
   For fixed sites the optimum allocation follows from Cauchy–Schwarz
   over the reciprocal variances. A vertex term of :math:`L` is a
   Euclidean norm of positive convex reciprocal functions, so it is
   convex. Each edge term is a positive multiple of
   :math:`1/t_e+1/(1-t_e)`, which is strictly convex and diverges
   at the endpoints. Thus the joint site problem has a unique
   interior minimizer.

   Let :math:`M` be its information in vertex-mean and curvature
   parameters, and let :math:`G` be the diagonal quadratic form with
   weights :math:`w_e` on curvatures and zeros on vertex means.
   The design has full rank, since these parameters and the site means
   determine each other. Put :math:`F=\operatorname{tr}(GM^{-1})`.
   At an arbitrary coordinate :math:`s` on edge :math:`e`, let
   :math:`f_e(s)` be its evaluation row. The sensitivity is

   .. math::

      S_e(s)=f_e(s) M^{-1}GM^{-1}f_e(s)^\top.

   In the equivalent site-mean coordinates the optimal information
   is diagonal with the chosen masses. The square-root allocation
   makes the sensitivity equal to :math:`F` at every support site.
   Hence :math:`F-S_e(s)` vanishes at zero, one, and the selected
   :math:`t_e`. Its derivative at :math:`t_e` vanishes as well.
   In fact, varying that site with all masses fixed makes the
   variance derivative equal to its negative mass times
   :math:`S_e'(t_e)`, and the design minimizes this variation.

   The sensitivity is a quartic with positive leading coefficient.
   The quadratic coefficient of the evaluation row is a nonzero
   multiple of the coordinate for curvature :math:`e`.
   Its squared norm in :math:`M^{-1}GM^{-1}` is positive because
   the curvature's own diagonal entry in :math:`M^{-1}` is positive
   and its weight in :math:`G` is positive. Consequently
   :math:`F-S_e(s)` is a positive multiple of
   :math:`s(1-s)(s-t_e)^2`. This proves the sensitivity bound
   on every edge, with strict inequality away from the chosen sites.

   For any competitor's information :math:`N` that estimates all
   curvatures, the range of :math:`G` is contained in the range
   of :math:`N`. The Frobenius inner product of
   :math:`N^{1/2}M^{-1}G^{1/2}` and
   :math:`(N^+)^{1/2}G^{1/2}` equals :math:`F`.
   The first squared norm is the competitor's average sensitivity,
   bounded by :math:`F`, and the second is its variance coefficient.
   Cauchy–Schwarz proves that the coefficient is at least :math:`F`,
   including for singular estimable competitors. Equality requires
   support in the sensitivity equality set. In site-mean coordinates
   every listed site affects at least one curvature contrast, so
   omitting any listed site loses estimability. The unique
   square-root allocation completes the uniqueness claim.

For integer budgets, the optimal counts at these sites are given by
the reciprocal-count rule in
:prf:ref:`thm-finite-design-integer-allocation`. The exact
rounding loss in :prf:ref:`cor-graph-polynomial-rounding-loss`
also applies to these curvature variance weights. It quantifies
the gap above the probability-design lower bound at a hard budget.

Closed form for an equiweighted star
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. prf:corollary:: Minimum average curvature variance on an equiweighted star
   :label: thm-interval-degree-pilot-star

   Let a star have :math:`m` edges with :math:`w_e=1/m` and
   coordinate zero at the shared endpoint. Use the shared endpoint,
   every outer endpoint, and one point at :math:`t_*` on each edge.
   Put

   .. math::

      A=1+\sqrt m,\qquad B=2\sqrt m,\qquad
      t_*=\frac{\sqrt A}{\sqrt A+\sqrt B}.

   Give those locations weights proportional to
   :math:`1-t_*` at the center, :math:`t_*/\sqrt m`
   at each outer endpoint, and :math:`1/\sqrt m` at each
   interior point. This globally minimizes average curvature
   variance over probability designs. The coefficient is
   :math:`(\sqrt A+\sqrt B)^4/4`. For :math:`m>1`
   the optimal interior location lies closer to the shared
   endpoint than the midpoint.

.. prf:proof::

   By uniqueness and permutation symmetry in
   :prf:ref:`thm-interval-degree-pilot-graph`, all edges use the
   same coordinate :math:`t`. The square roots in the
   graph objective are

   .. math::

      \frac{1-t}{h(t)},\qquad
      \frac{t}{\sqrt m\,h(t)}\quad(m\ \text{outer sites}),\qquad
      \frac1{\sqrt m\,h(t)}\quad(m\ \text{interior sites}).

   The center weight accounts for its use on all edges.
   Allocating in proportion to the square roots gives a
   variance coefficient of :math:`L(t)^2`, where

   .. math::

      L(t)=\frac{1+\sqrt m+(\sqrt m-1)t}{h(t)}
          =\frac12\left(\frac A t+\frac B{1-t}\right).

   Minimizing yields :math:`t_*` and the proposed value.

.. code-block:: console

   python -m tools.risk_research.interval_degree_pilot_demo

The replay evaluates the folded-Gaussian equal-error threshold,
checks its error using actual endpoint and midpoint pilots, and
prints the lower bound for several pilot-to-fitting budget ratios.
It also checks the quartic sensitivity factorization on stars
with one, two, four and sixteen edges and a weighted three-edge
cycle. On the cycle the coefficient is 32.38420526 at the optimized
sites and 32.43180448 at the midpoints, with optimal weights in
both cases.
