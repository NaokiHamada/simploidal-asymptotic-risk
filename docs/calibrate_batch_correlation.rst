Calibrating the shared variance with pilot batches
===================================================

The minimax designs in :doc:`replicate_batch_budget` use an
interval for the shared variance multiplier :math:`t`. In the
Gaussian model, pilot batches at a common design supply such an
interval even when the independent covariance is unknown. The
same pilot readings can also supply a mean for fitting.

Take :math:`g\ge2` independent pilot batches with :math:`m\ge2`
readings each. Each reading has the same unknown vector mean
:math:`F\theta`. In a batch the shared Gaussian error has
covariance :math:`tV` and the individual Gaussian errors
have covariance :math:`V\succ0`, with all components
independent before the shared error is added. Take a fixed
nonzero direction :math:`u` and project the pilot vectors
onto it. Write the resulting readings as :math:`x_{ij}`,
their batch means as :math:`\bar x_i` and their grand mean
as :math:`\bar x`. Use the mean squares

.. math::

   W=\frac{\sum_{i,j}(x_{ij}-\bar x_i)^2}{g(m-1)},\qquad
   A=\frac{\sum_i(\bar x_i-\bar x)^2}{g-1}.

Let :math:`v=u^\top Vu>0` and :math:`a=t+1/m`.
Within each batch an orthogonal contrast basis splits the
Gaussian vector into its mean and :math:`m-1` independent
directions of variance :math:`v`. Across the batch means
an orthogonal basis splits off the grand mean, leaving
:math:`g-1` independent directions of variance :math:`av`.
The two groups of contrasts are independent. In particular,
with :math:`T=A/W`,

.. math::

   T/a\ \sim\ F_{g-1,\,g(m-1)} .

Let :math:`f_l,f_u` denote the lower and upper equal-tailed
quantiles of that distribution with total tail probability
:math:`\delta`. The interval

.. math::

    \left[\max(0,T/f_u-1/m),\ \max(0,T/f_l-1/m)\right]

has coverage :math:` 1-\delta` for :math:`t>0` and
:math:` 1-\delta/2` at :math:`t=0`. For positive
:math:`t`, projecting the endpoints onto the nonnegative
axis preserves the coverage event. At zero, the event
requires only that the projected lower endpoint be zero.
The projected interval is defined for every positive
realization of :math:`W`, including when both unprojected
endpoints are negative.

The unprojected interval for :math:`a=t+1/m` has
multiplicative width :math:`f_u/f_l`, independent of
the pilot observations. For a specified pilot budget
:math:`B_0`, cost :math:`h` per opened batch and price
:math:`c` per reading, minimize this width by comparing
the feasible pairs :math:`(g,m)` with
:math:`g(h+cm)\le B_0`. This criterion concerns uncertainty
in the pilot mean variance relative to the independent
variance. The width in :math:`t` and the later prediction
risk also depend on the observed statistic.

Pilot depth for large budgets
-----------------------------

For fixed depth :math:`m` and large pilot budget :math:`B_0`,
use :math:`g=\lfloor B_0/(h+cm)\rfloor`. If
:math:`z=z_{1-\delta/2}` is the standard normal quantile,
the log multiplicative width satisfies

.. math::

   \sqrt{B_0}\log(f_u/f_l)
   \ \longrightarrow\
   2z\sqrt{2(h+cm)\frac{m}{m-1}} .

The smallest minimizing integer depth for this limit is the
first :math:`m\ge2` such that
:math:`m(m-1)\ge(h+c)/c`. Equality also permits depth
:math:`m+1`. Every sequence of finite-budget optima has bounded
depths, and if the limiting minimizer is unique then the
finite-budget optima eventually use that depth.

For the limit, write the log F variate as the difference of
independent log normalized chi-squared variates with
degrees :math:`g-1` and :math:`g(m-1)`. The central limit
theorem and delta method give a standard normal limit after
division by :math:`\sqrt{2/(g-1)+2/[g(m-1)]}`.
Convergence of the two quantiles gives the formula. If
:math:`m` and :math:`g` both diverge, the second term
is negligible, and the log width has order
:math:`g^{-1/2}`. Its product with :math:`\sqrt{B_0}`
then diverges since :math:`B_0/g\ge h+cm`.
For bounded :math:`g` the width stays away from zero
along any subsequence with fixed numerator degrees, whether
the denominator degrees are fixed or diverge. These cases
exclude an unbounded depth for an optimal pilot, since a
fixed depth using all affordable batches has log width
of order :math:`B_0^{-1/2}`.

For a fixed depth and any feasible sequence of batch counts
with :math:`g\to\infty`, the quantile limit combined with
:math:`B_0/g\ge h+cm` gives the same expression as a lower
bound on the limiting scaled log width. Using all
affordable batches attains it. Over the bounded set of
optimal depths the limiting criterion can thus be minimized
over integers. Its squared factor
:math:`(h+cm)m/(m-1)` has forward difference
:math:`c-(h+c)/[m(m-1)]`, which gives the threshold.

Reusing the pilot mean
----------------------

The same orthogonal contrasts can be taken on full
vectors. The full vector grand mean is independent of all
within-batch contrasts and all centered between-batch
contrasts. Its covariance is :math:`(t+1/m)V/g`.
Consequently, after conditioning on the pilot contrasts,
the grand mean remains an unbiased observation at
:math:`F` with that covariance. Later independent batches
can be chosen and combined with the pilot mean using
weights that depend on the contrasts.

For the fixed-design prediction problem, the pilot mean
adds precision :math:`gq_t(m)` to the known-variance
budget oracle. Every prechosen weighted risk, including
the pilot mean, is affine in :math:`t` after dividing out
the common trace factor. Thus the endpoint argument still
applies if both the proposed estimator and the oracle can
use the pilot mean. If the post-pilot allocation and
weights guarantee worst ratio :math:`\widehat r` on
the reported interval, the comparison of conditional
prediction risk to that oracle is at most
:math:`\widehat r` with pilot probability at least
:math:` 1-\delta`. The probability is over the pilot
contrasts used to choose the design.

The replay compares feasible pilot depths, checks interval
coverage for simulated Gaussian batches, and verifies the
endpoint risk bound for a weighted fit that reuses the
pilot mean.

.. code-block:: console

   python -m tools.risk_research.calibrate_batch_correlation_demo
