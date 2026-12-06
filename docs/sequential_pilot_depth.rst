Sequential pilot batches near a depth transition
================================================

The fixed pilot count in :doc:`joint_pilot_fitting_budget`
gives a uniform relative risk bound of
:math:` 1+O(B^{-1/3})`. If the uncertainty interval meets
only one depth transition, stopping calibration using its
contrasts improves the bound to
:math:` 1+O(\sqrt{\log B/B})`.

Use the same fixed-design Gaussian model and common
budget :math:`B`. Let the interval :math:`[a,b]` with
:math:`a>0` contain the transition
:math:`t_\times=h/[c m(m+1)]` between depths
:math:`m` and :math:`m+1`. Assume the smallest
minimizer of :math:`w_j(t)=(h+cj)(t+1/j)` over all
positive depths belongs to this pair throughout the
interval. Take pilots at either of these depths with
:math:`m_0\ge2`. For any :math:`t`, the excess
per-unit-budget risk of the worse depth equals
:math:`c|t-t_\times|`. This follows by subtracting
the two affine risk functions.

A stopping rule using only contrasts
------------------------------------

Open successive pilot blocks containing :math:`g_j=2^j`
batches, starting at :math:`j=1`. Set the last possible
block :math:`J` so that its inclusion keeps the total
pilot cost within :math:`B/2`. In each block compute
:math:`T_j` using its within-batch and centered
between-batch contrasts, as in
:doc:`calibrate_batch_correlation`. Use the estimate
:math:`\widehat t_j=\operatorname{proj}_{[a,b]}(T_j-1/m_0)`.

Here is one valid radius. Set :math:`x_j=8\sqrt{\log B/g_j}`
and take

.. math::

   r_j=\begin{cases}
     b-a, & x_j>1/2,\\
     \min(b-a,\,4(b+1/m_0)x_j), & x_j\le1/2 .
   \end{cases}

For a normalized chi-squared variate :math:`Z` with
:math:`\nu` degrees of freedom, the exponential moment
formula gives
:math:`\Pr(|Z-1|>x)\le2\exp(-\nu x^2/8)` for
:math:` 0<x\le1/2`. The two Chernoff exponents are
:math:`\nu(x-\log(1+x))/2` and
:math:`\nu(-x-\log(1-x))/2`. The corresponding
expressions in parentheses are at least :math:`x^2/3`
and :math:`x^2/2` by integrating their derivatives.
When both normalized chi-squared factors of the F statistic
lie within :math:`x_j` of one, their ratio lies within
:math:` 4x_j` of one. Both degrees of freedom are at
least :math:`g_j/2`. Hence
:math:`|\widehat t_j-t|\le r_j` for all possible
blocks outside an event of probability :math:`O(B^{-3})`,
by summing the per-block bounds. Uniformly,
:math:`r_j\le K\sqrt{\log B/g_j}` for a constant
:math:`K` depending only on the fixed interval and pilot depth.

Stop at the first block with
:math:`|\widehat t_j-t_\times|>r_j`, or at the last
possible block. Choose the fitting depth that minimizes
:math:`w_\ell(\widehat t_j)` over the two depths
:math:`\ell=m,m+1`, and spend the rest of the
budget on fresh batches at that depth. Pool all acquired
pilot means with their batch counts and then combine that
pooled pilot mean with the fresh mean. Use the inverse-variance
weights computed at the stopping estimate. Each block's
grand mean is independent of the contrasts of every
potential block. Conditional on the contrasts and stopping
index, the pooled pilot and fresh means are independent
and unbiased, so the prediction risk keeps the usual
fixed-weight form.

Uniform excess risk with pilot reuse
------------------------------------

Work first on the event that every radius covers the
true value. Write :math:`\Delta=|t-t_\times|`,
:math:`g=g_j` for the size of the stopping block and
:math:`G` for the total number of pilot batches.
Then :math:`G\le2g`. At an early stop the fitting
depth is optimal. At the cap, a wrong fitting depth
implies :math:`\Delta\le r_J`. The size
:math:`g_J` is of order :math:`B` because the
total geometric sum would exceed the pilot allocation
if the next block were included. Thus the fresh depth
can incur at most :math:`O(\sqrt{\log B/B})` in
relative excess risk.

The pilot depth need not be optimal, but its relative
per-unit excess is at most a constant times :math:`\Delta`.
If the stop is after the first block, failure to stop in
the preceding block implies
:math:`\Delta\le 2 r_{j-1}`. Since the block size
doubles, this yields :math:`\Delta^2 G=O(\log B)`.
The same bound holds at the first block since
:math:`\Delta` is bounded. The pilot spending share
is :math:`O(G/B)`, so its contribution to the
relative excess is at most a constant times

.. math::

   \min\!\left(\Delta,\frac{\log B}{B\Delta}\right)
     \le \sqrt{\frac{\log B}{B}}
   \qquad (\Delta>0).

At the transition the depth loss is zero. The weighted
arithmetic mean of the two per-unit risk ratios bounds
the optimal pooled relative risk, as in
:doc:`joint_pilot_fitting_budget`. Rounding the
fresh budget contributes a further :math:`O(B^{-1})`.

For the estimated pooling weights, let :math:`k`
be the number of fresh batches. The quadratic penalty
in :doc:`joint_pilot_fitting_budget` can retain its factor
:math:`Gk/(G+k)^2\le G/k` by bounding the variance
multipliers below using :math:`a>0`. Since
:math:`k=\Omega(B)` and
:math:`G|\widehat t_j-t|^2=O(\log B)`, this penalty
is :math:`O(\log B/B)`. On the exceptional event the
relative risk is bounded uniformly. All estimates are
clipped to the fixed interval, at least half the budget
is available for fresh batches, and the same weight
penalty is bounded since :math:`G/k=O(1)`.
Taking expectations gives

.. math::

   \sup_{t\in[a,b]}
      \mathbb E_t\!\left[\frac{R_{\mathrm{reuse}}}{Q_B(t)}\right]
     \le 1+O\!\left(\sqrt{\frac{\log B}{B}}\right).

The replay evaluates the stopping decisions and conditional
risk near and away from the transition, using the per-unit
information bound for the known-covariance oracle.

.. code-block:: console

   python -m tools.risk_research.sequential_pilot_depth_demo
