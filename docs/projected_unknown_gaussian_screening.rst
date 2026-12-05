Adapting response screening to an unknown Gaussian width
========================================================

Keep the Gaussian rank-one model of
:doc:`projected_weak_gaussian_screening`, with known reading noise
variance one. The latent variance :math:`\lambda\in(0,1]` is now
unknown. A trace pilot can estimate the depth needed for screening
without knowing the line. It uses site means at geometric depths
and subtracts their known reading-noise energy.

For a scale :math:`t` define the predetermined angular information
per dimension by

.. math::

   x(t)=\frac{Nt\min(1,Ht)}{d},\qquad H=\min(M,N).

.. prf:theorem:: Width-adaptive Gaussian angular risk
   :label: thm-unknown-gaussian-screening-width

   There is one acquisition and estimation procedure, independent
   of :math:`\lambda`, whose squared projector risk is at most
   order

   .. math::

      \min\left\{1,\frac{d-1}{N\lambda\log(1+H\lambda)}\right\}

   whenever :math:`H\lambda\le1` or :math:`N\lambda\ge C d`,
   for a sufficiently large universal constant :math:`C`.
   In the same regimes, when :math:`x(\lambda)\ge C_0` for a
   sufficiently large universal constant :math:`C_0`, its expected
   squared error for the full covariance square root is at most
   order

   .. math::

      \frac{d-1}{N\log(1+H\lambda)}
      +\frac{1}{N\min(1,H\lambda)}.

   At smaller widths in the low-cap regime its root risk is at
   most order :math:`\lambda+t_0`, where :math:`t_0` is the last
   eligible pilot scale or one if there is no eligible scale.
   The procedure obeys the repeat cap and the raw reading budget
   for every observation history.

.. prf:proof::

   Use a dyadic grid of scales :math:`t=1,1/2,\ldots`,
   down to the smallest grid point with :math:`x(t)\ge X_0`,
   where :math:`X_0` is a large fixed constant. Use the zero
   covariance-root estimate and an arbitrary line if the
   grid is empty. At each scale take independent sites with
   depth :math:`m=\min(H,\lceil\sqrt d/t\rceil)`. If
   :math:`\bar Y` is a site mean, the trace statistic

   .. math::

      V=\|\bar Y\|^2-d/m

   has mean :math:`\lambda` and variance
   :math:`2(\lambda+1/m)^2+2(d-1)/m^2`.
   With :math:`b=\lceil C_1(1+d/(m^2t^2))\rceil` sites
   per block, Chebyshev's inequality bounds the chance
   that a block average errs by more than
   :math:`(\lambda+t)/8` by at most one quarter for
   sufficiently large :math:`C_1`. Take a median of
   independent block averages with order

   .. math::

      A(t)= \log(e+x(t))+\log(1+\log(1+Ht))

   blocks. Choosing the constant in the number of
   blocks gives error probability at most order

   .. math::

      x(t)^{-3}(1+\log(1+Ht))^{-2}.

   Stop on the first median at least its pilot scale
   :math:`t`. Output the default estimates if no scale
   crosses. All pilot data can equivalently be
   preassigned for the purpose of bounding failure
   probabilities.

   To bound the pilot cost, set :math:`y=Ht` and
   :math:`w=\min(\sqrt d,y)`. Ignoring universal constants
   for roundings, one block costs at most
   :math:`m+d/(m t^2)\lesssim d/(t w)`. Relative to the
   budget this is at most
   :math:`\min(1,y)/(x(t)w)`. In the range
   :math:`y\le1`, :math:`A(t)\lesssim\log(e+x(t))` and
   :math:`w=y`. When :math:`1<y\le\sqrt d`, the additional
   logarithmic term in :math:`A(t)` is bounded by
   order :math:`y`. When :math:`y>\sqrt d`, use
   :math:`y\le Nt=dx(t)` and
   :math:`\log(1+\log(1+y))\lesssim\sqrt d\,\log(e+x(t))`.
   In each range the total cost at scale :math:`t` is at most
   order :math:`N\log(e+x(t))/x(t)`. The values of
   :math:`x(t)` grow by at least a factor two when a grid
   scale is doubled. The sum of these costs is bounded
   by a constant times :math:`N\log(e+X_0)/X_0`. Increasing
   :math:`X_0` reserves at least three quarters of the total
   budget for fresh observations. Integer rounding is
   included in the block bounds.

   On an accurate trace comparison, the pilot cannot
   cross at :math:`t\ge2\lambda`, and it crosses at
   :math:`t\le\lambda/2`. For :math:`x(\lambda)\ge 16 X_0`
   the grid contains an eligible point in
   :math:`[\lambda/4,\lambda/2]`. The probability of
   missing such a crossing or of crossing above
   :math:`2\lambda` is at most order

   .. math::

      \delta(\lambda)=
        x(\lambda)^{-3}(1+\log(1+H\lambda))^{-2}.

   This follows by summing geometrically over pilot
   scales in the grid above :math:`2\lambda` and bounding
   the failure probability at the eligible point below
   :math:`\lambda/2`. Moreover, the expected value of a
   prematurely selected scale, restricted to selections
   above :math:`2\lambda`, is :math:`O(\lambda\delta(\lambda))`.
   Multiplying each failure probability by its scale still
   gives a convergent geometric sum because :math:`x(t)`
   grows at least linearly in :math:`t`.

   On a good pilot event, the selected :math:`t` is
   comparable to :math:`\lambda`. Use one fresh quarter
   of the raw budget for the angular estimator.
   If :math:`Ht` is bounded, use common depth of order
   :math:`\min(H,1/t)` and PCA as in
   :prf:ref:`thm-weak-gaussian-response-screening`.
   Otherwise group batches at depth of order :math:`1/t`
   and use Gaussian response screening. Rescaling the
   means by :math:`1/\sqrt t` puts both latent and
   reading variances between fixed positive constants.
   The proof of :prf:ref:`thm-gaussian-response-screening`
   is uniform there. In the large-cap regime the
   normalized budget remains at least order :math:`d`
   when :math:`N\lambda\ge C d`, allowing the
   initial direction estimate. Rounding the raw budget
   for each stage costs at most a constant factor in
   the nontrivial regimes. The conditional angular risk
   is bounded by the displayed rate. The bad pilot
   contributes at most order :math:`\delta(\lambda)`
   to angular risk, which is no larger than that rate
   because :math:`x(\lambda)\gtrsim1`.

   For the covariance-root estimator use a separate
   quarter of the budget to estimate variance along
   the fitted unit direction :math:`\widehat u`.
   At common depth :math:`m'\asymp\min(H,1/t)` the
   projected site means have variance
   :math:`\theta+1/m'`, where
   :math:`\theta=\lambda|\widehat u^\top u|^2`.
   Estimate :math:`\theta` by the sample second
   moment minus :math:`1/m'`, clipped between
   zero and a sufficiently large fixed multiple of
   :math:`t`. On a good pilot and squared overlap
   at least one half, the clipping interval contains
   :math:`\theta`. The conditional squared error for
   its square root is at most the variance-estimation
   error divided by :math:`\theta`, of order

   .. math::

      \frac{(\theta+1/m')^2}{(N/m')\theta}
        \ \lesssim\ \frac{1}{N\min(1,H\lambda)}.

   If the squared overlap is below one half its
   contribution is at most order :math:`\lambda` times
   the angular risk by clipping and Markov's inequality.
   The squared Frobenius distance from
   :math:`\sqrt\theta P_{\widehat u}` to
   :math:`\sqrt\lambda P_u` is also at most a constant
   times :math:`\lambda\|P_{\widehat u}-P_u\|_F^2`.
   This follows by first replacing :math:`\sqrt\theta`
   by :math:`\sqrt\lambda` and applying the squared
   triangle inequality. Finally, the bad pilot
   contributes :math:`O(\lambda\delta(\lambda))`
   by the scale-weighted bound for an early crossing
   and by clipping or zero output for a late crossing
   or no crossing.

   It remains to treat :math:`x(\lambda)<16X_0` in the
   low-cap regime. The desired projector bound there
   has constant order, so any output projector suffices.
   If the grid is nonempty, let :math:`t_0` be its
   last scale. A crossing at scale at most
   :math:`2\lambda` has fitted energy at most order
   :math:`\lambda`. For a crossing above that scale,
   sum the corresponding scale-weighted error
   probability over eligible scales at or above
   :math:`\max(t_0,2\lambda)`. The resulting bound
   is of order at most :math:`t_0+\lambda` by the
   same geometric sum as before. Zero output also
   has this risk order. In the empty-grid case
   zero output has squared error :math:`\lambda`.

A pointwise covariance-root bound that vanishes with the width
at a fixed budget is incompatible with a nonzero estimate at
larger widths. For a finite budget, preassigning the finite
Gaussian response arrays shows that transcript distributions
are mutually absolutely continuous across all widths, including
zero, and converge in total variation as the width goes to
zero. If the squared root risk tends to zero, the estimate
itself tends to zero in probability as the width goes to zero.
Total variation convergence then forces the zero estimate
almost surely at width zero. Mutual absolute continuity
extends that conclusion to all widths. The term involving the
pilot cutoff accommodates that finite-budget constraint.
