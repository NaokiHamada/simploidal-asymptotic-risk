Calibrating noise after response-dependent site selection
=========================================================

Repeat residuals can calibrate Gaussian noise after adaptive
site selection if the calibration batches are fresh. Reusing
the screening reading in a selected site's residual can
bias the calibration. This distinction matters when the
selected sites have large first responses.

Start with independent primary site batches of predetermined
depths :math:`m_i`. Their site means are used in a target
polynomial-moment estimate. A policy can acquire additional
fresh batches at existing or new sites, selecting each batch
location and size based on primary means, external independent
randomization, and means of previous fresh batches. The
policy does not use the within-batch contrasts or scatter for
those decisions. Every reading error is independent centered
Gaussian with common unknown covariance :math:`\Sigma`,
independent of the latents. The batches use disjoint readings.

.. prf:theorem:: Fresh adaptive residual calibration
   :label: thm-fresh-adaptive-repeat-calibration

   Let :math:`W` be the pooled within-batch scatter from
   only the newly acquired batches and let
   :math:`\nu=\sum_\ell(r_\ell-1)`, where
   :math:`r_\ell` is the size of fresh batch
   :math:`\ell`. Suppose the policy always leaves
   :math:`\nu\ge\nu_0\ge1` and respects a hard
   acquisition budget. Condition on the recorded
   means, selected sites, batch counts and acquisition
   seed. Then :math:`W` has Wishart law with
   :math:`\nu` degrees and scale :math:`\Sigma`.

   Applying the correction of
   :prf:ref:`thm-wishart-deconvolved-moments`
   to the primary site means with this pair
   :math:`(W,\nu)` therefore yields unbiased
   latent moments. Under the bounded moments and
   fixed-degree conditions of that theorem, its
   variance for deterministic primary weights satisfies

   .. math::

      C\left[\sum_i w_i^2+
        \frac{1}{\nu_0}
           \left(\sum_i\frac{|w_i|}{m_i}\right)^2\right].

.. prf:proof::

   Conditional on the latent vectors, produce
   each chosen fresh batch by drawing an independent
   mean noise with covariance :math:`\Sigma/r_\ell`
   and :math:`r_\ell-1` independent contrast
   noises of covariance :math:`\Sigma`. An
   orthonormal transform with mean and contrast
   coordinates gives the conditional law of the
   batch readings. The policy's next batch choice
   is a function of the mean path and random seed.
   Thus after conditioning on the latent vectors,
   seed and entire chosen mean path, every included
   contrast is still an independent centered
   Gaussian vector with covariance :math:`\Sigma`.
   Their outer-product sum is exactly the fresh
   batch scatter. Since the conditional law depends
   only on the observed degrees :math:`\nu`,
   removing the latent vectors from the conditioning
   gives the same Wishart law.

   Conditional on the recorded means and degrees,
   directional moments of :math:`W` divided by
   :math:`D_{\nu,k}` have expectation exactly
   :math:`(t^\top\Sigma t)^k`. Consequently the
   conditional mean of the adaptive correction is
   the usual Gaussian-adjusted polynomial applied
   to the primary observations, with true
   :math:`\Sigma`. The primary batches were
   predetermined, so averaging these adjusted
   polynomials gives the target moment after
   removing the conditioning. Their ordinary
   independent-site variance is at most order
   :math:`\sum_i w_i^2`.

   For the remaining conditional variance,
   the bounded-degree polynomial difference bound
   used in
   :prf:ref:`thm-wishart-deconvolved-moments`
   applies uniformly at :math:`\nu\ge\nu_0`
   with the primary means now fixed. The
   standard deviation of the correction
   for primary site :math:`i` is at most
   :math:`C(1+\|\bar Y_i\|^q)/(m_i\sqrt{\nu_0})`,
   where :math:`q` is the moment degree.
   The factor :math:`1/m_i` follows
   because all scatter-dependent terms involve
   at least one noise covariance factor.
   Minkowski's inequality over sites and finite
   primary moments give the second variance term
   after taking expectations. Add the variance
   of the conditional mean.

The distinction is between primary means and fresh residuals.
The number of calibration degrees can depend on the observed
responses. Their conditional Wishart law comes from using new
batches whose own contrasts are hidden from the decision rule.
The primary observations continue to represent the original
latent population after calibration.

Reusing a selected first reading
--------------------------------

With independent standard Gaussian noise and zero latent value
at every site, take one first reading at each of
:math:`n>1` sites and select the largest absolute one.
If :math:`Y_*` denotes the selected first reading and
:math:`Y'` is an independent follow-up there, the
two-reading variance estimate
:math:`(Y_*-Y')^2/2` has expectation

.. math::

   \frac{\mathbb E\max_i Y_i^2+1}{2}>1.

The high first reading was used for selection and also appears
in the purported residual. A fresh pair at the same selected
site has ordinary unit expected variance. This example
persists with a large number of candidate sites and can
bias the corrected second moment even if the reading
errors themselves are exactly Gaussian.


Unknown noise scale in the support validation test
--------------------------------------------------

The high-cap omitted-mass test can calibrate its noise scale
from a constant number of independent repeat pairs. The
following bounds also track the reading variance explicitly,
so the noise scale may vary with the overall budget.

In the priced scalar setting of :doc:`priced_omitted_mass_testing`,
put :math:`g=b-a`, :math:`r=\sigma^2/g^2`, and

.. math::

   L=\frac{B}{p+1+r}.

Assume :math:`L` is large and the cap is at least a sufficiently
large constant times :math:`(1+r)\log L`.

.. prf:theorem:: Uniform noise and site prices in high-cap support testing
   :label: thm-noise-priced-omitted-mass

   For known reading variance, the adaptive omitted-mass
   threshold, up to universal constants, is

   .. math::

      \frac{p+1+r}{B}.

   The predetermined threshold is of order

   .. math::

      \frac{p+1+r\log L}{B}.

   The adaptive upper bound also holds with unknown reading
   variance if its scale is first estimated from a fixed
   number of independently acquired pairs. The bounds are
   uniform in the price and noise ratio under the stated
   high-cap and large-:math:`L` conditions.

.. prf:proof::

   Use the signed Gaussian walks of
   :prf:ref:`thm-adaptive-omitted-mass-testing`.
   Their null drift is at most
   :math:`-1/(2r)` and the increment variance
   is :math:`1/r`. A fixed negative lower
   threshold has expected hitting time of
   order at most :math:`1+r` uniformly
   under the null. Indeed, after a
   sufficiently large constant times
   :math:`r` steps the Gaussian probability
   of remaining above the lower threshold
   is bounded by :math:`e^{-c j/r}`, and
   the geometric tail sums to order
   :math:`1+r`. Use order :math:`L` planned
   sites and a confirmation threshold
   of order :math:`\log L`. The expected
   planned null cost is order
   :math:`L(p+1+r)`, with the multiplier
   in the planned count chosen small enough
   to control budget overruns. At an
   omitted site the opposite drift and
   the assumed cap give confirmation
   probability bounded below. Thus
   omitted mass of order :math:`1/L`
   is sufficient.

   For the lower bound, the site-opening
   coupling requires
   :math:`\rho\gtrsim(p+1)/B`. To obtain
   the noise term, preassign independent
   Bernoulli :math:`\rho` contamination
   labels to all prospective sites under
   both hypotheses. Under the null, give
   every site latent value :math:`a`
   regardless of label. Under the
   alternative only the labelled
   sites have latent value :math:`b`.
   The acquisition policy still sees only
   the original readings. For the entropy
   calculation augment its transcript with
   the preassigned labels. Their prior law
   is the same under both hypotheses.
   Conditional on the augmented history,
   each reading at a labelled site costs
   relative entropy :math:`1/(2r)`
   in the null-to-alternative direction,
   and every other reading costs zero.
   Under the null the labelled indicators
   are independent of every acquisition
   decision. The chain rule therefore
   gives an augmented entropy bound
   :math:`B\rho/(2r)`, and the original
   transcript is less informative.
   Together the two lower bounds give
   the adaptive threshold.

   For the predetermined upper bound use
   common depth of order
   :math:`1+r\log L` and the midpoint
   threshold on site means. There are
   at most order :math:`L` sites at
   this depth. The Gaussian union bound
   controls the null and an omitted
   site gives confirmation with fixed
   probability. This supplies the
   stated upper threshold.

   For the predetermined lower bound use
   the same point-null and mixture pair.
   Put :math:`m_0=\max(1,(r/2)\log L)`.
   Deep sites with :math:`m\ge m_0`
   have total contamination probability
   at most :math:`\rho B/(p+m_0)`.
   If :math:`m_0=1` there are no
   shallow sites. Otherwise the
   shallow-site chi-square sum is
   bounded by

   .. math::

      \rho^2 B\frac{\exp(m_0/r)-1}{p+m_0}.

   This follows because
   :math:`(\exp(m/r)-1)/(p+m)`
   is nondecreasing in
   :math:`m\ge0`. At
   :math:`\rho\le c(p+m_0)/B`
   the deep probability is small and
   the shallow chi-square sum is
   bounded by order
   :math:`(\log L)/\sqrt L`.
   Indeed :math:`(p+m_0)/B`
   is at most order
   :math:`(\log L)/L` and
   :math:`\exp(m_0/r)=\sqrt L`
   in the case with shallow sites.
   The independent product and
   total-variation bounds then
   give the claim, uniformly over
   predetermined schedules.

   For the unknown-noise upper bound,
   reserve a fixed number of sites
   with two readings each. Their
   differences divided by :math:`\sqrt2`
   are independent centered Gaussians
   of variance :math:`\sigma^2`.
   A chi-square confidence interval
   supplies an upper variance value
   :math:`v` with
   :math:`\sigma^2\le v\le C\sigma^2`
   except with an arbitrarily small
   fixed probability. The calibration
   charge is order :math:`p+1`
   with a fixed constant, which is a
   small fraction of :math:`B` at
   large :math:`L`. Run the sequential
   test on fresh sites with variance
   :math:`v` in the walks. It remains
   valid under every
   :math:`\sigma^2\le v`: at
   :math:`Z\le a` the expectation
   of the upward likelihood
   multiplier is at most one, and
   the analogous reverse multiplier
   has that property at
   :math:`Z\ge b`. This follows
   by evaluating the Gaussian
   exponential moment with actual
   variance bounded by :math:`v`.
   On the successful calibration
   event the drift and cost scales
   change only by constants. Taking
   the per-stage error bounds
   tighter by fixed constants
   gives the asserted total error.

This price and variance formula isolates three costs:
opening an independent site, obtaining enough readings to
resolve its mean, and confirming a rare deviation over the
whole collection. The last cost distinguishes fixed-depth
testing when the noise rather than the opening charge
controls the allocation.


Replaying calibration and support testing
-----------------------------------------

The calibration replay selects the largest absolute first
reading among 16 sites, with zero latent variation. It
compares reusing the selected first reading with choosing
a fresh calibration batch of size two or four from that
site. The fresh batch size depends on the selected
response. The script also applies its calibrated
second- and fourth-moment corrections to all the primary
reads.

.. code-block:: console

   python -m tools.risk_research.adaptive_repeat_calibration_demo
   python -m tools.risk_research.calibrated_omitted_mass_demo

Over 131,072 trials at noise variance one, the variance
estimate with the reused first reading averages 2.7618.
The fresh-batch estimate averages 1.0079 with Monte Carlo
standard error 0.0034. The fresh corrected second and
fourth moments average -0.0084 and 0.0026, with respective
standard errors 0.0036 and 0.0138. Their population targets
are zero. The reused corrected second moment averages
-1.7623.

The second script charges 24 independent repeat pairs to
estimate a noise upper value before testing. It compares
the calibrated adaptive rule with a fixed-depth design
given the true reading variance, using the same total
budget of 12,288 and opening price six.

.. list-table:: Rejections with omitted mass 0.01, 256 trials per row
   :header-rows: 1

   * - Noise SD
     - Noise upper value covers truth
     - Calibrated adaptive
     - Fixed depth with true variance
     - Median adaptive charge
   * - 0.25
     - 243
     - 253
     - 238
     - 929.5
   * - 0.50
     - 241
     - 225
     - 145
     - 1530.5
   * - 1.00
     - 239
     - 135
     - 59
     - 4197.0

At zero omitted mass, the calibrated adaptive rule rejects
zero, zero and two times at the three noise levels. The
fixed-depth comparator has zero rejections in those rows.
The replay uses fixed seed 3972147 for the testing study
and reports the realized calibration coverage alongside power.
