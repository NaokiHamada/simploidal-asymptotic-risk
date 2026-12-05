Reusing coordinates after a geometry-based chart assignment
============================================================

Suppose two equally likely charts have hidden index :math:`Z\in\{-1,1\}`.
A joint reading yields an assignment coordinate :math:`A` and a
coordinate of interest :math:`Y`, modeled by

.. math::
   A=aZ+\varepsilon_A,\qquad
   Y=\mu+dZ+\varepsilon_Y .

The errors are centered Gaussian, independent across readings and
independent of :math:`Z`, with standard deviations
:math:`\sigma_A,\sigma_Y>0` and correlation :math:`|\rho|<1`.
Here :math:`a>0` is known and the target :math:`d` is half the difference
of the chart means of :math:`Y`. Assign a chart by
:math:`L=\operatorname{sign}(A)`. Write

.. math::
   \lambda=2\Phi(a/\sigma_A)-1,\qquad
   \kappa=2\sigma_A\varphi(a/\sigma_A),\qquad
   b=\rho\sigma_Y/\sigma_A .

This model isolates dependence induced by a chart assignment made from
the same geometric reading. The assignment threshold and attenuation
:math:`\lambda` are treated as known.

.. prf:proposition:: Bias and correction for a same-reading assignment
   :label: prop-geometry-assignment-coordinate-reuse

   The assignment-corrected sample mean :math:`\overline{LY}/\lambda`
   has bias :math:`b\kappa/\lambda` if the same reading supplies
   :math:`A,Y`. With an independent reading of :math:`Y` at the same
   site it is unbiased. If :math:`b` is known, the same-reading
   estimator

   .. math::
      \widehat d(b)=\frac{\overline{L(Y-bA)}}{\lambda}+ba

   is unbiased and has variance :math:`V/n` for :math:`n` sites, where

   .. math::
      V=\frac{\mu^2+(1-\lambda^2)(d-ba)^2
                    +\sigma_Y^2(1-\rho^2)}{\lambda^2}.

.. prf:proof::

   Direct Gaussian integration gives
   :math:`\mathbb E[L\mid Z]=\lambda Z` and
   :math:`\mathbb E[L\varepsilon_A\mid Z]=\kappa` for either
   value of :math:`Z`. Write
   :math:`\varepsilon_Y=b\varepsilon_A+\zeta`, where the
   Gaussian residual :math:`\zeta` is independent of
   :math:`(\varepsilon_A,Z)` and has variance
   :math:`\sigma_Y^2(1-\rho^2)`. The raw product mean is
   :math:`\lambda d+b\kappa`, whereas the product with
   :math:`Y-bA` has mean :math:`\lambda(d-ba)`.
   The independent reading has product mean :math:`\lambda d`.
   Since :math:`L^2=1`, the second moment of the corrected
   product equals that of :math:`Y-bA`, which gives the
   variance formula.

In particular, as the chart separation :math:`a` tends to zero with
the error covariance fixed, :math:`\kappa/\lambda\sim\sigma_A^2/a`.
The bias remains at any sample size. An independent proxy label with
the same attenuation gives the independent-reading formula when its
errors are independent of the measured coordinate given the chart.

Calibrating the correction with fresh repeat pairs
--------------------------------------------------

Estimate :math:`b` using :math:`K>2` calibration sites, each with two
independent readings. Regress the difference of :math:`Y` on the
difference of :math:`A` through the origin. Use calibration sites
independent of the :math:`n` sites used in :math:`\widehat d`.

.. prf:proposition:: Risk and allocation with calibrated geometry assignments
   :label: prop-calibrated-geometry-assignment-budget

   Substituting the calibrated slope :math:`\widehat b` keeps
   :math:`\widehat d(\widehat b)` unbiased. Its mean square error is

   .. math::
      \frac{V}{n}
      +\frac{\sigma_Y^2(1-\rho^2)}{\sigma_A^2(K-2)}
       \left(\frac{\kappa^2}{\lambda^2}+\frac{W}{n}\right),
      \qquad
      W=\frac{a^2+\sigma_A^2-(\lambda a+\kappa)^2}{\lambda^2}.

   With a total reading budget :math:`B=n+2K`, define

   .. math::
      C=\frac{\sigma_Y^2(1-\rho^2)}{\sigma_A^2}
         \frac{\kappa^2}{\lambda^2}.

   As :math:`B\to\infty` the optimal calibration share among
   these allocations approaches
   :math:`\sqrt{2C}/(\sqrt V+\sqrt{2C})`. The minimum error
   multiplied by :math:`B` converges to
   :math:`(\sqrt V+\sqrt{2C})^2`.

.. prf:proof::

   Dividing both calibration differences by :math:`\sqrt2`
   gives the original centered Gaussian error pair. The slope
   estimator is conditionally unbiased given the assignment-coordinate
   differences. Its conditional variance is the residual variance
   divided by their squared norm. The expected inverse of a
   :math:`\chi_K^2` variable is :math:`1/(K-2)` by integrating
   its gamma density. Hence the slope variance is
   :math:`\sigma_Y^2(1-\rho^2)/(\sigma_A^2(K-2))`.

   The difference of the two contrast estimates is
   :math:`(\widehat b-b)(a-\overline{LA}/\lambda)`. This has
   mean zero and is uncorrelated with :math:`\widehat d(b)`
   because calibration is independent and unbiased.
   The second factor has mean :math:`-\kappa/\lambda` and
   variance :math:`W/n`, using :math:`LA=|A|`. This gives
   the exact formula. Both :math:`V,C` are positive.
   Allocations with sublinear :math:`n` or :math:`K` have
   diverging error multiplied by :math:`B`. For positive
   limiting fractions the scaled objective tends to
   :math:`V/(1-f)+2C/f` with :math:`f=2K/B`. Its unique
   minimum gives the limiting share and coefficient.

The calibration budget is part of the prediction comparison. With one
fresh :math:`Y` reading per assignment, the same budget gives
:math:`\lfloor B/2\rfloor` independent products. The replay reports
both analytic errors and independent simulated errors, including
the ordinary same-reading estimator with its bias term.

Conditioning on a fitted assignment rule
----------------------------------------

The same correction applies after an independent training stage
chooses a square-integrable scalar score :math:`g(A)`. Conditional on
the training data, suppose the two means
:math:`m_z=\mathbb E[g(A)\mid Z=z]` are known, finite and
distinct. Set

.. math::
   Q=\frac{g(A)-(m_1+m_{-1})/2}{(m_1-m_{-1})/2}.

Then :math:`\mathbb E[Q\mid Z]=Z`. Under the same Gaussian
covariance model the residual :math:`Y-bA` has conditionally
mean-zero noise independent of the assignment coordinate, so
:math:`\mathbb E[Q(Y-bA)]+ba=d` conditional on training.
If the calibration estimate of :math:`b` is independent of
training and validation and unbiased, it preserves this
conditional unbiasedness. Estimating the two score means
introduces a separate calibration problem.

For a classifier with a displaced threshold
:math:`g(A)=\operatorname{sign}(A-h)`, let
:math:`\lambda_h=(m_1-m_{-1})/2`. In the Gaussian model
:math:`m_z=2\Phi((az-h)/\sigma_A)-1` and the bias in the
uncorrected score-coordinate product is

.. math::
   \mathbb E[QY]-d=
   \frac{b\sigma_A}{\lambda_h}
     \left[\varphi((a-h)/\sigma_A)+\varphi((-a-h)/\sigma_A)\right].

This follows by integrating the centered Gaussian error against
the threshold sign on each chart. The replay includes this
displaced-threshold case.

Using the assignment coordinate without thresholding
----------------------------------------------------

.. prf:proposition:: Minimum-variance score for a centered corrected coordinate
   :label: prop-minimum-variance-geometry-assignment-score

   Suppose :math:`\mu=0` and :math:`b` is known. Among scalar
   scores :math:`Q=q(A)` with :math:`\mathbb E[QZ]=1`,
   the unbiased contrast estimator
   :math:`\overline{Q(Y-bA)}+ba` has minimum variance at

   .. math::
      q(A)=\frac{m(A)}{M},\qquad
      m(A)=\tanh(aA/\sigma_A^2),\qquad
      M=\mathbb E[m(A)^2].

   As :math:`a/\sigma_A\to0` with the observational errors
   fixed, the ratio of the variance of the corrected sign score
   :math:`L/\lambda` to this minimum tends to :math:`\pi/2`.

.. prf:proof::

   The Gaussian likelihood ratio for the chart index is
   :math:`\exp(2aA/\sigma_A^2)`, so :math:`m(A)=\mathbb E[Z\mid A]`.
   Write :math:`Y-bA=cZ+\zeta`, where :math:`c=d-ba`
   and :math:`\zeta` is independent of :math:`(A,Z)`.
   The conditional second moment of :math:`Y-bA` given
   :math:`A` is the constant :math:`c^2+\sigma_Y^2(1-\rho^2)`.
   Consequently the per-site variance of the contrast estimator
   is

   .. math::
      (c^2+\sigma_Y^2(1-\rho^2))\mathbb E[Q^2]-c^2 .

   The constraint is :math:`\mathbb E[Qm(A)]=1`.
   Cauchy–Schwarz gives :math:`\mathbb E[Q^2]\ge1/M`,
   with equality for the stated score.
   For the sign score the second moment is :math:`1/\lambda^2`.
   Put :math:`r=a/\sigma_A` and write
   :math:`A/\sigma_A=G+rZ` with standard normal :math:`G`.
   Then :math:`m(A)/r\to G` and
   :math:`|m(A)/r|\le|G|+1` for :math:`0<r\le1`,
   using :math:`|\tanh u|\le|u|`. Dominated convergence gives
   :math:`M/r^2\to1`. Also :math:`\lambda/r\to\sqrt{2/\pi}`,
   so the variance ratio tends to :math:`\pi/2`.

.. code-block:: console

   python -m tools.risk_research.geometry_assignment_coordinate_reuse_demo
