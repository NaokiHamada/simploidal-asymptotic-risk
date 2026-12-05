Anisotropic noise in geometric support validation
=================================================

The unlabeled union test in :doc:`unlabeled_union_support_validation`
uses projected Gaussian measurements on the facets of a fitted
region. With common anisotropic reading noise, the needed repeat
depth depends on those directions. Independent paired readings give
an upper variance bound for each facet, with an optional simultaneous
bound valid even when the same calibration guides the fitted
coordinate frames.

Calibrating projected noise
---------------------------

Suppose reading noise is independent :math:`N(0,\Sigma)` with a
positive definite covariance. At :math:`\nu` independent calibration
sites, take two fresh readings of the same latent response.
Their differences divided by :math:`\sqrt2` give independent
:math:`N(0,\Sigma)` vectors :math:`D_\ell`. Let
:math:`\widehat\Sigma=\nu^{-1}\sum_\ell D_\ell D_\ell^\top`.
For any fixed unit facet normal :math:`a`,

.. math::

   \frac{\nu a^\top\widehat\Sigma a}{a^\top\Sigma a}
       \sim \chi^2_\nu.

When the facet list is independent of the calibration, apply this
identity conditional on that list. Dividing each projected scatter
by its lower chi-square quantile at error :math:`\alpha/M` gives
simultaneous upper bounds for :math:`M` facets with failure
probability at most :math:`\alpha`. Independence of the facet
projections is unnecessary for the union bound.

If the same calibration helps determine the normals, use a uniform
matrix bound. Let :math:`d` be the ambient dimension and set

.. math::

   b=1-\sqrt{d/\nu}-\sqrt{2\log(1/\alpha)/\nu}.

For :math:`b>0`, with probability at least :math:`1-\alpha`,

.. math::

   \Sigma\preceq b^{-2}\widehat\Sigma.

Indeed the normalized whitened calibration matrix has independent
Gaussian entries and its smallest singular value is at least
:math:`b` on that event. Apply the Gaussian singular-value bound of
`Davidson and Szarek`_, then conjugate the whitened scatter by
:math:`\Sigma^{1/2}`. The resulting Loewner order holds simultaneously
for every direction, so the calibration can inform the fit. The
validation readings still need to be independent of the calibration
and the fitted regions.

Directional repeat requirements
-------------------------------

For facet :math:`(i,f)` with normal :math:`a_{if}` and intercept
:math:`b_{if}`, let :math:`v_{if}` be a calibrated upper bound on
:math:`a_{if}^\top\Sigma a_{if}`. Choose a positive target gap
:math:`\Delta_{if}` for that facet. In place of the isotropic
increment, accumulate

.. math::

   \frac{\Delta_{if}}{v_{if}}
       (a_{if}^\top Y-b_{if}-\Delta_{if}/2).

The site confirmation and discard rules are unchanged. On coverage
the directional Gaussian bounds in
:prf:ref:`prop-unlabeled-union-sequential-validation` apply with
:math:`\sigma_U^2/\Delta^2` replaced by
:math:`v_{if}/\Delta_{if}^2` at each facet. In particular:

* A covered site's null read cost is bounded by a constant times
  :math:`1+(B+\log(m+1))\max_f v_{if}/\Delta_{if}^2` for any
  containing region :math:`i`, where :math:`B` is the lower
  boundary magnitude and :math:`m` bounds its facet count.
* A site outside every region can be confirmed using one separated
  facet from each region. The sufficient cap depends on the largest
  ratio :math:`v_{if}/\Delta_{if}^2` among the selected facets,
  multiplied by the upper-boundary and multiple-region logarithms.
  Selection here describes the power guarantee. The test itself
  computes all the facet scores.

The proof uses the supermartingale and Gaussian tail arguments
facet by facet, followed by the same unions. Observing the same
vector at all facets preserves those arguments. Calibration failure
is added once to the overall probability of error.

For a known covariance the directional variance also appears in a
matching one-facet lower bound. Let :math:`a` be a facet normal
and :math:`\Delta` the displacement required in that direction.
Among Gaussian mean shifts :math:`u` with :math:`a^\top u=\Delta`,
the least per-reading relative entropy is

.. math::

   \min_{a^\top u=\Delta}\tfrac12 u^\top\Sigma^{-1}u
      =\frac{\Delta^2}{2a^\top\Sigma a},\qquad
   u=\frac{\Delta\Sigma a}{a^\top\Sigma a}.

This follows from Cauchy--Schwarz in the whitened coordinates.
Place the retained atom on the facet and an omitted atom at this
shift with mass :math:`\varepsilon`. The hidden-mark coupling
and entropy argument in :doc:`noisy_hausdorff_calibration` now
require budget of order at least
:math:`\varepsilon^{-1}(p+1+a^\top\Sigma a/\Delta^2)` at
opening price :math:`p`. A box with enough space along the other
facets contains the retained point and realizes the specified
outward facet displacement. This is a lower bound even if the
estimator knows :math:`\Sigma` and can adaptively revisit sites.

Replaying directional and scalar calibration
--------------------------------------------

.. code-block:: console

   python -m tools.risk_research.anisotropic_union_validation_demo

The script calibrates a correlated Gaussian reading model using
96 fresh pair contrasts. The reading standard deviations in the
two coordinate directions are 0.04 and 0.24 with correlation
0.6. Both tests share the calibration and validation readings.
One uses the directional calibration bound on each facet, and
the other uses the largest eigenvalue of the same covariance
upper bound throughout. They use up to 500 sites, a cap of 32,
and a total allowance of 16,192 readings including calibration.

The shifted points lie beyond the facet in the quieter direction.
At omitted mass 0.006 the directional test detected 239 of 256
alternatives while the scalar test detected none. Both tests
had zero rejections among 256 null trials and all covariance
bounds covered on this seed. Median total charges under the
null were 2,413 and 16,192 for directional and scalar calibration,
respectively. At the alternative they were 763.5 and 16,192.
The scalar comparison uses the same physical gap and read cap.

.. _Davidson and Szarek: https://www.math.uwaterloo.ca/~krdavids/Preprints/DavSzHB.pdf#page=42
