Axial-only adaptive validation at weak signal
=============================================

The full adaptive angular validation problem can condition
on transverse responses while choosing later sites. When the
acquisition policy uses only longitudinal responses, the
unknown transverse direction does not affect that
acquisition transcript. In this restricted model the
variance-normalized repeat cap determines the sharp rate.

Use the calibration model of :doc:`projected_angular_validation`
with supplied candidate axis :math:`e`, transverse dimension
:math:`p\ge1`, known reading variance one, and latent vector
:math:`Z(e+t v)`, where :math:`v\perp e` is unit and
:math:`Z\sim N(0,\lambda)` for
:math:`\lambda\in[\lambda_0,2\lambda_0]` with
:math:`0<\lambda_0\le1`.
The final decision can use all readings. The locations and
repeat choices use only the scalar longitudinal measurements
and an independent seed.

.. prf:theorem:: Sharp weak-width lower bound for axial acquisition
   :label: thm-axial-adaptive-validation

   Let :math:`H=\min(M,N)` and
   :math:`0<\tau\le1/4`. Testing
   :math:`t=0` against :math:`t\ge\tau`
   within the stated model has a test with
   both errors at most one quarter when

   .. math::

      N\lambda_0\tau^2\log(1+H\lambda_0)
                           \ge C\sqrt p.

   For axial-only acquisition no test
   attains both errors if the left
   side is at most :math:`c\sqrt p`.
   These constants are uniform in
   :math:`\lambda_0`.

.. prf:proof::

   The upper bound is the common-depth
   or screened test of
   :prf:ref:`thm-adaptive-angular-validation`.
   Its acquisition uses only the
   longitudinal observations, so it
   obeys the restriction here.

   For the lower bound fix
   :math:`\lambda=\lambda_0` in both
   hypotheses and mix alternatives
   at :math:`t=\tau` over signs
   :math:`v\in\{-1/\sqrt p,1/\sqrt p\}^p`
   in transverse coordinates. The axial
   transcript, including its random
   allocation decisions, has identical
   distribution under all these models.
   Condition on that transcript and the
   seed. At a site with final depth
   :math:`m_i` and sum
   :math:`S_i` of its axial readings,
   the posterior latent mean and
   variance are

   .. math::

      \mu_i=\frac{\lambda S_i}{1+m_i\lambda},
      \qquad \nu_i=\frac{\lambda}{1+m_i\lambda}.

   The posterior factors across sites
   because the sequence of decisions is
   determined by the recorded axial
   data and seed, so conditional
   likelihood introduces only the
   Gaussian reading factors. Under the
   conditional null, the scaled
   transverse site mean is standard
   normal. Under the alternative it
   has mean :math:`a_i v` and
   covariance :math:`I+\beta_i vv^\top`,
   where
   :math:`a_i=\sqrt{m_i}\tau\mu_i`
   and :math:`\beta_i=m_i\tau^2\nu_i`.
   Transverse residuals within the site
   are independent and ancillary.
   Conditional site means are
   independent across sites.

   For two alternative directions
   :math:`v,w` with overlap
   :math:`r=v^\top w`, the conditional
   null expectation of a site's
   likelihood-ratio product is

   .. math::

      (1-\beta_i^2r^2)^{-1/2}
        \exp\left(\frac{a_i^2r}{1-\beta_i r}\right).

   In fact the two scalar projections of
   standard Gaussian noise have covariance
   matrix with unit diagonal and overlap
   :math:`r`. The log density ratio along
   one projection :math:`y` is
   :math:`-\log(1+\beta_i)/2 +\beta_i y^2/[2(1+\beta_i)] +a_i y/(1+\beta_i)-a_i^2/[2(1+\beta_i)]`.
   Diagonalizing the two projections into
   their sum and difference gives the
   displayed formula, with the degenerate
   overlap cases following by continuity.

   Since :math:`\beta_i\le\tau^2\le1/16`,
   the logarithm of the product of these
   expectations over sites is at most

   .. math::

      A r+C(A+D)r^2,\qquad
      A=\sum_i a_i^2,\quad D=\sum_i\beta_i^2.

   The linear part comes from
   :math:`a_i^2r/(1-\beta_i r) =a_i^2r+a_i^2\beta_i r^2/(1-\beta_i r)`.
   The log determinant contributes at
   most order :math:`\beta_i^2 r^2`.
   For sign-mixture overlaps, the
   sub-Gaussian moment bound used in
   :prf:ref:`thm-predetermined-angular-validation`
   gives conditional total variation
   smaller than a small fixed constant
   whenever :math:`A+D` is at most a
   sufficiently small multiple of
   :math:`\sqrt p`.

   The expected size of :math:`A` can
   be controlled even when the axial
   policy spends repeats on large
   longitudinal observations. The
   normalized scalar sum
   :math:`S_{i,k}/(1+k\lambda)` is a
   Brownian motion at
   :math:`k/(1+k\lambda)`. Apply the
   stopped-time estimates in
   :prf:ref:`thm-weak-gaussian-response-screening`.
   To make the weighting explicit,
   write :math:`V_i` for the maximum
   absolute value of that Brownian
   motion through the final visit.
   If :math:`H\lambda\le1`, then

   .. math::

      \mathbb E\sum_i m_i\mu_i^2
       \le H\lambda^2\sum_i\mathbb E[V_i^2]
       \le 4 H\lambda^2 N.

   For :math:`H\lambda\ge1`, truncate
   :math:`V_i^2` at
   :math:`T=C_1\lambda^{-1}\log(1+H\lambda)`.
   The stopped tail bound

   .. math::

      \Pr(V_i^2>x)
       \le C\,\mathbb E[m_i]\,x^{-1}e^{-c\lambda x}

   gives

   .. math::

      \mathbb E\sum_i m_i\mu_i^2
      \le \lambda^2\left(NT+
               H\sum_i\mathbb E[(V_i^2-T)_+]\right)
      \lesssim N\lambda\log(1+H\lambda).

   Hence :math:`\mathbb E A\lesssim N\lambda\tau^2\log(1+H\lambda)`
   in both regimes. The covariance
   contribution is deterministically
   bounded by

   .. math::

      D=\tau^4\sum_i
          \frac{m_i^2\lambda^2}{(1+m_i\lambda)^2}
       \le \tau^4N\lambda\min(1,H\lambda).

   Use Markov's inequality on
   :math:`A+D` to make the exceptional
   axial transcripts have arbitrarily
   small probability below the
   stated information threshold.
   Average the conditional variation
   bound over the shared axial law,
   using one as the bound on that
   event. The unconditional variation
   is then below one half and the
   two errors cannot both be one
   quarter.

The lower bound applies to response screening along the
supplied axis, the observation channel used by the matching
upper bound. The following corollary covers unrestricted
acquisition at bounded transverse dimension.


Finite-budget validation comparison
-----------------------------------

The replay compares the common-depth Gaussian regression
contrast with the axial screening contrast. Both use the
same chi-square null cutoff, the same raw budget of
16,384, transverse dimension 16 and supplied axial
variance 0.25. The screened test uses four initial
readings per candidate and spends its remaining budget
on fresh selected repeats.

.. code-block:: console

   python -m tools.risk_research.axial_validation_demo

.. list-table:: Rejections out of 512 trials at slope 0.06, seed 7171639
   :header-rows: 1

   * - Repeat cap
     - Retained sites
     - Follow-up depth
     - Fixed-depth rejections
     - Screened rejections
   * - 16
     - 1024
     - 12
     - 157
     - 85
   * - 64
     - 205
     - 59
     - 173
     - 363
   * - 256
     - 49
     - 250
     - 165
     - 490
   * - 1024
     - 13
     - 945
     - 186
     - 511

In the null simulations the fixed design rejects between
26 and 33 times per row, and the screened design between
16 and 28 times. At cap 16 the screening stage retains
all candidate sites, leaving no selection gain in this
fixture. The larger caps allow selection among many
sites and increase the observed power of the screened
contrast.


Unrestricted acquisition in bounded transverse dimension
--------------------------------------------------------

When the transverse dimension is fixed, a two-point argument
also gives the weak-width lower bound for policies that
use the transverse readings during acquisition.

.. prf:corollary:: Weak-width validation at fixed dimension
   :label: cor-fixed-dimensional-adaptive-angular-validation

   In the setting of :prf:ref:`thm-axial-adaptive-validation`,
   if :math:`p` is bounded by a fixed constant then its
   lower bound holds for arbitrary adaptive acquisition,
   with constants allowed to depend on that dimension
   bound. For growing dimension it also holds whenever
   the raw and normalized cap logarithms are comparable.

.. prf:proof::

   For :math:`\lambda_0\le1/2`, compare a null
   latent covariance of total variance
   :math:`2\lambda_0` along the axis :math:`e`
   with a rank-one covariance of the same total
   variance along
   :math:`(e+\tau v)/\sqrt{1+\tau^2}` for one
   fixed unit transverse direction. The alternative
   axial variance is
   :math:`2\lambda_0/(1+\tau^2)\in[\lambda_0,2\lambda_0]`,
   so both distributions belong to the validation
   model. Their squared angular separation is of
   order :math:`\tau^2`. The arbitrary-policy
   transcript bound of
   :prf:ref:`thm-weak-gaussian-response-screening`
   gives relative entropy at most order
   :math:`N\lambda_0\tau^2\log(1+H\lambda_0)`.
   A two-point testing lower bound suffices
   when :math:`\sqrt p` is a fixed constant
   up to bounds. If :math:`\lambda_0>1/2`,
   the fixed-positive-variance result in
   :prf:ref:`thm-adaptive-angular-validation`
   applies.

   For arbitrary :math:`p`, the revealed-scalar
   lower bound of
   :prf:ref:`thm-adaptive-angular-validation`
   already requires
   :math:`N\lambda_0\tau^2\log(1+H) \gtrsim\sqrt p`. Under the assumed
   logarithm comparison this has the same
   order as the claimed lower bound.

In particular, the two-dimensional calibration case needs
no restriction on the acquisition channel. For growing
dimension and a normalized repeat cap substantially below
the raw cap on the logarithmic scale, the corresponding
unrestricted lower bound remains open.
