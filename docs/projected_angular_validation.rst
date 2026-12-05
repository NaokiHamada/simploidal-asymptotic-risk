Certifying an absolute projected angle
======================================

The held-out comparison can choose between two fitted lines.
A chart-rotation tolerance also requires an absolute bound on
the error of the chosen projection. In a rank-one Gaussian
validation model this test costs less in high dimension than
estimating a new axis from the held-out data.

Fix a supplied validation direction :math:`e`, independent of the
held-out sites, and let :math:`p=d-1\ge1`. A fresh site has latent
vector :math:`Z(e+t v)`, where :math:`v\perp e` is a unit vector,
:math:`Z\sim N(0,\lambda)` and
:math:`\lambda\in[\lambda_0,2\lambda_0]` for supplied
:math:`0<\lambda_0\le1`. The slope parameter
:math:`t\in[0,1]` equals the tangent of the angular error.
Reading errors are independently standard isotropic Gaussian.
The latent longitudinal variance is allowed to be the same
under different angles. This models validation when the axial
variance is available only to fixed relative accuracy.

.. prf:theorem:: Predetermined reading budget for angular validation
   :label: thm-predetermined-angular-validation

   For :math:`0<\tau\le1/4`, test :math:`t=0` against
   :math:`t\ge\tau` with both errors at most one quarter.
   Write :math:`H=\min(M,N)` for the effective repeat cap.
   Predetermined acquisition achieves these errors if

   .. math::

      N\lambda_0\min(1,H\lambda_0)\tau^2\ \ge\ C\sqrt p.

   If the left side is at most :math:`c\sqrt p`, no
   predetermined acquisition, including an independently
   randomized schedule, can attain both errors. The upper
   bound uses a single common depth. Independent repetitions
   and a majority vote attain error probability
   :math:`\delta` at a cost logarithmic in :math:`1/\delta`.

.. prf:proof::

   Use common depth :math:`m=\min(H,\lfloor1/\lambda_0\rfloor)`
   at :math:`n=\lfloor N/m\rfloor` sites. Decompose each
   site mean into its longitudinal coordinate :math:`X_i`
   and transverse vector :math:`Y_i`. Under the null the
   transverse noise is independent of :math:`X_i`, so

   .. math::

      T=\frac{\sqrt m\sum_{i=1}^n X_i Y_i}
                    {(\sum_{i=1}^n X_i^2)^{1/2}}

   is standard Gaussian in :math:`\mathbb R^p` conditional
   on the longitudinal values. The test rejects for
   :math:`\|T\|^2>p+C_1\sqrt p`, which has null error
   bounded by one quarter for a sufficiently large
   constant :math:`C_1`.

   Under the alternative, conditional on :math:`X_i`,
   the mean of :math:`Y_i` is
   :math:`t\lambda X_i v/(\lambda+1/m)` and its covariance
   is :math:`m^{-1}I+t^2\lambda vv^\top/(1+m\lambda)`.
   Thus :math:`T` has conditional covariance
   :math:`I+m t^2\lambda vv^\top/(1+m\lambda)`
   with operator norm at most two. Its conditional
   squared mean has law

   .. math::

      \frac{(m\lambda)^2 t^2}{1+m\lambda}\,\chi_n^2.

   Since :math:`\lambda\asymp\lambda_0` and the chosen
   depth satisfies :math:`m\lambda_0\asymp\min(1,H\lambda_0)`,
   under the sufficient budget condition this mean square
   exceeds a sufficiently large constant times
   :math:`\sqrt p` except at a small fixed probability.
   The same condition ensures :math:`n` exceeds any
   required fixed constant, because
   :math:`m\lambda_0\le1` and :math:`\tau\le1/4`.
   The conditional variance of :math:`\|T\|^2` is at most
   order :math:`p+\|\mathbb E[T\mid X]\|^2`. Its conditional
   expectation is at least :math:`p+\|\mathbb E[T\mid X]\|^2`.
   Chebyshev's inequality then bounds the miss error by
   one quarter with sufficiently large constants.
   Majority voting of independent tests gives the
   stated error amplification.

   For the lower bound take :math:`\lambda=\lambda_0`
   under both models, and mix the alternatives with
   :math:`t=\tau` over independent signs in
   :math:`v\in\{-1/\sqrt p,1/\sqrt p\}^{p}`.
   Within-site Gaussian residuals are independent
   of the site mean under every model and carry
   no information about the latent vector.
   First suppose :math:`H\lambda_0\le1`.
   Whiten each site mean by its own null covariance.
   At depth :math:`m` the alternative covariance
   becomes :math:`I+D_v`, where

   .. math::

      D_v=\alpha_m(ev^\top+ve^\top)+\beta_m vv^\top,
      \qquad
      \alpha_m=\frac{m\lambda_0\tau}{\sqrt{1+m\lambda_0}},
      \qquad
      \beta_m=m\lambda_0\tau^2.

   These perturbations have small operator norm for
   :math:`\tau\le1/4`. The expectation under the null
   of the product of the two site likelihood ratios
   for :math:`v,w` is
   :math:`\det(I-D_vD_w)^{-1/2}` by Gaussian
   integration. To see the identity, multiply the
   determinant of
   :math:`(I+D_v)^{-1}+(I+D_w)^{-1}-I`
   by the determinants of :math:`I+D_v` and
   :math:`I+D_w`; the resulting matrix under the
   determinant is :math:`I-D_vD_w`. The inverse
   sum is positive definite because the perturbations
   have small norm. Writing :math:`r=v^\top w`,
   reduction to the two-coordinate basis
   :math:`(e,v)` and :math:`(e,w)` gives

   .. math::

      \det(I-D_vD_w)
        =(1-\alpha_m^2r)^2-\beta_m^2 r^2.

   Indeed, the two-coordinate perturbation is the
   same symmetric matrix with rows
   :math:`(0,\alpha_m)` and :math:`(\alpha_m,\beta_m)`,
   while the cross-coordinate overlap is
   :math:`\operatorname{diag}(1,r)`. Apply the
   determinant of the identity minus the square
   of their product. The log likelihood-product
   expectation over all sites is bounded above by
   :math:`A r + C A r^2`, where
   :math:`A=\sum_i \alpha_{m_i}^2`, since
   :math:`\beta_{m}^2\lesssim\alpha_m^2` and
   all :math:`\alpha_m^2` are bounded by a small
   constant. Taylor expansion of the two scalar
   log factors, each bounded away from zero,
   gives this inequality for all :math:`|r|\le1`.

   The Rademacher overlap :math:`r` has the
   sub-Gaussian moment bound
   :math:`\mathbb E e^{u r}\le e^{u^2/(2p)}`.
   Integrating this bound against a Gaussian
   linearization of :math:`C A r^2` shows
   :math:`\mathbb E e^{A r+C A r^2}` is arbitrarily
   close to one when :math:`A\le c\sqrt p` for
   sufficiently small :math:`c`. In detail, the bound
   is :math:`(1-2 C A/p)^{-1/2}` times
   :math:`\exp(A^2/[2p(1-2 C A/p)])`.
   The lower-budget assumption implies this upper
   bound on :math:`A` for every schedule, since
   :math:`A\le N H\lambda_0^2\tau^2`.
   Thus the null and mixture have small total
   variation by the chi-square bound.

   When :math:`H\lambda_0\ge1`, reveal the exact
   axial scalars :math:`Z_i` at all sampled sites.
   Their joint distribution is the same under
   the null and the mixture. Conditional on them
   and the schedule, the transverse Gaussian
   experiment reduces to a standard noise vector
   with alternative mean
   :math:`\tau(\sum_i m_i Z_i^2)^{1/2} v`,
   by matched linear combination. The remaining
   conditional data are ancillary. With
   :math:`Q=\tau^2\sum_i m_i Z_i^2`, the conditional
   mixture chi-square plus one is
   :math:`\mathbb E_{v,w}e^{Qv^\top w}\le e^{Q^2/(2p)}`.
   Also :math:`\mathbb E Q\le N\lambda_0\tau^2` under
   every predetermined schedule. By Markov's
   inequality, the event that :math:`Q` exceeds
   a small multiple of :math:`\sqrt p` can have
   arbitrarily small probability when the
   budget constant :math:`c` is sufficiently small.
   Average the conditional total-variation bound
   and use one as the bound on that event.
   Both regimes give total variation strictly
   below one half, so no test attains both
   error probabilities one quarter. The fixed
   mixture and all bounds are uniform over
   predetermined schedules, including independent
   schedule randomization.

Under the model, acceptance gives a certificate against
angles with tangent at least :math:`\tau` at the stated
false-certification probability. A projection obtained from
independent training can therefore be checked against the
angle required in :prf:ref:`prop-projected-chart-rotation-stability`
without estimating a direction again. The validation result
requires the rank-one calibration model with the same true
axis as the chart projection.


Using response-dependent repeats for angular validation
-------------------------------------------------------

A fixed angular reference supplies the screening axis. This
simplifies adaptive validation compared with estimating an
unknown direction from scratch. The repeat-depth advantage is
sharp when the axial variance has a fixed positive lower bound.

.. prf:theorem:: Adaptive validation at fixed positive axial variance
   :label: thm-adaptive-angular-validation

   For a fixed lower bound :math:`0<\lambda_*\le\lambda_0`, the
   adaptive counterpart of :prf:ref:`thm-predetermined-angular-validation`
   achieves both error probabilities at most one quarter when

   .. math::

      N\tau^2\log(1+H)\ge C\sqrt p,

   and cannot do so when the left side is at most
   :math:`c\sqrt p`. The constants in the upper bound may
   depend on :math:`\lambda_*`. When :math:`\lambda_0`
   can vanish, the same screening construction gives an
   upper bound with sufficient information of order
   :math:`N\lambda_0\tau^2\log(1+H\lambda_0)`, while
   the oracle argument below gives a necessary information
   order :math:`N\lambda_0\tau^2\log(1+H)`.

.. prf:proof::

   For the upper bound use fresh screening batches of
   depth :math:`s=\lceil1/\lambda_0\rceil`, cap permitting,
   along the supplied reference axis. The pilot phase
   used to find a screening axis is unnecessary here.
   For :math:`H\lambda_0` below a fixed constant, the
   common-depth test already gives the claimed sufficient
   information order, by comparability of
   :math:`\log(1+H\lambda_0)` and
   :math:`\min(1,H\lambda_0)` on a bounded interval.
   Otherwise screen :math:`S=\lfloor N/(4s)\rfloor` sites
   and retain the :math:`k=\max(K,\lceil N/(64H)\rceil)`
   largest absolute axial scores. Use
   :math:`\ell=\min(H-s,\lfloor N/(8k)\rfloor)`
   fresh follow-up readings per retained site.
   As in :prf:ref:`thm-gaussian-weak-direction-pilot`,
   for large normalized cap and budget
   :math:`k\ell\gtrsim N` and
   :math:`\log(S/k)\asymp\log(1+H\lambda_0)`.
   The sufficient information condition ensures the
   normalized budget is large, since :math:`p\ge1`,
   :math:`\tau\le1/4` and :math:`H\le N`.

   The axial screening scores have the same law
   under all angles. Conditional on the screening
   scores the retained scalars are independent
   Gaussian. Since :math:`s\lambda_0\ge1`, the
   sign-corrected latent average :math:`\overline Z`
   satisfies
   :math:`\overline Z^2\gtrsim\lambda_0\log(1+H\lambda_0)`
   with arbitrarily large fixed probability for a
   sufficiently large fixed minimum :math:`K`,
   by the order-statistic and normal mean bounds
   of :prf:ref:`thm-gaussian-response-screening`.
   Average the sign-corrected transverse responses
   from the independent follow-up, multiplying that
   average by :math:`\sqrt{k\ell}`. Under the null
   this is standard Gaussian conditional on the
   screening, with no contribution from the latent
   scalars. Under the alternative it is standard
   Gaussian noise plus a vector of length
   :math:`\sqrt{k\ell}\,t|\overline Z|`,
   conditional on the scores and scalars. The same
   squared-norm test as for common depth gives the
   result.

   For the adaptive lower bound reveal all
   :math:`N` prospective axial scalars in advance.
   It suffices to test at :math:`\lambda=\lambda_0`
   and :math:`t=\tau`. The axial readings are
   ancillary after revelation. A transverse reading
   at site :math:`i` is a standard Gaussian
   vector with mean :math:`\tau Z_i v`, or zero
   under the null. Conditional on the revealed
   scalars, simulate any adaptive policy by running
   a Brownian motion with drift :math:`v`, or zero
   under the null, for time
   :math:`q_i=\tau^2 Z_i^2` per visit to that site.
   Given the previous observations, the next time
   increment is fixed before observing the new
   Brownian increment. Dividing that Brownian
   increment by :math:`\tau Z_i` gives the required
   transverse response with covariance :math:`I`;
   a zero scalar can use independent noise and
   cost zero Brownian time. This construction
   works with arbitrary interleaving and stopping
   by the strong Markov property. Axial
   reading errors and the acquisition seed can
   be generated independently.

   The total time used on any path is bounded by
   :math:`Q_{\max}=\tau^2 H\sum_{j\le k_0}Z_{(j)}^2`,
   where :math:`k_0=\lceil N/H\rceil` and the
   squares are ordered. Thus the full Brownian
   path to the time :math:`Q_{\max}` is a more
   informative experiment than the adaptive one.
   Given the scalars, this horizon is deterministic
   and the terminal value is sufficient for its
   constant drift. If :math:`Q_{\max}>0`, after
   division by :math:`\sqrt{Q_{\max}}` it has covariance
   :math:`I` and alternative mean
   :math:`\sqrt{Q_{\max}}v`.

   Use the same sign mixture as in
   :prf:ref:`thm-predetermined-angular-validation`.
   Conditional mixture chi-square plus one is at
   most :math:`e^{Q_{\max}^2/(2p)}`. The order-statistic
   expectation bound of
   :prf:ref:`thm-gaussian-response-screening` gives
   :math:`\mathbb E Q_{\max}\lesssim N\lambda_0\tau^2\log(1+H)`. Thus the same
   truncation and Markov argument as in the
   fixed-schedule lower bound makes the total
   variation strictly less than one half below
   the stated information threshold. When
   :math:`\lambda_0\ge\lambda_*>0`, the two
   log factors and variance scales differ by
   bounded constants, yielding the sharp order.

At vanishing axial variance the oracle lower bound allows the
collector to screen sites without paying the initial reading cost.
The open range is where the normalized repeat cap is much smaller
than the raw cap.


Validating without exact reading-noise variance
-----------------------------------------------

The preceding tests can use Studentization when the common
isotropic Gaussian reading variance :math:`\sigma^2` is
unknown. A supplied fixed-factor bound on the ratio
:math:`\lambda_0/\sigma^2` suffices to choose the same
depths up to constants. The tests themselves use no supplied
value of :math:`\sigma^2`.

For common depth, let :math:`\mathbf Y` have the transverse
site means as columns, and let :math:`x` be the vector of
longitudinal means. Set :math:`P_x=xx^\top/\|x\|^2`
and put

.. math::

   \widehat\sigma^2
     =\frac{m\|\mathbf Y(I-P_x)\|_F^2}{p(n-1)}.

For :math:`n\ge2`, under the null and conditional on
:math:`x`, the ratio
:math:`\|T\|^2/(p\widehat\sigma^2)` has the
:math:`F_{p,p(n-1)}` distribution. Indeed, the
longitudinal regression direction and its orthogonal
residuals are independent Gaussian transforms.
Their squared norms divided by the true reading variance
are independent chi-squares of the indicated degrees.

The angular power order is preserved. Under the
alternative, the conditional covariance of :math:`T` is
:math:`\Sigma=\sigma^2 I+\Delta vv^\top` with
:math:`0\le\Delta\le\sigma^2 t^2`. The
:math:`n-1` conditional residual vectors, multiplied
by :math:`\sqrt m`, are independent centered Gaussians
with this same covariance and are independent of
:math:`T`. If :math:`\mu_T=\mathbb E[T\mid x]`,
then

.. math::

   \mathbb E[\|T\|^2-p\widehat\sigma^2\mid x]
       =\|\mu_T\|^2,\qquad
   \operatorname{Var}(\|T\|^2-p\widehat\sigma^2\mid x)
       \lesssim \sigma^4 p+\sigma^2\|\mu_T\|^2.

Here the residual term contributes
:math:`2\operatorname{tr}(\Sigma^2)/(n-1)` to that
variance. A fixed-level rejection rule is
:math:`\|T\|^2-p\widehat\sigma^2>C\widehat\sigma^2\sqrt p`.
Its conditional null error can be calibrated from the
exact :math:`F` law. The alternative error is small
at the same information order: with high fixed
probability :math:`\widehat\sigma^2\lesssim\sigma^2`
by its expectation bound, and Chebyshev's inequality
then gives power when
:math:`\|\mu_T\|^2/\sigma^2\gtrsim\sqrt p`
with a sufficient constant.

For screened repeats, estimate the noise variance from
the transverse within-site residuals of the fresh
follow-up batches. After subtracting each site's
follow-up mean, the sum of squared residuals divided
by :math:`\sigma^2` has :math:`p k(\ell-1)`
chi-square degrees and is independent of the
follow-up means and the screening data. This gives
the exact conditional :math:`F_{p,pk(\ell-1)}` null
law for the analogous test. The previous power
proof applies with the same constant-order threshold,
using concentration of this independent noise
variance estimate. In the regimes where the screened
design is used, the follow-up batch size can be at
least two; otherwise the common-depth test applies.
