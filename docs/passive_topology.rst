A weak component in a passive point cloud
===========================================

Unlike the membership oracle in :doc:`gap_query_design`, here
each new observation is an independent sample with an unknown
chart label and unobserved intrinsic coordinate. Consider parallel
segments :math:`[0,1]\times\{c\}` and
:math:`[0,1]\times\{c+d\}`, with :math:`d>0`. The null has
only the first segment. The alternative adds the second with
sampling probability :math:`0<\eta\leq1/2`. The intrinsic
coordinate is uniform and has the same independent distribution
in either segment. The goal is to decide how many latent support
components are present. This is a restricted baseline for
point-cloud topology under named sampling and noise models,
related to `metric graph reconstruction`_ and
`Gaussian mixture detection`_.

When the normal coordinate is exact and :math:`c` is known,
the minimax error after :math:`n` samples is
:math:`(1-\eta)^n/[1+(1-\eta)^n]`. Every null observation is
on the first segment. Under the alternative, no sample hits the
second with probability :math:`(1-\eta)^n`, and conditional on
that event the full sample has the null law. A randomized
decision on that event equalizes the two errors.

Gaussian measurement noise
--------------------------

Observe the normal coordinate with independent Gaussian error
of known variance :math:`\sigma^2`. The other observed
coordinate has the same independent law under both hypotheses,
so it supplies no information for these comparisons. Treat
:math:`d,\eta,\sigma` as known problem parameters; the
component labels are unknown.

.. prf:theorem:: The cost of an unknown normal offset
   :label: thm-passive-component-offset

   Suppose :math:`0<d\leq\sigma` and
   :math:`0<\delta\leq1/4`. If :math:`c` is known, the
   optimal sample size for worst-case error at most
   :math:`\delta` in the two hypotheses is of order

   .. math::

      \frac{\sigma^2}{\eta^2 d^2}\log(1/\delta).

   If :math:`c\in\mathbb R` is unknown and the guarantee is
   uniform in :math:`c` under both hypotheses, the optimal
   order is

   .. math::

      \frac{\sigma^4}{[\eta(1-\eta)d^2]^2}\log(1/\delta).

.. prf:proof::

   For known offset, subtract :math:`c`, so the null is
   :math:`P_0=N(0,\sigma^2)` and the alternative is
   :math:`P_1=(1-\eta)P_0+\eta N(d,\sigma^2)`.
   Gaussian integration gives
   :math:`\chi^2(P_1,P_0)=\eta^2(e^{d^2/\sigma^2}-1)`:
   the shifted normal likelihood ratio has second moment
   :math:`e^{d^2/\sigma^2}` under the null. Relative entropy
   is at most chi-square divergence. Tensorizing the relative
   entropy across samples and applying data processing to
   the binary test gives

   .. math::

      n\,\eta^2(e^{d^2/\sigma^2}-1)
      \geq\operatorname{kl}(1-\delta,\delta).

   On :math:`0<d\leq\sigma` this implies the known-offset
   lower order. For an upper bound, the normal coordinate
   has mean zero under the null and :math:`\eta d` under
   the alternative. After centering, a Gaussian error plus an
   independent shift in an interval of length :math:`d`
   is sub-Gaussian with variance proxy
   :math:`\sigma^2+d^2/4` by Hoeffding's lemma. Thresholding
   the sample mean at :math:`\eta d/2` gives the required
   order uniformly.

   For the lower bound with unknown offset, choose
   :math:`c=0` under the null and :math:`c=-\eta d`
   under the alternative. Both means are then zero.
   The alternative has normal coordinate :math:`A+Z`,
   where :math:`Z\sim N(0,\sigma^2)` and the shift
   :math:`A` equals :math:`-\eta d` or
   :math:`(1-\eta)d` with probabilities :math:`1-\eta,\eta`.
   For an independent copy :math:`A'`, Gaussian integration
   gives the alternative's chi-square divergence from the null
   as :math:`\mathbb E[e^{AA'/\sigma^2}]-1`.
   Here :math:`\mathbb EA=0` and
   :math:`\mathbb EA^2=\eta(1-\eta)d^2=\tau`.
   Since :math:`|AA'/\sigma^2|\leq1`, the inequality
   :math:`e^x-1-x\leq e x^2/2` gives the bound
   :math:`e\tau^2/(2\sigma^4)`.
   The same relative-entropy test inequality proves the
   unknown-offset lower order.

   For a uniform upper bound, form independent pair
   differences :math:`W=(Y_2-Y_1)/\sqrt2`. These eliminate
   :math:`c` and satisfy
   :math:`\mathbb EW^2=\sigma^2` under the null and
   :math:`\sigma^2+\tau` under the alternative.
   Under either hypothesis :math:`W` is a normal noise term
   of variance :math:`\sigma^2` plus a shift of magnitude
   at most :math:`d/\sqrt2`.
   Using :math:`(x+y)^4\leq8(x^4+y^4)` gives
   :math:`\mathbb EW^4\leq26\sigma^4`.
   Split the pairs into blocks of
   :math:`\lceil416\sigma^4/\tau^2\rceil` pairs. Comparing
   a block mean of :math:`W^2` with
   :math:`\sigma^2+\tau/2` gives either error at most
   one quarter by Chebyshev's inequality.
   A majority vote across at least
   :math:`\lceil8\log(1/\delta)\rceil` independent
   blocks attains error at most :math:`\delta` by
   Hoeffding's inequality. Charging two observations per
   pair gives the claimed order.

This benchmark uses the normal direction as given, while allowing
an unknown normal translation and unobserved chart labels. It
shows that allowing translation removes the first-moment signal:
the sample size changes from a second to a fourth inverse power
of the normal separation. The probability of sampling a weak
component, its separation, and nuisance geometry all enter the
structural budget.


Unknown Gaussian variance in the balanced case
----------------------------------------------

Now suppose the component weights under the alternative are equal,
and the measurement noise standard deviation is unknown in
:math:`[S/2,S]`, with known :math:`S>0`. Take a prescribed
normal separation :math:`0<d\leq S/2` and write :math:`a=d/2`.
As above the location is unknown under both hypotheses.

.. prf:proposition:: Eighth-power separation with unknown location and variance
   :label: prop-passive-component-variance

   In this balanced model the optimal sample size for
   uniform error :math:`0<\delta\leq1/4` is of order

   .. math::

      (S/d)^8\log(1/\delta).

.. prf:proof::

   For necessity take noise standard deviation :math:`S/2`
   under the alternative and center its two means at
   :math:`-a,a`. Take the null mean zero and its noise
   variance equal to :math:`(S/2)^2+a^2`, which is in the
   allowed variance range. After rescaling by :math:`S/2`
   the null has variance :math:`1+h`, with
   :math:`h=(d/S)^2\leq1/4`. The alternative is the equal
   mixture of normals of variance one and means
   :math:`-\sqrt h,\sqrt h`. Write :math:`p,q` for their
   respective alternative and null densities, and put
   :math:`x=h(1+h)/(1+2h)`. Gaussian integration gives

   .. math::

      1+\chi^2(p,q)
        =\frac{1+h}{\sqrt{1+2h}}e^{-h+x}\cosh x.

   Indeed, the alternative density is the standard Gaussian
   density times :math:`e^{-h/2}\cosh(\sqrt h\,y)`.
   The squared ratio integrated against the null reduces to
   integrating the squared hyperbolic cosine against a normal
   with precision :math:`(1+2h)/(1+h)`. In the logarithm
   of the displayed formula, the expansion of the first factor
   is :math:`h^2/2-h^3+O(h^4)`,
   :math:`x-h=-h^2+2h^3+O(h^4)`, and
   :math:`\log\cosh x=h^2/2-h^3+O(h^4)`. Thus the
   logarithm is bounded in absolute value by a constant times
   :math:`h^4`, with a uniform Taylor remainder on the compact
   interval :math:`[0,1/4]`. This also bounds the chi-square
   divergence by a constant times :math:`h^4`.
   The relative-entropy test bound used above gives necessity.

   For sufficiency use independent normal-coordinate pair
   differences :math:`W=(Y_2-Y_1)/\sqrt2`. For a centered
   variable with fourth moment, its fourth cumulant is
   :math:`\mathbb EW^4-3(\mathbb EW^2)^2`.
   It vanishes under the Gaussian null. Under the alternative
   the contribution of its independent Gaussian noise vanishes,
   and the two independent signed shifts in the difference give
   fourth cumulant :math:`-a^4`: a single fair shift of magnitude
   :math:`a` has cumulant :math:`-2a^4`, each copy is scaled
   by :math:`1/\sqrt2`, and cumulants add under independence.
   With three independent pair differences, use the statistic
   :math:`W_1^4-3W_2^2 W_3^2`. It has expectation equal to
   that cumulant. Its variance is bounded by a constant times
   :math:`S^8`, since each difference is Gaussian noise of
   variance at most :math:`S^2` plus a bounded shift of
   magnitude at most :math:`\sqrt2 a\leq S`.
   Averaging independent groups of these statistics gives
   a threshold test at :math:`-a^4/2`: by Chebyshev's
   inequality a block of order :math:`S^8/a^8` statistics
   has error at most one quarter. A majority over order
   :math:`\log(1/\delta)` independent blocks gives the
   required error. Each statistic costs six raw observations,
   a constant factor in the sample size.

Unknown Gaussian variance away from balanced weights
-----------------------------------------------------

The third moment supplies a different signal when one component
is sufficiently smaller than the other. Keep the unknown location
and measurement variance range from
:prf:ref:`prop-passive-component-variance`, but prescribe
:math:`0<\eta\leq1/4` and :math:`0<d\leq S/2`.

.. prf:proposition:: Sixth-power separation for an unbalanced mixture
   :label: prop-passive-component-skew

   For :math:`0<\delta\leq1/4`, the optimal sample size for
   uniform error at most :math:`\delta` is of order

   .. math::

      \eta^{-2}(S/d)^6\log(1/\delta).

.. prf:proof::

   For the upper bound combine three independent normal-coordinate
   observations as :math:`W=Y_1+Y_2-2Y_3`. Its mean is zero
   regardless of the unknown translation. Under the null its
   third moment vanishes. Under the alternative it is
   :math:`-6\eta(1-\eta)(1-2\eta)d^3`, by additivity
   and scaling of third cumulants for independent centered
   variables. Its absolute value is bounded below by a fixed
   positive multiple of :math:`\eta d^3`, since
   :math:`\eta\leq1/4`.
   The variance of :math:`W^3` is at most its sixth moment,
   bounded by :math:`CS^6` since the translation cancels
   and the remaining shifts are bounded and the Gaussian
   variances are bounded. Block averaging and a majority as
   in the fourth-cumulant argument give the stated order.

   For the lower bound take alternative noise standard deviation
   :math:`S/2` and null standard deviation matching the
   alternative's total normal variance. Both lie in the allowed
   range. Scale by :math:`S/2`, let :math:`D=2d/S\leq1`,
   and center both normal means at zero. Write
   :math:`\phi_v` for the centered Gaussian density of variance
   :math:`v`. Then the alternative density is
   :math:`p(y)=\mathbb E\phi_1(y-A)`, with
   :math:`\mathbb EA=0`,
   :math:`\tau=\mathbb EA^2=\eta(1-\eta)D^2` and
   :math:`\mathbb E|A|^3\leq2\eta D^3`.
   The matched null density is
   :math:`q=\phi_{1+\tau}`.

   In the norm :math:`\|f\|_q=(\int f^2/q)^{1/2}`, Taylor's
   formula in the shift gives

   .. math::

      \left\|p-\phi_1-\tfrac{\tau}{2}\phi_1''\right\|_q
                     \leq C\,\mathbb E |A|^3.

   The translated third derivatives of :math:`\phi_1`
   have uniformly bounded :math:`\|\cdot\|_q` norms
   for translations of magnitude at most one. Indeed,
   :math:`q\geq (1+\tau)^{-1/2}\phi_1`, and dividing the
   squared derivative by :math:`\phi_1` gives a polynomial
   times :math:`\exp(-y^2/2+2uy-u^2)` for a shift
   :math:`|u|\leq1`. These integrals have a uniform bound.
   Similarly, Taylor expansion in the Gaussian variance uses
   :math:`\partial_v\phi_v=\phi_v''/2` and gives

   .. math::

      \left\|q-\phi_1-\tfrac{\tau}{2}\phi_1''\right\|_q
                     \leq C\,\tau^2.

   The second variance derivatives are bounded in this norm:
   for :math:`1\leq v\leq1+\tau\leq5/4`,
   :math:`\phi_v^2/q` is bounded by a constant times
   :math:`\exp(-y^2/(2(1+\tau)))`, and derivatives add only
   uniformly bounded-degree polynomial factors with bounded
   coefficients. These two remainders give
   :math:`\|p-q\|_q\leq C\eta D^3`, since
   :math:`\tau^2\leq \eta^2D^4\leq\eta D^3`.
   Thus :math:`\chi^2(p,q)\leq C\eta^2D^6`, and the
   relative-entropy argument for the binary test proves
   the matching lower bound.

Unknown direction with calibrated noise
---------------------------------------

Let the segment length be :math:`\sigma`. The noise in the
plane is isotropic Gaussian with known standard deviation
:math:`\sigma` in each coordinate. Both the translation and the
direction of the parallel segments are unknown. Under the
alternative, the second segment is shifted by :math:`d` along
a perpendicular, so the independence of the uniform intrinsic
coordinate and the chart label is preserved.

.. prf:proposition:: Detection using the smallest covariance eigenvalue
   :label: prop-passive-component-unknown-direction

   For :math:`0<d\leq\sigma,\ 0<\eta\leq1/2` and
   :math:`0<\delta\leq1/4`, the optimal sample size for
   error at most :math:`\delta` uniformly over translations
   and directions is of order

   .. math::

      \frac{\sigma^4}{[\eta(1-\eta)d^2]^2}\log(1/\delta).

.. prf:proof::

   Restriction to one fixed direction and the pair of offsets
   in :prf:ref:`thm-passive-component-offset` gives the lower
   bound, with independent tangential measurements supplying no
   extra information. For the upper bound let
   :math:`\tau=\eta(1-\eta)d^2`. The two covariance eigenvalues
   under the alternative are :math:`\sigma^2+\sigma^2/12`
   along the segment and :math:`\sigma^2+\tau`
   in the perpendicular direction. Under the null the
   latter eigenvalue is :math:`\sigma^2`.
   The difference in smallest eigenvalues is
   :math:`\min(\sigma^2/12,\tau)\geq\tau/3`, since
   :math:`\tau\leq\sigma^2/4`.

   An independent pair of observations gives
   :math:`Z=(Y_2-Y_1)/\sqrt2`, a centered vector with
   covariance equal to that of one observation. The squared
   Frobenius norm of :math:`ZZ^\top` is
   :math:`\lVert Z\rVert^4`, whose expectation is at most
   :math:`C\sigma^4` for an absolute :math:`C`: pair
   differencing removes translation, the noiseless support
   has diameter at most :math:`\sqrt2\sigma`,
   and the remaining Gaussian vector is isotropic.
   For a block of :math:`b` independent pairs, the average
   of :math:`ZZ^\top` thus has expected squared
   Frobenius error at most :math:`C\sigma^4/b` by independence.
   The smallest eigenvalue changes by at most the Frobenius
   error. Use the threshold :math:`\sigma^2+\tau/6` and
   choose :math:`b` of order :math:`\sigma^4/\tau^2`
   so the block error is at most one quarter.
   A majority over order :math:`\log(1/\delta)` independent
   blocks completes the guarantee.

The procedure uses a rotation-invariant statistic on unlabeled
points to test for a second component.

.. _metric graph reconstruction: https://www.jmlr.org/papers/v15/lecci14a.html
.. _Gaussian mixture detection: https://arxiv.org/abs/1211.2265
