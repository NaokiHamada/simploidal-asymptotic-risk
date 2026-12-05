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

Unknown Gaussian variance at arbitrary weights
----------------------------------------------

Keep the unknown location and measurement variance range from
:prf:ref:`prop-passive-component-variance`, and prescribe
:math:`0<\eta\leq1/2` and :math:`0<d\leq S/2`.
The third moment supplies another signal when the weights differ.

.. prf:proposition:: Separation rate with an unknown noise scale
   :label: prop-passive-component-skew

   For :math:`0<\delta\leq1/4`, the optimal sample size for
   uniform error at most :math:`\delta` is of order

   .. math::

      \frac{\log(1/\delta)}
           {\eta^2[(1-2\eta)^2(d/S)^6+(d/S)^8]}.

.. prf:proof::

   For the upper bound combine three independent normal-coordinate
   observations as :math:`W=Y_1+Y_2-2Y_3`. Its mean is zero
   regardless of the unknown translation. Under the null its
   third moment vanishes. Under the alternative it is
   :math:`-6\eta(1-\eta)(1-2\eta)d^3`, by additivity
   and scaling of third cumulants for independent centered
   variables. Its absolute value is at least a fixed
   multiple of :math:`\eta(1-2\eta)d^3`.
   The variance of :math:`W^3` is at most its sixth moment,
   bounded by :math:`CS^6` since the translation cancels
   and the remaining shifts and Gaussian variances are bounded.
   The fourth cumulant of one observation under the alternative
   is :math:`\eta(1-\eta)[1-6\eta(1-\eta)]d^4`.
   For :math:`\eta\geq1/3` its magnitude is at least
   a fixed multiple of :math:`\eta d^4`. The independent
   pair-difference construction of
   :prf:ref:`prop-passive-component-variance` estimates half
   this cumulant with variance bounded by :math:`CS^8`
   per block statistic. If :math:`\eta<1/3` the normalized
   third-moment signal already dominates :math:`\eta(d/S)^4`
   up to a constant. Taking the stronger available signal and
   using block averaging and a majority gives the stated order.

   For the lower bound take alternative noise standard deviation
   :math:`S/2` and null standard deviation matching the
   alternative's total normal variance. Both lie in the allowed
   range. Scale by :math:`S/2`, let :math:`D=2d/S\leq1`,
   and center both normal means at zero. Write
   :math:`\phi_v` for the centered Gaussian density of variance
   :math:`v`. Then the alternative density is
   :math:`p(y)=\mathbb E\phi_1(y-A)`, with
   :math:`\mathbb EA=0`,
   :math:`\tau=\mathbb EA^2=\eta(1-\eta)D^2`,
   :math:`\mathbb EA^3=\eta(1-\eta)(1-2\eta)D^3` and
   :math:`\mathbb E|A|^4\leq2\eta D^4`.
   The matched null density is
   :math:`q=\phi_{1+\tau}`.

   In the norm :math:`\|f\|_q=(\int f^2/q)^{1/2}`, Taylor's
   formula in the shift gives

   .. math::

      \left\|p-\phi_1-\tfrac{\tau}{2}\phi_1''
                   +\tfrac{\mathbb EA^3}{6}\phi_1'''\right\|_q
                     \leq C\,\mathbb E |A|^4.

   The translated fourth derivatives of :math:`\phi_1`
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
   coefficients. These two remainders and the norm of
   :math:`\phi_1'''` give
   :math:`\|p-q\|_q\leq C\eta[(1-2\eta)D^3+D^4]`,
   since :math:`\tau^2\leq\eta D^4`.
   Squaring this bound and applying the relative-entropy argument
   for the binary test proves the matching lower order.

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

Unknown direction and anisotropic Gaussian noise
------------------------------------------------

Let the latent segments have length :math:`S`, with independent
uniform intrinsic coordinate. Their position and direction are
unknown. Measurement noise in the plane is centered Gaussian with
unknown covariance whose eigenvalues are in
:math:`[S^2/4,S^2]`. The covariance is common to all points within
each hypothesis. It is a nuisance parameter that can differ between
hypotheses. Allow any :math:`0<\eta\leq1/2` and
:math:`0<d\leq S/2` as in
:prf:ref:`prop-passive-component-skew`.

.. prf:corollary:: The same unidentified-noise rate in the plane
   :label: cor-passive-component-anisotropic

   For prescribed :math:`\eta,d`, the order in
   :prf:ref:`prop-passive-component-skew` is unchanged when
   the direction and the indicated covariance are both unknown.

.. prf:proof::

   For the lower bound fix the direction and use the
   variance-matched construction of
   :prf:ref:`prop-passive-component-skew` in the normal
   coordinate, with the same independent tangential law under
   both hypotheses. Those diagonal noise covariances are
   allowed by the assumed range.

   For the upper bound let :math:`v,w` be the tangent and
   normal unit vectors. A centered latent draw has the form
   :math:`Uv+Aw`, with :math:`U` uniform on
   :math:`[-S/2,S/2]` and :math:`A` the independent
   centered component shift. Under the null let :math:`A=0`.
   Write :math:`\kappa_j` for univariate cumulants of order
   :math:`j`. The order-three cumulant tensor is
   :math:`\kappa_3(A)w^{\otimes3}`, since the centered
   uniform variable is symmetric and Gaussian third cumulants
   vanish. The order-four cumulant tensor is

   .. math::

      \kappa_4(U)v^{\otimes4}+\kappa_4(A)w^{\otimes4},
      \qquad \kappa_4(U)=-S^4/120.

   These formulas follow by additivity of cumulants of
   independent vectors and the fact that the log moment
   generating function of a Gaussian is quadratic. Flatten
   the four-index tensor into a matrix grouping the first
   two and the last two indices. Its two displayed terms
   are orthogonal rank-one matrices because
   :math:`v\otimes v` and :math:`w\otimes w` are
   orthonormal. Its second singular value is zero under
   the null and :math:`\min(S^4/120,|\kappa_4(A)|)`
   under the alternative. For :math:`\eta\geq1/3`
   this is bounded below by a constant times
   :math:`\eta d^4`: the same bound holds for
   :math:`|\kappa_4(A)|` by the preceding proposition,
   and :math:`d\leq S/2`.

   Estimate the third tensor by the cubic tensor power of
   :math:`Y_1+Y_2-2Y_3`, divided by :math:`-6`.
   For the fourth tensor form three independent pair
   differences :math:`Z_i`, scaled by :math:`1/\sqrt2`.
   Subtract from :math:`Z_1^{\otimes4}` the three
   pairings of the indices in the product of
   :math:`Z_2^{\otimes2}` and :math:`Z_3^{\otimes2}`.
   Its expectation is the fourth cumulant of a scaled
   difference, which is half the original cumulant tensor.
   Multiply by two for an unbiased estimate. Both constructions
   eliminate translation, and coordinatewise variances are
   bounded by constants times :math:`S^6,S^8`, respectively,
   by bounded latent shifts and Gaussian moments.

   The dimension is fixed. A block average thus bounds
   tensor Frobenius error by Chebyshev's inequality with
   the same orders as the scalar mean estimators. The
   Frobenius norm of the third tensor and the second
   singular value of the flattened fourth tensor change
   by at most the respective Frobenius errors.
   Threshold the statistic with the larger available
   lower bound after scaling by :math:`S^3` or
   :math:`S^4`. The same comparison of third and fourth
   signals as in :prf:ref:`prop-passive-component-skew`
   gives block error at most one quarter at the required
   sample order. A majority of independent blocks gives
   the target error.

Charging for reference observations
-----------------------------------

In the known-noise model of
:prf:ref:`thm-passive-component-offset`, keep the normal
offset :math:`c` unknown but allow reference observations.
Each reference is guaranteed to come from the first segment,
and returns only its noisy normal coordinate, with the same
independent measurement error as the ordinary samples. Thus
reference observations can calibrate the offset
under either hypothesis. Fix :math:`r` reference queries and
:math:`n` ordinary queries, with fixed declared costs.

.. prf:proposition:: Information supplied by a reference budget
   :label: prop-passive-component-reference-budget

   Keep :math:`0<d\leq\sigma`, :math:`0<\eta\leq1/2`,
   and :math:`0<\delta\leq1/4`. Write
   :math:`\tau=\eta(1-\eta)d^2` and
   :math:`h(n,r)=nr/(n+r)` when :math:`n+r>0`,
   with :math:`h(0,0)=0`. Up to absolute factors, the
   condition on the two budgets for worst-case error
   :math:`\delta` is

   .. math::

      n\,\frac{\tau^2}{\sigma^4}
         +h(n,r)\frac{\eta^2 d^2}{\sigma^2}
                     \ \gtrsim\ \log(1/\delta).

   Precisely, the left side is at least a constant times the
   right side for every successful design, and error at most
   :math:`\delta` is attainable whenever it exceeds a larger
   constant times the right side.

.. prf:proof::

   For necessity take null offset zero and alternative offset
   :math:`c_1=-n\eta d/(n+r)` when :math:`n+r>0`.
   The reference mean shift is :math:`c_1`, and the ordinary
   mean shift is :math:`c_1+\eta d`. The relative entropy of
   the ordinary alternative from the null Gaussian decomposes
   into its relative entropy from a Gaussian with the same
   mean and variance :math:`\sigma^2`, plus
   :math:`(c_1+\eta d)^2/(2\sigma^2)`. This follows by
   taking the expectation of the log ratio of the two
   Gaussian densities, whose variances agree. The first
   term is bounded by :math:`C\tau^2/\sigma^4` by the
   centered chi-square argument of
   :prf:ref:`thm-passive-component-offset`. Reference
   queries have relative entropy :math:`c_1^2/(2\sigma^2)`
   per row. By the choice of :math:`c_1`, the summed
   mean-shift term is exactly
   :math:`h(n,r)\eta^2d^2/(2\sigma^2)`.
   The binary test lower bound on relative entropy proves
   necessity. With no observations the two hypotheses
   have common observation law.

   For sufficiency, if the ordinary-sample contribution
   is the larger term, use the pair-difference variance
   test of :prf:ref:`thm-passive-component-offset`.
   Otherwise use the difference of the two sample means,
   whose mean is zero under the null and :math:`\eta d`
   under the alternative. Under either hypothesis its
   centered variance proxy is at most
   :math:`(\sigma^2+d^2/4)/n+\sigma^2/r`, by independence
   and Hoeffding's lemma for the bounded component shift.
   Thresholding at :math:`\eta d/2` gives error at most
   :math:`\exp(-c_0 h(n,r)\eta^2d^2/\sigma^2)`
   for an absolute :math:`c_0>0`. Because one of the
   two terms is at least half their sum, the better
   of the two tests attains the asserted budget criterion.

For reference cost :math:`c_r>0` and ordinary cost one, the
continuous allocation maximizing just the mean-shift information
at cost :math:`N=n+c_r r` has :math:`n=\sqrt{c_r}\,r`
and gives :math:`h=N/(1+\sqrt{c_r})^2`. This follows by
minimizing :math:`1/n+1/r` under the cost constraint.
The comparison above includes the alternative of spending all
queries on the ordinary variance test.

A component confined to an unknown window
-----------------------------------------

Keep the known-offset, known-noise Gaussian model. Let the
tangential coordinate be uniform on :math:`[0,1]` and
observed exactly. Divide it into :math:`K` equal windows.
Under the alternative, only one unknown window has the
extra parallel component, with conditional probability
:math:`\eta` within that window. Elsewhere the normal
coordinate has the null law. The latent support under each
alternative has one extra connected component.

.. prf:proposition:: Passive and controlled sampling of windows
   :label: prop-passive-component-hidden-window

   For :math:`K\geq2,\ 0<d\leq\sigma` and
   :math:`0<\delta\leq1/8`, the optimal passive sample count
   for minimax error at most :math:`\delta` is of order

   .. math::

      \frac{K\sigma^2}{\eta^2d^2}\log(K/\delta).

   With an oracle that lets the observer choose a window before
   drawing from its conditional distribution, the optimal hard
   query count is instead of order
   :math:`K\sigma^2\log(1/\delta)/(\eta^2d^2)`.

.. prf:proof::

   For passive sampling let
   :math:`\gamma=\eta^2(e^{d^2/\sigma^2}-1)`
   be the chi-square divergence of the normal-coordinate
   mixture from the null. For alternative :math:`j`,
   a single-observation likelihood ratio :math:`L_j` is one
   outside its window and has null mean one and second moment
   :math:`1+\gamma` inside it. Thus
   :math:`\mathbb E_0[L_iL_j]=1` for distinct indices,
   and :math:`\mathbb E_0[L_j^2]=1+\gamma/K`.
   With :math:`n` independent observations, the chi-square
   divergence of the uniform mixture of the :math:`K`
   alternatives from the null is

   .. math::

      \frac{(1+\gamma/K)^n-1}{K}.

   An error bound of :math:`\delta\leq1/8` requires total
   variation at least :math:`1-2\delta` for the null and
   this mixture. The chi-square upper bound on total variation
   therefore forces :math:`n\geq c(K/\gamma)\log K`.
   Testing one specified window additionally requires
   :math:`n\geq c(K/\gamma)\log(1/\delta)`: the
   single-observation relative entropy toward the null is
   at most :math:`\gamma/K`. Combining the two bounds
   and using :math:`d\leq\sigma` gives the passive lower
   order.

   For its upper bound, threshold the sample mean of the
   normal coordinates in each window at
   :math:`c+\eta d/2`. The known-offset test needs at most
   order :math:`(\sigma/(\eta d))^2\log(K/\delta)`
   samples conditional on the window. With a sufficiently
   large constant in the claimed total count, binomial
   concentration and a union bound guarantee every window
   this many observations except with probability at most
   :math:`\delta/2`. Conditional on their window assignments,
   use independent observations in each window and bound the
   probability of any mistaken classification by
   :math:`\delta/2`.

   With controlled windows, comparing the full null
   transcript to alternative :math:`j` charges relative
   entropy only to queries of :math:`j`.
   In this direction the local divergence is also at most
   :math:`2\gamma`: writing :math:`p` for the mixture
   density and :math:`p_0` for the null density, the bound
   :math:`p\geq(1-\eta)p_0\geq p_0/2` gives
   :math:`\chi^2(p_0,p)\leq2\chi^2(p,p_0)`.
   Summing the lower bounds on expected window counts under
   the null gives :math:`c(K/\gamma)\log(1/\delta)`
   as a hard-budget lower bound. For the upper bound, apply
   the deterministic-cap filtering schedule of
   :prf:ref:`thm-gap-query-noisy-budget` to these windows.
   Use the sample-mean threshold instead of the majority
   membership test at each stage. Its error in either local
   law decays as
   :math:`\exp(-c r\eta^2d^2/\sigma^2)` after
   :math:`r` observations, so choosing stage counts
   of order
   :math:`(\sigma/(\eta d))^2\log(8\cdot2^j/\delta)`
   gives the same summable discard and confirmation bounds.
   The deterministic survivor caps give the claimed
   controlled query count.

Moment matching and latent support components
---------------------------------------------

The parallel-segment benchmarks have an explicitly specified
mixture family. With more flexible latent distributions, several
low-order moments can be identical for different support topologies.
The next construction uses one known line, passive independent
samples, and known Gaussian measurement noise.

.. prf:theorem:: Factorial sample cost for moment-matched support
   :label: thm-passive-moment-matched-components

   Let :math:`m\geq2`, :math:`0<a\leq\sigma/2`, and
   :math:`\varepsilon=a/(8m^2)`.
   There exist two probability laws on the same line, supported
   in :math:`[-a-\varepsilon,a+\varepsilon]`, whose supports
   are respectively a full interval and a union of disjoint
   intervals. In the disconnected support, each interval has
   length :math:`2\varepsilon` and the gaps have length at
   least :math:`6\varepsilon`. After adding independent
   Gaussian noise of variance :math:`\sigma^2`, any test
   between these two laws with worst-case error
   :math:`0<\delta\leq1/4` requires at least

   .. math::

      \frac{\operatorname{kl}(1-\delta,\delta)}{8e^{3/2}}
       (2m)!\left(\frac{\sigma}{a+\varepsilon}\right)^{4m}

   observations. For these two specified laws, a test with sample
   size of order
   :math:`(2m)!\,64^m(\sigma/a)^{4m}\log(1/\delta)`
   also exists.

.. prf:proof::

   For the first latent law start with :math:`a\cos T` for
   uniform :math:`T\in[0,\pi]`. For the second start with
   equally weighted atoms at

   .. math::

      a\cos((j-\tfrac12)\pi/m),\qquad 1\leq j\leq m.

   These laws match all moments up to order :math:`2m-1`.
   To see this, expand each power of cosine as a linear
   combination of cosines of integer frequencies.
   At each positive frequency below :math:`2m` the
   continuous cosine average is zero. The discrete average
   is zero by reflection for odd frequencies and by a
   finite geometric sum for even frequencies.

   Mix each initial law with an atom at zero of mass one
   half, then convolve each with the uniform law on
   :math:`[-\varepsilon,\varepsilon]`. The shared mixture
   and convolution preserve moment matching. The first
   support remains one interval, and the second is a union
   of the :math:`\varepsilon`-neighborhoods of the distinct
   atom locations, including zero. Consecutive cosine
   nodes differ by at least :math:`4a/m^2`, by the
   cosine difference identity and the sine lower bound
   :math:`\sin t\geq2t/\pi` on :math:`[0,\pi/2]`.
   When zero is a separate atom its distance to the
   nearest node is at least :math:`a/m`. Thus the
   distance between distinct centers is at least
   :math:`a/m^2=8\varepsilon`. The claimed support gaps
   and lengths follow.

   Let :math:`p,q` be the two densities after Gaussian
   smoothing with standard deviation :math:`\sigma`, and
   let :math:`\phi` denote this centered Gaussian density.
   The common latent component of weight one half is
   uniform on :math:`[-\varepsilon,\varepsilon]`.
   Its convolution density divided by :math:`\phi(y)`
   is at least :math:`e^{-\varepsilon^2/(2\sigma^2)}`:
   for its symmetric shift :math:`V`, the likelihood
   ratio is the expectation of
   :math:`e^{yV/\sigma^2-V^2/(2\sigma^2)}`, and Jensen's
   inequality applies to the linear term. Hence
   :math:`q\geq e^{-1/2}\phi/2`.

   For the difference :math:`\nu` of the two latent
   laws, the integral identity for two shifted Gaussian
   densities gives

   .. math::

      \int \frac{(p-q)^2}{\phi}
        = \iint e^{uv/\sigma^2}\,d\nu(u)d\nu(v)
        = \sum_{k\geq2m}
           \frac{(\int u^k\,d\nu(u))^2}{k!\sigma^{2k}}.

   The exponential series converges uniformly on the
   bounded latent support, permitting integration term by
   term; moment matching removes the lower terms. With
   :math:`B=a+\varepsilon\leq\sigma`,
   :math:`|\int u^k\,d\nu|\leq2B^k`.
   Using the series tail bound
   :math:`\sum_{k\geq L} t^k/k!\leq e^t t^L/L!`
   at :math:`L=2m` and :math:`t=(B/\sigma)^2`, and
   the lower bound on :math:`q`, yields
   :math:`\chi^2(p,q)\leq8e^{3/2}(B/\sigma)^{4m}/(2m)!`.
   The relative entropy test inequality proves the lower
   bound for a hard sample count.

   To see a sufficient sample count for this pair, put
   :math:`k=2m`. At frequency :math:`k` the discrete
   cosine average is minus one, while the continuous
   average is zero, and its coefficient in
   :math:`\cos^k(T)` is :math:`2^{1-k}`.
   After the shared mixture and convolution, the two
   :math:`k`-th moments therefore differ by
   :math:`a^k/2^k`. For a measurement :math:`Y` use
   :math:`\sigma^k\mathrm{He}_k(Y/\sigma)`, with the
   probabilists' Hermite polynomial. Conditional on the
   latent value :math:`u` its expectation is :math:`u^k`.
   Its conditional second moment is bounded by
   :math:`\sigma^{2k} k!2^k`: the Hermite translation
   identity and orthogonality give

   .. math::

      k!\sum_{j=0}^k\binom{k}{j}(u/\sigma)^{2j}/j!
      \leq k!(1+(u/\sigma)^2)^k

   for the unscaled statistic. A block mean and a majority
   vote as in the Gaussian component test give order
   :math:`k!8^k(\sigma/a)^{2k}\log(1/\delta)` samples.

`Moment matching in Gaussian deconvolution`_ provides the
related general statistical technique. The construction here
keeps both latent supports one-dimensional, with an explicit
minimum interval and gap length. Their distinct population laws
remain identifiable under Gaussian convolution, whose
characteristic function is nonzero.

.. _Moment matching in Gaussian deconvolution: https://arxiv.org/abs/1806.10648

A computable component certificate for equal-width intervals
------------------------------------------------------------

Consider a separate model with latent coordinate
:math:`X+U`. Here :math:`X` has :math:`r\leq M` unknown
distinct atoms in :math:`[-1,1]`, with weights at least
:math:`w_0>0` and pairwise distances at least
:math:`0<\Delta\leq2`, and :math:`U` is independent
uniform noise on :math:`[-b,b]` for known
:math:`0<b<\Delta/2`. Measurement adds independent
Gaussian noise of known variance :math:`\sigma^2`.
The latent support is therefore a disjoint union of
:math:`r` known-width intervals whose centers are unknown.

.. prf:proposition:: A finite sample bound for the component count
   :label: prop-passive-deconvolved-moment-rank

   Put :math:`\gamma=(w_0/M)(\Delta/2)^{2(M-1)}`.
   There is a finite, computable constant :math:`V` depending
   only on :math:`M,b,\sigma` such that the number of
   components can be recovered with error at most
   :math:`0<\delta\leq1/4` from a sample of order

   .. math::

      \left(1+\frac{M^2 V}{\gamma^2}\right)\log(M/\delta).

   The procedure estimates deconvolved moments through order
   :math:`2M-2` and counts eigenvalues of the resulting
   Hankel matrix greater than :math:`\gamma/2`.

.. prf:proof::

   Write :math:`Y=X+E`, with :math:`E=U+\sigma Z`
   and :math:`Z` standard normal. Let :math:`e_j=\mathbb EE^j`
   be the known noise moments. Define :math:`P_0(y)=1`
   and recursively

   .. math::

      P_k(y)=y^k-\sum_{j=0}^{k-1}\binom{k}{j}e_{k-j}P_j(y).

   By the binomial expansion,
   :math:`\mathbb E[P_k(Y)\mid X]=X^k` for every
   :math:`k`. A computable common upper bound :math:`V`
   for their variances through order :math:`2M-2`
   follows by expanding the squared polynomials and using
   the bounds

   .. math::

      \mathbb E|Y|^j
      \leq 2^{j-1}[(1+b)^j+\sigma^j\mathbb E|Z|^j]
      \qquad (j\geq1)

   along with the zeroth moment one.

   The true Hankel matrix
   :math:`H=(\mathbb EX^{i+j})_{0\leq i,j<M}`
   has the factorization :math:`H=A\operatorname{diag}(w)A^\top`,
   where :math:`A_{i,\ell}=x_\ell^i` and
   :math:`w` lists the atom weights. Its leading
   :math:`r` rows form a square Vandermonde matrix.
   The inverse transpose of that square matrix has
   the Lagrange interpolation coefficient vectors as
   columns. The coefficient :math:`\ell_1` norm of a
   column is at most :math:`(2/\Delta)^{r-1}`: each
   numerator factor has norm at most two, and each
   denominator factor has magnitude at least :math:`\Delta`.
   The inverse transpose has operator norm at most
   :math:`\sqrt r(2/\Delta)^{r-1}` by the Frobenius
   bound. Adding rows cannot decrease the squared smallest
   singular value of :math:`A`. Therefore :math:`H`
   has rank :math:`r` and its smallest nonzero eigenvalue
   is at least :math:`(w_0/r)(\Delta/2)^{2(r-1)}\geq\gamma`.

   Estimate each moment by a median of block means of
   the corresponding :math:`P_k(Y)`. Chebyshev's inequality
   gives error at most :math:`\gamma/(4M)` with probability
   at least three quarters in each block of order
   :math:`1+M^2 V/\gamma^2`. Independent blocks and a
   union bound over at most :math:`2M-1` moments give
   simultaneous accuracy at the stated total sample order.
   On this event the estimated matrix differs from
   :math:`H` in operator norm by at most :math:`\gamma/4`
   using the Frobenius norm. The eigenvalue perturbation
   bound then certifies exactly :math:`r` eigenvalues
   above :math:`\gamma/2`.

Recovering intervals of unknown widths
--------------------------------------

Suppose the latent density is a positive weighted mixture of uniform
laws on disjoint intervals :math:`[a_i,b_i]` within
:math:`[-1,1]`, with an unknown count at most :math:`M`.
Assume weights at least :math:`w_0` and pairwise separation
at least :math:`\Delta\in(0,2]` between every pair of distinct
endpoints, including the two endpoints of an interval. Observe
the latent variable plus independent Gaussian noise of known
variance :math:`\sigma^2`. The interval widths are unknown.
A signed moment matrix constructed from the jumps of the
latent density supplies endpoint locations as well as a count.

.. prf:theorem:: A signed-moment certificate for unknown interval widths
   :label: thm-passive-unknown-width-rank

   Put :math:`K=2M` and
   :math:`\gamma=(w_0/(2K))(\Delta/2)^{2(K-1)}`.
   For endpoint tolerance :math:`0<\epsilon<\min(1,\Delta/4)`,
   define

   .. math::

      \beta=\min\left\{\frac{\gamma}{4K},
         \frac{\gamma\,\epsilon(\Delta/2)^{K-1}}{8K\,4^K}\right\}.

   There is a computable :math:`V` depending only on
   :math:`K,\sigma` such that
   :math:`O((1+V/\beta^2)\log(K/\delta))` observations
   suffice to recover the count and all ordered endpoints
   to accuracy :math:`\epsilon`, jointly with probability
   at least :math:`1-\delta` for :math:`0<\delta\leq1/4`.
   Ordered pairs of estimated endpoints define disjoint
   reconstructed support intervals.

   Report unresolved on a zero or odd endpoint count, a singular
   leading block, or a polynomial without the required ordered
   real roots. Count this output as a recovery failure.

.. prf:proof::

   Write :math:`T` for a latent draw. Define signed
   moments :math:`z_0=0` and
   :math:`z_k=k\mathbb E[T^{k-1}]` for :math:`k\geq1`.
   Integration of each uniform density shows these are
   moments of the atomic signed measure

   .. math::

      \sum_i \frac{w_i}{b_i-a_i}(\delta_{b_i}-\delta_{a_i}).

   The formula holds at order zero because each pair of
   jumps has zero total charge. The absolute mass at
   each of its :math:`r` distinct endpoints is at least
   :math:`w_0/2`, since each width is at most two. The
   signed Hankel matrix :math:`H=(z_{i+j})_{0\leq i,j<K}`
   factors as :math:`A D A^\top` with an endpoint
   Vandermonde matrix :math:`A` and signed diagonal
   :math:`D`. In a thin QR factorization
   :math:`A=QR`, the nonzero eigenvalues of :math:`H`
   are those of :math:`RDR^\top`. The smallest singular
   value of the latter is at least
   :math:`\min_i |D_{ii}|\,s_{\min}(R)^2`.
   The Lagrange coefficient bound from
   :prf:ref:`prop-passive-deconvolved-moment-rank` therefore
   gives rank :math:`r` and an absolute eigenvalue gap
   of at least :math:`\gamma`. Applying the same argument to
   the leading :math:`r\times r` block :math:`H_r` bounds
   its inverse norm by :math:`1/\gamma`.

   Gaussian deconvolved moment polynomials, as in the
   preceding proposition with measurement noise alone,
   multiplied by the known moment orders, estimate every
   needed signed moment through order :math:`2K-1`.
   Their variances are bounded by a computable :math:`V`
   uniformly since :math:`|T|\leq1`.
   Median-of-means estimation with the stated sample order
   gives simultaneous errors at most :math:`\beta`.
   On this event
   :math:`\|\hat H-H\|_{\mathrm{op}}\leq K\beta\leq\gamma/4`,
   so counting absolute eigenvalues above
   :math:`\gamma/2` gives the endpoint count :math:`r`.

   Let :math:`f(x)=x^r+\sum_{j=0}^{r-1}c_jx^j` be the
   monic polynomial whose roots are the true endpoints.
   Since it vanishes on the signed measure's support,
   its coefficient vector satisfies
   :math:`H_r c=-(z_r,\ldots,z_{2r-1})^\top`.
   Solve the estimated system for :math:`\hat c`.
   The estimated leading block has inverse norm at most
   :math:`2/\gamma`. Also
   :math:`\|c\|_2\leq2^r` by expanding the product of
   the linear factors with roots of magnitude at most one.
   The moment error bound therefore gives

   .. math::

      \|\hat c-c\|_2
         \leq \frac{2}{\gamma}(\sqrt{r}\beta+r\beta\,2^r)
         \leq \frac{4K2^K}{\gamma}\beta.

   On :math:`[-2,2]`, Cauchy--Schwarz then bounds
   :math:`|\hat f-f|` by
   :math:`4K4^K\beta/\gamma`.
   At distance :math:`\epsilon` to either side of a true
   endpoint, :math:`|f|` is at least
   :math:`\epsilon(\Delta/2)^{K-1}` and its two signs
   are opposite. The definition of :math:`\beta` makes
   the uniform perturbation at most half this magnitude.
   Thus :math:`\hat f` has a real root in each of the
   disjoint endpoint neighborhoods. Its degree is
   :math:`r`, so these roots exhaust its degree.
   Sorting and pairing these roots gives the stated intervals.


The next example verifies the signed moment equations for two
different interval widths using exact arithmetic. The induction
for the deconvolved moments applies before these equations.

.. testcode::

   from fractions import Fraction as F

   intervals = [
       (F(-3, 4), F(-1, 2), F(1, 3)),
       (F(1, 8), F(5, 8), F(2, 3)),
   ]
   endpoints = [x for a, b, _ in intervals for x in (a, b)]
   signed = [
       sum(weight * (b**k - a**k) / (b - a) for a, b, weight in intervals)
       for k in range(8)
   ]
   coefficients = [F(1)]
   for endpoint in endpoints:
       low = [-endpoint * value for value in coefficients] + [F(0)]
       high = [F(0)] + coefficients
       coefficients = [a + b for a, b in zip(low, high)]
   assert signed[0] == 0
   for row in range(4):
       assert sum(c * signed[row + j] for j, c in enumerate(coefficients)) == 0

Piecewise polynomial latent densities
-------------------------------------

For a latent density that is polynomial on each component, endpoint
jumps involve derivatives. Let the density be
:math:`p_i` on each of at most :math:`M` disjoint intervals
within :math:`[-1,1]` and zero elsewhere, with
:math:`p_i` a nonzero polynomial of degree at most :math:`d`.
Assume distinct endpoints have pairwise separation at least
:math:`\Delta>0`. Here a polynomial can vanish at an endpoint;
its first nonzero derivative there is used in the algebra.

.. prf:theorem:: An endpoint certificate for piecewise polynomial densities
   :label: thm-passive-piecewise-polynomial-endpoints

   Let :math:`K=2M(d+1)`. The latent moments through
   order :math:`2K-d-2` determine all the endpoints.
   This also identifies the support from the corresponding
   population moments after independent known Gaussian noise.

   For a finite-sample guarantee, suppose all endpoint
   derivatives of orders zero through :math:`d` are
   bounded in magnitude by a given :math:`B`, and the
   first nonzero derivative at each endpoint has absolute
   value at least a given :math:`b_0>0`. Put

   .. math::

      S=\frac{\min(1,\Delta)^{K(K-1)/2}}{(K K!)^{K-1}},
      \quad
      D_*=\frac{\min(1,b_0)^K}{\max(1,K2^d B)^{K-1}},
      \quad
      \gamma=S^2D_*.

   For :math:`0<\epsilon<\min(1,\Delta/4)`, let
   :math:`\rho=\min(\epsilon,\Delta/2,1)` and
   :math:`\beta=\min\{\gamma/(4K),\gamma\rho^K/(8K4^K)\}`.
   For known Gaussian noise, order
   :math:`(1+V/\beta^2)\log(K/\delta)` samples suffice to
   recover the number of components and every endpoint to
   accuracy :math:`\epsilon` with probability at least
   :math:`1-\delta` for :math:`0<\delta\leq1/4`.
   Here :math:`V` is a computable variance bound
   depending on :math:`K,d` and the measurement noise.

   Report unresolved on an invalid rank, a singular leading
   block, or a root clustering that cannot be ordered into
   interval endpoint pairs. Count deferral as a recovery failure.

.. prf:proof::

   Let :math:`f` be the latent density. Its
   distributional derivative of order :math:`d+1` is
   a sum of delta derivatives supported at the interval
   endpoints. On one interval :math:`[a,b]` its terms
   are

   .. math::

      \sum_{j=0}^d
      \bigl[p^{(j)}(a)\delta_a^{(d-j)}
             -p^{(j)}(b)\delta_b^{(d-j)}\bigr].

   This follows by differentiating the indicator times
   the polynomial repeatedly. If the first nonzero
   endpoint derivative is order :math:`v`, the highest
   delta derivative there is order :math:`h=d-v` and
   has nonzero coefficient. The derivative distribution's
   value on :math:`x^k` is zero for :math:`k\leq d`,
   and for :math:`k\geq d+1` it is the signed falling
   factorial :math:`(-1)^{d+1} k(k-1)\cdots(k-d)`
   times :math:`\mathbb E[X^{k-d-1}]` for latent draw
   :math:`X`. Denote these signed moments by :math:`z_k`.

   Let :math:`r` be the sum of :math:`h+1` over
   the endpoints. On polynomials of degree less than
   :math:`r`, the map to all endpoint derivatives
   through their respective :math:`h` is invertible.
   A polynomial in its kernel would be divisible by the
   product of all root factors with those multiplicities,
   of total degree :math:`r`. The associated evaluation
   matrix, in the monomial basis, is a confluent
   Vandermonde. A quantitative determinant bound comes
   from replacing the monomials by the monic polynomials

   .. math::

      (x-a_i)^j\prod_{\ell<i}(x-a_\ell)^{h_\ell+1},
                  \qquad 0\leq j\leq h_i.

   In this basis the derivative evaluation is triangular.
   The matching diagonal entry is
   :math:`j!\prod_{\ell<i}(a_i-a_\ell)^{h_\ell+1}`.
   Thus the leading square evaluation matrix has
   determinant magnitude at least
   :math:`\min(1,\Delta)^{K(K-1)/2}`. Its Frobenius
   norm is at most :math:`K K!`, giving smallest
   singular value at least :math:`S`.

   In the Hankel matrix :math:`(z_{i+j})` the moment
   functional is applied to products of monomials.
   The product derivative formula expresses its diagonal
   coefficient block for each endpoint with
   :math:`(s,t)` entry equal, up to sign, to the
   coefficient of the delta derivative of order
   :math:`s+t` times :math:`\binom{s+t}{s}`.
   Above order :math:`h` these entries are zero and
   the anti-diagonal at order :math:`h` is nonzero.
   Thus every block is invertible. Their block diagonal
   matrix has determinant magnitude at least
   :math:`\min(1,b_0)^K` and operator norm at most
   :math:`\max(1,K2^dB)`, so its smallest singular
   value is at least :math:`D_*`.
   As in :prf:ref:`thm-passive-unknown-width-rank`,
   the signed factorization now gives Hankel rank
   :math:`r\leq K`, with absolute eigenvalue gap
   at least :math:`\gamma`, including in the leading
   :math:`r\times r` block.

   The monic polynomial
   :math:`\prod_i(x-a_i)^{h_i+1}` annihilates the
   signed moment functional when multiplied by any
   polynomial: all derivatives needed at each endpoint
   are zero. Its coefficients are recovered by the
   same leading Hankel system using moments through
   :math:`2r-1`, and its distinct roots give all
   support endpoints. This proves the population claim.

   For the finite-sample bound use Gaussian deconvolved
   moments multiplied by the signed falling factorials.
   The latent coordinate lies in :math:`[-1,1]`,
   so the relevant polynomial statistics have a
   computable uniform variance bound. Median-of-means
   gives simultaneous signed-moment error at most
   :math:`\beta` at the stated sample order. The
   Hankel rank threshold and the coefficient perturbation
   calculation of :prf:ref:`thm-passive-unknown-width-rank`
   apply unchanged: the leading inverse norm is at most
   :math:`2/\gamma` and the exact polynomial
   coefficient norm at most :math:`2^r`. On the complex
   disk :math:`|z|\leq2`, the monic polynomial
   perturbation has magnitude at most
   :math:`4K4^K\beta/\gamma`.

   On the circle of radius :math:`\epsilon` about
   each true endpoint, the exact polynomial has
   magnitude at least :math:`\rho^K`, since every
   factor has magnitude at least :math:`\rho`.
   Rouché's theorem places in each circle exactly
   the correct multiplicity of estimated roots.
   Roots in the same cluster are at distance at most
   :math:`2\epsilon`; the distance between distinct
   clusters exceeds :math:`2\epsilon`. Cluster by
   that distance, take the mean of the real parts in
   each cluster, and sort. Each estimated endpoint
   is within :math:`\epsilon` of its true value.

.. _metric graph reconstruction: https://www.jmlr.org/papers/v15/lecci14a.html
.. _Gaussian mixture detection: https://arxiv.org/abs/1211.2265
