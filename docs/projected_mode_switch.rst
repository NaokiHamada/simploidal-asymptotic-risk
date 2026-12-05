Incomplete cancellation when switching measurement modes
========================================================

In the protocol with same-reset references, suppose
switching the measurement mode leaves a residual site
offset :math:`U_i` in every target-minus-reference
contrast. It may depend on that site's latent shape value
:math:`Z_i`. The model allows the joint law of
:math:`(U_i,Z_i)` to be unknown and independent across
sites, and assumes centered :math:`U_i` with
:math:`|U_i|\le L\Delta` and :math:`\operatorname{Var}(U_i)\le T`
for fixed :math:`L\ge3`. Fix a shape variance floor
:math:`0<\eta<1`. Under the alternative impose only
the one-sided covariance bound

.. math::

   \operatorname{Cov}(Z_i,U_i)\ge
      -\rho\sqrt{\operatorname{Var}(Z_i)\operatorname{Var}(U_i)},
   \qquad 0\le\rho\le1.

The other two offsets still cancel in a same-reset matched
pair, and the independent reading errors satisfy the same
assumptions as in :prf:ref:`prop-same-reset-reference-width`.

.. prf:theorem:: Sharp covariance-dependent cancellation boundary
   :label: thm-mode-switch-offset-boundary

   Let :math:`s_0=\sqrt\eta\,\Delta` and define

   .. math::

      F(s)=s^2+\min_{0\le v\le\sqrt T}(v^2-2\rho s v),
      \qquad g=F(s_0)-T .

   The null and alternative observation laws overlap if
   and only if :math:`g\le0`. Equivalently the largest
   permissible residual variance before the model becomes
   nonidentifiable has boundary

   .. math::

      T_*=\eta\Delta^2\begin{cases}
               1-\rho^2, & 0\le\rho\le 1/\sqrt2,\\
               1/(4\rho^2), & 1/\sqrt2<\rho\le1.
             \end{cases}

   Laws overlap at and above this boundary. Below it, the
   minimax hard cost is of order
   :math:`(\Delta^2/g)^2` times the same-reset reference
   cost from :prf:ref:`prop-same-reset-reference-width`.
   This holds for sufficiently small :math:`\Delta`,
   including arbitrary sequential modes and times
   subject to those caps, with constants uniform in
   :math:`\rho,T`, the caps, and costs at fixed
   :math:`\eta,L`.

.. prf:proof::

   At width :math:`h` the minimum attainable variance
   of :math:`hZ+U` is bounded below by
   :math:`F(h\sqrt\eta)`. In fact the covariance bound
   gives :math:`s^2+v^2-2\rho s v` for latent standard
   deviation :math:`s=h\sqrt{\operatorname{Var}(Z)}`
   and residual standard deviation :math:`v`.
   The minimizing :math:`v` is
   :math:`\min(\rho s,\sqrt T)`, and the resulting
   function :math:`F` is nondecreasing in :math:`s`.
   Solving :math:`F(s_0)=T` gives the displayed
   boundary by distinguishing whether
   :math:`\sqrt T\ge\rho s_0` or
   :math:`\sqrt T<\rho s_0`.

   The lower experiments use a fixed
   :math:`p=(1+\eta)/2`, a Bernoulli occupancy
   :math:`J` with probability :math:`p`, and
   independent symmetric signs :math:`S_1,S_2`.
   At width :math:`h=\Delta` set

   .. math::

      Z=\sqrt{\eta/p}\,J S_1,\qquad
      U=\frac{v}{\sqrt p}J(-\rho S_1+\sqrt{1-\rho^2}\,S_2),
      \qquad v=\min\{\rho s_0,\sqrt T\} .

   Then :math:`Z` is admissible, :math:`U` has variance
   :math:`v^2`, the covariance bound is attained, and
   :math:`\operatorname{Var}(hZ+U)=F(s_0)`. In all
   constructions use zero common offsets for the raw
   site and reset, place the residual in the target
   mode alone, and give the reference mode the same
   fixed known response under both hypotheses. For
   :math:`T\ge T_*` use the construction at
   :math:`T_*`, and under the null assign the law of
   :math:`hZ+U` to its target-mode residual.
   Both satisfy the variance cap and their entire
   site response laws agree. The two centered
   residuals obey the support cap since
   :math:`T_*\le\eta\Delta^2`, :math:`p\ge1/2` and
   :math:`\rho+\sqrt{1-\rho^2}\le\sqrt2`.
   Consequently even the raw adaptive transcripts
   agree. This proves the overlap direction.

   If :math:`T<T_*`, the derivative of
   :math:`F(\sqrt\eta\,h)` as a function of :math:`h^2`
   is at least :math:`\eta/2` for :math:`h\ge\Delta`.
   For :math:`\rho\le1/\sqrt2` this follows from
   :math:`1-\rho^2\ge1/2` on the unconstrained
   branch and from
   :math:`1-\rho\sqrt T/(\sqrt\eta\,h)\ge1-\rho^2`
   on the constrained branch. For larger
   :math:`\rho`, the assumption below the boundary
   gives :math:`\rho\sqrt T<s_0/2` and the constrained
   branch applies throughout. The difference from the
   null variance set therefore grows by at least
   :math:`g+(\eta/2)(h^2-\Delta^2)`. In particular
   the observation laws separate via repeated contrasts.
   Use the same split-batch products as in the
   persistent-offset proof. Condition on the
   post-subtraction site values to apply their
   independent reading error calculation. The bounded
   site residual gives the same fourth-moment bounds,
   and the positive separation gives
   :math:`O(((\Delta^2+1/m)/g)^2\log(1/\delta))`
   blocks for :math:`m` matched readings per site.
   The same-reset design and charges give the
   multiplied cost upper bound.

   For the remaining lower bound below the boundary,
   use the constructed alternative and compare it to
   a null residual law with the same occupied
   conditional response but occupancy
   :math:`p_0=p T/F(s_0)` instead of :math:`p`.
   It has variance :math:`T`. When
   :math:`g\le F(s_0)/2`, the two occupancies stay in
   a fixed compact subinterval of :math:`(0,1)` and
   their difference is :math:`p g/F(s_0)`.
   Uniformly below the boundary,
   :math:`s_0^2/4\le F(s_0)\le s_0^2`. Thus this
   difference is of order :math:`g/\Delta^2`.
   The occupancy entropy calculation in
   :prf:ref:`thm-persistent-offset-width-margin`
   applies also to this conditional occupied law.
   In detail, write its response as :math:`hX` for
   a uniformly bounded label :math:`X`. Conditional
   on occupancy and history, the posterior label law
   is shared. Its innovation likelihood ratio has
   squared likelihood-ratio integral
   :math:`\mathbb E\exp(u X X')` under the unit
   Gaussian reference, where :math:`u=h^2/v_e`,
   :math:`v_e>0` is the independent Gaussian reading
   variance, and :math:`X,X'` are independent
   posterior occupied labels. Expanding the exponential
   bounds chi-squared divergence by
   :math:`u(\mathbb E X)^2+C u^2`. The occupancy odds
   comparison and the bounded-label posterior update
   then give the same conditional entropy and
   martingale second-moment bounds, with the quadratic
   factor in the occupancy difference. Reference
   readings are independent and uninformative in
   this lower submodel. The raw lower bound therefore
   applies with at most :math:`RK` target readings
   per site. The common occupied law also gives the
   opening lower bound by data processing on the fixed
   cap on complete site values. Capping readings
   per site and per reset yields the same three
   resource lower terms as in the same-reset
   proposition, each multiplied by
   :math:`(\Delta^2/g)^2`. If
   :math:`g>F(s_0)/2` this factor is bounded, and
   the zero-residual submodel suffices.

For a residual uncorrelated with the shape, the variance
threshold is :math:`\eta\Delta^2`. With unrestricted
negative correlation it is :math:`\eta\Delta^2/4`.
The change concerns possible cancellation of the latent
signal by the mode switch, even with infinitely many
repetitions.

A third measurement mode that probes the residual
-------------------------------------------------

Suppose a single reset permits three readings, each with its
own independent centered reading error. Their common site
and reset offsets are the same. The target mode has
latent response :math:`\mu+hZ+U`, the baseline reference
has known latent response, and a second reference has known
latent baseline plus :math:`\alpha U` for a known real
sensitivity :math:`\alpha`. The two known baselines can
be subtracted. The residual from the mode switch can be
correlated with the target shape.

.. prf:proposition:: Width cost under a weak residual calibration
   :label: prop-third-mode-residual-width

   Assume :math:`0<\eta<1`, :math:`L\ge3`,
   :math:`T\ge\eta\Delta^2`, and allow unrestricted
   correlation between the shape and residual as in the
   preceding theorem with :math:`\rho=1`. Impose a
   per-site reset cap :math:`R\ge2` and a per-reset total
   reading cap :math:`K\ge3`. For :math:`\alpha\ne0` let
   :math:`\beta=\min(1,|\alpha|)`. The minimax hard cost
   is the same order as the same-reset reference cost in
   :prf:ref:`prop-same-reset-reference-width` with
   :math:`\Delta` replaced by :math:`\beta\Delta`.
   The constants are uniform over nonzero sensitivities.
   If :math:`\alpha=0`, the null and width alternatives
   have overlapping observation laws.

.. prf:proof::

   In a same-reset triple let :math:`Y_T,Y_0,Y_\alpha`
   be the adjusted target, baseline and residual
   calibration readings. The contrast

   .. math::

      Y_T-\alpha^{-1}Y_\alpha+(\alpha^{-1}-1)Y_0

   has mean :math:`\mu+hZ` conditional on its latent
   site, with independent centered reading noise of
   variance at most a constant times :math:`\beta^{-2}`.
   The common offsets and residual cancel pointwise.
   Disjoint triples yield conditionally independent
   contrasts even inside one reset. Form the split-batch
   products from the same-reset proposition with
   :math:`\lfloor K/3\rfloor` available triple readings
   per reset and design point
   :math:`(\beta\Delta)^{-2}`. Here
   :math:`\lfloor K/3\rfloor` is within a constant
   factor of :math:`K` for all :math:`K\ge3`. The block
   mean separation is still of order :math:`\Delta^2`,
   and the product standard deviation at width
   :math:`h` is bounded by a constant times
   :math:`h^2+\beta^{-2}/m` for :math:`m` triples per
   site. This gives the asserted upper costs.

   For the lower bound with :math:`|\alpha|\le1`, use the
   symmetric shape with mass :math:`\eta` at the two
   outer points :math:`\{-1,1\}` and its remaining mass
   at zero. Set :math:`h=\Delta` and choose
   :math:`U=-hZ`. The covariance and variance restrictions
   hold by the stated assumptions. Set both other offsets
   to zero, use independent Gaussian reading noise, and
   compare to a point null with zero residual. Then the
   target and baseline give independent readings without
   signal. The calibrated channel alone sees the shape
   with effective width :math:`|\alpha|\Delta`. In
   particular all three laws agree at :math:`\alpha=0`.
   For :math:`|\alpha|>1` set :math:`U=0` and use the
   same shape, leaving only the target mode informative.

   These lower experiments are the capped-repeat
   experiment with a centered three-valued site label.
   For a bounded centered label, the one-reading
   chi-squared bound and the posterior-mean increment
   bound used in
   :prf:ref:`thm-mode-switch-offset-boundary`
   apply directly, with the effective width in place of
   :math:`h`. Thus the transcript entropy has the same
   order upper bound as for the two-sign case with
   :math:`RK` informative readings per site. Since the
   latent label has an atom at zero, on the event that
   all potential sites have zero labels the alternative
   transcript agrees with the zero-residual null.
   This event, of probability :math:`(1-\eta)^S` for
   a cap of :math:`S` sites, supplies the site lower
   bound. The number of resets is at least the number
   of sites and at least the raw reading count divided
   by :math:`K`, giving the reset-charge bound as
   before.

A calibrated reference that observes the full residual
(:math:`|\alpha|=1`) recovers the original repeat order.
For weaker sensitivities the effective width in the
budget is :math:`|\alpha|\Delta`, although the fitted
contrast itself has the original width and larger
measurement noise.

Using a weak calibration without fully differencing it
------------------------------------------------------

Below the mode-switch variance boundary the calibrated
channel can be useful even when a full inverse-sensitivity
correction is noisy. Let :math:`g=F(s_0)-T\ge0` and
:math:`\varepsilon=g/\Delta^2` as in
:prf:ref:`thm-mode-switch-offset-boundary`. Keep the
three same-reset modes and assume :math:`|\alpha|\le1`.
At the boundary take :math:`\alpha\ne0`. Define the
weak-per-site regime by :math:`RK\Delta^2\le1`.

.. prf:proposition:: Sharp adaptive cost of partial calibration
   :label: prop-partial-calibration-weak-sites

   In this regime the minimax cost over adaptive
   schedules is of order

   .. math::

      \frac{\Delta^{-4}\log(1/\delta)}{\varepsilon^2+\alpha^2}
         \left(\frac{c}{RK}+\frac{d}{RK^2}
                         +\frac{c_0}{R^2K^2}\right).

   The lower comparison permits sequential mode and site
   selection subject to the caps and a hard cost bound. The constants are uniform as
   :math:`\varepsilon` and :math:`\alpha` approach zero.
   The matched upper schedule uses fixed same-reset triples
   when the calibrated contrast is selected.

.. prf:proof::

   For the upper bound consider two contrasts extracted
   from independent triples:

   .. math::

      A=Y_T-Y_0,\qquad
      D=\alpha(Y_T-Y_0)-(Y_\alpha-Y_0).

   The conditional site means are :math:`\mu+hZ+U`
   and :math:`\alpha(\mu+hZ)`, respectively. The second
   combination cancels the residual without dividing by
   the sensitivity. Difference across two sites to cancel
   common centers, estimating the two differences using
   disjoint batches, then multiply. The expected product
   is twice the covariance of the conditional means.
   Under the null it is zero. Below or at the variance
   boundary :math:`\rho\sqrt T\le s_0/2`. With
   :math:`s=h\sqrt{\operatorname{Var}(Z)}`, the
   alternative expectation has sign :math:`\alpha`
   and magnitude at least
   :math:`2|\alpha|(s^2-\rho s\sqrt T)`, at least
   :math:`|\alpha|\eta h^2`.
   Its variance for :math:`m` triples per site is
   bounded by a constant times
   :math:`(h^2+1/m)(\alpha^2 h^2+1/m)`, using bounded
   site values and independent reading errors.
   At the null the bound uses :math:`\Delta^2+1/m`
   and :math:`1/m` in the two factors. The
   relative-to-mean bound for the alternative is largest
   at :math:`h=\Delta`, so
   :math:`m\asymp RK` and :math:`RK\Delta^2\le1`
   give block order
   :math:`1/(\alpha^2 m^2\Delta^4)` with the usual
   confidence factor. Use the better of this test and
   the variance-margin test that ignores calibration,
   whose block order replaces :math:`\alpha^2` by
   :math:`\varepsilon^2`. At the boundary only the
   calibrated test is needed. Full caps cost, up to
   constants, :math:`c RK+dR+c_0` per site.

   For the lower bound near the boundary choose the
   occupied conditional site law and its null counterpart
   as in :prf:ref:`thm-mode-switch-offset-boundary`.
   Couple the occupied laws by using the same signs.
   Their target conditional responses then agree, while
   the calibration shifts differ by at most
   :math:`C|\alpha|\Delta`. The occupied prior weights
   differ by order :math:`\varepsilon` and stay bounded
   away from zero and one. Use independent Gaussian
   reading errors and zero common offsets. Normalize
   the reading variance to one. The hidden site label
   is a finite sign-and-occupancy label, with symmetric
   prior and mode means odd under simultaneous sign reversal.
   Each mean has magnitude at most :math:`C\Delta`,
   and the calibration means are individually bounded by
   :math:`C|\alpha|\Delta`.

   At a realized history at site :math:`i`, write
   :math:`S_T,S_C` for the sums of the site's standardized
   target and calibration readings, and :math:`n_i` for its
   reading count so far. Conditional posterior weights
   multiply the prior by the Gaussian likelihood
   :math:`\exp(a_T S_T+a_C S_C-(a_T^2 n_T+a_C^2 n_C)/2)`,
   where :math:`a_T,a_C` are the mode means given the label
   and :math:`n_T,n_C` the mode counts. Holding the history
   fixed, compare the hypotheses in two changes, first the
   prior occupancy and then the calibration loadings.
   A change of occupancy by order :math:`\varepsilon`
   changes the posterior occupancy by at most
   :math:`C\varepsilon` and leaves the conditional occupied
   label law fixed. Under any of the occupied posteriors
   the expectation of a bounded odd function of the label
   is at most a constant times
   :math:`\Delta(|S_T|+|S_C|)` times its bound in absolute
   value. To see this, turn on the linear likelihood tilt
   from zero, at which the posterior with only the even
   quadratic term is symmetric. The derivative of the
   expectation is a covariance with the bounded tilt.

   Changing the calibration loadings perturbs the log
   likelihood weights at most
   :math:`C|\alpha|\Delta(|S_C|+\Delta n_i)` and
   changes the posterior probabilities by at most a
   constant times that quantity in total variation.
   This follows by differentiating the normalized weights
   along the segment between the two log likelihoods.
   A direct change of the predictive mode mean as a
   function of the label is itself odd and bounded by
   :math:`C|\alpha|\Delta`. Combining the two changes
   with the odd-function bound gives a difference of
   conditional predictive means of size at most

   .. math::

      C(\varepsilon+|\alpha|)\Delta^2
                   (|S_T|+|S_C|+\Delta n_i).

   To bound the rest of the predictive densities,
   expand the one-reading Gaussian likelihood ratio
   :math:`e^{ay-a^2/2}=1+ay+R_a(y)`. In the square
   norm with weight
   :math:`e^{C\Delta |y|}\phi(y)`, for standard normal
   density :math:`\phi`, the remainder is
   :math:`O(a^2)` and its derivative in :math:`a` is
   :math:`O(|a|)` uniformly for :math:`|a|\le C\Delta`.
   This is the Gaussian Taylor bound with uniformly
   bounded second derivatives in that norm. The
   change in posterior weights times the remainder and
   the direct change in the remainder are therefore
   bounded in that norm by
   :math:`C(\varepsilon+|\alpha|)\Delta^2
   (1+|S_T|+|S_C|+\Delta n_i)`. A Gaussian mixture
   with shifts bounded by :math:`C\Delta` dominates
   :math:`\phi(y)\exp(-C\Delta|y|-C^2\Delta^2/2)`.
   Together with the predictive mean bound this gives
   conditional relative entropy at most

   .. math::

      C(\varepsilon^2+\alpha^2)\Delta^4
               (1+|S_T|^2+|S_C|^2+\Delta^2 n_i^2).

   It remains to sum the realized histories without
   assuming a fixed schedule. Under the alternative,
   subtract conditional means from the sums of target
   and calibration observations. The resulting site and
   mode sums are martingales with conditional increment
   variances bounded by a constant per observation.
   Doob's square inequality bounds the sum of expected
   squared maxima of those martingales by order
   :math:`\mathbb E N`, where :math:`N` is the total
   reading count. The corresponding drift at a site is
   bounded by :math:`C\Delta` times its final reading
   count. Writing :math:`M=RK`, the sum of its squared
   bounds over sites is at most
   :math:`C\Delta^2M\mathbb E N`. Each site's maximum
   contributes at most :math:`M` times to the
   conditional entropy sum. Also the summed
   :math:`\Delta^2 n_i^2` terms are at most
   :math:`\Delta^2M^2\mathbb E N`.
   Since :math:`M\Delta^2\le1`, the transcript divergence
   is therefore at most
   :math:`C(\varepsilon^2+\alpha^2)\Delta^4 M\mathbb E N`.
   A hard cost bounds the raw count, the raw count is
   at most :math:`K` times the reset count, and it is
   at most :math:`M` times the site count. The binary
   testing bound gives the three resource lower terms.
   Away from the boundary where
   :math:`g>F(s_0)/2`, the factor
   :math:`(\varepsilon^2+\alpha^2)^{-1}` stays bounded
   at fixed shape floor and the zero-residual lower
   submodel suffices.

At a variance boundary, this result charges an
:math:`|\alpha|^{-2}` factor in the weak-per-site regime.
Fully correcting every site contrast first would give an
:math:`|\alpha|^{-4}` factor in the same binding regime.
The improvement comes from estimating a covariance between
a well-observed target contrast and the weak calibration.

Deeper repeats with partial calibration
---------------------------------------

Let :math:`\mathcal C(b)` denote the same-reset budget of
:prf:ref:`prop-same-reset-reference-width` evaluated
at width :math:`b`, including the confidence factor.
Define division by zero in a cost upper comparison as
infinite. In particular
:math:`\mathcal C(0)=\infty`.

.. prf:proposition:: Sharp calibration cost with deeper per-site caps
   :label: prop-partial-calibration-deep-sites

   In the model of :prf:ref:`prop-partial-calibration-weak-sites`,
   now suppose :math:`RK\Delta^2\ge1`. The minimax cost,
   including adaptive site and mode decisions, has order

   .. math::

      \log(1/\delta)\min\left\{
       \varepsilon^{-2}\max(A/\Delta^2,B),
       \max(A/(\alpha^2\Delta^2),B)\right\},

   where :math:`A=c+d/K+c_0/(RK)` and :math:`B=c_0+d`.
   The calibrated branch can use full correction or a
   cross-covariance depending on its effective width.

.. prf:proof::

   The variance-margin test gives the first cost term by
   :prf:ref:`thm-mode-switch-offset-boundary`.
   The calibrated upper bound is given below.

   For a lower bound near the boundary use the same
   occupancy-and-loading construction as in
   :prf:ref:`prop-partial-calibration-weak-sites`.
   Write :math:`P` for its alternative transcript law,
   :math:`Q` for its null transcript law, and
   :math:`Q_*` for the intermediate transcript with
   the alternative occupancy and the null loadings.
   This intermediate law is used only in the divergence
   comparison. For any given sequential policy the
   variational entropy inequality applied to
   :math:`\log(dQ_*/dQ)` gives

   .. math::

      D(P\|Q)\le 2 D(P\|Q_*) + D_2(Q_*\|Q),

   where :math:`D_2` is order-two Rényi divergence.
   Indeed :math:`\mathbb E_{Q_*}(dQ_*/dQ)`
   equals :math:`\exp(D_2(Q_*\|Q))`.

   The first term changes only the calibration
   loading. Reveal the complete preassigned site labels
   for both laws, which have the same distribution.
   Given the labels the Gaussian shift changes by at
   most :math:`C|\alpha|\Delta` in a calibration
   reading and zero in other modes. The sequential
   chain rule therefore gives
   :math:`D(P\|Q_*)\le C\alpha^2\Delta^2 N`
   under a hard cap of :math:`N` raw readings.

   The second term changes only occupancy. With a
   hard cap of :math:`S` sites, data processing on
   their preassigned labels gives
   :math:`D_2(Q_*\|Q)\le C\varepsilon^2 S`.
   Alternatively, condition on the preceding history.
   The occupied predictive mixture is shared,
   with all Gaussian shifts having size at most
   :math:`C\Delta`. Its chi-squared divergence to the
   unoccupied Gaussian is :math:`O(\Delta^2)`
   by expanding the Gaussian product kernel for
   bounded shifts. Multiplying by the squared change
   in posterior occupancy and using the null's
   unoccupied weight in the denominator bounds
   conditional chi-squared divergence by
   :math:`C\varepsilon^2\Delta^2`. Here the odds
   comparison bounds the occupancy change by
   :math:`C\varepsilon a_0(1-a_0)` with null posterior
   occupancy :math:`a_0`. Iterating the resulting
   conditional second-moment bound on likelihood
   ratios over at most :math:`N` readings gives
   :math:`D_2(Q_*\|Q)\le C\varepsilon^2\Delta^2 N`.
   Seed and action likelihoods cancel conditional on
   the adaptive history in these comparisons.

   Put :math:`M=RK`,
   :math:`A=c+d/K+c_0/M` and :math:`B=c_0+d`.
   Hard cost :math:`C` implies
   :math:`N\le C/A` and, when :math:`B>0`,
   :math:`S\le C/B`. This uses at least
   :math:`N/K` resets, :math:`N/M` sites, and at
   least one reset per site. The two divergence bounds
   therefore imply

   .. math::

      D(P\|Q)\le C' C
      \left[
          \frac{\alpha^2\Delta^2}{A}
          +\varepsilon^2
                \min\left(\frac{\Delta^2}{A},\frac1B\right)
      \right],

   interpreting :math:`1/B=\infty` when :math:`B=0`.
   There is also a cost lower bound of order
   :math:`B\log(1/\delta)` from the alternative
   event that all potential sites are unoccupied,
   on which observations have the zero-residual point
   null law. Combining the lower bounds gives order

   .. math::

      \log(1/\delta)
      \min\left\{
          \varepsilon^{-2}\max(A/\Delta^2,B),
          \max(A/(\alpha^2\Delta^2),B)
      \right\}.

   To verify the combination, the reciprocal of the
   sum of the two information coefficients is within
   a factor two of the smaller reciprocal, and the
   occupancy reciprocal is at least :math:`B` since
   :math:`\varepsilon\le1`. The site lower bound then
   enters only the other branch of the minimum. Away from
   the boundary where :math:`g>F(s_0)/2`, the same lower
   order follows from the zero-residual submodel because
   :math:`\varepsilon` stays bounded away from zero.

   For :math:`M\Delta^2\ge1`,
   :math:`\mathcal C(\Delta)/\log(1/\delta)
   \asymp\max(A/\Delta^2,B)`. For the calibrated width
   :math:`|\alpha|\Delta`, if
   :math:`M\alpha^2\Delta^2\ge1` its cost is order
   :math:`\max(A/(\alpha^2\Delta^2),B)` times the
   confidence factor. If
   :math:`M\alpha^2\Delta^2<1`, the fully corrected
   same-reset budget is instead of fourth-power order
   in that width.

In the latter case, the divergence proof above gives only
the lower expression with
:math:`\max(A/(\alpha^2\Delta^2),B)`, which can be smaller
than the fully corrected cost. The partial covariance test
fills this regime. With :math:`M\Delta^2\ge1` and
:math:`M\alpha^2\Delta^2<1`, use :math:`m\asymp M`
triples at each site. The two variance factors in
:prf:ref:`prop-partial-calibration-weak-sites`
give order :math:`1/(M\alpha^2\Delta^2)` blocks up
to the confidence factor, and a raw count of order
:math:`1/(\alpha^2\Delta^2)`. The cost equals the lower
expression in this range. Thus for the calibrated branch
one uses full correction when its effective width is
nonbinding and the cross-covariance otherwise.

A matched-budget calibration example
------------------------------------

Take :math:`\eta=1/2`, :math:`h=2/5`, :math:`\rho=1`,
:math:`U=-hZ/2`, and a shape with mass :math:`\eta` at
:math:`\{-1,1\}` and the rest at zero. The residual variance
is exactly the cancellation boundary. Compare to a null
residual with the law of :math:`hZ/2`. Then the target-only
latent response has the same law under both hypotheses.
Use sensitivity :math:`\alpha=1/10` and independent Gaussian
reading variance :math:`v=1/10`. Two disjoint triples per
site and two sites per block cost 12 readings for either
the partial product or the fully corrected product.

Let :math:`v_A=2v` and
:math:`v_D=v(\alpha^2+1+(1-\alpha)^2)` be the
single-triple error variances. Write :math:`T=\eta h^2/4`.
For the partial product, the exact null block variance is
:math:`4v_D(v_A+T)`, and the alternative mean is
:math:`\alpha\eta h^2`. For the full correction, use
the product of the two :math:`D` differences without
rescaling by :math:`\alpha^{-2}`, which leaves its
standardized shift unchanged. Its null variance is
:math:`4v_D^2` and the alternative mean is
:math:`2\alpha^2\eta h^2`.
Thus the ratio of block counts for unit squared
standardized shift, full over partial, is
:math:`v_D/(4\alpha^2(v_A+T))=455/22`.

Using the same 16,000 blocks per decision and a normal
reference threshold at nominal 5 percent, the two tests
give the following counts out of 256 decisions in each
condition. This experiment uses the exact null variances
above. The normal threshold is an empirical comparison
rather than the finite error guarantee in the theorem.

.. list-table::
   :header-rows: 1

   * - Condition
     - Partial rejection count
     - Full rejection count
   * - Point null
     - 13
     - 11
   * - Width alternative
     - 209
     - 47

Run :code:`python -m tools.risk_research.projected_width_calibration_demo`
with NumPy installed. It uses seed 618012 and preserves the
correlation between the two scores from the same raw triples.

Computing the integer reset schedule
------------------------------------

Several fixed-batch cost bounds reduce to minimizing

.. math::

   G(m,k)=[c_0+m(d+ck)]
          \left(\lambda+\frac{\tau^2+\sigma^2/k}{m}\right)^2,
   \qquad 2\le m\le R,\quad 1\le k\le K.

Use :math:`\lambda=\Delta^2` for independent resets without
persistent variance, or :math:`\lambda=a^2` for the reference-site
protocol with fixed positive persistent variance. In both
cases the sample cost order multiplies this proxy by
:math:`\Delta^{-4}\log(1/\delta)`. In the persistent-margin
model with :math:`g>0`, the same first proxy is multiplied
by :math:`g^{-2}\log(1/\delta)`. These are order comparisons.
The proxy itself is not a calibrated finite-sample price.

At fixed :math:`k`, write :math:`G` as a constant times
:math:`(A+Bx)(1+a/x)^2` with
:math:`x=m,\ A=c_0,\ B=d+ck` and
:math:`a=(\tau^2+\sigma^2/k)/\lambda`.
At fixed :math:`m` use
:math:`x=k,\ A=c_0+md,\ B=mc` and
:math:`a=\sigma^2/(m\lambda+\tau^2)`. The derivative
has the sign of :math:`Bx^2-Bax-2Aa` for positive
:math:`x`. The objective decreases to its nonnegative
critical point then increases. For :math:`a=0` it
increases everywhere. Thus on the admissible integers,
only the two integers bracketing the clipped critical
point need comparison. Bisection uses rational arithmetic
to locate this bracket without a floating-point square
root. Enumerating the smaller cap and applying this
calculation over the other cap gives the exact integer
minimum, with order
:math:`\min(R-1,K)\log(1+\max(R,K))` rational comparisons.

For example, take caps of 12 resets and ten readings,
costs :math:`c_0=18,\ d=3,\ c=1`, and variances
:math:`\tau^2=1,\ \sigma^2=9,\ \lambda=1/4`. The optimum is 12 resets with six readings each and
proxy :math:`847/32`. With the same costs and variances
at :math:`\lambda=1`, the optimum uses five resets of
five readings each. Reproduce these comparisons with
the exact optimizer.

.. code-block:: console

   $ python -m tools.risk_research.projected_width_reset_schedule \
       --reset-cap 12 --reading-cap 10 --baseline-variance 1/4 \
       --offset-variance 1 --reading-variance 9 --site-cost 18 --reset-cost 3
   resets_per_site=12 readings_per_reset=6 cost_proxy=847/32
