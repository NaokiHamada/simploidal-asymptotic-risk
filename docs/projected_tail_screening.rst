Response screening with non-Gaussian latent tails
=================================================

The Gaussian angular gain in :doc:`projected_weak_direction_pilot`
depends on the availability of large latent responses. We isolate
that dependence when the latent variance is one and the reading
noise is standard isotropic Gaussian. At every fresh site draw an
independent scalar :math:`Z` of mean zero and variance one.
Its latent vector is :math:`Zu`, with unknown unit direction
:math:`u\in\mathbb R^d`. The repeat cap and total reading budget
are :math:`M` and :math:`N`, and :math:`H=\min(M,N)`.

For some :math:`\beta\in[1,2]` and supplied class constants
:math:`c_1,C_1,c_2,C_2,z_0>0`, assume both one-sided latent tails
satisfy for every :math:`z\ge z_0`

.. math::

   c_1 e^{-C_1 z^\beta}\le
   \Pr(Z>z),\ \Pr(Z<-z)\le C_2 e^{-c_2 z^\beta}

with the lower and upper bounds applying to each probability.
The risk constants below may depend on these values, including the
common onset :math:`z_0`.

.. prf:theorem:: Tail-dependent adaptive angular gain
   :label: thm-tail-dependent-screening

   For any such fixed latent law, the minimax squared projector
   risk of adaptive acquisition is of order

   .. math::

      \min\left\{1,\frac{d-1}
           {N[\log(1+H)]^{2/\beta}}\right\}.

   The upper bound holds with one acquisition policy across the
   class with common tail constants and onset. It does not require the
   latent law or :math:`\beta`. Predetermined acquisition has
   minimax order :math:`\min\{1,(d-1)/N\}`. If the latent
   amplitudes are uniformly bounded and the latent variance
   equals one, the predetermined rate also gives the adaptive
   minimax order.

.. prf:proof::

   For the adaptive lower bound, reveal the scalars of the
   first :math:`N` prospective sites before collecting any
   reads. Conditional on those scalars the mean difference
   for a read at site :math:`i` between two directions
   :math:`u,v` is :math:`Z_i(u-v)`. The transcript relative
   entropy is therefore at most order :math:`\|u-v\|^2`
   times the expected largest possible value of
   :math:`\sum_i m_i Z_i^2` under the reading budget and
   cap. With :math:`k_0=\lceil N/H\rceil`, the cost
   inequality from :prf:ref:`thm-gaussian-response-screening`
   bounds that sum by :math:`H` times the sum of the
   largest :math:`k_0` squares. The upper tail for the
   squares is at most order :math:`e^{-c x^{\beta/2}}` at
   threshold :math:`x`. Split the sum at
   :math:`x_0=C[\log(2N/k_0)]^{2/\beta}`. The part below
   contributes at most :math:`k_0 x_0` and the expectation
   above is at most
   :math:`C N\int_{x_0}^\infty e^{-c x^{\beta/2}}\,dx`.
   For :math:`\beta\in[1,2]` this integral is bounded
   by a constant times
   :math:`x_0 e^{-(c/2)x_0^{\beta/2}}`, so the upper part
   is of the same order with sufficiently large
   :math:`C` in :math:`x_0`. Use
   :math:`H k_0\le2N` and the angular packing argument.
   If :math:`Z` is bounded, the same argument bounds
   the information by order :math:`N\|u-v\|^2`.
   For predetermined schedules that bound also follows
   from :math:`\mathbb E[\sum_i m_i Z_i^2]=\sum_i m_i`,
   uniformly over independently randomized schedules.

   For a fixed-design upper bound take one read per
   site. Write the matrix of readings as
   :math:`Y=u z^\top+G`. The signal part of the
   empirical second moment after subtracting :math:`I`
   is :math:`(\|z\|^2/N)P_u`. Write
   :math:`q=\|z\|^2/N`. Finite fourth moment and the unit
   variance give a fixed probability of
   :math:`Z^2\ge1/2` by Paley--Zygmund. With probability
   at least :math:`1-e^{-cN}`, a fixed fraction of the
   sites have such a scalar and :math:`q\gtrsim1`.
   Conditional on :math:`z`, the crossed signal-noise
   term has expected squared operator norm of order
   at most :math:`dq/N`. The centered Gaussian
   covariance term has expected squared operator
   norm of order at most :math:`d/N+(d/N)^2`. Divide
   by the squared signal gap :math:`q^2` in the
   eigenvector bound and use the trivial risk bound
   on failure. This gives order :math:`d/N` when
   :math:`N\gtrsim d`. At smaller budgets the
   trivial bound has the desired order.

   For adaptive acquisition let :math:`\rho=d/N`.
   Use the Gram pilot and budget division of
   :prf:ref:`thm-gaussian-weak-direction-pilot` at
   nominal variance one, with its screening depth
   :math:`s=\lceil1+\rho\rceil`. The pilot feasibility
   conditions are :math:`H\gg1+\rho` and
   :math:`N/[(1+\rho)\log(e+N)]` larger than a fixed
   constant. If these fail, use the fixed-design
   estimator. The adaptive target gain in that case
   is bounded by a universal constant in risk units,
   except when :math:`H` itself is bounded, in which
   case fixed design already has the target order.
   Indeed if
   :math:`\rho/[\log(1+H)]^{2/\beta}` is sufficiently
   small and :math:`H` is large, the two pilot
   ratios become large since :math:`\rho` grows at
   most as a fixed power of :math:`\log(1+H)`.
   Bounded budgets can be covered by enlarging
   the risk constant.

   For the Gram pilot under the non-Gaussian law,
   replace the Gaussian norm bound on :math:`z`
   by the same lower bound from Paley--Zygmund and
   the binomial tail. No upper bound on :math:`\|z\|`
   is needed. Divide the crossed perturbation by
   the actual signal gap :math:`\|z\|^2`, giving
   the relative contribution at most order
   :math:`\|G^\top u\|/(\sqrt m\|z\|)`. The noise
   Gram term is unchanged. If :math:`b` is the
   leading right vector and :math:`Y` denotes the
   pilot means matrix, the overlap of the line
   through :math:`Yb` is bounded below by

   .. math::

      c\frac{\|z\|^2}{\|z\|^2+d/m}
      \ \gtrsim\ (1+\rho)^{-1}.

   The argument uses the relative norm bound and
   :math:`|z^\top b|\gtrsim\|z\|` as before.
   All the pilot failures have probability of order
   :math:`N^{-2}` or smaller.

   Write :math:`\alpha=e^\top u>0` on the good pilot
   event, choosing the sign of the representative as
   needed. If the representative sign changes the
   law of :math:`Z` is reflected and still obeys the
   same two-sided tail bounds. Dividing the observed
   screening projection of a site mean by
   :math:`\alpha` gives, for analysis, the score
   :math:`T=Z+\sigma E`, where :math:`E` is standard
   normal and the effective noise variance
   :math:`\sigma^2=1/(s\alpha^2)` is bounded above.
   The sign and the absolute-score ranking are
   unchanged by this unknown positive rescaling.

   We bound the conditional latent average at
   selected sites. At a fixed positive screening
   value :math:`T=t`, the posterior law reweights
   the law of :math:`Z` by

   .. math::

      \exp\bigl((tZ-Z^2/2)/\sigma^2\bigr).

   Its normalizing denominator exceeds
   :math:`\exp(c t^2/\sigma^2)` at sufficiently
   large :math:`t`. To see this, consider the
   interval :math:`[a t,Ka t]` with :math:`K` a large
   fixed constant and :math:`a>0` small. The lower
   bound at :math:`a t` and the upper bound at
   :math:`K a t` give this interval mass at least
   order :math:`\exp(-C(a t)^\beta)`. Set
   :math:`K a\le1`, so on the interval the exponent
   is at least :math:`a t^2/(2\sigma^2)`.
   Since :math:`(a t)^\beta\le(a t)^2` for
   :math:`at\ge1`, a sufficiently small :math:`a`
   gives the asserted bound, uniformly in the
   bounded range of :math:`\sigma^2`.

   Tilting the posterior by
   :math:`\exp(-tZ/\sigma^2)` leaves in the
   numerator only the integral of
   :math:`\exp(-Z^2/(2\sigma^2))`, which is at
   most one. Hence the expectation of this tilt
   is at most :math:`\exp(-c t^2/\sigma^2)`.
   The posterior laws are ordered by monotone
   likelihood ratio in :math:`T`, so for
   :math:`T\ge t` the same expectation of the
   decreasing tilt is no larger. For
   :math:`T\le-t` the identical bound applies
   with :math:`Z` replaced by :math:`-Z`.

   Let :math:`S,k,\ell` be the screening count,
   retained count and follow-up depth chosen
   as in the Gaussian Gram-pilot construction.
   In the resolved regime
   :math:`k\ell\gtrsim N`,
   :math:`S\gtrsim N/(1+\rho)` and
   :math:`\log(S/k)\asymp\log(1+H)`.
   Choose for analysis
   :math:`t=c_0[\log(S/k)]^{1/\beta}` with
   :math:`c_0` small. This threshold is not
   needed by the rank-based procedure.
   The probability of :math:`|T|\ge t` is at
   least a constant times :math:`e^{-C t^\beta}`
   since an independent Gaussian noise draw
   agrees in sign with the latent tail with
   probability one half. A binomial lower
   tail bound ensures that all retained
   magnitudes exceed :math:`t` except with
   probability at most :math:`e^{-c S^{3/4}}`,
   as in the Gaussian argument.

   Conditional on the scores, the retained
   sign-corrected latent scalars are independent.
   The exponential-moment inequality gives
   probability at most :math:`e^{-c k t^2/\sigma^2}`
   that their average is less than a fixed
   positive multiple of :math:`t`. With the
   fixed minimum number of retained sites
   chosen large enough, both error probabilities
   are at most order :math:`N^{-2}`:
   :math:`t^2\gtrsim\log(S/k)`,
   :math:`k\log(S/k)` is increasing on the
   relevant range, and
   :math:`S\gtrsim N/[\log(e+N)]^{2/\beta}`.
   The independent follow-up average has
   Gaussian noise covariance :math:`I/(k\ell)`.
   The normalization bound gives squared
   projector risk of order at most
   :math:`d/(k\ell t^2)+N^{-2}`, which has the
   asserted rate.

A two-sided lower tail matters for the improvement. An upper
tail condition by itself permits bounded responses, for which
repeated measurement cannot give any growing angular gain
over the fixed design in this model.
