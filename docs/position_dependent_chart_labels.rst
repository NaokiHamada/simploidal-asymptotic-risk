Support validation with position-dependent chart labels
=======================================================

A proxy label can be reliable along most of a chart and much
less reliable near an intersection. This changes both the
identifiability question and the finite-sample cost of
validating the retained support. Consider a known conditional
label channel :math:`M(x)`, with column :math:`i` giving the
proxy probabilities at exact coordinate :math:`x` on chart
:math:`i`. The channel may depend on the coordinate, as in
work on `instance-dependent label noise`_. The functional
below uses the known chart masses and fixed retained sets of
:doc:`noisy_chart_labels`.

.. prf:proposition:: Identifiability with a coordinate-dependent channel
   :label: prop-dependent-chart-label-identifiability

   Let :math:`M(x)` be measurable, and allow arbitrary
   conditional chart distributions on the coordinate space.
   The weighted omitted mass with coefficients
   :math:`v_i(x)=\alpha_i\boldsymbol 1\{x\notin S_i\}/q_i`
   is identified by the observed joint law exactly when a
   single chart vector :math:`b` exists such that

   .. math::

      v(x)-b\in\operatorname{row}(M(x))\qquad\text{for every }x.

.. prf:proof::

   Compare two sets of joint chart measures giving the same
   observed law. Dominate all their component measures by the
   sum of the two total coordinate measures, and write
   :math:`z(x)` for the difference between their density vectors.
   Equality of the observed labeled measures gives
   :math:`M(x)z(x)=0` almost everywhere. The row-space
   condition then gives :math:`v(x)^\top z(x)=b^\top z(x)`.
   The integral vanishes because the original chart masses
   agree. This proves identification without requiring a
   uniformly bounded inverse of the channel.

   For the converse, each pair :math:`x,z` with
   :math:`z\in\ker M(x)` imposes the linear equation
   :math:`b^\top z=v(x)^\top z`. If no common vector solves
   these equations, some finite linear combination of their
   left sides vanishes and the same combination of the right
   sides is nonzero. To see this, consider the span of the
   kernel vectors. If every finite linear dependence were
   preserved by the right sides, they would define a linear
   functional on that span and hence a common vector on the
   finite-dimensional chart space. Group the inconsistent
   combination by coordinate to obtain finitely many vectors
   :math:`z_x\in\ker M(x)` with :math:`\sum_xz_x=0` and
   :math:`\sum_x v(x)^\top z_x\ne0`. Put positive mass at
   all those coordinates on every chart, with prescribed
   chart totals. Perturb the joint masses by small multiples
   of the :math:`z_x`. The two laws have identical observable
   measures and chart totals but different omitted mass.

With a constant channel, using :math:`b=v(x_0)` gives exactly
the row-space condition in :doc:`noisy_chart_labels`. For a varying
channel, even if the row-space condition holds, a statistical
certificate based on direct inversion requires control on the
size of the inverse weights. A binary example quantifies the
consequence of vanishing label information near one coordinate.

Sharp site budget near an ambiguous coordinate
----------------------------------------------

Extend the two-chart example by including an independent uniform
longitudinal coordinate :math:`U` on :math:`[0,1]` at each site.
At each :math:`U=u`, the exact observed coordinate also identifies
one of the two branch positions, coding it as :math:`X\in\{0,1\}`.
At a retained site this position agrees with its true chart; an
omitted site takes the opposite branch position. The point
:math:`u=0` has measure zero. The proxy has symmetric error
:math:`(1-\gamma(u))/2`, where
:math:`\gamma(u)=u^\kappa/2` for fixed :math:`\kappa>0`.
Use one independent proxy at each site, know the channel, and
observe the longitudinal coordinate and branch position exactly.

Let :math:`\rho_i(u)` be the omitted fraction at position
:math:`u` in chart :math:`i` and write
:math:`\rho(u)=(\rho_0(u)+\rho_1(u))/2`. The alternative
permits any measurable omitted fractions in :math:`[0,1]`
with :math:`\int_0^1\rho(u)\,du\ge\varepsilon`. Conditional
on :math:`U=u`, the observed disagreement indicator :math:`Y`
is Bernoulli with mean :math:`p_0(u)+\gamma(u)\rho(u)`, where
:math:`p_0(u)=(1-\gamma(u))/2` under the null.

.. prf:theorem:: Site budget with vanishing label accuracy
   :label: thm-chart-label-accuracy-vanishing

   At fixed type-I and type-II error bounds below one half,
   the minimum number of sites as :math:`\varepsilon\downarrow0`
   has order

   .. math::

      \begin{cases}
         \varepsilon^{-2}, & 0<\kappa<1/2,\\
         \varepsilon^{-2}\log(1/\varepsilon), & \kappa=1/2,\\
         \varepsilon^{-(2\kappa+1)}, & \kappa>1/2.
      \end{cases}

.. prf:proof::

   Put :math:`\rho_*(u)=\min\{1,(t/u)^{2\kappa}\}` with
   :math:`0<t<1` chosen so :math:`\int\rho_*=\varepsilon`.
   This uniquely specifies :math:`t`, by continuity and strict
   increase of the integral from zero to one. Define
   :math:`J=\int_0^1\gamma(u)^2\rho_*(u)^2\,du`.
   For any allowed omission, the inner product
   :math:`\int\gamma^2\rho_*\rho` is at least :math:`J`.
   Indeed, :math:`\gamma^2\rho_*` equals
   :math:`t^{2\kappa}/4` for :math:`u\ge t` and is smaller
   below :math:`t`, where :math:`\rho-\rho_*\le0`.
   Its inner product with :math:`\rho-\rho_*` is therefore
   at least :math:`(t^{2\kappa}/4)\int(\rho-\rho_*)\ge0`.

   Use the test statistic with one-site summand
   :math:`\gamma(U)\rho_*(U)(Y-p_0(U))`. Its mean is zero
   under the null and at least :math:`J` under every allowed
   alternative. Its variance is at most :math:`J` under both,
   because the centered Bernoulli factor about :math:`p_0`
   has absolute value at most one. Thresholding the sample
   mean at :math:`J/2` bounds both errors by order
   :math:`1/(NJ)` using Chebyshev's inequality.

   For a lower bound take symmetric omitted fractions
   :math:`\rho_0=\rho_1=\rho_*`. The observed branch label
   is uniform conditional on :math:`U`, and is independent
   of the disagreement given :math:`U` under both hypotheses.
   All disagreement probabilities are between one quarter and
   three quarters. The conditional Bernoulli relative entropy
   is at most a constant times :math:`\gamma(u)^2\rho_*(u)^2`
   by the chi-square bound. Integrating over :math:`u` gives
   one-site relative entropy at most order :math:`J`. The
   total-variation bound by relative entropy needs
   :math:`N` of order at least :math:`1/J` for the stated
   errors.

   To evaluate this order, let
   :math:`A(t)=\int_t^1 u^{-2\kappa}\,du`. Then

   .. math::

      \varepsilon=t+t^{2\kappa}A(t),\qquad
      4J=\frac{t^{2\kappa+1}}{2\kappa+1}+t^{4\kappa}A(t).

   If :math:`2\kappa<1`, the integral tends to a positive
   constant, so :math:`\varepsilon\asymp t^{2\kappa}` and
   :math:`J\asymp\varepsilon^2`. If :math:`2\kappa=1`, the
   integral is :math:`\log(1/t)`, giving
   :math:`J\asymp\varepsilon^2/\log(1/\varepsilon)`.
   If :math:`2\kappa>1`, the integral is of order
   :math:`t^{1-2\kappa}`, yielding :math:`t\asymp\varepsilon`
   and :math:`J\asymp\varepsilon^{2\kappa+1}`.

The result describes the cost of an independent proxy whose
error worsens near an ambiguous coordinate. It still assumes
exact observed positions and a known error profile. Repeated
coordinate measurements with no extra proxy information cannot
improve the lower bound when their law can be simulated from
the exact coordinate alone.

Choosing the longitudinal positions
-----------------------------------

A position query asks for a fresh site at a supplied :math:`u`.
Its true chart is still drawn uniformly and is hidden.
Each query supplies the branch position and one independent
proxy label. The target omitted mass still integrates against
the original uniform coordinate measure. The query points
may be selected adaptively using earlier responses.

.. prf:theorem:: Optimal query design near an ambiguous coordinate
   :label: thm-chart-label-active-position-design

   If the experiment can choose positions, the minimax site
   budget at fixed error probabilities has order

   .. math::

      \begin{cases}
         \varepsilon^{-2}, & 0<\kappa<1,\\
         \varepsilon^{-2}\log^2(1/\varepsilon), & \kappa=1,\\
         \varepsilon^{-2\kappa}, & \kappa>1.
      \end{cases}

   A predetermined position density attains these orders
   against all allowable omissions. Response dependence does
   not improve the orders.

.. prf:proof::

   Choose :math:`0<t<1` to give mass :math:`\varepsilon`
   to :math:`\rho_*(u)=\min\{1,(t/u)^\kappa\}`, and put
   :math:`a=t^\kappa/2`. The symmetric alternative with
   these omitted fractions has :math:`\gamma(u)\rho_*(u)\le a`
   everywhere. Its one-site relative entropy, conditional
   on any selected coordinate, is at most a constant times
   :math:`a^2` by the same Bernoulli chi-square bound as
   before. The chain rule for any adaptive position rule
   bounds the total relative entropy by order :math:`Na^2`.
   Thus at least order :math:`a^{-2}` sites are needed.

   For the upper bound, choose independent positions with
   density :math:`q(u)\propto1/\gamma(u)` on :math:`[t,1]`,
   and zero elsewhere. This is a probability density because
   the cutoff is positive. On its support
   :math:`\gamma(u)\rho_*(u)=a`. For every feasible omission,

   .. math::

      \int_t^1 (\rho(u)-\rho_*(u))\,du\ge0,

   by the mass constraint and :math:`\rho_*=1` below the
   cutoff. Consequently the mean of
   :math:`a(Y-p_0(U))` under the alternative is at least
   :math:`a^2`, because :math:`q(u)\gamma(u)` is constant
   on the sampled interval. The mean under the null is zero
   and the variance is at most :math:`a^2` under both.
   Thresholding the sample mean at :math:`a^2/2` gives the
   upper bound of order :math:`a^{-2}`.

   The mass relation is
   :math:`\varepsilon=t+t^\kappa\int_t^1 u^{-\kappa}\,du`.
   For :math:`\kappa<1`, it gives
   :math:`t^\kappa\asymp\varepsilon`. For :math:`\kappa=1`,
   it gives :math:`t\asymp\varepsilon/\log(1/\varepsilon)`.
   For :math:`\kappa>1`, :math:`t\asymp\varepsilon`.
   Substitution gives the stated orders.

The predetermined design samples more densely just above the
cutoff. It spends no queries below the cutoff because the least
favorable omission already uses that entire interval. Varying
proxy accuracy along a chart can change the optimal positions
even when the total number of queries is held fixed.

Replaying the site-budget transition
------------------------------------

.. code-block:: console

   python -m tools.risk_research.position_dependent_chart_labels_demo

The script computes the hard omission distribution from its
mass constraint and independently checks the information
integral by quadrature. It reports the inverse information
normalized by the three rate formulas. For omission 0.00001,
these ratios are approximately 8.00, 5.47 and 24.00 for
:math:`\kappa=0.25,0.5,1`, respectively. The transition at
:math:`\kappa=0.5` includes the logarithmic correction. It also
checks the normalizer of the position-query density and prints
the active site-budget scales at :math:`\kappa=0.5,1,2`.

The script also simulates the weighted disagreement statistic
at omission 0.2 with 192 trials per hypothesis. At
:math:`\kappa=0.25,0.5,1` it uses 435, 1,028 and 6,230 sites,
respectively. The null rejection counts were 5, 8 and 16,
and the corresponding alternative rejection counts were
179, 176 and 183. The selected sample sizes equate the
information scale :math:`NJ` across the three experiments.

.. _instance-dependent label noise: https://doi.org/10.1007/s10994-018-5715-3
