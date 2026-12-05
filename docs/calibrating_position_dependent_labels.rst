Calibrating position-dependent chart labels
===========================================

Suppose the label accuracy along the chart is known up to a
scale :math:`\gamma(u)=\theta u^\kappa`, where :math:`\kappa>0`
is known and :math:`\theta` belongs to a fixed nondegenerate
interval :math:`[\theta_-,\theta_+]\subset(0,1)`. Use the
binary branch and chart model in
:doc:`position_dependent_chart_labels`. For one-label
validation the scale is a nuisance parameter. Reference
labels from trusted chart sites identify it. With independent
repeat labels the scale can also be learned from unlabeled
sites, and support detection can use only its lower bound.

Calibration with one proxy label per site
-----------------------------------------

A reference observation gives the true chart label and one
independent proxy label from the same channel at a specified
coordinate. The reference disagreement probability is
:math:`(1-\theta u^\kappa)/2`. A validation observation gives
the observed branch and proxy but hides the true chart.

.. prf:theorem:: Sharp reference cost for an unknown label scale
   :label: thm-position-dependent-reference-calibration

   At fixed type-I and type-II error probabilities below a
   half, testing omission :math:`0` against at least
   :math:`\varepsilon` requires order :math:`\varepsilon^{-2}`
   reference observations as :math:`\varepsilon\downarrow0`,
   uniformly over the stated scale interval. This is required
   even if more validation observations are available and the
   experiment can choose the observation positions. This
   number of independent references at :math:`u=1` is
   sufficient to preserve the validation site orders of
   :doc:`position_dependent_chart_labels` for passive and
   chosen positions.

.. prf:proof::

   For the reference lower bound, take an interior scale
   :math:`\theta_1` and an alternative with omitted fractions
   :math:`\rho_0(u)=\rho_1(u)=\varepsilon` at every coordinate.
   Take the null scale :math:`\theta_0=\theta_1(1-2\varepsilon)`.
   For sufficiently small tolerance the null belongs to the
   interval. At every :math:`u`, the observable branch is
   uniform and independent of disagreement under both laws.
   Their disagreement probabilities are identical, since the
   signed disagreement mean under the alternative is
   :math:`\theta_1 u^\kappa(1-2\varepsilon)`.
   A reference at any position has Bernoulli rates differing
   by at most :math:`\theta_1\varepsilon` and bounded away
   from zero and one. Its relative entropy is at most a
   constant times :math:`\varepsilon^2`. By the chain rule,
   the transcript relative entropy at a hard reference cap
   :math:`m` is at most order :math:`m\varepsilon^2`,
   including for adaptive choices of position and observation
   kind. This gives the lower bound. Fixing the same scale
   in both laws of the earlier validation lower bounds
   gives the separate validation cost requirement.

   For the upper bound, independent reference observations
   at :math:`u=1` estimate :math:`\theta` by the mean signed
   match. With a sufficiently large multiple of
   :math:`\varepsilon^{-2}` references, its error is at most
   :math:`c\varepsilon` with the needed fixed confidence,
   for any specified positive constant :math:`c`.
   Given a nonnegative weight :math:`w(u)` and sampled
   position measure :math:`q`, set

   .. math::

      D_w=\mathbb E_q[w(U)U^\kappa].

   Test using the average of :math:`w(U)(Y-1/2)` plus
   :math:`\widehat\theta D_w/2`. Conditional on the pilot,
   its mean differs from the known-scale target mean by
   at most :math:`c\varepsilon D_w/2`. The variance of
   its average is at most :math:`\mathbb E_q[w(U)^2]/N`.

   In the passive design, choose the least favorable
   :math:`\rho_*` with power :math:`2\kappa` and corresponding
   cutoff :math:`t` as in the earlier analysis. Set
   :math:`w(u)=u^\kappa\rho_*(u)` and
   :math:`V=\mathbb E_q[w^2]`. The known-scale alternative
   mean is at least :math:`\theta_- V`, while
   :math:`D_w\le t^{2\kappa}`. The mass relation gives

   .. math::

      V=t^{2\kappa}\left(\varepsilon-t+\frac{t}{2\kappa+1}\right)
        \ge\frac{t^{2\kappa}\varepsilon}{2\kappa+1}.

   Thus the calibration shift is a small fixed fraction of
   the separation when :math:`c` is small enough. The
   previous test order :math:`1/V` suffices.

   In the chosen-position design, use the cutoff for power
   :math:`\kappa`, and the sampling density proportional to
   :math:`u^{-\kappa}` on :math:`[t,1]`. Let
   :math:`a=t^\kappa`, :math:`w(u)=a` and :math:`V=a^2`.
   The known-scale alternative mean is at least
   :math:`\theta_- V` as before. For
   :math:`A=\int_t^1 u^{-\kappa}\,du`, we have
   :math:`D_w=a(1-t)/A` and :math:`aA=\varepsilon-t`.
   For small :math:`\varepsilon` this last difference is
   at least a constant times :math:`\varepsilon`. Indeed,
   integrating on :math:`[t,2t]` gives
   :math:`aA\ge2^{-\kappa}t` when :math:`t\le1/2`.
   Hence the calibration shift is again at most a small
   fixed fraction of the separation. With
   :math:`N` of order :math:`a^{-2}`, a threshold a fixed
   fraction of :math:`\theta_- V` succeeds by Chebyshev's
   inequality and the pilot confidence bound.

Independent repeats without trusted chart labels
------------------------------------------------

At a fixed coordinate :math:`u` on a site, let :math:`Z_1,Z_2`
be two independent signed matches between the proxy and the
observed branch. Conditional on the true chart and position,
each mean is :math:`\gamma(u)` at a retained site or
:math:`-\gamma(u)` at an omitted site. Their product has
conditional mean :math:`\theta^2 u^{2\kappa}` in either
case. So a pilot can estimate :math:`\theta^2` with pairs at
:math:`u=1`, or with independent sites restricted to
:math:`u\ge1/2` and products divided by :math:`u^{2\kappa}`.
The latter weights are bounded. Concentration for bounded
independent variables gives a fixed-factor lower bound on
:math:`\theta` with high confidence when the pilot has size
of order :math:`\theta^{-4}` times the logarithm of the
inverse pilot failure probability. The bound is for the
specified profile and independent proxy labels.

In the stated bounded scale interval, the adaptive repeat
upper bound of :doc:`position_dependent_repeat_labels`
already holds without that pilot. At each position, set the
log-likelihood increments and drift parameters at
:math:`\gamma_-(u)=\theta_-u^\kappa`. A retained site's
probability of a positive increment is no larger than the
boundary probability at :math:`\gamma_-(u)`. An omitted
site's probability is no smaller than the other boundary
probability. Consequently the likelihood-ratio
supermartingales still give the respective wrong-boundary
probabilities. The magnitude of the retained negative drift
is at least the nominal drift, and the omitted-site positive
drift is at least the nominal drift. The stopping time and
cap bounds use those nominal quantities, giving the same
orders uniformly. The matching lower bound holds already
at one fixed scale. A pilot lower bound can also be used by
conditioning on its coverage event and charging its cost.

Identifiability with an unknown accuracy profile
------------------------------------------------

The paired-label identity also gives an exact identification
statement without a power-law profile. Let
:math:`m(u)=\mathbb E[Z_1\mid U=u]` and
:math:`s(u)=\mathbb E[Z_1Z_2\mid U=u]` under the binary
model with unknown measurable nonnegative accuracy
:math:`\gamma(u)`. Then almost everywhere under the sampled
coordinate measure,

.. math::

   s(u)=\gamma(u)^2,\qquad
   m(u)=\gamma(u)(1-2\rho(u)).

On :math:`\{s>0\}`, the pair law identifies the local
omitted fraction as :math:`(1-m/\sqrt{s})/2`. On
:math:`\{s=0\}`, the proxy is completely random. The
observed branch distribution still determines the difference
:math:`d(u)=\rho_0(u)-\rho_1(u)=2\Pr(X=1\mid U=u)-1`.
The admissible average omitted fraction there ranges from
:math:`|d(u)|/2` to :math:`1-|d(u)|/2` by the bounds on the
two omitted fractions. Both limits give the observed law.
Integrating these pointwise endpoints over the sampled
coordinate measure gives the exact possible interval for
its total omitted mass, adding the identified contribution
from :math:`\{s>0\}`. Symmetric omissions give the widest
interval, of length equal to the mass of :math:`\{s=0\}`.
Nonnegative proxy accuracy fixes which sign is the retained
direction. Without it, swapping the true labels and changing
the accuracy sign can leave the same observed law.

Replaying both calibration routes
---------------------------------

.. code-block:: console

   python -m tools.risk_research.calibrating_position_dependent_labels_demo

The script checks an exact rational alias with single labels and
shows that the corresponding pair-product means differ. In the
seeded experiment, the true label scale is 0.56 and its square is
0.3136. Each trial uses 13,970 validation sites, 9,000 references
for the single-label test, and an independent set of 2,048 ordinary
repeat sites for the pair estimate. Positions for repeat calibration
are restricted to :math:`u\ge1/2`.

The calibrated test rejected 9 of 192 null trials and 190 of 192
trials at omission 0.08. The mean reference-scale estimates were
0.55980 and 0.55977. The mean squared-scale estimates using pairs
were 0.31279 and 0.31034. The two sets of estimates concern the
scale of the proxy, irrespective of the omitted fraction in the
specified fixture.
