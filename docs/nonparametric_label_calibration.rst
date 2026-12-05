Where to calibrate position-dependent proxy labels
==================================================

A reference site with a trusted true chart can measure proxy
accuracy. If that accuracy is an unknown function of position,
references far from an ambiguous coordinate do not calibrate
the test near it. A reference design matched to the validation
weights attains the sharp calibration budget without first
estimating the whole accuracy function.

Use the binary branch model of
:doc:`position_dependent_chart_labels`. In this section both
validation and reference sites supply one proxy label each.
Let :math:`\gamma(u)` be an unknown measurable function with
known bounds

.. math::

   b_-u^\kappa\le\gamma(u)\le b_+u^\kappa,
                       \qquad 0<b_-<b_+<1.

The exponent :math:`\kappa>0` is fixed. Independent reference
sites can be requested at chosen coordinates and supply the
true chart and a proxy from the same channel at that position.
Validation coordinates are either passive uniform draws or
chosen by the experimenter. The target omitted mass integrates
against the uniform coordinate measure in both cases.

.. prf:theorem:: Sharp reference budget for an unknown accuracy function
   :label: thm-nonparametric-label-reference-budget

   At fixed error probabilities below one half, the least
   order of reference queries needed for testing omitted mass
   at least :math:`\varepsilon` against zero is

   .. math::

      \begin{cases}
         \varepsilon^{-2}, & 0<\kappa<1,\\
         \varepsilon^{-2}\log^2(1/\varepsilon), & \kappa=1,\\
         \varepsilon^{-2\kappa}, & \kappa>1.
      \end{cases}

   The lower bound allows adaptive positions, adaptive choice
   between reference and validation observations, and arbitrary
   additional validation observations. The upper bound uses
   predetermined references while keeping the orders of
   validation sites from :doc:`position_dependent_chart_labels`
   for passive and chosen validation positions.

.. prf:proof::

   For the lower bound take a constant :math:`b` strictly
   between :math:`b_-` and :math:`b_+`, and a fixed
   :math:`0<r<1/2` small enough that :math:`b(1-2r)\ge b_-`.
   Under the alternative use accuracy :math:`\gamma_1(u)=bu^\kappa`
   and symmetric omitted fraction
   :math:`\rho(u)=\min\{r,r(t/u)^\kappa\}`, where :math:`t`
   makes its integral equal to :math:`\varepsilon`. Under the
   null use :math:`\gamma_0(u)=\gamma_1(u)(1-2\rho(u))`.
   Both profiles satisfy the known bounds. The full validation
   law at each position is unchanged by this substitution,
   because the branch is uniform and independent of the
   conditional disagreement. At any reference position,
   the two disagreement probabilities differ by at most
   :math:`brt^\kappa` and remain bounded away from zero and
   one. A hard cap of :math:`m` reference queries then gives
   adaptive transcript relative entropy at most order
   :math:`mt^{2\kappa}` by the chain rule. The mass equation

   .. math::

      \frac{\varepsilon}{r}=t+t^\kappa\int_t^1 u^{-\kappa}\,du

   yields the stated lower bound, as in the earlier analysis
   of chosen positions. The earlier known-channel validation
   lower bounds continue to hold by fixing the same profile
   in both hypotheses, when reference observations carry no
   difference.

   For the upper bound take a validation position density
   :math:`q` and a nonnegative weight function :math:`w`
   from the earlier known-channel test. Put
   :math:`A_w=\mathbb E_q[w]` and :math:`V=\mathbb E_q[w^2]`.
   Sample each reference with density :math:`q(u)w(u)/A_w`.
   If :math:`Z` is one for proxy agreement with the trusted
   chart and minus one for disagreement, its reference
   mean is :math:`\mathbb E_q[w\gamma]/A_w`. Consequently

   .. math::

      \frac{1}{N}\sum_{i=1}^N w(U_i)(Y_i-1/2)
                 +\frac{A_w}{2m}\sum_{j=1}^m Z_j

   has mean zero at the null and mean
   :math:`\mathbb E_q[w\gamma\rho]` at the alternative.
   Its variance is at most :math:`V/N+A_w^2/(4m)` by
   independence and bounded observations. The earlier
   least favorable weights ensure the alternative mean
   is at least :math:`b_-V`. Thus a threshold at a fixed
   fraction of :math:`b_-V` succeeds with :math:`N` of order
   :math:`1/V` and :math:`m` of order :math:`A_w^2/V^2`.

   With chosen validation positions the weight is constant
   :math:`a=t^\kappa` on the support of the design, so
   :math:`m\asymp 1/a^2`. For passive validation, write
   :math:`t` for the earlier cutoff at power :math:`2\kappa`.
   Then :math:`w=u^\kappa\min(1,(t/u)^{2\kappa})`,
   :math:`V\asymp\varepsilon t^{2\kappa}` and

   .. math::

      A_w=\frac{t^{\kappa+1}}{\kappa+1}
                       +t^{2\kappa}\int_t^1 u^{-\kappa}\,du.

   For :math:`\kappa<1`, :math:`A_w/V\asymp1/\varepsilon`.
   At :math:`\kappa=1` this ratio is of order
   :math:`\log(1/\varepsilon)/\varepsilon`. For
   :math:`\kappa>1`, :math:`t\asymp\varepsilon` and the
   ratio is of order :math:`\varepsilon^{-\kappa}`. This
   gives the stated reference budget in either design.

A known profile up to a single scale needs order
:math:`\varepsilon^{-2}` references at a position with
positive fixed accuracy, as in :doc:`calibrating_position_dependent_labels`.
Here the hardest nuisance change can be localized close to the
ambiguous coordinate. The matched reference distribution
estimates the needed weighted calibration without smoothing
across positions where the true error may differ.

Replaying the reference allocation
----------------------------------

.. code-block:: console

   python -m tools.risk_research.nonparametric_label_calibration_demo

The replay verifies the calibration alias in exact arithmetic
and reports the scale of the matched reference budget for
:math:`\kappa=0.5,1,2`. In the seeded experiment, label accuracy
changes from :math:`0.42u` below position :math:`1/4` to
:math:`0.70u` above it. The two calibration methods each use
34,610 validation sites and 22,480 reference sites. The matched
method samples both sides of the change. The distant comparison
samples only at :math:`u=1` and plugs the resulting scale into
a constant-scale power-law profile.

The matched method rejected 4 of 192 null trials and all 192
trials at omitted mass 0.2. The constant-scale plug-in rejected
78 of 192 null trials and all the alternatives. Both methods
used the same validation statistic and rejection threshold.
