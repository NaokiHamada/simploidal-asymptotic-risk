Risk-based decisions at a candidate seam
=========================================

This chapter proceeds from membership-based structural decisions in
:doc:\`gap_query_design\` to an edit that changes the fitted geometry.
Two labeled interval charts have a specified pair of endpoints as
a candidate seam. An acquisition at the seam specifies the chart,
so the two one-sided means can differ and can both be observed.
A join identifies their fitted endpoint controls. A split fits them
separately. We compare prediction risk on the same labeled charts
under both fits. The question is whether imposing a shared control
helps prediction. The observation model does not encode the
topological identification of the underlying domain.

Pooling the two seam controls
-----------------------------

.. prf:theorem:: Exact risk comparison for a split and a join
   :label: thm-seam-pooling-risk

   Let the true function be affine on each chart, with respective
   seam values :math:\`\theta_L,\theta_R\`. Use fixed positive counts
   at all endpoints, with seam counts :math:\`n_L,n_R\`. Errors
   have mean zero, common positive variance :math:\`\sigma^2\` and
   are independent. Give the uniform evaluation measures on the
   charts positive weights :math:\`w_L,w_R\` summing to one.
   Write :math:\`d=\theta_R-\theta_L\` and :math:\`n=n_L+n_R\`.
   The integrated prediction risk of ordinary least squares after
   joining minus that after splitting is

   .. math::

      \frac{d^2}{3}
          \frac{w_L n_R^2+w_R n_L^2}{n^2}
      -\frac{\sigma^2}{3}
          \left(\frac{w_L}{n_L}+\frac{w_R}{n_R}
                 -\frac{1}{n}\right).

   In particular, for equal seam counts :math:\`n_L=n_R=m\`,
   a join gives smaller risk exactly when
   :math:\`|d|<\sigma\sqrt{2/m}\`; at equality the risks agree.

.. prf:proof::

   The seam basis has squared uniform integral :math:\`1/3\` on
   each chart. With split controls the seam estimates are the two
   sample means and contribute only variance. With joined controls
   the common estimate is the average of all seam readings, so
   its variance is :math:\`\sigma^2/n\`. Its biases in the two
   fitted seam controls are :math:\`dn_R/n\` and
   :math:\`-dn_L/n\`. The other endpoint sample means are unchanged
   and independent of either seam fit, so their squared contributions
   cancel in the difference. Summing the two chart integrals proves
   the formula. Equal counts reduce it to
   :math:\`d^2/12-\sigma^2/(6m)\`.

This is the two-chart risk analogue of a `preliminary pooling problem`_.
The risk comparison depends on the declared future fitting counts
as well as the seam discontinuity.

An independent pilot for the edit
---------------------------------

.. prf:proposition:: The pilot cost away from the risk threshold
   :label: prop-seam-pilot-margin

   Keep the future fitting counts fixed. Let :math:`t>0` be
   the crossing value of :math:`|d|` from
   :prf:ref:`thm-seam-pooling-risk`. In the pilot, each chart
   query returns an independent Gaussian response of known variance
   :math:`\sigma^2` at its seam endpoint. Fix a margin
   :math:`0<\rho<t` and a desired error
   :math:`0<\delta\leq1/4`. On the alternatives
   :math:`|d|\leq t-\rho` and :math:`|d|\geq t+\rho`,
   the correct lower-risk model can be selected with worst-case
   error at most :math:`\delta` using :math:`2r` pilot queries,
   with :math:`r=\lceil(4\sigma^2/\rho^2)\log(2/\delta)\rceil`.
   Every pilot policy with this error and a hard budget
   :math:`B` satisfies

   .. math::

      B\geq\frac{2\sigma^2}{\rho^2}
               \operatorname{kl}(1-\delta,\delta).

.. prf:proof::

   Observe each seam endpoint :math:`r` times and let
   :math:`\hat d` be the difference of the two means. It is
   Gaussian with mean :math:`d` and variance
   :math:`2\sigma^2/r`. Select the join when
   :math:`|\hat d|<t`. A wrong decision requires
   :math:`|\hat d-d|\geq\rho\), which has probability at most
   :math:`2\exp(-r\rho^2/(4\sigma^2))\).

   For the lower bound, choose two hypotheses with positive
   differences :math:`t-\rho,t+\rho`, and with seam
   values :math:`(-d/2,d/2)` under each. The two Gaussian laws
   of either queried endpoint differ in mean by magnitude
   :math:`\rho`. Each reply therefore supplies conditional
   relative entropy :math:`\rho^2/(2\sigma^2)` between the
   two hypotheses for any prior history. The adaptive chain
   rule bounds the total relative entropy above by
   :math:`B\rho^2/(2\sigma^2)`. Applying data processing
   to the binary choice bounds it below by
   :math:`\operatorname{kl}(1-\delta,\delta)`.

With no declared margin, a pilot can return unresolved. For example,
use a confidence interval :math:`[\hat d-u,\hat d+u]` of coverage
:math:`1-\delta`, form its image under absolute value, and make
an edit only if the resulting interval is strictly below or above
:math:`t`. This controls the unconditional probability of an
incorrect reported edit by :math:`\delta`. The subsequent fit
uses independent observations. When a total budget includes this
pilot, compute :math:`t` using the seam counts available after
charging the pilot and the outer endpoint observations.

.. _preliminary pooling problem: https://mavmatrix.uta.edu/math_technicalpapers/1/
