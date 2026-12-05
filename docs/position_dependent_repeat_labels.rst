Adaptive label repeats near an ambiguous coordinate
===================================================

The position-dependent example has two ways to spend additional
measurements. A new site explores another coordinate, while an
independent new proxy label clarifies the chart of an existing
site. With enough label depth, adaptive repeats recover a better
site-scale budget even when new positions arrive passively.

Use the model of :doc:`position_dependent_chart_labels`, with
:math:`\gamma(u)=u^\kappa/2`, a hidden true chart, and the uniform
coordinate measure defining the target omitted mass. A site can be
relabelled independently conditional on its chart and exact
coordinate. Openings cost :math:`p\ge0` and every proxy label
costs one. A new site supplies at least one label, its exact
longitudinal coordinate and its observed branch. The method can
receive fresh sites at independent uniform positions or, in the
more informative model, choose the next position. It has a cap
:math:`H` on labels at any one site. Its hard budget includes site
openings and all labels.

.. prf:theorem:: Sharp budget with ambiguous positions and repeatable labels
   :label: thm-position-dependent-repeat-labels

   At fixed error probabilities below one half, for fixed
   :math:`\kappa>0` and small :math:`\varepsilon`, suppose the
   cap is at least a sufficiently large multiple of
   :math:`\varepsilon^{-2\kappa}`.
   The minimax budget for testing zero omission against
   omitted mass at least :math:`\varepsilon` has order

   .. math::

      \frac{p+1}{\varepsilon}+\begin{cases}
        \varepsilon^{-1}, & 0<\kappa<1/2,\\
        \varepsilon^{-1}\log(1/\varepsilon), & \kappa=1/2,\\
        \varepsilon^{-2\kappa}, & \kappa>1/2.
      \end{cases}

   The upper bound uses passive positions with adaptive label
   counts. The lower bound allows adaptive choice of positions
   and of repeat counts at any repeat cap.

.. prf:proof::

   For the upper bound, plan :math:`S` independent sites of
   order :math:`1/\varepsilon` and set :math:`t=\varepsilon/2`.
   Skip follow-up on sites with :math:`u<t`, whose region
   can hold at most half the target omitted mass. Else run
   the sequential likelihood-ratio test of
   :doc:`repeated_chart_labels` at the known label accuracy
   for that coordinate. Allocate the family error over the
   intervals :math:`[2^jt,2^{j+1}t)\cap[t,1]` for
   :math:`j\ge0`. Use a confirmation threshold

   .. math::

      a_j=\log\left(C(j+1)^2\max\{1,S2^jt\}\right).

   Each interval has length at most :math:`2^jt`. A union
   bound over the random positions of the :math:`S` sites
   therefore charges at most :math:`1/(C(j+1)^2)` in null
   false-confirmation probability to that interval. The
   sum is small at a fixed sufficiently large :math:`C`.

   On interval :math:`j`, confirmation probability at least
   one half at an omitted site needs a cap of order at most
   :math:`(1+a_j)(2^jt)^{-2\kappa}`. This follows from
   the earlier site likelihood argument, using that the
   one-label relative entropy is comparable to
   :math:`\gamma(u)^2` throughout the model. Since
   :math:`St` is bounded above by a constant, :math:`a_j`
   is at most order :math:`j+1` and the maximum cap over
   the intervals is at most a constant times
   :math:`t^{-2\kappa}`. The expected number of labels at a
   retained site is still at most order :math:`u^{-2\kappa}`.

   The preassigned sites are independent. The probability of
   a confirmation at any one of them under the alternative
   is at least :math:`\tfrac12\int_t^1\rho(u)\,du\ge\varepsilon/4`.
   The probability of no confirmation is at most
   :math:`(1-\varepsilon/4)^S`. The null expected cost is at most
   a constant times

   .. math::

      S\left(p+1+\int_t^1 u^{-2\kappa}\,du\right).

   Enforce a hard budget at a sufficiently large multiple
   of this amount and reject if the next charge would exceed
   it. Markov's inequality controls such rejections under
   the null. This budget has the displayed orders by the
   three cases for the integral.

   For the opening lower bound, set both chart omission
   fractions to :math:`\varepsilon` at every coordinate.
   Use a common uniform branch label and an independent
   Bernoulli omission mark at each new site. Under the null
   the marks make no difference, so coupling fails only if
   a marked site is opened. The total variation bound by
   the probability of a marked opening gives the budget
   requirement of order :math:`(p+1)/\varepsilon`.

   For the measurement lower bound, choose symmetric omitted
   fractions :math:`\rho_*(u)=\min\{1,(t_*/u)^{2\kappa}\}`,
   with :math:`t_*>0` making the integral of :math:`\rho_*`
   equal to :math:`\varepsilon`. Equivalently, put
   :math:`a=t_*^{2\kappa}/4`, so
   :math:`\rho_*(u)\gamma(u)^2\le a` everywhere. In the
   augmented transcript draw a hidden mark at the chosen
   position with probability :math:`\rho_*(u)` in both
   hypotheses. The location choice, coordinate and branch
   therefore contribute no relative entropy. Under the null,
   conditional on all observed positions and branches, the
   procedure's use of each site does not depend on its
   hidden mark. At a marked site the per-label relative
   entropy is at most a constant times :math:`\gamma(u)^2`,
   and at an unmarked one it is zero. The chain rule and
   expectation under the null therefore bound relative
   entropy by a constant times :math:`Na` at hard budget
   :math:`N`. This argument also covers adaptive choices of
   which previously opened site to relabel. The testing
   lower bound is of order :math:`1/a`.

   The relation for :math:`t_*` is the mass relation in
   :doc:`position_dependent_chart_labels` with power
   :math:`2\kappa`. It gives
   :math:`a\asymp\varepsilon` when :math:`2\kappa<1`,
   :math:`a\asymp\varepsilon/\log(1/\varepsilon)` at equality,
   and :math:`a\asymp\varepsilon^{2\kappa}` when
   :math:`2\kappa>1`. Combining the two lower bounds gives
   the claim.

With fixed :math:`p` and :math:`\kappa=1/2`, the passive
repeat budget is of order :math:`\varepsilon^{-1}\log(1/\varepsilon)`.
Using only one label at each chosen position instead costs order
:math:`\varepsilon^{-2}`. For :math:`\kappa>1` both experiments
have the same exponent, reflecting the cost of obtaining label
information near the ambiguous coordinate.

Replaying the repeat budget
---------------------------

.. code-block:: console

   python -m tools.risk_research.position_dependent_repeat_labels_demo

The script compares the inverse local information bound with the
trimmed expected-cost expression and prints their ratio as the
omission tolerance decreases. These expressions omit constant
multipliers from the theorem. A seeded replay also simulates the
passive sequential test at :math:`\kappa=1/2`, site price 2,
cap 2,048 and hard budget 12,000. The alternative has omitted
mass 0.03 with the lower-bound omission profile.

Of 160 trials per hypothesis, three null trials and 159
alternative trials rejected. There were zero budget overruns.
The median charged budget was 4,904.5 under the null and
990 under the alternative.
