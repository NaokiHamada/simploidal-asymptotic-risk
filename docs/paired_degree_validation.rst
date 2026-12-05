Allocating paired validation readings to choose degree
======================================================

The degree comparison in :doc:`zdt3_joint_structure_fit`
uses the known benchmark response for scoring. A held-out
experiment can instead compare two fitted degrees by measuring
where their predictions differ. Because the same validation
reading is scored against both candidates, the squared noise
term cancels from the observed loss difference.

Let the fitted predictions at known validation nodes be
:math:`f_{1j},f_{2j}`, with evaluation weights
:math:`w_j\ge0`. The two fits may have used the same training
observations. Condition on both fits. At node :math:`j`,
independent new Gaussian readings have mean :math:`\mu_j`
and common variance :math:`\sigma^2>0`. Every reading
costs :math:`c_j>0`. Write

.. math::

   a_j=w_j(f_{1j}-f_{2j}),\qquad
   D=\sum_j w_j(f_{1j}^2-f_{2j}^2)-2\sum_j a_j\mu_j.

Here :math:`D` is the difference of integrated squared
prediction losses on the stated discrete evaluation measure.
Nodes with :math:`a_j=0` contribute a known amount and need
no validation. Assume some :math:`a_j` is nonzero.

.. prf:proposition:: Optimal fixed validation design for a pair of fits
   :label: prop-paired-degree-validation-allocation

   With :math:`n_j` readings at each contributing node, the
   estimate replacing :math:`\mu_j` by the site mean is
   Gaussian, unbiased for :math:`D`, with variance

   .. math::

      V=4\sigma^2\sum_j\frac{a_j^2}{n_j}.

   For testing :math:`D\le-\delta` against :math:`D\ge\delta`
   over unrestricted unknown means, the sign test on this
   estimate minimizes the larger error at that design. Its
   worst-case error is :math:`\Phi(-\delta/\sqrt V)`.
   The optimal continuous allocation for total cost :math:`B`
   is

   .. math::

      n_j=\frac{B|a_j|}{\sqrt{c_j}\,A},\qquad
      A=\sum_j |a_j|\sqrt{c_j},\qquad
      V=\frac{4\sigma^2A^2}{B}.

   At equal cost, integer counts begin at one per contributing
   node and allocate each next reading to the largest
   reduction :math:`a_j^2/[n_j(n_j+1)]`.

.. prf:proof::

   The estimate uses independent site means, so its variance
   follows directly. Its Gaussian error is largest at the
   two margin points. Conversely, choose two mean vectors
   with contrast difference :math:`2\delta`, and choose
   their displacement proportional to
   :math:`(a_j/n_j)_j` with normalization giving that
   difference. Their Mahalanobis separation in the Gaussian
   experiment gives the same test error by the two-point
   Neyman--Pearson calculation. Such means are allowed and
   attain the two margin points by choosing their midpoint
   to satisfy :math:`D=0`.

   The cost inequality is Cauchy--Schwarz in the form

   .. math::

      \left(\sum_j \frac{a_j^2}{n_j}\right)
      \left(\sum_j c_j n_j\right)\ge A^2,

   with equality at the displayed counts. At equal costs,
   the reductions decrease with each additional reading at
   the same node, so selecting the largest available reduction
   also selects the largest multiset of reachable reductions.

.. prf:theorem:: Exact minimax validation error under a hard budget
   :label: thm-paired-validation-adaptive-minimax

   Let :math:`V_*` be the smallest fixed-design variance under the
   hard cost cap :math:`B`. A count of zero at a node with nonzero
   :math:`a_j` gives infinite variance. For a margin :math:`\delta>0`,
   the minimax probability of error among all adaptive allocation and
   decision rules is :math:`\Phi(-\delta/\sqrt{V_*})`, interpreted
   as one half when :math:`V_*=\infty`.

.. prf:proof::

   A variance-minimizing fixed design attains the claimed error when
   :math:`V_*<\infty`. A fair random decision attains one half
   otherwise.

   For the lower bound put a normal prior with independent
   :math:`N(\mu_j^0,\tau^2)` coordinates on the unknown means,
   centered at a vector :math:`\mu^0` with :math:`D=0`.
   Then :math:`D\sim N(0,s^2)` with
   :math:`s^2=4\tau^2\sum_j a_j^2`.
   Given the terminal history, including the policy's independent
   random seed, the likelihood is the product of the normal
   reading densities at the chosen nodes. Its realized choices
   add no mean-dependent factor. The posterior variance of
   :math:`D` at counts :math:`n` is therefore

   .. math::

      v(n)=4\sum_j\frac{a_j^2}{\tau^{-2}+n_j/\sigma^2}.

   Let :math:`v_\tau` be the smallest such variance among feasible
   counts. Give the policy one supplementary measurement of
   :math:`D` with independent Gaussian noise of precision
   :math:`v_\tau^{-1}-v(n)^{-1}`. A zero precision means that
   no supplementary measurement is needed. The augmented posterior
   is :math:`N(M,v_\tau)` with its mean :math:`M` determined by
   the augmented data. Its variance is constant, hence
   :math:`D-M` is independent of those data and is
   :math:`N(0,v_\tau)`. From the prior normal law of :math:`D`
   it follows that :math:`M\sim N(0,s^2-v_\tau)` and that the
   pair :math:`(D,M)` is jointly Gaussian.

   Every posterior probability concerning :math:`D` depends on
   the augmented data through :math:`M`. Compare equal prior mixtures
   conditioning :math:`D` to lie in :math:`[\delta,\delta+\eta]`
   and in :math:`[-\delta-\eta,-\delta]`, with :math:`\eta>0`.
   Their Bayes error in the augmented experiment is a lower bound
   on the policy's worst-case error. If :math:`v_\tau=s^2`, the
   augmented data carry no information about :math:`D` and this
   error is one half. Otherwise the Gaussian law of
   :math:`M/(1-v_\tau/s^2)` conditional on :math:`D=d`
   has mean :math:`d` and variance
   :math:`v_\tau/(1-v_\tau/s^2)`. As :math:`\eta\downarrow0`
   the two mixtures converge in total variation to the Gaussian
   laws at :math:`d=\pm\delta`, by continuity of translations of
   their common normal density.

   Taking :math:`\tau\to\infty`, the quantity :math:`v_\tau`
   tends to :math:`V_*` because the feasible counts form a finite
   set. If :math:`V_*` is finite, then
   :math:`v_\tau/(1-v_\tau/s^2)\to V_*`. If :math:`V_*=\infty`,
   this variance diverges whenever it is defined, giving limiting
   Bayes error one half. The resulting Gaussian error is the
   claimed lower bound.

The Cauchy--Schwarz inequality from the fixed-design proposition
gives :math:`V_*\ge4\sigma^2A^2/B`, with equality whenever the
continuous allocation consists of positive integers.

With unequal costs the continuous allocation may need rounding.
Plan at cost :math:`B-C_0`, where
:math:`C_0=\sum_{a_j\ne0} c_j`, and round up each count when the
planning budget is positive. This preserves the cost cap and gives
an upper bound with :math:`B-C_0` in place of :math:`B` in
the Gaussian error. Together with the continuous variance bound this gives explicit
error bounds when the exact integer design is costly to compute.

The formula concerns the actually fitted pair and its declared
evaluation nodes. It can also supply a confidence interval for
the loss difference using its conditional standard error. An
independent fitting phase preserves this conditional normal law
when the fit degrees or predictions were selected using earlier
observations.

Jointly measured outputs
------------------------

An oracle can also measure several correlated outputs in one query.
Let the unknown vector be :math:`\theta` and the loss contrast be
:math:`D=d_0+\ell^{\mathsf T}\theta` with :math:`\ell\ne0`.
Action :math:`j` yields :math:`N(A_j\theta,\Sigma_j)` at cost
:math:`c_j>0`, with known positive definite :math:`\Sigma_j`
and independent repetitions conditional on the past and the action.
For fixed counts the information matrix is

.. math::

   I(n)=\sum_j n_j A_j^{\mathsf T}\Sigma_j^{-1}A_j.

The contrast variance is :math:`V(n)=\ell^{\mathsf T}I(n)^+\ell`
if :math:`\ell\in\operatorname{range}I(n)`, and infinity
otherwise. Here :math:`I(n)^+` is the Moore--Penrose inverse.
See `Mutny and Krause`_ for linear-functional design and
confidence sets in a broader regression setting.

With finitely many actions and unrestricted :math:`\theta`,
:prf:ref:`thm-paired-validation-adaptive-minimax` holds with
:math:`V_*=\min_{\sum_j c_jn_j\le B}V(n)`. Indeed, the
generalized least-squares estimate is unbiased and Gaussian
with variance :math:`V(n)` whenever the contrast is estimable.
Under the Gaussian prior used for the lower bound, the
posterior variance of :math:`D` after adaptive measurements is

.. math::

   v(n)=\ell^{\mathsf T}(\tau^{-2}I+I(n))^{-1}\ell,

where the unindexed :math:`I` is the identity. Diagonalizing
:math:`I(n)` shows that this tends to :math:`V(n)`, including
divergence when :math:`\ell` has a component in its null
space. The supplementary measurement argument gives the
same lower bound with this variance.

Stopping after enough validation evidence
-----------------------------------------

The fitted pair can also be compared without specifying its
loss gap in advance. Use increasing validation checkpoints
:math:`B_\ell=2^\ell B_0`. At each checkpoint form an estimate
of :math:`D` and take a two-sided Gaussian radius at error
level :math:`\alpha_\ell=6\alpha/[\pi^2(\ell+1)^2]`.
Stop once the resulting interval lies entirely on one side
of zero, or report an inconclusive comparison when a hard
validation budget is reached. The allocations and checkpoint
budgets depend on the fitted pair. They can be planned before
observing its validation readings.

Conditional on the pair, all checkpoint intervals cover
:math:`D` jointly with probability at least :math:`1-\alpha`
by the sum of the error probabilities. This remains true
when checkpoints reuse readings. At equal costs the greedy
allocation from :prf:ref:`prop-paired-degree-validation-allocation`
is nested, so every prefix checkpoint is variance optimal.
For unequal costs one can instead use a fresh rounded design
at each checkpoint, with total cost through that checkpoint
less than twice its nominal cost. Let :math:`C_0` be the sum
of the contributing node costs. A checkpoint at nominal cost
:math:`B_\ell>C_0` has variance at most
:math:`4\sigma^2A^2/(B_\ell-C_0)` with that fresh design.
If its radius is smaller than :math:`|D|/2`, the test has
resolved the sign on the simultaneous coverage event. The
budget therefore depends on the actual loss gap, along with
the checkpoint error allocation.

For the equal-cost simulation, the same script also reuses
readings at checkpoints from 32 through 1,024. It allocates
each new reading by the current variance reduction and
reports how often a sign is certified. Runs without a
certificate retain an inconclusive decision.

Replaying a held-out degree comparison
--------------------------------------

.. code-block:: console

   python -m tools.risk_research.paired_degree_validation_demo

The ZDT3 fixture charges 129 noiseless structure queries and 255
shared training reads for degrees two and three. It allocates an
additional 100 independent validation reads to 25 quadrature
nodes on the retained intervals. Both policies score both fits
against the same observations at each of their validation sites.
The reading noise standard deviation in the fitting and validation
phases is 0.16.

.. list-table:: Conditional validation over 512 trained pairs
   :header-rows: 1

   * - Validation allocation
     - Median conditional variance
     - Higher-loss degrees selected
     - Intervals covering the loss difference
     - Mean loss regret
   * - Equal
     - 1.14669e-7
     - 190
     - 487
     - 4.02819e-5
   * - Paired variance optimum
     - 3.16850e-8
     - 125
     - 489
     - 2.01216e-5

The true response is used only to score the decisions. The
reported conditional variance and confidence interval require
the fitted predictions, evaluation weights, validation design
and noise scale.

The sequential version declared a sign in 170 trials, of which
11 were wrong. The other 342 comparisons were inconclusive, and
the median validation charge reached the 1,024-call cap. The
simultaneous error guarantee bounds the unconditional probability
of declaring a wrong sign. This fixture illustrates the cost of
requiring evidence for a small loss difference.

The script also enumerates fixed designs with costs 1, 4 and 9 and
absolute contrast weights 3, 4 and 3. Budget 200 gives optimal counts
30, 20 and 10, attaining the continuous variance bound. At budget
203 the optimum leaves a positive integrality gap. The theorem gives
the exact adaptive minimax errors for both budgets from the enumerated
variances.

A final exact enumeration compares observing either of two coordinates
independently for one unit with observing both simultaneously for two.
The marginals have unit variance, and the paired noise has correlation
3/4. For estimating the difference of the two means at budget eight,
four paired observations give variance 1/8. An even split of independent
observations gives variance 1/2. With budget one, the difference is
unidentifiable in every feasible design and the minimax error is one half.

.. _Mutny and Krause: https://papers.nips.cc/paper_files/paper/2022/hash/7f2223201858b6ff4cc1832d8856459b-Abstract-Conference.html
