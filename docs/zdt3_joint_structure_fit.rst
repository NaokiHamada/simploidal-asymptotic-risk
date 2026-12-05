Joint structure and fitting budgets on ZDT3
===========================================

The structural certificates in :doc:`zdt3_dominance_certificates`
remove intervals that contain only dominated inputs. This replay
uses the remaining chart intervals for prediction and charges
both structural and fitting queries against the same budget.
It compares how structural acquisition, polynomial degree and
estimation counts change the conditional prediction error.

The oracle and initial phases are specified as follows.

* The supplied efficient input slice and query variable
  :math:`s=\sqrt t` are as in the dominance-certificate test.
  The first phase uses 129 noiseless queries, including both
  endpoints. The two designs are uniform in :math:`t` and
  midpoint querying prioritized by uncertified Lipschitz width.
* Adjacent uncertified intervals form connected candidate
  components. The strict domination certificates protect
  the actual Pareto input intervals from exclusion. Their
  boundaries can still have uncertified dominated regions.
* The second phase uses 255 independent noisy readings of the
  second objective. Each block has one reading at each of
  five fixed equally spaced sites on a candidate component.
  Allocate whole blocks and fit each candidate separately
  at one declared degree. The first-phase values are used
  only for certificates. There are no shared chart controls
  in this experiment.

Conditional risk on the selected components
-------------------------------------------

On one component, let :math:`A` be the Bernstein design of one
block, :math:`f` its true mean responses and :math:`k` the block
count. Conditional on the selected interval, this is a fixed
full-rank design at degrees one through three. Its mean fit has
controls :math:`(A^\top A)^{-1}A^\top f` and the control
covariance per unit noise variance is
:math:`(A^\top A)^{-1}/k`. Integrating the squared difference
of the mean fit from the true response, then adding the integrated
variance, is the conditional bias calculation of
:prf:ref:`thm-finite-design-skeleton-bias` in this independent-chart
setting.

Use ordinary length in :math:`t` on the retained candidate
intervals as the evaluation measure. For each component the
integration uses :math:`dt=2s\,ds`. The total integrated
risk at a fixed degree is therefore

.. math::

   \sum_i b_i + \sum_i\frac{v_i}{k_i}.

Here :math:`b_i` is the component approximation contribution,
and :math:`v_i` is its prediction variance with one block.
The bias is independent of the block count because the same
five sites repeat. The integer variance optimum adds blocks
in order of the current reduction :math:`v_i/[k_i(k_i+1)]`
starting with one block per component. This is the separable
allocation rule of :prf:ref:`thm-finite-design-integer-allocation`.
The replay also evaluates the conditional risk restricted to the
true Pareto intervals, which are used only for scoring.

Replaying the joint budget
--------------------------

.. code-block:: console

   python -m tools.risk_research.zdt3_joint_structure_fit_demo

Both structural query policies produce five candidate components
at this budget. Uniform probing retains total length 0.375000 in
:math:`t`; adaptive probing retains 0.343278. The adaptive
components are narrower and retain every true Pareto interval.
The table reports integrated error over the candidate components
at the usual noise standard deviation of 0.025, using the
variance-minimizing block counts.

.. list-table:: Conditional candidate error after structural queries
   :header-rows: 1

   * - Query policy
     - Degree
     - Integrated squared bias
     - Integrated variance
   * - Uniform
     - 1
     - 0.00104310
     - 0.00000745
   * - Adaptive
     - 1
     - 0.00056230
     - 0.00000675
   * - Uniform
     - 2
     - 0.00016542
     - 0.00001043
   * - Adaptive
     - 2
     - 0.00011629
     - 0.00000946
   * - Uniform
     - 3
     - 0.00001110
     - 0.00001477
   * - Adaptive
     - 3
     - 0.00001039
     - 0.00001339

The baseline at a fixed degree also reports equal block counts.
For the adaptive degree-two candidate these give variance
0.00000973, versus 0.00000946 under the optimal block counts.
At this low noise level the main gain for degrees one and two
comes from reducing bias through structural probing. On the true
Pareto intervals the adaptive quadratic's squared bias drops from
0.00014508 under uniform probing to 0.00010436, with similar
variance. For the adaptive designs the oracle minimum of total
candidate risk among the three degrees uses degree three at
noise 0.025, degree two at 0.15 and degree one at 0.5. The degree
comparison integrates the known benchmark response. It describes
the bias-variance trade-off for these designs and leaves a
sample-based degree selection rule as a separate question.
