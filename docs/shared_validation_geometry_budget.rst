Sharing a budget between support validation and geometry
========================================================

When the first reading from each validation site is also
usable for fitting geometry, the two objectives share site
counts. The repeat measurements still serve to confirm
omitted support mass. This section gives the allocation
problem in a known-coordinate chart regime, using a
verified geometry risk bound for the primary observations.

For chart :math:`i`, preassign :math:`n_i` independent
sites and use their first readings for its geometry
estimator. Suppose its contribution to expected
integrated squared error under the null is at most
:math:`g_i/n_i` with known :math:`g_i>0`.
The bound can come from regularized or certified
design calculations. It must hold for the given
first-reading sampling rule. Let :math:`c_i` be an
upper bound on the expected null charge per site,
including the opening price and sequential follow-up.
Write :math:`\alpha_i>0` for target chart weights of
sum one. The support alternative has omitted fractions
:math:`\rho_i\in[0,1]` with
:math:`\sum_i\alpha_i\rho_i\ge\varepsilon`.
Define

.. math::

   I(n,\varepsilon)=
      \min_{\substack{0\le\rho_i\le1\\
                       \sum_i\alpha_i\rho_i\ge\varepsilon}}
                       \sum_i n_i\rho_i.

Validation and geometry on the same primary sites
-------------------------------------------------

Assume the per-site sequential tests of
:doc:`priced_omitted_mass_testing` are available with
uniformly bounded null expected cost and at least
one half confirmation probability on an omitted
site. A global confirmation threshold with
union false-crossing probability at most
:math:`\delta_1` is used. If the hard cost is
about to be exceeded, the procedure reports
that it cannot certify the candidate.
Otherwise it reports acceptance after all
planned sites if it finds no confirmation.
If the tests use a shared independent calibration pilot,
the per-site guarantees and independence are applied
conditional on its realized value on the calibration
coverage event. Its failure probability is then added
to the testing error bounds.

.. prf:proposition:: Risk reuse with a controlled omitted-mass certificate
   :label: prop-shared-validation-geometry-risk

   Under an alternative, the chance of accepting
   the candidate is at most

   .. math::

      \exp(-I(n,\varepsilon)/2).

   If the probability under the null of exceeding
   the budget envelope is at most :math:`\delta_2`,
   acceptance under the null has probability
   at least :math:`1-\delta_1-\delta_2`. The
   geometry estimator computed from the first
   readings on an accepted candidate satisfies
   the conditional risk bound

   .. math::

      \mathbb E_0[\mathrm{loss}\mid\mathrm{accept}]
          \le
       \frac{\sum_i g_i/n_i}{1-\delta_1-\delta_2}.

.. prf:proof::

   Preassign the latent sites and all their
   independent reading noises. Acceptance requires
   completing the planned counts without any
   confirmation. On each chart the probability of
   a confirmation in the preassigned experiment
   is at least :math:`\rho_i/2` per site.
   Independence of the preassigned sites gives
   the product bound, even when the implemented
   test stops earlier because of a confirmation
   or insufficient budget.

   On acceptance all first readings are present.
   They agree with the corresponding readings
   in the unconditional preassigned array. The
   geometry estimate need only be analyzed on
   that full array, irrespective of whether the
   implemented procedure accepts. Its
   nonnegative loss multiplied by the acceptance
   indicator is bounded by its unconditional
   loss. Divide the expectation by the null
   acceptance probability bounded below by
   the union bound. Thus no independence
   between the geometry fit and the
   acceptance event is needed.

For example, if the null site read count is dominated
by an independent variable with a uniform
sub-exponential tail, the total cost is dominated
by the sum of the deterministic opening charges
and those independent read counts. Their
per-site expected charges may be used as
:math:`c_i`. At a fixed noise and gap range,
Bernstein's inequality provides sufficient
slack of order

.. math::

   C\left(\sqrt{\Bigl(\sum_i n_i\Bigr)\log(1/\delta_2)}
              +\log(1/\delta_2)\right).

The exponential tail for the per-site null stopping
time follows from the negative-drift Gaussian bound
in :prf:ref:`thm-adaptive-omitted-mass-testing`.
The hard budget remains enforced by the actual
algorithm and the slack controls the probability
of an inconclusive budget outcome under the null.

The count allocation
--------------------

Set :math:`K=2\log(1/\delta_{\rm miss})` for the
desired omitted-mass error. After reserving slack,
a continuous allocation proxy is

.. math::

   \min_{n_i>0}\ \sum_i g_i/n_i,
   \qquad \sum_i c_i n_i\le B_0,\qquad
                      I(n,\varepsilon)\ge K.

The inner minimum :math:`I` is computed by filling the
omitted mass in increasing order of
:math:`n_i/\alpha_i` until the tolerance is reached.
Thus evaluation is a fractional knapsack calculation.
As a pointwise minimum of linear functions it is
concave in :math:`n`, so its superlevel set is convex.
The risk objective is strictly convex.

.. prf:proposition:: Explicit allocation at small omitted-mass tolerance
   :label: prop-shared-validation-floor-allocation

   Suppose :math:`\varepsilon\le\min_i\alpha_i`
   and define :math:`\ell_i=K\alpha_i/\varepsilon`.
   The support-validation constraint is equivalent
   to the lower count bounds :math:`n_i\ge\ell_i`.
   The continuous problem is feasible exactly
   when :math:`B_0\ge\sum_i c_i\ell_i`.
   For a strict budget inequality, its unique
   optimum has the form

   .. math::

      n_i=\max\left\{\ell_i,
            \sqrt{\frac{g_i}{\lambda c_i}}\right\},

   with the common positive multiplier
   :math:`\lambda` chosen to exhaust the budget.
   At equality the optimum is the vector of
   lower counts.

.. prf:proof::

   With the small-tolerance condition the
   omitted mass can be placed entirely on any
   one chart by giving that chart fraction
   :math:`\varepsilon/\alpha_i\le1`.
   Therefore
   :math:`I(n,\varepsilon) =\varepsilon\min_i n_i/\alpha_i`
   and the lower count bounds follow. For
   a fixed positive multiple of the cost
   term, the unconstrained minimum of
   :math:`g_i/n_i+\lambda c_i n_i`
   is the square-root count. Minimizing
   over :math:`n_i\ge\ell_i` clips
   it at the floor. The sum of clipped
   costs is continuous and decreases
   from infinity to the sum of the
   floor costs, strictly while any
   coordinate is unclipped. The budget
   determines the multiplier above
   the floor cost. Strict convexity
   gives uniqueness.

In the general tolerance regime, the same convex problem
uses the entire omitted-mass simplex. If the problem admits a strictly feasible allocation,
the first-order condition at its optimum is
:math:`g_i/n_i^2=\lambda c_i-\beta\rho_i^\star`
for nonnegative multipliers :math:`\lambda,\beta` and
a least costly feasible omitted vector
:math:`\rho^\star`. If several omitted vectors minimize
the inner problem, a convex combination of them also
minimizes it and can be used in the first-order condition.
Rounding each continuous count up preserves the validation
strength and cost feasibility if budget slack includes
at most one extra site charge per chart.
The resulting allocation optimizes a verified geometry
risk bound with a specified support-testing constraint.


Replaying the shared allocation
-------------------------------

The script compares the geometry-only square-root
allocation and the joint optimum for three charts.
It uses site charges :math:`(1,2,5)`, geometry
coefficients :math:`(9,1,4)` and chart weights
:math:`(0.5,0.3,0.2)`. An omitted-mass tolerance
of 0.02 and exposure target eight impose floors
:math:`(200,120,80)`.

.. code-block:: console

   python -m tools.risk_research.shared_validation_geometry_budget_demo

.. list-table:: Shared count allocation in the continuous proxy
   :header-rows: 1

   * - Budget
     - Geometry-only risk
     - Geometry-only exposure
     - Joint risk
     - Joint exposure
   * - 840
     - 0.09401
     - 4.4560
     - 0.10333
     - 8.0000
   * - 900
     - 0.08774
     - 4.7743
     - 0.09295
     - 8.0000
   * - 1200
     - 0.06581
     - 6.3658
     - 0.06649
     - 8.0000
   * - 2400
     - 0.03290
     - 12.7316
     - 0.03290
     - 12.7316

The budgets in this replay are available continuous
site charges after any cost-overrun slack. The script
reports counts and both design objectives without
simulating the within-site reads.
