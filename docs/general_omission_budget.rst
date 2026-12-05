General omitted-mass tolerances across charts
=============================================

The allocation in :doc:`shared_validation_geometry_budget`
uses an explicit count floor when the entire tolerated omission
can lie on any chart. When some chart weights are smaller
than the tolerance, the least visible omission must spread
out. A single scalar threshold still gives an exact feasibility
check and a small convex formulation of the optimal allocation.

Write :math:`I(n,\varepsilon)` for the worst-case exposure,
with :math:`0<\varepsilon\le1`, weights :math:`\alpha_i>0`
of sum one, and per-site costs :math:`c_i>0`. Let
:math:`u` be the smallest solution of

.. math::

   \sum_i\alpha_i\min(1,c_i u)=\varepsilon.

The left side increases continuously and strictly up to one.
It is piecewise linear with breakpoints :math:`1/c_i`.

.. prf:proposition:: Sharp budget for worst-case exposure
   :label: prop-general-omission-budget-feasibility

   At total cost at most :math:`B`, the largest exposure over
   nonnegative fractional counts equals :math:`Bu`.
   Thus exposure :math:`K>0` costs at least :math:`K/u`.
   For strictly positive geometry counts, every budget above
   :math:`K/u` is feasible. At equality it is feasible exactly
   when :math:`c_i u\le1` for every chart.

.. prf:proof::

   The omitted fractions :math:`\rho_i^*=\min(1,c_i u)`
   are feasible and have cost :math:`n\cdot\rho^*\le Bu`
   for any design. For the reverse inequality take
   :math:`S=\{i:c_i u>1\}` and put
   :math:`n_i=t\alpha_i` off :math:`S` and zero on
   :math:`S`, where :math:`t=B/\sum_{i\notin S}c_i\alpha_i`.
   At least one chart is off :math:`S` by the choice of the
   smallest solution, including at :math:`\varepsilon=1`.
   Every feasible omission satisfies

   .. math::

      n\cdot\rho\ge t\left(\varepsilon-\sum_{i\in S}\alpha_i\right)
                  =Bu.

   Above :math:`K/u`, a sufficiently small transfer of budget
   to the zero-count charts keeps exposure above :math:`K`
   by continuity. At equality any positive count on
   :math:`S` makes the cost of :math:`\rho^*` strictly
   smaller than :math:`K`. If :math:`S` is empty, the
   attaining design already has positive counts throughout.

The sharp budget applies to the exposure criterion of the
sequential certificate. With small tolerance it reduces to
:math:`K\sum_i c_i\alpha_i/\varepsilon`, the cost of the
individual chart floors. With larger tolerance the cheapest
feasible certificate can give zero counts to expensive charts.
Geometry estimation then requires additional budget.

Optimal geometry subject to exposure
------------------------------------

Linear-programming duality for the omitted fractions gives

.. math::

   I(n,\varepsilon)=\max_{t\ge0}
       \left[\varepsilon t-\sum_i(\alpha_i t-n_i)_+\right].

Indeed, a multiplier :math:`t` for the weighted omission
constraint leads to minimizing :math:`(n_i-\alpha_i t)\rho_i`
over :math:`[0,1]` independently. The dual maximum is attained
at a breakpoint of the displayed piecewise-linear function,
also at :math:`\varepsilon=1`. Therefore the exact continuous
geometry allocation can be computed with only linearly many
constraints. Minimize :math:`\sum_i g_i/n_i` over :math:`n_i>0`
subject to

.. math::

   \sum_i c_i n_i\le B,\qquad t\ge0,\qquad
   z_i\ge0,\quad z_i\ge\alpha_i t-n_i,\qquad
   \varepsilon t-\sum_i z_i\ge K.

The last inequality gives a certificate for any numerical
candidate, and sorting the ratios :math:`n_i/\alpha_i`
gives an independent evaluation of its exposure. The geometry
objective diverges when any count tends to zero. Consequently a
feasible positive allocation gives an attained minimum, and
strict convexity makes its count vector unique.

When :math:`B>K/u`, the optimal counts also admit a multiplier
characterization. For a positive cost multiplier :math:`\lambda`
and a nonnegative exposure multiplier :math:`\beta`, the count
on chart :math:`i` is the value :math:`\alpha_i t` clipped to the
interval

.. math::

   \left[\sqrt{\frac{g_i}{\lambda c_i}},\
   \begin{cases}
      \sqrt{\frac{g_i}{\lambda c_i-\beta}},&\lambda c_i>\beta,\\
      +\infty,&\lambda c_i\le\beta.
   \end{cases}\right]

Here :math:`t` is an exposure threshold at the solution.
To see this, eliminate :math:`z_i` using the positive part
and minimize the Lagrangian in each count at a fixed threshold.
Below :math:`\alpha_i t` its derivative is
:math:`-g_i/n_i^2+\lambda c_i-\beta`; above it the derivative
is :math:`-g_i/n_i^2+\lambda c_i`. The count formula follows
from the monotonicity and the upward jump between these
derivatives. There is a strictly feasible budget and exposure
pair above the sharp budget by choosing a smaller budget
still above :math:`K/u`. The multiplier conditions apply.
Because exposure can only increase when all counts increase,
the available budget is exhausted at the optimum.
Stationarity in the counts forces :math:`\lambda>0`
since the exposure contribution can only lower the
Lagrangian derivative.

Replaying the allocation
------------------------

Run the following with NumPy and SciPy installed.

.. code-block:: console

   python -m tools.risk_research.general_omission_budget_demo

The replay uses weights :math:`(0.5,0.3,0.2)`, costs
:math:`(1,2,5)`, geometry coefficients :math:`(9,1,4)` and
an exposure target of eight. At an omission tolerance of 0.475
it verifies the minimum certificate charge of 32 and shows
why a positive geometry allocation requires more. It checks
the optimized exposure both by fractional filling and by
using the optimizer's dual threshold. It also compares the
feasibility formula with the count-floor case at tolerance
0.02.

The replay certifies the objective as well as feasibility.
For nonnegative multipliers :math:`\lambda,\beta_j` and
feasible omissions :math:`\rho^{(j)}`, put
:math:`q_i=\lambda c_i-\sum_j\beta_j\rho_i^{(j)}`.
If all :math:`q_i` are nonnegative, the objective is bounded
below by

.. math::

   2\sum_i\sqrt{g_i q_i}-\lambda B+K\sum_j\beta_j.

For any feasible counts, add the constraints with these
multipliers to lower-bound the objective and minimize the
resulting sum of :math:`g_i/n_i+q_i n_i` independently. The
script enumerates the active omitted-mass vertices and finds
nonnegative multipliers, then checks that the bound agrees
with the computed objective to numerical precision.
