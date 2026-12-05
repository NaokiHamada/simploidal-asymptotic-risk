Support validation with uncertain chart labels
==============================================

A passive measurement can include chart information from an
independent label source. A known misclassification matrix
can identify the omitted mass even when it cannot identify
all chart distributions. Its accuracy also changes how many
sites are needed to validate a candidate support.

Let :math:`I` be the true chart label with known probabilities
:math:`q_i>0`. Let :math:`P_i` be the conditional distribution of
the site coordinate :math:`X` on chart :math:`i`. The proxy label
:math:`J` has probabilities :math:`M_{ji}` conditional on
:math:`I=i`, independently of :math:`X`. The observations here
are :math:`(J,X)`. The chart sets :math:`S_i` are fixed, and the
omitted mass of interest is

.. math::

   T=\sum_i \alpha_i\, P_i\{X\notin S_i\},

with prescribed positive weights :math:`\alpha_i` of sum one.
This source of label information is modeled by :math:`M` even
on omitted sites. A chart label assigned from the same coordinate
measurements generally needs a different analysis.

Correcting expectations under class-conditional label noise is
an established method. See `Natarajan et al.`_ The criterion
below asks when an individual weighted support functional is
identifiable under a known, possibly rank-deficient matrix.

.. prf:proposition:: Identifiability of weighted omitted mass
   :label: prop-noisy-chart-functional-identifiability

   On a measurable coordinate space with measurable singletons,
   write :math:`v_i(x)=\alpha_i\boldsymbol 1\{x\notin S_i\}/q_i`.
   Across all choices of the conditional chart distributions,
   :math:`T` is determined by the joint law of :math:`(J,X)`
   exactly when :math:`v(x)-v(x_0)` lies in the row space of
   :math:`M` for every :math:`x`, for one fixed coordinate
   :math:`x_0`.

.. prf:proof::

   If the condition holds, solve
   :math:`M^\top w(x)=v(x)-v(x_0)` at each coordinate.
   The function :math:`w` can use the minimal Euclidean norm
   solution and takes only finitely many values because the
   indicators take finitely many patterns. Then

   .. math::

      T=\sum_i q_i v_i(x_0)+\mathbb E[w_J(X)].

   This follows by conditioning on the true chart and the
   coordinate and using the common label channel. The sample
   average gives a bounded unbiased estimate.

   Conversely, if the condition fails at :math:`x`, choose
   a vector :math:`z` in the kernel of :math:`M` with
   :math:`z^\top(v(x)-v(x_0))\ne0`. Start each conditional
   distribution with half of its mass at each of :math:`x,x_0`.
   Perturb the vector of joint masses of :math:`(I,X)` at
   :math:`x` by :math:`b z` and at :math:`x_0` by
   :math:`-b z` for small :math:`b>0`. The masses remain
   nonnegative and their sum on each chart remains :math:`q_i`.
   The observable joint masses are unchanged because
   :math:`Mz=0`. The target changes by
   :math:`b z^\top(v(x)-v(x_0))`.

When :math:`M` has full column rank, taking :math:`w` using a
pseudoinverse gives a finite concentration bound on the sample
estimate. The range of the signed weights governs that bound.
For a singular matrix the same calculation can still certify
some support functionals, because the known chart probabilities
allow a constant vector to be subtracted from the indicators.

Sharp testing rate on two charts
--------------------------------

Take two charts, each with probability and target weight one
half. The retained sites are at distinct coordinates :math:`x_0`
and :math:`x_1`, one per chart. A site omitted from either chart
is at the other coordinate. Let :math:`\eta\le1/2` be the known
probability of flipping a chart label, the same for both charts.
Let :math:`\rho_0,\rho_1` be the omitted fractions. The indicator
that the observed label disagrees with the coordinate label is
Bernoulli with probability

.. math::

   \eta+(1-2\eta)\frac{\rho_0+\rho_1}{2}.

.. prf:proposition:: Site budget for a noisy binary chart label
   :label: prop-noisy-binary-chart-budget

   For :math:`0<\varepsilon\le1/2` and :math:`0\le\eta<1/2`,
   set :math:`\Delta=(1-2\eta)\varepsilon`. At fixed
   type-I and type-II error bounds, for example 0.05 and
   0.2, the number of independent sites needed to test zero
   omission against weighted omission at least
   :math:`\varepsilon` is of order

   .. math::

      \frac{\eta+\Delta}{\Delta^2}.

   At :math:`\eta=1/2`, omitted fractions
   :math:`\rho_0=\rho_1=\varepsilon` are observationally
   indistinguishable from zero omission.

.. prf:proof::

   A threshold on the disagreement frequency at
   :math:`\eta+\Delta/2` attains the upper bound. Under the
   null and at the smallest alternative probability, the
   Bernoulli variances are at most :math:`\eta+\Delta`.
   Bernstein's inequality bounds the error at both
   probabilities by :math:`\exp(-cN\Delta^2/(\eta+\Delta))`
   with a universal positive constant :math:`c`. For a larger
   alternative probability the lower-tail error decreases
   by stochastic monotonicity.

   For the lower bound choose the symmetric alternative
   :math:`\rho_0=\rho_1=\varepsilon`. The coordinate label is
   uniform under both hypotheses and is independent of the
   disagreement. Thus the full observation has the same
   relative entropy as the corresponding Bernoulli laws.
   With :math:`p=\eta+\Delta\le1/2`, the relative entropy
   from the null to the alternative is at most their
   chi-square divergence
   :math:`\Delta^2/[p(1-p)]\le2\Delta^2/(\eta+\Delta)`.
   Independence and the total-variation bound by relative
   entropy give the required lower bound. At
   :math:`\eta=1/2` the symmetric alternative instead gives
   exactly the null observable law.

With correct labels the site count is of order
:math:`1/\varepsilon`. For a fixed positive label error below
one half it grows quadratically in :math:`1/\varepsilon`.
Additional coordinate readings cannot improve this lower
bound when they can be simulated from the exact coordinate
and reveal no additional chart information. Independent
new proxy labels at the same site are a different observation
model.

Learning the error rate from reference labels
---------------------------------------------

Suppose the binary proxy error rate is unknown, with known
upper bound :math:`0<\eta_{\max}<1/2`. Each reference site
has a known true chart and supplies an independent proxy
reading through the same channel. Its disagreement is
Bernoulli with probability :math:`\eta`. A validation site
supplies the ordinary noisy label and observed coordinate.
This operation measures the label channel independently of
the candidate's omissions.

.. prf:proposition:: Separate reference and validation budgets
   :label: prop-unknown-binary-chart-error-budget

   Assume :math:`0<\varepsilon\le\eta_{\max}/4` and put
   :math:`d=(1-2\eta_{\max})\varepsilon`. At fixed error
   bounds strictly below one half, the testing problem can
   be solved uniformly in :math:`0\le\eta\le\eta_{\max}`
   with order :math:`\eta_{\max}/d^2` sites of each kind.
   Both the number of reference sites and the number of
   validation sites must separately have that order.

.. prf:proof::

   Subtract the reference disagreement frequency from the
   validation disagreement frequency. Its mean is zero
   under the null and at least :math:`d` under the alternative.
   At weighted omission :math:`\varepsilon`, both Bernoulli
   variances are at most :math:`\eta_{\max}+\varepsilon`.
   Applying Bernstein's inequality separately to the two
   sample frequencies controls both error probabilities with
   a threshold of :math:`d/2` with the stated sample sizes.
   Increasing the omitted mass only increases the validation
   disagreement probability, so it cannot increase the miss
   error at that threshold.

   For the validation lower bound, fix
   :math:`\eta=\eta_{\max}`. Reference readings then have
   the same distribution in both hypotheses. The previous
   binary lower bound gives the stated requirement on the
   validation count. For the reference lower bound, take a
   symmetric omitted fraction :math:`\varepsilon` at
   :math:`\eta_1=\eta_{\max}-2d`, and a null at
   :math:`\eta_0=\eta_1+(1-2\eta_1)\varepsilon`.
   By :math:`\varepsilon\le\eta_{\max}/4`, both rates
   are between :math:`\eta_{\max}/2` and
   :math:`\eta_{\max}`. The full validation distributions
   are identical because the disagreement probabilities
   coincide and are independent of the uniform coordinate.
   The reference rates differ by :math:`d(1+4\varepsilon)`.
   Their per-site relative entropy from :math:`\eta_1` to
   :math:`\eta_0` is at most a constant times
   :math:`d^2/\eta_{\max}` by the Bernoulli chi-square bound.
   The total-variation testing bound gives the reference
   requirement. With no references the pair is exactly aliased.

Replaying the identifiability and testing examples
--------------------------------------------------

.. code-block:: console

   python -m tools.risk_research.noisy_chart_labels_demo

The first example uses a singular channel. Charts one and two
produce distinct deterministic proxy labels, while chart three
uses an equally weighted mixture of the two labels. There are
two possible coordinates, retained by charts one and two
respectively. If chart three retains either coordinate, the
function is determined by the proxy observations even though
individual chart probabilities at a coordinate are not. If chart
three retains only the first coordinate, the replay gives two
exact observed laws with equal proxy-coordinate probabilities
and target omitted masses :math:`1/2` and :math:`13/30`.

For the binary testing experiment, the script evaluates the exact
binomial Neyman--Pearson test at size 0.05 with randomization at
the boundary and finds the smallest site count giving power at
least 0.8. The disagreement test is optimal for the symmetric
alternative and its power is monotone for every allowed omission
allocation. Thus these site budgets apply to the entire stated
binary alternative. The script also checks the exact rational
validation alias used in the reference lower bound.

.. list-table:: Exact site budgets for the binary fixture
   :header-rows: 1

   * - Proxy label error
     - Omission 0.020
     - Omission 0.005
   * - 0
     - 78
     - 311
   * - 0.01
     - 283
     - 3080
   * - 0.10
     - 2308
     - 35325
   * - 0.30
     - 20422
     - 325135
   * - 0.45
     - 382683
     - 6121282

.. _Natarajan et al.: https://proceedings.neurips.cc/paper/2013/hash/3871bd64012152bfb53fdf04b401193f-Abstract.html
