Risk-based decisions at a candidate seam
=========================================

This chapter proceeds from membership-based structural decisions in
:doc:`gap_query_design` to an edit that changes the fitted geometry.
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
   seam values :math:`\theta_L,\theta_R`. Use fixed positive counts
   at all endpoints, with seam counts :math:`n_L,n_R`. Errors
   have mean zero, common positive variance :math:`\sigma^2` and
   are independent. Give the uniform evaluation measures on the
   charts positive weights :math:`w_L,w_R` summing to one.
   Write :math:`d=\theta_R-\theta_L` and :math:`n=n_L+n_R`.
   The integrated prediction risk of ordinary least squares after
   joining minus that after splitting is

   .. math::

      \frac{d^2}{3}
          \frac{w_L n_R^2+w_R n_L^2}{n^2}
      -\frac{\sigma^2}{3}
          \left(\frac{w_L}{n_L}+\frac{w_R}{n_R}
                 -\frac{1}{n}\right).

   In particular, for equal seam counts :math:`n_L=n_R=m`,
   a join gives smaller risk exactly when
   :math:`|d|<\sigma\sqrt{2/m}`; at equality the risks agree.

.. prf:proof::

   The seam basis has squared uniform integral :math:`1/3` on
   each chart. With split controls the seam estimates are the two
   sample means and contribute only variance. With joined controls
   the common estimate is the average of all seam readings, so
   its variance is :math:`\sigma^2/n`. Its biases in the two
   fitted seam controls are :math:`dn_R/n` and
   :math:`-dn_L/n`. The other endpoint sample means are unchanged
   and independent of either seam fit, so their squared contributions
   cancel in the difference. Summing the two chart integrals proves
   the formula. Equal counts reduce it to
   :math:`d^2/12-\sigma^2/(6m)`.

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
   :math:`|\hat d-d|\geq\rho`, which has probability at most
   :math:`2\exp(-r\rho^2/(4\sigma^2))`.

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


Several candidate joins
-----------------------

Consider :math:`J` labeled affine interval charts, each with one
designated endpoint. A fixed order of the designated endpoints
specifies the allowed edits. A partition into contiguous groups pools
the designated endpoint controls within each group. Every outer
endpoint remains separate. The chart evaluation weights
:math:`w_i>0` sum to one, and the designated endpoint counts
:math:`n_i>0` are fixed. The ordering is a constraint on permitted
identifications, rather than a geometric ordering estimated from the
data. As in :prf:ref:`thm-seam-pooling-risk`, errors at all
fixed observation rows are independent, centered, and have common
variance :math:`\sigma^2`.

.. prf:theorem:: Globally optimal joins in an ordered family
   :label: thm-seam-ordered-partition

   For a group :math:`G`, write :math:`W_G=\sum_{i\in G}w_i`,
   :math:`n_G=\sum_{i\in G}n_i`, and
   :math:`\bar\theta_G=\sum_{i\in G}n_i\theta_i/n_G`,
   where :math:`\theta_i` is the true designated endpoint
   mean. The integrated risk contribution of that group is

   .. math::

      C(G)=\frac13\left[
        \frac{\sigma^2W_G}{n_G}
        +\sum_{i\in G}w_i(\theta_i-\bar\theta_G)^2
      \right].

   An oracle knowing the endpoint means minimizes the risk using
   :math:`F(0)=0` and
   :math:`F(j)=\min_{0\leq i<j}
   \{F(i)+C(\{i+1,\ldots,j\})\}`. Prefix sums compute the group
   costs in constant time per group, so the optimum requires
   :math:`O(J^2)` operations.

.. prf:proof::

   The common estimate in a group is the sample-count weighted
   mean of its endpoint estimates. It has variance
   :math:`\sigma^2/n_G` and expectation :math:`\bar\theta_G`.
   In the evaluation of each labeled chart only its own
   designated endpoint contributes this pooled error, with
   squared basis integral :math:`1/3`. Its outer endpoint
   estimate is independent and centered, so contributes a fixed
   additive risk. This proves additivity over groups.
   The optimal prefix must have a final contiguous group,
   giving the recurrence by considering all its possible starts.
   Group cost uses sums of :math:`n_i,n_i\theta_i,w_i,w_i\theta_i`
   and :math:`w_i\theta_i^2`, each available from prefix sums.

Greedy adjacent merging can fail even with equal counts and evaluation
weights. For four endpoints take one observation at each, unit noise
variance and means :math:`(0,3/4,5/4,2)`. Scale costs by 12, so that
each group costs one plus its unweighted sum of squared deviations
from its mean. The middle pair has the unique largest initial gain
:math:`7/8`, versus :math:`23/32` for either outer pair. The
best partition that retains this first join has scaled cost
:math:`67/24`, attained by joining one neighboring endpoint next.
The optimum instead consists of the two outer pairs and costs
:math:`41/16`. A locally optimal join can therefore rule out the
best combination of edits.

For an independent pilot, suppose simultaneous endpoint confidence
intervals are centered at :math:`\hat\theta_i` with radii
:math:`u_i`. For each group form the pooled center
:math:`\bar{\hat\theta}_G` and use radius
:math:`u_i+\sum_{j\in G}n_j u_j/n_G` around
:math:`\hat\theta_i-\bar{\hat\theta}_G`
to bound its bias in chart :math:`i`. The minimum and maximum
squared values in each interval give additive lower and upper
bounds on each group cost. On the simultaneous coverage event,
these bounds apply to every candidate partition. Certify a
partition only if its upper bound lies below the smallest lower
bound among competitors. The lower-bound recurrence can exclude
the chosen partition by tracking whether any selected group
differs from its groups. If certification fails, a bound on
the chosen partition's excess risk is its upper endpoint minus
the smallest lower bound over all partitions. The geometry fit
uses fresh data after this decision.

Allocating pilots across independent seams
------------------------------------------

Let there be :math:`J` disjoint pairs of labeled charts. Each
pair has one candidate seam, with a crossing threshold
:math:`t_j>0` determined from its fixed future fitting counts.
Set :math:`d_j` to the true seam difference and
:math:`\rho_j=||d_j|-t_j|` to its distance from the edit
threshold. Within seam :math:`j`, the pilot observations are
Gaussian with known variance :math:`\sigma_j^2>0` at either of
its endpoints. All pilot errors are independent, including across
seams. Charge one per observation. In this model a pilot can spend
more on seams whose prediction-risk comparison is harder to decide.

.. prf:theorem:: Budget for simultaneously certifying independent seams
   :label: thm-seam-adaptive-pilot

   For :math:`0<\delta\leq1/4`, there is an adaptive pilot that,
   at any hard budget, makes no incorrect reported edit with
   probability at least :math:`1-\delta`. If :math:`\rho_j>0`
   for every seam, define

   .. math::

      b_j=\min\left\{2^s:s\in\mathbb Z_{\geq0},\
         \rho_j>4\sigma_j
           \sqrt{\frac{\log(4J(s+1)^2/\delta)}{2^s}}\right\}.

   A hard budget of :math:`2\sum_j b_j` suffices to report every
   edit correctly on the same event. If the budget is smaller,
   any uncertified edit can be reported unresolved.

   For a lower bound, fix margins :math:`0<\rho_j<t_j` and
   require every edit to be correct with probability at least
   :math:`1-\delta` whenever each
   :math:`|d_j|\leq t_j-\rho_j` or
   :math:`|d_j|\geq t_j+\rho_j`. This success requirement includes
   reporting all edits. Every such policy with hard budget :math:`B`
   satisfies

   .. math::

      B\geq 2\,\operatorname{kl}(1-\delta,\delta)
              \sum_{j=1}^J \frac{\sigma_j^2}{\rho_j^2}.

.. prf:proof::

   Take pairs, one reading per side, at each unresolved seam.
   Check seam :math:`j` at cumulative pair counts
   :math:`r_s=2^s`. For its observed mean difference
   :math:`\hat d_{j,s}`, use the confidence radius

   .. math::

      u_{j,s}=2\sigma_j
          \sqrt{\frac{\log(4J(s+1)^2/\delta)}{r_s}}.

   One may expose the data as infinite independent sequences per
   endpoint and only reveal the required prefixes. The Gaussian
   tail bound at every deterministic prefix bounds its failure
   probability by :math:`\delta/(2J(s+1)^2)`. Summing over
   :math:`j,s` gives simultaneous coverage with probability at
   least :math:`1-\delta`. On this event, make an edit only when
   the absolute-value image of the confidence interval lies
   strictly on one side of :math:`t_j`. A margin greater than
   :math:`2u_{j,s}` ensures certification at that look.

   Allocate pairs in rounds, raising the cumulative count of
   each unresolved seam to the next look and skipping all
   certified seams. At a hard cutoff, stop before using a pair
   that would exceed the budget. On the coverage event no seam
   needs more than :math:`b_j` pairs, so the given total
   guarantees completion. With a smaller budget, the same
   simultaneous event protects every decision actually made.

   For necessity, take as reference the configuration in which
   every seam difference is :math:`t_j-\rho_j`, with the two
   means centered around zero. For alternative :math:`j`,
   raise this seam difference to :math:`t_j+\rho_j`, also
   centered, and leave the other seam means fixed. Each
   pilot query at seam :math:`j` changes its Gaussian mean
   by magnitude :math:`\rho_j`. Queries at other seams supply
   zero relative entropy for this pair of configurations.
   If :math:`K_j` is the number of observations of the reference
   at seam :math:`j`, the chain rule and data processing on
   reporting the correct reference edit there give

   .. math::

      \frac{\rho_j^2}{2\sigma_j^2}\mathbb E_0[K_j]
          \geq \operatorname{kl}(1-\delta,\delta).

   Here reporting unresolved counts toward failure for the
   stated complete-output requirement. Sum over seams, use
   :math:`\sum_j K_j\leq B` pathwise and rearrange.

Under the same radii and simultaneous event, equal allocation
can ensure certification by assigning at least :math:`\max_j b_j`
pairs to every seam. The adaptive sufficient budget uses the sum
instead of that maximum times the number of seams. Both budgets
are for the independent pilot, so fitting observations can be drawn
fresh after its cutoff. The ordered partition model in
:prf:ref:`thm-seam-ordered-partition` can create overlapping
candidate joins. The independent-seam argument does not give
a budget bound for selecting among those full partitions.


Pilot allocation for a set of competing partitions
--------------------------------------------------

The ordered-join costs in :prf:ref:`thm-seam-ordered-partition`
are functions of the endpoint mean vector :math:`\theta`. Write
each admissible partition's risk as :math:`Q_P(\theta)`, including
the same future fitting counts for all comparisons. A first pilot
may provide a rectangular confidence box
:math:`\mathcal B=\prod_i [l_i,h_i]`. A second independent pilot
can use the box to spend more on comparisons sensitive to the
unknown coordinate. Work with any finite set :math:`\mathcal P`
of candidate partitions fixed before the second pilot. If it is
chosen through the first-stage bounds, require that the retained
set contain an optimum on the first-stage coverage event.

.. prf:proposition:: An optimal allocation for a uniform risk-gap bound
   :label: prop-seam-pilot-box-allocation

   Define

   .. math::

      a_i=\max_{P,Q\in\mathcal P}
                 \sup_{z\in\mathcal B}|\partial_i(Q_P-Q_Q)(z)|.

   In the second pilot use :math:`m_i\geq1` fresh observations
   at each endpoint with :math:`a_i>0`; their independent Gaussian
   errors have known variances :math:`\sigma_i^2>0`. Clip the
   sample means coordinatewise to :math:`\mathcal B` and call
   the resulting vector :math:`\tilde\theta`. For a coordinate
   of zero sensitivity choose any value in its interval. If
   :math:`\theta\in\mathcal B`, conditional on the first pilot,
   with probability at least :math:`1-\delta` every risk-gap
   estimate has absolute error at most

   .. math::

      E(m)=\sqrt{2\log(2J/\delta)}
                      \sum_{i:\,a_i>0}\frac{a_i\sigma_i}{\sqrt{m_i}},

   where :math:`J` counts all designated endpoints. Selecting
   a minimizer of :math:`Q_P(\tilde\theta)` over the retained
   candidates gives excess true risk at most :math:`E(m)` on
   the same event. If the best true partition is unique in the
   candidate set with risk margin greater than :math:`E(m)`,
   the selected partition equals it.

   For a fixed second-stage budget :math:`T` on the
   positive-sensitivity endpoints, the continuous relaxation with
   positive real counts and no lower floors assigns

   .. math::

      m_i
      =T\,\frac{(a_i\sigma_i)^{2/3}}
                 {\sum_{j:\,a_j>0}(a_j\sigma_j)^{2/3}}.

   With positive integer counts, the exact minimizer of this bound
   starts from one row per positive-sensitivity endpoint and
   assigns the remaining rows by decreasing marginal reductions
   of :math:`a_i\sigma_i/\sqrt{m_i}`.

.. prf:proof::

   Conditional on the first pilot, the second counts are fixed.
   The Gaussian tail bound and a union bound ensure absolute
   errors at most
   :math:`\sigma_i\sqrt{2\log(2J/\delta)/m_i}` simultaneously.
   Clipping to the box does not enlarge these errors when the
   truth belongs to the box. The segment between :math:`\theta`
   and :math:`\tilde\theta` lies in the box, and integrating
   each derivative along that segment gives the uniform error
   bound. The coordinates with zero sensitivity contribute
   zero regardless of their estimated values. Apply the bound
   to the risk difference between a selected partition and a
   true minimizer. That difference is nonpositive at
   :math:`\tilde\theta`, so its true value is at most
   :math:`E(m)`. The margin implication follows.

   Put :math:`c_i=a_i\sigma_i>0`. Strict convexity
   of :math:`c_i m_i^{-1/2}` and the multiplier equation
   :math:`c_i/(2 m_i^{3/2})=\lambda` give the continuous
   optimum. For the integer optimum the marginal gains are
   :math:`c_i(m^{-1/2}-(m+1)^{-1/2})`, strictly decreasing in
   :math:`m` for each coordinate. Choosing the largest
   available gain respects these prefixes and maximizes the
   total reduction.

If all sensitivities vanish, every risk gap is constant throughout
the confidence box and the second pilot is unnecessary for this bound.
For an observable check on an instance with positive sensitivities,
compare the selected partition to the closest competitor at
:math:`\tilde\theta`: an estimated margin greater than
:math:`E(m)` certifies the selection at the stated confidence.
The objective minimized here is the simultaneous error bound.
The fitting allocation can still be chosen from its own risk formula
and must use observations collected independently of both pilots.


For example, if the three coefficients :math:`a_i\sigma_i` are
:math:`8,1,1` and :math:`T=24`, the continuous optimum is
already integral at counts :math:`16,4,4`. Omitting the common
confidence factor, its bound is :math:`3`, while equal counts give
:math:`5/\sqrt{2}`. The coefficients here specify the sensitivity
bound of a pilot design.

Directional comparison of two partitions
-----------------------------------------

For two fixed candidates, a fresh Gaussian pilot can use the
direction of their risk difference. Let the gap as a function
of the endpoint means be quadratic with symmetric matrix
:math:`H`, so that its expansion at a first-pilot estimate
:math:`\theta_0` is

.. math::

   g(\theta)=g(\theta_0)+a^\top(\theta-\theta_0)
                 +(\theta-\theta_0)^\top H(\theta-\theta_0),
   \qquad a=\nabla g(\theta_0).

This expansion applies directly to the risk difference of two
ordered partitions evaluated at the same fitting counts.

.. prf:proposition:: Allocating a Gaussian pilot for a directional gap
   :label: prop-seam-directional-pilot

   Conditional on the first pilot, suppose the true means satisfy
   :math:`|\theta_i-\theta_{0,i}|\leq u_i` and put
   :math:`B=\sum_{i,j}|H_{ij}|u_i u_j`. Sample each endpoint with
   :math:`a_i\neq0` independently :math:`m_i\geq1` times.
   The Gaussian errors have mean zero and known variances
   :math:`\sigma_i^2`. With :math:`\hat\theta_i` denoting a fresh
   sample mean, estimate the gap by

   .. math::

      \hat g=g(\theta_0)+\sum_{i:a_i\ne0}a_i(\hat\theta_i-\theta_{0,i}).

   Conditional on the first pilot, with probability at least
   :math:`1-\delta` the true gap lies in

   .. math::

      [\hat g-B-zs,\ \hat g+B+zs],\qquad
      s^2=\sum_{i:a_i\ne0}\frac{a_i^2\sigma_i^2}{m_i},
      \qquad z=\Phi^{-1}(1-\delta/2),

   where :math:`\Phi` is the standard Gaussian distribution
   function. Its sign can be certified whenever this interval
   excludes zero. For a fixed second-stage budget, the continuous
   relaxation without count floors uses :math:`m_i` proportional to
   :math:`|a_i|\sigma_i`, and the exact integer width minimum
   uses the marginal rule for the reciprocal costs
   :math:`a_i^2\sigma_i^2/m_i`.

.. prf:proof::

   The quadratic remainder is bounded by :math:`B` on the
   centered box. The deviation of the linear estimate from
   its expectation is centered Gaussian with variance
   :math:`s^2`, by independence. Adding the normal confidence
   radius to the deterministic remainder bound proves the
   interval. The remainder bound is fixed by the first pilot.
   The continuous variance minimum follows from
   Cauchy--Schwarz, with equality for the stated proportions.
   Exact integer allocation follows from the decreasing
   marginal gains of each reciprocal term. These minima apply
   on the active endpoints; when none are active the interval
   uses only the deterministic remainder.

The confidence box and directional allocation objectives weight pilot
counts differently. With :math:`|a_i|\sigma_i=(8,1,1)` and
24 observations, the directional variance at equal counts is
:math:`33/4`. At the integer optimum :math:`(20,2,2)` it is
:math:`21/5`, while the simultaneous-bound design
:math:`(16,4,4)` gives :math:`9/2`. The directional interval
also includes the remainder :math:`B`. Thus the comparison of
acquisition strategies can account separately for uncertainty in
the direction itself from the first pilot and noise in the fresh
observations.

Reproducible three-chart benchmark
----------------------------------

Compare joining all three declared endpoints against keeping them
all separate. Use equal evaluation weights, two fitting rows per
endpoint including each outer endpoint, and fitting noise variance
one. The join-minus-split risk is
:math:`(\sum_i(\theta_i-\bar\theta)^2-1)/9`.
The three centered directions
:math:`(-2,1,1),(-1,0,1),(-1,-1,2)` are normalized to unit length
and scaled by each of
:math:`0.25,0.65,0.90,1.10,1.40,2,3`. Pilot noise standard
deviations are :math:`(0.5,1,2)`.
The protocol uses no tuning cases. The first pilot and second
confidence calculation each have error allowance :math:`0.025`.
If a comparison is unresolved, use the split fit for the risk
evaluation and record the lack of certification.

Run from the repository root to reproduce the estimates.

.. code-block:: bash

   python -m tools.risk_research.seam_pilot_benchmark --seed 104729 --replicates 1000

The run uses 1,000 independent trials per truth vector per budget,
21,000 trials per method and budget. Paired methods share the first
pilot and the standardized second-stage noises within a trial.
The first pilot uses 32 or 128 rows per designated endpoint,
followed by 48 or 96 second-pilot rows, respectively. Both total
budgets include the same twelve fitting rows. The mean excess risk
is evaluated exactly conditional on the selected fit for each trial,
so no fitting-noise simulation is needed.

.. list-table:: Certification and mean excess risk
   :header-rows: 1

   * - Total rows
     - Second pilot
     - Certified
     - Wrong certificates
     - Excess risk
   * - 156
     - Box, equal
     - 1.31%
     - 0
     - 0.02706
   * - 156
     - Box, sensitivity allocation
     - 2.00%
     - 0
     - 0.02706
   * - 156
     - Directional, equal
     - 14.16%
     - 1
     - 0.02702
   * - 156
     - Directional, sensitivity allocation
     - 17.17%
     - 0
     - 0.02702
   * - 492
     - Box, equal
     - 12.31%
     - 0
     - 0.02706
   * - 492
     - Box, sensitivity allocation
     - 14.07%
     - 0
     - 0.02706
   * - 492
     - Directional, equal
     - 40.30%
     - 3
     - 0.01233
   * - 492
     - Directional, sensitivity allocation
     - 45.01%
     - 2
     - 0.01100

In this family, sensitivity allocation increases the certification
rate within both interval constructions. At the smaller budget the
gain rarely changes which fit is used, and the mean excess risk is
similar. At the larger budget the directional comparison also reduces
mean excess risk under the declared fallback. Cases whose risk gap is
near zero often remain unresolved. These are finite experimental
comparisons for the specified truth and noise settings.

.. _preliminary pooling problem: https://mavmatrix.uta.edu/math_technicalpapers/1/
