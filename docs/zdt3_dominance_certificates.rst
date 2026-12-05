Budgeted dominance certificates on ZDT3
=======================================

The `ZDT3 benchmark`_ has a disconnected Pareto front. It gives
a controlled setting for identifying which parts of an observed
response curve could contain Pareto points. The experiment compares
query policies under one objective-value oracle and a single budget.
It uses the efficient one-dimensional input slice of ZDT3.

The original problem over :math:`x\in[0,1]^{30}` minimizes

.. math::

   f_1=t=x_1,\qquad
   f_2=g-\sqrt{tg}-t\sin(10\pi t),\qquad
   g=1+\frac{9}{29}\sum_{i=2}^{30}x_i.

At each fixed :math:`t`, the derivative of :math:`f_2` with
respect to :math:`g` is :math:`1-\tfrac12\sqrt{t/g}\ge1/2`.
Thus every input outside the slice :math:`g=1` is dominated
by the slice point with that same :math:`t`. The benchmark
supplies the slice to both query policies. Each call evaluates
one input in it, with :math:`s=\sqrt t` as the available query
coordinate. The two coordinates of the response are
:math:`s^2` and :math:`F(s)=1-s-s^2\sin(10\pi s^2)`.
The experiment concerns certification on this supplied slice.

A limitation of the weighted-sum oracle
---------------------------------------

The point :math:`t=1/5` is Pareto efficient. For
:math:`0\le t\le1/10`, its predecessors satisfy
:math:`f_2(t)\ge1-\sqrt{1/10}-1/10>1-\sqrt{1/5}`.
For :math:`1/10\le t<1/5` the sine is nonpositive and
:math:`f_2(t)\ge1-\sqrt t>1-\sqrt{1/5}`. Successors
increase the first objective. Yet its outcome is strictly
above the segment connecting the feasible outcomes at zero
and :math:`1/4`, whose height at :math:`1/5` is 0.4.
It cannot minimize any nonzero nonnegative weighted sum of
the two objectives. With positive second-objective weight,
one endpoint of that segment strictly improves the weighted
value. With zero second-objective weight, zero is better.
Thus a weighted-sum scalarization oracle can omit a genuine
Pareto point even when its scalar solves are exact.

Certificates from a common value oracle
---------------------------------------

For an interval :math:`[a,b]` in the query coordinate,
:math:`F` is Lipschitz with constant bounded by
:math:`L_b=1+2b+20\pi b^3`. This follows by differentiating
in :math:`s` and bounding the two trigonometric factors.
Supply this Lipschitz bound to both designs. With values at
both endpoints, a lower bound over the interval is

.. math::

   \ell_{ab}=\frac{F(a)+F(b)-L_b(b-a)}2.

At any interval point, both endpoint Lipschitz cones hold,
and the maximum of their two lower bounds is at least their
average :math:`\ell_{ab}`. Let :math:`u_a` be the smallest
queried value at a location up to :math:`a`. When
:math:`\ell_{ab}>u_a`, a queried input dominates every input
in that interval. This certificate also applies to noisy
values if lower endpoint bounds and upper witness bounds hold
simultaneously, using those bounds in the inequality.

At an evaluated endpoint :math:`x`, take the smallest of the
lower bounds for all earlier intervals, including the observed
value at zero. A certified dominated interval can be skipped
when forming this lower bound on the prefix minimum, because its
strictly better queried witness was already in the prefix. The
difference between :math:`F(x)` and this prefix lower bound
upper-bounds the gap in the second objective to the best input
with first objective at most :math:`x^2`. A small bound gives
an approximate Pareto certificate in that objective difference.

The adaptive policy queries the midpoint of the uncertified
interval with largest :math:`L_b(b-a)`. This reduces the
largest local Lipschitz uncertainty among intervals that can
still contain efficient points. The fixed baselines query
uniformly in :math:`t` or :math:`s`. Each budget includes both
endpoint calls. The same evaluator and certificates are used
for all three. No derivative or critical-point calculation
is available to the query policies.

Replaying the comparison
------------------------

.. code-block:: console

   python -m tools.risk_research.zdt3_dominance_certificates_demo

The script computes a separate numerical reference by isolating
critical points and solving for re-entry below previous minima.
The closures of the five Pareto input intervals are approximately
:math:`[0,0.083002]`, :math:`[0.182229,0.257762]`,
:math:`[0.409314,0.453882]`, :math:`[0.618397,0.652512]` and
:math:`[0.823332,0.851833]`. The re-entry endpoint on each later
interval is tied in the second objective with a point of smaller
first objective. The script checks that certified dominated
intervals have no positive-length overlap with this reference.

The reported fraction is measured in the original input
coordinate :math:`t`. The component count records how many true
components have a queried point whose second-objective gap is
certified at most 0.025. The true intervals are used to score
those queries. A certified dominated open interval in each of the
four interior gaps is reported separately.

.. list-table:: Equal-cost comparisons of the two strongest designs
   :header-rows: 1

   * - Calls
     - Uniform in :math:`t`, dominated share
     - Adaptive, dominated share
     - Uniform in :math:`t`, represented components
     - Adaptive, represented components
   * - 33
     - 0.55326
     - 0.61885
     - 1
     - 1
   * - 65
     - 0.76606
     - 0.75242
     - 3
     - 4
   * - 129
     - 0.85117
     - 0.89438
     - 4
     - 5
   * - 257
     - 0.90437
     - 0.94308
     - 5
     - 5
   * - 513
     - 0.93629
     - 0.96385
     - 5
     - 5

With 129 calls, all three methods certify some part of every
interior gap. Adaptive querying first represents all five components
at that budget. At budget 65 the uniform-in-:math:`t` design certifies
slightly more dominated length. The study gives a baseline for
comparing structural probing with queries that only reduce fitting
error on an already accepted component.

A query bound for level-by-level pruning
----------------------------------------

For a general :math:`L`-Lipschitz objective curve with increasing
first objective, let :math:`m(s)=\min_{u\le s}F(u)` and
:math:`g(s)=F(s)-m(s)`. Start with both domain endpoints.
On each dyadic level discard intervals with a strict domination
certificate, and query only the midpoint of every surviving
interval. After reaching mesh :math:`h=2^{-J}`, any point with
:math:`g(s)>4Lh` lies in an interval with a domination
certificate. Write :math:`|A|` for Lebesgue measure in the
query coordinate. The number of queries needed is bounded by

.. math::

   2+\sum_{j=0}^{J-1}2^j\left|
      \left\{s:g(s)\le4L2^{-j}\right\}\right|.

To prove this, consider a surviving leaf :math:`[a,b]` at a
completed mesh level, and write :math:`u_a` for the best measured
prefix value. A prefix minimizer is either already queried or lies
in an active leaf, because a discarded interval had an earlier
queried witness strictly below all its values. Querying all
endpoints of active leaves at this level ensures
:math:`u_a\le m(a)+Lh`. Also :math:`m(a)\le m(s)+Lh` for
:math:`s\in[a,b]`: a lower value newly attained between
:math:`a` and :math:`s` cannot differ from :math:`F(a)` by
more than :math:`Lh`. The endpoint lower bound on the cell is
at least :math:`F(s)-3Lh/2`. Hence the cell is certified if it
contains any point with gap greater than :math:`4Lh`. Every
surviving leaf at that level therefore lies entirely in the
displayed small-gap set. The query bound follows by counting
their disjoint interiors and charging one midpoint per leaf.

At each level the pruned schedule certifies the same union of
intervals as the full dyadic grid, provided the Lipschitz constants
on children are at most their parent's bound. An interval certified
at a coarse level remains certified under further subdivision.
For example, the midpoint value is at least the right endpoint
value minus half the parent Lipschitz width, so the left child's
lower bound is at least the parent's. The analogous argument
holds for the right child. Any new value measured inside a
certified interval is above the earlier witness and cannot improve
later measured prefix minima. Induction therefore gives the same
certificates outside those intervals in both schedules. In the
ZDT3 replay, depth nine gives the same certified dominated share
of 0.92380 at 298 queries with pruning and 513 on the full grid.

If the measure of the small-gap set at tolerance :math:`u` is
at most :math:`\lambda+C u^\beta` down to small :math:`u`, the
bound at mesh :math:`h` is of order :math:`\lambda/h` plus
:math:`h^{\beta-1}` for :math:`0<\beta<1`, or plus
:math:`\log(1/h)` when :math:`\beta=1`, at fixed :math:`L,C`.
For :math:`\beta>1` the additional term is bounded. The level
schedule and the priority schedule used in the equal-cost
comparison are distinct adaptive policies. The same script
reports the level schedule separately.

Noise-calibrated structural queries
-----------------------------------

A second replay adds independent Gaussian noise to the second
objective, with known standard deviation :math:`\sigma`. The
first objective is still the supplied input coordinate squared.
At a site with :math:`n` readings, the confidence radius is

.. math::

   r_n=\sigma\sqrt{2\log(2B^2/\alpha)/n},

where :math:`B` is the total reading budget. At most :math:`B`
sites can be opened, and each can be measured at most :math:`B`
times. Conditional on opening a site, its fresh errors are
independent of past decisions. Preassign the possible readings
at that site. A union bound over the opening index and the
sample count then covers every live interval with probability
at least :math:`1-\alpha`, including under adaptive revisits.

Replace the endpoint values in the interval lower certificates
by their lower confidence endpoints and use the minimum queried
upper endpoint as the domination witness. For a query's
approximate Pareto certificate, replace its value by its upper
confidence endpoint. The adaptive policy ranks uncertified
intervals by their geometric width contribution
:math:`L_b(b-a)` plus the endpoint confidence radii. It bisects
when the geometric term exceeds the sum of the two radii and
otherwise remeasures the endpoint with the larger radius.

.. code-block:: console

   python -m tools.risk_research.noisy_zdt3_dominance_demo

With 512 calls per run, noise standard deviation 0.005 and 40
runs, the median certified dominated shares were 0.82086 for
uniform single readings, 0.80426 for uniform sites with four
readings each, and 0.84929 for the adaptive policy. The median
numbers of represented components at tolerance 0.06 were four,
five and five. The adaptive policy used a median of 257 distinct
sites. The replay recorded no false exclusions across the three
policies. These comparisons use the same simultaneous confidence
rule and count all reads, including revisits.

.. _ZDT3 benchmark: https://sop.tik.ee.ethz.ch/download/supplementary/testproblems/zdt3/index.html
