Queries for interval topology
=============================

How much of a query budget must go to detecting a topological feature
before the learner can spend the rest on geometric fitting? Start with an
exact membership oracle on the unit interval. Its unknown support is either
the whole interval or the complement of one open gap. This isolates
discovery cost from boundary localization and fitting cost.

.. prf:theorem:: Exact minimax error for one-gap detection
   :label: thm-one-gap-query-minimax

   Let :math:`0<w<1` and let :math:`K` be either :math:`[0,1]` or
   :math:`[0,a]\cup[b,1]`, where :math:`0\le a<b\le1` and
   :math:`b-a\ge w`. A singleton component at either endpoint is allowed.
   Each query at :math:`x\in[0,1]` returns :math:`\mathbf{1}_K(x)` exactly.
   For an integer budget :math:`n\ge0`, let :math:`m=\lfloor1/w\rfloor`
   and :math:`k=\min(n,m)`. The minimax probability of reporting the
   wrong number of components, over randomized adaptive procedures using at
   most :math:`n` queries, is

   .. math::
      :label: one-gap-minimax-error

      \frac{m-k}{2m-k}.

   The smallest deterministic budget for exact recovery of the component
   count is :math:`m`. With zero false positives, the optimal worst-case
   miss probability is :math:`1-k/m`.

.. prf:proof::

   Use the null support :math:`[0,1]` and the :math:`m` alternatives whose
   gaps are :math:`((j-1)w,jw)` for :math:`1\le j\le m`. For each fixed
   random seed, run the procedure on the null. Until the first query inside
   an alternative's gap, that alternative produces the same transcript
   and follows the same query path as the null. The null path can hit at
   most :math:`k` disjoint open gaps. If the null decision is correct, the
   procedure misses at least :math:`m-k` alternatives on that seed. Let
   :math:`p` be the probability of a false positive on the null. Averaging
   over the seeds and alternatives gives a worst-case error of at least
   :math:`\max\{p,(1-p)(1-k/m)\}`. Minimizing this expression gives
   :math:`p=(m-k)/(2m-k)`. With :math:`p=0`, the same argument gives
   the one-sided lower bound.

   The :math:`m` grid points :math:`i/(m+1)` for :math:`1\le i\le m`
   hit every allowed gap because their largest spacing with the endpoints is
   :math:`1/(m+1)<w`. Query a uniformly chosen subset of size :math:`k`.
   Each grid point is selected with probability :math:`k/m`, so a gap is
   hit with probability at least :math:`k/m`. Report two components after
   a hit. Otherwise report two components with probability :math:`p`.
   The false-positive probability is :math:`p` and the miss probability
   is at most :math:`(1-p)(1-k/m)`. Taking the minimizing :math:`p`
   proves the randomized claim, and taking :math:`p=0` attains the
   one-sided bound. Querying all :math:`m` grid points gives the
   deterministic guarantee, and the lower bound rules it out below
   :math:`m`.

.. prf:corollary:: Boundary localization after discovery
   :label: cor-one-gap-boundary-localization

   With the same oracle, let :math:`0<\eta<1`. At most
   :math:`m+2\lceil\log_2(1/\eta)\rceil` queries suffice to recover the
   component count and, when there is a gap, to bracket both boundaries
   in intervals of length at most :math:`\eta`.

.. prf:proof::

   Begin with the deterministic discovery grid. If an interior point
   :math:`x` in the gap is found, the known support points 0 and 1 give
   brackets :math:`[0,x]` and :math:`[x,1]`. Membership is monotone on
   each bracket. Each bisection halves one bracket and preserves the
   boundary it contains. Neither initial bracket is longer than one.

Implications for fitting
------------------------

With no positive lower bound on gap width, the minimax error for every
finite query budget is :math:`1/2`, by sending :math:`w` to zero in
:eq:`one-gap-minimax-error` and comparing with a fair random guess. Once a
gap is found, the localization corollary gives a different cost scale.
Exact membership queries permit asking about a location absent from a fixed
point cloud. Metric-graph reconstruction from random samples has its own
observation and separation assumptions.
See `Aanjaneya et al.`_ and `Lecci, Rinaldo and Wasserman`_ for that setting.

The existing finite-design result gives a fitting cost after structure
acquisition. For example, let the membership transcript select the charts
and fitting coordinates, then collect fresh observations on those coordinates.
On transcripts that yield a correctly specified space with full-rank
proper blocks, the conditional mean squared fitting error is
:eq:`finite-design-skeleton-risk` if the fresh errors satisfy the theorem
conditional on the transcript and the design. Averaging the right-hand side
over any event of such transcripts gives the mean fitting error conditional
on that event. This uses the law of total expectation and includes selection
of the evaluation Gram when the transcript determines the domain or measure.
The formula does not price incorrect chart selection or boundary
approximation. A fitted chart endpoint chosen inside a localization bracket
can incur approximation error even when the component count is correct.

Research checkpoint
-------------------

The exact noiseless discovery curve is a benchmark for acquisition policies
under membership access. An exact rational check enumerated grid hit sets at
and between boundary crossings for all 128 distinct widths with denominator
at most 21 and discovery budget at most 10. It checked the error formula
for budgets from zero through one above the discovery budget, giving 551
width-budget pairs. It also checked 1,052 instances of two-sided bisection
after eight halvings on each side against known endpoints.

The next question is how to divide a finite budget
between discovery, localization, and fitting when the evaluation oracle
returns noisy responses or erroneous membership labels. For an initial
experiment, keep width and noise explicit and compare coverage-first and
local-refinement policies at equal cost. Score topology error and boundary
error separately. Evaluate prediction error on a common measure using
:prf:ref:`thm-finite-design-skeleton-risk` where its hypotheses hold, and
the fixed-design bias result :prf:ref:`thm-finite-design-skeleton-bias`
where an approximate chart family is used with known coordinates.
When coordinates are latent, use the local small-noise theory only on the
topology and incidence regimes it covers.

.. _Aanjaneya et al.: https://geometrica.saclay.inria.fr/team/Marc.Glisse/publications/graph/ijcga.pdf
.. _Lecci, Rinaldo and Wasserman: https://www.jmlr.org/papers/v15/lecci14a.html
