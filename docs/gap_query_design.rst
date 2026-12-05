Budgeted gap detection and geometry
=====================================

This chapter uses an explicit membership oracle for the structural
decision in :doc:`research_program`. It gives an exact finite-budget
benchmark for presence of a gap and the cost of reserving observations
for geometry. Each query costs one, including queries in a gap.

Noiseless membership at finitely many candidates
-------------------------------------------------

Fix :math:`M\geq1` known, pairwise disjoint open intervals strictly
inside :math:`[0,1]`. Write :math:`H_0` for full support and
:math:`H_i` for the support obtained by removing candidate interval
:math:`i`. The oracle tells whether a query coordinate belongs to the
support. Any accompanying geometry observations have the same joint
law for queries outside the removed interval, in the sense that the
oracle histories can be coupled to agree up to the first query in it.
For example, the same regression function and noise law on the
retained support have this property. A decision reports whether the
support is connected, with no abstention in this benchmark.

.. prf:theorem:: Exact worst-case error for a fixed search budget
   :label: thm-gap-query-minimax

   With a hard budget of :math:`k` queries, including adaptive and
   randomized policies, let :math:`q=\min(k/M,1)`. The minimum
   worst-case probability of deciding incorrectly is

   .. math::

      e_k=\frac{1-q}{2-q}.

   For a target error probability :math:`0\leq\delta\leq1/2`, the
   smallest hard budget is
   :math:`\lceil M(1-2\delta)/(1-\delta)\rceil`.

.. prf:proof::

   Run the policy under :math:`H_0`, including its own randomization
   and any geometry noise. If it decides connected with probability
   :math:`1-\alpha`, its error under :math:`H_0` is
   :math:`\alpha`. On a realized connected-decision transcript,
   at most :math:`k` candidate intervals contain any query.
   For each untouched candidate, coupling gives the same transcript
   and connected decision under that alternative. Thus the average
   miss probability under :math:`H_1,\ldots,H_M` is at least
   :math:`(1-q)(1-\alpha)`. Minimizing the maximum of this lower
   bound and :math:`\alpha` gives :math:`e_k`.

   Probe one interior point of each of :math:`\min(k,M)` distinct
   candidates drawn uniformly without replacement. At the first
   absence reply, report disconnected. If all replies are present,
   report disconnected with probability :math:`e_k`. Each alternative
   is queried with probability :math:`q`. Hence the false-positive
   probability is :math:`e_k` and every miss probability is
   :math:`(1-q)(1-e_k)=e_k`. The budget threshold follows by solving
   :math:`e_k\leq\delta`.

Only the hit certifies a particular gap. The randomized terminal
decision on an all-present history is a binary decision, so no claim
about the identity or endpoints of a gap follows from that decision.
If false declarations of a gap are forbidden altogether, the
minimum worst-case miss probability is :math:`1-q`, using the same
argument with :math:`\alpha=0`.

Independent geometry fits from the remaining budget
---------------------------------------------------

For a geometry benchmark, assume a common unknown affine function on
the ambient interval, restricted to the support for observations.
Give two always-present coordinates, zero and one, to the fitting
stage. The fit uses fresh endpoint observations with independent
centered errors of variance :math:`\sigma^2`; it discards any
geometry responses during the structural search. Evaluate the affine
estimate for its underlying function on the full ambient interval.
Record the binary structural loss separately. This declares a
common geometry measure and makes the extrapolation target explicit.

.. prf:proposition:: Geometry risk after stopping at the first gap hit
   :label: prop-gap-query-geometry-budget

   Let :math:`N` be the total budget and
   :math:`0\leq k\leq\min(M,N-2)`. Sample the :math:`k` candidate
   indices of :prf:ref:`thm-gap-query-minimax` in uniform random
   order. Stop searching at the first absence or after all
   :math:`k` queries, and use every remaining query for the endpoint
   fit. For :math:`m\geq2`, put

   .. math::

      V(m)=\frac{\sigma^2}{3}\left(
        \frac1{\lfloor m/2\rfloor}+\frac1{\lceil m/2\rceil}\right).

   The structural error remains :math:`e_k`. The expected geometry
   risk under :math:`H_0` is :math:`V(N-k)`. Under each
   :math:`H_i`, it is

   .. math::

      \frac{M-k}{M}V(N-k)+\frac1M\sum_{j=1}^k V(N-j).

.. prf:proof::

   With :math:`m` fresh rows, the two endpoint sample means have
   independent centered errors of variances :math:`\sigma^2/n_0`
   and :math:`\sigma^2/n_1`. Their linear basis functions each have
   squared integral :math:`1/3`, so the risk is minimized by balanced
   counts. Stopping early on a hit leaves every structural decision
   unchanged. Under :math:`H_i`, candidate :math:`i` is at
   position :math:`j` with probability :math:`1/M` for each
   :math:`1\leq j\leq k`. It is unqueried with probability
   :math:`(M-k)/M`. The fit uses independent new observations
   conditional on the stopping time, so averaging the corresponding
   values of :math:`V` gives the result.

A fixed allocation that reserves all :math:`k` structural queries
and uses :math:`N-k` rows even after a hit has the same structural
error and geometry risk :math:`V(N-k)` under every hypothesis.
Stopping at a hit strictly reduces the expected geometry risk under
each gap hypothesis if :math:`k\geq2` and :math:`\sigma^2>0`.
This is an allocation gain from early detection. The fixed two-stage
policy with zero search cost and known structure has risk
:math:`V(N)` and is an oracle reference.

For :math:`M=8,\ N=12,\ \delta=1/5`, the minimum hard search budget is
six, leaving at least six rows to fit the geometry. With unit variance,
the fixed split gives risk :math:`2/9`. Such a budget leaves
the terminal false-positive and miss probabilities both equal to
:math:`1/5`. The following example computes the early-stop risk
directly by averaging the outcomes over the position of a gap in the
random probe order.

.. testcode::

   from fractions import Fraction

   def geometry_risk(rows):
       left = rows // 2
       return (1 / Fraction(left) + 1 / Fraction(rows - left)) / 3

   fixed = geometry_risk(6)
   early = (2 * fixed + sum(geometry_risk(12 - j) for j in range(1, 7))) / 8
   print(fixed, early)

.. testoutput::

   2/9 43/240

Noiseless gaps at unknown locations
-----------------------------------

Replace the finite candidate list by all open gaps :math:`(a,b)`
such that :math:`0<a<b<1` and :math:`b-a\geq\Delta`, where
:math:`0<\Delta<1` is known. Retain the same noiseless oracle
and the same coupling of geometry replies outside the gap. In
particular the endpoints zero and one are known to be present.

.. prf:theorem:: Exact detection budget for an unknown interval gap
   :label: thm-gap-query-continuous-minimax

   Set :math:`M=\lfloor1/\Delta\rfloor` if :math:`\Delta<1/2`
   and set :math:`M=1` otherwise. At a hard budget of :math:`k`,
   the exact minimax binary error is :math:`(1-q)/(2-q)`,
   where :math:`q=\min(k/M,1)`.

.. prf:proof::

   For :math:`\Delta\geq1/2`, every admissible gap contains the
   midpoint, since both endpoints of the gap lie strictly inside
   the interval. This gives exact detection with one query. With
   zero queries the two labels have common observation law and
   the minimax error is one half.

   For :math:`\Delta<1/2`, a grid at :math:`i/(M+1)`,
   :math:`i=1,\ldots,M`, intersects every admissible open gap:
   the spacings, including those at the two ends, are strictly
   smaller than :math:`\Delta`. Sample :math:`\min(k,M)` grid
   points uniformly without replacement. Each gap is hit with
   probability at least :math:`q`. With the same randomized
   terminal decision as in :prf:ref:`thm-gap-query-minimax`,
   this gives worst-case error at most :math:`(1-q)/(2-q)`.

   For the lower bound it suffices to consider :math:`k<M`. If
   :math:`M\Delta<1`, there is room to put :math:`M` disjoint
   candidate gaps of length :math:`\Delta` in the strict interior.
   Apply :prf:ref:`thm-gap-query-minimax` to this subfamily.

   The remaining case is :math:`\Delta=1/M` with :math:`M\geq3`.
   Start from the :math:`M` open grid intervals of length
   :math:`\Delta`, move the first to the right by :math:`\eta`
   and the last to the left by :math:`\eta`, for
   :math:`0<\eta<\Delta/2`. This makes every candidate admissible.
   The only overlaps are in the open strips
   :math:`(\Delta,\Delta+\eta)` and
   :math:`(1-\Delta-\eta,1-\Delta)`.
   Under the null, let :math:`O_\eta` count the queries in these
   strips. A transcript now hits at most :math:`k+O_\eta`
   candidates. Each strip shrinks to the empty set, since the
   limiting grid boundary is excluded. Thus
   :math:`\mathbb E_0 O_\eta\to0` by bounded convergence, even
   if query locations have atoms on grid boundaries.
   If the null false-positive probability is :math:`\alpha`,
   coupling the untouched candidates as before gives average
   miss probability at least
   :math:`(1-k/M)(1-\alpha)-\mathbb E_0 O_\eta/M`.
   The supremum over permitted gaps bounds this average for every
   :math:`\eta`. Sending :math:`\eta\downarrow0` and balancing
   with :math:`\alpha` proves the lower bound.

Localization after a certified hit
----------------------------------

If a noiseless query at :math:`h` finds absence, the left endpoint
:math:`a` lies in :math:`[0,h]` and the right endpoint
:math:`b` lies in :math:`[h,1]`. On each side of :math:`h`,
presence tests compare the coordinate with the corresponding
gap endpoint. This permits localization without any new model fit.

.. prf:proposition:: Query cost of localizing the two endpoints
   :label: prop-gap-query-localization

   For :math:`0<\varepsilon<1`, after a certified hit at
   :math:`h`, one can estimate both endpoints within
   :math:`\varepsilon` with at most

   .. math::

      \max(0,\lceil\log_2(h/\varepsilon)\rceil)
      +\max(0,\lceil\log_2((1-h)/\varepsilon)\rceil)

   new queries. The reconstructed support differs in Lebesgue
   measure by at most :math:`2\varepsilon` in symmetric difference.

   Conversely, suppose the supplied brackets permit :math:`A`
   left endpoint values and :math:`B` right endpoint values, each
   separated by more than :math:`2\varepsilon` within its own
   bracket, such that all :math:`AB` combinations are admissible
   and compatible with the same supplied localization history.
   In the membership-only model, simultaneous accuracy with
   probability at least :math:`1-\beta` uniformly over these
   pairs requires at least
   :math:`\log_2((1-\beta)AB)` further queries as a hard budget.

.. prf:proof::

   Bisection in each bracket preserves it under either binary reply,
   including equality at a present endpoint. After the indicated
   number of queries each bracket has length at most
   :math:`\varepsilon`. Choosing the midpoints estimates the
   endpoints to the desired accuracy. Both brackets remain on
   their respective sides of :math:`h`; the union of the two
   intervals between true and estimated endpoints covers the
   symmetric difference.

   At a fixed random seed, a decision procedure using at most
   :math:`k` binary replies has at most :math:`2^k` leaves.
   One reported endpoint pair can be accurate for at most one
   of the separated true pairs. Under the uniform distribution
   over those pairs, the success probability is at most
   :math:`2^k/(AB)`. Averaging over seeds gives the same bound
   for a randomized procedure, which proves the claim.

For a single hard budget, reserve a localization allowance before
choosing the search cap. Twice
:math:`\max(0,\lceil\log_2(1/\varepsilon)\rceil)` is a uniform
allowance independent of the hit position. With an early hit,
the realized allowance can be computed from its two brackets.
Use the remaining observations for a fresh geometry fit. On a
search path without a hit, there is no localization certificate
and no localization queries are spent.

Noisy membership with a hard query budget
-----------------------------------------

Now the only structural reply is a membership bit independently
flipped with known probability :math:\`0<p<1/2\` on each query.
Each candidate admits repeated queries at a single interior point.
Outside the candidates, the reply distribution agrees under all
hypotheses. The goal remains the binary decision between
:math:\`H_0\` and the union of the alternatives. This oracle is related
to `sequential anomaly detection`_, whose usual objective is expected
search cost for identifying an anomalous process.
`Distilled sensing`_ provides related filtering methods for sparse
signal detection in a different observation model.

.. prf:theorem:: Hard-budget noisy gap detection
   :label: thm-gap-query-noisy-budget

   If the worst-case error is at most :math:`0<\delta\leq1/4` with
   a hard budget of :math:`k` queries, then

   .. math::

      k\geq M\,
      \frac{\operatorname{kl}(1-\delta,\delta)}
           {\operatorname{kl}(p,1-p)}.

   Here :math:`\operatorname{kl}(a,b)` is the relative entropy
   between Bernoulli laws of means :math:`a,b`. The noiseless
   budget lower bound in :prf:ref:`thm-gap-query-minimax` also
   applies.

   There is a policy with error at most :math:`\delta` and hard
   budget :math:`C M(1-2p)^{-2}\log(1/\delta)` for an absolute
   constant :math:`C`. In particular these bounds give the same
   order for :math:`1/4\leq p<1/2` over the stated range of
   :math:`\delta`.

.. prf:proof::

   Use the probability laws of the complete policy transcript.
   Include its randomization and, after it stops, pad up to the
   budget by replies that are identical under all hypotheses.
   Conditional on the past, a query in interval :math:`i`
   distinguishes :math:`H_0` and :math:`H_i` by Bernoulli
   absence probabilities :math:`p` and :math:`1-p`. Other queries
   contribute zero relative entropy to this pair. By the chain rule
   the relative entropy from :math:`H_0` to :math:`H_i` is
   :math:`\mathbb E_0[K_i]\operatorname{kl}(p,1-p)`, with
   :math:`K_i` the number of queries of candidate :math:`i`.
   Applying data processing to the final decision bounds this below
   by :math:`\operatorname{kl}(1-\delta,\delta)`: the probability
   of reporting connected is at least :math:`1-\delta` under
   :math:`H_0` and at most :math:`\delta` under :math:`H_i`.
   Sum over :math:`i` and use :math:`\sum_i K_i\leq k`.
   A noiseless oracle can also simulate any noisy policy by flipping
   its own replies, proving the second lower bound.

   For the upper bound write :math:`s=1/2-p`. At stage
   :math:`j\geq1`, if :math:`m\geq2` candidates remain, take

   .. math::

      r_j=\left\lceil \frac{\log(8\cdot 2^j/\delta)}{2s^2}\right\rceil

   fresh replies at each of their witness points. A candidate passes
   when at least half its replies report absence. Keep at most
   :math:`\lfloor m/2\rfloor` passing candidates, with a fixed tie
   rule when there are more. If none remain, report connected. When
   one remains, confirm it separately using
   :math:`r_*=\lceil\log(2/\delta)/(2s^2)\rceil` fresh replies with
   the same threshold and report a gap only if confirmation passes.

   By Hoeffding's inequality a good candidate passes, or the actual
   missing candidate fails, with probability at most
   :math:`\eta_j=\delta/(8\cdot2^j)`, conditional on the history
   before the stage. Here a good candidate is one whose interval is
   present. Under a gap alternative, given that the missing candidate
   remains at the start of the stage, it is discarded only if it fails
   or at least :math:`\lfloor m/2\rfloor` good candidates pass.
   Their expected number is at most :math:`(m-1)\eta_j`, so
   Markov's inequality bounds the discard probability by
   :math:`3\eta_j`. Its total probability of elimination over all
   stages is at most :math:`3\delta/8`. The terminal confirmation
   error is at most :math:`\delta/2` conditional on its input when
   that candidate is the gap, and likewise for a present candidate
   under :math:`H_0`. These bounds give the required error.

   The cap on the survivors gives the deterministic query bound
   :math:`r_*+\sum_{j\geq1} (M/2^{j-1})r_j`.
   The geometric sums of :math:`2^{-(j-1)}` and
   :math:`j2^{-(j-1)}` converge, proving the stated budget order.
   Finally, for :math:`1/4\leq p<1/2`,
   :math:`\operatorname{kl}(p,1-p)=(1-2p)\log((1-p)/p)`
   is bounded above by a constant times :math:`(1-2p)^2`, by
   the mean value theorem for the log odds on :math:`[1/4,3/4]`.
   For :math:`\delta\leq1/4`,
   :math:`\operatorname{kl}(1-\delta,\delta)` is bounded below
   by a positive constant times :math:`\log(1/\delta)`.

The confirmation budget is counted even on a path that tests a present
candidate. The upper bound uses adaptation in which candidates receive
more probes. It is expressed in worst-case query count, so any
remaining budget is available to the independent fitting stage.


.. prf:proposition:: Extra logarithmic cost of nonadaptive noisy search
   :label: prop-gap-query-nonadaptive-budget

   In the noisy model with :math:`M\geq2` and
   :math:`0<\delta\leq1/8`, a policy that chooses all queries
   before seeing any replies, allowing randomized choices and an
   arbitrary terminal test, requires

   .. math::

      k\geq \frac{M}{4 D_2}\log\!\left(\frac{3M}{4}\right),
      \qquad
      D_2=\log\!\left(1+\frac{(1-2p)^2}{p(1-p)}\right).

   Consequently for fixed error at most :math:`1/8` and
   :math:`1/4\leq p<1/2`, adaptive filtering saves a factor of
   order :math:`\log M` in hard budget as :math:`M` grows.

.. prf:proof::

   Condition on the preselected design and its random seed, which
   have the same law under all hypotheses. Let :math:`k_i` count
   the probes in interval :math:`i`, and call a candidate light if
   :math:`k_i\leq4k/M`. At least :math:`3M/4` candidates are light
   since :math:`\sum_i k_i\leq k`. Let :math:`P_0` be the
   conditional null law and :math:`L_i` the likelihood ratio of
   alternative :math:`i` against :math:`P_0`. Under :math:`P_0`
   the ratios for distinct candidates are independent, each has
   mean one, and :math:`\mathbb E_0[L_i^2]=e^{k_iD_2}` by
   independent binary replies. The conditional chi-square
   divergence of the uniform mixture over light candidates from
   :math:`P_0` is therefore the sum of their likelihood-ratio
   variances divided by the square of their number. It is at most
   :math:`e^{4kD_2/M}/(3M/4)`.

   The uniform mixture over all alternatives differs in total
   variation from the light mixture by at most the excluded mass
   :math:`1/4`. By Cauchy--Schwarz and averaging over designs, the
   total variation of the full observed mixture from the null is
   at most
   :math:`1/4+(1/2)\sqrt{e^{4kD_2/M}/(3M/4)}`.
   A test with worst-case error at most :math:`\delta` requires
   this total variation to be at least :math:`1-2\delta\geq3/4`.
   Rearranging gives the bound.

   For fixed :math:`\delta\leq1/8`, equal repetitions of every
   candidate followed by a majority threshold and a union bound
   have budget :math:`O(M(1-2p)^{-2}\log M)`. Also
   :math:`D_2\leq (1-2p)^2/[p(1-p)]`. Together with
   :prf:ref:`thm-gap-query-noisy-budget` these give the claimed
   separation, with constants uniform over the stated noise range.


.. prf:corollary:: Noisy detection at an unknown location
   :label: cor-gap-query-continuous-noisy-budget

   Let :math:`\Delta` be the minimum gap width in
   :prf:ref:`thm-gap-query-continuous-minimax`, and assume independent
   noisy membership with :math:`1/4\leq p<1/2`. For error
   :math:`0<\delta\leq1/4` the optimal adaptive hard query budget
   is of order

   .. math::

      \Delta^{-1}(1-2p)^{-2}\log(1/\delta).

   At fixed :math:`\delta\leq1/8`, the nonadaptive optimum has
   an additional factor of order :math:`\log(1/\Delta)` as
   :math:`\Delta\downarrow0`.

.. prf:proof::

   For the lower bounds, pack :math:`M_0=\max(1,\lceil1/\Delta\rceil-1)`
   disjoint open intervals strictly in the interior, all of length
   :math:`\Delta`. This is possible since
   :math:`M_0\Delta<1`. Restrict the alternatives to gaps in this
   list and apply :prf:ref:`thm-gap-query-noisy-budget` and, when
   :math:`M_0\geq2`, :prf:ref:`prop-gap-query-nonadaptive-budget`.
   As :math:`\Delta\downarrow0`, :math:`M_0` is of order
   :math:`\Delta^{-1}`, and it is bounded below by
   :math:`(2\Delta)^{-1}` throughout the range.

   For the adaptive upper bound, use the grid from the noiseless
   theorem and apply the same noisy filter to the grid points.
   A gap may contain more than one grid point. Conditional on
   still having a missing point at the start of a stage, select
   any one such point for the analysis. If it passes and fewer
   than :math:`\lfloor m/2\rfloor` present points pass, at least
   one missing point survives the filtering rule. Hence the same
   stage error bounds apply to the event that all missing points
   are eliminated. The terminal confirmation and hard-budget
   calculation are unchanged. For the nonadaptive upper bound,
   query each grid point equally often and use the majority test
   with a union bound, as for the finite list.


Geometry fitted on an estimated support
---------------------------------------

Consider the unknown-location model under the gap alternative, with
:math:`a\geq\tau>0` and :math:`1-b\geq\tau`. The geometric mean is
affine on each component and bounded by :math:`A` there.
The target for the loss is this mean on the support, extended by zero
on the gap. Define two actions of unit cost. A membership query returns
the flipped bit of the noisy model. A geometry query in the support
returns the mean plus independent centered noise of common variance
:math:`\sigma^2`. Outside the support the geometry response may be
arbitrary. Use the geometry oracle only after structure selection
and localization, with fresh noise independent of the membership
stage. A bounded fallback predictor is allowed when localization fails.

.. prf:proposition:: Prediction risk with inner estimates of the support
   :label: prop-gap-query-inner-support-risk

   Use the noisy grid search of
   :prf:ref:`cor-gap-query-continuous-noisy-budget` with target
   :math:`0<\delta_d\leq1/4` and hard cap :math:`k_d`. Use the
   confirmed grid point as the tentative hit. Let
   :math:`0<\varepsilon<\tau` and :math:`0<\delta_\ell<1`. Put

   .. math::

      B=2\lceil\log_2(1/\varepsilon)\rceil,\qquad
      r=\left\lceil
        \frac{\log(B/\delta_\ell)}{2(1/2-p)^2}
      \right\rceil.

   Apply the noiseless localization algorithm with each comparison
   replaced by a majority vote on :math:`r` independent membership
   probes. Allocate the remaining budget to geometry. If the total
   budget is :math:`N` with :math:`m=N-k_d-Br\geq4`, the quoted
   procedure can attain integrated squared prediction risk at most

   .. math::

      \frac{2\sigma^2}{3\lfloor m/4\rfloor}
      +2A^2\varepsilon+4A^2(\delta_d+\delta_\ell).

   The pre-clipping geometry variance on successful localization
   can also be optimized by exact integer allocation with the
   estimated component lengths as evaluation weights.

.. prf:proof::

   The probability that the noisy grid search fails to output a
   true missing point is at most :math:`\delta_d`: the filtering
   argument bounds the chance of losing all missing points, and
   the confirmation bound applies to any missing survivor.
   Conditional on a true hit and the entire earlier history,
   fresh majority queries have error at most :math:`\delta_\ell/B`
   each. A union bound over at most :math:`B` comparisons gives
   simultaneous correctness with failure probability at most
   :math:`\delta_\ell`. On success the two brackets have length
   at most :math:`\varepsilon`. Choose the present endpoint of
   each bracket, obtaining :math:`\hat a\leq a` and
   :math:`\hat b\geq b`. Thus the retained support
   :math:`[0,\hat a]\cup[\hat b,1]` is contained in the true
   support and misses at most :math:`2\varepsilon` in length.
   Both retained intervals have positive length by the assumption
   on :math:`\tau`.

   If the search returns no point or either estimated interval is
   degenerate, return the zero predictor. Otherwise independently
   fit an affine curve on each retained interval
   by averaging fresh endpoint observations and interpolating.
   The contribution of an interval of length :math:`L` is
   :math:`L(\sigma^2/3)(1/n_0+1/n_1)`, with endpoint row
   counts :math:`n_0,n_1`. Choose counts by minimizing the sum
   of these reciprocal costs or allocate at least
   :math:`\lfloor m/4\rfloor` to every endpoint. The latter
   ensures the stated variance bound, since the two intervals
   have combined length at most one. Use zero prediction outside the retained
   support and clip each fitted value to :math:`[-A,A]`.
   Clipping can only reduce the squared error on the success
   event. Its error on the omitted true support is at most
   :math:`2A^2\varepsilon`. On any failure, clipping or the
   bounded fallback gives integrated squared error at most
   :math:`4A^2`. The success event depends only on the
   membership stage, so the variance calculation conditions on
   a fixed design with independent fresh geometry observations.
   Adding the two event contributions proves the bound.

The bound accounts for discovery, confirmation, localization and
fitting using one hard budget.

Cut, join, or defer under a fixed search budget
-----------------------------------------------

In the noiseless single-gap candidate model, allow a third decision
called unresolved. A cut means a disconnected report, and a join
means a connected report. Count a wrong cut or join as an error,
and a deferred decision separately. Impose a worst-case upper bound
:math:`\eta\in[0,1]` on the probability of deferral.

.. prf:proposition:: Exact error and deferral tradeoff
   :label: prop-gap-query-deferral-tradeoff

   At hard budget :math:`k`, the minimum worst-case error
   with this deferral constraint is
   :math:`(1-\eta)(1-q)/(2-q)`, where :math:`q=\min(k/M,1)`.
   If cuts must identify a gap by a hit, the minimum worst-case
   error is :math:`(1-\eta)(1-q)`. The same formulas hold in
   the noiseless unknown-location interval model with the
   width-dependent value of :math:`M` from
   :prf:ref:`thm-gap-query-continuous-minimax`.

.. prf:proof::

   Under the full-support hypothesis let :math:`\alpha` be the
   probability of a cut and :math:`\beta` the probability of
   deferring. The error under full support is :math:`\alpha`;
   a miss under some gap alternative has probability at least
   :math:`(1-q)(1-\alpha-\beta)` by applying the untouched
   candidate argument to join transcripts. For the reciprocal
   continuous gap widths, the same argument uses the overlap
   correction tending to zero as in the continuous theorem.
   If :math:`\Delta\geq1/2`, the midpoint gives complete
   information for :math:`k\geq1` and the zero-budget lower
   argument uses identical transcripts.

   Minimize the maximum of these two lower bounds over
   :math:`\alpha\geq0` and :math:`\beta\leq\eta`.
   The optimum sets :math:`\beta=\eta` and equalizes the
   two errors. If cuts require a hit,
   :math:`\alpha=0` instead, giving the second formula.

   Use the uniform subset search from the corresponding detection
   theorem. A hit gives a cut. With no hit, defer with probability
   :math:`\eta`; use the minimax terminal coin for the remaining
   probability mass. This bounds deferral by :math:`\eta` under
   every hypothesis and attains the first value. For cuts requiring
   evidence, join on every no-hit outcome that is not deferred.
   The worst-case join error is then bounded by
   :math:`(1-q)(1-\eta)`, matching the lower bound.

A cut certified by a hit in the continuous model can trigger the
localization procedure. A join reached on a no-hit history carries
the stated error guarantee under the selected budget and deferral
rate. The output unresolved is compatible with a geometry estimate
reported on parts of the support whose membership was established.

Recovering several gaps
-----------------------

The binary detection question is cheaper than specifying every cut
when many cuts can vary independently. Take the same list of
:math:`M` pairwise disjoint candidate intervals, now with positive
separation between consecutive intervals. An arbitrary subset may
be removed. The target is the full vector of gap indicators.
Structural queries return only membership bits. Recovering this
vector recovers the support in the finite candidate model.

.. prf:theorem:: Exact recovery of a subset of candidate gaps
   :label: thm-gap-query-all-cuts-noiseless

   Under noiseless membership, the minimax probability of recovering
   the entire indicator vector correctly with hard budget :math:`k`
   is :math:`2^{-\max(M-k,0)}`.

.. prf:proof::

   Put the uniform prior on all indicator vectors, so the indicators
   are initially independent fair bits. A query inside a candidate
   reveals that bit. Outside the candidates the replies carry no
   information. Given any transcript and the policy seed, the
   unqueried bits remain independent fair bits. At most
   :math:`\min(k,M)` bits have been revealed, so posterior
   success is at most the claimed value. This bounds worst-case
   success from above. A design querying :math:`\min(k,M)`
   distinct intervals and answering the remaining bits by
   independent fair guesses has exactly that success probability
   under every vector.

.. prf:theorem:: Noisy hard-budget recovery of all candidate gaps
   :label: thm-gap-query-all-cuts-noisy

   Suppose :math:`1/4\leq p<1/2` and
   :math:`0<\delta\leq1/8`. With the independent flip model,
   the optimal hard budget for exact vector recovery with worst-case
   error at most :math:`\delta` is of order

   .. math::

      M(1-2p)^{-2}\bigl(\log M+\log(1/\delta)\bigr).

   Both adaptive and nonadaptive policies have this order.

.. prf:proof::

   The upper bound repeats a fixed probe in each candidate
   :math:`\lceil\log(M/\delta)/(2(1/2-p)^2)\rceil` times.
   Majority tests and a union bound give probability of any error
   at most :math:`\delta`.

   Write :math:`D=\operatorname{kl}(p,1-p)`.
   The family includes the no-gap vector and every vector with one
   gap. Any policy that recovers the vector also decides whether
   it is empty with the same or smaller error. The lower bound
   from :prf:ref:`thm-gap-query-noisy-budget` gives
   :math:`kD\geq M\operatorname{kl}(1-\delta,\delta)`, which
   is of order at least :math:`M\log(1/\delta)`.

   To obtain the dimension term, use independent fair gap signs
   :math:`S_i\in\{-1,1\}` as a prior, with :math:`1` indicating
   a gap. Include policy randomization in the transcript. The
   posterior still factors over candidate indices: for a realized
   history, its likelihood as a function of the signs is the
   product of the per-candidate likelihoods. The policy chooses
   queries from the history, and its action probabilities supply
   only factors common to all signs. Let :math:`L_i` be the
   posterior log odds in favor of a gap. One queried candidate
   updates its log odds by the binary log-likelihood ratio.
   Conditional on the true signs and the past, the expected
   increment of :math:`\sum_i S_i L_i` is :math:`D` for a query
   inside a candidate and zero for any other query. Therefore

   .. math::

      \mathbb E\sum_i S_i L_i\leq Dk,\qquad
      \mathbb E\sum_i |L_i|\leq Dk+2M/e.

   The second inequality follows by conditioning on the transcript:
   :math:`\mathbb E[S_i\mid\text{transcript}]=\tanh(L_i/2)`,
   and :math:`t(1-\tanh(t/2))\leq 2t e^{-t}\leq2/e` for
   :math:`t\geq0`.

   The largest posterior probability of a full vector is
   :math:`Z=\prod_i(1+e^{-|L_i|})^{-1}`. A policy with uniform
   error at most :math:`\delta` has
   :math:`\mathbb E[1-Z]\leq\delta`, so
   :math:`\Pr(Z\geq1/2)\geq1-2\delta`. On this event, Jensen's
   inequality for the convex function :math:`t\mapsto\log(1+e^{-t})`
   gives

   .. math::

      \sum_{i=1}^M |L_i|
      \geq M\log\!\left(\frac1{2^{1/M}-1}\right).

   Combining the last two displays yields

   .. math::

      Dk\geq (1-2\delta) M
                 \log\!\left(\frac1{2^{1/M}-1}\right)-2M/e.

   For large :math:`M` this is a lower bound of order
   :math:`M\log M`, and the first lower bound covers bounded
   :math:`M`. Using :math:`D\leq C(1-2p)^2` on the stated noise
   range proves the order uniformly in all three parameters.


.. prf:corollary:: The same noisy budget is needed for the count
   :label: cor-gap-query-noisy-component-count

   Under the assumptions of :prf:ref:`thm-gap-query-all-cuts-noisy`,
   recovering only the number of missing intervals, equivalently
   the number of connected components minus one, has the same
   optimal hard-budget order.

.. prf:proof::

   The two-hypothesis KL bound from the vector theorem already
   applies to the count. For the dimension term, retain the
   independent fair prior and the posterior log odds
   :math:`L_i`. The posterior gap count is a sum of independent
   Bernoulli variables. Let :math:`V=\sum_i u_i(1-u_i)`, with
   :math:`u_i` their posterior means. The squared modulus of the
   characteristic function of one summand is
   :math:`1-4u_i(1-u_i)\sin^2(t/2)`. Multiplying and taking
   square roots bounds the modulus for the sum by
   :math:`\exp(-2V\sin^2(t/2))`. Fourier inversion on
   :math:`[-\pi,\pi]`, using
   :math:`\sin(|t|/2)\geq |t|/\pi` and the Gaussian integral,
   bounds any posterior point probability by
   :math:`\sqrt{\pi}/(2\sqrt{2V})`.

   With error at most :math:`\delta` under every sign vector,
   the maximum posterior point probability of the count is at
   least one half with probability at least :math:`1-2\delta`,
   by the same posterior-failure bound as for vector recovery.
   On this event :math:`V\leq\pi/2`. Since
   :math:`u_i(1-u_i)\geq e^{-|L_i|}/4`, we have
   :math:`\sum_i e^{-|L_i|}\leq2\pi`.
   Jensen's inequality then gives
   :math:`\sum_i |L_i|\geq M\log(M/(2\pi))` on that event.
   Combining this with the log-odds bound in the vector proof
   proves :math:`Dk\geq cM\log M` for large :math:`M`, with an
   absolute positive constant. The first KL bound covers bounded
   :math:`M`; full vector recovery provides the upper bound.

For a continuous model with several gaps, let every gap and every
present component between consecutive gaps have length at least
:math:`\rho>0`, with the endpoints zero and one always present.
A noiseless regular grid with spacing strictly smaller than
:math:`\rho` hits each feature. Its sign transitions form one
bracket for each true endpoint, including the transitions next
to the end components. This uses :math:`O(1/\rho)` queries and
gives the correct component count. Each bracket contains one
boundary, so bisection gives endpoint accuracy
:math:`\varepsilon` using another
:math:`O(g[1+\max(0,\log(\rho/\varepsilon))])` queries for
:math:`g` gaps, choosing the uniform spacing of order
:math:`\rho`. Boundary accuracy and component count are separate
outputs.

With independent flipped membership, the same construction gives
a hard-budget benchmark by repeating every logical query and
allocating a union-bound error probability. Use a declared
upper bound on the number of gaps and stop with an unresolved
decision if the estimated initial grid pattern requires more
localizations than that bound. On the event that each majority
reply is correct no such stop is needed, and the guarantee for
the noiseless grid applies. This benchmark requires a minimum
feature length for both removed and retained pieces.

.. _sequential anomaly detection: https://arxiv.org/abs/1405.4659
.. _Distilled sensing: https://arxiv.org/abs/1001.5311
