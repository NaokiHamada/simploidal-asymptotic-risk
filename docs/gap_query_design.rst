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

.. _sequential anomaly detection: https://arxiv.org/abs/1405.4659
.. _Distilled sensing: https://arxiv.org/abs/1001.5311
