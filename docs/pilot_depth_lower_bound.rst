A risk lower bound near a batch-depth transition
================================================

The sequential allocation in :doc:`sequential_pilot_depth`
achieves an expected relative risk of
:math:` 1+O(\sqrt{\log B/B})` near one depth transition.
An information lower bound shows that a uniform guarantee
cannot improve on :math:` 1+\Omega(B^{-1/2})` for the
allocation problem, even with adaptive batch depths.

Keep the fixed-design Gaussian model, with independent
batches, a shared variance multiplier :math:`t`, and
positive definite within-reading covariance :math:`V` in
dimension :math:`d`. The cost and normalized risk
coefficient at depth :math:`j` are
:math:`d_j=h+cj` and :math:`w_j(t)=d_j(t+1/j)`.
Let :math:`W(t)=\min_j w_j(t)`. Assume the
uncertainty interval contains an open neighborhood of
:math:`t_\times=h/[cm(m+1)]>0`. A policy can choose a
batch's depth using any preceding observations and private
randomization, subject to the cost limit :math:`B`.

For the realized allocation define its precision
:math:`P(t)=\sum_j n_j/(t+1/j)`, where :math:`n_j`
is the number of batches at depth :math:`j`.
We bound the risk available from this allocation with
oracle weights, in common trace units
:math:`R_{\mathrm{alloc}}(t)=1/P(t)`. This evaluates the
depth decisions even when the policy can see the raw data.
For policies that choose depths from independent
contrasts as in :doc:`sequential_pilot_depth`, it also
bounds their actual conditional fitting risk from below.

Indistinguishable covariance alternatives
-----------------------------------------

Take :math:`t_\pm=t_\times\pm\kappa/\sqrt B` for a
small fixed :math:`\kappa>0`. The mean and :math:`V`
are fixed and the same in the two experiments.
At any chosen depth, the orthogonal within-batch
contrast distribution is unchanged. The covariance
ratio of the two batch means is
:math:`u=(t_-+1/j)/(t_++1/j)`, and their Gaussian
relative entropy is

.. math::

   \frac d2(u-1-\log u).

For large enough :math:`B` we have
:math:`t_\pm\ge t_\times/2>0` and
:math:`|u-1|\le1/2` uniformly in depth.
The inequality :math:`u-1-\log u\le (u-1)^2` follows
by integrating :math:`(u-1)/u` on that interval.
Thus each batch contributes at most
:math:`C\kappa^2/B` relative entropy for a constant
:math:`C` independent of the chosen depth.

The number of batches is at most :math:`B/(h+c)`.
At each history the same selection kernel chooses the
next depth in both experiments. A private random seed can
be included in the transcript with its common distribution.
Apply the chain rule
for relative entropy to the sequence of actions and
observations, padding the transcript with a fixed null
symbol after stopping. The transcript relative entropy
is at most :math:`C\kappa^2/(h+c)`. For sufficiently
small :math:`\kappa`, Pinsker's inequality gives total
variation at most :math:` 1/2`.

The cost of choosing the wrong depth
------------------------------------

The best depth is :math:`m+1` at :math:`t_{-}` and
:math:`m` at :math:`t_{+}`. In either case the relative
loss of precision per unit cost from using the other
depth is :math:` 1-W(t_\pm)/w_j(t_\pm)`, which is at
least a fixed positive constant times :math:`B^{-1/2}`
because their risk coefficients differ by
:math:`c\kappa/\sqrt B`. All other depths have a gap
bounded away from zero near :math:`t_\times`. Indeed
only the two adjacent depths tie there. For large
depths the coefficients grow at least linearly, uniformly
in that neighborhood, so it suffices to check finitely
many smaller depths by continuity. Choose
:math:`\gamma_B=c_0/\sqrt B` as a common lower bound
on all nonoptimal precision losses.

Let :math:`S` be the fraction of the budget spent on depth
:math:`m+1`. The relative loss of precision compared with
:math:`B/W(t)` is :math:`L(t)=1-W(t)P(t)/B`.
At :math:`t_{-}` we have :math:`L(t_{-})\ge
\gamma_B(1-S)`, including the unspent budget.
At :math:`t_{+}` we have :math:`L(t_{+})\ge\gamma_B S`.
Because :math:`S\in[0,1]`, the difference between its
two expectations is bounded by the transcript total
variation. Therefore

.. math::

   \mathbb E_- L(t_-)+\mathbb E_+ L(t_+)
     \ge \gamma_B(1-\mathrm{TV})
     \ge \gamma_B/2.

At one of the two values the expected precision loss is
at least :math:`\gamma_B/4`. If
:math:`d_{\max}=\max(d_m,d_{m+1})`, the known-covariance
finite-budget oracle has risk at most
:math:`W(t)/(B-d_{\max})`, by filling the budget at the
best depth. For a realized full-rank allocation,

.. math::

   \frac{R_{\mathrm{alloc}}(t)}{Q_B(t)}
       \ge \frac{1-d_{\max}/B}{1-L(t)}
       \ge (1-d_{\max}/B)(1+L(t)).

A design without readings has infinite risk and satisfies
the same lower bound. Thus for some :math:`t\in\{t_-,t_+\}`,
the expected ratio is at least
:math:` 1+\Omega(B^{-1/2})` for sufficiently large
:math:`B`. The sequential upper bound differs in order by
at most a factor of :math:`\sqrt{\log B}`.

The replay checks the entropy bound and the precision losses
for the two alternatives. It also verifies the budget correction
when translating the bound on precision loss to risk.

.. code-block:: console

   python -m tools.risk_research.pilot_depth_lower_bound_demo
