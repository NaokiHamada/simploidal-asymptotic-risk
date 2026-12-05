Learning a reset schedule from a pilot
======================================

The fixed-batch width budget uses the variance of a site
mean at the chosen acquisition depth. A pilot can learn
enough about this variance for budget selection without
estimating each variance component. Assume stationary,
independent components with finite fourth moments at most
:math:`\kappa` times their squared variances, where
:math:`\kappa` is known and fixed. Their variances can be
unknown. With :math:`m` independent resets per site and
:math:`k` readings per reset, write

.. math::

   V(m,k)=a^2+\frac{\tau^2}{m}+\frac{\sigma^2}{mk},\qquad
   C(m,k)=c_0+m(d+ck).

Two protocols supply a noise-only variance measurement.
With no persistent effect (:math:`a=0`), split the resets
at a pilot site into independent batches and difference
their averages. The latent value cancels. If the batch
sizes are :math:`m_1,m_2`, multiplying the squared
difference by :math:`[m(1/m_1+1/m_2)]^{-1}` gives a
nonnegative variable with mean :math:`V(m,k)`.
With independent reference sites at a fixed latent
response, difference two reference-site means with the
same schedule and divide its square by two. This has
mean :math:`V(m,k)` even with a persistent effect.
The reference and target noise laws must agree, and
the site, reset and reading costs are charged to both
sets of acquisitions.

The relevant oracle cost proxy is

.. math::

   H_*=\min_{\substack{2\le m\le R\\1\le k\le K}}
             C(m,k)\bigl(1+V(m,k)/\Delta^2\bigr)^2.

It follows from the split-batch or reference-calibrated
variance tests in :doc:`projected_singleton_identifiability`.
The additive one allows even zero calibration variance.

A probe that dominates a cost tier
-----------------------------------

Let :math:`B\ge c_0+2(d+c)`. Among the schedules with
:math:`C(m,k)\le B` let :math:`m_B` be the largest
feasible reset count and :math:`n_B` the largest
feasible total reading count :math:`mk`. Use the probe

.. math::

   m=m_B,\qquad k=\lceil n_B/m_B\rceil.

The probe obeys both caps. Indeed
:math:`n_B\le m_B K`. Its reset count and total
reading count are no smaller than those of any
schedule in the tier, so its effective variance is
no larger for any nonnegative variance components.
It costs at most :math:`2B` because
:math:`m_B(d+c)\le B-c_0` and
:math:`c n_B\le B-c_0`. This combines the two
extreme acquisitions in one probe with a bounded cost
increase.

.. prf:proposition:: Charged pilot for an unknown reset schedule
   :label: prop-learned-reset-schedule

   For the independent-reset or independent-reference
   protocols above, there is a pilot followed by a
   fresh width test whose combined two-error guarantee
   is :math:`\delta` and whose paid cost is, with
   probability at least :math:`1-\delta/2`, at most

   .. math::

      C_* H_*\log((J+1)/\delta),\qquad
      J=1+\left\lceil\log_2\frac{c_0+R(d+cK)}{c_0+2(d+c)}\right\rceil.

   The constant depends only on the noise fourth-moment
   condition, shape floor, and constants of the chosen
   width test. Neither the selected schedule nor its
   test needs separate variance-component estimates.

.. prf:proof::

   Form geometrically increasing base costs
   :math:`B_j=2^j[c_0+2(d+c)]` through the first
   cost at least :math:`c_0+R(d+cK)`, at most
   :math:`J` tiers. In each visited tier, acquire only
   its dominating probe. Its nonnegative noise-only
   variance measurement has variance at most a constant
   times :math:`V^2`. For independent centered summands
   this follows by expanding a fourth moment: only the
   fourth moments and pairwise products of variances
   survive. The coefficients from averaging and
   differencing preserve the same uniform standardized
   bound. If :math:`V=0` the measurement is zero
   almost surely.

   A median-of-means estimate from
   :math:`O(\log((J+1)/\delta))` independent variance
   measurements is within a factor setting a certified
   upper value :math:`V^U\in[V,3V]` with failure
   probability at most :math:`\delta/(2J)`. For example,
   target relative error one half and double the
   estimate. Use independent pilot sites in every
   tier. A union bound gives these simultaneous
   inequalities on all visited tiers with probability
   at least :math:`1-\delta/2`. Taking extra unused
   independent pilots for unvisited tiers gives the same
   argument by a fixed family of hypothetical probes.

   Keep the smallest upper score
   :math:`C(m,k)(1+V^U/\Delta^2)^2` of visited probes.
   Stop if the next base tier exceeds that score,
   or if all tiers have been considered. Let the
   oracle tier be the first whose base cost covers
   an optimal schedule. Its base cost is at most
   twice the optimal schedule's per-site cost. If
   it is visited, the probe there has no larger
   variance and at most four times the per-site cost,
   so its upper score is within a fixed factor of
   :math:`H_*`. If it is not visited, the stopping
   condition already bounds the retained score by
   the oracle tier's base cost. The largest visited
   base cost is at most a constant times :math:`H_*`:
   before the oracle tier this follows from the
   geometric grid, and afterward it follows from
   the stopping rule using the retained score.
   Summing all pilot costs over the geometric tiers
   gives the stated order including their confidence
   factor.

   Run the variance test on independent observations
   using the retained schedule and variance ceiling.
   Conditional on any good pilot history, the
   ceiling is valid and the retained score is within a
   constant of :math:`H_*`. The conditional test error
   is at most :math:`\delta/2` and its cost is of order
   :math:`H_*\log(1/\delta)`. A union bound with the
   pilot event gives the unconditional error guarantee.

A prescribed hard budget can be enforced by stopping with
an insufficient-budget result before an acquisition would
exceed it. If that hard budget is at least the stated
oracle comparison, the insufficient-budget result occurs
only on the pilot failure event. The result concerns
independent acquisition and bounded fourth-moment ratios.
It leaves open sharp confidence overhead and tracking
noise drift across pilot and test sites.

Stopping early when a variance floor is visible
-----------------------------------------------

A conservative lower bound :math:`V_{\rm floor}` on
the effective variance of every schedule makes the
stopping rule more selective. Before buying a new
probe of base cost :math:`B`, stop if

.. math::

   B(1+V_{\rm floor}/\Delta^2)^2

exceeds the best certified score so far. The guarantee
in :prf:ref:`prop-learned-reset-schedule` still holds.
Indeed, if this rule stops before the oracle tier, the
next base cost is at most twice the oracle per-site cost
and its variance lower bound is no larger than the
oracle variance. The retained score is therefore within
twice the oracle proxy on the pilot event.

Under independent references, estimate both
:math:`V=a^2+w` and :math:`w=(\tau^2+\sigma^2/k)/m`
from the same paired pilot sites. Their site-mean
difference estimates :math:`V`, while the two-batch
difference within one site estimates :math:`w`.
They need not be statistically independent. Spending
half the tier's failure probability on each confidence
bound suffices. If :math:`V_L` is a lower bound and
:math:`w_U` is an upper bound, then
:math:`a_L^2=\max(0,V_L-w_U)` is a certified persistent
variance lower bound for all schedules. In both protocols,
a second contribution comes from

.. math::

   \frac{mk}{RK}\,w
     \le \frac{\tau^2}{R}+\frac{\sigma^2}{RK} .

Thus if :math:`w_L` is a lower bound, update
:math:`V_{\rm floor}` with
:math:`a_L^2+mk w_L/(RK)` at each probe, taking
:math:`a_L=0` when a persistent effect is absent.

In particular suppose the cheapest design's
:math:`w` is at most :math:`a^2/16`.
On the simultaneous pilot event the half-relative-error
estimator gives :math:`V_L\ge V/3` and
:math:`w_U\le3w`. The first probe then gives
:math:`a_L^2\ge a^2/6`. Its upper score is at most
a constant times
:math:`[c_0+2(d+c)](1+a^2/\Delta^2)^2`.
The floor rule therefore examines only a constant
number of dyadic tiers. Its pilot payment is order the
cheapest design cost times the confidence factor, even
if the width is much smaller than the persistent standard
deviation and the unused acquisition caps are large.

Paid pilot comparison
---------------------

An exact schedule enumeration gives the oracle for a
Gaussian reference example with reset cap 24, reading cap
16, opening cost 18, reset cost 3, reading cost 1 and
:math:`\Delta^2=1/4`. Each visited tier uses 64
reference-site pairs. The site-mean and within-site
split estimates use the same pairs. In this balanced
Gaussian acquisition, the weighted site mean and the
difference of its two reset-batch means are independent.
The experiment simulates their exact squared-normal
laws. Both rules use the same random draws on tiers
that they both visit.

.. list-table:: Medians over 128 independent pilots
   :header-rows: 1

   * - Variance components :math:`(a^2,\tau^2,\sigma^2)`
     - Oracle resets by readings
     - Plain pilot cost
     - Floor pilot cost
     - Floor selected proxy / oracle
   * - :math:`(0,5,1)`
     - 24 by 1
     - 182,144
     - 121,472
     - 1.4474
   * - :math:`(0,1,18)`
     - 17 by 7
     - 182,144
     - 121,472
     - 1.0311
   * - :math:`(40,1,4)`
     - 2 by 1
     - 182,144
     - 33,920
     - 1.0000

The median selected proxy ratios are the same with both
rules in this experiment. The paid column charges only
pilot acquisitions, including both reference sites in
each pair. It excludes the final test. The fixed pilot
size is used for this comparison and does not claim a
particular finite-sample confidence level. Run
:code:`python -m tools.risk_research.projected_reset_pilot_demo`
with NumPy installed to reproduce the table using
seed 630827.

Target and reference noise can drift between resets
---------------------------------------------------

The separate-reset reference protocol in
:doc:`projected_singleton_identifiability` permits
different noise laws in target and reference modes when
they are stationary within each mode. A different
contrast handles noise that also depends on the latent
site or the reset slot. Assume each potential reset
batch has centered error, conditional variance at most
:math:`u_k=\tau^2+\sigma^2/k` and conditional fourth
moment at most :math:`\kappa u_k^2` for a fixed
:math:`\kappa\ge3`. The potential distributions for the
two modes at each slot can differ, even at the same
site. Actual reset errors are independent conditional
on site states and past acquisition blocks. The
potential error distributions are fixed before random
mode assignment within a block. The persistent effect
is shared by target and reference, with no moment
bound needed. Fresh latent draws are independent
of preceding acquisition blocks.

.. prf:proposition:: Separate-reset width cost under heterogeneous noise
   :label: prop-separate-reset-heterogeneous-width

   Under these conditions the cost order in
   :prf:ref:`prop-separate-reset-reference-width`
   still holds, including when the reset cap is two
   or three. For a cap of at least four, the upper
   bound uses only the conditional second-moment
   assumption. For smaller caps, an upper bound with
   the stated fourth-moment condition is attained by
   randomizing which sites and slots use each mode.

.. prf:proof::

   The Gaussian submodel with identical noise
   distributions and zero persistent offset gives the
   same adaptive lower bound. With at least four
   resets, use independent matched differences from
   disjoint target-reference reset pairs, and the
   two-site split-batch product. Conditional on the
   site states and preceding blocks, the errors in
   the two differences are centered and independent
   with variance bounded at the same order as before.
   The product test and its cost comparison therefore
   still apply.

   With reset cap two or three, use two reset slots
   per site. At each acquisition block open four sites
   and randomly assign one to the target-target
   protocol, one to the reference-reference protocol,
   and two to target-reference protocols. Uniformly
   and independently randomize the order of modes at
   each mixed site. For each site let :math:`D` denote
   the batch difference, oriented target minus
   reference at the mixed sites and adjusted for
   known reference baselines. Every difference
   cancels its site's persistent offset. Let
   :math:`D_1,D_2` denote the mixed differences and
   :math:`D_{TT},D_{RR}` the other two. Use

   .. math::

      X_{\rm block}=\frac{(D_1-D_2)^2-D_{TT}^2-D_{RR}^2}{2}.

   To verify its expectation conditional on the four
   site states, denote the two potential mode
   variances at slot :math:`j` by
   :math:`v_{j,T}` and :math:`v_{j,R}`. A site
   assigned to a mixed protocol contributes half the
   sum of its four potential variances to the
   conditional noise expectation of its squared
   difference. Its probability of assignment to a
   mixed protocol is one half. After the factor one
   half in the block statistic, its coefficient on
   each of the four variances is one eighth. Each
   mode-specific subtraction has coefficient minus
   one eighth for the corresponding variances,
   because its assignment probability is one fourth.
   Hence the noise contribution cancels. The
   conditional center of the mixed difference at
   site :math:`i` is :math:`\mu+h Z_i`. The signal
   term has expectation :math:`h^2\operatorname{Var}(Z)`
   after averaging over independent fresh site draws.
   It is zero at the point null.

   The conditional fourth-moment bounds give block
   variance of order :math:`(h^2+u_k)^2`, uniformly in
   past blocks. Pairing the mixed sites cancels the
   unknown center before taking the square. Thus
   :math:`O(u_k^2\Delta^{-4}\log(1/\delta))`
   blocks suffice at each fixed :math:`k` in the
   small-cap regime. For predictable drift between
   blocks, group the block values into fixed batches.
   Conditional on a batch's start, Chebyshev's
   inequality for the martingale difference sum
   bounds its failure probability by a fixed number
   below one half. The number of failed batches has
   an exponentially small upper tail by iterating
   conditional bounds on its exponential moment.
   The median of the batch means consequently
   gives the same confidence factor. The block cost
   and its minimization over integer :math:`k`
   are the same as in the stationary small-cap
   construction.

This result concerns conditionally centered errors.
An offset whose conditional mean changes with the
mode can act as the correlated residual in
:doc:`projected_mode_switch`. Randomizing the mode
order alone does not remove such a mean effect.

Only second moments at small reset caps
---------------------------------------

The heterogeneous-noise model has a different rate if
conditional fourth moments are unrestricted. Keep the
same site, slot, and mode assumptions but require only
centered errors with bounded conditional variances.
The law of the persistent offset may be arbitrary.
Within a reset all readings share its offset.

.. prf:theorem:: Sixth-power cost at two or three resets
   :label: thm-small-reset-second-moment-width

   At reset cap :math:`R\in\{2,3\}`, the minimax cost
   against width at least :math:`\Delta` is of order

   .. math::

      (c_0+d+c)\Delta^{-6}\log(1/\delta)

   for sufficiently small :math:`\Delta` and
   :math:`0<\delta\le1/4`. The lower bound permits fully
   sequential choices and any reading cap per reset.
   Constants depend on the shape floor, maximum width
   and fixed noise variance bounds. A fixed design
   with two resets and one reading per reset attains
   the order.

.. prf:proof::

   Use the same four-site randomized block as in
   :prf:ref:`prop-separate-reset-heterogeneous-width`,
   with one reading per reset and with
   :math:`u=\tau^2+\sigma^2>0` a fixed variance cap.
   The persistent offset cancels in each within-site
   difference, and the common latent center cancels
   in the difference of the two mixed sites. Use
   the bounded block statistic

   .. math::

      (1-\cos(t(D_1-D_2)))
        -(1-\cos(tD_{TT}))-(1-\cos(tD_{RR})).

   For every potential centered error the conditional
   characteristic function at :math:`t` is
   :math:`1+r` with :math:`|r|\le t^2u/2` by the
   second-order bound on :math:`e^{ix}-1-ix`.
   Expand the products of these factors in each
   expected cosine. The real contributions linear in
   the error remainders cancel in expectation over
   the mode assignment and order: each site and slot
   contributes with probability one fourth in the
   mixed term for each mode, and with the same
   probability in the corresponding subtraction.
   The remaining pure-error terms have order
   :math:`t^4u^2`. In the mixed term the latent
   factor :math:`e^{ith(Z_i-Z_j)}` times the linear
   error remainder adds at most order :math:`t^3hu`.
   Thus the mean differs from
   :math:`\mathbb E[1-\cos(th(Z-Z'))]` by
   at most :math:`C(t^4u^2+t^3hu)`, including
   predictable changes across blocks. At the point
   null the second term in the bound is zero.

   Take :math:`t=b\Delta/u` for a small fixed
   :math:`b>0`. For small enough :math:`\Delta` the
   phase :math:`th(Z-Z')` lies in :math:`[-1,1]`
   for all allowed widths. The main term is at
   least a constant times :math:`\eta t^2h^2`.
   Since :math:`h\ge\Delta`, choosing :math:`b`
   sufficiently small puts the null mean below a
   fixed threshold of order :math:`t^2\Delta^2`
   and leaves separation of order :math:`t^2h^2`
   on the alternative side. The block second
   moment is bounded by :math:`C t^2(h^2+u)`:
   use :math:`(1-\cos y)^2\le y^2` and the
   centered variance bounds on the three differences.
   At the null use :math:`h=0`. The ratio of
   variance to squared signal gap is at most a
   constant times :math:`u^3\Delta^{-6}`, since
   :math:`(h^2+u)/h^4` decreases in :math:`h^2`.
   The grouped median argument for predictable blocks
   gives the confidence factor. There are a fixed
   number of charged resources in each block.

   For the lower bound take :math:`h=\Delta`. Fix a
   small :math:`b_0>0` so that :math:`3b_0`
   is below the reset-error variance cap. Put
   :math:`\ell=b_0/h` and :math:`p=h^2/b_0`.
   Let :math:`P` be the law giving masses :math:`p`
   at each of :math:`-\ell,\ell` and
   :math:`1-2p` at zero. Let the signed measure
   :math:`q=p(\delta_\ell-\delta_0)`. Both
   :math:`P+q` and :math:`P-q` are probability
   laws for small :math:`h`, with means
   :math:`h` and :math:`-h`. At the point null all
   reset responses after the common persistent
   offset have law :math:`P`. Under the
   alternative, a site has independent symmetric
   sign :math:`S` and target latent value :math:`hS`.
   Its target reset responses after the persistent
   offset have law :math:`P+S q`. Reference reset
   responses have law :math:`P`. The reset errors
   after subtracting their mode's latent value are
   centered with variances at most :math:`3b_0`.
   Resets are independent given the site sign. Set
   the reading-specific noise to zero, so extra
   readings within a reset supply no information.

   First consider only differences from the first
   reset at a site. For a fixed mode sequence of
   length two or three, integrating out the sign
   gives the null product law plus a sum of terms
   with a factor :math:`q` in two target slots
   and :math:`P` in every other slot. The
   signed masses in each term are then aggregated
   according to relative differences. With two
   slots, the perturbation of any mass is
   :math:`O(p^2)`, and its support includes only
   difference zero or :math:`\pm\ell`. Each such
   point has null mass at least order :math:`p`.
   With three slots, the part with third factor
   at zero likewise has mass of order
   :math:`p^2` and support from triples of zeros
   and :math:`\ell`. If two of the entries are
   :math:`\ell`, translate the whole triple by
   :math:`-\ell`. Its differences are unchanged
   and the representative now has only one
   noncentral value. Thus all these difference
   vectors have null mass at least order
   :math:`p`. The remaining perturbation terms
   have mass :math:`O(p^3)` and null mass at
   least order :math:`p^3` at every supported
   vector, using the original three-slot
   representative. These laws have fixed finite
   support cardinality. The chi-squared divergence
   of each difference experiment is therefore
   :math:`O(p^3)`, including the case of fewer
   than two target slots when it is zero.

   To transfer this bound to absolute readings,
   give each site an independent persistent offset
   uniform on :math:`[-W,W]`, common under both
   hypotheses. For any fixed mode at the first
   reset, couple its reading, conditional on the
   entire site's potential responses, to a
   uniform variable on :math:`[-W,W]` independent
   of those responses. Its shift has magnitude at
   most :math:`\ell`, so the probability of a
   coupling failure is at most :math:`\ell/W`.
   On success generate subsequent readings by
   adding the relative differences to this
   uniform variable. Coupling each opened site
   gives total variation error at most
   :math:`S_{\max}\ell/W` under a hard cap of
   :math:`S_{\max}` sites, even when the schedule
   depends on earlier readings and choices. The
   arbitrary persistent-offset model permits
   :math:`W` as large as needed for this error
   to be below :math:`\delta/4`.

   In the ideal coupled experiment the first
   reading is independent of the site's latent
   variables and its mode choice is uninformative.
   The second reset contributes relative entropy
   :math:`O(p^3)` for any first two modes. When a
   third reset is opened, its chosen mode and the
   decision to open it may depend on the first
   relative difference and on other sites.
   Conditional on the local history, the
   predictive density factors site by site.
   For each possible third mode, the expected
   nonnegative third-step divergence over the
   first relative difference is at most the
   divergence of that fixed three-reset
   difference experiment, by the chain rule.
   Dropping the indicator that this mode was
   chosen gives an upper bound, and summing over
   both possible modes costs a factor two.
   The first two modes are chosen before any
   relative difference at the site is observed,
   so this averaging uses their fixed-mode
   difference law. Consequently the total ideal
   transcript divergence is at most
   :math:`C S_{\max}p^3`. Any test with errors
   at most :math:`\delta` in the original
   experiment has errors at most
   :math:`5\delta/4` in the ideal experiment.
   The binary testing bound requires
   :math:`S_{\max}\gtrsim p^{-3}\log(1/\delta)`.
   Each opened site must pay for at least a site,
   a reset, and one reading to supply data.
   This gives the stated cost lower bound.

The exponent six depends on allowing site-dependent
conditional noise. With stationary noise independent of
the latent shape, within-mode differences give the
fourth-power small-cap result in the earlier chapter.
With at least four resets, the separate-reset product
uses independently matched differences and also
achieves the fourth-power order at fixed reset cap
under the second-moment condition.

The exact leading coefficients of chi-squared divergence
divided by :math:`p^3` are 1 for two target resets, 4 for
two target resets and one reference reset, and 18 for
three target resets. The order of the three modes does
not change these coefficients. Fewer than two target
resets give identical relative laws. Reproduce the
coefficients with
:code:`python -m tools.risk_research.projected_reset_tail_alias`.

Related acquisition-design work includes three-stage
variance-component estimation by `Loeza-Serrano and Donev`_
and repeated-measurement deconvolution by
`Delaigle, Hall, and Meister`_. Here the design criterion
is the budget for a width decision, with site-dependent
noise and explicit reference and reset protocols.

.. _Loeza-Serrano and Donev: https://doi.org/10.1016/j.csda.2012.10.008
.. _Delaigle, Hall, and Meister: https://arxiv.org/abs/0804.0713

Intermediate conditional moments
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

If conditional errors have a uniformly bounded absolute
:math:`r`-th moment for :math:`2\le r\le4`, the preceding
two- and three-reset arguments interpolate as follows.

.. prf:proposition:: Width bounds with an intermediate moment cap
   :label: prop-small-reset-moment-interpolation

   For :math:`R=2,3`, with the same charged cost and
   confidence factor as in
   :prf:ref:`thm-small-reset-second-moment-width`,
   the singleton-width budget has lower exponent
   :math:`3r/(r-1)` and upper exponent :math:`2+8/r`.
   In particular the exponents agree at :math:`r=2`
   and :math:`r=4`.

.. prf:proof::

   In the lower construction use
   :math:`\ell=(b_0/h)^{1/(r-1)}` and :math:`p=h/\ell`,
   so :math:`p\ell^r=b_0` remains fixed and small. The
   mean shift remains :math:`p\ell=h`, and the centered
   errors obey the variance and :math:`r`-th moment caps
   for small :math:`h` by choosing :math:`b_0`
   sufficiently small. The same relative difference
   experiments and persistent-offset coupling give
   entropy of order at most :math:`p^3` per site.
   Thus the lower exponent is :math:`3r/(r-1)`.

   For the upper bound write :math:`G_t` for the
   randomized block cosine contrast from the previous
   proof. Evaluate :math:`G_t-G_{2t}/16` on the same
   block. This cancels the leading fourth-order
   noise term without extra acquisitions. To verify
   the remaining bias, each conditional characteristic
   function has real part
   :math:`1-vt^2/2+O(|t|^r)` and imaginary part
   :math:`O(|t|^r)` for :math:`r\le3`. For
   :math:`r>3` the imaginary part also has a
   cubic Taylor term with error :math:`O(|t|^r)`.
   The linear pure-noise remainders cancel in the
   randomized contrast at each frequency. Of the
   nonlinear pure-noise terms, the real variance
   products give a multiple of :math:`t^4`. The
   other terms are :math:`O(|t|^{r+2})`, since
   the smallest remaining real product contains
   one order-two and one order-:math:`r` remainder,
   imaginary pairs have order at least
   :math:`2\min(r,3)\ge r+2`, and real triple
   products have order at least six.

   Multiplication by the latent phase in the
   mixed term also produces a term of order
   :math:`t^4 h^2` from the real remainders and,
   if :math:`r>3`, a cubic-imaginary expansion
   times the linear latent phase. The latter is
   another multiple of :math:`t^4` and cancels.
   Its remaining error is bounded by order
   :math:`|t|^{r+1}h` using bounded width.
   Thus the noise bias after subtraction is bounded
   by a constant times
   :math:`|t|^{r+2}+|t|^{r+1}h+t^4h^2`.
   The main latent term is

   .. math::

      \mathbb E[1-\cos(th(Z-Z'))-(1-\cos(2th(Z-Z')))/16].

   It is at least a constant times
   :math:`t^2 h^2` for small phases by its positive
   quadratic coefficient. Choosing
   :math:`t=b\Delta^{2/r}` for small fixed
   :math:`b>0` makes the null bias small relative to
   :math:`t^2\Delta^2` and leaves an alternative gap
   of order :math:`t^2 h^2`. Here
   :math:`2(r-1)/r\ge1` ensures the latent-noise
   remainder is small uniformly for :math:`h\ge\Delta`.

   The squared cosine remainder is bounded by
   :math:`C|y|^r` at argument :math:`y` for
   :math:`2\le r\le4`. Thus the block variance is
   at most order :math:`|t|^r(1+h^r)`. Dividing by
   the squared signal gap and applying the grouped
   median argument gives
   :math:`O(\Delta^{-(2+8/r)}\log(1/\delta))`
   blocks. The physical charges per block stay fixed.

For :math:`2<r<4` the two exponents leave a gap.
At :math:`r=3`, for example, the lower and upper
exponents are :math:`9/2` and :math:`14/3`.
