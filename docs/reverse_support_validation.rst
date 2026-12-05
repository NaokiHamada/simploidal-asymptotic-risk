Validating that a fitted chart has reference support
====================================================

The outward test of :doc:`noisy_hausdorff_calibration`
looks for true support beyond a candidate. The other
Hausdorff direction asks whether every part of the candidate
has true support nearby. When the sampling law has both lower
and upper bounds on local mass, neighborhood frequencies of
noisy means give a direct test of that direction. The
measurement depth can be chosen at the spatial resolution
without controlling the maximum measurement error over all
reference sites.

Let :math:`S` be the support of the reference law
:math:`\mu`, and let :math:`P` be a compact candidate.
Fix a resolution :math:`\delta>0` and a finite subset
:math:`G\subset P` of fill distance at most :math:`\delta/4`.
Use :math:`N` independent sites from :math:`\mu` and :math:`H`
independent :math:`N(x,\sigma^2 I_d)` readings at each site.
Write :math:`Y_i` for the mean of those readings, with
:math:`\sigma>0`, and assume
for constants :math:`c,C,m,r_0>0` that

.. math::

   \mu(\overline B(x,r))\ge c r^m
       \quad(x\in S,\ 0<r\le r_0),\qquad
   \mu(\overline B(g,r))\le C r^m
       \quad(g\in\mathbb R^d,\ r>0).

An upper bound given only for centered balls in the support and
radii at most :math:`r_0` implies the displayed upper bound
with a larger constant. For a nonempty off-center ball use a
center in the support and twice the radius. For larger radii
use total mass one.

.. prf:proposition:: Reverse support validation with repeated noisy readings
   :label: prop-reverse-support-validation

   Fix the local-mass constants and ambient dimension. For
   :math:`\delta/8\le r_0`, test :math:`P\subseteq S`
   against :math:`\sup_{p\in P}\operatorname{dist}(p,S)>
   \delta`. There is a test with both error probabilities at
   most :math:`\alpha` using

   .. math::

      H=O(1+\sigma^2/\delta^2),\qquad
      N=O\!\left(\delta^{-m}\log(|G|/\alpha)\right).

   It compares, for every grid point :math:`g\in G`, the
   frequency of reference means within :math:`\delta/4`
   of that point to a fixed threshold of order
   :math:`\delta^m`. It rejects if any of those frequencies
   falls below the threshold.

.. prf:proof::

   Under the null, each grid point is in :math:`S`. A
   radius-:math:`\delta/8` neighborhood of it has mass at
   least :math:`c(\delta/8)^m`. A site in that neighborhood
   has probability at least one half of producing a reference
   mean in the radius-:math:`\delta/4` ball when
   :math:`H\ge C_1(1+\sigma^2/\delta^2)`. This follows
   from the Gaussian coordinate tail bound, taking
   :math:`C_1` sufficiently large. The null frequency
   probability is at least :math:`q_0=c(\delta/8)^m/2`.

   Under the alternative, some grid point is farther than
   :math:`3\delta/4` from the support by the fill distance.
   For this grid point, split the latent support into shells
   of radii :math:`2^j\delta/2` to :math:`2^{j+1}\delta/2`
   for :math:`j\ge0`. A site in such a shell must move by at
   least :math:`2^j\delta/4` to reach the test ball. The
   Gaussian tail bound and the upper local-mass bound give
   total probability of reaching the test ball at most

   .. math::

      C'\delta^m \sum_{j\ge0} 2^{jm}
                             \exp(-c' H4^j\delta^2/\sigma^2).

   A sufficiently large :math:`C_1` makes this at most
   :math:`q_0/2`. Thus a threshold :math:`3q_0/4` distinguishes
   the hit frequencies. Bernstein's inequality gives a tail
   of order :math:`e^{-c''Nq_0}` under both hypotheses at
   the relevant grid points. One can apply it at the
   extremal probabilities :math:`q_0` and :math:`q_0/2`
   by stochastic monotonicity. Under the null sum the error
   bound over :math:`G`. Under the alternative it suffices
   to detect the one separated grid point. The same noisy
   means are used for all grid points, so independence is
   required over sites only.

At opening price :math:`p`, the cost is bounded by a constant
times :math:`\delta^{-m}(p+1+\sigma^2/\delta^2)\log(|G|/\alpha)`.
A safe noise upper bound can replace :math:`\sigma`. Unlike a
Hausdorff bound based on controlling all reference noise vectors,
this test avoids a second logarithm in the depth. A larger
covering requirement for the candidate still costs a logarithm
in the count of sites.

A two-sided validation test with fit tolerance
----------------------------------------------

The two directions can be combined for fitted planar arcs whose
curvature is bounded as in :doc:`refined_chart_validation_envelopes`.
For a resolution :math:`\delta`, test the tolerance null
:math:`d_{\mathrm H}(P,S)\le\delta/16` against
:math:`d_{\mathrm H}(P,S)>\delta`. Here :math:`P` is the
fitted arc set, and :math:`G` is its :math:`\delta/4`-net.
Use the same lower and upper local-mass assumptions on the
reference law.

For outward validation, fit chord rectangles with allowance
:math:`\delta/16` and with interpolation error at most
:math:`\delta/16`. Their union contains the true support
under the tolerance null. Every point of their union is
within :math:`(\sqrt2/8+1/16)\delta<\delta/2` of the
candidate arc set, by the chord-to-arc distance calculation.
If a support point is farther than :math:`\delta` from
:math:`P`, it is farther than :math:`\delta/2` from the
rectangles. Use :prf:ref:`thm-one-sided-reference-support-resolution`
at the latter resolution. The number of rectangles can grow
as :math:`\delta` decreases. The site read cost and sufficient
cap then use the corresponding logarithmic region factors
from :prf:ref:`prop-unlabeled-union-sequential-validation`.

For the reverse direction, the tolerance null gives a support
point at distance at most :math:`\delta/16` from each grid
point. Take latent sites within :math:`\delta/16` of that
support point. With noise norm at most :math:`\delta/8`,
their averages lie in the radius-:math:`\delta/4` test ball.
The proof of :prf:ref:`prop-reverse-support-validation`
therefore applies with this smaller lower-mass radius, leaving
the sample orders unchanged. A candidate point farther than
:math:`\delta` from :math:`S` still gives a distant grid
point by the original fill-distance argument.

Use independent reference cohorts for the two tests and split
the target error probability between them. Reject if either
direction rejects. Under the tolerance null both tests have
their stated null guarantees. Under the separated alternative
at least one of the two power guarantees applies. An independently
calibrated upper variance bound may be shared, adding its
coverage failure probability once. The test's acceptance is
a two-sided statement at the stated spatial resolution, with
a gap between the guaranteed acceptance and rejection regimes.

Why the opening logarithm can be necessary
------------------------------------------

For :math:`m=1` one can already see a logarithmic site lower bound
with noiseless observations. Let :math:`M` disjoint line intervals
of length :math:`\delta=1/(5M)` be spaced at period
:math:`5\delta`, and take their union as the candidate. The null
law is uniform over the intervals, while the alternatives each
delete one interval and are uniform over the others. Their supports
satisfy upper and lower mass bounds of exponent one with constants
uniform in :math:`M`, for radii at most 0.1. The upper bound follows
from the maximum density on the line. For the lower bound, at
radii up to :math:`\delta` an interval itself supplies length at
least the radius. At radii through :math:`20\delta` the containing
interval supplies length :math:`\delta`. At larger radii there
are at least a constant times :math:`r/\delta` retained
intervals in the ball, even after deletion. The omitted interval
has points farther than :math:`\delta` from the alternative
support.

Conditional on the interval label, the observed position is
uniform on that interval under both hypotheses. On the sequence
of :math:`N` interval labels, the equal mixture of the
:math:`M` deletion alternatives has chi-square divergence from
the null equal to

.. math::

   \frac1M\left(1+\frac1{M-1}\right)^N
   +\left(1-\frac1M\right)
        \left(1-\frac1{(M-1)^2}\right)^N-1.

This follows by forming the pairwise products of likelihood
ratios. For equal deletions the one-site product has expectation
:math:`1+1/(M-1)`, and for distinct deletions it has expectation
:math:`1-1/(M-1)^2`. Independence raises each to the power
:math:`N`. For :math:`N` at most a sufficiently small multiple
of :math:`M\log M` the divergence tends to zero, requiring order
:math:`\delta^{-1}\log(1/\delta)` openings for small fixed
errors. The same lower bound holds for noisy repeated readings
because the noiseless locations could simulate them. This
argument does not give a read-depth lower bound when the
noise variance dominates the opening cost.

Replaying the reverse test
--------------------------

.. code-block:: console

   python -m tools.risk_research.reverse_support_validation_demo

The script checks the deletion-mixture chi-square formula exactly
on four intervals and then evaluates it at half the coupon-collector
scale for larger examples. In the noisy reference replay, two true
quadratic arcs are sampled at 4,096 sites. Candidates use those arcs
or extend the first arc's parameter interval by 0.14 or 0.22.
The geometric resolution is 0.12 and neighborhoods around the grid
points have radius 0.03.

.. list-table:: Rejections out of 96 trials per candidate
   :header-rows: 1

   * - Repeat depth
     - True candidate
     - Extension 0.14
     - Extension 0.22
   * - 1
     - 51
     - 51
     - 96
   * - 4
     - 1
     - 3
     - 96
   * - 12
     - 0
     - 76
     - 96

The repeat-depth comparison fixes the number of sites and the
frequency threshold. The smallest depths illustrate the effect of
locations moving into and out of the test neighborhoods under
noise. The theoretical depth choice uses the stated lower and upper
local-mass bounds.
