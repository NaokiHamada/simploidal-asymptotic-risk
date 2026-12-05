A Hausdorff allowance from noisy reference sites
================================================

A fitted chart envelope can use a supplied Hausdorff error
allowance, as in :doc:`refined_chart_validation_envelopes`.
An independent noisy reference cloud gives a finite-sample
allowance when the reference distribution assigns enough
mass near every point of its support. This calculation
requires no chart or parameter labels. For the lower-mass
covering argument in support estimation, see
`Chazal et al.`_

Let :math:`S\subset\mathbb R^d` be the compact support of
a probability law :math:`\mu`. Suppose known constants
:math:`c>0`, :math:`m>0` and :math:`r_0>0` satisfy

.. math::

   \mu(\overline B(x,r))\ge c r^m
      \qquad(x\in S,\ 0<r\le r_0).

The reference sites :math:`X_1,\ldots,X_n` are independent
samples from :math:`\mu`. Observe :math:`H` independent
:math:`N(X_i,\sigma^2 I_d)` coordinate readings at each
site. Let :math:`Y_i` be their average and :math:`Y` the
set of averages. Use a fixed upper bound :math:`\sigma_U`
on the noise scale, or condition on a fresh calibration
value covering :math:`\sigma`.

.. prf:proposition:: Independent reference allowance for fitted support
   :label: prop-noisy-reference-hausdorff-allowance

   Put

   .. math::

      r = \left[\frac{1+\log(2^m n/\alpha_1)}{nc}\right]^{1/m},
      \qquad
      s = \sigma_U \sqrt{\frac{2d\log(2dn/\alpha_2)}{H}},

   and assume :math:`r\le r_0`. Let :math:`\widehat S`
   be a fitted compact candidate and :math:`G` a finite
   subset of it with fill distance at most :math:`\eta`.
   Then with probability at least :math:`1-\alpha_1-\alpha_2`,

   .. math::

      d_{\mathrm H}(\widehat S,S)
          \le d_{\mathrm H}(G,Y)+\eta+2r+s.

   Both the empirical Hausdorff distance and the fill
   distance can be calculated or upper-bounded from the
   candidate and observed reference data. If the noise upper
   bound has its own independent coverage failure probability,
   add that probability to the error bound.

.. prf:proof::

   Pick a maximal set of points in :math:`S` with pairwise
   distances greater than :math:`r`. It is an
   :math:`r`-net, and its radius-:math:`r/2` balls are
   disjoint. Each such ball has mass at least
   :math:`c(r/2)^m`, so the net has at most
   :math:`2^m/(c r^m)` points. The chance any radius-:math:`r`
   ball around a net point contains no latent reference site
   is at most

   .. math::

      \frac{2^m}{c r^m}\exp(-nc r^m)\le\alpha_1.

   The inequality follows from the definition of :math:`r`.
   On the covering event, every point
   of :math:`S` is within :math:`2r` of a latent reference
   site. The sites themselves belong to :math:`S`.

   The coordinatewise Gaussian tail bound and a union bound
   over all :math:`dn` coordinate deviations show that
   :math:`\max_i\|Y_i-X_i\|\le s` with probability at least
   :math:`1-\alpha_2`. Matching each observed average to its
   latent site gives a Hausdorff bound of :math:`s` between
   the corresponding finite sets. Apply the triangle
   inequality to the candidate, its grid, the noisy
   averages, the latent sites and the true support.

For a grid on an arc with known parametrization speed bound
:math:`L`, a uniform parameter mesh of step :math:`h` including
both ends has fill distance at most :math:`Lh/2`. Compute the
Hausdorff distance to the finite reference averages using nearest
neighbors in both directions. The candidate-to-reference direction
accounts for regions represented in the candidate but missing from
the reference sample.

The mass assumption is essential for a uniform allowance on an
unknown support. A law can hide an arbitrarily distant support
point with arbitrarily small positive mass. With probability close
to one the reference sample misses that point, so the data agree
with a law lacking it. Repeating each sampled site gives no new
latent locations. The theorem uses independent reference draws
from the support whose Hausdorff distance is of interest. If reused
under an alternative with extra support, those extra sites can
increase the allowance and reduce a subsequent separated-mass
test's power.

Reference site count versus repeat depth
----------------------------------------

Under a hard reference budget :math:`R=n(p+H)`, opening more sites
reduces the covering term and repeating each site reduces the
coordinate error. With fixed positive :math:`\sigma_U,c` and
:math:`p`, one balance for large :math:`R` chooses

.. math::

   n\asymp R^{m/(m+2)}(\log R)^{(2-m)/(m+2)},\qquad
   H\asymp R^{2/(m+2)}(\log R)^{(m-2)/(m+2)}.

Substituting these orders in the two terms gives
:math:`r,s=O(((\log R)^2/R)^{1/(m+2)})` at fixed failure
probabilities and ambient dimension. The candidate fit error
enters through the empirical Hausdorff distance term.

A sharper budget for the outward direction
------------------------------------------

When the main objective is to rule out an extension beyond a
candidate, the opposite Hausdorff direction can be omitted.
Let :math:`P` be a fitted finite union of orthonormal boxes,
including their boundaries, and test :math:`S\subseteq P`
against a point of :math:`S` at distance greater than
:math:`\delta` from :math:`P`. Let :math:`p` be the price
for opening a site in addition to charging one unit per
coordinate reading. Keep the same lower-mass assumption
and repeatable Gaussian reading protocol.

.. prf:theorem:: One-sided support validation at a geometric resolution
   :label: thm-one-sided-reference-support-resolution

   Fix the dimension, the number of boxes, the lower-mass
   constants, and type-I and type-II errors below one half.
   For small :math:`\delta` and known :math:`\sigma>0`,
   at a cap large enough to allow order
   :math:`1+(\sigma/\delta)^2\log(1/\delta)` readings
   per site, a hard budget of order

   .. math::

      \delta^{-m}(p+1+\sigma^2/\delta^2)

   suffices using sequential validation. Conversely, the same
   order is necessary in the worst case over the stated
   lower-mass class and box unions, at any repeat cap and
   for arbitrary adaptive site revisits. A finite positive
   upper bound on the noise scale can be used in the upper
   bound in place of :math:`\sigma`.

.. prf:proof::

   A point of :math:`S` more than :math:`\delta` from
   :math:`P` has a radius-:math:`\delta/2` neighborhood
   in which all latent points are at least :math:`\delta/2`
   away from every box, by the Lipschitz property of distance
   to :math:`P`. Its sampling mass is at least
   :math:`\varepsilon=c(\delta/2)^m`. In an orthonormal
   box, the distance is the norm of at most :math:`d`
   positive facet violations. Every point in this neighborhood
   is therefore separated from each box by a facet gap
   at least :math:`\Delta=\delta/(2\sqrt d)`.
   Apply :prf:ref:`prop-unlabeled-union-sequential-validation`
   with order :math:`\varepsilon^{-1}` planned sites, and
   treat its inconclusive outcome as rejection for the
   binary test. The probability of that event under the
   null can be made small at the stated budget. The same
   proposition gives the sufficient per-site cap after
   substituting the gap and site count.

   For a lower bound take a box with a point :math:`x_0`
   on one facet. Use a null law concentrated there. The
   alternative adds mass :math:`\varepsilon'=c(2\delta)^m`
   at :math:`x_1=x_0+2\delta e` for outward normal :math:`e`.
   For small :math:`\delta`, both laws meet the lower-mass
   assumption. Balls of radius below :math:`2\delta` at
   the second point have mass :math:`\varepsilon'`, and
   balls of larger radii there contain both points. The
   first point already has mass at least :math:`\varepsilon'`.
   Couple the experiments through independent Bernoulli
   marks of probability :math:`\varepsilon'`. A mark selects
   the second point only under the alternative. Until a
   marked site is opened, the data agree. This implies a
   budget lower bound of order :math:`(p+1)/\varepsilon'`.

   Augment the transcript by the marks, which the procedure
   itself does not observe. Relative entropy from the null
   to the alternative is charged only for readings of
   marked sites, at :math:`2\delta^2/\sigma^2` per reading.
   Under the null the choices made by the procedure are
   independent of the marks. The expected number of
   readings at marked sites is at most the hard budget
   times :math:`\varepsilon'`. The chain rule and the
   total-variation bound by relative entropy give the
   additional budget lower bound of order
   :math:`\sigma^2/(\varepsilon'\delta^2)`.

Accepting a candidate at this resolution rules out a missed
extension with the stated testing error. The reverse direction
of Hausdorff distance requires support for every part of the
candidate and is outside this testing statement. The sharp
outward rate can avoid the logarithmic budget factors in the
supremum-error reference allowance because it suffices to find
one separated neighborhood with the guaranteed mass.

Replaying the reference design
------------------------------

.. code-block:: console

   python -m tools.risk_research.noisy_hausdorff_calibration_demo

The experiment uses two crossing quadratic arcs and a fixed
perturbed candidate. The lower-mass constant is obtained from
the support's two uniform parameter laws and a bound on each
arc's speed. The grid comparison upper-bounds the candidate's
true Hausdorff error by 0.031040. The reference design pays two
units per opened site and one per reading, with a hard budget
of 16,000. The supplied reading-noise upper bound is 0.045,
while the simulator uses 0.035.

.. list-table:: Reference allocations and resulting allowances
   :header-rows: 1

   * - Sites
     - Readings per site
     - Covering slack
     - Noise slack
     - Median allowance
   * - 128
     - 123
     - 0.692130
     - 0.025568
     - 0.792470
   * - 512
     - 29
     - 0.196471
     - 0.056214
     - 0.295033
   * - 1454
     - 9
     - 0.075398
     - 0.105459
     - 0.239964
   * - 2048
     - 5
     - 0.054978
     - 0.143435
     - 0.270070

The allocation with 1,454 sites minimizes the displayed covering
plus noise slack over the searched integer budgets. All allowances
in the 96 trials per allocation exceeded the grid upper bound on
true fit error. At this budget the certified allowance is much
larger than the candidate's actual error, which limits the spatial
resolution of a subsequent validation test.

The same script replays the outward test on the lower-bound
fixture, with a singleton null at a box facet and rare sites
0.24 beyond it under the alternative. With 0.008 outward mass,
the test confirmed all 96 alternatives and no null trials.
The median validation charge was 800 readings at the null and
112.5 at the alternative, with no budget exhaustion. This
comparison isolates the outward direction from candidate-to-support
coverage.

.. _Chazal et al.: https://jmlr.org/papers/v16/chazal15a.html
