Response screening from a weak directional pilot
================================================

A screening direction needs enough overlap with the latent line
for its responses to contain signal. Repeating the screening
reading itself can compensate for small overlap. This permits
an angular gain in dimensions where the raw budget cannot
estimate the line accurately by common-depth PCA.

Use the Gaussian model of
:doc:`projected_weak_gaussian_screening`, with unit reading noise
variance, latent variance :math:`\lambda\in(0,1]`, ambient
dimension :math:`d\ge2`, budget :math:`N` and effective repeat
cap :math:`H=\min(M,N)`.

.. prf:theorem:: Adaptive Gaussian angular risk in arbitrary dimension
   :label: thm-gaussian-weak-direction-pilot

   The minimax squared projector risk with supplied latent
   variance is of order

   .. math::

      R(\lambda)=\min\left(1,
        \frac{d-1}{N\lambda\log(1+H\lambda)}
      \right)

   for all dimensions, budgets and repeat caps. A procedure
   that does not know :math:`\lambda` also attains this same
   upper bound pointwise for every :math:`\lambda\in(0,1]`.

.. prf:proof::

   The lower bound is :prf:ref:`thm-weak-gaussian-response-screening`.
   Its upper proof covers :math:`H\lambda\le1` and
   :math:`N\lambda\ge C d`. Write
   :math:`L=N\lambda`, :math:`B=H\lambda` and
   :math:`\rho=d/L`. In the remaining regimes
   :math:`\rho` is bounded below by a fixed constant.
   The trivial projector bound suffices if
   :math:`\rho/\log(1+B)` exceeds a sufficiently small fixed
   constant. Otherwise :math:`B` is arbitrarily large
   relative to :math:`1+\rho` by choosing that constant
   small, and :math:`L\ge B` with
   :math:`\rho\lesssim\log(1+L)`.

   Choose pilot depth
   :math:`m=\min(H,\lfloor N/(4n_0)\rfloor)` where
   :math:`n_0=\lceil C_1\log(e+L)\rceil`, and use
   :math:`n=\lfloor N/(4m)\rfloor` pilot sites. With the
   small risk cutoff above, :math:`x=m\lambda` exceeds a
   sufficiently large multiple of :math:`1+\rho`. Indeed
   :math:`B/(1+\rho)` and
   :math:`L/[(1+\rho)\log(e+L)]` both become arbitrarily
   large in this regime. Floors give only fixed factors.
   Also :math:`n\ge n_0` and :math:`nm\asymp N`.

   Stack the pilot means as columns of a :math:`d\times n`
   matrix :math:`Y=\sqrt\lambda\,u z^\top+G/\sqrt m`, with
   independent standard Gaussian :math:`z` and :math:`G`.
   Let :math:`b` be the leading unit eigenvector of
   :math:`Y^\top Y`. For analysis, subtract
   :math:`(d/m)I` from that matrix. The leading signal
   is :math:`\lambda zz^\top` and the perturbation is the
   sum of the crossed signal-noise term and the centered
   Gaussian Gram matrix. Gaussian concentration gives,
   except with probability :math:`C e^{-c n}`,

   .. math::

      \|z\|\asymp\sqrt n,\quad
      \|G^\top u\|\lesssim\sqrt n,\quad
      \|G^\top G-dI\|\lesssim\sqrt{dn}+n.

   For the last estimate apply the chi-square tail bound
   to :math:`\|Gv\|^2` on a fixed sphere net in
   :math:`\mathbb R^n`. The same bound gives
   :math:`\|G\|\lesssim\sqrt d+\sqrt n`. Relative to
   :math:`\lambda n`, the perturbation is at most order
   :math:`x^{-1/2}+x^{-1}(\sqrt{d/n}+1)`. Since
   :math:`d/n\lesssim\rho x` and
   :math:`x\gg1+\rho`, this is a small fixed constant.
   The variational eigenvector bound gives
   :math:`|z^\top b|\gtrsim\sqrt n`.

   Use the line of :math:`Yb` as pilot, with unit vector
   :math:`e`. The numerator
   :math:`|u^\top Yb|` is at least order
   :math:`\sqrt{\lambda n}`: the error there is bounded
   by :math:`\|G^\top u\|/\sqrt m`, smaller by a factor
   of order :math:`x^{-1/2}`. The norm of :math:`Yb` is at
   most order :math:`\sqrt{\lambda n}+\sqrt{d/m}`,
   using :math:`x\ge1`. Consequently the pilot obeys

   .. math::

      |e^\top u|^2\gtrsim\frac{1}{1+\rho}

   with failure probability of order :math:`L^{-2}`
   or smaller by the choice of :math:`n_0`.

   Take one screening batch of depth
   :math:`s=\lceil(1+\rho)/\lambda\rceil` at each of
   :math:`S=\lfloor N/(4s)\rfloor` new sites. For the
   proof choose the sign of :math:`u` so
   :math:`\alpha=e^\top u\ge0`. The scalar screening
   projection :math:`T` of a site mean has variance
   :math:`\lambda\alpha^2+1/s`. Conditional on that
   projection, the latent scalar has mean
   :math:`\lambda\alpha T/(\lambda\alpha^2+1/s)` and
   variance at most :math:`\lambda`. On the good pilot
   event, :math:`s\lambda\alpha^2` is bounded below by
   a positive constant. Thus the sign-corrected
   conditional latent mean is at least a constant
   times :math:`\sqrt\lambda` multiplied by the
   absolute standardized screening projection.
   Standardizing would multiply all site scores by the
   same factor, so the procedure only ranks their
   observed magnitudes.

   Retain the :math:`k=\max(K,\lceil N/(64H)\rceil)`
   largest magnitudes, with :math:`K` a large fixed
   constant. Take :math:`\ell=\min(H-s,\lfloor N/(8k)\rfloor)`
   new readings at each selected site. Since
   :math:`H/s\asymp B/(1+\rho)` is large,
   :math:`H-s\ge H/2` and :math:`k\ell\gtrsim N`.
   All costs are charged to the raw budget. The
   screening ratio satisfies

   .. math::

      S/k\asymp
      \min\left(\frac{N}{Ks},\frac{H}{s}\right),\qquad
      \log(S/k)\asymp\log(1+B).

   For the log comparison use :math:`\rho\lesssim \log(1+B)` and :math:`B\le L`. In particular the
   retained fraction is small and
   :math:`S\gtrsim L/\log(e+L)`. Apply the Gaussian
   order-statistic and sign-corrected mean bounds from
   :prf:ref:`thm-gaussian-response-screening` to the
   standardized scores. Except with probability
   :math:`C e^{-c S^{3/4}}+e^{-c k\log(S/k)}`, the
   selected latent average after sign correction is at
   least order :math:`\sqrt{\lambda\log(S/k)}`. Since
   :math:`k\ge K` and :math:`k\log(S/k)` increases
   for :math:`k<S/e`, these probabilities together
   are of order at most :math:`L^{-2}` by taking
   :math:`K` sufficiently large.

   The vector average of fresh repeat readings, with
   the screening sign correction, has noise covariance
   :math:`I/(k\ell)`. Its line therefore has squared
   projector risk bounded by order
   :math:`d/(k\ell\,\lambda\log(S/k))+L^{-2}`,
   using the same vector normalization bound as in
   :prf:ref:`thm-gaussian-response-screening`. This is
   the asserted rate.

   To remove knowledge of :math:`\lambda`, use the trace
   comparison of :prf:ref:`thm-unknown-gaussian-screening-width`
   with the larger scale-dependent quantity

   .. math::

      \eta(t)=\frac{Nt}{d}\min(\sqrt d,Ht).

   The trace blocks themselves are unchanged. The block
   cost at scale :math:`t` is at most order
   :math:`N/\eta(t)`. Take order
   :math:`\log(e+\eta(t))` blocks at each dyadic scale
   with :math:`\eta(t)\ge E_0`, where :math:`E_0` is a large
   fixed constant. The geometric expense bound now uses
   :math:`\eta(t)`, which also grows at least linearly
   with scale. It reserves a fixed fraction of the budget
   for fresh data. The same union bound on the crossing
   gives a constant-factor estimate of :math:`\lambda`
   with failure probability of order
   :math:`\eta(\lambda)^{-3}` whenever
   :math:`\eta(\lambda)\ge16E_0`.

   In the nontrivial risk regime
   :math:`\rho/\log(1+B)` is small. If :math:`B\le1`,
   then :math:`\eta(\lambda)=B/\rho` and making the
   risk cutoff small ensures the needed pilot accuracy
   and failure bound. If :math:`1<B\le\sqrt d`, then
   :math:`\eta(\lambda)=B/\rho` and
   :math:`\rho\lesssim\log(1+B)`, so
   :math:`\eta(\lambda)^{-3}\lesssim \rho/\log(1+B)` and the pilot cutoff can again be
   made sufficiently small in risk units. If
   :math:`B>\sqrt d` then
   :math:`\eta(\lambda)=L/\sqrt d`. In this case
   :math:`d\lesssim L\log(1+L)` and
   :math:`\sqrt d\log(1+B)\lesssim L^2`,
   giving the same failure bound. Here
   :math:`\eta(\lambda)\ge16E_0` also follows by
   making the risk cutoff sufficiently small; bounded
   :math:`L` has risk bounded below for :math:`d\ge2`.
   These inequalities are unchanged, up to universal
   factors, when the non-pilot part uses its remaining
   fixed fraction of the budget.

   Conditional on a good trace comparison, use its
   scale in place of :math:`\lambda` to choose depths,
   screen counts and the branch of the procedure.
   All branch thresholds may be enlarged by universal
   factors to allow the pilot's constant-factor
   uncertainty. In particular a bounded-cap branch may
   use common depth when :math:`B` is bounded, and a
   well-resolved dimension may use the screening
   estimator with a strong angular pilot. In the
   remaining branch the proof above uses only the two
   inequalities :math:`x\gg1+\rho` and
   :math:`s\lambda\gtrsim1+\rho` in the depth choices,
   together with the same cap and budget comparisons.
   They hold after changing the depth constants. On
   trace failure any output projector still has squared
   loss at most two. This completes the pointwise
   angular upper bound without knowing the variance.

The weak pilot uses a small Gram matrix of site means, even
when the output dimension is large. Its purpose is to supply
a projection with detectable signal after screening repeats.
In the regime where screening is useful, the additional
screening depth preserves the logarithmic order of the gain.


Finite-budget comparison at weak pilot overlap
----------------------------------------------

The comparison module also includes a 3,072-dimensional fixture with
latent variance :math:`1/16` and 32,768 raw readings. Here
:math:`N\lambda=2048` and the mean squared overlap of the pilot
direction with the true line is only around 0.12. The simulator
computes pilot PCA through the site Gram matrix and screens with
scalar projections of independent site means.

.. code-block:: console

   python -m tools.risk_research.projected_gaussian_screening_demo

.. list-table:: Gaussian weak pilot, seed 4253039, 128 trials per row
   :header-rows: 1

   * - Repeat cap
     - Selected sites
     - Follow-up depth
     - Pilot squared overlap
     - Screened squared loss
     - Common-depth squared loss
   * - 1024
     - 17
     - 965
     - 0.1118
     - 1.5698
     - 1.2358
   * - 8192
     - 4
     - 4104
     - 0.1209
     - 1.3190
     - 1.2220
   * - 32768
     - 4
     - 4104
     - 0.1151
     - 1.4021
     - 1.2097

Common depth 1024 has lower empirical mean loss at each tested cap.
The screened policy uses its additional readings at four retained
sites for both larger caps. The stable scale comparison in the proof
concerns asymptotic minimax order, while this example records the cost
of a weak pilot at one finite budget.
