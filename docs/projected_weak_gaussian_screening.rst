Response screening at small Gaussian widths
===========================================

Suppose the latent scalar in :doc:`projected_gaussian_screening`
has supplied variance :math:`0<\lambda\le1`, so a site reading is
:math:`Y_{ij}=Z_i u+\epsilon_{ij}` with
:math:`Z_i\sim N(0,\lambda)` and unit isotropic Gaussian reading
noise. Set :math:`H=\min(M,N)` as before and measure angular loss
by squared Frobenius distance between projectors. For the latent
covariance square root the same risk is multiplied by
:math:`\lambda`. The effective repeat cap is :math:`H\lambda`:
only after a site is measured at its latent variance scale can
selection produce a logarithmic gain.

.. prf:theorem:: Angular information at a supplied Gaussian width
   :label: thm-weak-gaussian-response-screening

   For :math:`d\ge2`, the adaptive minimax projector risk is
   bounded below by a universal constant times

   .. math::

      \min\left\{1,\frac{d-1}{N\lambda\log(1+H\lambda)}\right\}.

   This order is attained when :math:`H\lambda\le1`, or when
   :math:`N\lambda\ge C d` for a sufficiently large universal
   :math:`C`. In particular, the lower and upper bounds agree in
   the capped regime where :math:`H\lambda\le1` without any
   condition on dimension or budget.

   For predetermined acquisition, the minimax order at all
   budgets is

   .. math::

      \min\left\{1,\frac{d-1}{N\lambda\min(1,H\lambda)}\right\}.

.. prf:proof::

   Consider two axes :math:`u,v` and set
   :math:`D=P_u-P_v` and :math:`\gamma=\|D\|_{\mathrm{op}}`.
   Work under :math:`u`. At a site with :math:`k` past readings
   let :math:`S_k` be their vector sum. Conditional on the
   complete history, the site posterior under a candidate
   axis :math:`a\in\{u,v\}` has scalar variance
   :math:`\nu_k=\lambda/(1+k\lambda)` and mean
   :math:`\nu_k a^\top S_k`. The adaptive site choices
   supply no additional likelihood factors once the seed and
   the observed responses are conditioned on. Thus the next
   reading is Gaussian with mean :math:`\nu_k P_a S_k` and
   covariance :math:`I+\nu_k P_a`.

   Gaussian relative entropy of these predictions is at most
   order :math:`\nu_k^2(\gamma^2+\|D S_k\|^2)`. The covariance term
   uses the equal-determinant rank-one rotation calculation,
   while the inverse candidate covariance has operator norm at
   most one in the mean term. Restrict to the plane spanned by
   the two axes, with basis the true axis :math:`u` and one
   orthogonal direction. Write :math:`S_k^{\parallel}` and
   :math:`S_k^{\perp}` for those coordinates. Since
   :math:`D` vanishes outside the plane, the entropy bound
   is at most a universal constant times

   .. math::

      \lambda^2\gamma^2\left[
        1+\left(\frac{S_k^{\parallel}}{1+k\lambda}\right)^2
         +\left(\frac{S_k^{\perp}}{1+k\lambda}\right)^2
      \right].

   Preassign the infinite Gaussian response sequence at every
   prospective site independently under :math:`u`. Given the
   acquisition seed and all other site sequences, the final
   number :math:`m_i` of visits to site :math:`i` is a stopping
   time in its own reading index. Whether the policy makes its
   next visit to that site is determined by its current prefix
   and the already assigned other sequences. This argument also
   covers unopened sites with :math:`m_i=0`.

   The Gaussian process
   :math:`S_k^{\parallel}/(1+k\lambda)` has law
   :math:`B_{\tau_k}` for Brownian motion
   :math:`B` at times :math:`\tau_k=k/(1+k\lambda)`.
   For :math:`k\le j` its covariance with the analogous
   value at :math:`j` is :math:`\tau_k`. Independently,
   :math:`S_k^{\perp}` is a standard Brownian motion
   :math:`\widetilde B_k` at integer times. Fill in independent
   Brownian bridges between the observation times. Conditional
   on the other site sequences and the seed, the continuous
   times :math:`\tau_{m_i}` and :math:`m_i` are stopping times
   in the respective Brownian filtrations enlarged with the
   independent full path of the other coordinate and any
   remaining independent coordinate paths.

   If :math:`H\lambda\le1`, the expectation of the maximum
   square of either normalized coordinate before a site stops
   is at most :math:`4\mathbb E[m_i]` by the stopped
   Brownian maximal inequality and
   :math:`\tau_{m_i}\le m_i`. In the orthogonal coordinate
   one can discard the denominator for this bound.
   Since a site has at most :math:`H` readings, the entropy
   chain rule bounds the overall relative entropy by
   order :math:`N H\lambda^2\gamma^2`.

   For :math:`H\lambda\ge1` we use the stronger stopped
   tails. At each site both maxima, denoted separately
   by :math:`V_i` below, satisfy for :math:`t>0`

   .. math::

      \Pr(V_i>t)\ \le\
        C\,\frac{\mathbb E[m_i]}{t^2}\exp(-c\lambda t^2).

   For the parallel coordinate the continuous maximum is
   taken up to :math:`\tau_{m_i}`, which is bounded by
   :math:`1/\lambda`. Reaching absolute level :math:`t/2`
   before stopping has probability at most
   :math:`16\mathbb E[m_i]/t^2` by the stopped maximal
   inequality. Conditional on that hit, the strong
   Markov property and the reflection bound give
   probability at most :math:`C e^{-c\lambda t^2}` of
   subsequently traveling an additional distance :math:`t/2`
   in the remaining Brownian time, even without stopping.
   The intersection gives the stated tail.

   For the orthogonal coordinate use the continuous
   maximum of :math:`|\widetilde B_s|/(1+\lambda s)`
   through time :math:`m_i`. To reach level :math:`t`,
   first hit the lower moving boundary
   :math:`(t/2)(1+\lambda s)` at a time :math:`s` before
   stopping. The first hit has probability at most
   :math:`16\mathbb E[m_i]/t^2` since the boundary is
   at least :math:`t/2`. From that hit, reaching either
   upper boundary requires absolute Brownian displacement
   at least :math:`(t/2)(1+\lambda s)+t\lambda r` after
   elapsed time :math:`r`. The exponential martingale
   bound for Brownian motion against a linear boundary
   gives probability at most :math:`2\exp(-\lambda t^2)`
   conditional on the first hit. The bound applies over
   arbitrary further time, without stopping. See the
   `MIT notes on Brownian motion with drift`_ for this
   hitting probability.

   With :math:`T=(C_0/\lambda)\log(1+H\lambda)` and a
   sufficiently large constant :math:`C_0`, the expected
   sum of the squared values in either coordinate over
   all pre-reading times is at most

   .. math::

      NT+H\sum_i\mathbb E[(V_i^2-T)_+]
      \ \le\ NT+C H N\int_T^\infty x^{-1}e^{-c\lambda x}\,dx
      \ \lesssim\ \frac{N}{\lambda}\log(1+H\lambda).

   The integral is at most
   :math:`(c\lambda T)^{-1} e^{-c\lambda T}`.
   The entropy chain rule now bounds the transcript
   entropy by order
   :math:`N\lambda\log(1+H\lambda)\gamma^2`.
   This bound also holds in the low-cap regime above,
   by comparability of :math:`\log(1+H\lambda)` and
   :math:`H\lambda` there. Use the tangent-ball packing
   from :prf:ref:`thm-gaussian-response-screening` to
   obtain the adaptive lower risk.

   For the predetermined lower bound a site of depth
   :math:`m` has the information factor
   :math:`q(m)=(m\lambda)^2/(1+m\lambda)`.
   Hence its information per reading is at most
   :math:`\lambda\min(1,H\lambda)`. Uniformity over
   schedules permits independently randomized designs.
   For its upper bound use common depth
   :math:`m=\min(H,\lfloor 1/\lambda\rfloor)` with
   :math:`n=\lfloor N/m\rfloor` independent sites.
   The site means have covariance
   :math:`m^{-1}I+\lambda P_u`. The norm of this
   covariance is at most :math:`2/m` and the leading
   gap is :math:`\lambda`. In the nontrivial risk regime
   :math:`n(m\lambda)^2\gtrsim d`, so :math:`n\gtrsim d`.
   The Gaussian covariance bound and the leading
   eigenvector perturbation bound give projector risk
   of order at most :math:`d/[n(m\lambda)^2]`.
   This has the claimed order by the definition of
   :math:`m`. A bounded projector loss suffices outside
   the nontrivial regime. This upper bound also attains
   the adaptive lower bound when :math:`H\lambda` is
   bounded by any fixed constant.

   For larger :math:`H\lambda`, group
   :math:`s=\lceil1/\lambda\rceil` consecutive readings
   at a site into one average and divide that average by
   :math:`\sqrt\lambda`. The latent variance becomes one
   and the reading error variance lies in :math:`[1/2,1]`.
   The pilot, Gaussian screening and follow-up proof of
   :prf:ref:`thm-gaussian-response-screening` is uniform
   over that range: the pilot covariance gap is one,
   the conditional scalar screening mean coefficient
   stays bounded below at pilot overlap at least
   one half, and the conditional variances stay bounded
   above. The effective budget and cap are
   :math:`\lfloor N/s\rfloor\asymp N\lambda` and
   :math:`\lfloor H/s\rfloor\asymp H\lambda`,
   respectively. Applying the screening bound in
   that experiment proves the adaptive upper order
   when :math:`N\lambda\ge C d`.

.. _MIT notes on Brownian motion with drift: https://ocw.mit.edu/courses/15-070j-advanced-stochastic-processes-fall-2013/ce6414f24b7c22b5030d757713d3fc8f_MIT15_070JF13_Lec11.pdf

The acquisition threshold depends on the latent-to-reading variance
ratio. The gain is logarithmic in the normalized cap
:math:`H\lambda` after averaging to that scale. For
:math:`H\lambda\le1`, breadth and depth already exhaust the
available angular information when used at the best common depth.
The upper proof in this chapter uses a strong directional pilot.
:doc:`projected_weak_direction_pilot` extends the upper bound
to higher dimensions using weaker pilot overlap.
