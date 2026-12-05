Selecting repeat sites by their first response
==============================================

In the fixed-amplitude sign model, a site with unusually large
initial response need not have unusually large latent signal.
A Gaussian latent distribution does allow this selection. We
quantify its effect on estimating a line of known nonzero latent
width, with a hard reading budget and a cap on visits per site.

Browne, MacKay and Steiner's `two-stage measurement-system study`_
remeasures parts with extreme baseline readings to estimate scalar
intraclass correlation more efficiently. Here the target is a
vector covariance direction. The analysis permits arbitrary
response-dependent repeat selection and quantifies the finite-budget
gain and its repeat-cap dependence.

.. _two-stage measurement-system study: https://uwaterloo.ca/statistics-and-actuarial-science/sites/default/files/uploads/documents/2009_two_stage_leverage_technometrics.pdf

At fresh site :math:`i` the latent vector is :math:`Z_i u`, where
the :math:`Z_i` are independent standard normals and
:math:`u\in\mathbb R^d` is a unit vector. Reading :math:`j` at that
site is :math:`Y_{ij}=Z_i u+\epsilon_{ij}`, with independent
standard Gaussian vector errors, also independent of the
latent scalars. There are at most :math:`M\ge1` readings at any
site and at most :math:`N\ge1` in total. Set :math:`H=\min(M,N)`.
The covariance square root is the projector :math:`P_u=uu^\top`.
Signs of :math:`u` correspond to the same target.

.. prf:theorem:: Adaptive angular gain from Gaussian response screening
   :label: thm-gaussian-response-screening

   For :math:`d\ge2` the adaptive minimax squared Frobenius error
   is at least a universal constant times

   .. math::

      \min\left\{1,\frac{d-1}{N\log(1+H)}\right\}.

   For :math:`N\ge C d` with a universal constant :math:`C`, a
   response-screening policy attains risk of order
   :math:`(d-1)/(N\log(1+H))`. In dimension two the displayed
   minimax order holds at all budgets. Predetermined depths
   have minimax order :math:`\min\{1,(d-1)/N\}` for any
   repeat cap.

.. prf:proof::

   For the adaptive lower bound, augment the experiment by
   revealing the independent Gaussian scalars of the first
   :math:`N` prospective sites in advance. Even a policy allowed
   to use these scalars has at most :math:`M` readings per site
   and at most :math:`N` readings. Conditional on the scalars and
   the acquisition history, each reading at site :math:`i` gives
   relative entropy :math:`Z_i^2\|u-v\|^2/2` between two candidate
   directions. The transcript chain rule bounds total entropy
   by :math:`\|u-v\|^2/2` times the expected largest weighted sum
   of the squared scalars over allowed acquisitions.

   Write :math:`Z_{(1)}^2\ge\cdots\ge Z_{(N)}^2` for their ordered
   squares and :math:`k_0=\lceil N/H\rceil`. The weighted sum is
   bounded by :math:`H\sum_{i\le k_0}Z_{(i)}^2`. For
   :math:`s=2\log(2N/k_0)`, the Gaussian tail bound gives

   .. math::

      \mathbb E\sum_{i\le k_0} Z_{(i)}^2
      \le k_0 s+N\mathbb E[(Z_1^2-s)_+]
      \le k_0(s+2).

   In the last step integrate
   :math:`\Pr(Z_1^2>x)\le2e^{-x/2}` for :math:`x\ge s`.
   Since :math:`H k_0\le2N`, the resulting relative entropy
   is at most order :math:`N\log(1+H)\|u-v\|^2`.
   Pack directions in a cap of radius :math:`\delta` about
   a reference direction by using a constant-separated
   packing in the :math:`(d-1)`-dimensional tangent ball
   and scaling it by :math:`\delta`. At small :math:`\delta`,
   the packing has logarithmic size of order :math:`d-1`,
   squared projector separations of order :math:`\delta^2`,
   and squared Euclidean distances to the reference at most
   order :math:`\delta^2`. Choose :math:`\delta^2` to be a
   sufficiently small constant times
   :math:`\min(1,(d-1)/(N\log(1+H)))` and apply the multiple-testing
   lower bound. In bounded dimension the corresponding two-point
   argument gives the same order.

   For the adaptive upper bound use a fixed fraction of the
   budget on independent sites with one reading per site, and
   take their empirical leading line as a pilot. The covariance
   is :math:`I+P_u`. Gaussian covariance concentration, by
   Bernstein's bound on a sphere net, gives operator error
   at most :math:`1/4` except with probability :math:`e^{-cN}`
   when :math:`N\ge C d`. The variational eigenvector bound
   then gives a pilot unit vector :math:`e` with
   :math:`|e^\top u|\ge1/2`. Choose the sign of the underlying
   representative :math:`u` for analysis so
   :math:`\alpha=e^\top u\ge1/2`.

   For caps :math:`H` below a fixed constant ordinary
   single-reading PCA suffices. Otherwise, take one reading
   at each of :math:`S=\lfloor N/4\rfloor` fresh sites and keep
   the :math:`k` largest magnitudes of
   :math:`T_i=e^\top Y_{i1}`, where

   .. math::

      k=\max(K,\lceil N/(64H)\rceil),\qquad
      \ell=\min(H-1,\lfloor N/(8k)\rfloor).

   Here :math:`K` is a sufficiently large universal constant.
   At large enough :math:`H,N`, the ratio :math:`S/k` exceeds
   a large universal constant, and :math:`k\ell\gtrsim N`.
   The latter follows from :math:`kH\ge N/64` and
   :math:`k\lfloor N/(8k)\rfloor\ge N/16`. Draw
   :math:`\ell` independent new readings at each selected
   site. The three stages obey both hard budgets. Exceptional
   bounded budgets can use an arbitrary fixed projector,
   with the risk constant enlarged.

   Put :math:`t=\tfrac12\sqrt{\log(S/k)}`. Conditionally on the
   pilot, :math:`T_i\sim N(0,1+\alpha^2)`. For sufficiently large
   :math:`S/k`, the standard normal tail bound from below gives
   :math:`\Pr(|T_i|\ge t)\gtrsim(k/S)^{1/4}`. Indeed integrating
   on an interval of length :math:`1/(1+t)` starting at
   :math:`t` gives a constant times
   :math:`e^{-t^2/2}/(1+t)`, which is at least this order.
   The expected number exceeding :math:`t` is then at least
   :math:`2k` and at least a constant times :math:`S^{3/4}`.
   A binomial lower-tail bound shows that all retained magnitudes
   exceed :math:`t` except with probability :math:`e^{-cS^{3/4}}`.

   Conditional on the pilot and the screening data :math:`(T_i)`,
   the retained scalars :math:`Z_i` are independent normal with
   means :math:`\alpha T_i/(1+\alpha^2)` and variances at most
   one. Their sign-corrected average is therefore at least
   :math:`t/8` except with probability
   :math:`\exp(-c k t^2)`. This failure probability is
   :math:`O(N^{-2})` for sufficiently large fixed :math:`K`:
   the map :math:`k\mapsto k\log(S/k)` increases on the
   considered range, so its minimum over :math:`k\ge K`
   is at least :math:`K\log(S/K)`.

   Take the line through the average of the new readings,
   multiplying each reading at site :math:`i` by
   :math:`\operatorname{sgn}(T_i)` before averaging. Its mean
   conditional on the latent scalars and screening stage is
   the sign-corrected latent average times :math:`u`. Its error
   vector is independent of those scalar values with distribution
   :math:`N(0,I/(k\ell))`. On the good latent-average event
   the squared projector error is bounded by order
   :math:`\|\epsilon\|^2/t^2`, where :math:`\epsilon` is that
   vector error. For example, if
   :math:`\|\epsilon\|\le t/16` the norm of the estimated
   direction vector is at least :math:`t/16`. For larger error
   the squared projector distance is at most two and also
   bounded by a universal multiple of :math:`\|\epsilon\|^2/t^2`.
   This gives risk at most order :math:`d/(k\ell t^2)` plus the
   preceding failure terms. The log comparison
   :math:`\log(S/k)\asymp\log(1+H)` follows from
   :math:`S/k\gtrsim\min(N/K,H)` and :math:`S/k\lesssim H`.
   For :math:`N<Cd` in dimension two there are only bounded
   budgets and the trivial projector estimate suffices.

   Finally, under a predetermined schedule the per-site
   Gaussian entropy is
   :math:`\tfrac12 q(m)\sin^2(\angle(u,v))` where
   :math:`q(m)=m^2/(m+1)\le m`. This follows by restricting
   the means to the two-dimensional span and applying the
   calculation in :prf:ref:`thm-spectral-rotation-depth`.
   Summing over the schedule and applying the same packing
   proves the predetermined lower bound. Independent
   schedule randomization preserves the bound since
   the entropy upper bound is uniform over schedules.
   For the upper bound use one reading per site. When
   :math:`N\gtrsim d`, the Gaussian sphere-net bound
   gives mean squared covariance operator error of order
   :math:`d/N`, and the unit covariance gap gives the
   same order in squared angle. At smaller budgets the
   bounded squared projector loss suffices.

The proof uses a new, independent follow-up batch to avoid
interpreting screening noise as a directional observation.
The gain is specific to the Gaussian latent law, supplied
unit width, and the ability to revisit promising sites. It
complements the adaptive lower bounds in
:doc:`projected_latent_axis`, which permit bounded-amplitude
latent signs. When the latent law is unknown or the width
vanishes with the budget, that broader minimax question has
different constraints.


Finite-budget comparison
------------------------

The module below generates Gaussian site means and simulates the
follow-up batch using its exact conditional average distribution.
It compares screening with a common depth of
:math:`\min(M,16)` at the same budget limit of 32,768 raw readings.
There are 256 independent trials per row, with shared simulation
settings and independent data for the two methods. The pilot uses
one eighth of the budget and initial screening uses one quarter.
The retained site count respects the cap and uses nearly all
remaining readings for follow-up, except for integer rounding.

.. code-block:: console

   python -m tools.risk_research.projected_gaussian_screening_demo

.. list-table:: Mean squared projector loss, seed 2294353
   :header-rows: 1

   * - Dimension
     - Repeat cap
     - Screened repeats
     - Common depth
   * - 4
     - 4
     - 0.0009854
     - 0.0002299
   * - 4
     - 64
     - 0.0001038
     - 0.0001959
   * - 4
     - 512
     - 0.0000584
     - 0.0002067
   * - 4
     - 4096
     - 0.0000495
     - 0.0002003
   * - 16
     - 4
     - 0.0051333
     - 0.0011698
   * - 16
     - 64
     - 0.0004904
     - 0.0010106
   * - 16
     - 512
     - 0.0003089
     - 0.0010173
   * - 16
     - 4096
     - 0.0002485
     - 0.0009831

With cap four, the screening stage retains over four fifths of
the candidate sites, and its overhead exceeds the gain from
selection. At caps 512 and 4096 the policy revisits 41 and 8
sites, respectively, and the selected responses produce a
larger signal for the follow-up stage. The numerical comparison
uses one common-depth baseline per cap.
