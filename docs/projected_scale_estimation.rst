Adaptive estimation of projected latent scale
=============================================

A width test normally takes a target resolution as an input.
For estimation the relevant scale is unknown and the sampler
must decide how deeply to repeat each site. In the independent
repeat model let :math:`\theta=h^2\operatorname{Var}(Z)`
be the projected latent variance and estimate its square root.
Assume bounded width, a bounded shape with positive variance
floor, and independent centered reading noise with a known
positive upper variance bound. The exact noise variance is
unknown. A sampler has a hard budget of :math:`N` raw
readings and may read each site at most :math:`M\ge2` times.
Its site choices may depend on the past.

.. prf:theorem:: Minimax scale risk under a repeat cap
   :label: thm-adaptive-latent-scale-estimation

   If the model contains the fixed positive variance Gaussian
   submodel, the minimax expected squared error for
   :math:`\sqrt\theta` has order

   .. math::

      \max\{N^{-1},(MN)^{-1/2}\}

   uniformly over caps :math:`M\ge2` as
   :math:`N` grows. A pilot with data-dependent stopping
   followed by fresh equal-depth blocks attains the order.
   The estimator need not know the true projected width.

.. prf:proof::

   The lower bound follows from the information argument of
   :prf:ref:`thm-adaptive-repeat-budget-width`. Use a Gaussian
   point model against a symmetric two-valued latent signal
   with :math:`h^2` a sufficiently small multiple of
   :math:`\max\{N^{-1},(MN)^{-1/2}\}`.
   The transcript divergence is bounded by a small
   constant because it is at most order
   :math:`N\min(h^2,Mh^4)`. A two-point squared-loss
   bound gives the result for the scale :math:`h`
   in this submodel.

   For the upper bound, rescale the known noise variance
   bound to one. At depth :math:`m\ge2` use independent
   two-site blocks and the split-batch products of the
   repeat test, divided by two. Each block has mean
   :math:`\theta` and variance bounded by
   :math:`C(\theta+1/m)^2`. Indeed the latent difference's
   fourth moment is of order at most :math:`\theta^2`
   by bounded shape and its variance floor, and the two
   batch noises are conditionally independent.
   If a fixed depth :math:`m` is selected and at least
   half the budget remains, the final mean
   :math:`\widehat\theta` from fresh independent blocks
   has variance at most
   :math:`C(\theta+1/m)^2m/N` for
   :math:`m\le\gamma N`, with fixed small
   :math:`\gamma>0`. Estimate the scale by
   :math:`\sqrt{\max(\widehat\theta,0)}`.
   Its conditional squared risk is bounded by either of

   .. math::

      C(\theta+1/m)\sqrt{m/N},\qquad
      C(\theta+1/m)^2 m/(N\theta)

   with the second bound for :math:`\theta>0`.
   These follow from
   :math:`|\sqrt{x_+}-\sqrt{\theta}|^2\le |x-\theta|`
   and
   :math:`|\sqrt{x_+}-\sqrt{\theta}|^2\le
   (x-\theta)^2/\theta`, respectively.

   Test geometrically increasing depths
   :math:`m_j` starting at two and doubling, with
   a final clipped depth
   :math:`m_J=\min(M,\lfloor\gamma N\rfloor)`.
   At a nonterminal depth, test whether
   :math:`\theta\ge1/m_j` versus
   :math:`\theta\le1/(4m_j)`. The intermediate range
   can lead to either decision. Take a grouped
   median of :math:`O(1+\log(N/m_j))` independent
   pilot blocks and threshold at
   :math:`1/(2m_j)`. The error in either separated
   case is bounded by :math:`(m_j/N)^2`. This follows
   by the block variance bound, with an absolute
   tolerance at the small scale and a relative
   tolerance when :math:`\theta\ge1/m_j`.
   Stop on the first detection and use its depth.
   If none is detected, use the terminal depth
   without a further pilot. The total possible pilot
   payment is at most

   .. math::

      C m_J(1+\log(N/m_J))\le N/2

   by geometric summation and the choice of sufficiently
   small :math:`\gamma`.

   If a nonterminal depth is selected with
   :math:`\theta\le1/(4m_j)`, its conditional final
   risk is at most :math:`C/\sqrt{Nm_j}`. Multiplying
   by the pilot's false detection probability and
   summing gives order :math:`1/N`:
   the resulting geometric sum is
   :math:`N^{-1}\sum_j(m_j/N)^{3/2}`.

   Otherwise let :math:`j_*` be the first depth with
   :math:`\theta\ge1/m_{j_*}`, if such a depth exists.
   If estimation waits past :math:`j_*`, that pilot
   must have failed. Its probability is at most
   :math:`(m_{j_*}/N)^2`. At every later allowed
   depth the conditional risk is at most
   :math:`C\theta` by the second risk bound.
   The product is order :math:`1/N` since
   :math:`\theta\le C/m_{j_*}`, including the
   initial depth by the width cap.
   At the remaining selected depths through
   :math:`j_*` we have
   :math:`1/4\le m_j\theta\le C`. The second risk
   bound there is order :math:`1/N`.

   Finally, if no depth satisfies
   :math:`\theta\ge1/m_j`, the terminal estimate has
   risk at most :math:`C/\sqrt{Nm_J}` by the first
   bound. Any earlier depth outside the false
   detection case has
   :math:`m_j\ge m_J/4` and :math:`\theta m_j\le1`,
   giving the same bound. Combining the cases and
   using the definition of :math:`m_J` yields the
   desired rate.

For an unrestricted repeat cap the rate is :math:`N^{-1}`.
For any fixed cap it is :math:`N^{-1/2}`. The procedure
achieves the faster rate without a logarithmic loss in
expected squared error because the pilot allows higher
error probabilities at deep, small-width stages where
choosing the wrong depth is less costly.

How much does adaptivity buy
----------------------------

Predetermined schedules may mix site depths. They must allocate
readings before knowing the projected width. The cost of
covering multiple possible widths can be quantified.

.. prf:theorem:: Minimax scale risk for predetermined schedules
   :label: thm-nonadaptive-latent-scale-estimation

   In the model of :prf:ref:`thm-adaptive-latent-scale-estimation`,
   suppose the shape variance floor satisfies :math:`\eta<1`.
   If the depths are fixed before observing data, the minimax
   expected squared error has order

   .. math::

      \max\left\{(MN)^{-1/2},
             \frac{\log(1+\min(M,N))}{N}\right\}.

   A randomized schedule independent of observations has the
   same order. In particular unrestricted adaptive depths
   attain :math:`N^{-1}`, while unrestricted predetermined
   depths require order :math:`(\log N)/N`.

.. prf:proof::

   For the additional lower bound fix a latent amplitude
   :math:`a>0` and give the shape law mass :math:`p/2`
   at each of :math:`\{-1,1\}`, filling the rest with
   zero. Restrict :math:`p` to a compact interval
   strictly inside :math:`(\eta,1)`. Varying :math:`p`
   changes the target :math:`a\sqrt p`. Choose fixed
   Gaussian reading variance, and compare probabilities
   differing by :math:`e`. At a site of depth :math:`m`,
   after noise normalization the sufficient mean is a
   mixture of a standard Gaussian and the symmetric
   shifts of size proportional to :math:`a\sqrt m`.
   The null mixture dominates a fixed multiple of the
   standard Gaussian. The one-site relative entropy is
   therefore at most :math:`C e^2(ma^2)^2` when
   :math:`ma^2\le1` by the cosh chi-squared calculation.
   Revealing the independently drawn latent label gives
   the alternative bound :math:`C e^2` for all depths.
   For a fixed depth list :math:`m_i` the information
   bound is :math:`C e^2 I(a)` with

   .. math::

      I(a)=\sum_i\min\{1,(m_ia^2)^2\},\qquad
      \frac{I(a)}{a^2}
        =\sum_i m_i \min\{m_i a^2,(m_i a^2)^{-1}\}.

   Choose a geometric grid of squared amplitudes from
   a fixed positive constant down to a constant times
   :math:`1/L`, with
   :math:`L=\min(M,\lfloor N/\log(2+N)\rfloor)`.
   The grid fits the fixed width cap and has
   :math:`J\asymp\log(1+\min(M,N))` entries, with
   a constant-size grid for small :math:`L`.
   For any depth, summing the minimum in the display
   over the grid gives a bounded geometric sum.
   Thus the sum of :math:`I(a)/a^2` over the
   grid is at most :math:`C N`. The same holds in
   expectation for a schedule randomized before data.
   At some grid scale the expected information is
   at most :math:`CN a^2/J`. For that scale choose
   :math:`e` of order
   :math:`\min(1,\sqrt{J/(Na^2)})` with a sufficiently
   small constant. The transcript divergence stays
   bounded even when the independent schedule seed is
   included, and the squared scale separation is
   order :math:`a^2 e^2\asymp J/N` since the grid
   minimum is at least a constant times :math:`J/N`.
   This gives the logarithmic term. The cap lower
   bound from the adaptive theorem gives the other.

   For the upper bound let
   :math:`J_0=1+\lceil\log_2(1+\min(M,N))\rceil`
   and use the adaptive theorem's depth grid and
   pilot rule with an effective budget
   :math:`B=\lfloor N/(C_0 J_0)\rfloor` for a large
   fixed :math:`C_0`. Commit all its pilot blocks
   to the schedule in advance. Reserve :math:`B`
   additional readings at each nonterminal depth
   below a quarter of the terminal depth. For a
   selected depth within a factor four of the terminal
   depth, use a common independent final sample at the
   terminal depth with at least a fixed fraction of
   the full raw budget :math:`N`. There are at most
   :math:`J_0` candidate depths, so the extra shallow
   reserves and pilots consume at most a fixed
   fraction of :math:`N`. The assignment of all
   readings is predetermined, even though the final
   sample used by the estimator is selected by the pilots.

   Use the conditional risk proof above with
   :math:`B` in place of :math:`N` at the
   shallow depths. Early false detections sum
   to order :math:`1/B`. When an early depth
   within a factor four of terminal is selected, using
   the terminal only changes the corresponding risk
   bound by a constant, and its larger final sample
   can only improve that bound. Late detections are
   charged to failure of the first sufficient pilot
   and likewise cost order :math:`1/B` in expectation.
   For widths below the terminal threshold all depths
   outside the early-error case use terminal samples,
   giving risk of order
   :math:`1/\sqrt{N\min(M,\gamma B)}`.
   This is bounded by a constant times the asserted rate
   because :math:`1/B=O(J_0/N)` and
   :math:`J_0\ge1`. The remaining correctly selected
   depths have risk of order :math:`1/B` as in the
   adaptive proof.

A common fixed depth restricts the design further. With
:math:`m` readings per site, its worst-case squared risk
is of order

.. math::

   \max\{m/N,(mN)^{-1/2}\}

for :math:`2\le m\le M` and :math:`m\le N`, with
constants for bounded width and fixed noise units.
The second term is the small-scale lower bound at that
depth. For the first term, take a fixed positive amplitude
and vary its occupancy inside the same compact subinterval.
Even exact latent labels from the at most :math:`N/m`
sites give a lower risk of order :math:`m/N`.
The fixed-depth product estimator gives the corresponding
upper bound, using its first risk inequality for
:math:`\theta\le 1/m` and its second otherwise.
If the budget is too small to complete a two-site block,
the zero estimator has bounded risk, of the same order
as :math:`m/N` in that case.
The best unrestricted common depth is of order
:math:`N^{1/3}` and gives risk of order :math:`N^{-2/3}`.

Pricing fresh sites in scale estimation
---------------------------------------

Let each reading cost :math:`c>0` and each fresh site
cost :math:`c_0\ge0` in addition. The experiment has a
hard cost budget :math:`C`, and each site can be read at
most :math:`M` times. These prices change the depth at
which a scale pilot should start.

.. prf:proposition:: Minimax scale risk with a site opening price
   :label: prop-priced-adaptive-scale-estimation

   Assume the shape variance floor satisfies
   :math:`\eta<1`. As :math:`C/(c_0+c)` grows,
   the minimax expected squared error for the latent
   root-variance scale over adaptive schedules is of
   order

   .. math::

      \max\left\{\frac{c_0+c}{C},
                   \frac{1}{M}
                      \sqrt{\frac{c_0+cM}{C}}\right\}.

   The constants are uniform over the prices and
   repeat caps at fixed width and noise bounds.

.. prf:proof::

   For the first lower term use a fixed positive
   latent amplitude and vary its occupancy in an
   interval inside :math:`(\eta,1)`, as in the
   nonadaptive comparison. Revealing each used
   site's latent label permits at most
   :math:`C/(c_0+c)` independent informative labels
   because each used site needs at least one reading.
   The one-dimensional two-point entropy bound
   gives squared risk of order :math:`(c_0+c)/C`,
   including adaptively chosen sites.
   For the second term, in the Gaussian sign
   submodel the adaptive information bound is
   :math:`O(h^4 M N)` under a hard cap of
   :math:`N` readings. Here
   :math:`N\le C/(c+c_0/M)` because
   :math:`N/M` fresh sites are necessary.
   Taking squared width a small multiple of
   :math:`M^{-1}\sqrt{(c_0+cM)/C}`
   gives bounded entropy and the second risk
   lower bound by comparison with the point null.

   For the upper bound write
   :math:`m_0=\max\{2,\lceil1+c_0/c\rceil\}`.
   If :math:`M\le m_0` choose depth :math:`M`
   without a pilot. There are order
   :math:`C/(c_0+cM)` independent blocks after
   counting their two sites. For latent variance
   at least :math:`1/M`, the second conditional
   risk bound in the adaptive theorem is order
   :math:`(c_0+cM)/C`, which is at most a
   constant times :math:`(c_0+c)/C` in this case.
   For smaller variances the first risk bound
   gives order :math:`M^{-1}\sqrt{(c_0+cM)/C}`.
   Units are normalized by the known noise
   variance bound as in the adaptive theorem.

   Otherwise start the geometric pilot at
   :math:`m_0` and stop the grid at
   :math:`m_J=\min(M,\lfloor\gamma C/c\rfloor)`.
   For large :math:`C/(c_0+c)` the terminal
   cap is at least :math:`m_0`. All of these
   depths have per-site price of order
   :math:`cm`. Use :math:`C/c` as the effective
   raw budget and take :math:`\gamma` small enough
   that the total possible pilot charge is at most
   half the cost budget. The weighted pilot-error
   argument remains valid because both the pilot
   and final blocks now have price comparable to
   the corresponding raw counts times :math:`c`.
   A correctly chosen depth after the initial
   stage has :math:`m\theta` bounded above and
   below, giving risk of order :math:`c/C`.
   A correctly chosen initial depth can have
   :math:`m_0\theta` larger than one, but its
   risk is at most :math:`C'(c_0+c)/C` by the
   width cap and :math:`c m_0=O(c_0+c)`.
   A missed initial detection has probability of
   order at most :math:`(c m_0/C)^2` and
   contributes at most the same risk order.
   Errors at other stages are bounded as before.
   At low scales the terminal risk is at most
   order :math:`1/\sqrt{(C/c)m_J}`, which is
   bounded by the asserted maximum by the
   definition of :math:`m_J`.

Predetermined depths with priced site openings
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. prf:proposition:: Minimax priced scale risk without data-dependent depths
   :label: prop-priced-nonadaptive-scale-estimation

   Under the same assumptions, for depths fixed before
   observing measurements, the minimax expected squared
   error is of order

   .. math::

      \max\left\{
        \frac{c_0+c}{C},
        \frac{1}{M}\sqrt{\frac{c_0+cM}{C}},
        \frac{c\log(1+\min(M,C/c))}{C}
      \right\}.

   This includes schedules randomized independently of
   the data. The last term distinguishes the two
   acquisition rules when readings are inexpensive
   enough relative to opening sites.

.. prf:proof::

   The priced adaptive lower bound already gives the
   first two terms. Ignoring opening costs gives the
   hard raw cap :math:`\lfloor C/c\rfloor`.
   The predetermined-depth lower bound of
   :prf:ref:`thm-nonadaptive-latent-scale-estimation`
   supplies the logarithmic term under that cap.

   For the upper bound put :math:`X=C/c`,
   :math:`m_0=\max(2,\lceil1+c_0/c\rceil)`,
   :math:`J_0=1+\lceil\log_2(1+\min(M,X))\rceil`,
   and :math:`B=\lfloor X/(C_0J_0)\rfloor` for large
   fixed :math:`C_0`. If :math:`M\le m_0` use the
   common depth :math:`M` as in the previous theorem.
   Its uniform risk is bounded by the first two terms.
   If :math:`M>m_0` but :math:`m_0\ge\gamma B`,
   using just depth :math:`m_0` costs order
   :math:`cm_0` per site. Its risk is bounded by
   order :math:`\max(m_0/X,1/\sqrt{Xm_0})`.
   The first term is the opening-price term and the
   second is at most order :math:`\sqrt{J_0}/X`,
   hence bounded by the required rate.

   In the other cases preallocate a geometric depth
   grid from :math:`m_0` through
   :math:`m_J=\min(M,\lfloor\gamma B\rfloor)`,
   with the pilot blocks of
   :prf:ref:`thm-adaptive-latent-scale-estimation`
   paid at the effective budget :math:`B`.
   Strengthen just the initial pilot's error
   bound to :math:`(m_0/X)^2` using
   :math:`O(1+\log(X/m_0))` pilot blocks there.
   This additional charge is at most order
   :math:`c m_0(1+\log(X/m_0))`, a small
   fixed fraction of :math:`C` by the bound
   on :math:`m_0/X` and the choice of constants.
   Reserve final samples costing order
   :math:`cB` at the ordinary candidate depths,
   and order :math:`C` at each of the initial
   and terminal depths. These are disjoint from
   pilots. The two larger reservations can use
   fixed small fractions of :math:`C`, and the
   ordinary reservations cost at most order
   :math:`c B J_0`, so the schedule fits the
   hard budget. As in the unpriced comparison,
   ordinary selections at depth within a factor
   four of terminal may all use terminal data.

   If the true variance is above the initial
   threshold, the large initial final sample
   has risk at most order :math:`(c_0+c)/C`.
   An initial false negative has probability
   at most :math:`(m_0/X)^2` and contributes
   at most order :math:`m_0/X` even if a much
   deeper estimate is used. For lower variances
   the earlier geometric argument applies at
   budget :math:`B`. Ordinary correct depths
   and the weighted error terms cost order
   :math:`1/B` in risk. At terminal scale the
   larger final reservation bounds risk by
   order :math:`1/\sqrt{X m_J}`, which is
   bounded by the maximum of the cap term
   and the logarithmic term. This covers all
   depth-selection cases.

Hierarchical reset costs for scale estimation
---------------------------------------------

Now allow a Gaussian-offset submodel with fixed positive
reset variance :math:`\tau^2` and fixed positive
reading variance :math:`\sigma^2`, subject to the
same variance bounds in the full independent-reset
model. A reset and its associated readings may share
an offset, with no persistent component across
resets. Let :math:`R\ge2` be the reset cap per site,
and allow any finite cap :math:`K\ge1` on readings
within a reset. Each opening, reset, and reading is
charged as before. Write :math:`q=d+c` for the
minimum cost of a used reset.

.. prf:proposition:: Scale risk with nested acquisition charges
   :label: prop-reset-scale-estimation

   Under the assumptions of
   :prf:ref:`prop-priced-adaptive-scale-estimation`,
   the minimax adaptive root-variance squared risk is
   of order

   .. math::

      \max\left\{\frac{c_0+q}{C},
            \frac{1}{R}\sqrt{\frac{c_0+qR}{C}}\right\}.

   If the acquisition is predetermined, the rate also
   includes the maximum with

   .. math::

      \frac{q\log(1+\min(R,C/q))}{C}.

   These order comparisons hold with the positive
   noise-variance bounds fixed. The upper procedures
   need only one reading in every used reset.

.. prf:proof::

   Reading just once per reset gives independent
   observations of the latent site value with total
   noise variance bounded by :math:`\tau^2+\sigma^2`.
   The priced upper bounds apply with repeat cap
   :math:`R` and per-observation price :math:`q`.

   For the opening lower bound, vary the occupancy of
   a fixed positive latent amplitude. Even revealing
   each site's latent label gives no more than
   :math:`C/(c_0+q)` independent labels. For the
   small-width lower bound in the Gaussian submodel,
   use the variable-reset precision argument of
   :prf:ref:`prop-variable-offset-reset-width`.
   A reset contributes precision at most
   :math:`1/\tau^2`, so per-site precision is capped
   at :math:`R/\tau^2`. Total precision is at most
   :math:`C/(\tau^2(q+c_0/R))`, since each used reset
   costs at least :math:`q`, and the opening charge
   spread over actual resets is at least
   :math:`c_0/R` per reset. The adaptive entropy
   bound at width :math:`h` is therefore of order at
   most :math:`h^4 C R^2/(c_0+qR)` with fixed
   variance constants. Comparing to the point
   model at bounded divergence gives the second
   risk term.

   In a predetermined allocation the sufficient
   statistic at each Gaussian site is its
   generalized least-squares mean with precision
   :math:`W_i`. The occupancy comparison with
   total information at most
   :math:`C'e^2\sum_i\min(1,(W_i a^2)^2)`,
   at amplitude :math:`a` and occupancy gap
   :math:`e`, is exactly the comparison of
   :prf:ref:`thm-nonadaptive-latent-scale-estimation`.
   The depth in that argument is replaced by the
   real precision :math:`W_i`. Its geometric
   summation uses only total precision
   :math:`O(C/q)` and per-site precision
   :math:`O(R)`, both with fixed
   :math:`\tau^2`. The additional logarithmic
   lower bound follows.

More readings within a reset can matter for finite-budget
constants when :math:`\sigma^2/\tau^2` is large.
The order result keeps that ratio fixed. The exact
integer schedule in :doc:`projected_mode_switch`
can be used to compare candidate batch sizes at
concrete variance and cost values.

Adaptive depth when the noise variance ratio is large
-----------------------------------------------------

The fixed-ratio order in :prf:ref:`prop-reset-scale-estimation`
does not compare costs uniformly as the variance of a reading
grows relative to a reset offset. One can instead adapt both
the readings per reset and the repeats per site. In this
comparison the variance bounds :math:`\tau^2,\sigma^2`
are available for design. Take a positive common lower
bound on :math:`\tau^2`, keep the width bound and shape
floor fixed, and allow :math:`\sigma^2/\tau^2`, the caps,
and prices to vary, with :math:`0<\eta<1` for the
occupancy comparison. The Gaussian submodel with those
variance parameters remains available for lower bounds.

Let :math:`\rho_1,\rho_2` be the two precision efficiencies
from :prf:ref:`thm-adaptive-reset-minimax-width`. Put
:math:`A=1/\rho_1`, :math:`D=1/(R\rho_2)`, and
:math:`C_0=c_0+d+c`.

.. prf:theorem:: Adaptive scale risk at variable reset and reading variances
   :label: thm-uniform-priced-reset-scale

   The minimax adaptive squared scale risk is of order

   .. math::

      \min\left\{1,\,
        \max\left(\frac{C_0}{C},\frac{A}{C},
                                \sqrt{\frac{D}{C}}\right)\right\}.

   Constants may depend on the fixed width and shape bounds
   and the positive lower bound on reset variance. In
   particular the comparison is uniform in the reading-to-reset
   variance ratio. A geometric scale pilot with an integer
   schedule optimized at each tested scale attains the order.

.. prf:proof::

   The high-amplitude occupancy lower bound gives order
   :math:`\min(1,C_0/C)`. In the Gaussian submodel
   the two relative entropy bounds from
   :prf:ref:`thm-adaptive-reset-minimax-width`
   yield :math:`O(C\min(\theta/A,\theta^2/D))` at
   width squared :math:`\theta`. The constants there
   can be uniform here, because the increment of
   precision in one reading is at most
   :math:`1/\tau^2` and the width is bounded.
   Thus the standardized single-reading Gaussian
   Taylor and martingale bounds use only the fixed
   lower bound on :math:`\tau^2`.
   Compare to the point model at a sufficiently
   small constant times
   :math:`\min(1,\max(A/C,\sqrt{D/C}))`.
   The resulting two-point risk and the occupancy
   bound give the lower order.

   At a proposed variance scale :math:`t>0` define
   the integer fixed-batch proxy

   .. math::

      P_t^*=\min_{m,k} [c_0+m(d+ck)]
                      \left(1+\frac{u_k}{mt}\right)^2,

   with :math:`u_k=\tau^2+\sigma^2/k` and the usual
   reset and reading caps. Uniformly over :math:`t`,

   .. math::

      P_t^*\asymp b(t),\qquad
      b(t)=\max\{C_0,A/t,D/t^2\}.

   For the lower proxy comparison, the acquisition
   price alone gives :math:`C_0`, its product with
   :math:`u_k/(mt)` gives at least :math:`A/t`,
   and the squared penalty gives at least
   :math:`D/t^2`. When all :math:`u_k\ge t` the
   integer upper argument in the priced reset theorem
   applies directly. For :math:`t\le2\tau^2` one may
   use that argument at :math:`t/2`, changing
   :math:`b(t)` by at most four. If
   :math:`t>2\tau^2` and some :math:`u_k\le t`,
   use two resets with the least such :math:`k`.
   When :math:`k=1` this costs order :math:`C_0`.
   Otherwise
   :math:`k\le1+\sigma^2/(t-\tau^2)`, so
   :math:`d+ck\le d+c+2c\sigma^2/t`.
   Since :math:`A\ge c\sigma^2`, the proxy is
   at most a constant times :math:`C_0+A/t`.
   This covers all scales.

   Let :math:`T_0>0` be a fixed bound on the latent
   variance. Use a geometric grid of decreasing
   scales :math:`t_j`, starting at
   :math:`\min\{T_0,\max(A/C_0,\sqrt{D/C_0})\}`.
   This skips any leading cost plateau except its
   endpoint. At each stage, :math:`b(t_j)`
   grows between factors two and four after the
   leading stage. If the first cost is already too
   large relative to :math:`C`, returning zero
   gives the stated bound up to constants.
   Otherwise stop the grid just before the cost
   exceeds a small fixed fraction of :math:`C`.
   Its terminal scale has order
   :math:`\max(A/C,\sqrt{D/C})`, except when the
   grid has only its starting stage.

   At each nonterminal scale take a fresh pilot using
   the integer schedule for :math:`P_{t_j}^*`.
   A grouped median of split-batch products tests
   :math:`\theta\le t_j/4` versus
   :math:`\theta\ge t_j` with error at most
   :math:`(b(t_j)/C)^2`, at cost
   :math:`O(b(t_j)(1+\log(C/b(t_j))))`.
   The block variance bound is
   :math:`C'(\theta+u_k/m)^2`. This gives both
   the absolute tolerance at small variance and
   the relative tolerance at large variance. Stop
   on first detection, or use the terminal depth
   if there is none. Geometric summation bounds
   pilot payment by half the cost budget by
   choosing the terminal cost fraction sufficiently
   small. Reserve independent final data at the
   chosen design and use the square root of the
   nonnegative part of the block average.

   For a design of site price :math:`F` and mean
   noise variance :math:`v=u_k/m`, the two
   conditional risks are at most order
   :math:`(\theta+v)\sqrt{F/C}` and
   :math:`(\theta+v)^2F/(C\theta)`, as before.
   At a matched scale :math:`t_j\asymp\theta`
   this is order :math:`t_j b(t_j)/C`.
   The same bound, or order :math:`C_0/C`,
   applies at the leading scale if it starts below
   the true width. Throughout the grid,

   .. math::

      t_j b(t_j)/C
        =\max\{C_0 t_j/C,A/C,D/(C t_j)\}

   is bounded by the claimed rate, by the terminal
   scale choice. Early false detections at scales
   with :math:`\theta\le t_j/4` have conditional
   risk at most :math:`C' t_j\sqrt{b(t_j)/C}`.
   Multiplying by the failure probabilities and
   summing charges these errors at most
   a constant times
   :math:`\sup_j t_j b(t_j)/C`, since the
   residual factors :math:`(b(t_j)/C)^{3/2}`
   form a geometric sum. A late choice requires a
   missed first sufficient pilot. At any later
   chosen scale the risk is order at most
   :math:`\theta b(t_j)/C\le C'\theta`.
   The probability of the miss is at most
   :math:`(b(t_{j_*})/C)^2` for the first
   sufficient index :math:`j_*`. Its contribution
   is again bounded by the claimed rate, including
   the leading plateau case. Below the terminal
   scale the final risk is bounded by the terminal
   scale itself. These cases prove the result.

Predetermined schedules at variable variance ratios
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Let :math:`J_{\max}=R w_K` be the largest per-site
Gaussian location precision with the given caps, and
retain :math:`A,D,C_0` from
:prf:ref:`thm-uniform-priced-reset-scale`.
Measure variance in units of a fixed upper bound on
the latent variance and write

.. math::

   L_C=1+\log(1+\min\{J_{\max},C/A\}).

.. prf:proposition:: Predetermined scale risk with variable reset variances
   :label: prop-uniform-nonadaptive-reset-scale

   In the uniform variance-ratio regime, the minimax
   squared scale risk among predetermined acquisitions
   is of order

   .. math::

      \min\left\{1,\,
          \max\left(\frac{C_0}{C},\frac{A L_C}{C},
                                   \sqrt{\frac{D}{C}}\right)\right\}.

   This order includes randomized schedules that do
   not use preceding readings to choose depths.
   The logarithm counts the range of useful precision
   scales. It can be dominated by the site or cap term.

.. prf:proof::

   For the lower bound the adaptive theorem already
   supplies the three terms with :math:`L_C=1`.
   Predetermined Gaussian sites have independent
   sufficient means with precisions :math:`W_i\le
   J_{\max}` and :math:`\sum_i W_i\le C/A`.
   In the occupancy comparison the normalized
   information for squared amplitude :math:`t`
   is bounded, up to the occupancy gap factor, by

   .. math::

      \sum_i W_i\min\{W_i t,(W_i t)^{-1}\}.

   Choose a geometric grid of amplitudes with squared
   amplitudes at least a fixed multiple of
   :math:`\max(J_{\max}^{-1},A L_C/C)` and bounded
   above by a fixed positive constant. If
   :math:`\min(J_{\max},C/A)` is bounded, the term
   :math:`L_C` is itself bounded and the adaptive
   lower bound suffices. Otherwise the number of
   these scales is comparable to :math:`L_C`,
   after dropping a constant number of endpoints
   if necessary. Sum the displayed bound across
   scales. Each individual precision contributes
   order :math:`W_i` by geometric summation.
   The same calculation holds after averaging over
   any independent randomized schedule. At one scale
   the expected normalized information is at most
   order :math:`C/(A L_C)`. Choosing the occupancy
   gap as in the unpriced lower bound yields squared
   scale risk of order :math:`A L_C/C` because
   the grid's minimum squared amplitude is at least
   a constant times this quantity.

   For the upper bound let :math:`r_*` denote
   the maximum of the three terms before clipping
   at one. If it is larger than a fixed small
   constant, returning zero suffices up to constants.
   Otherwise use the decreasing scale grid of
   :prf:ref:`thm-uniform-priced-reset-scale`,
   stopping at a scale comparable to
   :math:`\lambda r_*` with sufficiently large
   fixed :math:`\lambda`. The start after the
   leading cost plateau must be at least this large
   for a nonempty grid. If the plateau endpoint
   itself is below :math:`\lambda r_*`, use just
   the schedule at :math:`\lambda r_*`, which lies
   on the plateau and has site cost
   :math:`O(C_0)`. Its error for smaller variances
   is order :math:`r_*` and for larger variances
   is governed by :math:`C_0/C`.
   If the maximum width is already below this
   scale, returning zero suffices.

   At each visited candidate scale :math:`t_j`
   use the integer fixed-batch design for
   :math:`P_{t_j}^*`. These designs are all
   predetermined. Reserve pilot data at cost
   :math:`O(b(t_j)(1+\log(C/b(t_j))))` per
   tested scale and independent final data at
   cost proportional to :math:`t_j b(t_j)/r_*`.
   The leading design can also receive final cost
   proportional to :math:`b(t_0)/r_*` if it ends
   a leading plateau. This handles true widths
   larger than the leading proposed scale.
   That extra reservation is affordable since
   :math:`b(t_0)=C_0` on the plateau.

   To verify the budget, the pilot scores grow
   geometrically after the first scale and their
   largest value is a small fraction of
   :math:`C` when :math:`\lambda` is chosen large.
   For the final samples,

   .. math::

      \sum_j t_j b(t_j)
      \ \lesssim\ C_0+A L_C+D/t_J.

   Indeed the opening term sums geometrically in
   :math:`t_j`, the squared-precision term sums
   geometrically in :math:`1/t_j`, and the linear
   term contributes only where it dominates
   both others. That region has
   :math:`t_j\ge D/A\ge 1/J_{\max}` since
   :math:`\rho_2\le w_K\rho_1`, and
   :math:`t_j\ge t_J\gtrsim A/C`.
   It contains at most order :math:`L_C` grid scales.
   Thus the total final cost can be held to a fixed
   fraction of :math:`C` using constant proportions.
   Rounding numbers of blocks adds at most one site
   block per stage; each final reservation is
   at least its block price up to a constant since
   :math:`t_j\ge\lambda r_*`.

   Choose a final design using the same pilot decisions
   as in the adaptive proof. At a correct scale its
   final risk is order :math:`r_*`. The leading
   reservation controls widths above the plateau
   endpoint, and the terminal design handles widths
   below the grid. For an early false detection at
   :math:`t_j` the conditional risk is at most
   :math:`C'\sqrt{t_j r_*}`. Multiplying by
   :math:`(b(t_j)/C)^2` and using
   :math:`t_j b(t_j)/C=O(r_*)` leaves a geometric
   sum of order :math:`r_*`. If the first sufficient
   pilot is missed, any later final design has
   risk at most order :math:`\theta r_*/t_j`
   at true variance :math:`\theta`, hence at most
   order :math:`\theta` since :math:`t_j\ge
   \lambda r_*`. Multiplying by the probability
   of that miss gives the same order as in the
   adaptive proof. This proves the uniform upper
   bound with all acquisitions fixed in advance.

Finite-budget comparison
------------------------

The minimax rates allow different finite pilot constants.
In a Gaussian example each decision has at most 65,536
raw readings and cap 1,024 per site. Noise variance is
one. The shape places total mass one half at
:math:`\{-1,1\}` and the rest at zero, so the target
root-variance scale is :math:`h/\sqrt2`. Compare the
predetermined common depth :math:`40` to two pilot
variants with thresholds :math:`1/(2m)` and :math:`1/m`.
Both use the same hard budget accounting and choose final
measurements independently of their pilot. The stricter
threshold has the same asymptotic guarantee after a
constant change in the scale brackets.

.. list-table:: Estimated mean squared scale errors over 256 trials
   :header-rows: 1

   * - Latent width
     - Half threshold
     - Unit threshold
     - Common depth
   * - 0
     - :math:`5.71\times10^{-4}`
     - :math:`4.38\times10^{-4}`
     - :math:`6.55\times10^{-4}`
   * - 0.08
     - :math:`3.96\times10^{-4}`
     - :math:`2.12\times10^{-4}`
     - :math:`4.00\times10^{-4}`
   * - 0.25
     - :math:`1.67\times10^{-4}`
     - :math:`9.30\times10^{-5}`
     - :math:`7.39\times10^{-5}`
   * - 0.8
     - :math:`8.57\times10^{-5}`
     - :math:`7.61\times10^{-5}`
     - :math:`1.88\times10^{-4}`

The unit-threshold pilot selected median depths
128, 128, 64, and 4, respectively, charging
21,168, 21,168, 21,168, and 1,008 median pilot readings.
The common depth was better at width 0.25, where it
was already near a useful scale. The pilot gained most
at the ends of the width range. These are simulation
comparisons at one budget, with each Gaussian batch
mean simulated from its exact distribution and charged
for all raw readings. Run
:code:`python -m tools.risk_research.projected_scale_estimation_demo`
with NumPy installed to reproduce them using seed 632019.
