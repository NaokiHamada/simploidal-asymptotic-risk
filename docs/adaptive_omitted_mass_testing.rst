Adaptive repeats for detecting omitted support mass
===================================================

Repeating readings can make a fixed-distance support
test much less sensitive to measurement noise. This
chapter gives the sharp budget orders when the repeat
cap permits logarithmically many readings at a site.
Adaptive acquisition uses early stopping at sites
whose responses are consistent with the candidate
interval.

Fix :math:`0<a<b\le1` and Gaussian reading variance
:math:`\sigma^2>0`. Each new site draws an independent
latent value :math:`Z\in[-1,1]`. Fresh readings at that
site are independent :math:`N(Z,\sigma^2)`. A hard
budget allows at most :math:`N` readings and at most
:math:`M` per site. The null has latent support in
:math:`[-a,a]`. The alternative assigns mass at least
:math:`\rho` to :math:`|Z|\ge b`, with the remaining
mass arbitrary in :math:`[-1,1]`.

.. prf:theorem:: Sharp high-cap separation for omitted mass
   :label: thm-adaptive-omitted-mass-testing

   For large :math:`N` and repeat cap
   :math:`M\ge C_0\log N`, there is an adaptive
   test with both errors at most one quarter
   when :math:`\rho\ge C_1/N`. No adaptive
   test attains both errors when
   :math:`\rho\le c_1/N`, for any repeat
   cap.

   Under the same high-cap condition the
   smallest detectable mass for
   predetermined schedules is of order
   :math:`(\log N)/N`. The lower bound
   permits any schedule randomized
   independently of the data. All constants
   may depend on the fixed interval, margin,
   and noise scale.

.. prf:proof::

   For the adaptive upper bound, use the
   two signed sequential likelihood walks
   at each new site, with upper threshold
   :math:`A=\log(16 n)` and lower threshold
   :math:`-B=-\log16`. Here
   :math:`n=\lfloor c_0N\rfloor` is a
   target number of sites for a small
   fixed constant :math:`c_0>0`.
   At local depth :math:`j` the walks are

   .. math::

      L^\pm_j
        =\frac{b-a}{\sigma^2}
             \sum_{\ell\le j}
                \left(\pm Y_\ell-\frac{a+b}{2}\right).

   These are the signed Gaussian
   likelihood ratios for the boundary
   means in `Wald's sequential test`_.
   Retire a walk when it reaches the
   lower threshold, and reject the
   global null if an active walk reaches
   the upper threshold. Move on to a
   new site when both walks have retired
   or the cap has been reached. Accept
   after finishing all :math:`n` sites
   without rejection. If the budget
   would run out before finishing the
   planned tests, reject instead.
   Every step respects the hard budget.

   Under the null, each
   :math:`e^{L_j^\pm}` is a nonnegative
   supermartingale, conditionally on
   :math:`Z`, since its conditional
   Gaussian likelihood increment has
   expected multiplier at most one for
   :math:`\pm Z\le a`. Thus the chance
   that any walk ever crosses the upper
   threshold is at most
   :math:`2n e^{-A}=1/8`. Also the
   drift of both walks is at most
   :math:`-(b-a)^2/(2\sigma^2)`. The
   expected time for either to reach
   the fixed lower threshold is
   uniformly bounded: the event that
   it has not been reached by
   time :math:`j` implies
   :math:`L_j^\pm>-B`, whose
   Gaussian tail decreases
   exponentially for large
   :math:`j` at this uniform
   drift. With two walks the
   expected maximum of these
   times remains bounded. Preassign
   independent site walks and bound
   the planned cost by their
   lower-crossing times capped
   at :math:`M`. Markov's
   inequality makes the chance of
   exceeding :math:`N` at most
   one eighth for sufficiently
   small :math:`c_0`. Hence total
   null error is at most one
   quarter.

   At an omitted site with :math:`Z\ge b`,
   the positive walk has drift at least
   :math:`(b-a)^2/(2\sigma^2)`.
   The process :math:`e^{-L_j^+}` is a
   supermartingale, so the probability it
   ever reaches the lower threshold is
   at most :math:`e^{-B}`. With
   :math:`M\ge C_0\log N`, a Gaussian
   tail bound gives arbitrarily small
   fixed probability that
   :math:`L_M^+<A`, for large
   enough :math:`C_0`. Thus the
   probability of an upper crossing
   while active is at least one half.
   The negative case follows by
   reflection. On the event that the
   actual procedure accepts, all
   :math:`n` preassigned site tests were
   finished and none confirmed omitted
   mass. Therefore its miss probability
   is at most :math:`(1-\rho/2)^n`.
   This argument allows arbitrary
   intermediate latent values in the
   alternative. Any cost overruns
   from such sites themselves cause
   rejection.

   For the universal adaptive lower
   bound take the null point mass at
   :math:`a` and the alternative
   mixture of that point mass with
   mass :math:`\rho` at :math:`b`.
   Preassign the prospective site
   labels from the same coupled
   observations in both experiments
   except on the contaminating labels.
   Until a contaminating site is first
   opened all histories agree. At most
   :math:`N` sites are opened, so the
   transcript total variation is at
   most :math:`N\rho` independent of
   within-site depth. This proves the
   lower order.

   For the predetermined upper bound
   use a common depth
   :math:`\lceil C_2\log N\rceil` and
   reject if any absolute site mean
   exceeds :math:`(a+b)/2`. The union
   Gaussian tail under the null is
   small for large :math:`C_2`, and
   an omitted site's detection
   probability is bounded below
   by a positive constant. There are
   order :math:`N/\log N` sites,
   giving the stated power scale.

   For the predetermined lower bound
   use the same point null and the
   two-point mixture. At depth
   :math:`m` the site mean is
   sufficient because the Gaussian
   residuals are independent and have
   identical law under these
   hypotheses. Its mixture chi-square
   relative to the null is

   .. math::

      \rho^2 \left(
         \exp\bigl(m(b-a)^2/\sigma^2\bigr)-1\right).

   Split at depth
   :math:`m_0=\sigma^2\log N/[2(b-a)^2]`.
   The total variation for the
   deep sites is at most
   :math:`\rho N/m_0` by the
   contamination coupling. For the
   shallow sites, the sum of their
   chi-square divergences is at most
   :math:`N^{3/2}\rho^2`, since there
   are at most :math:`N` sites and
   their exponential factors are
   at most :math:`\sqrt N`.
   By the independent product
   relation this group has
   vanishing total variation if
   :math:`\rho\le c_2\log N/N`.
   For sufficiently small
   :math:`c_2` the deep-site term
   remains below a small fixed
   constant as well. The bounds
   are uniform over deterministic
   schedules, so averaging over
   independent schedule randomization
   preserves the conclusion.

.. _Wald's sequential test: https://doi.org/10.1214/aoms/1177731118

In this high-cap model sequential testing saves a
logarithmic factor in detecting omitted mass. The
single-reading result in
:prf:ref:`thm-gaussian-omitted-mass-testing` covers
the other extreme. The following result covers the exponent scale
at growing caps below the logarithmic threshold.


Seeded high-cap comparison
--------------------------

The simulation charges every reading used before stopping.
It compares the two-walk sequential rule with a common
depth of 96 at a budget of 4,096 readings. The latent
interval edge is 0.25, the omitted point is 0.65,
and the reading noise standard deviation is 0.5.
The adaptive rule targets 256 sites and uses fixed
thresholds as implemented in the script.

.. code-block:: console

   python -m tools.risk_research.adaptive_omitted_mass_demo

.. list-table:: Rejections out of 512 trials, seed 4862441
   :header-rows: 1

   * - Omitted mass
     - Background value
     - Adaptive rejections
     - Fixed-depth rejections
     - Median adaptive readings
   * - 0
     - 0.25
     - 9
     - 1
     - 2184.5
   * - 0.003
     - 0.25
     - 262
     - 54
     - 2026.5
   * - 0.010
     - 0.25
     - 469
     - 171
     - 654.5
   * - 0.003
     - 0.45
     - 512
     - 512
     - 132.5

These are two fixed design choices with unequal empirical
null errors. The common-depth policy uses 42 sites and
4,032 readings. None of the simulated adaptive tests
used the budget-exhaustion rejection branch. The last
row is an alternative with background mass outside the
null interval, even though it is below the omitted-point
threshold.


The exponent scale below logarithmic depth
------------------------------------------

When the cap is below logarithmic depth, a mean observed
at the maximum depth reduces the Gaussian reading variance.
Moment matching still makes small omitted mass difficult
to detect. The following result gives the exponent scale
for both acquisition classes across this range.

.. prf:theorem:: Omitted-mass separation at smaller repeat caps
   :label: thm-sublogarithmic-omitted-mass

   In the preceding model, let
   :math:`H=\min(M,N)` and
   :math:`1\le H\le\log N`. Put

   .. math::

      K_{N,H}=\frac{\log N}{\log(e+(\log N)/H)}.

   For large :math:`N`, a predetermined common-depth
   test attains both errors at most one quarter when
   :math:`\rho\ge \exp(-c K_{N,H})` for a fixed
   :math:`c>0`. No adaptive policy attains both errors
   when :math:`\rho\le \exp(-C K_{N,H})` for a
   sufficiently large fixed :math:`C`. The constants
   are uniform over this cap range and depend only
   on the fixed support interval, margin and noise
   scale.

.. prf:proof::

   For the upper bound use depth
   :math:`H` and :math:`n=\lfloor N/H\rfloor`
   independent site means. Their reading
   variance is :math:`\sigma^2/H`. Use
   the normalized Chebyshev witness
   :math:`P=T_k(z/a)^2/T_k(b/a)^2`
   with degree :math:`D=2k`. Its coefficient
   norm is at most :math:`C_a^D`.
   The derivative of order :math:`\ell`
   is bounded in absolute value on
   :math:`[-1,1]` by
   :math:`D^{\underline\ell}C_a^D`,
   using the falling factorial
   :math:`D^{\underline\ell}`.
   Since
   :math:`(D^{\underline\ell})^2/\ell! =\binom D\ell D^{\underline\ell} \le\binom D\ell D^\ell`,
   the conditional second-moment
   formula of
   :doc:`held_out_implicit_support`
   gives the bound

   .. math::

      R_H(P)^2
          \le C_a^{2D}(1+\sigma^2 D/H)^D.

   Choose :math:`k` a sufficiently
   small fixed multiple of
   :math:`K_{N,H}`. Then
   :math:`\log R_H(P)^2\le(\log N)/4`
   by the definition of
   :math:`K_{N,H}`. Since
   :math:`n\gtrsim N/\log N`,
   the error of the sample witness
   mean is polynomially small in
   :math:`N`. The null expectation
   is at most
   :math:`T_k(b/a)^{-2}`, decaying
   exponentially in :math:`k`,
   while the alternative expectation
   is at least :math:`\rho`.
   Choosing :math:`c` sufficiently
   small gives a separating threshold.
   In detail, with :math:`c_1` such
   that the null expectation is
   :math:`O(\exp(-c_1 K_{N,H}))`,
   choose :math:`c` smaller than
   both :math:`c_1` and the exponent
   in the polynomial standard-error
   bound. This makes the uniform
   standard error negligible compared
   with the separation, even when
   :math:`K_{N,H}` is of order
   :math:`\log N`.

   For the adaptive lower bound,
   reveal in advance the means of
   :math:`H` readings at all
   :math:`N` prospective sites.
   This is a more informative
   experiment: conditional on each
   revealed mean, the independent
   Gaussian residual vector can be
   generated without knowing the
   latent law, after which any
   original adaptive transcript can
   be simulated. A lower bound for
   the revealed means therefore
   suffices.

   Use the moment-matched pair from
   :prf:ref:`thm-chebyshev-omitted-mass`,
   mixed with an atom at zero as in
   :prf:ref:`thm-gaussian-omitted-mass-testing`.
   With the reduced reading variance
   the one-site chi-square divergence
   of the means is at most

   .. math::

      8\sum_{j>2k}\frac{(H/\sigma^2)^j}{j!}.

   Set :math:`k` to a sufficiently
   large constant times :math:`K_{N,H}`.
   Then :math:`2k\ge2H/\sigma^2`
   and the tail is at most order
   :math:`(C_2 H/(2k))^{2k}`
   for a constant :math:`C_2`
   depending on :math:`\sigma`.
   To see it is negligible after
   multiplication by :math:`N`,
   write :math:`x=(\log N)/H\ge1`.
   The ratio :math:`2k/H` is of order
   :math:`x/\log(e+x)` times the large
   constant. Its log after dividing
   by :math:`C_2` is bounded below by
   a positive multiple of
   :math:`\log(e+x)` uniformly
   for :math:`x\ge1`. For large
   :math:`x` use
   :math:`x/\log(e+x)\gtrsim\sqrt{x}`,
   and on a bounded range enlarge
   the constant. Consequently the
   negative exponent in the tail
   can be made larger than
   :math:`2\log N`.

   The product total variation of
   the :math:`N` revealed means is
   then smaller than one half.
   The alternative retains omitted
   mass of order
   :math:`T_k(b/a)^{-2}`, which is
   at least :math:`\exp(-C K_{N,H})`
   after increasing :math:`C`.
   This proves the adaptive lower
   bound.

For a fixed cap the scale reduces to
:math:`\log N/\log\log N` in the exponent.
For a cap comparable to :math:`\log N`,
it reaches a polynomial-in-budget separation
scale. The high-cap theorem resolves the sharper
order in the regime where the cap is large enough
to implement the sequential thresholds.


Applying the test after fitting a projection
--------------------------------------------

Fix a training/validation split and suppose training supplies
a projected interval with endpoint error at most
:math:`e_{\mathrm{end}}`, and a unit direction
:math:`\widehat d` with an oriented error bound
:math:`\|\widehat d-d\|\le e_{\mathrm{dir}}`.
If latent vectors lie in a ball of radius
:math:`R`, the projected coordinate changes by
at most :math:`Re_{\mathrm{dir}}`. Pad the fitted
interval at both ends by
:math:`e_{\mathrm{end}}+Re_{\mathrm{dir}}`
before applying the independent validation test.
Conditionally on successful training and under
the candidate model, the projected support lies
in that padded interval. After translating to
its midpoint, the same sequential test applies
with the padded radius and the chosen omitted
support margin. Isotropic Gaussian reading noise
in the original space remains Gaussian with
the same variance in the fitted unit direction.

If training satisfies its bounds with probability
at least :math:`1-\delta_{\mathrm{train}}`,
and validation uses false-rejection probability
:math:`\delta_{\mathrm{val}}`, the overall
false-rejection bound is their sum. An omitted
margin for the true projection should exceed the
validation margin plus twice the padding to
guarantee that the omitted mass remains outside
after projecting and padding. This test applies
to a representative validation stream for the
chart. Selecting the stream after seeing its
repeat responses changes the model.


A common budget for training and validation
-------------------------------------------

The second replay fits the tangent direction from independent
Gaussian calibration responses, then fits the center and width
of the projected occupied interval from separate noisy points
on one quadratic chart. It pads the fitted radius by a fixed
0.065 before validating fresh projected sites. This padding is
a simulation choice. Its coverage of the true projected
interval is measured in the replay.

The 8,192-reading budget includes 256 tangent-calibration
readings and 512 chart-training readings for each method.
Validation has the same remaining budget and repeat cap 64
in both methods. Fresh sites in the alternative may lie
past the fitted endpoint on the same quadratic graph.

.. code-block:: console

   python -m tools.risk_research.fitted_arc_omitted_mass_demo

.. list-table:: Projected-arc validation, 256 trials per row, seed 6428907
   :header-rows: 1

   * - Omitted mass
     - Padded interval covers truth
     - Adaptive rejections
     - Fixed-depth rejections
     - Median adaptive total readings
   * - 0
     - 253
     - 0
     - 0
     - 2704.0
   * - 0.002
     - 253
     - 172
     - 61
     - 2013.0
   * - 0.006
     - 250
     - 246
     - 123
     - 1099.5

The calibration stream is part of the available observation
model in this fixture. The experiment measures the behavior
of the test after fitting a projection and charging the
training budget. The empirical null row and the measured
padding coverage are distinct outcomes.
