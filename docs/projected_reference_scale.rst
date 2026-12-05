Estimating latent scale with independent references
===================================================

Suppose a persistent site effect can only be calibrated
using independent reference sites that share its law.
Keep the independent-reference setup of
:prf:ref:`thm-persistent-offset-reference-calibration`,
except that the known variance cap :math:`a^2` on the
persistent effect can vary and can be zero. Its fourth
moment is at most :math:`\kappa a^4` with fixed
:math:`\kappa\ge3`. The reset and reading variances
have known positive caps :math:`\tau^2,\sigma^2`;
the Gaussian submodel at these caps is available.
Take a fixed positive lower bound on :math:`\tau^2`.
The shape variance floor is :math:`0<\eta<1`,
the width is bounded, and reference acquisitions
are charged at the same prices as target acquisitions.

For a fixed integer site schedule let

.. math::

   F(m,k)=c_0+m(d+ck),\qquad
   v(m,k)=a^2+\frac{\tau^2+\sigma^2/k}{m},\qquad
   P(t)=\min_{\substack{2\le m\le R\\1\le k\le K}}
                      F(m,k)(1+v(m,k)/t)^2.

The proxy :math:`P(t)` can be evaluated with the
integer optimizer in :doc:`projected_mode_switch`
by using baseline variance :math:`t+a^2` and
dividing its objective by :math:`t^2`.

.. prf:theorem:: Adaptive calibrated scale risk from a cost proxy
   :label: thm-adaptive-reference-scale-risk

   At hard cost budget :math:`C`, the minimax
   adaptive expected squared error for the latent
   root-variance scale has order

   .. math::

      \sup_{0<t\le T_0} t\min\{1,P(t)/C\},

   where :math:`T_0>0` is a fixed upper scale
   bound. Constants can depend on the shape and
   width bounds, the persistent fourth-moment
   ratio, and the positive lower bound on reset
   variance. They are uniform in the acquisition
   caps and prices and in the variance ratio.
   The scale-dependent schedule is learned by
   testing geometric cost tiers before independent
   final estimation.

.. prf:proof::

   A block for the upper estimator uses two target
   and two independent reference sites. Split the
   resets into two batches and construct the target
   and reference products from their two-site
   differences, as in the independent-reference
   width test. Their difference, divided by two,
   has mean :math:`\theta`, the latent variance.
   At a design with price :math:`F` and variance
   :math:`v` the block variance is at most
   :math:`C'(\theta+v)^2`. All four site costs
   are charged. With a constant fraction of
   :math:`C` reserved for fresh final blocks at that
   design, the square-root estimator has squared
   risk bounded by either

   .. math::

      C'(\theta+v)\sqrt{F/C},\qquad
      C'(\theta+v)^2F/(C\theta),

   with the second expression for :math:`\theta>0`.

   Let :math:`\mathcal R` denote the displayed
   supremum. The proxy is continuous and strictly
   decreasing in :math:`t` because all designs
   have positive mean noise variance. It tends
   to infinity as :math:`t` tends to zero. If
   :math:`P(T_0)` exceeds a small fixed fraction
   of :math:`C`, the zero estimator has risk at
   most a constant times :math:`\mathcal R`.
   Otherwise choose scales :math:`t_j` by
   :math:`P(t_j)=2^j P(T_0)` until just before
   the proxy would exceed that fixed fraction.
   Write :math:`B_j=P(t_j)`. At a nonterminal
   scale the usual grouped median of the reference
   block products tests
   :math:`\theta\le t_j/4` versus
   :math:`\theta\ge t_j` with failure probability
   at most :math:`(B_j/C)^2`. The required pilot
   payment is
   :math:`O(B_j(1+\log(C/B_j)))`
   using the schedule that attains the proxy.
   Summing over geometric costs stays within
   half the budget when the terminal fraction
   is sufficiently small. Stop on first detection,
   or use the terminal design. All final blocks
   are independent of pilot data.

   At a detected scale comparable to the true
   variance, the conditional risk is of order
   :math:`t_j B_j/C\le\mathcal R`.
   Even if the first sufficient scale
   :math:`t_{j_*}\le\theta` is far below
   :math:`\theta`, the cost of its design
   is comparable to the optimum proxy at
   :math:`\theta`: if :math:`j_*>0`,
   :math:`B_{j_*-1}\le P(\theta)\le B_{j_*}`.
   Its risk is therefore order at most
   :math:`\theta B_{j_*}/C\le 2\mathcal R`.
   For an early false detection at
   :math:`\theta\le t_j/4` the risk contribution
   is bounded by order
   :math:`t_j(B_j/C)^{5/2}`, from the first
   conditional risk bound and the pilot error.
   These contributions sum to order
   :math:`\mathcal R` by geometric growth of
   :math:`B_j`. A late selection requires a
   missed first sufficient pilot; every later
   selected design has conditional risk at most
   :math:`C'\theta B_j/C\le C'\theta`.
   Multiplying by its miss probability also
   bounds the contribution by order
   :math:`\mathcal R`.
   If the true variance is smaller than the
   terminal scale, the terminal first risk
   bound is order at most :math:`t_J`, which
   is comparable to :math:`t_J B_J/C\le\mathcal R`
   because the terminal cost is a fixed fraction
   of the budget up to a factor two. Earlier
   detections are covered by the preceding
   early-error or matched-scale bounds.

   For the lower bound select an amplitude
   :math:`h=\sqrt t`. Use the Gaussian submodel,
   in which a target site's latent value is
   :math:`hX` with label :math:`X\in\{0,-1,1\}`.
   Compare two occupancy probabilities differing
   by :math:`e` and lying in a fixed interval
   inside :math:`(\eta,1)`. The reference laws
   agree under the two hypotheses and are
   independent of the target labels.
   If :math:`W` is the cumulative reset
   precision at a target site before accounting
   for its Gaussian persistent effect, its
   location precision is
   :math:`U=W/(1+a^2 W)` by the rank-one
   covariance update in
   :prf:ref:`thm-persistent-offset-reference-calibration`.
   Each reading increases this precision by
   :math:`\lambda`, and the standardized
   conditional Gaussian innovation given the
   site label has mean
   :math:`h\sqrt\lambda\, X` after subtracting
   the common history term. Its variance is one.

   For the entropy bound, enlarge the transcript
   by revealing the label of a target site as
   soon as its precision first reaches
   :math:`1/t`. The acquisition rule still uses
   only the original observations. Before
   revelation, conditional on occupancy and the
   site history the sign law agrees under both
   hypotheses; the two posterior occupancy odds
   differ only by their prior odds. The same
   density calculation as in
   :prf:ref:`thm-persistent-offset-width-margin`
   bounds the conditional entropy on a reading by

   .. math::

      C' e^2(h^4\lambda^2+h^2\lambda A_i^2),

   where :math:`A_i` is the alternative posterior
   mean of the label just before that reading.
   The posterior mean martingale stopped
   before revelation has conditional increment
   moments bounded by order :math:`h^2\lambda`
   and :math:`h^4\lambda^2`, using the
   bounded-label Gaussian likelihood update.
   The fourth-moment argument of the adaptive
   reset cost proof gives pre-revelation entropy
   bounded by
   :math:`C'e^2 h^4\sum_i\mathbb E U_{i,\rm pre}^2`.
   The threshold-crossing increment is bounded
   by :math:`1/\tau^2`, so this is at most
   :math:`C'e^2\sum_i\mathbb E\min(1,t^2 U_i^2)`,
   where :math:`U_i` is the final site precision.
   At revelation the conditional occupancy
   entropy is order :math:`e^2` and the
   conditional sign laws agree. This charge is
   bounded by the same sum since revelation
   occurs only at :math:`tU_i\ge1`.
   Subsequent site readings conditional on the
   label have zero divergence.

   For a single site with variable reset depths,
   concavity of :math:`w_k=k/(\sigma^2+k\tau^2)`
   permits rounding all its batches up to their
   common ceiling mean, with no decrease in
   site precision and at most twice the actual
   site cost. A one-reset site can be increased to
   two resets at another constant cost factor,
   still respecting the caps. For a fixed
   schedule,
   :math:`1/U_i=v(m,k)` and
   :math:`\min(1,t^2 U_i^2)` is comparable to
   :math:`(1+v(m,k)/t)^{-2}`.
   Thus each site's information term is at most
   a constant times its actual cost divided by
   :math:`P(t)`. The original transcript
   entropy, bounded by the enlarged transcript,
   is at most :math:`C'e^2 C/P(t)`.
   With :math:`e` a small constant times
   :math:`\min(1,\sqrt{P(t)/C})` the divergence
   is bounded, and the squared root-variance
   separation is order :math:`t e^2`.
   Taking the supremum over amplitudes proves
   the lower bound.

For fixed positive :math:`a^2` and bounded width,
this specializes to the fourth-power testing
regime and squared scale risk of order
:math:`C^{-1/2}\sqrt{\min_{m,k}F(m,k)v(m,k)^2}`,
capped at a constant when the budget is small.
When the persistent cap is zero, the proxy recovers
the adaptive priced reset rate in
:doc:`projected_scale_estimation`. The envelope
also covers a persistent cap that decreases with
budget.

Predetermined reference acquisition as an allocation problem
------------------------------------------------------------

A predetermined schedule can use different depths at
different sites. Its ability to estimate the latent
scale depends on how those depths cover possible
variance scales. For fractional design counts
:math:`x_{mk}\ge0`, define

.. math::

   I_x(t)=\sum_{m,k}x_{mk}\min\{1,(t/v(m,k))^2\},
   \qquad
   Q(C)=
    \inf_{\sum_{m,k}x_{mk}F(m,k)\le C}
       \sup_{0<t\le T_0}\frac{t}{1+I_x(t)}.

The counts refer to the fixed-site design catalogue
in the previous theorem. The optimization charges a
single site per unit count. Rounding the relaxed
allocation to independent target-reference blocks
accounts for the extra sites at a constant factor.

.. prf:theorem:: Sharp predetermined calibrated scale risk
   :label: thm-predetermined-reference-scale-risk

   In the model of
   :prf:ref:`thm-adaptive-reference-scale-risk`,
   the minimax expected squared scale risk under a
   predetermined schedule with hard cost cap
   :math:`C` has order :math:`Q(C)`. This holds
   even when the lower comparison permits randomizing
   the schedule independently of data. A deterministic
   schedule from a rounded fractional optimum attains
   the order at the original hard cost cap.

.. prf:proof::

   For a lower bound, use the Gaussian occupancy
   comparison at amplitude :math:`\sqrt t` with
   occupancy gap :math:`e`. Conditional on the
   predetermined schedule, a target site's
   sufficient statistic is a generalized
   least-squares mean with precision :math:`U_i`.
   Its relative entropy is bounded by
   :math:`C'e^2\min(1,t^2 U_i^2)`.
   For :math:`tU_i\le1` use the Gaussian
   symmetric-shift chi-squared bound, and for
   :math:`tU_i>1` reveal the latent occupancy label.
   The reference laws agree under the hypotheses.
   Conditional entropy sums over site acquisitions,
   then averages over any independent schedule seed.

   Round the batches of each target site to a
   common integer depth as in the adaptive
   theorem, adding a second reset if necessary.
   This only increases its precision and costs at
   most four times its original site charge.
   Take the expected counts of these rounded
   designs, divided by four. They form a feasible
   fractional allocation :math:`x`. Thus the
   original expected information is at most a
   constant times :math:`I_x(t)`. Using
   :math:`e` of order
   :math:`\min(1,I_x(t)^{-1/2})` gives a
   two-point risk lower bound of order
   :math:`t/(1+I_x(t))` for every allowed
   amplitude, and hence order :math:`Q(C)`.

   For the upper bound choose a feasible allocation
   with objective at most :math:`2Q(C)` and denote
   its objective by :math:`r_*`.
   Sort its fractional site counts by increasing
   :math:`v(m,k)`. Regard each fractional count as
   an interval of that length, and partition the
   concatenated intervals into groups of total
   length eight, splitting at group boundaries.
   Drop the last partial group. In each full group
   choose the cheapest design present and acquire
   eight sites of that design. Use four for an
   independent pilot block and four for an
   independent final block, each with two targets
   and two references. The eight copies cost
   no more than the group's fractional charge.
   Thus the original hard cap is respected.

   For every :math:`t` the information weight
   :math:`\min(1,(t/v)^2)` is nonincreasing in
   the sorted list. The weight of the chosen
   design is at least the smallest weight in its
   group. The integral of all weights except the
   first group is bounded by eight times the sum
   of the previous full groups' minimum weights,
   by monotonicity. Including the first group
   costs at most eight. Hence the information
   in either the pilot or final block sequence is
   at least :math:`I_x(t)/8-1` uniformly over
   :math:`t`. At every scale
   :math:`t\ge A r_*`, for a sufficiently
   large fixed :math:`A`, this is at least a
   constant times :math:`t/r_*`.

   To use the rounded pilot, consider a geometric
   grid of decreasing scales from :math:`T_0`
   down to order :math:`A r_*`. If that range is
   empty, the zero estimator suffices. For a
   scale :math:`t` assign weight
   :math:`(t+v_i)^{-2}` to pilot block :math:`i`.
   The total normalized weight
   :math:`I_B(t)=\sum_i t^2/(t+v_i)^2`
   is comparable to the preceding block information.
   Group the independent blocks so that each
   complete group has total normalized weight
   at least a large fixed constant. A greedy
   scan works because each individual normalized
   weight is at most one. In each group the
   weighted mean of the variance contrasts has
   mean :math:`\theta` and variance of order
   at most :math:`(\theta+t)^2` divided by its
   total normalized weight. The median of these
   group means thus tests
   :math:`\theta\le t/4` versus
   :math:`\theta\ge t` with either separated
   error at most :math:`\exp(-c I_B(t))`.
   Pilot blocks may be reused at different
   scales since only individual test error
   probabilities are needed.

   Choose the first scale whose pilot detects
   positive width, or report zero if none detects
   it. For a selected scale, form the weighted
   mean of the independent final blocks using
   the same weights, and take the square root
   of its nonnegative part. Its variance before
   taking the square root is bounded by order
   :math:`(\theta+t)^2/I_B(t)`. At comparable
   :math:`t` and :math:`\theta` the resulting
   scale risk is at most order
   :math:`t/I_B(t)\lesssim r_*`.
   For an early detection at
   :math:`\theta\le t/4` the risk contribution
   is at most order
   :math:`t\exp(-c'I_B(t))`. These terms sum
   to order :math:`r_*` over the geometric
   grid because :math:`I_B(t)\gtrsim t/r_*`.
   A late selection or a zero estimate when
   :math:`\theta` is above the grid floor
   requires a missed first sufficient test.
   Every later choice has risk at most order
   :math:`\theta`, so the exponentially small
   miss probability yields at most order
   :math:`r_*`. When the true variance lies
   below the grid floor the zero loss is already
   order :math:`r_*`, and any early detections
   obey the same bound above. This proves the
   desired upper risk.

For numerical design, a target risk :math:`r`
is feasible on a finite scale grid if a linear
program can meet both the cost constraint and
:math:`I_x(t)\ge t/r-1` on the grid.
Monotonicity of :math:`I_x` extends feasibility
from a geometric grid to the continuum up to its
scale ratio. Positive right-hand sides are needed
only for :math:`t>r`. Maximizing the reciprocal risk :math:`1/r`
is a single linear program on the grid, followed
by the ordered grouping above. This objective can be
compared directly to the adaptive envelope
without requiring every scale to favor the same
integer batch size.

Numerical allocation comparison
-------------------------------

The two design proxies can be compared on the same
information scale using

.. math::

   Q_{\rm ad}(C)
       =\sup_t\frac{t}{
          1+C\max_{m,k}\{\min(1,(t/v(m,k))^2)/F(m,k)\}} .

This differs from the adaptive envelope by only
constant factors. It represents assigning all of
the cost to the best design for each candidate
scale in turn. The fractional predetermined
comparison chooses one mixture of designs across
all scales. Its proxy is therefore at least
:math:`Q_{\rm ad}(C)` on the same grid.

As a numerical example, use :math:`R=256`,
:math:`K=8`, :math:`c_0=0`, :math:`d=c=1`,
:math:`\tau^2=1/4` and :math:`\sigma^2=3`.
Set :math:`T_0=1` and optimize on a scale grid
with ratio 1.12. At budget 65,536 the proxies are:

.. list-table::
   :header-rows: 1

   * - Persistent variance cap
     - Adaptive proxy
     - Fractional predetermined proxy
     - Rounded block proxy
   * - 0
     - :math:`2.28848\times10^{-4}`
     - :math:`3.58783\times10^{-4}`
     - :math:`2.86533\times10^{-3}`
   * - :math:`1/64`
     - :math:`1.09180\times10^{-3}`
     - :math:`1.12656\times10^{-3}`
     - :math:`9.00901\times10^{-3}`
   * - :math:`1/4`
     - :math:`4.36650\times10^{-3}`
     - :math:`4.36650\times10^{-3}`
     - :math:`1.23519\times10^{-2}`

A larger persistent cap reduces the advantage of reassigning
depth across scales in this example. The rounded column
charges eight sites for each pair of independent pilot and
estimation blocks. This column is a block-information proxy with
those charges. The program
uses exact rational arithmetic for the final hard-budget
rounding, after solving the grid's linear program
numerically. Run
:code:`python -m tools.risk_research.projected_reference_scale_allocation`
with NumPy and SciPy installed.
