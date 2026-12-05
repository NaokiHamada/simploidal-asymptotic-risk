Allocating repetitions across separated known directions
========================================================

When projected axes are known, one acquisition at a site
measures all their coordinates. The best within-site repeat
depth can still vary greatly across coordinates of
different widths. Let :math:`t_i>0` be a supplied squared
scale for axis :math:`i`, :math:`1\le i\le r`,
and let its latent variance :math:`\theta_i` lie in
:math:`[\eta t_i,t_i]` for fixed :math:`0<\eta<1`.
The coordinate fourth central moment is at most a
constant times :math:`t_i^2`. The :math:`t_i` are
bounded above. The axes are orthonormal. Reading errors
have independent replicates with centered law and bounded
covariance. The model contains independent Gaussian
reading noise and independent three-valued coordinate
labels with variable outer occupancy. The goal is
to estimate each :math:`\sqrt{\theta_i}` under summed
squared error, without knowing the occupancy or variance
within its supplied band.

Write

.. math::

   f_i(m)=\min\{1,(m t_i)^2\},\qquad
   I_i(x)=\sum_{m=2}^M x_m f_i(m),\qquad
   L(N)=\inf_{\substack{x_m\ge0\\\sum_m m x_m\le N}}
          \sum_{i=1}^r\frac{t_i}{1+I_i(x)}.

The fractional variable :math:`x_m` is the planned count
of sites at depth :math:`m`, not a count per coordinate.

.. prf:theorem:: Optimal joint allocation at known separated scales
   :label: thm-known-axis-separated-allocation

   The minimax expected summed squared error at hard
   budget :math:`N` and repeat cap :math:`M\ge2`
   is of order :math:`L(N)`. A predetermined schedule
   obtained from the fractional optimum attains this
   order. The lower bound permits arbitrary adaptive
   site choices. Constants are uniform in the number
   and magnitudes of the supplied bands.

.. prf:proof::

   For the upper bound, sort a feasible fractional
   allocation by decreasing depth and divide its
   fractional site masses into groups of total mass
   two. Drop the last incomplete group. At each full
   group take two sites at its smallest depth.
   This costs no more than the original price of
   the group. Since :math:`f_i(m)` is nondecreasing
   in :math:`m`, the block information at every
   axis is at least :math:`I_i(x)/2-1`,
   by the same ordered grouping calculation as
   in :doc:`projected_reference_scale`.

   Use each resulting two-site block to form
   the split-batch product for every directional
   variance. At depth :math:`m` it is unbiased
   for :math:`\theta_i` after dividing by two,
   and has variance bounded by order
   :math:`(t_i+1/m)^2`. Thus taking weights
   :math:`(t_i+1/m)^{-2}` in the block average
   estimates :math:`\theta_i` with variance
   at most a constant times :math:`t_i^2`
   divided by its block information. Taking the
   square root of the nonnegative part then gives
   squared error of order :math:`t_i/I_i(x)`
   when :math:`I_i(x)` is larger than a fixed
   constant, since :math:`\theta_i\ge\eta t_i`.
   Otherwise output zero at that axis at cost
   at most :math:`t_i` in loss.
   Summing proves the upper order. Dependence
   between coordinate estimates does not affect
   this summed risk.

   For the lower bound take the Gaussian
   submodel and independent labels along the
   known axes. At axis :math:`i` the latent
   coordinate equals zero or
   :math:`\pm\sqrt{t_i}`. Choose the total
   outer mass :math:`p_i=p_0\pm e_i`,
   where :math:`p_0` is a fixed interior
   point of :math:`(\eta,1)`. For each axis
   compare two sign vectors of the occupancy
   parameters that differ only at that axis.
   Conditional on the full transcript, the
   posterior factors over latent coordinates
   and sites by the independent Gaussian
   likelihood and independent latent labels.
   The chosen action is fixed given the observed
   history and seed. Only the compared
   coordinate's conditional prediction has
   different likelihood under the two hypotheses.

   As in the stopped-precision entropy
   argument of
   :prf:ref:`thm-adaptive-reference-scale-risk`,
   reveal the compared coordinate label after
   order :math:`1/t_i` visits to that site.
   With fixed positive reading variance,
   this is a precision threshold up to a
   constant. Before revelation the posterior
   occupancy odds differ by the same prior
   odds ratio, while the sign law conditional
   on occupancy agrees. The one-reading
   Gaussian bound and the stopped fourth-moment
   argument bound entropy before revelation by
   order :math:`e_i^2 t_i^2` times the sum of
   expected squared stopped depths. Revealing
   the label costs order :math:`e_i^2` in
   entropy only on sites that cross the
   threshold. Afterward conditional laws at
   that site and coordinate agree.
   Thus entropy for the pair is bounded by

   .. math::

      C e_i^2\,\mathbb E_+
                \sum_{\text{sites }j}\min\{1,(m_jt_i)^2\},

   where :math:`m_j` is the final number of
   readings at site :math:`j` and the expectation
   is under the larger-occupancy member of the pair.
   Taking all other coordinates' labels independent
   permits this argument even when information on
   them is used to select repeat sites.

   Fix any candidate acquisition policy.
   Under the uniform prior on the occupancy signs,
   let :math:`\bar x(e)` be its expected site-depth
   counts after increasing depth-one sites to depth
   two and dividing all counts by two. This is
   a feasible fractional allocation.
   Monotonicity of :math:`f_i` implies that
   the average of the preceding entropy bounds over
   the other occupancy signs is at most order
   :math:`e_i^2 I_i(\bar x(e))`. This uses the
   uniform prior's probability one half for the
   larger-occupancy member and the factor two in
   the rounded allocation.

   Choose the gaps in a manner that works for the
   same averaged allocation across axes.
   The map :math:`e\mapsto \bar x(e)` is
   continuous: preassign discrete labels for the
   first :math:`N` possible sites, condition on
   these labels, and keep the acquisition policy
   and observation-noise kernel fixed. The
   expected counts are a finite mixture with
   weights continuous in the occupancy gaps.
   The continuous map on the gap box defined by

   .. math::

      e_i\ \longmapsto\
          \frac{b}{\sqrt{1+I_i(\bar x(e))}}

   has a fixed point for a small constant
   :math:`b>0` by Brouwer's theorem.
   At that fixed point every averaged neighbor
   entropy is bounded by a small constant.
   The two-point testing inequality and
   convexity give an average occupancy sign
   error bounded away from zero on each axis.
   A wrong sign between the two scale values
   has squared loss at least order
   :math:`t_i e_i^2`. Summing these Bayes
   risks gives at least order
   :math:`\sum_i t_i/(1+I_i(\bar x(e)))`,
   which is bounded below by :math:`L(N)`.
   The prior is chosen for the candidate
   acquisition policy, which is sufficient
   for the minimax lower bound.

The fractional objective is convex in the counts. Its
information weights describe how much a repeat depth
can contribute to each known scale. Even an adaptive
collector cannot obtain the full efficient raw-count
rate simultaneously at arbitrarily separated scales
from the same measurements.

The cost of covering multiple scale bands
-----------------------------------------

When all :math:`t_i=t`, an optimal common integer
depth is of order :math:`\min(M,\max(2,1/t))`.
Its information per raw reading has order
:math:`\min(t,Mt^2)` for :math:`t\le1`.
The total risk is consequently of order

.. math::

   \frac{r t}{1+N\min(t,Mt^2)} .

For separated scales, suppose there are :math:`J`
geometric bands with :math:`r_j` axes of supplied
squared scale :math:`t_j`, where :math:`t_{j+1}\le t_j/2` and :math:`t_j\le1`. Assume each depth of
order :math:`1/t_j` is available under the cap
and :math:`\sum_j t_j^{-1}\le C N`.

.. prf:corollary:: Width-band allocation law
   :label: cor-known-axis-band-allocation

   In this regime the minimax summed squared
   scale risk is of order

   .. math::

      \frac{(\sum_j\sqrt{r_j})^2}{N}.

.. prf:proof::

   Put :math:`Q_j=I_j/t_j`, where
   :math:`I_j` is the information for any one
   axis at scale :math:`t_j`. With depths fixed
   at :math:`m` the weight per raw reading is
   :math:`\min(mt_j,(mt_j)^{-1})`. Its sum
   over geometric scales is uniformly bounded.
   Thus :math:`\sum_j Q_j\le C'N` for any
   feasible allocation. The objective is
   :math:`\sum_j r_j/(Q_j+1/t_j)`.
   Cauchy--Schwarz and the assumption on the
   reciprocal scales give the lower bound.
   For sufficiency, assign raw budget
   proportional to :math:`\sqrt{r_j}` at
   each depth of order :math:`1/t_j`.
   Its own band has effective precision
   :math:`Q_j` at least a constant times
   its assigned raw budget, giving the upper
   bound in the fractional objective. The
   rounding and variance estimates of the
   allocation theorem complete the argument.

With one axis at each of :math:`r` sufficiently
separated scales the band law gives order
:math:`r^2/N`. With all axes in one band it
gives order :math:`r/N`. The gap reflects the
cost of supplying useful repeat depths to
several latent scales.

A six-band allocation example
-----------------------------

Take six known axes with supplied squared scales
:math:`2^{-1},\ldots,2^{-6}`, a repeat cap of 64,
and raw budget 16,384. The optimized fractional
risk proxy is :math:`9.44946\times10^{-4}`,
compared with :math:`1.19950\times10^{-3}` for
the best common depth, which is 11. The rounded
mixed schedule has the following block counts.
Each block uses two sites.

.. list-table::
   :header-rows: 1

   * - Depth
     - Blocks
   * - 2
     - 498
   * - 4
     - 478
   * - 8
     - 150
   * - 16
     - 76
   * - 32
     - 59
   * - 64
     - 15

The rounded design spends 16,344 readings. With
independent unit Gaussian reading errors and outer
occupancy one half on each axis, 128 trials gave
total mean squared scale errors 0.004219 for
the mixed design and 0.004447 for the common
depth. Both designs use the scale-weighted
variance estimates from the theorem. For this
finite budget the simulation gain is smaller
than the reduction in the fractional risk
proxy. Run
:code:`python -m tools.risk_research.projected_separated_allocation_demo`
with NumPy and SciPy installed to reproduce the
example at seed 130619.

Transfer from approximate axes and bands
----------------------------------------

The known-band allocation is stable under fixed
multiplicative errors in the supplied squared
scales. Indeed, if :math:`\widetilde t_i/t_i`
stays between positive constants, the information
weights
:math:`\min(1,(m\widetilde t_i)^2)` and
:math:`\min(1,(mt_i)^2)` compare uniformly in
the repeat depth. The two fractional objectives
are therefore within constant factors for every
allocation. Using the supplied scales in the final
weights also changes the variance bound by at most
constant factors. This statement assumes that the
directions themselves are exact.

For approximate directions, a broad component can
leak into a narrow one. Let :math:`S` have eigenbasis
:math:`u_j` with eigenvalues :math:`\theta_j` in
decreasing order, with zeros after rank :math:`r`.
Suppose an independent pilot supplies orthonormal
axes :math:`\widehat u_i`, extended to a basis, and
let :math:`G_{ji}=u_j^\top\widehat u_i`. The latent
variance seen along axis :math:`\widehat u_i` is

.. math::

   \theta_i^{\rm proj}=\sum_j\theta_j G_{ji}^2,
     \qquad
   \delta_i=\theta_i^{\rm proj}-\theta_i
            =\sum_j(\theta_j-\theta_i)G_{ji}^2.

.. prf:proposition:: Conditional allocation bound after an axis pilot
   :label: prop-approximate-axis-allocation

   Suppose the projected variances used in the
   first :math:`r` axes are in fixed-factor bands
   of their supplied squared scales
   :math:`\widetilde t_i>0` and satisfy the requisite
   directional fourth-moment bound. Acquire fresh
   data with the optimizer for these bands and estimate
   the projected root scales
   :math:`\widehat s_i`. The conditional squared
   Frobenius risk of
   :math:`\sum_{i\le r}\widehat s_i \widehat u_i\widehat u_i^\top`
   for :math:`S^{1/2}` is at most a constant times
   the sum of the known-band allocation risk and

   .. math::

      \sum_{i\le r}\min\{|\delta_i|,\delta_i^2/\theta_i\}
       +\sum_{i,j}
            (\sqrt{\theta_j}-\sqrt{\theta_i})^2 G_{ji}^2.

   At :math:`\theta_i=0` use :math:`|\delta_i|`
   in the first sum.

.. prf:proof::

   Conditional on the pilot axes, the scalar
   variance contrasts for each projected axis
   obey the same product mean and variance
   bounds as in the known-band proof.
   Their joint summed estimation risk is the
   chance-independent allocation bound with
   the remaining raw budget.

   Orthogonality of the pilot axes makes the
   squared Frobenius error between two matrices
   diagonal in this basis equal to their summed
   squared amplitude errors. First replace the
   fitted amplitudes by
   :math:`\sqrt{\theta_i^{\rm proj}}`, using the
   known-band risk. Then replace those by
   :math:`\sqrt{\theta_i}`. Each squared change
   is at most
   :math:`\min(|\delta_i|,\delta_i^2/\theta_i)`
   by the scalar square-root inequality. Finally
   compare
   :math:`\sum_i\sqrt{\theta_i}\widehat u_i \widehat u_i^\top`
   to :math:`S^{1/2}`. Expanding squared traces
   in the two orthonormal bases gives exactly
   the double sum in the statement.
   The squared triangle bound gives the result.

One sufficient condition for the band assumption is
:math:`|\delta_i|\le\epsilon\theta_i` for some fixed
:math:`\epsilon<1`, with the supplied bands comparable
to the true eigenvalues. For two axes with variances
:math:`1` and :math:`10^{-6}`, an angular error of
:math:`10^{-2}` radians adds about
:math:`10^{-4}` to the variance along the nominally
narrow axis. A leakage tolerance comparable to its
own variance requires angle of order
:math:`10^{-3}` radians. Rotations within an equal-width
band add no contribution to either geometry term.

Unknown axes at bounded rank
----------------------------

A deep preliminary acquisition can identify which spectral
bands are present before choosing the final repeat depths.
Suppose the latent covariance has rank at most a fixed
:math:`r`, bounded largest eigenvalue, and the directional
sub-Gaussian condition of
:prf:ref:`prop-separated-width-projection-risk`.
No comparability of positive eigenvalues is assumed.
The reading laws satisfy the same sub-Gaussian bounds.
The target is the full matrix square root.

.. prf:proposition:: Recovering the root covariance at separated widths
   :label: prop-unknown-separated-width-root

   For fixed maximal rank, an adaptive procedure has
   squared Frobenius risk of order at most

   .. math::

      \min\left\{1,\max\left(
       \frac{d+\log(2+N)}{N},
       \sqrt{\frac{d+\log(2+N)}{MN}}\right)\right\}.

   Constants may depend on the rank bound. If the
   Gaussian rank-one sign submodel is available,
   the order is minimax for
   :math:`d\ge\log(2+N)`. The procedure can use
   different final repeat depths for different bands.

.. prf:proof::

   We first give the deterministic perturbation bound
   for one band. Suppose the band eigenvalues of
   :math:`S` are between :math:`t` and :math:`K_0t`
   and neighboring eigenvalues are separated from
   the two ends by fixed multiplicative gaps. Suppose
   the covariance estimate :math:`T=S+E`
   satisfies
   :math:`\|(S+bI)^{-1/2}E(S+bI)^{-1/2}\|_{\rm op} \le\varepsilon`, with
   :math:`\varepsilon(t+b)/t` sufficiently small.
   The ordered estimates on that band are positive
   and of order :math:`t` by the relative matrix
   inequalities. The matrix square root restricted
   to those indices has squared Frobenius error
   at most

   .. math::

      C r_{\rm band}\,\varepsilon^2(t+b)^2/t,

   where :math:`r_{\rm band}` is the number of
   indices. Here and below the band width factor
   :math:`K_0` and the multiplicative gap are fixed.

   To verify the band estimate, expand its squared
   Frobenius loss in the two full eigenbases, setting
   the eigenvalues of the band-restricted matrices
   to zero outside their respective bands. Inside
   both bands, use
   :math:`(\widehat\lambda_j-\lambda_i) u_i^\top\widehat u_j=u_i^\top E\widehat u_j`
   and the squared-root difference denominator
   :math:`(\sqrt{\lambda_i}+\sqrt{\widehat\lambda_j})^2 \asymp t`. The sum of the squared error
   numerators over the two bands is at most
   :math:`C r_{\rm band}\varepsilon^2(t+b)^2`
   by the relative norm bound. For an estimated
   band vector :math:`\widehat u_j` and true
   vector outside the band, the multiplicative
   gap bounds the ratio
   :math:`(\lambda_i+b)/(\lambda_i-\widehat\lambda_j)^2`
   by order :math:`(t+b)/t^2`. Hence the total
   squared overlap of this vector with the
   outside space is bounded by that factor
   times
   :math:`\|(S+bI)^{-1/2}E\widehat u_j\|^2\lesssim\varepsilon^2(t+b)`.
   Multiplying by its band eigenvalue gives the
   same loss order per vector. The reverse
   outside term follows by using
   :math:`T+bI\asymp S+bI` in the symmetric
   weighted estimate. Pairs with both indices
   outside contribute zero. This proves the band
   estimate.

   Now set :math:`d_*=d+\log(2+N)` and
   :math:`r_*=\max(d_*/N,\sqrt{d_*/(MN)})`.
   If :math:`r_*` is larger than a sufficiently
   small fixed constant, use the zero estimate.
   Otherwise use a fixed fraction of the budget
   for a deep pilot, at depth of order
   :math:`\min(M,N/d_*)` with a sufficiently
   small proportionality constant. At any depth
   :math:`m` with :math:`n\gtrsim d_*` blocks,
   the relative operator bound of
   :prf:ref:`prop-separated-width-projection-risk`
   holds with
   :math:`b=1/m` and
   :math:`\varepsilon=O(\sqrt{d_*/n})`
   outside probability of order :math:`N^{-2}`.
   For the pilot choose constants so its
   relative error is a sufficiently small fixed
   fraction and its additive error
   :math:`\varepsilon b` is order :math:`r_*`.
   Its ordered eigenvalues then estimate all
   eigenvalues above a large constant multiple
   of :math:`r_*` to fixed relative accuracy.

   On the pilot spectrum keep eigenvalues above
   :math:`L r_*`, with fixed large :math:`L`.
   Separate them into bands by successive gaps
   of a factor four. Discard the lowest band
   if its smallest eigenvalue is at most
   :math:`2Lr_*`. No noise-only eigenvalue
   can exceed the cutoff on the good pilot
   event. Every retained band corresponds to
   the same ordered true indices with a bounded
   within-band ratio and fixed multiplicative
   gaps to its neighbors. The bounded rank
   controls the maximum possible width of each
   band by a factor :math:`4^r`. All discarded
   true eigenvalues are at most order
   :math:`C_r r_*` and their squared root
   contribution is order :math:`C_r r_*`.

   For each retained band independently spend
   a fixed share of the remaining budget
   of order :math:`N/r`. Let :math:`t`
   be its smallest pilot eigenvalue and take
   depth of order :math:`\min(M,\max(2,1/t))`.
   A large enough cutoff :math:`L` ensures
   at least order :math:`d_*` fresh blocks.
   The relative bound at this depth and its
   band level has
   :math:`\varepsilon(t+b)/t` small, with
   probability at least :math:`1-O(N^{-2})`.
   Indeed when :math:`m\asymp1/t` the ratio
   is of order :math:`\sqrt{r d_*/(Nt)}`.
   When :math:`m=M` is binding it is at most
   of order :math:`\sqrt{r d_*/(NM)}/t`.
   Compute the square-root band estimate at
   the retained ordered indices from the new
   covariance estimate. The perturbation bound
   above gives squared error at most order
   :math:`C_r d_*/N` in the first case and
   :math:`C_r d_*/(NMt)` in the binding case,
   both bounded by order :math:`C_r r_*`.
   Here bounded rank absorbs the constants
   from the finite band ratios.

   Sum the band estimates. They need not have
   exactly orthogonal images, but the squared
   triangle bound costs at most another factor
   depending only on rank. Project the result
   onto the Frobenius ball containing all
   possible matrix-root targets. This does
   not increase error and bounds the loss on
   the union of the pilot and final failure
   events. The resulting expected risk is
   of order :math:`C_r r_*`.

   The adaptive rank-one lower bound applies to
   this class when it contains the Gaussian sign
   submodel. For :math:`d\ge\log(2+N)`
   it matches the upper order.

Removing the confidence logarithm at bounded rank
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The deep pilot in the preceding proof protects every
eigenvalue with the same failure probability. Weighting
pilot errors by the energy of their affected spectral
bands permits the expected-risk order without that
common confidence requirement.

.. prf:theorem:: Sharp adaptive root risk at separated widths and bounded rank
   :label: thm-unknown-separated-width-no-log

   In the bounded-rank sub-Gaussian model of
   :prf:ref:`prop-unknown-separated-width-root`,
   with the Gaussian rank-one sign submodel
   available, the minimax root-covariance risk
   has order

   .. math::

      \min\left\{1,\max\left(\frac dN,
                              \sqrt{\frac d{MN}}\right)\right\}.

   Constants can depend on the fixed rank bound.
   The procedure uses only a fixed fraction of
   the budget for a variance-scale pilot and
   then learns a root estimate separately at
   each retained spectral band.

.. prf:proof::

   The rank-one adaptive lower bound is unchanged.
   For the upper bound put
   :math:`r_*=\max(d/N,\sqrt{d/(MN)})`.
   Ignore the regime where this is a fixed
   positive fraction of the width bound, in
   which the zero estimate suffices.
   Use a geometric grid of scales :math:`t_j`
   from a fixed upper scale bound down to a
   terminal scale :math:`t_J` of order
   :math:`Lr_*` for a sufficiently large fixed
   :math:`L`. At scale :math:`t_j` use depth
   of order :math:`\min(M,\max(2,1/t_j))`
   and let :math:`b_j=1/m_j`. Take order

   .. math::

      (d+1+\log(t_j/t_J))(1+b_j/t_j)^2

   independent blocks. The sub-Gaussian relative
   covariance bound gives an event with failure
   probability at most
   :math:`c(t_J/t_j)^3` on which every ordered
   eigenvalue obeys

   .. math::

      |\widehat\lambda_{i,j}-\lambda_i|
             \le a(\lambda_i+t_j)

   for a small fixed :math:`a>0`. Indeed the
   relative matrix error can be restricted
   to :math:`a t_j/(t_j+b_j)` using the
   indicated number of blocks and the
   one-quarter-net Bernstein bound.
   The total pilot readings are bounded by order

   .. math::

      \sum_j (d+1+\log(t_j/t_J))
                         \max(1/t_j,1/(M t_j^2))
      \ \lesssim\ d/t_J+d/(M t_J^2),

   since the costs decay geometrically above
   the terminal scale. With large :math:`L`
   this is a fixed small fraction of the budget.

   For each of the first :math:`r` indices, let
   :math:`s_i` be its first pilot scale with
   :math:`\widehat\lambda_{i,j}\ge t_j`.
   If no such scale occurs set
   :math:`s_i=t_J`. These scales are
   nonincreasing in the index because the
   eigenvalues are ordered in every pilot.
   Call an index bad if :math:`s_i` is
   outside fixed-factor bounds around
   :math:`\max(\lambda_i,t_J)`. The scale
   error probabilities give

   .. math::

      \mathbb E[(s_i+\lambda_i)\mathbf 1_{\rm bad}]
      \ \lesssim\ t_J.

   For an early detection at
   :math:`t_j\gg\lambda_i+t_J` the event
   above must fail. Summing the costs
   :math:`O(t_j)` times
   :math:`O((t_J/t_j)^3)` gives order
   :math:`t_J`. For a late detection with
   :math:`\lambda_i\gg t_J`, the pilot
   near :math:`\lambda_i/2` must have
   failed or the scale would already have
   been selected. Its failure probability
   times :math:`O(\lambda_i)` has the
   same bound. The fixed-factor endpoints
   can be chosen to cover the initial
   and terminal grid truncations.

   Group successive :math:`s_i` values,
   splitting at a fixed ratio chosen larger
   than the squared good-index factors.
   Discard bands that contain terminal
   scales. The number of indices is bounded,
   so the pilot scales within any band
   have a ratio bounded by a constant
   depending on :math:`r`. On a retained
   band containing only good indices the
   true eigenvalues are likewise comparable.
   If its neighboring index is good, the
   split ensures a fixed true gap there.
   If a neighboring index is bad and
   the true gap fails, its actual eigenvalue
   must be comparable to the band's scale:
   use the ordered spectrum and the
   failure of a fixed ratio gap at that
   boundary. Charge the whole band's
   energy to this bad neighbor. If a band
   contains a bad index, its other good
   indices have scales comparable, up to
   rank-dependent factors, to that bad
   index's pilot scale. Charge their
   energy and the fitted band energy
   to the bad indices' actual and
   estimated scales. A bad index can
   affect its own band and its two
   neighboring bands. The same argument
   charges any discarded true eigenvalue
   above order :math:`C_r t_J` to a
   bad member of its discarded band.
   Therefore these exceptional losses
   have expectation of order :math:`C_r t_J`
   by the displayed weighted error bound.

   For every other retained band, use
   independent final data at a depth
   matched to its smallest pilot scale
   :math:`t` as above, with order
   :math:`N/r` readings. Clip the square-root
   band estimate to Frobenius norm at most
   a fixed rank-dependent multiple of
   :math:`\sqrt t`. This bound contains
   the true band when its indices are
   good, and bounds fitted energy on
   the exceptional cases just considered.
   The relative final error :math:`\varepsilon`
   has squared mean of order :math:`d/n`.
   This follows from the same net Bernstein
   calculation and tail integration with
   :math:`n\gtrsim d`. When
   :math:`\varepsilon(t+b)/t` is small,
   apply the separated band perturbation
   bound above. Otherwise the clipped
   squared loss is order :math:`C_r t`
   and is also bounded by order
   :math:`C_r\varepsilon^2(t+b)^2/t`.
   Consequently the conditional expected
   band risk is order at most
   :math:`C_r(d/n)(t+b)^2/t`.
   With the matched depth this is order
   :math:`C_r d/N` when the cap does not
   bind, and order
   :math:`C_r d/(NMt)` otherwise.
   Either is at most order :math:`C_r r_*`
   since retained scales are above
   :math:`t_J`. Sum the finitely many
   band estimates and account for discarded
   small energy and the weighted pilot
   errors. This gives the stated order.
