Singleton identification with unknown Gaussian scales
=====================================================

Repeat differences give access to noise moments without a
latent support model. At the population level, an isolated
largest noise scale can supply a different source of
identification from singleton observations.

Let :math:`U=X+\epsilon` where :math:`X` has compact
support and, independently of :math:`X`, the conditional
error law given a nonnegative variance :math:`V` is
:math:`{\cal N}(0,V)`. Suppose :math:`V` is bounded and
has an atom of positive mass at its largest value. Assume
that atom is separated from the rest of the scale support
by a positive gap. A finite scale mixture with positive
weights satisfies this condition. For related work on a
single unknown Gaussian variance, see `Matias on unknown
noise variance`_.

.. _Matias on unknown noise variance: https://doi.org/10.1051/ps:2002015

.. prf:lemma:: A compact signed law cannot have superexponentially small positive integer Laplace values
   :label: lem-compact-laplace-small

   Let :math:`\xi` be a finite signed measure with compact
   support on the real line. If the numbers
   :math:`L_\xi(n)=\int e^{nx}\,d\xi(x)` satisfy
   :math:`\limsup_{n\to\infty}|L_\xi(n)|^{1/n}=0`,
   then :math:`\xi=0`.

.. prf:proof::

   Push the measure forward by :math:`y=e^x` to a
   compact interval :math:`[\ell,u]\subset(0,\infty)`.
   The numbers :math:`L_\xi(n)` are its power moments.
   Outside a disk of radius :math:`u`, its Cauchy
   transform is
   :math:`\sum_{n\ge0}L_\xi(n)z^{-n-1}`, by expanding
   the kernel. This series converges for every
   :math:`z\ne0` by the assumed root bound and gives an
   analytic extension through the supporting interval.
   The identity theorem gives agreement with the Cauchy
   transform off the interval and away from zero.
   Integrate :math:`z^k` times the transform over a
   contour around :math:`[\ell,u]` that excludes zero.
   The analytic extension makes the integral vanish;
   integrating the original kernel gives
   :math:`2\pi i L_\xi(k)`. All moments thus vanish.
   Polynomial approximation on the compact interval
   implies that the pushed-forward signed measure, and
   hence :math:`\xi`, is zero.

.. prf:theorem:: Singleton identification with an isolated largest scale
   :label: thm-singleton-scale-identification

   Under the stated compact-signal and isolated-largest-scale
   conditions, the law of :math:`U` identifies both the
   law of :math:`X` and the law of :math:`V`.

.. prf:proof::

   The real moment generating function of :math:`U`
   factors as
   :math:`L_X(t)\mathbb E\exp(Vt^2/2)`.
   For :math:`|X|\le C`, the factor :math:`L_X(t)`
   lies between :math:`e^{-C|t|}` and :math:`e^{C|t|}`.
   If the largest variance is :math:`v_*`, with
   mass :math:`w_*`, then along positive real :math:`t`

   .. math::

      \frac{2}{t^2}\log L_U(t)\longrightarrow v_*.

   Thus two representations of the same observed law share
   :math:`v_*`. Divide the product equality by
   :math:`\exp(v_*t^2/2)`. Because the remaining scales
   in each representation are separated from :math:`v_*`,
   the function
   :math:`w_*L_X(t)-w_*'L_{X'}(t)` is bounded by a
   constant times :math:`\exp(-c t^2+C|t|)` for
   some :math:`c>0`, or is zero if both laws consist
   of their top atoms. Apply
   :prf:ref:`lem-compact-laplace-small` to the
   difference of the two weighted signal laws.
   Their equality implies equal total masses, hence
   equal :math:`w_*` and equal signal laws.
   Divide their common positive real factor
   :math:`L_X(t)` from the observed generating
   function. The resulting values of
   :math:`\mathbb E e^{sV}` for :math:`s\ge0`
   determine the compactly supported scale law.

Exact finite moment aliases
----------------------------

Without a bound on the complexity of the signal density, any
fixed finite prefix of singleton moments can agree for
distinct noise laws. Fix an order :math:`K`, take a signal
uniform on :math:`[-1,1]` and use a centered Gaussian with
variance :math:`v_0` as the reference noise. Replace the
noise by a mixture giving mass :math:`\varepsilon` to
another variance :math:`v_1\ne v_0`, and the remaining
mass to :math:`v_0`. The triangular binomial moment
equations determine a unique list of signal moments through
order :math:`K` producing the reference observed moments.
They equal the original signal moments at
:math:`\varepsilon=0` and vary continuously with it.

The Lebesgue moment map for polynomial densities of degree
at most :math:`K` on :math:`[-1,1]` has the invertible
monomial Gram matrix. Thus these signal moments are realized
by a polynomial density whose coefficients tend to those
of the uniform density. It is positive for all sufficiently
small :math:`\varepsilon>0` and integrates to one by the
order-zero equation. This gives exact equality of the first
:math:`K` observed moments with distinct noise laws.
The full observed laws differ by
:prf:ref:`thm-singleton-scale-identification`.

For example, take :math:`v_0=0.01`, :math:`v_1=0.04`
and :math:`\varepsilon=10^{-5}`. The exact calculation
in the table bounds the density correction by the sum of
the absolute monomial coefficients of the correction.
The observed moments agree exactly through the indicated
order. The last column reports the change in the moment
of order :math:`K+2`.

.. list-table:: Exact finite prefixes that agree
   :header-rows: 1

   * - Matched order
     - Uniform density correction bound
     - Difference at order :math:`K+2`
   * - 2
     - 0.000002250
     - 0.000000370
   * - 4
     - 0.000059643
     - 0.000000320
   * - 6
     - 0.001173170
     - 0.000000294
   * - 8
     - 0.024967828
     - 0.000000306

Run :code:`python -m tools.risk_research.projected_singleton_moment_alias`
for the rational moment checks.

A finite moment bound under complexity caps
--------------------------------------------

Suppose instead that both candidate latent densities have
at most :math:`r` polynomial intervals of degree at most
:math:`d` and each noise law has at most :math:`q`
variance atoms. Set :math:`m=4rq` and
:math:`n=m(d+1)`. Observed moments through order

.. math::

   K=n+\frac{n(n-1)}{2}
       +\frac{m d(d+1)}{2}-d-2

are sufficient to identify the two laws in this class.

To prove this, integrate the signal density by parts
:math:`d+1` times on each interval. Its Laplace transform
multiplied by :math:`t^{d+1}` is a sum of terms
:math:`P_a(t)e^{at}` indexed by endpoints, with
:math:`\deg P_a\le d`. Multiplication by the finite
noise transform adds a quadratic exponential for each
scale and endpoint. The difference of two such observed
transforms, multiplied by :math:`t^{d+1}`, is in the
span of at most :math:`m(d+1)` functions
:math:`t^j e^{a t+b t^2}` with
:math:`0\le j\le d`, grouping duplicates of
:math:`(a,b)` first. These functions are linearly
independent for the distinct pairs, by comparing the
largest quadratic exponent, then the largest linear
exponent and finally the largest polynomial power along
positive real :math:`t`.

Use the Wronskian of the resulting :math:`n'` functions.
It equals a nonvanishing exponential times a polynomial
of degree at most

.. math::

   D'= \frac{n'(n'-1)}{2}
          +\frac{m'd(d+1)}{2},

where :math:`m'` is the actual number of distinct pairs.
Indeed the :math:`k`-th derivative of any column has
polynomial degree at most :math:`j+k` after removing
its exponential. The Wronskian is nonzero: a basis of
analytic functions can be chosen with distinct leading
power-series orders by elimination, and its Wronskian
has a nonzero leading Vandermonde coefficient. If a
nonzero linear combination vanishes to order :math:`L`
at zero, replace one basis column by that combination.
The determinant then vanishes to order at least
:math:`L-(n'-1)`, so :math:`L\le D'+n'-1`.

Equality of the observed moments through order :math:`K`
would make the multiplied difference vanish to order at least
:math:`K+d+2`, larger than that upper bound. Hence the
observed transforms coincide and the singleton theorem
identifies both laws. For one uniform interval and a single
noise variance the bound is order eight. For two uniform
intervals and up to two noise scales it is order 134.


Resolving a short latent interval
---------------------------------

A population identification result still leaves a sample
cost near a vanishing interval width. Suppose the latent
value is uniform on
:math:`[\mu-h,\mu+h]`, with the convention that
:math:`h=0` is the point mass at :math:`\mu`.
The center :math:`\mu` is unknown, the half-width
is bounded above by a fixed constant, and each raw reading
adds centered independent Gaussian noise of variance
:math:`v`. Allow :math:`v` in a fixed bounded interval
with a positive interior point. In the paired experiment
two readings share the same latent draw, with independent
measurement errors, and distinct pairs use independent draws.

.. prf:theorem:: Detection orders for small uniform intervals
   :label: thm-uniform-width-singleton-pair

   Consider testing :math:`h=0` against
   :math:`h\ge\Delta` for small :math:`\Delta>0`,
   with both error probabilities at most
   :math:`\delta\le1/4`. Up to constants, the required
   raw sample orders are

   .. math::

      \begin{array}{ll}
        \Delta^{-8}\log(1/\delta) &
           \text{singleton readings, unknown variance},\\
        \Delta^{-4}\log(1/\delta) &
           \text{singleton readings, known positive variance},\\
        \Delta^{-4}\log(1/\delta) &
           \text{independent repeat pairs, unknown variance}.
      \end{array}

.. prf:proof::

   For singleton readings take differences of independent
   observations divided by :math:`\sqrt2`. A resulting
   variable :math:`D` is centered and has variance
   :math:`v+h^2/3`. Its fourth cumulant is
   :math:`-h^4/15`, since the uniform fourth cumulant
   is :math:`-2h^4/15`, Gaussian fourth cumulants vanish,
   and the two terms in the difference each scale fourth
   cumulants by :math:`1/4`. The variance and fourth-moment
   features have uniformly bounded variances. Estimate the
   second and fourth moments by median-of-means.
   The fourth-cumulant error is of the same order as
   the moment errors on their simultaneous event, because
   the second moment is bounded. Thresholding at a fixed
   fraction of :math:`\Delta^4/15` gives the first
   upper order. With known variance use the second-moment
   excess, whose signal is at least :math:`\Delta^2/3`.

   For paired data take two independent latent draws with
   their two readings each. Form the difference of the
   first readings divided by :math:`\sqrt2`, and
   multiply by the analogous difference of the second
   readings. The product has mean :math:`h^2/3`:
   the same centered latent difference enters both
   factors and their errors are independent. Bounded
   fourth moments give a uniform variance bound for this
   product. A median-of-means threshold yields the paired
   upper order, using a fixed number of raw readings per
   product.

   For the singleton lower bound fix the center at zero
   and choose a positive variance :math:`v_0` in the
   interior. Use a uniform half-width :math:`h=\Delta`
   with noise variance :math:`v_0` as the alternative.
   Under the null use noise variance :math:`v_0+h^2/3`.
   If :math:`f_v` denotes the Gaussian density, Taylor
   expansion in the centered uniform shift gives

   .. math::

      f_{v_0} * \operatorname{Unif}[-h,h]
          = f_{v_0}+\frac{h^2}{6}\partial_x^2 f_{v_0}
              +O(h^4).

   Taylor expansion in variance gives the same first
   correction for :math:`f_{v_0+h^2/3}` because
   :math:`\partial_v f_v=\partial_x^2 f_v/2`.
   Both remainders are bounded in
   :math:`L^2(f_{v_0}^{-1})` for sufficiently small
   :math:`h`: the needed derivatives are polynomials
   times Gaussian densities, uniformly integrable in
   that norm for small shifts and variances near
   :math:`v_0`. The null density dominates a constant
   multiple of :math:`f_{v_0}`. Thus chi-squared
   divergence per reading is :math:`O(h^8)`.
   With known :math:`v_0`, the null uses the same
   variance as the alternative and the difference has
   :math:`L^2` norm :math:`O(h^2)`, giving
   divergence :math:`O(h^4)`.

   In the paired comparison choose the same
   :math:`v_0` under both hypotheses. The two-dimensional
   alternative is the independent Gaussian error pair
   shifted by the same uniform latent variable in both
   coordinates. Symmetry cancels the first derivative in
   that shift. Taylor expansion along the diagonal
   gives a difference of :math:`L^2` norm
   :math:`O(h^2)` under the inverse null density
   weight and hence chi-squared divergence
   :math:`O(h^4)` per pair. Relative entropy is bounded
   by the corresponding chi-squared divergence and
   adds over independent units. A binary decision with
   both errors at most :math:`\delta` needs relative
   entropy of order :math:`\log(1/\delta)`, giving the
   three matching lower orders.

The paired upper argument also applies to independent measurement
errors of bounded fourth moment. In contrast, allowing an
unrestricted symmetric singleton error law permits a population
ambiguity: the uniform latent displacement plus Gaussian noise
can instead serve as the symmetric noise under a point latent law.

Reference signal and variance constants
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At the Gaussian point null the singleton fourth-cumulant
influence is the fourth deconvolved Hermite polynomial,
with variance :math:`24v^4`. The paired product has
variance :math:`v^2`, and the singleton second moment
with known variance has variance :math:`2v^2`. Counting
two raw readings per singleton difference and four per
paired product, the reference raw count coefficients for
unit squared standardized shift are
:math:`10800v^4/h^8` for the chosen unknown-variance
singleton contrast and :math:`36v^2/h^4` for each of
the other two chosen contrasts. These coefficients compare
the contrasts at the null; confidence thresholds and
finite-sample variance estimates introduce additional costs.

The moment constants can be checked without simulation:

.. testcode::

   from fractions import Fraction as F

   # Moments of the difference of two centered unit half-width uniforms,
   # divided by sqrt(2).
   second = F(1, 3)
   fourth = (2 * F(1, 5) + 6 * second**2) / 4
   assert fourth == F(4, 15)
   assert fourth - 3 * second**2 == -F(1, 15)

   # Leading raw count coefficients after removing powers of v and h.
   assert 2 * 24 / F(1, 15)**2 == 10800
   assert 4 / F(1, 3)**2 == 2 * 2 / F(1, 3)**2 == 36


Resolving width under an unknown finite scale mixture
------------------------------------------------------

Consider a Gaussian point null with unknown center and
a variance in a bounded interval with positive interior.
Under the alternative the signal is uniform with half-width
:math:`h` and the raw noise is an independent mixture of
at most :math:`q` centered Gaussians with bounded variances.
The half-width is bounded above, and observations across
latent draws are independent.

.. prf:theorem:: Matching width orders against a Gaussian point null
   :label: thm-width-quadrature-rates

   For fixed :math:`q\ge1`, testing the point null
   against :math:`h\ge\Delta` requires and suffices, up
   to constants, to use
   :math:`\Delta^{-8q}\log(1/\delta)` singleton
   readings for both errors at most :math:`\delta\le1/4`.
   Independent repeat pairs have raw sample order
   :math:`\Delta^{-4}\log(1/\delta)`.

.. prf:proof::

   The `hyperbolic-sine product`_ gives

   .. math::

      g(u)=\frac{\sinh(\sqrt{2u})}{\sqrt{2u}}
           =\prod_{j\ge1}\left(1+\frac{2u}{\pi^2j^2}\right).

   Let :math:`T` be the sum of independent exponentials
   with means :math:`2/(\pi^2j^2)`. The sum is finite
   almost surely and has an exponential moment near zero.
   Its Laplace transform is :math:`1/g(u)`. Its law has
   infinite support and positive definite moment Gram matrices.
   A `Gaussian quadrature rule`_ for this law gives a
   positive :math:`q`-atom variable :math:`T_q` matching
   its moments through order :math:`2q-1`.

   Fix null noise variance :math:`v_0` in the interior.
   Give the alternative noise variance the law
   :math:`v_0-h^2T_q`, admissible for small :math:`h`.
   At center zero the observed transform is

   .. math::

      e^{v_0 t^2/2}g(h^2t^2/2)
                            \mathbb E e^{-h^2t^2T_q/2} .

   Moment matching cancels all corrections of order
   less than :math:`h^{4q}` to the null transform.
   The alternative density averages a Gaussian of variance
   :math:`v_0-h^2T_q` translated by :math:`hL`, where
   :math:`L` is uniform on :math:`[-1,1]`. Its
   derivatives in :math:`h` through order :math:`4q`
   are uniformly bounded in :math:`L^2(f_{v_0}^{-1})`
   for small :math:`h`, because shifts and variance
   changes stay uniformly small. The coefficients up to
   order :math:`4q-1` vanish after subtracting the null:
   their Laplace transforms vanish by the displayed
   matching, and at zero every coefficient is a polynomial
   times :math:`f_{v_0}`. Chi-squared divergence per
   reading is therefore :math:`O(h^{8q})`, giving
   the lower order as in
   :prf:ref:`thm-uniform-width-singleton-pair`.

   For the singleton upper bound compare centered observed
   even moments through order :math:`4q` to those of
   a Gaussian of the same total variance :math:`s`.
   Rescale units so :math:`h\le1`. Let :math:`F(z)`
   be the centered observed moment series with
   :math:`t=\sqrt{2z}`, multiplied by :math:`e^{-sz}`.
   If the tested even moment discrepancies are all
   bounded by :math:`\eta`, the nonconstant coefficients
   of :math:`F(z)-1` through order :math:`2q` are
   :math:`O_q(\eta)`, with the variance cap fixed.
   For the alternative put :math:`Q=(s-V)/h^2`, which
   has at most :math:`q` atoms. The transform identity is

   .. math::

      \mathbb E e^{-uQ}=F(u/h^2)/g(u).

   The moments of :math:`Q` through order :math:`2q`
   then differ from those of :math:`T` by
   :math:`O_q(\eta h^{-4q})`. The moment matrix of
   :math:`Q` on powers zero through :math:`q` has
   rank at most :math:`q`. The corresponding matrix
   for :math:`T` is positive definite. Therefore
   :math:`\eta h^{-4q}` is bounded away from zero.
   At least one of the tested observed moment differences
   has magnitude at least a constant times :math:`h^{4q}`.

   An independent mean pilot and median-of-means on
   centered powers estimate the moments and variance to
   accuracy of order :math:`\Delta^{4q}` with the
   stated singleton upper order. Gaussian scale and
   width bounds give uniform bounds on the needed
   centered moments, and the mean pilot controls the
   centering error. Thresholding the discrepancies
   from fitted Gaussian moments completes the test.
   The paired upper argument of
   :prf:ref:`thm-uniform-width-singleton-pair` uses
   independent centered errors with bounded fourth
   moment and applies unchanged. The Gaussian
   alternative from that result supplies the paired lower
   bound.

.. _hyperbolic-sine product: https://dlmf.nist.gov/4.36.E1
.. _Gaussian quadrature rule: https://dlmf.nist.gov/3.5.v

For each fixed number of permitted scales the lower
construction uses variances arbitrarily close to the
positive reference variance. Allowing arbitrarily many
finite scales therefore precludes a uniform polynomial
singleton sample bound in this comparison. The independent
repeat order is uniform over the number of scales under the
common variance cap.


Allowing an arbitrary scale law under the point null
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The same orders hold under a larger null: the latent law
is a point and its centered Gaussian noise can have any
scale law supported below the common finite variance cap.
The alternative retains at most :math:`q` noise scales.
This follows by comparing the observed moment vector to
the full set of null scale-mixture moment vectors.

Take a candidate null variance variable :math:`V_0` and
an alternative variance variable :math:`V_1`. If the
centered observed moments through order :math:`4q` agree
to accuracy :math:`\eta`, divide their formal generating
series by :math:`g(h^2z)` with :math:`z=t^2/2`.
The moments of :math:`V_1` through order :math:`2q`
then agree to :math:`O_q(\eta)` with those of the real
variable :math:`V_0-h^2T`, with an independent
:math:`T` as above. The coefficients of the truncated
division are uniformly bounded for bounded :math:`h`.
Only moments of the real variable are used, so its values
need not be admissible noise variances.

Let :math:`\pi` be the monic polynomial of degree
:math:`q` vanishing at every atom of :math:`V_1`,
adding roots at zero if needed. The coefficient sum of
:math:`\pi^2` in absolute value is bounded by
:math:`(1+B_0)^{2q}` if :math:`B_0` is the common
variance cap. Now :math:`\mathbb E\pi^2(V_1)=0`.
For every fixed :math:`V_0=s`, the polynomial
:math:`\pi(s-h^2T)` in :math:`T` has degree
:math:`q` and leading coefficient :math:`(-h^2)^q`.
Let :math:`G_q>0` be the smallest mean square of a
monic degree-:math:`q` polynomial under the law of
:math:`T`, attained by its orthogonal polynomial.
It follows that

.. math::

   \mathbb E\,\pi^2(V_0-h^2T)\ge h^{4q}G_q .

The moment difference bound therefore forces
:math:`\eta\ge c h^{4q}` for a constant uniform in
the null scale law. This gives the same singleton upper
order by estimating the observed moments and testing their
distance to the null moment set. For a finite implementation,
discretize the bounded variance interval on a grid of mesh
at most a constant times :math:`\Delta^{4q}`.
Rounding a scale to its nearest grid point perturbs every
fixed-order null moment by at most a constant times the
mesh. Feasibility of grid weights within the required moment
tolerances is a linear program. The Gaussian point null
already gives the lower order, and the paired comparison
still uses only an independent-noise fourth-moment bound.

Exact quadrature gaps
~~~~~~~~~~~~~~~~~~~~~

The moments of :math:`T` come from the reciprocal power
series of :math:`g`. The Gaussian quadrature gap in
the moment of order :math:`2q` is exactly :math:`G_q`:
subtracting the square of the monic node polynomial from
:math:`t^{2q}` leaves a polynomial of degree at most
:math:`2q-1`, and the square vanishes at all nodes.
The first unmatched observed moment is of order
:math:`4q`, with difference from the Gaussian null

.. math::

   -\frac{(4q)!}{2^{2q}(2q)!}G_q\, h^{4q}.

Run :code:`python -m tools.risk_research.projected_width_quadrature_alias`
for exact coefficients through four noise scales.


.. list-table:: Low-order aliases and singleton sample exponents
   :header-rows: 1

   * - Noise scales in the quadrature alternative
     - Observed moments matched through order
     - First differing order
     - Singleton exponent in the inverse half-width
   * - 1
     - 3
     - 4
     - 8
   * - 2
     - 7
     - 8
     - 16
   * - 3
     - 11
     - 12
     - 24
   * - 4
     - 15
     - 16
     - 32


How the latent shape changes the width exponent
-----------------------------------------------

The moment obstruction can be read from a finite reciprocal
series of the latent shape. Let :math:`Z` be a fixed bounded
symmetric shape with positive variance, and use latent value
:math:`\mu+hZ`. For :math:`u` near zero, write

.. math::

   g_Z(u)=\mathbb E e^{\sqrt{2u}Z},\qquad
   \rho_j=(-1)^j j!\,[u^j]\,g_Z(u)^{-1}.

The series is analytic in :math:`u` near zero by symmetry.
Treat the :math:`\rho_j` as a linear functional
:math:`L(t^j)=\rho_j` on polynomials, and let
:math:`H_r=(\rho_{j+k})_{0\le j,k\le r}`. These
formal moments need only be evaluated through finite order.

.. prf:proposition:: Two nonsingular reciprocal-moment cases
   :label: prop-width-shape-reciprocal-criteria

   Consider the width test with at most :math:`q` raw
   noise scales under the alternative.

   * If :math:`H_q` is positive definite, the singleton
     order is :math:`\Delta^{-8q}\log(1/\delta)`,
     including against the point null with an arbitrary
     bounded scale law.
   * If :math:`H_{r-1}` is positive definite and
     :math:`H_r` has a negative direction for some
     :math:`1\le r\le q`, the singleton order against a
     Gaussian point null is
     :math:`\Delta^{-8r}\log(1/\delta)`.

   The paired order is :math:`\Delta^{-4}\log(1/\delta)`
   in both cases.

.. prf:proof::

   First suppose :math:`H_{r-1}\succ0`. Give the
   polynomials of degree at most :math:`r-1` the inner
   product :math:`L(pq)`. Define the self-adjoint
   compression of multiplication by :math:`t` by the
   bilinear form :math:`L(tpq)`. This uses moments
   through :math:`2r-1`. Powers of the compressed
   operator applied to the constant one agree with
   :math:`1,t,\ldots,t^{r-1}`. Its spectral measure at
   one is a probability measure with at most :math:`r`
   real atoms. Its moments through :math:`2r-2` follow
   by taking inner products of powers applied to one.
   The moment of order :math:`2r-1` follows by inserting
   one multiplication between the two
   :math:`(r-1)`-st powers. Hence the spectral measure
   has moments :math:`\rho_j` through order :math:`2r-1`.
   Using its atoms as the scaled noise variance deficits
   in the quadrature construction gives observed agreement
   through order :math:`4r-1` with the Gaussian point
   null. The deficit atoms may have either sign, while
   the physical variances are positive for small
   :math:`h`. The same weighted Gaussian Taylor bound
   gives the singleton lower order.

   In the first case take :math:`r=q`. In the comparison
   against an arbitrary bounded null scale law, the
   functional :math:`L` takes the place of expectation
   in the variance-deficit argument. For any monic
   degree-:math:`q` polynomial :math:`\pi` and fixed
   :math:`s`, positivity of :math:`H_q` bounds
   :math:`L(\pi(s-h^2t)^2)` below by a positive
   constant times :math:`h^{4q}`. Averaging in the null
   scale preserves that bound. This proves the same
   observed moment separation and upper order.

   For the second case choose a polynomial of degree at
   most :math:`r` for which :math:`L(p^2)<0`. If the
   observed moments through order :math:`4r` were within
   :math:`o(h^{4r})` of a Gaussian with the same total
   variance, division of the scaled series by
   :math:`g_Z` would make the true variance-deficit
   moments approach the formal moments of :math:`L`
   through order :math:`2r`. This contradicts the negative
   square expectation because the true moments are those
   of a probability law. Quantitatively the same argument
   gives a separation of order :math:`h^{4r}` and the
   corresponding median-of-means upper order. The paired
   bounds use :math:`h^2\operatorname{Var}(Z)` and the
   same upper and lower arguments as for uniform shape.

Shapes with positive reciprocal moments
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For the average of two independent unit half-width uniforms,
:math:`g_Z(u)=g(u/4)^2`. The reciprocal is the Laplace
transform of the sum of two independent copies of
:math:`T/4`. Thus all the required Hankel matrices are
positive definite for the triangular shape.

The same holds for the symmetric beta densities proportional
to :math:`(1-x^2)^\alpha` on :math:`[-1,1]` with
:math:`\alpha>-1`. Their even moments are
:math:`(1/2)_j/(\alpha+3/2)_j`. For
:math:`\nu=\alpha+1/2` the `Bessel product`_ gives

.. math::

   g_Z(u)=\prod_{k\ge1}
          \left(1+\frac{2u}{j_{\nu,k}^2}\right).

The reciprocal is again a Laplace transform of a sum of
independent exponentials with summable means. These cases
include the arcsine, uniform and semicircle densities.

.. _Bessel product: https://dlmf.nist.gov/10.21.E15

For other compact shapes the first negative matrix can
change the exponent. The following exact determinant checks
use three permitted noise scales. The last two shapes mix
uniforms of half-widths one and one tenth with the indicated
mass on the wider interval.

.. list-table:: Shape criteria with up to three alternative noise scales
   :header-rows: 1

   * - Latent shape
     - Signs through :math:`H_3`
     - Singleton inverse-width exponent against a Gaussian null
   * - Arcsine
     - :math:`+,+,+`
     - 24
   * - Uniform
     - :math:`+,+,+`
     - 24
   * - Semicircle
     - :math:`+,+,+`
     - 24
   * - Triangular
     - :math:`+,+,+`
     - 24
   * - Wider weight two thirds
     - :math:`+,-,-`
     - 16
   * - Wider weight one tenth
     - :math:`-,-,+`
     - 8

The signs are leading determinants
:math:`(\det H_1,\det H_2,\det H_3)`. A zero
leading determinant before a negative direction needs
a separate argument. Run
:code:`python -m tools.risk_research.projected_width_shape_criteria`
for the exact moment calculations.


A singular case with delayed non-Gaussian cumulants
---------------------------------------------------------

Some shapes first differ from a Gaussian at a higher
cumulant even though their reciprocal moment matrices
become singular. This yields another sample exponent.

.. prf:proposition:: Width orders with delayed shape cumulants
   :label: prop-delayed-width-cumulants

   Let :math:`Z` be bounded and symmetric with positive
   variance. For some :math:`r\ge3` assume
   :math:`\kappa_4(Z)=\cdots=\kappa_{2r-2}(Z)=0` and
   :math:`\kappa_{2r}(Z)\ne0`. Test a Gaussian point
   null against :math:`\mu+hZ` with :math:`h\ge\Delta`
   and independent centered Gaussian scale-mixture noise
   with a common variance cap. The singleton sample order
   is :math:`\Delta^{-4r}\log(1/\delta)`, even with an
   arbitrary number of scales under the alternative.
   Independent repeat pairs retain order
   :math:`\Delta^{-4}\log(1/\delta)`.

.. prf:proof::

   If :math:`V` is the noise variance variable, then
   :math:`\kappa_{2r}(\epsilon)=(2r-1)!!\,\kappa_r(V)`,
   by composing its cumulant series with :math:`t^2/2`.
   A bounded random variable has
   :math:`|\kappa_r(V)|\le C_r\operatorname{Var}(V)`
   for fixed :math:`r\ge2` and a fixed cap. To see this,
   center it first. The cumulant expansion has products
   of central moments, all of orders at least two;
   each such moment is at most a cap-dependent constant
   times :math:`\operatorname{Var}(V)`.

   The observed fourth cumulant is exactly
   :math:`3\operatorname{Var}(V)`. The observed
   :math:`(2r)`-th cumulant is

   .. math::

      h^{2r}\kappa_{2r}(Z)+(2r-1)!!\,\kappa_r(V).

   Thus at least one of their magnitudes is at least
   a constant times :math:`h^{2r}`. If the fourth
   cumulant is smaller than a sufficiently small multiple
   of :math:`h^{2r}`, the noise contribution in the
   second expression cannot cancel the shape term.
   Both cumulants vanish under the Gaussian null.
   Bounded centered moments give simultaneous robust
   cumulant estimates and the singleton upper order.

   For the lower order use a single Gaussian variance
   :math:`v_0-h^2\operatorname{Var}(Z)` under the
   alternative and :math:`v_0` under the null.
   The transform difference starts at order
   :math:`h^{2r}` because the variance cancels and the
   earlier shape cumulants vanish. The weighted density
   Taylor argument again bounds chi-squared divergence
   by :math:`O(h^{4r})`. The testing lower bound
   follows by relative entropy. The independent-pair
   argument is unchanged.

For example, the symmetric law with total mass one third
on :math:`\{-1,1\}` and the remaining mass at zero has a
zero fourth cumulant and sixth cumulant :math:`-2/9`.
Its singleton width exponent is 12. The moment check is
exact:

.. testcode::

   from fractions import Fraction as F

   m2 = m4 = m6 = F(1, 3)
   assert m4 - 3 * m2**2 == 0
   assert m6 - 15 * m4 * m2 + 30 * m2**3 == -F(2, 9)

Continuous compact examples exist for every fixed :math:`r`.
Truncate a standard Gaussian on :math:`[-R,R]` and add
a correction of the form :math:`\phi(x)p_R(x)` on
:math:`[-1,1]`, where :math:`\phi` is the standard
Gaussian density and :math:`p_R` is even of degree at
most :math:`2r`. Solve its Gaussian-weighted monomial
Gram system to correct the moments through
:math:`2r-2`, including normalization, while imposing
zero change in the already truncated moment of order
:math:`2r`. The Gram matrix is fixed and invertible.
The missing tails tend to zero as :math:`R` grows, so
:math:`p_R` tends uniformly to zero on its correction
interval and the density is positive there for large
:math:`R`. It has the required lower Gaussian moments
and a different moment at order :math:`2r`. Rescaling
to :math:`[-1,1]` preserves the vanishing pattern of
its cumulants.


Unknown symmetric shapes with a variance floor
------------------------------------------------

Let the shape :math:`Z` be any symmetric law on :math:`[-1,1]`
with variance at least :math:`\eta`, for fixed
:math:`0<\eta\le1`. Compare the Gaussian point null to
:math:`\mu+hZ` with bounded :math:`h\ge\Delta`. Under both
hypotheses the independent centered measurement noise is
Gaussian with unknown variance in a common bounded interval
with positive interior.

Write :math:`x_r` for the largest node of the :math:`r`-point
standard Gaussian quadrature rule. It is the largest eigenvalue
of the symmetric tridiagonal matrix :math:`J_r` with zero
diagonal and entries :math:`(J_r)_{k,k+1}=(J_r)_{k+1,k}=\sqrt{k}`
for :math:`1\le k<r`. Define

.. math::

   r_\eta=\max\{r\ge2:\eta x_r^2\le1\}.

Here :math:`x_2=1`, interlacing is strict for this irreducible
tridiagonal matrix, and :math:`x_r\ge\sqrt{r-1}` by the
quadratic form on the last two coordinates.

.. prf:theorem:: Worst-case width orders with a shape variance floor
   :label: thm-unknown-shape-variance-floor

   For sufficiently small :math:`\Delta` and
   :math:`0<\delta\le1/4`, the minimax singleton sample order
   is :math:`\Delta^{-4r_\eta}\log(1/\delta)`.
   Independent repeat pairs have raw sample order
   :math:`\Delta^{-4}\log(1/\delta)`.
   Constants may depend on the variance floor, noise variance
   interval, and width bound.

.. prf:proof::

   A symmetric law on :math:`[-1,1]` matches :math:`N(0,s)`
   through degree :math:`2r-1` exactly when
   :math:`\sqrt{s}\,x_r\le1`. For necessity, the Gaussian
   orthonormal polynomials of degrees zero through
   :math:`r-1` are orthonormal for the matching law.
   In their basis, the compression of multiplication by the
   argument is :math:`\sqrt{s}\,J_r` since its entries use
   moments through degree :math:`2r-1`. Its quadratic forms
   on unit vectors have magnitude at most one by the
   support constraint. For sufficiency, the Gaussian
   quadrature law scaled by :math:`\sqrt{s}` has positive
   symmetric weights and matches through degree :math:`2r-1`.
   The standard `Hermite recurrence`_ and
   `quadrature eigenvalue characterization`_ give the
   matrix and nodes.

   Set :math:`r=r_\eta`. Matching a Gaussian of the same
   variance through degree :math:`2r` also matches degree
   :math:`2r+1` by symmetry. This would require
   :math:`s x_{r+1}^2\le1` with :math:`s\ge\eta`, which is
   impossible. The admissible laws are weakly compact,
   and their moments are continuous. Thus the maximum
   magnitude of :math:`\kappa_{2j}(Z)` over
   :math:`2\le j\le r` has a positive uniform lower bound.
   Simultaneous vanishing would give the excluded moment
   match. The observed cumulants are
   :math:`h^{2j}\kappa_{2j}(Z)` under the alternative and
   zero at the null. At least one is separated by a constant
   times :math:`\Delta^{2r}` for :math:`\Delta\le1`.
   The mean pilot and robust centered moment estimates above
   estimate this finite vector uniformly at that accuracy.

   For the singleton lower bound take the scaled :math:`r`-node
   quadrature law with variance :math:`\eta` at :math:`h=\Delta`.
   Set the noise variances to :math:`v_0-h^2\eta` under the
   alternative and an interior :math:`v_0` at the null.
   The first unmatched term of the Laplace transform is
   of order :math:`h^{2r}`. The weighted Gaussian density
   expansion in :prf:ref:`thm-width-quadrature-rates`
   bounds one-reading chi-squared divergence by
   :math:`O(h^{4r})`, giving the stated testing lower order.

   For the paired upper bound, the latent covariance separates
   by at least :math:`\eta\Delta^2` and the centered fourth
   moments are uniformly bounded. For the lower bound, use
   the symmetric law on :math:`\{-1,1\}` with the same
   interior noise variance under both hypotheses. The pair
   density averages opposite translations of the null pair
   density. The linear term vanishes, and the second
   derivative is bounded in the weighted square norm.
   The pair chi-squared divergence is :math:`O(h^4)`.

.. _Hermite recurrence: https://dlmf.nist.gov/18.9.T1
.. _quadrature eigenvalue characterization: https://dlmf.nist.gov/3.5.vi

At variance floors :math:`1/2,1/4,1/8,1/9` the singleton
exponents are respectively :math:`8,12,16,20`. Equality at
a threshold is included because quadrature nodes are allowed
at the endpoints. A three-node Gaussian moment match is
possible through a floor of :math:`1/3`, and a four-node
match through :math:`1/(3+\sqrt{6})`.

The four rational cases have an exact determinant check.
The leading determinants of :math:`I-\sqrt{\eta}\,J_r`
start with :math:`D_0=D_1=1` and obey
:math:`D_k=D_{k-1}-(k-1)\eta D_{k-2}`. They are positive
through the last admissible degree, and the next determinant
is negative.

.. testcode::

   from fractions import Fraction

   for denominator, last_degree in [(2, 2), (4, 3), (8, 4), (9, 5)]:
       floor = Fraction(1, denominator)
       previous, current = Fraction(1), Fraction(1)
       for degree in range(2, last_degree + 2):
           previous, current = current, current - (degree - 1) * floor * previous
           expected_positive = degree <= last_degree
           assert current != 0 and (current > 0) == expected_positive

The maximum row sum gives :math:`x_r\le2\sqrt{r-1}`.
Together with the lower bound on :math:`x_r` this yields
:math:`r_\eta=\Theta(1/\eta)` as :math:`\eta\downarrow0`.
The testing constants are for fixed :math:`\eta`.


Allowing scale mixtures at the point null
------------------------------------------

Keep the previous unknown symmetric shape class with variance
floor :math:`\eta`. Here the alternative still has single Gaussian
noise of unknown variance, while at the point null the noise
can have any centered Gaussian scale mixture. The null scales
and the alternative variance have a common bound. Assume
a strictly positive variance in the interior of the allowed
interval for the lower constructions.

.. prf:theorem:: Three sharp width regimes with an arbitrary null scale law
   :label: thm-unknown-shape-mixture-null

   Set :math:`\gamma=105^{-1/3}`. For sufficiently small
   :math:`\Delta` and :math:`0<\delta\le1/4`, the minimax
   singleton count for both errors at most :math:`\delta`
   is of order :math:`\Delta^{-p}\log(1/\delta)` with

   .. math::

      p=
      \begin{cases}
      8 & 1/3<\eta\le1,\\
      12 & \eta=1/3,\\
      16 & \gamma\le\eta<1/3.
      \end{cases}

   Independent repeat pairs retain order
   :math:`\Delta^{-4}\log(1/\delta)` for every
   :math:`0<\eta\le1`. More generally, if
   :math:`\eta^{2k-1}>1/(4k-1)!!` for an integer
   :math:`k\ge1`, the singleton order is at most
   :math:`\Delta^{-8k}\log(1/\delta)`.

.. prf:proof::

   Write :math:`s=\mathbb E Z^2`. Since :math:`|Z|\le1`,
   :math:`\kappa_4(Z)\le s-3s^2`. If :math:`\eta>1/3`,
   the observed fourth cumulant is uniformly negative on the
   alternative by order :math:`h^4` and nonnegative on the
   null. The single Gaussian null and the Rademacher alternative
   with matched total variance give the lower order by the
   weighted density argument above.

   At :math:`\eta=1/3`, the only admissible shape with zero
   fourth cumulant is the symmetric law of total mass one
   third at :math:`\{-1,1\}`, with remaining mass at zero.
   Indeed equality requires :math:`s=1/3` and
   :math:`Z^4=Z^2` almost surely. Its sixth cumulant is
   :math:`-2/9`. By compactness, for shapes with fourth
   cumulant sufficiently close to zero, the sixth cumulant
   is negative and bounded away from zero. If the observed
   null and alternative fourth cumulants differ by at most
   :math:`c h^6`, the null variance variable :math:`V`
   satisfies :math:`3\operatorname{Var}(V)\le c h^6`.
   Its observed sixth cumulant has magnitude at most a
   constant times :math:`c h^6` by the bounded-scale
   cumulant inequality in :prf:ref:`prop-delayed-width-cumulants`.
   The alternative fourth cumulant of the shape is within
   :math:`c h^2` of zero. With bounded :math:`h`, choosing
   :math:`c` sufficiently small forces sixth-cumulant
   separation at order :math:`h^6`. Take the three-point shape
   with matched total variance and single Gaussian noise
   for the lower order.

   For the remaining upper bounds let :math:`v` be the
   alternative Gaussian variance. Multiply the formal centered
   transforms of the two observed laws by :math:`e^{-vt^2/2}`.
   If their moments through degree :math:`2j` differ by at
   most :math:`e`, coefficient comparison gives

   .. math::

      \mathbb E(V-v)^i
        = \frac{h^{2i}\mathbb E Z^{2i}}{(2i-1)!!}
          + O(e),\qquad 1\le i\le j.

   The constants are uniform since :math:`v` is bounded.
   If :math:`e/h^{4k}\to0` for a sequence with
   :math:`j=2k`, the first and :math:`2k`-th moments of
   :math:`Q=(V-v)/h^2` therefore approach
   :math:`s` and :math:`\mathbb E Z^{4k}/(4k-1)!!`,
   respectively. Jensen's inequality for the even power
   requires :math:`s^{2k}\le s/(4k-1)!!` in a subsequential
   limit. This is impossible under the strict inequality
   in the theorem, giving uniform moment separation by
   order :math:`h^{4k}`.

   For :math:`k=2`, the endpoint :math:`\eta=\gamma`
   also gives separation. Otherwise take a sequence with
   :math:`e/h^8\to0`. Shape laws admit a weak limit, and
   :math:`Q` laws are tight by their bounded fourth
   moments. The moments of :math:`Q` through order three
   pass to the limit by uniform integrability, and its
   fourth moment is lower semicontinuous. Jensen and
   :math:`\mathbb E Z^8\le s` force equalities at
   :math:`s=\gamma`. Hence the limit of :math:`Q` is
   constant and the limit shape has :math:`Z^2\in\{0,1\}`
   almost surely. The second moment of :math:`Q` would then
   equal both :math:`s^2` and :math:`\mathbb E Z^4/3=s/3`,
   which is impossible at :math:`s=\gamma`.

   The upper tests estimate the finite moment or cumulant
   vector using the independent mean pilot and robust moment
   estimates above. The distance of this estimate from the
   compact null moment set can be thresholded at the proved
   separation. For cumulants of orders four and six it
   suffices to use their null vectors. If a grid implementation
   is wanted, the scale-moment test above gives a linear
   feasibility test using raw scale moments.

   To prove the lower order for every fixed :math:`\eta<1/3`,
   choose :math:`s\in[\eta,1/3)`. Take the symmetric shape
   with total mass :math:`s` on :math:`\{-1,1\}` and its
   remaining mass at zero. A real two-point variable
   :math:`Q` can have first three moments
   :math:`s,s/3,s/15`. Its required centered variance
   :math:`a=s/3-s^2` is positive. If the required third
   centered moment is :math:`b`, take the two opposite-sign
   roots of :math:`u^2-(b/a)u-a=0` and use their unique
   zero-mean weights, then translate by :math:`s`.
   The quadratic identity verifies the variance and third
   centered moment. Give the alternative noise variance
   :math:`v_0` and the null noise variance law
   :math:`v_0+h^2 Q` for an interior :math:`v_0`. The
   null variances are admissible for small :math:`h`,
   although :math:`Q` itself can be negative.
   The transforms agree through order :math:`h^6`.
   Both densities are smooth in :math:`h` with bounded
   derivatives through order eight in a common weighted
   square norm for small :math:`h`. More precisely, use a
   fixed Gaussian reference density of variance
   :math:`v_*<v_0` sufficiently close to :math:`v_0`.
   The null density is bounded below by a fixed multiple
   of this reference and all shifted Gaussian derivatives
   in the expansion are uniformly square integrable against
   its reciprocal. This bounds the alternative-to-null
   chi-squared divergence by :math:`O(h^{16})`.

   The independent-pair upper bound still uses the latent
   covariance and uniformly bounded fourth moments. The
   Gaussian submodel gives the paired lower bound from
   :prf:ref:`thm-unknown-shape-variance-floor`.

At floor :math:`1/4`, the singleton exponent is 12 with
single Gaussian noise under both hypotheses and 16 when
the point-null noise may mix scales. For the three-point
shape with :math:`s=1/4`, the two-point variance correction
has node polynomial :math:`x^2+x/5-2/15`. Its first
unmatched moment is of degree four in the variance
correction, hence degree eight in the centered observations.

.. testcode::

   from fractions import Fraction as F

   moments = [F(1), F(1, 4)]
   for degree in range(2, 5):
       moments.append(-moments[degree - 1] / 5 + 2 * moments[degree - 2] / 15)
   assert moments[2:4] == [F(1, 12), F(1, 60)]
   assert moments[4] == F(7, 900) != F(1, 420)

The sharp boundary for matching four scale moments
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The lower end of the exponent-16 range is exactly
:math:`s_*=(5+\sqrt{10})^{-1}`. The transition itself has a
different exponent from the interior on either side.

.. prf:theorem:: The first lower variance-floor transition
   :label: thm-mixture-null-four-moment-boundary

   In :prf:ref:`thm-unknown-shape-mixture-null`, the singleton
   exponent is 16 for :math:`s_*<\eta<1/3` and 20 at
   :math:`\eta=s_*`. For every fixed :math:`0<\eta<s_*`,
   the singleton count is at least of order
   :math:`\Delta^{-24}\log(1/\delta)`.

.. prf:proof::

   Write :math:`W=Z^2`, :math:`d=\sqrt{10}` and
   :math:`a=(5-d)/(5+d)`. The polynomial
   :math:`P(w)=w(1-w)(w-a)^2` is nonnegative on
   :math:`[0,1]`. Define a polynomial in a real variable
   :math:`q` by replacing each :math:`w^j` by
   :math:`(2j-1)!!q^j` in :math:`P`. The resulting
   polynomial :math:`L` satisfies

   .. math::

      L(q) = \lambda(q-s_*)-(q-s_*)^2 B(q),\qquad
      \lambda=\frac{-220+68d}{45},\qquad
      B(q)=105q^2+(6d-15)q+\frac{28-8d}{3}.

   The identity follows by expanding
   :math:`L(q)=a^2 q-3(2a+a^2)q^2+15(1+2a)q^3-105q^4`.
   Here :math:`\lambda<0` and the discriminant
   :math:`-3335+940d` is strictly negative, so
   :math:`B(q)\ge c(1+q^2)` for some :math:`c>0` on the
   entire real line.

   As in the previous proof, let :math:`e` be the largest
   centered observed moment discrepancy up to the degree
   being tested and put :math:`Q=(V-v)/h^2`. For each
   :math:`j` up to half the tested degree,
   :math:`\mathbb E W^j=(2j-1)!!\mathbb E Q^j+O(e/h^{2j})`.
   In particular :math:`\mathbb E P(W)=\mathbb E L(Q)+O(e/h^8)`
   since :math:`h` is bounded. If :math:`\eta>s_*`, the
   tangent term in :math:`\mathbb E L(Q)` is bounded
   away from zero on the negative side when
   :math:`e/h^8` is sufficiently small. The nonnegative
   :math:`P` therefore gives uniform separation in the
   moments through degree eight. The two-scale lower
   construction above gives exponent 16 on the stated
   open interval.

   At :math:`\eta=s_*`, suppose along a sequence the
   moments through degree ten have :math:`e/h^{10}\to0`.
   The polynomial identity and :math:`\mathbb E W\ge s_*`
   imply

   .. math::

      0\le \mathbb E[(Q-s_*)^2 B(Q)] = o(h^2),\qquad
      \mathbb E W-s_*=o(h^2).

   Bounded null and alternative scales give
   :math:`|Q|=O(h^{-2})`. For :math:`2\le j\le5`, expand
   :math:`Q^j` at :math:`s_*` through the linear term.
   The absolute remainder is bounded by
   :math:`C h^{-2}(Q-s_*)^2(1+Q^2)` since the remaining
   polynomial has degree at most three and :math:`h`
   is bounded. Its expectation tends to zero, and
   :math:`\mathbb E Q\to s_*`. Thus any limit shape
   law has its first five :math:`W` moments equal to
   the corresponding even moments of :math:`N(0,s_*)`.
   It also has :math:`\mathbb E P(W)=0` and is supported
   on :math:`\{0,a,1\}` in the :math:`W` coordinate.
   The polynomial :math:`w(w-a)^2(w-1)^2` of degree five
   has zero expectation there and positive expectation
   for the square of the Gaussian. This contradiction
   proves uniform separation of order :math:`h^{10}`.
   The five-node Gaussian quadrature shape at variance
   :math:`s_*` has support :math:`0,\pm\sqrt a,\pm1`.
   It matches through degree nine. Single Gaussian
   noise under both hypotheses with variance adjusted
   as above gives the matching exponent-20 lower bound.

   If :math:`\eta<s_*`, fix :math:`s\in[\eta,s_*)`.
   The five-node Gaussian quadrature shape at variance
   :math:`s` gives a :math:`W` law on zero and two
   distinct interior points with strictly positive weights.
   Its first four moments lie in the interior of the
   moment set for :math:`[0,1]`: a supporting hyperplane
   would provide a nonzero polynomial of degree at most
   four, nonnegative on :math:`[0,1]`, vanishing at zero
   and both interior points. Counting multiplicities
   gives at least five roots. Perturb the target real
   scale law from the constant :math:`s` to a three-point
   law with mean :math:`s` on nearby distinct points.
   Set the four target :math:`W` moments to its first
   four moments multiplied by :math:`(2j-1)!!`,
   respectively. They remain in the interior, so a
   representing :math:`W` law exists. The target
   scale moment matrix through degree four is positive
   definite by the three distinct atoms.

   Now prescribe the fifth scale moment by the fifth
   moment of the representing :math:`W` law divided by
   :math:`9!!`. A real scale law with all five moments
   exists. To see this, give polynomials through degree
   two the inner product of the positive moment matrix
   and define a symmetric operator :math:`A` by
   :math:`\langle p,Aq\rangle=\mathcal L(xpq)`, where
   :math:`\mathcal L` is the five-moment functional.
   The operator acts as multiplication by :math:`x`
   on polynomials of degree at most one. Its spectral
   law at the constant unit polynomial realizes moments
   through degree four by inner products of
   :math:`1,A1,A^21`. For degree five use
   :math:`\langle A^21,A A^21\rangle=\mathcal L(x^5)`.
   The law is finite. Form the symmetric shape from
   :math:`Z=\pm\sqrt W` with equal conditional signs, and
   use the spectrum just constructed for :math:`Q` in
   the point null. The two observed transforms agree
   through order :math:`h^{10}`. The same weighted
   density argument bounds chi-squared divergence by
   :math:`O(h^{24})`.

For example, the variance floor :math:`1/8` is just above
:math:`s_*\approx0.122515`. It is in the sharp exponent-16
range, whereas the variance floor :math:`1/9` already
requires at least exponent 24 under the larger null.

Higher variance-floor transitions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The preceding polynomial argument gives a finite certificate
at further odd Hermite quadrature orders. It also supplies
matching lower bounds independently of the certificate.

For :math:`k\ge1` put :math:`n=2k+1`. Let
:math:`0<R_1<\cdots<R_k` be the squares of the positive
standard Gaussian quadrature nodes of order :math:`n`,
and set :math:`s_k=1/R_k`. Define

.. math::

   P(w)=w(R_k-w)\prod_{i<k}(w-R_i)^2,\qquad
   L(t)=\sum_{j=1}^{2k} [w^j]P(w)\,(2j-1)!!\,t^j.

For nonnegative :math:`t`, :math:`L(t)` is the expected
localizing polynomial under the square of :math:`N(0,t)`.
The polynomial is also used at real negative :math:`t`.

.. prf:proposition:: A certificate for higher width exponents
   :label: prop-mixture-null-higher-transitions

   In the model of :prf:ref:`thm-unknown-shape-mixture-null`,
   suppose

   .. math::

      \frac{(2k+1)!}{2}(1-t)-L(t)=(t-1)^2 B(t)

   with :math:`B` strictly positive on :math:`\mathbb R`.
   For :math:`\eta>s_k`, the singleton count is at most
   order :math:`\Delta^{-8k}\log(1/\delta)`. At
   :math:`\eta=s_k` it has exact exponent :math:`8k+4`.
   For :math:`0<\eta<s_k` it has lower order
   :math:`\Delta^{-(8k+8)}\log(1/\delta)` independently
   of the positivity condition. Here and below an exact
   exponent means matching bounds with the confidence factor
   :math:`\log(1/\delta)`.

.. prf:proof::

   Normalize the shape squared to :math:`W=Z^2/s_k` and
   the variance correction to :math:`Q=(V-v)/(h^2s_k)`.
   The transformed moment relation in
   :prf:ref:`thm-unknown-shape-mixture-null` is unchanged
   in these units. The first :math:`2k` moments imply
   :math:`\mathbb EP(W)=\mathbb EL(Q)+O(e/h^{4k})`.
   The left-hand side is nonnegative. If
   :math:`\eta>s_k` then :math:`\mathbb E Q` is bounded
   away from one on the upper side for small
   :math:`e/h^{4k}`. The tangent bounds
   :math:`\mathbb EL(Q)` above by a negative constant,
   giving uniform separation through observed degree
   :math:`4k`.

   At :math:`\eta=s_k`, if the moments through observed
   degree :math:`4k+2` have :math:`e/h^{4k+2}\to0`, the
   certificate implies
   :math:`\mathbb E[(Q-1)^2B(Q)]=o(h^2)` and
   :math:`\mathbb E Q\to1`. The degree of :math:`B`
   is :math:`2k-2` and its leading coefficient is positive.
   Since :math:`|Q|=O(h^{-2})`, the higher-power remainders
   after linear expansion at one are bounded by
   :math:`C h^{-2}(Q-1)^2 B(Q)` through degree
   :math:`2k+1`. This forces the corresponding
   :math:`Q` moments to tend to one. A subsequential
   limit of :math:`W` therefore matches the first
   :math:`2k+1` moments of the square of a standard
   Gaussian and satisfies :math:`\mathbb E P(W)=0`.
   Its support is among :math:`0,R_1,\ldots,R_k`.
   The polynomial :math:`w\prod_{i=1}^k(w-R_i)^2`
   vanishes on that support and has strictly positive
   Gaussian-square expectation. This gives the required
   separation through degree :math:`4k+2`. The
   :math:`(2k+1)`-node Gaussian quadrature shape scaled to
   variance :math:`s_k` with matched total variance
   gives the lower bound by the Gaussian density expansion.

   If :math:`\eta<s_k`, choose
   :math:`s\in[\eta,s_k)` and scale this quadrature
   to variance :math:`s`. The law of the squared shape
   has mass at zero and at :math:`k` distinct interior
   points of :math:`[0,1]`. Its first :math:`2k` moments
   are interior to the compact support moment set since
   a supporting polynomial would have at least
   :math:`2k+1` roots counted with multiplicity.
   Perturb the real variance correction from the constant
   :math:`s` to a law on :math:`k+1` nearby distinct
   points with the same mean. Its first :math:`2k`
   moments, multiplied by :math:`(2j-1)!!`, are still
   realizable by a shape squared on :math:`[0,1]`.
   Its moment Gram matrix through degree :math:`k`
   is positive definite. Prescribe the one remaining odd
   scale moment using the shape moment of order
   :math:`2k+1`. Compress multiplication to the
   polynomials through degree :math:`k` as in
   :prf:ref:`thm-mixture-null-four-moment-boundary`.
   The spectral law at the constant realizes these
   :math:`2k+1` moments since :math:`A^j1=x^j` for
   :math:`j\le k` and the last moment is
   :math:`\langle A^k1,A A^k1\rangle`.
   The density comparison with this finite null scale
   law matches through observed degree :math:`4k+2`,
   giving chi-squared divergence :math:`O(h^{8k+8})`.

An exact check of the hypothesis uses three ranges of the
scale variable. For :math:`t<0` the coefficients of
:math:`P` alternate in sign starting with a positive
coefficient of :math:`w`. Consequently :math:`L(t)<0`
there and the tangent is positive. On :math:`[0,1]`
the Bernstein coefficients of the polynomial
:math:`L(t)/(1-t)` of degree :math:`2k-1` are strictly
below the tangent height except for the last coefficient
at equality. This gives strict positivity of :math:`B`
throughout :math:`[0,1)`. For :math:`t\ge1` the
power coefficients of :math:`B(1+u)` are all positive.
These latter two checks have been certified for
:math:`k=1,\ldots,10`. The certificate isolates the largest
root of :math:`\operatorname{He}_{2k+1}(\sqrt w)/\sqrt w`
by rational intervals, reduces coefficients modulo that
polynomial, and checks signs by rational interval evaluation.
Run :code:`python -m tools.risk_research.projected_width_thresholds`
to reproduce the thresholds.

It follows that for :math:`2\le k\le10` the exact
singleton exponent on :math:`s_k<\eta<s_{k-1}` is
:math:`8k`, and at each of the ten thresholds
:math:`\eta=s_k` it is :math:`8k+4`. For example
:math:`s_3\approx0.07109444`: the exponent is 24
between :math:`s_3` and :math:`s_2`, and 28 at
:math:`s_3`. The lowest certified threshold is
:math:`s_{10}\approx0.01623039`. The positivity
criterion beyond the verified range remains open.

Width testing with a capped repeat budget
-----------------------------------------

A sequential sampler can spend each reading on a fresh latent
draw or repeat a previously drawn site. Its choices may depend
on earlier readings. A site label identifies which readings
share the draw. The latent coordinates are hidden.
Each site can be read at most :math:`M` times with
:math:`M\ge2`. Measurement errors are independent over
readings, centered with a known common upper variance bound,
and independent of the draws. The model contains Gaussian
errors at some fixed positive variance. The null has a common
unknown center and zero width. The alternative has latent law
:math:`\mu+hZ` with bounded :math:`h\ge\Delta` and
:math:`Z` supported on :math:`[-1,1]` with
:math:`\operatorname{Var}(Z)\ge\eta`, where :math:`0<\eta\le1`. The upper bound
also applies to nonsymmetric shapes in this class.

.. prf:theorem:: Adaptive repeat-budget width order
   :label: thm-adaptive-repeat-budget-width

   For sufficiently small :math:`\Delta` and
   :math:`0<\delta\le1/4`, the minimax raw reading budget
   is of order

   .. math::

      \max\left\{\Delta^{-2},\frac{\Delta^{-4}}{M}\right\}
        \log(1/\delta).

   A fixed group size achieves this order. Even adaptive
   selection of repeat sites cannot improve the order.
   If a reading costs :math:`c>0` and opening a fresh
   site costs :math:`c_0\ge0`, the minimax total cost
   under a hard budget is of order

   .. math::

      \left[
      c\max\left\{\Delta^{-2},\frac{\Delta^{-4}}{M}\right\}
       + c_0\max\left\{1,\frac{\Delta^{-4}}{M^2}\right\}
      \right]\log(1/\delta).

   Constants depend on the shape variance floor and noise
   and width bounds, uniformly over repeat caps and costs.

.. prf:proof::

   Take :math:`m=\min\{M,\max(2,\lceil\Delta^{-2}\rceil)\}`.
   Group the sites in independent blocks of two and read
   each :math:`m` times. Split the readings at each site
   into two fixed batches of sizes
   :math:`\lfloor m/2\rfloor` and :math:`\lceil m/2\rceil`.
   In each block form the two differences of batch means
   across its sites and take their product. If the latent
   difference is :math:`U=h(Z_1-Z_2)`, the differences
   are :math:`U+E_1,U+E_2`, with conditionally independent
   centered errors of variances at most :math:`C/m`.
   Thus the product has mean at least :math:`2\eta h^2`
   under the alternative, mean zero at the null, and
   variance at most :math:`C'(h^2+1/m)^2`. The common
   center cancels. A median-of-means estimate with
   :math:`O((1+1/(m\Delta^2))^2\log(1/\delta))` blocks
   has both errors bounded by :math:`\delta` when
   thresholded at :math:`\eta\Delta^2`. The bound follows
   from absolute precision :math:`\eta\Delta^2` at the
   null and relative precision less than half the product
   mean under the alternative. Multiplying by sites and
   readings per block gives both upper budgets.

   For the lower bound choose independent Gaussian errors
   of variance :math:`v>0` and test a null centered at zero
   against independent symmetric signs at each site
   with latent values :math:`\pm h`, taking
   :math:`h=\Delta`. Index sites by the order they are
   opened and give each possible label an independent
   initial sign. Conditional on all earlier readings and
   on the sampler's independent random seed, the posterior
   factorizes across sites. The selection rule is determined
   by that history, and each new likelihood factor depends
   only on the chosen sign.

   Let :math:`A_{i,t}` be the posterior mean of sign
   :math:`i` after :math:`t` readings under the alternative.
   Each is a bounded martingale starting from zero. On a
   reading of site :math:`i`, if the current log odds
   divided by two is :math:`z` and the value is :math:`Y`,
   the posterior mean changes from :math:`\tanh z` to
   :math:`\tanh(z+hY/v)`. Its conditional squared
   increment is at most :math:`(h^2/v^2)(v+h^2)` by the
   Lipschitz bound and the predictive second moment.
   Only the chosen site's posterior changes. Over
   :math:`N` readings the sum of terminal second moments
   of all the sign martingales is therefore
   :math:`O(Nh^2)`, by orthogonality of increments.
   Padding with no readings allows the same argument
   for stopping within a hard budget.

   Given history and a chosen site with current posterior
   mean :math:`A`, the conditional alternative reading is
   a two-Gaussian mixture with weights :math:`(1\pm A)/2`.
   Its chi-squared divergence to the null reading is

   .. math::

      \cosh(h^2/v)-1+A^2\sinh(h^2/v).

   This follows by integrating the products of the two
   shifted Gaussian likelihood ratios. It is bounded
   by :math:`C(h^4+h^2 A^2)` for small :math:`h`.
   Convexity also bounds the conditional relative entropy
   by :math:`h^2/(2v)`. The sum of the expected squared
   posterior means used on the selected readings is at
   most :math:`M\sum_i\mathbb E\max_{t\le N}|A_{i,t}|^2`.
   By `Doob's square maximal inequality`_ this is at
   most :math:`4M\sum_i\mathbb E A_{i,N}^2=O(MNh^2)`.
   The chain rule for relative entropy gives transcript
   divergence at most
   :math:`C N\min\{h^2,Mh^4\}`, including the
   selected labels and the seed. The binary decision
   with both errors at most :math:`\delta` requires
   divergence of order at least :math:`\log(1/\delta)`.
   This proves the raw-budget lower bound.

   With opening costs, the raw-budget bound and at most
   :math:`M` readings per site imply a site-budget lower
   bound of order :math:`(\Delta^{-4}/M^2)\log(1/\delta)`.
   A second site-budget bound is of order
   :math:`\log(1/\delta)` regardless of the number of
   readings. To see this, use a null centered at :math:`h`
   and the same sign alternative centered at zero.
   On the event that the first :math:`S` potential signs
   are all positive, the alternative transcript has the
   null law for any procedure opening at most
   :math:`S` sites. This event has probability
   :math:`2^{-S}` before any decisions. The alternative
   acceptance probability is at least
   :math:`2^{-S}(1-\delta)`, giving the bound.
   A hard cost budget bounds both the number of readings
   and the number of opened sites. Combining these
   two cost lower bounds, using that their maximum is
   at least half their sum, gives the stated order.

.. _Doob's square maximal inequality: https://ocw.mit.edu/courses/18-175-theory-of-probability-spring-2014/4432037cee29a8d296b09c24b05e6bcf_MIT18_175S14_Lecture28.pdf#page=12

A fixed cap :math:`M=2` recovers the fourth-power raw
budget. A cap of order :math:`\Delta^{-2}` realizes the
second-power raw budget using only order
:math:`\log(1/\delta)` independently opened sites.
The independent-reading assumption includes independently
reset errors. With persistent site offsets the latent
covariance can be confounded with noise, as in the repeat
calibration comparisons in :doc:`projected_chart_geometry`.

A priced reset budget with shared offsets
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At site :math:`i`, let reading :math:`j` of reset
:math:`r` be

.. math::

   X_{irj}=\mu+h Z_i+B_{ir}+E_{irj}.

The reset offsets and independent reading errors are
centered, mutually independent and independent of the
sites, with variance bounds :math:`\tau^2` and
:math:`\sigma^2`, respectively. A fresh site costs
:math:`c_0\ge0`, each reset costs :math:`d\ge0`, and each
reading costs :math:`c>0`. The first reset is charged.
If each site has only one reset and the offset law is
unrestricted subject to its variance bound, an offset
with law :math:`hZ` at the point null can equal the
between-site variation under an alternative with
zero offset. This construction uses a centered
symmetric shape and :math:`h^2\mathbb E Z^2\le\tau^2`.
The data laws agree for any number of readings
within the one reset.

.. prf:proposition:: Sharp reset cost for fixed readings per reset
   :label: prop-priced-reset-width

   Suppose a reset always returns :math:`k\ge1` readings,
   at most :math:`R\ge2` resets may be opened per site,
   and reset and site choices can be made after each
   completed batch. Put :math:`u_k=\tau^2+\sigma^2/k>0`
   and :math:`z=u_k/\Delta^2`. For
   :math:`0<\delta\le1/4` the minimax hard cost is of
   order

   .. math::

      \left[
        (d+ck)\max\{1,z,z^2/R\}
        +c_0\max\{1,z^2/R^2\}
      \right]\log(1/\delta).

   The bound holds uniformly in :math:`k,R` and the
   costs, at fixed shape variance floor.

.. prf:proof::

   Each reset average is an independent centered
   measurement of its site's latent value with variance
   at most :math:`u_k`. Use the two-site split-batch
   contrast of :prf:ref:`thm-adaptive-repeat-budget-width`
   with :math:`m=\min\{R,\max(2,\lceil z\rceil)\}`
   resets in each site. The product variance is
   :math:`O((h^2+u_k/m)^2)`. The upper budget follows
   from :math:`O((1+z/m)^2\log(1/\delta))` blocks.

   For the lower bound take independent Gaussian reset
   offsets and reading errors at the bounds, allowing a
   zero-variance Gaussian for one of them. Conditional
   on the reset average, the centered within-reset
   residual vector is independent of the latent value,
   offset, and average. It can only supply an independent
   random seed. The reset means in this submodel have
   noise variance :math:`u_k`. Rescaling the means by
   :math:`\sqrt{u_k}` in the posterior argument gives
   a required reset count of order
   :math:`\max(z,z^2/R)\log(1/\delta)` when
   :math:`\Delta^2/u_k\le1`. If
   :math:`\Delta^2/u_k>1`, use the site-sign event
   from :prf:ref:`thm-adaptive-repeat-budget-width` to
   require order :math:`\log(1/\delta)` sites and hence
   resets. For all values of :math:`z`, the limit of
   :math:`R` resets per site and the same sign event
   give the site lower bound. Charging both resources
   gives the result.

For example, when the site cost is zero and there are
enough resets to reach :math:`u_k/\Delta^2\gg1` per site,
the leading cost factor from this bound is
:math:`(d+ck)u_k/\Delta^2`. Its continuous minimizer is
:math:`k=\sqrt{d\sigma^2/(c\tau^2)}` when all four
parameters in the expression are positive. When
:math:`R\ll u_k/\Delta^2`, the leading factor is
:math:`(d+ck)u_k^2/(R\Delta^4)`. Its continuous minimizer
is the positive root of
:math:`c\tau^2 k^2-c\sigma^2 k-2d\sigma^2=0`.
For integer planning one can minimize the full bound
over allowed :math:`k` to include regime boundaries.

.. prf:proposition:: Precision lower bound for variable reset sizes
   :label: prop-variable-offset-reset-width

   Consider the Gaussian submodel with
   :math:`\tau^2,\sigma^2>0` and allow sequential
   choices even between readings within a reset. Define
   the precision of a reset with :math:`k` readings by

   .. math::

      w_k=\frac{k}{\sigma^2+k\tau^2},\qquad w_0=0.

   If every transcript has total precision at most
   :math:`I` and each of its sites has precision at most
   :math:`J`, the two error probabilities cannot both
   be at most :math:`\delta\le1/4` unless

   .. math::

      I\ \gtrsim\
       \max\left\{\Delta^{-2},\frac{\Delta^{-4}}{J}\right\}
       \log(1/\delta)

   for sufficiently small :math:`\Delta` at fixed noise
   variances. Precision sums across resets. For a
   cap :math:`K` on readings in a reset, a hard budget
   :math:`C` gives :math:`I\le
   C\max_{1\le k\le K} w_k/(d+ck)`.

.. prf:proof::

   Use the same null and symmetric sign alternative
   as in the adaptive repeat theorem. After :math:`k`
   readings in a reset, condition on its site's sign.
   Gaussian conditioning gives the next predictive
   mean

   .. math::

      \frac{\tau^2\sum_{j=1}^k X_{irj}}{\sigma^2+k\tau^2}
        \ \pm\ \frac{\sigma^2h}{\sigma^2+k\tau^2}

   at :math:`\mu=0`, with variance
   :math:`\sigma^2(\sigma^2+(k+1)\tau^2)/(\sigma^2+k\tau^2)`.
   Subtracting the shared history term and dividing by
   the conditional standard deviation gives a unit
   variance innovation with conditional mean
   :math:`\pm h\sqrt{\lambda_k}`, where
   :math:`\lambda_k=w_{k+1}-w_k`. The null innovation
   is standard Gaussian. Posterior factors over signs
   still depend only on readings from their sites.
   The likelihood update at the selected site is
   the previous sign update with
   :math:`h/\sqrt v` replaced by :math:`h\sqrt{\lambda_k}`.

   On a reading with current mean :math:`A`, the
   squared sign-martingale increment has conditional
   expectation :math:`O(h^2\lambda_k)`. The conditional
   relative entropy is bounded both by
   :math:`h^2\lambda_k/2` and by
   :math:`O(h^4\lambda_k^2+h^2\lambda_k A^2)`,
   using the conditional Gaussian chi-squared formula.
   The sum of expected squared terminal sign means is
   :math:`O(h^2 I)`. Each site's total precision is at
   most :math:`J`, so the expected sum of
   :math:`\lambda_k A^2` is at most
   :math:`J` times the sum of the expected squared
   maximal sign means. Doob's inequality bounds this by
   :math:`O(Jh^2 I)`. Also
   :math:`\sum\lambda_k^2\le J I`. The chain rule
   yields relative entropy at most
   :math:`O(I\min\{h^2,Jh^4\})`.
   Set :math:`h=\Delta` and use the binary testing
   lower bound. The hard cost inequality follows by
   bounding each reset's precision by its acquisition
   cost times the largest allowed precision per unit cost.

In particular, let :math:`k_*`
maximize :math:`w_k/(d+ck)` over :math:`1\le k\le K`.
When the allowed reset cap is at least
:math:`\max(2,\lceil u_{k_*}/\Delta^2\rceil)` and
:math:`u_{k_*}/\Delta^2\ge1`, fixed batch size
:math:`k_*` attains the order of the variable-batch
precision cost lower bound. Adding site cost gives
order :math:`c_0\log(1/\delta)` from the sign event.
This establishes an order comparison with fully adaptive
within-reset acquisition in the nonbinding-reset regime.

The sharp cost with variable batches
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The per-site precision cap alone does not account for the
cost of attaining high precision at many sites. A second
moment of the site precisions gives a stronger bound.

.. prf:theorem:: Minimax cost under adaptive reset and reading choices
   :label: thm-adaptive-reset-minimax-width

   In the priced reset model with :math:`\tau^2,\sigma^2>0`,
   at most :math:`R\ge2` resets per site, and at most
   :math:`K\ge1` readings per reset, define

   .. math::

      \rho_1=\max_{1\le k\le K}\frac{w_k}{d+ck},
      \qquad
      \rho_2=\max_{1\le k\le K}\frac{w_k^2}{d+ck+c_0/R}.

   For sufficiently small :math:`\Delta` at fixed noise
   bounds and :math:`0<\delta\le1/4`, the minimax hard cost,
   allowing arbitrary sequential decisions, has order

   .. math::

      \max\left\{c_0,\frac{1}{\rho_1\Delta^2},
                          \frac{1}{R\rho_2\Delta^4}\right\}
            \log(1/\delta).

   The constants are uniform in the caps and costs. A
   fixed integer batch size and fixed reset group size attain
   the order.

.. prf:proof::

   In the Gaussian lower experiment of
   :prf:ref:`prop-variable-offset-reset-width`, let
   :math:`W_i` be the final, potentially random, total
   precision at site :math:`i`. For its sign martingale
   :math:`A_{i,t}`, write :math:`A_i^*=\max_t |A_{i,t}|`.
   Each conditional second and fourth moment of a
   martingale increment is bounded by
   :math:`C h^2\lambda` and :math:`C h^4\lambda^2`,
   where :math:`\lambda` is the current precision increase
   at that site and zero for other readings. These bounds
   follow by the Lipschitz sign update and the bounded
   second and fourth moments of the standardized Gaussian
   innovation. Expanding the fourth power of the sign
   martingale one reading at a time eliminates the linear
   increment term. Bound mixed cubic terms using
   :math:`2|A(\Delta A)^3|\le A^2(\Delta A)^2+(\Delta A)^4`.
   Since :math:`\sum\lambda^2\le W_i^2`, this gives

   .. math::

      \mathbb E A_{i,N}^4
      \le C h^2\mathbb E[W_i(A_i^*)^2]+C h^4\mathbb E W_i^2 .

   `Doob's fourth-power maximal inequality`_ and
   Cauchy--Schwarz now give
   :math:`\mathbb E(A_i^*)^4\le C'h^4\mathbb E W_i^2`.
   Indeed, with :math:`x=(\mathbb E(A_i^*)^4)^{1/2}`
   and :math:`y=h^2(\mathbb E W_i^2)^{1/2}`, the preceding
   display gives :math:`x^2\le C''(xy+y^2)`.
   Applying Cauchy--Schwarz again bounds the
   expected sum of :math:`\lambda A_{i,t-1}^2`
   at the site by :math:`O(h^2\mathbb E W_i^2)`. Thus
   the conditional relative entropy bounds in the
   variable-reset proposition give total divergence at
   most a constant times the smaller of
   :math:`h^2\mathbb E\sum_i W_i` and
   :math:`h^4\mathbb E\sum_i W_i^2`.

   At hard cost :math:`C`, the total precision is at most
   :math:`C\rho_1`. Per transcript,
   :math:`W_i^2\le R\sum_r w_{k_{ir}}^2` by Cauchy--Schwarz
   over the resets actually opened at site :math:`i`.
   The sum over resets of :math:`d+ck_{ir}+c_0/R`
   charges at most the actual cost. Thus
   :math:`\sum_i W_i^2\le R\rho_2 C`,
   even for adaptive stopping and allocation. Taking
   :math:`h=\Delta` and using equal testing errors gives
   both precision cost lower bounds. The site-sign event
   gives the remaining opening cost term.

   For the upper bound put :math:`u_k=1/w_k`.
   Since :math:`u_k\ge\tau^2` we may take
   :math:`u_k/\Delta^2\ge1` for all :math:`k`.
   Up to a constant, the fixed-batch cost divided
   by :math:`\log(1/\delta)` is

   .. math::

      \max\left\{c_0,\frac{(d+ck)u_k}{\Delta^2},
            \frac{(d+ck+c_0/R)u_k^2}{R\Delta^4}\right\}.

   It suffices to choose one :math:`k` for which both
   variable terms are within constant factors of the
   maximum of the three lower terms. To compare them
   define :math:`b=c\sigma^2/\tau^2`,
   :math:`a=d/b`, :math:`e=c_0/(Rb)` and
   :math:`r=k\tau^2/\sigma^2`. In these units the two
   objectives are proportional to

   .. math::

      f_1(r)=(a+r)(1+1/r),\qquad
      f_2(r)=(a+e+r)(1+1/r)^2.

   Their unconstrained minimizers are
   :math:`\sqrt a` and
   :math:`r_2=(1+\sqrt{1+8(a+e)})/2`, respectively.
   Clip them to the allowed real interval of :math:`r`.
   The second minimizer is at least the first. If
   :math:`r_2` is below the interval, both clipped
   minimizers are the lower endpoint. Otherwise, at the
   clipped second minimizer the term :math:`a/r` in
   :math:`f_1=a+1+r+a/r` is at most its value at the
   clipped first minimizer, and
   :math:`r\le r_2\le1+\sqrt{2a}+\sqrt{2e}`.
   Hence :math:`f_1` there is at most a constant times
   its constrained minimum plus :math:`\sqrt{2e}`.
   Round the chosen real :math:`k` up to an allowed
   integer. This at most doubles the acquisition cost
   and decreases :math:`u_k`, so each objective rises
   by at most a factor two. The extra term in the
   reading objective is, up to a constant,
   :math:`b\tau^2\sqrt e/\Delta^2
   = \sqrt{c_0\,b\tau^4/(R\Delta^4)}`.
   It is bounded by the maximum of the opening and
   binding-reset lower terms because
   :math:`f_2(r)\ge r(1+1/r)^2\ge4`. The rounded minimizer
   of :math:`f_2` therefore attains the stated hard cost
   order via the fixed-batch construction.

.. _Doob's fourth-power maximal inequality: https://www.statslab.cam.ac.uk/~ps422/lectures.pdf#page=20

A persistent offset that resets cannot remove
----------------------------------------------

Suppose the priced reset model also has a site offset :math:`C_i`
that is shared across all resets at site :math:`i`, independent
of the latent draw and other errors. Its centered law can differ
between hypotheses. Assume a known variance cap :math:`T`
and :math:`|C_i|\le L\Delta` almost surely for fixed
:math:`L\ge1`. Fix a normalized shape variance floor
:math:`0<\eta<1`. These assumptions specify a local regime
in which the persistent offset can be as large as the target
latent width. The noise that resets remove still has the
fixed positive bounds :math:`\tau^2,\sigma^2`.

.. prf:theorem:: Width separation near the persistent variance ceiling
   :label: thm-persistent-offset-width-margin

   Let :math:`g=\eta\Delta^2-T`. If :math:`g\le0`,
   the point null and width alternatives have overlapping
   observation laws even with arbitrarily many independent
   resets. If :math:`g>0`, under the same caps and costs as
   :prf:ref:`thm-adaptive-reset-minimax-width`, the minimax
   hard cost is of order

   .. math::

      \left(\frac{\Delta^2}{g}\right)^2
       \max\left\{c_0,\frac{1}{\rho_1\Delta^2},
                        \frac{1}{R\rho_2\Delta^4}\right\}
       \log(1/\delta).

   This holds for sufficiently small :math:`\Delta` and
   :math:`0<\delta\le1/4`, with constants uniform over
   :math:`g>0`, the caps, and costs.

.. prf:proof::

   If :math:`g\le0`, take the alternative shape with total
   probability :math:`\eta` at :math:`\{-1,1\}`,
   the rest at zero, width :math:`\Delta` and zero
   persistent offset. At the null assign that same scaled
   three-point law to the persistent offset. The site values
   have identical laws, so all subsequent adaptive
   reading transcripts have identical laws.

   For :math:`g>0`, use the split-batch products of
   :prf:ref:`prop-priced-reset-width`, which estimate twice
   the variance of the site value, including the persistent
   offset. The latent-plus-persistent component of each
   site is bounded in magnitude by a constant times
   :math:`h` under the alternative and by a constant
   times :math:`\Delta` at the null. With :math:`m`
   resets per site and batch variance :math:`u_k`,
   the product standard deviation is bounded by
   :math:`C(h^2+u_k/m)` and :math:`C(\Delta^2+u_k/m)`,
   respectively. Threshold the robust product mean at
   :math:`2T+g`. The null gap is at least :math:`g`,
   and the alternative gap is at least
   :math:`g+2\eta(h^2-\Delta^2)`. The ratio of the
   alternative standard deviation bound to this gap is
   at most a constant times
   :math:`(\Delta^2+u_k/m)/g`, since
   :math:`g\le\eta\Delta^2`. Thus the number of blocks
   from the independent-reset test is multiplied by at
   most a constant times :math:`(\Delta^2/g)^2`.
   Use the fixed integer batch and reset group from the
   preceding cost theorem.

   For the lower bound first take
   :math:`0<g\le \eta\Delta^2/2` and write
   :math:`\varepsilon=g/\Delta^2`. Set the alternative
   persistent offset to zero and give the shape total
   mass :math:`p_1=\eta` at :math:`\{-1,1\}`, with the
   remaining mass at zero. Use :math:`h=\Delta`
   and, at the null, use a persistent offset of amplitude
   :math:`h` and total outer mass
   :math:`p_0=T/\Delta^2=p_1-\varepsilon`. The two
   centered site priors differ only in the occupancy
   of the outer points and lie in a compact subinterval
   of :math:`(0,1)`. Each site's complete latent value
   gives relative entropy at most :math:`C\varepsilon^2`.
   Data processing for all preassigned site values and
   the independent acquisition randomness yields the
   lower opening cost of order
   :math:`c_0\varepsilon^{-2}\log(1/\delta)`.

   Use Gaussian reset and reading errors at the given
   bounds. After any fixed history, let :math:`a_j` be
   the posterior outer occupancy at a selected site
   under hypothesis :math:`j`. Conditional on occupancy,
   the posterior sign mean :math:`s` is common to both
   hypotheses. Indeed the conditional sign prior and
   likelihood are the same. Posterior occupancy odds
   equal the prior odds times the same likelihood ratio,
   which gives uniformly

   .. math::

      |a_1-a_0|\le C\varepsilon\,a_0(1-a_0),\qquad
      a_0\le C a_1.

   The next standardized innovation, with precision
   increment :math:`\lambda`, has density
   :math:`(1-a_j)f_0+a_j f_s`, where :math:`f_0`
   is the standard Gaussian density and :math:`f_s`
   mixes its shifts by :math:`\pm h\sqrt\lambda`
   with sign mean :math:`s`. The same conditional
   standardization applies to both hypotheses since
   the reset-noise model and their common center agree.
   Bound the null predictive density below by
   :math:`(1-a_0)f_0`. The Gaussian chi-squared
   calculation above then bounds the conditional
   relative entropy by

   .. math::

      C\varepsilon^2\big(h^4\lambda^2+
                                      h^2\lambda A^2\big),
      \qquad A=a_1s.

   Here :math:`A` is the alternative posterior mean
   of the site's three-valued label. This follows
   from :math:`a_0^2(1-a_0)s^2\le C A^2` and the
   Gaussian expression
   :math:`\cosh(h^2\lambda)-1+s^2\sinh(h^2\lambda)`.
   For small :math:`h`, the precision increment is
   bounded and the hyperbolic functions satisfy the
   stated power bounds. The same conditional entropy
   is at most :math:`C\varepsilon^2 h^2\lambda`
   since :math:`|A|\le1`.

   These sign-mean martingales satisfy the same second
   and fourth increment estimates as before. To verify
   this directly, the posterior weight for label
   :math:`x\in\{-1,0,1\}` multiplies by

   .. math::

      \exp\big(h\sqrt\lambda\,Yx-h^2\lambda x^2/2\big)

   at the standardized observation :math:`Y`.
   The derivatives of the updated label mean with
   respect to the linear and quadratic tilt parameters
   are a variance and a covariance of bounded variables.
   The mean increment therefore has magnitude at most
   :math:`C(h\sqrt\lambda\,|Y|+h^2\lambda)`.
   Uniform conditional second and fourth bounds on
   :math:`Y` give
   :math:`O(h^2\lambda)` and :math:`O(h^4\lambda^2)`
   for the moments of the increment. The per-site
   fourth-moment argument of
   :prf:ref:`thm-adaptive-reset-minimax-width` now gives
   total transcript divergence at most the smaller of

   .. math::

      C\varepsilon^2 h^2\mathbb E\sum_i W_i,\qquad
      C\varepsilon^2 h^4\mathbb E\sum_i W_i^2,

   with :math:`W_i` the final site precision. Their
   deterministic budget bounds with :math:`\rho_1`
   and :math:`\rho_2` give the two precision cost
   lower bounds including :math:`\varepsilon^{-2}`.
   For :math:`g>\eta\Delta^2/2` the multiplicative
   factor is bounded by a constant depending on
   :math:`\eta`. The submodel with zero persistent
   offset and the preceding cost lower bound suffice.

The boundary concerns the persistent component. More
within-reset readings reduce the variance of the independent
reading error, and more resets reduce the variance of the
reset offset, while neither changes :math:`T`.

Calibrating a persistent offset with independent reference sites
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Suppose that fresh reference sites have a common known
latent value and an independently drawn persistent offset
from the same law as the target sites. The offset has
unknown law, with variance at most :math:`a^2>0` and
fourth moment at most :math:`\kappa a^4` for a fixed
:math:`\kappa\ge3`. The cap :math:`a` is fixed as the
width tends to zero. Target and reference sites can
both be observed through the same priced reset model.
The reference protocol uses independent offsets across
sites and shares the offset law, rather than sharing
the actual offsets, with the target protocol.

.. prf:theorem:: Sharp cost with independent reference calibration
   :label: thm-persistent-offset-reference-calibration

   In this model, for sufficiently small :math:`\Delta`
   and :math:`0<\delta\le1/4`, the minimax hard cost
   for testing width is of order

   .. math::

      \Delta^{-4}\log(1/\delta)
      \min_{\substack{2\le m\le R\\1\le k\le K}}
       \left[c_0+m(d+ck)\right]
       \left(a^2+\frac{\tau^2+\sigma^2/k}{m}\right)^2.

   Costs and caps may vary. A common fixed batch size
   and number of resets for the target and reference
   sites attain the order even when the lower comparison
   permits arbitrary sequential allocation.

.. prf:proof::

   For a fixed :math:`k,m`, make independent blocks of
   two target and two reference sites. Use the split-batch
   products from the priced reset theorem on the target
   pair and the reference pair. Their difference has
   mean :math:`2h^2\operatorname{Var}(Z)`, since the
   persistent variance contributes equally to both
   products. Each pair uses disjoint resets for the
   two batches. The reading and reset variance in
   a batch mean is bounded by a constant times
   :math:`(\tau^2+\sigma^2/k)/m`. Conditional on
   the two site values its two batch differences have
   independent centered errors around the common
   latent-plus-persistent contrast. The shape bound
   and persistent fourth moment bound therefore give a
   product-difference variance bounded by a constant
   times :math:`(h^2+a^2+(\tau^2+\sigma^2/k)/m)^2`.
   Median-of-means testing at threshold
   :math:`\eta\Delta^2` has the stated block complexity
   by the relative error calculation for the alternative
   and the absolute error calculation at the null.
   There are four charged sites per block.

   For the lower bound use Gaussian persistent offsets
   of variance :math:`a^2`, Gaussian reset and reading
   errors at the given positive bounds, and an independent
   symmetric sign at each target site under the
   alternative. Reference site laws are the same under
   both hypotheses. Put :math:`h=\Delta`. For a realized
   collection of readings at one target site, let
   :math:`W=\sum_r w_{k_r}` be its reset precision
   before adding the persistent offset. Its Gaussian
   location precision after adding that offset is

   .. math::

      P(W)=\frac{W}{1+a^2 W}.

   Indeed the covariance without the persistent offset is
   block diagonal and the Gaussian location precision of
   each block is :math:`w_{k_r}`. Adding the covariance
   :math:`a^2\mathbf 1\mathbf 1^\top` and applying the
   rank-one inverse formula gives :math:`P(W)`. Under
   adaptive acquisition the one-reading innovation
   conditional on the sign and history has variance one
   and conditional mean :math:`\pm h\sqrt{\lambda}` up to
   an observed-history normalization, where
   :math:`\lambda=P(W_{\rm new})-P(W_{\rm old})`.
   To see this, in the Gaussian block inverse formula for
   adding the new reading, the precision increases by
   the squared coefficient of the common site mean in
   the innovation divided by its conditional variance.
   The choice of reading is determined by the past,
   and the conditional likelihood still factors by site.

   Thus all increment and entropy bounds of
   :prf:ref:`thm-adaptive-reset-minimax-width` apply to
   these precision increments. A reference reading
   contributes zero conditional divergence and leaves
   the target posteriors unchanged. The fourth-moment
   argument gives total entropy at most
   :math:`C h^4\mathbb E\sum_i P(W_i)^2`. In this
   regime each :math:`P(W_i)\le1/a^2`, so small
   :math:`h` suffices uniformly for the conditional
   Gaussian estimates.

   For any site using :math:`m` resets with integer
   reading counts :math:`k_1,\ldots,k_m`, concavity of
   :math:`w_k` as a function of the real batch size
   gives :math:`W_i\le m w_{\lceil\bar k\rceil}`,
   where :math:`\bar k=m^{-1}\sum_r k_r`. Replacing the
   batches by that common integer does not exceed the
   caps and increases the cost by at most a factor two.
   If :math:`m=1`, adding a second reset at that batch
   size again costs at most twice as much and increases
   precision. Hence the largest possible
   :math:`P(W_i)^2` per unit site cost is bounded by a
   constant times its largest value over the fixed
   designs in the theorem. At total cost :math:`C`
   sum these site-wise bounds. Binary testing then
   gives the claimed lower cost because
   :math:`1/P(mw_k)=a^2+(\tau^2+\sigma^2/k)/m`.

Independent references remove the identifiability restriction
imposed by the unknown persistent variance. The cost still
reflects that variance because increasing the repetitions
cannot reduce the spread of independently drawn persistent
offsets across the target or reference sites.

Matched references within the same reset
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A different reference protocol gives a known latent response
at each target site, under the same persistent offset and
the same reset offset as the target reading. Assume the
measurement mode can switch between target and reference
within a reset, either mode counts as one reading, and
their remaining centered reading errors are independent.
Subtracting a reference reading from a target reading and
adding the known reference latent response removes both
offsets for that pair. The offsets need no moment bound
for this subtraction.

.. prf:proposition:: Cost when a reference shares both offsets
   :label: prop-same-reset-reference-width

   Let :math:`R\ge2` be the reset cap and :math:`K\ge2`
   the total target and reference reading cap per reset.
   Assume the independent reading errors have a fixed
   positive variance cap and the model contains independent
   Gaussian errors with the two offsets set to zero.
   For sufficiently small :math:`\Delta` and
   :math:`0<\delta\le1/4`, the minimax hard cost is of order

   .. math::

      \left[
      c\max\left\{\Delta^{-2},\frac{\Delta^{-4}}{RK}\right\}
      +d\max\left\{1,\frac{\Delta^{-2}}{K},
                          \frac{\Delta^{-4}}{RK^2}\right\}
      +c_0\max\left\{1,\frac{\Delta^{-4}}{R^2K^2}\right\}
      \right]\log(1/\delta).

   Here both readings in a matched pair are charged, and
   the lower comparison allows arbitrary sequential
   choices of readings and modes.

.. prf:proof::

   Within each reset take at most :math:`\ell=\lfloor K/2\rfloor`
   disjoint matched pairs. After subtraction each pair is an
   independent centered measurement of its target latent
   value with variance bounded by twice the independent
   error variance cap. This independence holds even for
   two pairs in the same reset because their common offsets
   cancel pointwise. Use the split-batch width test with
   :math:`m=\min\{R\ell,\max(2,\lceil\Delta^{-2}\rceil)\}`
   pairs per site. The required number of sites is of order
   :math:`\max(1,\Delta^{-4}/(R\ell)^2)\log(1/\delta)`.
   Each site uses :math:`2m` raw readings and
   :math:`\lceil m/\ell\rceil` resets. If
   :math:`R\ell<\max(2,\lceil\Delta^{-2}\rceil)`,
   the caps bind and each site uses all :math:`R`
   resets. Otherwise the reset count per site is of order
   :math:`\max(1,\Delta^{-2}/K)`. As :math:`\ell`
   is within a fixed factor of :math:`K`, these charges
   give the upper bound.

   In the zero-offset Gaussian lower submodel, reference
   readings have the same law under both hypotheses and
   are independent of all site signs. A sequential method
   has at most :math:`RK` target readings per site.
   Apply :prf:ref:`thm-adaptive-repeat-budget-width`
   to its target readings treating references as
   additional independent randomness, or use directly the
   same conditional entropy argument with zero increments
   for the reference steps. This gives the raw reading
   lower bound. The site-sign event and the raw cap give
   the site lower bound at order
   :math:`\max(1,\Delta^{-4}/(RK)^2)\log(1/\delta)`.
   The number of resets is at least the number of
   used sites and at least the raw reading count divided
   by :math:`K`. The latter two bounds give the three
   reset terms. A hard cost bounds every charged resource,
   and the largest of the three separate cost lower
   bounds is within a factor three of their sum.

This protocol can reach the second-power reading order.
Fresh independent reference sites with a fixed positive
persistent variance instead retain the fourth-power order
from :prf:ref:`thm-persistent-offset-reference-calibration`.

Matched sites with separate target and reference resets
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Suppose target and reference readings at a site share its
persistent offset but must use separate resets. A reset
contains only one mode. The centered reset and reading error
laws may differ between modes but are stationary within each
mode, with the same variance caps. Reset offsets and reading
errors are independent as in the priced reset model.
The persistent offset itself can have any law. Within each
matched site, subtract the reference batch mean from the
target batch mean and add back the known latent reference.
This cancels the persistent offset exactly. Independent
matched differences require separate target and reference
resets.

.. prf:proposition:: Cost when a reference shares only the persistent offset
   :label: prop-separate-reset-reference-width

   With :math:`R\ge2` resets and :math:`K\ge1` readings
   per reset, and fixed positive reset and reading variance
   bounds, the minimax cost has the same order as in
   :prf:ref:`thm-adaptive-reset-minimax-width`.
   The conclusion holds for both the binding and nonbinding
   caps, including :math:`R=2,3`. The Gaussian submodel
   with zero persistent offset supplies the lower bound.

.. prf:proof::

   For the lower bound set the persistent offset to zero
   and fix independent Gaussian reset and reading noises.
   References have the same law under both hypotheses,
   independent of all target readings and signs. They can
   supply independent randomization but do not increase the
   allowed target reset cap. The adaptive reset lower bound
   therefore still applies.

   If :math:`R\ge4`, group the resets into disjoint target
   and reference pairs with common batch size :math:`k`.
   Each contrast is an independent measurement of the
   target latent value with variance at most :math:`2u_k`,
   where :math:`u_k=\tau^2+\sigma^2/k`. Its cost is
   :math:`2(d+ck)` and its per-site cap is
   :math:`\lfloor R/2\rfloor`. The fixed-batch construction
   in :prf:ref:`thm-adaptive-reset-minimax-width` uses only
   fixed batches and therefore applies to these contrasts.
   Multiplying the variance and acquisition cost by two
   and reducing the reset cap by at most three changes
   each term of the fixed-batch cost by only a constant.
   Taking the same fixed optimum gives the upper bound.

   For :math:`R=2,3`, use only two resets at each site and
   three protocols: target-target, reference-reference, and
   target-reference. Let :math:`D_{TT}`, :math:`D_{RR}` and
   :math:`D_{TR}` be the corresponding batch differences,
   adjusting known reference responses. All three cancel the
   persistent offset. The within-mode differences also cancel
   the target latent value or the known reference value.
   Use equal batch sizes and denote the characteristic
   functions of the mode-specific reset-average errors by
   :math:`\varphi_T,\varphi_R`. With all sites in a block
   independent, form

   .. math::

      \cos(tD_{TT})\cos(tD_{RR})-\cos(t(D_{TR}-D_{TR}')).

   Its mean is zero under the point null and equals
   :math:`|\varphi_T(t)\varphi_R(t)|^2(1-|\varphi_Z(ht)|^2)`
   under the alternative. Each mode has variance at most
   :math:`u_k`. Choose positive :math:`t` of order
   :math:`u_k^{-1/2}` so that :math:`t^2u_k\le1/4`
   and :math:`2th\le1` over the bounded width range.
   This is possible uniformly since :math:`u_k\ge\tau^2>0`.
   As :math:`\Re\varphi_T(t),\Re\varphi_R(t)\ge1-t^2u_k/2`,
   their product modulus stays bounded away from zero.
   From :math:`1-|\varphi_Z(ht)|^2=\mathbb E[1-\cos(th(Z-Z'))]`
   and bounded shape, the mean contrast is at least a
   constant times :math:`\eta\Delta^2 t^2`.
   Hoeffding's inequality gives
   :math:`O(u_k^2\Delta^{-4}\log(1/\delta))`
   blocks with both errors controlled. A block costs order
   :math:`c_0+d+ck`. With :math:`R=2,3` and
   :math:`\Delta^2\le\tau^2`, this cost is within constant
   factors of the binding term
   :math:`(d+ck+c_0/R)u_k^2/(R\Delta^4)`, which
   dominates the other terms of the fixed-batch cost.
   Select the integer :math:`k` minimizing that term.

At small reset caps the within-mode comparisons calibrate
each mode's noise separately using only its variance bound.
Two independent matched differences at each target site are
therefore unnecessary. With larger caps split-batch products
work directly, without the within-mode comparisons.

For residual offsets that depend on the measurement mode, see
:doc:`projected_mode_switch`.
