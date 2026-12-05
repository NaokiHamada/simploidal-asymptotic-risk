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
