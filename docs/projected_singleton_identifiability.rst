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
--------------------------------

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
