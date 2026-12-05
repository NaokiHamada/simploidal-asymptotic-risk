Latent moments from products of independent repeats
===================================================

For centered independent reading errors of arbitrary shape,
a product of distinct repeats has expectation equal to the
corresponding latent monomial. The resulting moments require
only a second moment of the reading errors for finite
variance, even when estimating a high-order latent moment.
This gives a calibration-free alternative when the repeat
cap can accommodate the moment degree.

At a site with latent vector :math:`X`, let the readings be
:math:`Y_j=X+\epsilon_j` for :math:`1\le j\le m`, with
conditionally independent, centered errors of common
covariance :math:`\Sigma`. Site latents and reading errors
are independent across sites. For a direction :math:`a` and
integer :math:`q\le m` define the symmetric product

.. math::

   U_q(a)=\binom m q^{-1}
              \sum_{\substack{S\subset\{1,\ldots,m\}\\|S|=q}}
              \prod_{j\in S} (a^\top Y_j).

This is a U-statistic with a product kernel in the sense of
`Hoeffding`_. The product form gives its entire conditional
covariance directly.

.. _Hoeffding: https://doi.org/10.1214/aoms/1177730196

.. prf:theorem:: Exact repeat-product moments and covariance
   :label: thm-independent-repeat-moments

   The conditional expectation of :math:`U_q(a)` is
   :math:`(a^\top X)^q`. For directions :math:`a,b`
   and degrees :math:`q,p\le m`, its conditional
   covariance with :math:`U_p(b)` is

   .. math::

      \sum_{k=1}^{\min(q,p)}
       \frac{\binom qk\binom pk}{\binom mk}
       (a^\top X)^{q-k}(b^\top X)^{p-k}
       (a^\top\Sigma b)^k.

   For any multi-index :math:`\alpha` of total degree
   :math:`q\le m`, an unbiased estimator of
   :math:`X^\alpha` conditional on :math:`X` is
   the coefficient of :math:`t^\alpha` in

   .. math::

      \prod_{j=1}^m(1+t^\top Y_j)

   divided by :math:`\binom m q\binom q\alpha`.
   These mixed moment estimates have finite variance
   if :math:`X` has finite moments through degree
   :math:`2q` and the reading error has finite covariance.

.. prf:proof::

   Conditional on :math:`X`, expand the product
   by choosing either the latent coordinate
   :math:`a^\top X` or the error coordinate
   :math:`a^\top\epsilon_j` in each factor.
   A fixed subset of :math:`k` error indices
   occurs in exactly :math:`\binom{m-k}{q-k}`
   of the degree-:math:`q` subsets. Thus

   .. math::

      U_q(a)=\sum_{k=0}^q
          \binom qk(a^\top X)^{q-k}
          \binom mk^{-1}\sum_{|S|=k}\prod_{j\in S}a^\top\epsilon_j.

   The zero-order term is the conditional
   mean. For the covariance, products with
   different error-index subsets are
   orthogonal by centering and independence.
   An identical subset of size :math:`k`
   contributes :math:`(a^\top\Sigma b)^k`.
   Summing equal subsets gives the formula.

   The degree-:math:`q` part of the displayed
   generating polynomial is
   :math:`\binom m q U_q(t)`. Its conditional
   expectation is
   :math:`\binom m q(t^\top X)^q` including the
   multinomial coefficients. Every term of
   the estimator itself uses each reading
   at most once. In a product of two
   estimators each reading occurs at most
   twice, so the assumed second moments
   suffice after averaging over the latents.

The directional version is computed in :math:`O(mq)`
operations by maintaining coefficients through order :math:`q`
of the univariate product :math:`\prod_j(1+z a^\top Y_j)`.
After each factor, update the coefficients in descending degree
so every reading enters at most once. The multivariate version
uses the same truncated polynomial multiplication.

Finite-budget estimation of a single directional moment
-------------------------------------------------------

Write :math:`Z=a^\top X` and
:math:`\sigma^2=a^\top\Sigma a`. Across independent
sites the common-depth estimator of :math:`\mathbb E Z^q`
is the average of their :math:`U_q(a)` values. The
single-site variance is

.. math::

   v_q(m)=\operatorname{Var}(Z^q)+
       \sum_{k=1}^q
       \frac{\binom qk^2}{\binom mk}
           \mathbb E[Z^{2(q-k)}]\sigma^{2k}.

For common depth dividing a raw budget :math:`N`, the
squared error is :math:`m v_q(m)/N`. As a function of
real :math:`m\ge q` with :math:`q\ge2`, the cost
:math:`m v_q(m)` is convex. The first term is linear
in :math:`m`, the :math:`k=1` term is constant, and for
each :math:`k\ge2` the factor depending on :math:`m` is

.. math::

   \frac{m}{\binom mk}
     =\frac{k!}{(m-1)\cdots(m-k+1)}.

This expression is decreasing and strictly convex on
:math:`m>k-1`: its logarithm has negative first
derivative and positive second derivative. When the
positive variance terms make the optimum interior,
the derivative equation gives a continuous depth
and the neighboring feasible depths give the integer
minimum at equal divisible budgets. If the depth
does not divide :math:`N`, use the actual
:math:`\lfloor N/m\rfloor` sites to compute the error.

For independently weighted sites at predetermined depths
with positive variances, inverse-variance weighting has
exact squared error :math:`1/\sum_i v_q(m_i)^{-1}`. This
makes choosing a mixed schedule an integer information
allocation. At any budget that can buy a site of the
most efficient depth, repeating that common depth
attains a factor two of the best mixed schedule:
its information per raw reading is maximal, and
rounding down uses at least half the budget.
Here the admissible depths range from :math:`q`
to :math:`\min(M,N)`.

In particular, at degree two the common-depth cost
coincides with the Gaussian pooled-residual formula
in :doc:`wishart_repeat_deconvolution`. This equality
holds at the estimator level: the within-site
split-product average is the squared site mean
minus the unbiased within-site variance divided
by :math:`m`. Equal-depth averaging pools those
variance estimates with identical degrees of freedom.
The covariance computation above shows that this
same second-moment allocation formula holds for
independent non-Gaussian reading errors.


Optimality within the unbiased site-estimation class
----------------------------------------------------

For iid errors within a site, the repeat product is
minimum-variance among site estimators required to be unbiased
for every law of the readings with finite second moment.
This includes any linear combination of its mixed-moment
coefficients. The restriction is conditional unbiasedness
for arbitrary latent value and arbitrary centered error law,
using only that site's readings.

To see uniqueness among symmetric unbiased estimators, take
the difference between two and evaluate its expectation under
every finitely supported law on an arbitrary finite set.
That expectation is a homogeneous polynomial of degree
:math:§m§ in the support probabilities, vanishing on the
probability simplex. Homogeneity gives zero on the whole
positive orthant, so each coefficient is zero. By symmetry,
each coefficient is a positive multinomial factor times the
difference evaluated on the corresponding multiset. Since
the finite set was arbitrary the estimators agree everywhere.
Symmetrizing by averaging over all permutations preserves
unbiasedness and cannot increase variance, proving the
claim. The result concerns estimation from one site; a shared
parametric noise model can permit pooling across sites.

Exact cross-moment replay
-------------------------

The following fixture enumerates all outcomes of four iid
two-dimensional errors with correlated coordinates. It
checks the predicted conditional covariance between
a cubic moment in one coordinate and a quadratic moment
in the other.

.. testcode::

   from fractions import Fraction as F
   from itertools import combinations, product
   from math import comb, prod

   errors = [(w, w + v) for w, v in product((-1, 1), repeat=2)]
   x, y, m = F(1, 2), F(-1, 3), 4
   joint = F(0)
   for rows in product(errors, repeat=m):
       xs = [x + row[0] for row in rows]
       ys = [y + row[1] for row in rows]
       cubic = sum(prod(repeats) for repeats in combinations(xs, 3)) / comb(m, 3)
       quadratic = sum(prod(repeats) for repeats in combinations(ys, 2)) / comb(m, 2)
       joint += cubic * quadratic / len(errors)**m

   observed = joint - x**3 * y**2
   expected = sum(
       F(comb(3, k) * comb(2, k), comb(m, k)) * x**(3-k) * y**(2-k)
       for k in (1, 2)
   )
   assert observed == expected == F(1, 8)


Recovering higher degrees with fewer repeats
--------------------------------------------

When fewer than :math:`q` repeats are available, mixed
cumulants recover the same degree-:math:`q` latent moment,
at the expense of a higher moment assumption on the reading
errors. This gives an interpolation between two repeats with
higher error moments and the distinct-repeat products above.

.. prf:theorem:: A repeat-depth and error-moment tradeoff
   :label: thm-repeat-depth-cumulant-tradeoff

   Suppose :math:`m\ge2` readings are available at all
   sites used for a specified moment. In this theorem the
   errors are independent across readings and jointly
   independent of the latent vector. Put
   :math:`s=\lceil q/m\rceil`. For degree :math:`q\ge2`,
   the joint moments of the readings with total
   order at most :math:`q` and individual reading
   order at most :math:`s` determine all latent
   moments through degree :math:`q`, for arbitrary
   centered reading-error laws satisfying that independence. If the
   latent vector has finite moments through order
   :math:`2q` and each reading error has finite
   moments through order :math:`2s`, unbiased
   estimates of those latent moments can be formed
   from independent sites. For fixed :math:`q,m`
   the estimates have variance of order
   :math:`1/n` at :math:`n` such sites, with
   constants depending on the indicated moments.

   Conversely, joint moment orders at most
   :math:`s` per reading cannot identify an
   arbitrary latent moment of order
   :math:`q>ms`, even in one dimension and
   with a fixed known reading-error law.

.. prf:proof::

   Fix a directional projection, or any
   multiset of output coordinates for a
   mixed moment. A joint cumulant of order
   :math:`k\ge2` is multilinear and vanishes
   whenever its arguments can be split
   into two independent nonempty groups.
   Assign its :math:`k` scalar arguments
   to at least two different readings,
   with at most :math:`s` assignments to
   any one reading. This is possible
   for all :math:`2\le k\le q` because
   :math:`ms\ge q`. Expand each argument
   as latent coordinate plus reading
   error coordinate. Terms containing
   both latent and error arguments
   split into independent groups, and
   terms containing only errors also
   split because at least two readings
   occur. Only the cumulant of the
   latent arguments survives. The
   first cumulant is the mean and
   follows from error centering.

   This cumulant calculation needs no
   moment generating function. In the
   usual set-partition identity for
   joint cumulants, each term is a
   product of ordinary joint moments
   of disjoint argument blocks, and
   every block inherits the bound
   :math:`s` on the order from any
   one reading. If reading errors
   do not have moments of total
   order :math:`k`, the calculation
   can equivalently use formal series
   truncated to degree one in each
   argument variable. All required
   multilinear coefficients exist
   because no reading occurs more
   than :math:`s` times. Independence
   gives multiplication of these
   finite formal moment series, and
   taking the formal logarithm gives
   the same cumulant splitting
   identity. The moment-cumulant
   partition identity recovers the
   requested latent mixed moments.

   Every joint monomial used in this
   polynomial construction has finite
   second moment. Indeed, conditional
   on the latent vector, independence
   across readings permits its squared
   expectation to be bounded by a
   polynomial of latent norm of degree
   at most :math:`2q` using only error
   moments through :math:`2s`.
   To estimate a product of observable
   moments in the cumulant-to-moment
   formula without bias, average
   the corresponding product
   over distinct site indices.
   This is a fixed-order
   U-statistic on independent sites
   with square-integrable kernel, since
   each factor has a finite second
   moment. Pairs of summands on
   disjoint site sets are independent,
   and pairs with common sites form
   an :math:`O(1/n)` fraction of all
   ordered pairs at fixed kernel
   degree. Their covariances are
   bounded by Cauchy--Schwarz, giving
   the asserted variance bound.
   Summing the finitely many product
   estimators preserves that order.

   Finally, any such joint moment
   with per-reading degree at most
   :math:`s` is, conditional on the
   scalar latent value, a polynomial
   of degree at most :math:`ms`.
   Choose two bounded latent
   distributions with identical
   ordinary moments through
   :math:`ms` and a differing
   moment at degree :math:`q`.
   For example choose :math:`q+1`
   distinct points in a compact
   interval and a signed perturbation
   in the kernel of their lower
   Vandermonde rows that changes the
   degree-:math:`q` row. Such a
   perturbation exists by independence
   of the first :math:`q+1` rows.
   Add and subtract a small
   multiple of the perturbation
   to strictly positive base masses.
   The two latent laws give identical
   joint moments of the allowed
   orders when paired with the same
   reading-error law.

For identification, conditional independence also suffices if
every error's conditional moments through order :math:`s` are
constant in the latent vector. The relevant observed moments
then agree with those of an independent-error model. For the
variance bound under this extension use a uniform conditional
bound on error moments through order :math:`2s`. Conditional
centering and constant covariance alone do not establish the
higher-order identity. In the replay, take a Rademacher latent
:math:`Z` and errors :math:`Z E_j` with independent
:math:`E_j=-1` with probability two thirds and :math:`E_j=2`
otherwise. The mixed-cumulant sixth-moment calculation
returns minus three although the latent sixth moment is one.

For example, the degree-eight implicit quadratic-arc
experiment can use eight repeats and only error covariance,
four repeats and finite error fourth moments, or two
repeats and finite error eighth moments. The cost constants
of the cumulant estimator depend on those moments. The
tradeoff describes identification from polynomial moments
and does not rule out methods based on other summaries.


Replaying calibration and repeat allocation
-------------------------------------------

The replay compares the exact Wishart correction and direct
covariance substitution at mixed depths of one, two and three.
It then uses independent Rademacher reading noise to check the
fourth-moment variance and common-depth allocation.

.. code-block:: console

   python -m tools.risk_research.repeat_moment_calibration_demo

In the anisotropic Gaussian example the latent mixed fourth
moment is 0.0576. Over 262,144 independent datasets the corrected
estimate averages 0.05163 with Monte Carlo standard error 0.00611.
Direct covariance substitution averages 0.71592 with standard error
0.00688 and has theoretical expectation 0.72454.

.. list-table:: Fourth-moment error under independent non-Gaussian noise
   :header-rows: 1

   * - Repeat depth
     - Sites
     - Exact squared error
     - Empirical squared error
   * - 4
     - 1024
     - 0.004578
     - 0.004707
   * - 8
     - 512
     - 0.002138
     - 0.001913
   * - 12
     - 341
     - 0.001987
     - 0.002121
   * - 32
     - 128
     - 0.002590
     - 0.002537

The raw budget is 4,096 readings and there are 512 simulated
datasets per depth. The exact calculation over depths four
through 64 selects 12. Empirical error can order nearby
depths differently at this trial count. Both experiments
are generated from seed 4780291.


A two-repeat fourth-moment example
----------------------------------

If the readings are centered by a supplied population mean
or by independent site-pair differences, let :math:`Y_1,Y_2`
denote two scalar readings with independent centered errors.
The corresponding centered latent fourth moment is

.. math::

   \mathbb E Z^4
      =\mathbb E[Y_1^2Y_2^2]
       -\mathbb E[Y_1^2]\mathbb E[Y_2^2]
       +\bigl(\mathbb E[Y_1Y_2]\bigr)^2.

To see this, condition on :math:`Z` in the first term.
It equals :math:`\mathbb E Z^4+\lambda(\sigma_1^2+\sigma_2^2) +\sigma_1^2\sigma_2^2`, where
:math:`\lambda=\mathbb E Z^2`. The marginal product cancels
the error terms and subtracts :math:`\lambda^2`.
The cross-moment squared restores that term.
For the unbiased finite-site version, replace each product of
expectations by the average of its product over distinct,
ordered site pairs. For example, with
:math:`A_i=Y_{i1}^2` and :math:`B_i=Y_{i2}^2`,
their independent-site product average can be computed as

.. math::

   \frac{(\sum_i A_i)(\sum_i B_i)-\sum_i A_i B_i}{n(n-1)}.

The displayed identity remains valid for unequal reading
variances. If site-pair subtraction is used for an unknown
population center, the recovered fourth moment is that
of the differenced latent response. To recover the original
central fourth moment from
:math:`Z'=(Z_1-Z_2)/\sqrt2`, use
:math:`\mathbb E[(Z')^4]=(\mathbb E Z^4+3\lambda^2)/2`
for iid centered latents. The square of the latent variance
can itself be estimated by an independent-site cross product.
