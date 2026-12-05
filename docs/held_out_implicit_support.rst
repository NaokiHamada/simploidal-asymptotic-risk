Held-out certificates for recovered implicit supports
=====================================================

A fitted product of implicit equations can describe its
supporting curves even when an occupied interval ends early.
To validate a candidate support, evaluate polynomial tests
on independent held-out sites. The tests below give a
one-sided bound on latent mass away from the recovered arcs,
and an optional Hausdorff certificate when mass margins are
available.

Let the latent law :math:`\mu` be supported in the unit
disk. Fix fitted graph arcs independently of the validation
sample. For :math:`i=1,\ldots,r` put

.. math::

   F_i(x)=n_i^\top x-p_i(d_i^\top x),\qquad
   C_i=\{s d_i+p_i(s)n_i:s\in I_i\},\qquad
   C=\bigcup_i C_i.

Each :math:`(d_i,n_i)` is an orthonormal frame,
:math:`I_i\subset[-1,1]` is a finite union of
closed intervals, and :math:`p_i` is a polynomial.
Let :math:`L` bound
:math:`(1+|p_i'(s)|^2)^{1/2}` on the unit interval
for all fitted curves. The validation law does
not have to lie on these graphs.

A low-order test for the supporting curves
------------------------------------------

First let :math:`Q=\prod_i F_i` and denote the
union of the full graphs by :math:`G`.
For every point :math:`x`, keeping
:math:`s=d_i^\top x` fixed gives a point on the
full graph at distance :math:`|F_i(x)|`.
Consequently

.. math::

   \Pr_\mu\{\operatorname{dist}(X,G)>\delta\}
       \le \delta^{-2r}\mathbb E_\mu Q(X)^2.

Only moments through twice the total degree of
:math:`Q` are needed. This can reveal missing
curves or systematic misfit away from the
supporting graphs. It gives no bound on how
far a point lies past an occupied endpoint on
one of the full graphs.

A polynomial test that also sees the occupied intervals
-------------------------------------------------------

For a compact set :math:`A` in an interval
:math:`[a,b]` and a margin :math:`h>0`, write
:math:`A^{h/2}` for its :math:`h/2` neighborhood.
For each input :math:`z\in[a,b]`, let
:math:`B_{A,h,k}(z)` be the probability that
:math:`a+(b-a)S/k` belongs to
:math:`A^{h/2}`, where
:math:`S\sim\operatorname{Bin}(k,(z-a)/(b-a))`.
It is a polynomial of degree at most :math:`k`
with values in :math:`[0,1]` on the interval.
For

.. math::

   k\ \ge\ \frac{2(b-a)^2}{h^2}\log(2/\eta),

Hoeffding's binomial tail bound gives
:math:`B_{A,h,k}\ge1-\eta` on :math:`A`
and :math:`B_{A,h,k}\le\eta` at distance
at least :math:`h` from :math:`A`. The first
claim bounds the probability of moving more
than :math:`h/2` away from :math:`z\in A`.
For the second claim every accepted grid
point must be at least :math:`h/2` from
the mean location.

.. prf:theorem:: A moment certificate for the occupied support
   :label: thm-held-out-implicit-support

   For vertical margin :math:`\delta>0` and parameter
   margin :math:`\varepsilon>0`, there is a
   computable polynomial :math:`H` with
   :math:`0\le H\le1` on the unit disk,
   :math:`H\le2\eta` on :math:`C` within that disk,
   and

   .. math::

      \Pr_\mu\{\operatorname{dist}(X,C)>\delta+L\varepsilon\}
          \le \frac{\mathbb E_\mu H(X)}{(1-\eta)^r}.

   Its degree is at most
   :math:`\sum_i(k_{v,i}\deg F_i+k_{s,i})`,
   with
   :math:`k_{v,i}=O(B_i^2\delta^{-2}\log(2/\eta))`
   and
   :math:`k_{s,i}=O(\varepsilon^{-2}\log(2/\eta))`
   rounded up to positive integers, where
   :math:`B_i>0` bounds :math:`|F_i|` on
   the disk. A confidence upper bound for
   the polynomial expectation on fresh
   sites therefore gives a confidence
   upper bound for the omitted mass at
   the stated distance.

.. prf:proof::

   Build the vertical indicator
   :math:`V_i=B_{\{0\},\,\delta,\,k_{v,i}}`
   on :math:`[-B_i,B_i]` and the parameter
   indicator :math:`J_i=B_{I_i,\,\varepsilon,\,k_{s,i}}`
   on :math:`[-1,1]`. Set

   .. math::

      H(x)=\prod_{i=1}^r
               (1-V_i(F_i(x))J_i(d_i^\top x)).

   Every factor is between zero and one
   on the disk. At a candidate point
   :math:`x\in C_i`, the corresponding
   product :math:`V_iJ_i` is at least
   :math:`(1-\eta)^2`, so :math:`H(x)\le2\eta`.
   If both :math:`|F_i(x)|<\delta` and
   :math:`\operatorname{dist}(d_i^\top x,I_i)<\varepsilon`,
   first move vertically onto the full
   graph at that parameter and then to
   the nearest occupied parameter.
   The distance is at most
   :math:`\delta+L\varepsilon` by the
   graph Lipschitz bound. Therefore a
   point farther from :math:`C` fails
   one of these two tests for every
   :math:`i`. At least one indicator
   in each product is at most
   :math:`\eta`, so
   :math:`H(x)\ge(1-\eta)^r`.
   Taking expectation proves the claim.
   Polynomial degree follows from
   the compositions and products.

If the support has a lower mass margin
:math:`\inf_{x\in\operatorname{supp}\mu}\mu(B(x,\rho))\ge w>0`,
an omitted-mass bound below :math:`w` at distance
:math:`\delta+L\varepsilon` implies
:math:`\sup_{x\in\operatorname{supp}\mu}\operatorname{dist}(x,C) \le\delta+L\varepsilon+\rho`.
Indeed any support point farther than that would place its
entire :math:`\rho`-ball outside the certified tube.

To check the reverse direction, choose a finite anchor cover
of :math:`C` with spacing at most :math:`h_0`. For each
anchor :math:`z` apply the binomial polynomial to
:math:`\|x-z\|^2` on a bounded interval containing its
values on the disk. Choose the target interval and margin
so the polynomial is at most :math:`\eta` outside
:math:`B(z,\rho_0)`. Its expectation minus
:math:`\eta` is a lower bound on
:math:`\mu(B(z,\rho_0))`. If all anchors have
positive certified mass, then
:math:`\sup_{z\in C}\operatorname{dist}(z,\operatorname{supp}\mu) \le h_0+\rho_0`. These statements certify
embedded support at finite resolution. Incidence
at arbitrarily small gaps still needs
the appropriate geometry margins.

Moment errors on the validation sample
--------------------------------------

A simultaneous error bound :math:`\beta` for all
raw latent moments used by a polynomial
:math:`P(x)=\sum_\alpha p_\alpha x^\alpha`
implies error at most
:math:`\beta\sum_\alpha |p_\alpha|` for
its expectation. The covariance-calibrated
moments of :doc:`wishart_repeat_deconvolution` or
the independent-repeat moments of
:doc:`independent_repeat_moments` can supply
such bounds, with the appropriate errors and
depths. Candidate coefficients can be treated
as fixed because the validation sites are
independent. One can also estimate the full
test polynomial directly as a scalar block
statistic. A wide uncertainty interval
yields an inconclusive validation result.
The required degree increases as the
validation margin shrinks, so the occupied
support test can cost more than the
low-order full-graph check.


Reducing the certificate degree with positive approximation
-----------------------------------------------------------

The binomial indicators make the construction elementary.
A positive trigonometric approximation improves their
degree dependence on the spatial margin while preserving
the range :math:`[0,1]` required by the certificate.

Map the input interval to
:math:`z=a+(b-a)(1+\cos\theta)/2` and take the even
periodic indicator of the enlarged set
:math:`A^{h/2}` in the angular coordinate. Convolve
it with the nonnegative normalized kernel

.. math::

   K_n(\theta)=
      \frac{1}{Z_n}
      \left(\frac{\sin(n\theta/2)}{\sin(\theta/2)}\right)^4,
   \qquad
   Z_n=2\pi\frac{2n^3+n}{3}.

The kernel has trigonometric degree :math:`2n-2`.
Its normalization follows by squaring the Fejér
trigonometric series with coefficients
:math:`n-|j|` for :math:`|j|<n` and taking the
constant term. Since
:math:`\sin(|\theta|/2)\ge|\theta|/\pi` on the
fundamental interval, its mass outside angular
distance :math:`g` is at most
:math:`\pi^3/(2n^3g^3)`. A margin
:math:`h` in the original variable provides
angular clearance of at least
:math:`g=h/(b-a)` by the Lipschitz bound on
the cosine map. Thus choosing
:math:`n\gtrsim (1+(b-a)/h)\eta^{-1/3}` gives
the same pointwise errors as the binomial bound.
Convolution is even, so it is a polynomial in
:math:`\cos\theta` and hence in the original
input.

For a smaller error with logarithmic degree
dependence on :math:`1/\eta`, first choose
:math:`n\asymp 1+(b-a)/h` large enough that the
error is at most one eighth. Compose the
result with the binomial majority polynomial
:math:`z\mapsto\Pr(\operatorname{Bin}(l,z)>l/2)`
for an odd :math:`l=O(\log(2/\eta))`.
The binomial tail bound maps inputs at most
one eighth to at most :math:`\eta` and inputs
at least seven eighths to at least
:math:`1-\eta`. Both operations preserve
the range :math:`[0,1]`. Consequently each
indicator in
:prf:ref:`thm-held-out-implicit-support`
can instead have degree of order

.. math::

   \bigl(1+(b-a)/h\bigr)\log(2/\eta).

The resulting moment bound retains the same
tube and probability guarantees. For example,
at fixed tolerance the vertical indicator
degree now scales linearly in :math:`B_i/\delta`
and the parameter indicator degree scales
linearly in :math:`1/\varepsilon`.


For an interval boundary bounded away from the two ends
of the input range, the linear dependence on inverse
margin is necessary for approximants bounded in
:math:`[0,1]` at fixed error below one half. The mean
value theorem forces derivative of order
:math:`1/h` somewhere between the boundary and the
outside test point, while Bernstein's polynomial
derivative inequality bounds that derivative in the
interior by a constant times the degree.

Replaying a missed endpoint
---------------------------

The script evaluates both bounded polynomial witnesses at
population level for one horizontal candidate arc
:math:`[-1/4,1/4]\times\{0\}`. A true mass of ten percent
is alternatively placed well past an endpoint on the same
line or away from the line. The declared tube radius is
0.45. This checks the witness bounds without introducing
measurement noise or estimating high-order moments.

.. code-block:: console

   python -m tools.risk_research.implicit_support_certificate_demo

.. list-table:: Population witnesses for a horizontal candidate arc
   :header-rows: 1

   * - Latent law
     - Full-curve moment
     - Omitted mass
     - Binomial bound
     - Jackson bound
   * - On the arc
     - 0
     - 0
     - 0.00222
     - 0.00172
   * - Past the endpoint
     - 0
     - 0.1
     - 0.10404
     - 0.10359
   * - Away from the line
     - 0.05625
     - 0.1
     - 0.10404
     - 0.10359

The direct Jackson construction uses degree 328 for this
fixture, compared with degree 1512 from the conservative
binomial construction. These are degrees of the test
polynomials. Estimating all corresponding moments from
noisy samples can require substantially more data than the
degree-two full-curve check.


A sharp low-order bound for a single occupied interval
------------------------------------------------------

When the uncertainty is about occupancy along one already
identified full graph, a different certificate can use
much lower degree. It uses the extremal growth of a
Chebyshev polynomial outside the candidate interval.

.. prf:theorem:: Maximum omitted mass with exact interval moments
   :label: thm-chebyshev-omitted-mass

   Let :math:`0<a<b\le1` and :math:`k\ge1`.
   Suppose a probability law :math:`\mu_0` is supported
   on :math:`[-a,a]` and :math:`\mu_1` has the same
   ordinary moments through order :math:`2k`.
   Then

   .. math::

      \mu_1\{|s|\ge b\}
         \le \frac{1}{T_k(b/a)^2},

   where :math:`T_k` is the Chebyshev polynomial of
   the first kind. Equality can hold with
   :math:`\mu_1` supported on
   :math:`[-a,a]\cup\{b\}`. Thus the bound is
   optimal uniformly over the matching moment
   sequence.

   If the absolute differences between the two
   moments are at most :math:`\beta_j`,
   replace the numerator one by
   :math:`1+\sum_{j=0}^{2k}|p_j|\beta_j`,
   where :math:`T_k(s/a)^2=\sum_jp_j s^j`.

.. prf:proof::

   The polynomial :math:`P(s)=T_k(s/a)^2` is
   nonnegative for all real :math:`s`, and
   at most one on :math:`[-a,a]`. On
   :math:`|s|\ge b` it is at least
   :math:`T_k(b/a)^2`, using the hyperbolic
   cosine expression for :math:`T_k` outside
   :math:`[-1,1]`. Matching moments give
   :math:`\mathbb E_{\mu_1}P\le1`, and
   approximate matching adds at most the
   stated coefficient-weighted moment error.

   To attain equality, use the Chebyshev
   extremal nodes
   :math:`x_j=a\cos(j\pi/(2k))` for
   :math:`0\le j\le2k`. Let :math:`\ell_j`
   be their Lagrange interpolation basis
   and put :math:`c_j=\ell_j(b)`. These
   coefficients represent evaluation at
   :math:`b` on polynomials of degree
   at most :math:`2k`. Their signs are
   :math:`(-1)^j`, since the numerators
   of :math:`\ell_j(b)` are positive
   and their denominators have exactly
   :math:`j` negative factors. Hence

   .. math::

      \sum_j c_j=1,\qquad
      \sum_j|c_j|=\sum_j(-1)^j c_j=T_{2k}(b/a).

   Let :math:`\rho=2/(1+T_{2k}(b/a))`.
   Place mass :math:`\rho c_j` at every
   positive coefficient node in
   :math:`\mu_0`. Place mass :math:`\rho`
   at :math:`b` and mass
   :math:`-\rho c_j` at every negative
   coefficient node in :math:`\mu_1`.
   Both have mass one by the displayed
   identities. Interpolation gives
   matching moments through degree
   :math:`2k` and the omitted mass is
   :math:`\rho`. The identity
   :math:`T_{2k}(z)=2T_k(z)^2-1`
   gives the claimed equality.

This theorem compares with every candidate law on the
interval, without needing a fitted density. Given a
confidence upper bound :math:`U` on the latent expectation
of :math:`T_k(s/a)^2` in a held-out sample, one may also use
:math:`U/T_k(b/a)^2` directly. On an affine
coordinate shifted to the middle of a single occupied
interval, the same argument applies. The growth of the
Chebyshev polynomial outside the interval gives degree
of order :math:`(b/a-1)^{-1/2}\log(1/\eta)`
to bound omitted mass by :math:`\eta` at exact
moment matching as :math:`b/a\downarrow1`.

The two-sided chart witness above handles arbitrary full-curve
error and multiple occupied intervals. The Chebyshev bound
addresses the univariate occupancy question once a full
graph or its parameter has already been isolated.

The same script replays the exact extremal moment match
with :math:`a=1/4`, :math:`b=1/2` and :math:`k=2`.
The matched law can omit mass :math:`1/49` at the outside
point with all moments through degree four unchanged.


Choosing certificate degree and repeat depth under Gaussian noise
-----------------------------------------------------------------

Higher-degree witnesses can be small on the candidate
interval while their deconvolved estimates are variable.
For one coordinate and known Gaussian reading variance
there is an explicit conditional second moment for a
polynomial witness.

Let :math:`P` be a polynomial of degree :math:`D` and
let :math:`\widehat P_\sigma` apply the inverse
Gaussian moment adjustment to :math:`P`. For one
reading :math:`Y=z+\sigma E` with
:math:`E\sim N(0,1)`,

.. math::

   \mathbb E[\widehat P_\sigma(Y)^2\mid z]
      =\sum_{\ell=0}^{D}
        \frac{\sigma^{2\ell}}{\ell!}
                    \bigl(P^{(\ell)}(z)\bigr)^2.

Indeed the Gaussian generating-function identity
gives the finite expansion

.. math::

   \widehat P_\sigma(z+\sigma E)
       =\sum_{\ell=0}^D
           \frac{\sigma^\ell}{\ell!}P^{(\ell)}(z)
                        \mathrm{He}_\ell(E).

Taking the square expectation and using orthogonality
gives the result. For a common depth :math:`m` use
:math:`\sigma/\sqrt m` in the formula. If the latent
domain is :math:`[-1,1]`, a distribution-uniform
second moment bound is

.. math::

   R_m(P)^2=\sup_{|z|\le1}
       \sum_{\ell=0}^{D}\frac{\sigma^{2\ell}}{m^\ell\ell!}
                    \bigl(P^{(\ell)}(z)\bigr)^2.

The sum of absolute coefficients of each derivative
bounds its supremum, giving a simple computable
upper envelope. Sharper interval bounds on the
derivatives can also be used.

If a witness :math:`P` is nonnegative throughout
the latent domain and at least one outside the
test region, its latent expectation bounds the
omitted mass. For :math:`n=\lfloor N/m\rfloor`
fresh sites, divide into :math:`q` independent
blocks, discarding fewer than :math:`q` sites
if necessary. The median of the unbiased
witness means plus
:math:`2R_m(P)/\sqrt{\lfloor n/q\rfloor}`
is a confidence upper bound, with failure
probability at most :math:`e^{-q/8}` by
Chebyshev and Hoeffding. Under the fitted
candidate law a useful design objective is its
expected polynomial value plus this conservative
error radius. Candidate degrees and repeat
depths can be compared using that objective
before the validation data are read.

Ignoring floors, the variance part of this
objective depends on :math:`mR_m(P)^2`.
For fixed :math:`z`, the zero-order term after
multiplication by :math:`m` grows linearly
and the first-order term is constant; higher
derivative terms decrease convexly as
:math:`m^{1-\ell}`. Taking a supremum preserves
convexity in the continuous depth. The choice
balances effective site count against noise
amplification in high derivatives.

For the normalized Chebyshev witness
:math:`P=T_k(z/a)^2/T_k(b/a)^2`, the variance
envelope also explains why arbitrarily raising
:math:`k` need not help at a fixed raw budget.
Its highest derivative alone contributes
:math:`(2k)!(\sigma^2/m)^{2k}p_{2k}^2`,
where :math:`p_{2k}` is the leading coefficient.
For fixed :math:`a,b,\sigma,m` with positive
noise, the factorial eventually dominates the
exponential change in this coefficient. This
cost is absent from exact population moment
matching and is charged by the validation
objective.


The detection scale at fixed Gaussian noise
-------------------------------------------

The exact moment match also gives a lower bound for data
with Gaussian measurement error. In this scalar experiment
both the interval and the omitted-mass margin are fixed,
and each site is measured once.

.. prf:theorem:: Sharp exponent scale for noisy omitted-mass testing
   :label: thm-gaussian-omitted-mass-testing

   Fix :math:`0<a<b\le1` and known :math:`\sigma>0`.
   Observe :math:`N` independent values of
   :math:`Z+\sigma E` with latent support in
   :math:`[-1,1]` and standard normal reading error.
   Test latent support in :math:`[-a,a]` against
   mass at least :math:`\rho_N` on :math:`|Z|\ge b`.
   For large :math:`N` the separation is governed by

   .. math::

      \exp\left(-\Theta\left(
           \frac{\log N}{\log\log N}\right)\right).

   More precisely, for some fixed positive
   :math:`c,C` a test with both errors at most
   one quarter exists when
   :math:`\rho_N\ge\exp(-c\log N/\log\log N)`.
   No test attains both error probabilities
   when :math:`\rho_N\le \exp(-C\log N/\log\log N)`.

.. prf:proof::

   For the upper bound use
   :math:`P=T_k(z/a)^2/T_k(b/a)^2`.
   The candidate law has expectation at
   most :math:`T_k(b/a)^{-2}` and an
   alternative has expectation at least
   :math:`\rho_N`. Put :math:`D=2k`.
   The coefficient norm of :math:`P`
   is bounded by :math:`C_a^D` for
   a constant depending on :math:`a`,
   by the Chebyshev recurrence and the
   denominator at least one. Hence the
   supremum of the absolute derivative
   of order :math:`\ell` on :math:`[-1,1]`
   is at most :math:`D^\ell C_a^D`.
   The preceding second-moment formula
   bounds the standard deviation of
   the unbiased deconvolved witness by

   .. math::

      C_a^D\sqrt{D+1}
                        \max\{1,(\sigma D)^D\}.

   Take :math:`k` to be a sufficiently
   small fixed multiple of
   :math:`\log N/\log\log N`. Then the
   mean of the unbiased witnesses has
   standard error at most order
   :math:`N^{-1/4}`. The null
   expectation decays exponentially
   in :math:`k`, with a rate depending
   on :math:`b/a`. Chebyshev's
   inequality, using the uniform
   standard-error bound, gives the
   claimed test by choosing
   :math:`c` sufficiently small.

   For the lower bound use the two
   exact matching laws constructed in
   :prf:ref:`thm-chebyshev-omitted-mass`
   and mix each with a common atom
   of mass one half at zero. Their
   convolved densities are
   :math:`p_0,p_1` with
   :math:`p_0\ge\phi_\sigma/2`,
   where :math:`\phi_\sigma` denotes
   the centered Gaussian density of
   variance :math:`\sigma^2`. The
   alternative retains half the
   sharp omitted mass. With
   :math:`\Delta_j` the :math:`j`-th
   latent moment difference,
   Gaussian orthogonality gives

   .. math::

      \chi^2(p_1,p_0)
        \le 2\int\frac{(p_1-p_0)^2}{\phi_\sigma}
        =2\sum_{j>2k}\frac{\Delta_j^2}{j!\sigma^{2j}}.

   The equality follows by expanding
   the shifted Gaussian likelihood
   ratio in the Hermite basis of
   :math:`\phi_\sigma`. The shift
   expansion converges in its
   :math:`L^2` space uniformly for
   bounded latent shifts, since the
   sum of squared coefficient norms
   for shift :math:`z` is
   :math:`e^{z^2/\sigma^2}`.
   The first :math:`2k+1` coefficients
   agree and :math:`|\Delta_j|\le2`.
   Thus the tail is at most order
   :math:`(C_\sigma/(2k))^{2k}`
   for large :math:`k`. A sufficiently
   large fixed multiple of
   :math:`\log N/\log\log N` for
   :math:`k` makes the product
   chi-square small, starting from the
   identity
   :math:`1+\chi^2(p_1^{\otimes N},p_0^{\otimes N}) =(1+\chi^2(p_1,p_0))^N`.
   The total variation is then
   smaller than one half. The
   omitted mass of that alternative
   is of order :math:`T_k(b/a)^{-2}`,
   giving the claimed lower
   exponent scale.

The fixed-noise test is slower than the parametric endpoint
rate proved under a finite polynomial chart model with
strict margins. The unstructured class permits
matched moments with a small omitted component and no lower
component mass.


The replay also searches degrees zero through 16 and repeat
depths one through 16 for a uniform candidate law on
:math:`[-0.4,0.4]` with outside test radius 0.65.
It uses 33 blocks and the coefficient-based second-moment
envelope. The constant witness gives the trivial unit bound.

.. list-table:: Selected witness and repeat depth in the replay
   :header-rows: 1

   * - Raw budget
     - Noise SD
     - Degree
     - Repeat depth
     - Design objective
   * - 4096
     - 0.05
     - 2
     - 1
     - 0.5535
   * - 4096
     - 1.20
     - 0
     - 1
     - 1.0000
   * - 65536
     - 0.25
     - 2
     - 1
     - 0.2454
   * - 65536
     - 1.20
     - 2
     - 2
     - 0.4595
   * - 1048576
     - 0.05
     - 4
     - 1
     - 0.1389

These are values of a conservative design criterion, computed
before observing the validation sample.
