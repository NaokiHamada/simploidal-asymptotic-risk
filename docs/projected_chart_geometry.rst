Recovering curved charts from projected moments
================================================

A point cloud can contain curved components even when its tangential
projection has interval support. Consider disjoint intervals
:math:`I_i=[a_i,b_i]\subset[-1,1]` in a specified projection
direction. Let the latent projected coordinate :math:`X` have
a positive piecewise polynomial density :math:`f_i` of degree
at most :math:`d` on each interval, and let the transverse
mean on that component be a polynomial :math:`p_i(X)` of degree
at most :math:`D`. The chart labels and intrinsic coordinates
are unobserved. Measurements are
:math:`U=X+\sigma Z` and :math:`V=p_i(X)+E`, where
:math:`Z` is standard Gaussian independent of :math:`X`,
the scale :math:`\sigma>0` is known, and :math:`E` is centered finite-variance
noise independent of :math:`(X,Z)`.
The projection is an input to this model.

.. prf:theorem:: Population identification of separated polynomial graph charts
   :label: thm-projected-chart-moments

   The projected marginal population moments needed in
   :prf:ref:`thm-passive-piecewise-polynomial-endpoints`
   determine the intervals. If there are :math:`r` intervals,
   the first :math:`r(d+1)` deconvolved marginal moments and
   the first :math:`r(d+D+1)` deconvolved mixed moments
   determine the density and every chart polynomial. The
   mixed moment of order :math:`k` here is
   :math:`\mathbb E[\sigma^k\mathrm{He}_k(U/\sigma)V]`,
   starting at order zero.

.. prf:proof::

   The projection has the previously treated piecewise polynomial
   density plus known Gaussian measurement noise, so its marginal
   moments determine the interval endpoints. To recover
   coefficients on those intervals, fix an integer :math:`q\geq0`
   and write :math:`s=r(q+1)`. The space of functions that
   are polynomial of degree at most :math:`q` on each
   interval and zero elsewhere has dimension :math:`s`.
   The map taking their ordinary Lebesgue moments
   of orders zero through :math:`s-1` is injective.
   Indeed a nonzero such function has at most
   :math:`rq+(r-1)=s-1` sign changes after ignoring its
   zero intervals and isolated zeros. A change across
   distinct nonzero intervals can be marked in the
   intervening gap. A polynomial with simple zeros at
   just these sign changes, and with a suitable leading
   sign, has product with the function nonnegative
   almost everywhere and strictly positive on a set of
   positive measure. Thus it cannot integrate to zero,
   contradicting vanishing moments through degree
   :math:`s-1`. This proves invertibility.

   Gaussian deconvolution gives
   :math:`\mathbb E[\sigma^k\mathrm{He}_k(U/\sigma)\mid X]=X^k`.
   For the mixed moments, conditional independence
   gives the Lebesgue moments of the function
   :math:`g_i(x)=f_i(x)p_i(x)` on interval :math:`i`,
   because :math:`E` has zero mean. Invert the two linear
   moment maps with degrees :math:`d` and :math:`d+D`
   for the density and :math:`g`, respectively. On a
   nontrivial subinterval where :math:`f_i>0`
   the quotient :math:`g_i/f_i` equals :math:`p_i`.
   A polynomial is determined by its values on any such
   subinterval, which proves chart identification.

Endpoint error in the coefficient solve
---------------------------------------

For degree :math:`q`, let :math:`L_q` denote the
square matrix of the moment map just used, in the local
monomial basis :math:`1,x,\ldots,x^q` on each interval.
Each column integrates these monomials against the global
moment tests over the corresponding interval. Let
:math:`s_q=r(q+1)` and let :math:`\lambda_q>0` be the
smallest singular value of this known-interval matrix.

.. prf:proposition:: Stability with estimated projection endpoints
   :label: prop-projected-chart-coefficient-stability

   Suppose ordered estimated endpoints are within
   :math:`\varepsilon` of the true endpoints and remain
   in :math:`[-1,1]`, with the same association into
   disjoint intervals. Suppose the corresponding estimated
   moments are within :math:`\beta` coordinatewise.
   If :math:`2s_q\varepsilon\leq\lambda_q/2` then the
   coefficient solve using the estimated intervals is
   invertible, and its error for a true coefficient vector
   :math:`c` is bounded by

   .. math::

      \|\hat c-c\|_2
       \leq \frac{2}{\lambda_q}
          \left(\sqrt{s_q}\,\beta
                    +2s_q\varepsilon\|c\|_2\right).

.. prf:proof::

   The endpoints move each matrix integration bound by
   at most :math:`\varepsilon`. The monomial
   integrand has absolute value at most one on
   :math:`[-1,1]`. Thus every matrix entry changes
   by at most :math:`2\varepsilon`, and its operator
   norm changes by at most :math:`2s_q\varepsilon`.
   The inverse norm of the estimated matrix is then
   at most :math:`2/\lambda_q`. Subtracting the two
   linear systems yields the bound.

With a fresh estimating sample, the projected and mixed moment
statistics have bounded variance when the chart values and the
transverse noise variance are bounded, because the projected latent
coordinate lies in a compact interval. Thus a simultaneous
coordinatewise accuracy :math:`\beta` can be obtained by
median-of-means at the cost of order
:math:`(1+C/\beta^2)\log(s_q/\delta)` rows for a computable
moment variance bound :math:`C`.
On a subinterval with density uniformly above a prescribed
positive level, the two polynomial coefficient bounds control the
quotient :math:`\hat g/\hat f` once the density error is below
half that level. This separates uncertainty in the projected
support from uncertainty in the estimated chart.

Several graph charts on the same projected interval
----------------------------------------------------

Separating the projected intervals is one way to find the
charts. A different population model allows whole intervals
to overlap. Let all :math:`m\leq M` charts be graphs of pairwise
distinct polynomials :math:`p_i` of degree at most :math:`D`
on the same known interval :math:`I`. Let their sampling
densities :math:`f_i` be nonzero nonnegative polynomials of
degree at most :math:`d` there, with their integrals summing
to one. Chart labels remain unobserved. Let both coordinate
measurement noises be independent Gaussian errors with known
variances, also independent of the latent point.

.. prf:proposition:: Population recovery of the polynomial sheets
   :label: prop-projected-overlapping-charts

   All chart polynomials are determined up to permutation by
   the deconvolved mixed population moments
   :math:`\mathbb E[X^j Y^k]` for
   :math:`0\leq k\leq2M-1` and :math:`0\leq j\leq d+kD`,
   where :math:`Y` denotes the latent transverse coordinate.

.. prf:proof::

   Products of the one-dimensional Gaussian deconvolution
   polynomials recover these moments from the noisy
   coordinates by independence conditional on the latent
   point. For each transverse order :math:`k` define

   .. math::

      g_k(x)=\sum_{i=1}^m f_i(x)p_i(x)^k.

   The observed mixed moments are the ordinary Lebesgue
   moments of :math:`g_k` on :math:`I`.
   As :math:`g_k` has degree at most :math:`d+kD`,
   the one-interval moment map from
   :prf:ref:`thm-projected-chart-moments` recovers it.

   At an intrinsic coordinate :math:`x`, the Hankel
   matrix of :math:`g_0(x),\ldots,g_{2M-2}(x)` is the
   moment matrix of a nonnegative finite measure with
   atoms :math:`p_i(x)` and weights :math:`f_i(x)`.
   Its rank equals :math:`m` when every density is
   positive and all chart values differ. The exceptional
   coordinates are finite: the densities and pairwise
   polynomial differences are nonzero polynomials.
   Thus the maximum rank over :math:`I` is :math:`m`.
   At each rank-full coordinate, the leading
   Hankel system from
   :prf:ref:`thm-passive-unknown-width-rank` recovers
   the monic polynomial in :math:`y` whose roots
   are the :math:`m` chart values. This uses
   :math:`g_k(x)` through order :math:`2m-1`.

   Globally this monic polynomial is
   :math:`B(x,y)=\prod_{i=1}^m(y-p_i(x))`.
   Each coefficient of :math:`y^{m-j}` is a polynomial
   in :math:`x` of degree at most :math:`jD`, so values
   at :math:`mD+1` distinct rank-full coordinates
   determine all coefficients by interpolation.
   Factoring in :math:`\mathbb R[x,y]` recovers the
   multiset of graph polynomials.

Incidence at a crossing is a separate target. For example,
two labeled sheets :math:`y=x` and :math:`y=-x` with
the same positive sampling density give the same law of
embedded observations whether the two preimages of the
origin are identified or carry separate chart labels.
Identification changes the connectedness of the abstract
domain. The shared image and its sampling law are unchanged,
so data in this observation model leave that incidence
decision ambiguous.

Stable ordinate recovery at separated coordinates
--------------------------------------------------

For the shared-projection model, fix a coordinate :math:`x`
at which all :math:`f_i(x)\geq w_0>0`, all ordinate values
lie in :math:`[-1,1]`, and all pairwise ordinate distances
are at least :math:`\Delta\in(0,2]`. The ordinates may
always be rescaled when an upper bound is available.

.. prf:proposition:: A Hankel pencil bound for the local sheet values
   :label: prop-projected-sheet-stability

   Put :math:`\gamma=(w_0/M)(\Delta/2)^{2(M-1)}`.
   If every estimated :math:`g_k(x)`, for
   :math:`0\leq k\leq2M-1`, has error at most
   :math:`\beta\leq\gamma/(4M)`, the number :math:`m`
   of sheets is recovered by the Hankel eigenvalue threshold
   :math:`\gamma/2`. Sorted generalized eigenvalues of
   the leading shifted and unshifted estimated moment
   matrices of size :math:`m` recover the sorted
   ordinates with maximum error at most

   .. math::

      \frac{2M\beta}{\gamma-M\beta}.

.. prf:proof::

   The rank and gap bound follows from the positive
   Vandermonde argument of
   :prf:ref:`prop-passive-deconvolved-moment-rank`.
   The weights here are density evaluations and need not
   sum to one for that argument. The Hankel perturbation has
   operator norm at most :math:`M\beta`, proving the rank
   certificate and positive definiteness of the estimated
   leading unshifted block.

   For the exact leading blocks :math:`H,G`, with
   :math:`G` the block shifted by one transverse moment,
   the quotient :math:`v^\top Gv/(v^\top Hv)` is a
   weighted average of the ordinates and belongs to
   :math:`[-1,1]` for all nonzero :math:`v`.
   Both estimated blocks have operator error at most
   :math:`M\beta`, while
   :math:`v^\top \hat H v\geq(\gamma-M\beta)\|v\|^2`.
   Subtracting the quotients therefore bounds their
   absolute difference by the displayed amount,
   uniformly in :math:`v`. The generalized min-max
   principle transfers this bound to the ordered
   eigenvalues. The exact generalized eigenvalues are
   the ordinates by simultaneous congruence of the
   two exact blocks to their weight and
   weight-times-ordinate diagonal matrices.

The estimate is local to coordinates where the densities and
ordinate gaps meet the specified margins. The guarantee therefore
describes the resolution of the recovered sheets independently
of the unknown abstract incidence at a crossing.

An estimated projection direction
---------------------------------

A small rotation can be treated as a controlled model error
in the deconvolved moment method. Suppose the latent support
of the separated-interval model lies in the Euclidean ball
of radius :math:`R` about the chosen origin. Assume each
polynomial graph has slope bounded in magnitude by
:math:`L` on its true projected interval. Use independent
isotropic Gaussian measurement noise with known coordinate
variance, so that a rotated measurement has the same noise
law conditional on the rotation. The rotation is supplied
by an independent pilot.

.. prf:proposition:: Deterministic projection tolerances
   :label: prop-projected-chart-rotation-stability

   Let :math:`\alpha` be the angular error and put
   :math:`u=2R|\sin(\alpha/2)|`, the maximum
   displacement of a latent point under the rotation.
   If :math:`\cos\alpha-|\sin\alpha|L>0`, every chart
   remains a graph in the rotated coordinates. If the
   true projected intervals have gaps larger than
   :math:`2u`, the rotated projections remain disjoint.
   For rotated latent coordinates :math:`X',Y'`, the
   deterministic marginal moment errors for :math:`k\geq1`
   and mixed moment errors for :math:`k\geq0` satisfy

   .. math::

      |\mathbb E[(X')^k]-\mathbb E[X^k]|
            \leq kR^{k-1}u,
      \qquad
      |\mathbb E[(X')^kY']-\mathbb E[X^k Y]|
            \leq (k+1)R^k u.

.. prf:proof::

   The rotated projected coordinate along a chart is
   :math:`\cos\alpha\,x+\sin\alpha\,p_i(x)`. Its
   derivative is bounded below by the stated positive
   quantity, so it is strictly increasing and its image
   endpoints are the rotations of the original endpoints.
   Each input or output coordinate changes by at most
   :math:`u`, since the Euclidean norm of a two-dimensional
   rotation minus the identity is :math:`2|\sin(\alpha/2)|`.
   This gives the gap claim. Both original and rotated
   coordinates have magnitude at most :math:`R`, since
   rotations preserve the Euclidean norm. The identity
   for the difference of powers gives the marginal bound
   pointwise. For the product, add and subtract
   :math:`(X')^kY`; the parts are bounded by
   :math:`R^k u` and :math:`kR^k u`.
   Taking expectations proves both inequalities.

These tolerances can be added to the coordinatewise estimation
errors in the earlier endpoint and chart coefficient certificates.
For example, when using derivative moments of degree
:math:`d+1`, multiply the marginal moment tolerance by the
corresponding falling factorial before comparing with the
signed-moment error bound. The fitted projection is usable
for that certificate if its deterministic contribution and
the fresh sample error fit within the same tolerance.

A projection direction can be estimated independently when it
is defined as the leading eigenvector of the population covariance.
Suppose that covariance has eigengap at least :math:`\kappa>0`.
Use a pilot of independent scaled pair differences and estimate
each covariance entry by median-of-means. The fourth moments of
the pair differences are of order :math:`(R+\sigma)^4`.
By estimating the four entries and using the Frobenius norm, order

.. math::

   \left(1+\frac{(R+\sigma)^4}{\kappa^2 a^2}\right)\log(1/\delta)

pilot rows suffice for covariance operator error at most
:math:`\kappa a/2` with probability :math:`1-\delta`, for
:math:`0<a\leq1/2`. If :math:`\hat v` is the estimated
leading eigenvector and :math:`w` the exact perpendicular
eigenvector of eigenvalue :math:`\lambda_2`, then

.. math::

   |\langle w,\hat v\rangle|
     \leq \frac{\|\hat C-C\|}{\hat\lambda_1-\lambda_2}
     \leq \frac{\|\hat C-C\|}{\kappa-\|\hat C-C\|}
     \leq a.

The first bound is the estimated eigenvector equation projected
onto :math:`w`, and the second is eigenvalue perturbation.
Choose the axes with consistent signs and use this angle in
:prf:ref:`prop-projected-chart-rotation-stability`.
The model requires the stated graph and gap conditions in the
population leading projection.

Using the covariance of projected moment estimates
---------------------------------------------------

A moment vector computed from the same cloud points has correlated
entries. Suppose the projection intervals and their sampling
densities are known, and the graph coefficients of interest are
stacked in :math:`c`. For transverse degree :math:`D`, the
mean vector of the deconvolved mixed moment statistics is
:math:`Tc`, with

.. math::

   T_{k,(i,j)}=\int_{I_i} x^{k+j} f_i(x)\,dx,
                         \qquad 0\leq j\leq D.

The first :math:`r(D+1)` rows are invertible by the
sign-change proof of :prf:ref:`thm-projected-chart-moments`,
since multiplication by the positive density preserves signs.
Additional moment rows give an overdetermined system. Write
:math:`\Sigma_m` for the covariance of the complete moment
vector contributed by one observation, and suppose it is
positive definite.

.. prf:proposition:: Optimal linear fitting from projected moments
   :label: prop-projected-moment-gls

   Let :math:`\bar m` average the moment vectors of
   :math:`n` independent observations. When
   :math:`\Sigma_m` is known, the linear unbiased
   estimator of minimum covariance uses

   .. math::

      A_*=(T^\top\Sigma_m^{-1}T)^{-1}T^\top\Sigma_m^{-1},
      \qquad \hat c=A_*\bar m.

   Its covariance is :math:`(T^\top\Sigma_m^{-1}T)^{-1}/n`.
   The corresponding integrated geometry risk is the trace of
   this covariance times the evaluation Gram of the chart basis.

   Suppose an independent pilot supplies a covariance estimate
   :math:`\widehat\Sigma_m` with

   .. math::

      (1-\eta)\Sigma_m\preceq\widehat\Sigma_m
         \preceq(1+\eta)\Sigma_m,
      \qquad 0\leq\eta<1.

   Conditional on that pilot, the estimator obtained by
   replacing :math:`\Sigma_m` with :math:`\widehat\Sigma_m`
   in :math:`A_*` has covariance bounded above by
   :math:`(1+\eta)/(1-\eta)` times the oracle covariance.

.. prf:proof::

   Every linear unbiased estimator has matrix :math:`A`
   with :math:`AT=I`. The difference in the covariance
   matrices, multiplied by :math:`n`, is
   :math:`(A-A_*)\Sigma_m(A-A_*)^\top`, since the cross
   terms vanish by :math:`(A-A_*)T=0`.
   This gives the minimum in positive semidefinite order.

   With :math:`W=\widehat\Sigma_m^{-1}` and
   :math:`H=T^\top W T`, the conditional covariance is
   :math:`H^{-1}T^\top W\Sigma_m WT H^{-1}/n`.
   The assumed comparison gives the bounds

   .. math::

      W\Sigma_m W\preceq W/(1-\eta),\qquad
      H^{-1}\preceq(1+\eta)(T^\top\Sigma_m^{-1}T)^{-1}.

   Applying these inequalities proves the bound.

For example, consider two quadratic charts on
:math:`[-1,-7/20]` and :math:`[1/5,17/20]`, with uniform
within-chart sampling masses :math:`11/20,9/20`. Their
coefficient vectors in monomials are
:math:`(1/5,3/10,1/5)` and :math:`(-1/10,1/5,-3/20)`.
Use independent normal noise of standard deviation
:math:`3/20` in the transverse coordinate. Compute the
measurement moment vectors in orders zero through seven by
deconvolution in the projected coordinate. The next table
uses identical geometry rows and evaluates with the
sampling measure. Its entries are integrated risks multiplied
by :math:`n`, rounded from exact rational calculations.

.. list-table:: Risk for projected moment fitting
   :header-rows: 1

   * - Projected noise standard deviation
     - Six moments
     - Eight, equal weights
     - Eight, covariance weighted
   * - 0
     - 0.176860
     - 0.185190
     - 0.166574
   * - 0.05
     - 0.219688
     - 0.245727
     - 0.187415
   * - 0.12
     - 0.531740
     - 0.766021
     - 0.339884

In this example the equal-weight fit becomes worse when the
extra moments are included, while weighting by their covariance
improves the fit. The covariance-weighted column is an oracle
comparison. The pilot comparison above prices estimation error
in that covariance. Its practical gain must also cover the
rows spent on the pilot.

.. code-block:: bash

   python -m tools.risk_research.projected_moment_benchmark


Learning the moment weights without discarding observations
-----------------------------------------------------------

Partition the moment vector :math:`m` and its design :math:`T`
after the first :math:`p=r(D+1)` rows, writing the blocks as
:math:`(m_0,m_1)` and :math:`(T_0,T_1)`. Define the baseline
coefficient vector and the :math:`q` additional moment residuals by

.. math::

   b=T_0^{-1}m_0,\qquad h=m_1-T_1b.

Then :math:`\mathbb E b=c` and :math:`\mathbb E h=0` in the
stated density and geometry model. Every linear unbiased fit
from the full moment vector is an average of :math:`b-Bh`
for some matrix :math:`B`. With :math:`C=\operatorname{Cov}(h)`
positive definite, the covariance-minimizing slope and residual
covariance are

.. math::

   B_*=\operatorname{Cov}(b,h)C^{-1},\qquad
   V_*=\operatorname{Cov}(b-B_*h).

Indeed, any matrix :math:`[A_0,A_1]` with
:math:`A_0T_0+A_1T_1=I` gives :math:`b+A_1h`. The residual
:math:`b-B_*h` is uncorrelated with :math:`h`, so the covariance
at another slope :math:`B` exceeds :math:`V_*` by
:math:`(B-B_*)C(B-B_*)^\top`. This is the linear control-variate
form of the full fit. See also `Portier and Segers on control variates`_
and `Hansen on moment weighting`_.

.. prf:proposition:: Finite covariance for two-fold moment weighting
   :label: prop-projected-moment-cross-fit

   Split :math:`N=2n` independent and identically distributed rows into two sets of size :math:`n`.
   Fit a slope :math:`\hat B_i` using only rows in set :math:`i`.
   Assume the slopes use the same rule and have finite second moments.
   For sample means :math:`\bar b_i,\bar h_i` in the respective sets,
   the estimator

   .. math::

      \hat c_{\mathrm{cf}}=
      \tfrac12(\bar b_1-\hat B_2\bar h_1+\bar b_2-\hat B_1\bar h_2)

   is unbiased. Writing
   :math:`J=\mathbb E[(\hat B_i-B_*)C(\hat B_i-B_*)^\top]`, its
   covariance lies between :math:`V_*/N` and
   :math:`V_*/N+J/n` in positive semidefinite order.

   In the joint Gaussian model for :math:`(b,h)`, fit the slope
   by ordinary least squares with an intercept. If :math:`n>q+2`,
   the exact covariance is

   .. math::

      \operatorname{Cov}(\hat c_{\mathrm{cf}})
        =\frac{V_*}{N}\left(1+\frac{q}{n-q-2}\right).

   If instead :math:`s>q+2` rows are used only to learn the slope
   and the remaining :math:`N-s>0` rows to estimate :math:`c`,
   the exact covariance is

   .. math::

      \frac{V_*}{N-s}\left(1+\frac{q}{s-q-2}\right).

   For this last expression, the continuous optimum is
   :math:`s=2+\sqrt{q(N-2)}` when the feasible interval is nonempty
   and :math:`q\ge1`. For integer counts with a feasible split,
   compare its two adjacent feasible integers, using the nearest
   feasible endpoint if necessary.

.. prf:proof::

   Unbiasedness follows by conditioning each correction on the other
   set. Subtract the oracle fit on all rows. The difference is the
   negative mean of :math:`e_1=(\hat B_2-B_*)\bar h_1` and
   :math:`e_2=(\hat B_1-B_*)\bar h_2`. Its cross covariance with the
   oracle fit vanishes. For the oracle contribution from the same
   set as :math:`\bar h_i`, condition on the slope to use
   :math:`\operatorname{Cov}(b-B_*h,h)=0`. For the other oracle
   contribution, condition on that entire set and use
   :math:`\mathbb E \bar h_i=0`. Each :math:`e_i` has second moment
   :math:`J/n`. The matrix inequality
   :math:`(e_1+e_2)(e_1+e_2)^\top\preceq 2(e_1e_1^\top+e_2e_2^\top)`
   gives the general upper bound.

   In the Gaussian model, the slope uses only centered rows and
   is therefore independent of the sample means from its set.
   Consequently the pair of slopes is independent of both sets of
   means, and the corrections have zero cross covariance.
   Conditional on the centered control design in a training set,
   the slope error is from independent Gaussian residuals with
   covariance :math:`V_*` before centering. Its contribution to
   :math:`J` is :math:`V_*` multiplied by the expected trace of the
   inverse of a whitened control cross product. After centering
   :math:`s` training rows, that cross product has the law of
   :math:`Z^\top Z` for an :math:`(s-1)\times q` standard Gaussian
   matrix :math:`Z`. By the Schur complement, a diagonal entry of
   its inverse is the reciprocal of the squared length of one
   column projected off the other :math:`q-1` columns.
   Conditionally on those columns, that length squared is
   chi-squared with :math:`s-q` degrees of freedom. Its reciprocal
   has mean :math:`1/(s-q-2)`, by integration of the chi-squared
   density. Hence :math:`J=qV_* /(s-q-2)`. Substitution with
   :math:`s=n` gives the two-fold formula. In the single split,
   independent prediction rows give covariance :math:`(V_*+J)/(N-s)`.
   Differentiating its scalar factor gives the unique interior
   minimum and the integer rule.

For fixed :math:`q`, the two-fold Gaussian penalty tends to zero
at order :math:`1/N`, while the optimal single-split penalty
tends to zero at order :math:`1/\sqrt N`. Deconvolved moments
need not follow a joint Gaussian law. The general covariance
statement applies to them if the learned slope has finite second
moment. The Gaussian calculation supplies a split-size benchmark.

If the design misstates the density, write
:math:`\mathbb E b=c+d` and :math:`\mathbb E h=u`. Under
independent, identically distributed folds and integrable
slopes, the exact bias of the two-fold fit is
:math:`d-(\mathbb E\hat B_1)u`. Thus small additional moment
residuals matter after multiplication by the learned slope.
The bias norm in the evaluation Gram :math:`G` is bounded by
:math:`\|G^{1/2}d\|+\|G^{1/2}\mathbb E\hat B_1\|_{\rm op}\|u\|`.

.. _Portier and Segers on control variates: https://arxiv.org/abs/1801.01797
.. _Hansen on moment weighting: https://larspeterhansen.org/wp-content/uploads/2016/11/Hansen-econometrica-GMM.pdf

Fixed-budget comparison on noisy quadratic charts
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use the two charts in the preceding benchmark, with known
projection intervals, masses and noise variances. The projected
noise standard deviation is :math:`0.12`. On each chart take the
latent density proportional to :math:`1+\gamma(2t-1)` for the
within-interval coordinate :math:`t\in[0,1]`, while all three
fits use the uniform density for their design. The loss is
the original, mass-weighted uniform integrated squared error.
Compare six moments on all rows, eight moments with an
independent single pilot of size
:math:`\operatorname{round}(2+\sqrt{2(N-2)})`, and eight moments
with two-fold weighting. Each row reports :math:`N` times the
mean loss over 2560 independent clouds, with paired differences
computed on the same clouds. Use NumPy 2.1.1 and
:code:`python -m tools.risk_research.projected_moment_pilots`
to reproduce the table with seed 101032.

.. list-table:: Fixed-budget geometry risk
   :header-rows: 1

   * - Rows
     - Density tilt
     - Six moments
     - Single split
     - Two folds
     - Paired SE versus six
   * - 128
     - 0
     - 0.508
     - 1.447
     - 0.632
     - 0.015
   * - 512
     - 0
     - 0.539
     - 0.973
     - 0.463
     - 0.010
   * - 512
     - 0.15
     - 0.558
     - 0.969
     - 0.485
     - 0.010
   * - 2048
     - 0
     - 0.533
     - 0.691
     - 0.358
     - 0.008
   * - 2048
     - 0.15
     - 0.629
     - 0.800
     - 0.462
     - 0.008

Here the extra moment weights improve risk at 512 and 2048 rows
with two folds. The comparison reverses at 128 rows. An independent
run with seed 130363 and 5120 clouds has the same ordering. The selected
single-split rule uses a Gaussian surrogate for the pilot size
and is one specified comparator. The same-data risk differences
are Monte Carlo comparisons in this model. The experiment leaves
projection and endpoint recovery outside this comparison.


Estimating the support and geometry from the same rows
------------------------------------------------------

A count and a coarse description of the intervals can locate a
local inverse of the moment equations. Within that neighborhood,
fewer marginal moments suffice than in the global endpoint
certificate. The covariance of that local inverse also accounts
for reusing rows between support estimation and geometry fitting.

.. prf:proposition:: Global identification of uniform interval mixtures
   :label: prop-uniform-support-low-moments

   For a probability density supported on the union of at most :math:`r` pairwise separated intervals, with a positive constant density
   on each interval, the moments of
   orders 1 through 2 determine the density when :math:`r=1`.
   When :math:`r\ge2`, the moments of orders 1 through
   :math:`4r-3` suffice, including when the count is unknown.
   In particular, five marginal moments suffice for two intervals.

.. prf:proof::

   Consider the difference of two such densities. Give their
   intervals two colors, with disjoint intervals of each color.
   First suppose all endpoints are distinct. Let :math:`v` be the
   total number of intervals and :math:`C` the number of connected
   components of their union. Each interval either starts a new
   component or overlaps exactly one previously started interval
   at its left endpoint. For the latter, the active interval has
   the opposite color. Thus there are :math:`v-C` overlaps.

   Within a component, a sign change can occur only across an
   overlap, since the difference has fixed sign on each singly
   covered piece. In a crossing overlap the singly covered
   pieces on its two sides have opposite signs, and the difference
   is constant on the overlap itself. There is one sign change
   after ignoring any zero piece. If one interval is contained
   in the other, the signs on the sides agree and there are at
   most two changes. With :math:`\ell` contained intervals,
   the maximum including transitions across gaps is therefore
   :math:`v-C+\ell+C-1=v+\ell-1`. A containment chain of
   length three is impossible, since its first and last intervals
   would have the same color. If both colors occur at least twice,
   there must be at least two maximal intervals, so
   :math:`\ell\le v-2`. Then :math:`v+\ell-1\le4r-3`.
   If one color occurs only once, then :math:`v\le r+1` and
   :math:`v+\ell-1\le 2r`, which is at most :math:`4r-3`
   for :math:`r\ge2`. For :math:`r=1` the bound is two.

   With coincident endpoints, any proposed alternating sequence
   of signs can be witnessed at points away from endpoints.
   Perturbing the endpoints slightly to separate them preserves
   these signs and the within-color gaps, so the same bound
   applies. This perturbation is only for counting signs and
   requires no normalization.

   If the given moments agree, the difference is orthogonal to
   every polynomial of degree at most the sign-change bound,
   including the constant by normalization. A nonzero difference
   cannot satisfy this: the polynomial with simple roots across
   its successive sign changes makes their product one-signed
   with a nonzero integral. The two densities therefore agree
   almost everywhere, determining their intervals and heights.

.. prf:theorem:: Local identification by a minimal moment Jacobian
   :label: thm-local-projected-chart-pipeline

   Suppose the count :math:`r` is known, the endpoints are strictly
   ordered, and the latent density is a polynomial of degree at most
   :math:`d` on each of the :math:`r` intervals. Assume each density
   is strictly positive on its closed interval. After imposing
   total mass one, the parameter vector :math:`\theta` for
   endpoints and density has dimension :math:`s=r(d+3)-1`.
   The marginal deconvolved moments of orders :math:`1,\ldots,s`
   determine :math:`\theta` locally and have a smooth local inverse.

   Let :math:`c` be the coefficients of the graph polynomials
   of degree at most :math:`D`, and let :math:`T=T(\theta)`
   use the first :math:`p=r(D+1)` mixed moments. This square
   matrix is invertible. The joint map from :math:`(\theta,c)`
   to these :math:`s+p` moments has a smooth local inverse.

.. prf:proof::

   First allow the total mass to vary and include the moment of
   order zero. The resulting square Jacobian of the marginal
   moment map has :math:`s+1` rows. To show that its left
   kernel vanishes, associate to a left null vector a polynomial
   :math:`P` of degree at most :math:`s`. Derivatives with
   respect to the two endpoints give
   :math:`P(a_i)=P(b_i)=0` because both boundary density values
   are positive. Derivatives in the density coefficients give
   :math:`\int_{a_i}^{b_i} P(x)x^j\,dx=0` for
   :math:`0\le j\le d`. If :math:`P` is nonzero, it must
   change sign at least :math:`d+1` times on the interior of each
   interval. With fewer changes, multiplication by a polynomial
   vanishing simply at those changes gives a product of one sign
   with a strictly nonzero integral. Thus :math:`P` has at least
   :math:`r(d+3)` distinct zeros including the endpoints,
   contradicting its degree. The inverse function theorem gives
   a smooth inverse of the unconstrained map. Fixing the order-zero
   moment to one gives the normalized inverse. For the joint map,
   the mixed block in the coefficients :math:`c` is invertible by
   the density-weighted sign-change argument used in
   :prf:ref:`prop-projected-moment-gls`. The joint Jacobian is
   block triangular with invertible diagonal blocks.

The local inverse requires the count and a neighborhood. The
five uniform marginal moments identify two intervals globally by
:prf:ref:`prop-uniform-support-low-moments`. More generally, the
moment reconstruction in :doc:`passive_topology` can provide an
initializer. See also `Batenkov on piecewise moment inversion`_.

.. _Batenkov on piecewise moment inversion: https://doi.org/10.1088/0266-5611/25/10/105001

.. prf:proposition:: Geometry risk under local support estimation
   :label: prop-projected-chart-pipeline-risk

   Let :math:`u` and :math:`v` be the marginal and mixed
   moment rows in :prf:ref:`thm-local-projected-chart-pipeline`,
   with their means denoted by :math:`\mu` and :math:`\nu`.
   Suppose both rows have finite fourth moments. Write
   :math:`J=\partial_\theta\mu` and
   :math:`K=\partial_\theta(T(\theta)c)` at the true
   parameters, holding :math:`c` fixed in the latter derivative.
   Define

   .. math::

      L=T^{-1},\qquad Q=-T^{-1}KJ^{-1}.

   Fit using the local inverse on a fixed neighborhood of the
   true moment vector. Require that the fitted coefficients stay
   bounded, for example by using a smaller inverse neighborhood
   with compact closure and returning a fixed bounded fallback
   outside it. Let :math:`G\succeq0` be the evaluation Gram for
   comparing graph polynomials on the true intervals. The risk
   from :math:`N` common rows satisfies

   .. math::

      N\mathbb E \|\hat c-c\|_G^2
         \longrightarrow a+b+2z,

   where, using the row covariance blocks :math:`\Sigma`,

   .. math::

      a=\operatorname{tr}(GQ\Sigma_{uu}Q^\top),\qquad
      b=\operatorname{tr}(GL\Sigma_{vv}L^\top),\qquad
      z=\operatorname{tr}(GQ\Sigma_{uv}L^\top).

   If independent row fractions :math:`f` and :math:`1-f`
   estimate the two moment vectors, the limit is
   :math:`a/f+b/(1-f)`. For :math:`a,b>0` its minimum is
   :math:`(\sqrt a+\sqrt b)^2` at
   :math:`f=\sqrt a/(\sqrt a+\sqrt b)`. The common-row limit
   is at most this minimum. If a contribution vanishes, the
   same comparison holds against the infimum over :math:`0<f<1`.

.. prf:proof::

   Linearizing the marginal inversion gives
   :math:`\delta\theta=J^{-1}\delta\mu`. Differentiating
   :math:`T(\theta)c=\nu` then gives
   :math:`\delta c=Q\delta\mu+L\delta\nu`.
   The difference between the fit error and this linear term is
   quadratic in the sample mean deviations on a fixed ball around
   the true means. Fourth moments give fourth powers of those
   deviations of expectation :math:`O(N^{-2})`, since the common
   sample or each positive-fraction sample has order :math:`N`
   independent rows. The probability of being outside the ball
   is :math:`O(N^{-2})`. Boundedness of the fit and the same
   fourth-moment estimate for the linear term make the squared
   remainder on that complement :math:`O(N^{-2})` in expectation.
   Cauchy--Schwarz bounds its contribution with the linear term
   by :math:`O(N^{-3/2})`. The leading risk is therefore the
   stated covariance trace. This is the two-step covariance
   calculation for the specified moment maps. See also
   `Murphy and Topel on two-step estimation`_.

   For independent samples the cross covariance is zero.
   Minimizing :math:`a/f+b/(1-f)` gives the claimed fraction,
   and :math:`z\le\sqrt{ab}` follows from Cauchy--Schwarz
   applied to the two per-row influence vectors in the
   evaluation seminorm.

.. _Murphy and Topel on two-step estimation: https://doi.org/10.1080/07350015.1985.10509471

Exact leading risks for two unknown uniform intervals
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use the earlier two quadratic charts. Estimate four endpoints
and one independent mass with marginal moment orders 1 through 5
and use mixed orders 0 through 5 for the geometry. The local
comparison evaluates the fitted polynomials on the true intervals.
The known-support adjusted fit uses the five marginal moments,
whose means are known under that comparator, as control variates
for the six mixed moments. Its covariance is the Schur complement
of the marginal block, transformed by :math:`L`.

.. list-table:: Exact comparison of leading geometry risk constants
   :header-rows: 1

   * - Projected noise standard deviation
     - Known support, mixed only
     - Estimated support, common rows
     - Estimated support, optimal split
     - Known support, adjusted
   * - 0
     - 0.176860
     - 0.154292
     - 0.399291
     - 0.147140
   * - 0.05
     - 0.219688
     - 0.191490
     - 0.496196
     - 0.182903
   * - 0.12
     - 0.531740
     - 0.472351
     - 1.215887
     - 0.443761

Run :code:`python -m tools.risk_research.projected_chart_pipeline_benchmark`
for the symbolic covariance calculation. The risk reduction relative
to using mixed moments alone comes from a negative covariance
between the two influence terms. Given the support, using the
marginal moments as controls recovers a further improvement.


Finite-sample behavior of the local inverse
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

In the same example with projected noise standard deviation
:math:`0.12`, initialize the endpoints and first mass at
:math:`(-0.96,-0.32,0.17,0.89,0.51)`. Solve the first five
marginal moment equations and use the fitted support and mass in
the mixed moment equations. Accept a numerical root only if the
moment residual is below :math:`10^{-8}` in each coordinate,
the gap and widths are at least :math:`0.08`, the endpoints
have magnitude at most :math:`1.15`, the first mass is in
:math:`[0.1,0.9]`, and the fitted parameters stay within
:math:`0.3` of the initialization in maximum norm. On failure,
use the initial support and mass for the mixed fit.
The split fit uses 34 percent of the rows for the support and
mass, rounded to the nearest integer. This is the rounded
optimal fraction from the leading risk calculation at zero tilt.

The table reports :math:`N` times the mean risk over 512 independent
clouds and the common-row median of the maximum absolute endpoint
error among accepted fits. The same quadratic charts are sampled
from the uniform or tilted densities used in the preceding
fixed-budget experiment. Every common-row fit shown was accepted.
The split fit rejected one cloud at :math:`N=512` and tilt
:math:`0.15`. All other split fits shown were accepted.

.. list-table:: Finite-sample support and shape estimates
   :header-rows: 1

   * - Rows
     - Tilt
     - Common-row risk
     - Split risk
     - Common-row endpoint error
   * - 512
     - 0
     - 0.601
     - 5.956
     - 0.0419
   * - 2048
     - 0
     - 0.496
     - 1.657
     - 0.0227
   * - 32768
     - 0
     - 0.459
     - 1.180
     - 0.0054
   * - 512
     - 0.15
     - 1.007
     - 8.928
     - 0.0557
   * - 2048
     - 0.15
     - 0.743
     - 2.215
     - 0.0449
   * - 32768
     - 0.15
     - 2.221
     - 3.106
     - 0.0396

To reproduce, use NumPy 2.1.1, SciPy 1.14.1, and
:code:`python -m tools.risk_research.projected_chart_inverse_experiment`
with its default seed 164023. A second run with seed 130363
preserves the risk ordering. The numerical acceptance criteria
check that the fitted model matches the first five moments.
The tilted examples show that a successful solve can have a
persistent endpoint error. Additional moment restrictions or a
larger density family are needed to diagnose or eliminate that
bias in this example.


Diagnosing a density tilt with unused moments
------------------------------------------------

A successful local inverse fits its selected moments. Extra
marginal moments test the resulting density model. For the
uniform fit in the preceding example, consider an alternative
with a common affine tilt of the conditional density on each
interval. The same calculation applies to other smooth
one-parameter alternatives.

Let :math:`F_0(\theta,\gamma)` denote the marginal population
moments used to fit the support and the uniform density at
:math:`\gamma=0`. Let :math:`F_+(\theta,\gamma)` denote the
extra marginal moments under consideration. Define
:math:`J_0,J_+` as the derivatives of these two blocks with
respect to the nuisance parameter :math:`\theta`, and
:math:`\tau_0,\tau_+` as their derivatives with respect to
:math:`\gamma`, all at the null model. Let :math:`u_0,u_+`
be the corresponding single-row deconvolved moments. For
the local fit :math:`F_0(\hat\theta,0)=\bar u_0`, define
the extra residual vector and its first-order quantities by

.. math::

   R_N=\bar u_+-F_+(\hat\theta,0),\qquad
   M=J_+J_0^{-1},\qquad g=\tau_+-M\tau_0,\qquad
   \Omega=\operatorname{Cov}_0(u_+-Mu_0).

.. prf:proposition:: Local sensitivity of the extra moments
   :label: prop-projected-density-diagnostic

   Suppose there are :math:`N` independent and identically
   distributed rows for each :math:`N`. The local inverse is
   smooth and :math:`J_0`
   invertible. Consider :math:`\gamma=h/\sqrt N` at fixed
   nuisance parameter, with smooth moment means and uniformly
   bounded fourth moments of the per-row statistics near zero.
   Assume :math:`\Omega\succ0` and :math:`g\ne0`. If the
   row covariance is continuous at zero, then

   .. math::

      \sqrt N R_N \ \xrightarrow{\mathcal D}\
      \mathcal N(hg,\Omega).

   The largest squared shift per unit variance among scalar
   linear contrasts of :math:`R_N`, divided by :math:`h^2`,
   for :math:`h\ne0` is :math:`I=g^\top\Omega^{-1}g`, attained with weights
   proportional to :math:`\Omega^{-1}g`. The standardized
   contrast can use consistent plug-in estimates of the
   derivatives and covariance under the null and local alternatives.

.. prf:proof::

   The first moment fit responds to a marginal perturbation
   by :math:`J_0^{-1}`. The fitted prediction of the extra
   moments therefore responds by :math:`M`. Subtracting it
   gives row fluctuations :math:`u_+-Mu_0` around their
   means. Under the local alternative the extra mean shift
   after fitting is :math:`hg/\sqrt N+o(N^{-1/2})`.
   Bounded fourth moments and covariance continuity give
   the triangular-array central limit theorem; the inverse
   and extra-mean Taylor remainders are :math:`o_P(N^{-1/2})`.
   The statement about power follows by Cauchy--Schwarz in
   the :math:`\Omega` inner product, and consistent plug-in
   quantities give the same limit by Slutsky's theorem.

The geometry responds differently to a density correction.
Let :math:`H` be the centered single-row geometry influence
from :prf:ref:`prop-projected-chart-pipeline-risk`, and put
:math:`b=Q\tau_0+L\tau_v`, where :math:`\tau_v` is the
tilt derivative of the mixed moments. Thus the local shape
bias of the uniform fit is :math:`hb/\sqrt N`. Write
:math:`r` for the centered residual row :math:`u_+-Mu_0`.
For :math:`w^\top g=1`, the scalar :math:`w^\top R_N`
estimates the tilt to first order. Subtracting
:math:`b w^\top R_N` from the uniform geometry fit removes
the first-order bias, with leading covariance equal to the
covariance of :math:`H-bw^\top r`.

.. prf:proposition:: Geometry-optimal contrast for a local correction
   :label: prop-projected-density-geometry-weight

   For a positive semidefinite geometry evaluation Gram
   :math:`G` with :math:`B=b^\top G b>0`, define
   :math:`d=\operatorname{Cov}_0(r,H)Gb/B`. The contrast with smallest leading
   integrated covariance among :math:`w^\top g=1` is

   .. math::

      w_G=\Omega^{-1}d+
           \frac{1-g^\top\Omega^{-1}d}{g^\top\Omega^{-1}g}
             \Omega^{-1}g .

.. prf:proof::

   Expanding the risk trace gives

   .. math::

      \operatorname{tr}(G\operatorname{Cov}(H))
        +B(w^\top\Omega w-2w^\top d).

   Complete the square in the :math:`\Omega` norm and project
   :math:`\Omega^{-1}d` onto the affine plane :math:`w^\top g=1`.
   This gives the stated minimizer.

The power-optimal contrast is the minimum-variance contrast
for estimating the tilt itself. The geometry-optimal contrast
also accounts for the covariance with the existing chart fit.
The two coincide when the residual--geometry covariance term
contributes only in the direction of :math:`g`.

Exact local comparison for two quadratic charts
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The following table uses the two uniform intervals and their
quadratic charts with projected noise standard deviation
:math:`0.12`. Fit orders 1 through 5 under the uniform model,
then include every marginal order through the maximum shown.
The normalized chart bias derivative has squared evaluation
norm 0.001654. In the uncorrected common-row fit the leading
variance coefficient is 0.472351. The column of nominal sample
sizes takes :math:`(z_{0.975}+z_{0.8})^2/(0.15^2 I)` and
rounds to the nearest integer. It is a local normal approximation
for a two-sided five-percent test with about 80 percent power,
evaluated at tilt 0.15.

.. list-table:: Diagnostic power and local geometry variance
   :header-rows: 1

   * - Maximum order
     - Information
     - Nominal rows
     - Correction with power weights
     - Correction with geometry weights
   * - 6
     - 0.00029590
     - 1178914
     - 5.931084
     - 5.931084
   * - 7
     - 0.01340420
     - 26025
     - 0.492497
     - 0.492460
   * - 9
     - 0.03185370
     - 10951
     - 0.456130
     - 0.451781
   * - 10
     - 0.03205462
     - 10883
     - 0.455975
     - 0.451604

The first unused marginal moment alone has little sensitivity
to the tilt after refitting the support. The extra moments
through order nine give a much more sensitive contrast in this
local calculation. The geometry correction through order nine
also costs less leading variance than the starting uniform
fit in this example. That starting fit uses no extra marginal
controls. Run
:code:`python -m tools.risk_research.projected_density_diagnostic`
for the exact arithmetic underlying the rounded values.


Finite rejection rates with oracle contrast weights
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Fit the first five moments on each cloud using the same local
inverse and acceptance rule as in the preceding experiment.
For each maximum order form the residual contrast with weights
and variance computed at the true uniform model. This isolates
the behavior of the contrast after estimating the support from
the cloud. Use the two-sided normal cutoff for level 0.05.
An unresolved support fit counts as no rejection. All support
fits in the table were accepted.

.. list-table:: Fraction of 512 clouds rejected
   :header-rows: 1

   * - Rows
     - Tilt
     - Through order 6
     - Through order 7
     - Through order 9
   * - 2048
     - 0
     - 0.045
     - 0.061
     - 0.057
   * - 2048
     - 0.15
     - 0.061
     - 0.096
     - 0.240
   * - 8192
     - 0
     - 0.047
     - 0.037
     - 0.053
   * - 8192
     - 0.15
     - 0.064
     - 0.324
     - 0.646
   * - 32768
     - 0
     - 0.059
     - 0.041
     - 0.051
   * - 32768
     - 0.15
     - 0.170
     - 0.869
     - 0.998

Run :code:`python -m tools.risk_research.projected_density_diagnostic_experiment`
with NumPy 2.1.1 and SciPy 1.14.1 for the default seed 161803.
The simulated power difference is already visible at 8192
rows. These are model-specific rejection rates with oracle
contrast weights and a known projected noise variance.


Unknown noise variance and the cost of calibration
--------------------------------------------------

Take the projected Gaussian measurement variance to be
:math:`v=v_0+\ell/\sqrt B` near a positive reference
:math:`v_0`, where :math:`B` counts all measurement rows.
Form the deconvolved moments with the reference variance.
The derivative of the mean of the deconvolved order-:math:`k`
moment with respect to the true variance at :math:`v_0` is

.. math::

   \tau_{v,k}=\frac{k(k-1)}{2}\mathbb E[X^{k-2}]
   \quad (k\geq2),

with zero derivative for orders zero and one. Indeed, the
conditional Hermite generating function at true variance :math:`v`
is :math:`\exp(tX+(v-v_0)t^2/2)`. Let :math:`\tau_{v,0}` and
:math:`\tau_{v,+}` denote the blocks for the fitted and the
extra marginal orders. The noise nuisance tangent after fitting
the support is :math:`j=\tau_{v,+}-M\tau_{v,0}`, with
:math:`M` defined in :prf:ref:`prop-projected-density-diagnostic`.
For local tilt :math:`h/\sqrt B`, the mean of the extra
residual is :math:`(hg+\ell j)/\sqrt B` to first order.

.. prf:proposition:: Optimal allocation for local variance calibration
   :label: prop-projected-noise-calibration-budget

   Suppose the null residual covariance :math:`\Omega` is
   positive definite and :math:`g\ne0`. If :math:`j=0`, all
   rows can be used for the cloud while retaining the known-noise
   information. For :math:`j\ne0`, write

   .. math::

      J=j^\top\Omega^{-1}j,\qquad
      I_\parallel=\frac{(g^\top\Omega^{-1}j)^2}{J},\qquad
      I_\perp=g^\top\Omega^{-1}g-I_\parallel.

   A contrast of cloud moments that is insensitive to
   :math:`\ell` to first order has optimal information
   :math:`I_\perp` per row. For repeated measurements, use
   independent calibration groups of size :math:`k\ge2`,
   with the same latent coordinate within a group and independent
   Gaussian errors. Dedicate fraction :math:`f` of all raw
   measurement rows to calibration and use the rest for the
   cloud. Do not use calibration group means in the cloud fit.
   Set :math:`\kappa=2v_0^2 kJ/(k-1)`. The optimum
   information per raw measurement row with fraction
   :math:`0<f<1` is

   .. math::

      {\cal I}(f)=(1-f)
      \left[I_\perp+I_\parallel
                   \frac{f}{f+\kappa(1-f)}\right].

   The optimum over fractions, including no calibration, is zero
   calibration when :math:`I_\parallel\le\kappa I_\perp`.
   Otherwise the unique optimum is interior and solves
   :math:`{\cal I}'(f)=0`. If :math:`I_\perp=0`, the optimal
   fraction is :math:`\sqrt{\kappa}/(1+\sqrt{\kappa})`.

.. prf:proof::

   For cloud-only inference a weight :math:`w` must satisfy
   :math:`w^\top j=0`. Whiten the residual covariance and
   project the whitened :math:`g` away from the whitened
   :math:`j`. The resulting squared length is
   :math:`I_\perp`.

   The pooled within-group sample variance estimates :math:`v`
   using :math:`k-1` Gaussian degrees of freedom per group.
   With :math:`f B` raw calibration rows, its variance, multiplied
   by :math:`B`, tends to :math:`c/f` for
   :math:`c=2v_0^2 k/(k-1)`. In the local limit,
   the independent variance estimator has mean shift
   :math:`\ell` in the :math:`\sqrt B` scale.
   Subtracting :math:`j(\hat v-v_0)` from the residual removes
   the nuisance shift. Every scalar contrast of the augmented
   observations that removes this shift has this form with some
   weight :math:`w` applied to the adjusted residual.
   Its scaled covariance is

   .. math::

      \frac{\Omega}{1-f}+\frac{c}{f}jj^\top .

   Whiten again and resolve :math:`g` into its components along
   and orthogonal to the whitened :math:`j`. The squared shift
   per unit variance gives :math:`{\cal I}(f)`. The endpoints
   of this function are :math:`I_\perp` at zero and zero at one.
   When :math:`I_\parallel>0`, the second derivative of the
   nonlinear term is
   :math:`-2\kappa I_\parallel/(f+\kappa(1-f))^3`.
   The derivative at zero is
   :math:`-I_\perp+I_\parallel/\kappa`. This proves the
   boundary rule and uniqueness of any interior optimum.
   For :math:`I_\perp=0`, direct differentiation gives
   the stated closed form.

For the preceding two-interval example, pairs of measurements
of a common latent coordinate each cost two raw rows. The table
reports the local information with known variance, with unknown
variance and no calibration, and when the pair-calibration
fraction is optimized. The reference noise standard deviation
is 0.12.

.. list-table:: Information per raw measurement with variance uncertainty
   :header-rows: 1

   * - Maximum order
     - Known variance
     - Unknown variance
     - Optimal calibration fraction
     - Optimally calibrated information
   * - 6
     - 0.00029590
     - 0
     - 0.195667
     - 0.00019143
   * - 7
     - 0.01340420
     - 0.01302885
     - 0
     - 0.01302885
   * - 9
     - 0.03185370
     - 0.03162108
     - 0
     - 0.03162108
   * - 10
     - 0.03205462
     - 0.03203020
     - 0
     - 0.03203020

Through order six, there is only one residual and its tilt and
variance directions are collinear. Including higher orders
separates the two directions in this model. Through order
nine the best noise-insensitive contrast retains about
99.3 percent of the known-variance information. Diverting
cloud rows to calibration then raises overall detection variance.
Run :code:`python -m tools.risk_research.projected_noise_calibration`
for the exact covariance calculation and scalar budget optimization.


Using repeat-group means as cloud observations
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

If each repeat group samples a fresh latent coordinate from
the target density, the group mean is also a cloud observation
with a lower noise variance. Allocate all :math:`B` raw rows
to groups of a common size :math:`k\ge2`. Each group applies
:math:`k` independent Gaussian errors at one latent coordinate.
The mean then has projected noise variance :math:`v/k`.
The pooled within-group variance estimate is independent of
all the group means, since Gaussian within-group contrasts are
independent of the corresponding mean and of the latent draw.

Let :math:`\Omega_k` be the covariance of the residual row
formed with the deconvolution variance :math:`v_0/k`.
The support and tilt derivatives are unchanged because the
population deconvolved moments at the null equal the same
latent moments. The derivative with respect to the raw noise
variance is :math:`j/k`. Accordingly, using the group means
for the local support fit and adjusting the residual with
the pooled variance gives scaled covariance

.. math::

   \Gamma_k=k\Omega_k+\frac{2v_0^2}{k(k-1)}jj^\top,

and information per raw row :math:`g^\top\Gamma_k^{-1}g`.
The first term uses :math:`B/k` independent means; the
second is the pooled variance contribution multiplied by
:math:`1/k^2`. As in the separate calibration experiment,
subtracting :math:`(j/k)(\hat v-v_0)` is the nuisance-invariant
linear use of the variance estimate.

Let :math:`\Omega_\infty` be the residual covariance under
zero projected noise. Deconvolution makes each residual row
conditionally unbiased for its zero-noise polynomial in the
latent coordinate. The law of total covariance then gives
:math:`\Omega_k\succeq\Omega_\infty`. When
:math:`\Omega_\infty\succ0`,

.. math::

   g^\top\Gamma_k^{-1}g
      \leq \frac{g^\top\Omega_\infty^{-1}g}{k}.

In the polynomial interval model this positive definiteness
holds since a nonzero contrast has a nonzero coefficient at
its highest extra order, so it cannot be a constant on an
interval of positive density. A positive incumbent information
and the last bound certify a finite search over all integer
repeat sizes. Include size one using :math:`I_\perp`.

.. list-table:: Optimal common repeat size using the group means
   :header-rows: 1

   * - Maximum order
     - Independent rows, unknown variance
     - Optimal repeat size
     - Optimal information per raw row
   * - 6
     - 0
     - 2
     - 0.00037060
   * - 7
     - 0.01302885
     - 3
     - 0.02378324
   * - 9
     - 0.03162108
     - 2
     - 0.04057007
   * - 10
     - 0.03203020
     - 2
     - 0.04068318

In this example, dedicated calibration would receive zero
rows with the order-nine diagnostic. Sampling repeat pairs
and using their means instead increases information by about
28 percent per raw row. The gain comes from the reduced noise
of those means as well as the accompanying variance estimate.
The two designs assume different uses of a repeated observation.


Mixing repeat-group sizes
-------------------------

A common repeat size can be restrictive. A design can keep
many independent latent draws while allocating repeat groups
to estimate the noise and supply less noisy observations.
The nuisance parameters are shared across group sizes, so the
information should be combined before removing them.

Write :math:`\psi=(\gamma,\theta,v)` for the target tilt,
support and density nuisance, and raw noise variance.
Use the full selected vector of marginal moments in each size
class. Let :math:`\Sigma_k` be the covariance of that vector
from one group mean, and let :math:`D_k` be the derivative of
its expectation with respect to :math:`\psi` at the reference
model. Its columns are the tilt derivative, the support and
density Jacobian, and the raw variance derivative divided by
:math:`k`. One raw row of budget assigned to size :math:`k`
contributes the information matrix

.. math::

   A_k=\frac{1}{k}D_k^\top\Sigma_k^{-1}D_k
       +\frac{k-1}{2v_0^2 k}e_v e_v^\top ,

where :math:`e_v` is the variance coordinate vector. The
second term is from the independent within-group variance
statistic and vanishes at :math:`k=1`. Information here refers
to local linear contrasts of these moment and variance summaries.

.. prf:proposition:: Information certificate for a repeat-size allocation
   :label: prop-mixed-repeat-equivalence

   Let :math:`f_k` be the fraction of raw rows assigned to
   repeat size :math:`k`, with :math:`f_k\ge0` and
   :math:`\sum_k f_k=1`. In the local Gaussian limit of the
   selected independent group summaries, the largest squared
   tilt shift per unit variance of a linear contrast that
   removes the nuisance shifts is the information

   .. math::

      q(f)=\inf_{a:\,a_\gamma=1}
             a^\top\left(\sum_k f_k A_k\right)a

   per raw row, for a unit local tilt. This function is concave
   in :math:`f`. Every fixed vector :math:`a` with
   :math:`a_\gamma=1` gives an upper bound
   :math:`\sup_k a^\top A_k a` on the optimal value across
   all admissible repeat sizes. At a design whose nuisance block
   is positive definite, take the minimizing vector :math:`a_f`.
   That design is optimal if and only if
   :math:`a_f^\top A_k a_f\le q(f)` for every admissible
   :math:`k`.

.. prf:proof::

   Whiten the independent summaries. Their tilt derivative,
   after projecting away all whitened nuisance derivatives,
   has squared length equal to the infimum over their linear
   combinations in the displayed formula. Each covariance
   block contributes its size-weighted matrix :math:`A_k`.
   This gives the local information. An infimum of linear
   functions of :math:`f` is concave. Substituting a fixed
   :math:`a` gives the upper bound for any design.
   If the nuisance block is positive definite, the minimizer
   is unique and depends smoothly on the information matrix
   near that design. The directional derivative toward any
   pure size :math:`k` is :math:`a_f^\top A_k a_f-q(f)`.
   A positive derivative rules out optimality. If every such
   derivative is nonpositive, the upper bound from :math:`a_f`
   equals the current value. This is the local scalar version
   of an equivalence condition in approximate optimal design.
   See also `Kiefer's equivalence theory`_.

.. _Kiefer's equivalence theory: https://doi.org/10.1214/aos/1176342810

An upper bound on all large sizes requires only the noiseless
moment covariance. Let :math:`\Sigma_\infty` be that covariance,
assumed positive definite. For a fixed
:math:`a=(1,a_\theta,a_v)`, put
:math:`x=\tau_\gamma+J_\theta a_\theta` and
:math:`y=\tau_v a_v`, using marginal derivatives before
removing the support nuisance. For every :math:`k\ge K`,
conditional unbiasedness of deconvolution and the inequality
for a squared sum give

.. math::

   a^\top A_k a
      \le \frac{a_v^2}{2v_0^2}
       +\frac{2}{K}x^\top\Sigma_\infty^{-1}x
       +\frac{2}{K^3}y^\top\Sigma_\infty^{-1}y.

Indeed :math:`\Sigma_k\succeq\Sigma_\infty`, so the
first contribution is bounded by the noiseless weighted
norm of :math:`x+y/k` squared, divided by :math:`k`.
This permits a certificate over arbitrary integer repeat sizes
using finitely many exact covariance calculations.

For the two-interval example with marginal orders 1 through 6,
the table gives a rational pair fraction and a certified bracket
on the best information among all mixtures. The lower endpoint
comes from using that pair fraction and putting the other rows
in singletons. The upper endpoint uses its nuisance minimizer,
evaluating small sizes exactly and bounding the tail from the
indicated size. The displayed bounds are rounded outward.

.. list-table:: Certified improvement from mixed repeat sizes
   :header-rows: 1

   * - Projected noise standard deviation
     - Fraction of rows in pairs
     - Best common size
     - Best common-size information
     - Mixed information lower bound
     - Mixed information upper bound
     - First size in tail
   * - 0.03
     - 0.05452
     - 2
     - 0.00099194302
     - 0.0017798807
     - 0.0017798810
     - 26
   * - 0.06
     - 0.20520
     - 2
     - 0.00082648481
     - 0.0011281023
     - 0.0011281055
     - 12

In both cases a small or moderate fraction of pairs supports
many more independent latent draws than using pairs throughout.
The design certifies the local comparison among these
moment estimators. Run
:code:`python -m tools.risk_research.projected_mixed_repeat_design`
for its exact arithmetic.


When repeat errors share a random offset
----------------------------------------

A Gaussian offset drawn once per repeat group changes the
value of repeats. Suppose the projected measurements in a
group are

.. math::

   U_j=X+\eta+\epsilon_j,\qquad
   \eta\sim{\cal N}(0,v_s),\qquad
   \epsilon_j\sim{\cal N}(0,v_i),

where the offset, the independent errors and the latent
coordinate are independent. Groups are independent. Assume
:math:`v_s,v_i>0` so that each variance has a two-sided local
perturbation. With a group of size :math:`k` the mean has
noise variance :math:`v_s+v_i/k`. The within-group variance
still estimates :math:`v_i` and is independent of the group
mean. Its expectation has zero derivative with respect to
:math:`v_s`.

Use the same marginal orders and support parameters across
group sizes. Deconvolve each group mean at its reference
noise variance. The tilt derivative :math:`\tau_\gamma`
and the support Jacobian :math:`J_\theta` are unchanged.
The derivative in the shared variance is the full moment
direction :math:`\tau_v`, independent of :math:`k`.
The derivative in the independent variance is
:math:`\tau_v/k`.

.. prf:proposition:: A shared-noise obstruction for repeat designs
   :label: prop-projected-shared-repeat-obstruction

   Remove the marginal support fit from the extra moments
   as in :prf:ref:`prop-projected-density-diagnostic`. Let
   :math:`g` and :math:`j` be the tilt and shared variance
   residual directions. If :math:`j\ne0` and
   :math:`g=\lambda j` for some scalar :math:`\lambda`,
   every mixture of repeat sizes has zero local information
   for the tilt among linear contrasts of the chosen marginal
   moments and the within-group variances. In particular,
   this holds for a single extra residual with a nonzero
   shared variance derivative.

.. prf:proof::

   Let :math:`A=[-J_+J_0^{-1},I]` be the map to the
   extra residuals. Its kernel is the column space of the
   full support derivative :math:`J_\theta`, since that
   matrix has full column rank and is annihilated by
   :math:`A`. Collinear residuals therefore give

   .. math::

      \tau_\gamma=J_\theta b+\lambda\tau_v

   for some nuisance direction :math:`b`. This equality
   holds in every group size. A support perturbation
   :math:`b` and shared variance perturbation
   :math:`\lambda` reproduce the tilt derivative in all
   marginal means and leave the within-group variance means
   unchanged. The tilt derivative lies in the nuisance
   span of the combined moment experiment. Every
   nuisance-insensitive contrast therefore has zero tilt shift.

There is an exact moment obstruction when just one extra
residual is used and its shared variance derivative is nonzero.
Keep :math:`v_i` fixed at the reference value. Conditional on
:math:`X`, deconvolution at the group-specific reference
variance gives the generating function
:math:`\exp(tX+(v_s-v_{s,0})t^2/2)` in every repeat size.
Thus the selected mean moment vector is the same function
of :math:`(\gamma,\theta,v_s)` for every group size.
Its derivative in :math:`(\theta,v_s)` is square and
invertible, since the shared derivative is nonzero after
removing the first support moments. By the implicit function
theorem, small changes in the tilt can be exactly offset
by changing the support and shared variance so that all
selected moment means and all within-group variance means
stay fixed.

With a fixed group size and more extra moments, requiring
:math:`w^\top j=0` removes both noise directions, since the
independent variance direction is :math:`j/k`. The
within-group statistic has no effect on the optimal invariant
contrast for that fixed size. For residual covariance
:math:`\Omega(v_s+v_i/k)`, write
:math:`P_k=\Omega(v_s+v_i/k)^{-1}`. Its information per raw
row is

.. math::

   \frac{1}{k}\left[
      g^\top P_k g-\frac{(g^\top P_k j)^2}{j^\top P_k j}
   \right].

Here the denominators are positive when the residual covariance
is positive definite and :math:`j\ne0`. As the Gaussian noise
variance increases, the covariance of the deconvolved powers
increases in positive semidefinite order. To see this, add an
independent Gaussian increment to the observation at the lower
variance. The conditional mean of each higher-variance
deconvolved power given the lower-variance observation is its
lower-variance deconvolved power, by the Gaussian generating
function. The law of total covariance proves the order.
The same argument applies after the fixed map to residuals.
Consequently the invariant information of one group is bounded
by the invariant information at the shared variance floor.
Dividing this bound by :math:`k` certifies a finite search for
the best common size whenever an incumbent has positive
information.

Use the two-interval example with total marginal variance
:math:`v_s+v_i=0.12^2`. The best common size and its
information depend on the proportion shared within each
repeat group.

.. list-table:: Optimal common size under shared repeat noise
   :header-rows: 1

   * - Maximum order
     - Shared proportion
     - Best common size
     - Information per raw row
   * - 7
     - 0.10
     - 3
     - 0.01906864
   * - 7
     - 0.25
     - 2
     - 0.01549840
   * - 7
     - 0.50
     - 1
     - 0.01302885
   * - 9
     - 0.10
     - 2
     - 0.03684634
   * - 9
     - 0.25
     - 2
     - 0.03193856
   * - 9
     - 0.50
     - 1
     - 0.03162108

At maximum order six the shared variance derivative is nonzero
and the local information is zero for every mixture of repeat
sizes. The higher orders restore information, but a sufficiently
large shared proportion makes singleton sampling preferable
to every common repeat size in this example. Run
:code:`python -m tools.risk_research.projected_shared_repeat_noise`
for the exact calculations.


Resetting the shared offset at the same latent coordinate
---------------------------------------------------------

A measurement protocol may be able to observe the same latent
coordinate after independently resetting the shared offset.
Suppose each independently drawn latent coordinate receives
:math:`L` independent resets, and each reset contains
:math:`k` repeated readings. Use the shared and independent
Gaussian variances :math:`v_s,v_i` from the preceding model.
The grand mean at one coordinate has noise variance and
total cost

.. math::

   w_{L,k}=\frac{v_s+v_i/k}{L},\qquad
   C_{L,k}=L(k+c),

where one reading costs one unit and a reset costs
:math:`c\geq0` additional units, including the first reset.

.. prf:proposition:: Information when independent resets also calibrate the noise
   :label: prop-independent-offset-reset-design

   For :math:`L\geq2`, use the grand means as the cloud and
   the between-reset sample variances to estimate
   :math:`w_{L,k}`. In the local Gaussian moment experiment,
   the largest information per cost unit for a tilt contrast
   insensitive to the unknown noise variances is

   .. math::

      \frac{1}{C_{L,k}}g^\top
         \left[\Omega(w_{L,k})
               +\frac{2w_{L,k}^2}{L-1}jj^\top\right]^{-1}g .

   For :math:`L=1`, use instead the noise-insensitive
   contrast in :prf:ref:`prop-projected-shared-repeat-obstruction`,
   with its information divided by :math:`k+c`. If resets
   have zero additional cost, then for any fixed number of
   readings per coordinate, using an independent reset for every
   reading is optimal among these common designs.

.. prf:proof::

   The :math:`L` reset means at a coordinate are independent
   conditional on its latent value, with common variance
   :math:`Lw_{L,k}`. Their sample variance divided by
   :math:`L` is unbiased for :math:`w_{L,k}` and has
   variance :math:`2w_{L,k}^2/(L-1)`. Gaussian mean and
   residual contrasts are independent. The variance statistic
   is also independent of the latent value, and therefore
   independent of the grand mean even without conditioning.
   The within-reset contrasts are independent of both.
   They estimate :math:`v_i`; in the local parametrization
   by :math:`(w_{L,k},v_i)`, their mean has no derivative
   in :math:`w_{L,k}` or the tilt and their covariance
   with the other statistics is zero. They supply no further
   information for the stated local objective.

   Adjust the marginal residuals by :math:`j` times the
   difference between the pooled effective variance estimate
   and its reference. This cancels the effective variance
   nuisance. Its covariance is the sum in the formula
   before multiplying by the per-coordinate cost. Maximizing
   a scalar contrast then gives the displayed inverse
   covariance. At one reset, within-reset contrasts leave
   the shared variance unknown, so only a contrast
   orthogonal to :math:`j` removes the nuisance.

   With :math:`c=0` and :math:`Lk` fixed, increasing
   :math:`L` decreases :math:`w_{L,k}` and the variance
   of its estimate when :math:`L\geq2`. The marginal
   covariance also decreases in positive semidefinite order
   by Gaussian conditioning. Against a one-reset design
   with more than one reading, one can ignore the variance
   statistic and use its invariant contrast at the lower
   noise level. The best information therefore occurs at
   :math:`L=Lk` and :math:`k=1`.

Even with a positive reset cost, every candidate design has
information at most
:math:`g^\top\Omega(0)^{-1}g/C_{L,k}`. An incumbent of
positive information and this bound reduce the search for
:math:`(L,k)` to a finite set.

For total single-reading variance :math:`0.12^2`, the
following exact examples vary the reset cost and the shared
fraction. The last column is information per cost unit. The
single independent measurement is an admissible design.

.. list-table:: Best common two-level designs in the two-interval example
   :header-rows: 1

   * - Maximum order
     - Shared fraction
     - Reset cost
     - Resets per coordinate
     - Readings per reset
     - Information
   * - 6
     - 0.10
     - 0
     - 2
     - 1
     - 0.00037060
   * - 6
     - 0.10
     - 1
     - 2
     - 2
     - 0.00020032
   * - 6
     - 0.10
     - 4
     - 2
     - 3
     - 0.00010091
   * - 6
     - 0.50
     - 1
     - 2
     - 1
     - 0.00018530
   * - 7
     - 0.10
     - 0
     - 3
     - 1
     - 0.02378324
   * - 7
     - 0.10
     - 1
     - 1
     - 3
     - 0.01430148

At order six the independent resets at the same latent value
restore positive local information. At order seven in the last
row, the extra moment direction already separates the tilt from
the noise, so a single reset with repeated readings is preferable
at that cost. Run
:code:`python -m tools.risk_research.projected_reset_repeat_design`
for the exact search.


Choosing the repeat design with a calibration pilot
---------------------------------------------------

When the two noise components are unknown, an independent
pilot can measure both before committing the rest of the
budget. At each of :math:`r` pilot coordinates, use two
independent resets and two readings per reset. The difference
of the readings in a reset, divided by :math:`\sqrt2`,
has variance :math:`v_i`. The difference of the two reset
means, also divided by :math:`\sqrt2`, has variance
:math:`z=v_s+v_i/2`. The within-reset and between-reset
contrasts are independent Gaussian variables. Thus the pilot
sample means of their squared values, :math:`\hat v_i`
and :math:`\hat z`, satisfy

.. math::

   \frac{2r\hat v_i}{v_i}\sim\chi^2_{2r},
   \qquad
   \frac{r\hat z}{z}\sim\chi^2_r .

Each contrast cancels the latent coordinate. Every pilot
coordinate costs four readings and two resets.

.. prf:proposition:: Information guarantee after pilot-based design selection
   :label: prop-projected-pilot-repeat-guarantee

   Use the design information of
   :prf:ref:`prop-independent-offset-reset-design` with a fixed
   reference support and density model and a finite candidate
   set :math:`\mathcal D`. Suppose the pilot supplies intervals
   :math:`[\underline v_i,\overline v_i]` and
   :math:`[\underline z,\overline z]` jointly covering the
   two variance parameters with probability at least
   :math:`1-\delta`. Then the shared variance lies in

   .. math::

      \left[\max(0,\underline z-\overline v_i/2),
            \max(0,\overline z-\underline v_i/2)\right]

   on the same event. If a reset cost is uncertain, also
   include a simultaneous interval for it.
   For each design :math:`d`, let :math:`L_d` and
   :math:`U_d` be its information evaluated at the upper
   and lower corners of the resulting parameter box.
   Let :math:`d_*` maximize :math:`L_d`. Then the same
   event gives

   .. math::

      I_{d_*}\geq\max_d L_d,\qquad
      \max_d I_d-I_{d_*}\leq \max_d U_d-\max_d L_d.

   For a fixed total budget :math:`B` and actual pilot cost
   :math:`P<B`, the post-pilot information at the leading
   design scale is at least :math:`(B-P)\max_d L_d`.
   The corresponding oracle with the whole budget has
   information at most :math:`B\max_d U_d`.
   These statements use cost fractions without integer
   rounding of the final incomplete repeat group.

.. prf:proof::

   The interval for the shared component follows by
   subtracting half the within-reset variance from the
   between-reset variance. By the Gaussian covariance
   monotonicity proved in the preceding sections, increasing
   either variance cannot increase the design information.
   In a design with at least two resets, the rank-one term
   from estimating the effective variance is also increasing
   in covariance when either variance increases. For a
   single reset the invariant information is a minimum of
   inverse-covariance quadratic forms, which are all
   nonincreasing. Increasing the reset cost increases
   the cost denominator. Hence the corners bracket every
   design simultaneously. Maximizing the lower corner and
   subtracting from the upper bound gives the claimed
   inequalities, and scaling by the available budgets
   gives the information comparison.

The rectangle assumes uncertainty in the two noise variances and
possibly the reset cost, with the other population quantities
fixed at the reference model. The guarantee concerns the
leading information of the selected design conditional on the
pilot. It is separate from the finite-sample power of a test
that also learns the contrast weights.

Pilot cost in the order-seven example
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use reset cost one and admissible designs
:math:`(L,k)\in\{(1,1),(1,2),(1,3),(2,1),(2,2),(3,1)\}`.
The reference total variance is :math:`0.12^2`.
Compare a fixed design :math:`(2,1)` at full budget,
selection at the point pilot estimate, and selection by the
lower information bound from a 95 percent simultaneous
variance rectangle. The two selected designs spend six cost
units per pilot coordinate before starting the cloud.
The table uses the true model information for the selected
design, scaled by the remaining budget and divided by the
oracle information at full budget. Results average 4096
pilot draws. The candidate moment derivatives and evaluation
of post-pilot information use the benchmark density.

.. list-table:: Relative information after charging pilot observations
   :header-rows: 1

   * - Total cost
     - Shared fraction
     - Pilot coordinates
     - Fixed design
     - Plug-in selection
     - Lower-bound selection
   * - 2048
     - 0.10
     - 8
     - 0.776
     - 0.932
     - 0.843
   * - 2048
     - 0.10
     - 32
     - 0.776
     - 0.894
     - 0.819
   * - 2048
     - 0.50
     - 8
     - 0.933
     - 0.884
     - 0.974
   * - 2048
     - 0.50
     - 32
     - 0.933
     - 0.883
     - 0.906
   * - 32768
     - 0.10
     - 32
     - 0.776
     - 0.981
     - 0.899
   * - 32768
     - 0.50
     - 32
     - 0.933
     - 0.968
     - 0.994

The tighter guarantee can sacrifice average information under
low shared noise. It reduces the cost of picking the wrong design
in the higher-shared-noise scenario. At the smaller total budget,
increasing the pilot from eight to 32 coordinates lowers the
average information of both rules in these cases. Run
:code:`python -m tools.risk_research.projected_repeat_pilot`
with NumPy 2.1.1 and SciPy 1.14.1 for the default seed 170141.
The ordering of the comparisons in the table also holds with
seed 393241.


Symmetric non-Gaussian errors and calibration by pairs
------------------------------------------------------

A test that removes a variance shift can still respond to
non-Gaussian measurement errors. Let the projected error be
independent of the latent coordinate and symmetric about zero.
Work near a Gaussian reference and use moments only through a
fixed maximum order. The standard Gaussian deconvolution divides
the formal moment series by its reference Gaussian factor.
If the true error changes by its :math:`\ell`-th cumulant,
the derivative of the deconvolved moment of order :math:`k` is

.. math::

   t_{\ell,k}=\binom{k}{\ell}\mathbb E[X^{k-\ell}]
       \quad(k\geq\ell),

and it vanishes for :math:`k<\ell`. Indeed the log of the
formal error moment series is its cumulant series. After removing
the reference series, differentiation in the cumulant multiplies
the latent series by :math:`t^\ell/\ell!`. Symmetry leaves
only even noise cumulants. Finite moments through the selected
order suffice for this formal calculation.

These directions occur in genuine nearby symmetric error laws.
For finitely many even moments, choose a bounded even score
supported on a fixed finite interval. A polynomial in the even
monomials times that interval indicator can realize any prescribed
derivative of the even moments, including zero derivative of
total mass. Its coefficient matrix is the Gram of the even
monomials against the Gaussian density on that interval, and
is positive definite. Multiplying the Gaussian density by one
plus a sufficiently small multiple of that bounded score gives a
nonnegative normalized density. The change from moments to
cumulants is triangular with ones on its diagonal, so the
specified cumulant directions can be realized independently.

After removing the support nuisance, collect the additional
noise directions as columns of a matrix :math:`C`. The
information for a local tilt among scalar linear contrasts
insensitive to these cumulants is

.. math::

   \min_b (g-Cb)^\top\Omega^{-1}(g-Cb).

It vanishes when :math:`g` lies in the nuisance span. In
particular, two independent noise directions spanning two extra
residuals can remove all tilt information even if a
variance-only calculation retained positive information.

Population calibration from repeat pairs
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At each independently sampled latent coordinate :math:`X`,
take two readings :math:`U_1=X+\epsilon_1` and
:math:`U_2=X+\epsilon_2` with independent, identically
distributed symmetric errors, both independent of :math:`X`.
Store the mean :math:`M=(U_1+U_2)/2` and the half
difference :math:`D=(U_1-U_2)/2`. This design requires
independent error realizations, for example from independent
resets at the same coordinate in the preceding model.

The noise in :math:`M` and the variable :math:`D` have
the same marginal law by symmetry. Consequently, whenever the
moments exist, the latent cumulants are recovered by

.. math::

   \kappa_\ell(X)=\kappa_\ell(M)-\kappa_\ell(D).

The equality uses the two marginal laws and the independence
of the noise in :math:`M` from :math:`X`.

Indeed if the raw error variance is :math:`v` and its fourth
cumulant is :math:`\kappa_4`, then the covariance between
the squared mean error and :math:`D^2` is
:math:`\kappa_4/8`. Expanding their product gives
:math:`(\epsilon_1^2-\epsilon_2^2)^2/16` and
subtracting the product of the second moments gives the
covariance. For general symmetric noise, a joint covariance
calculation is needed when using both parts of a pair.

Local information with pair calibration
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At a Gaussian reference with single-reading variance
:math:`v_0`, the pair mean and half difference are independent,
and the effective projected noise variance is :math:`w_0=v_0/2`.
For unknown even cumulants through the maximum selected order,
the Hermite statistics of :math:`D` computed at :math:`w_0`
have mean derivatives forming an identity in those cumulants.
Under the reference their covariance is diagonal, with entry
:math:`\ell!\,w_0^\ell` for the statistic of order :math:`\ell`.
This follows by multiplying the Gaussian Hermite generating
functions and collecting coefficients. Use these statistics
to remove the corresponding nuisance shifts from the extra
moments of the pair means. If :math:`V_D` denotes their
diagonal covariance, the resulting information per raw row is

.. math::

   \frac12 g^\top\left[\Omega(w_0)+CV_D C^\top\right]^{-1}g.

The factor one half prices two raw readings per pair. The
coefficient is a local Gaussian-reference calculation, so
orthogonality of pair parts is needed only at the reference.
With correlated pair parts at the reference the covariance
would also have the cross terms from this residual subtraction.


For the two-interval example, use reference standard deviation
0.12 per reading. The first three columns below use singleton
data, with different unknown cumulants. The last column uses
calibrated pairs and treats all even cumulants through the
selected maximum order as unknown in the local model.

.. list-table:: Information per raw row under local symmetric noise uncertainty
   :header-rows: 1

   * - Maximum order
     - Unknown variance
     - Unknown variance and fourth cumulant
     - All selected even cumulants unknown
     - Calibrated pairs
   * - 6
     - 0
     - 0
     - 0
     - 0.00036992
   * - 7
     - 0.01302885
     - 0
     - 0
     - 0.02218877
   * - 8
     - 0.01361369
     - 0.01313708
     - 0
     - 0.02246084
   * - 9
     - 0.03162108
     - 0.03050694
     - 0.01197084
     - 0.04056815
   * - 10
     - 0.03203020
     - 0.03203019
     - 0.01197084
     - 0.04068297

At order seven, allowing a fourth-cumulant shift eliminates
the variance-robust singleton signal. Pair calibration restores
information despite allowing additional unknown cumulant
directions, and its covariance accounts for the cost of two
readings. Run
:code:`python -m tools.risk_research.projected_symmetric_noise`
for the exact reference calculations.


Joint paired-moment inference away from Gaussian noise
------------------------------------------------------

The pair means and differences can be used together without
assuming Gaussian error. Retain their full joint sampling
covariance. Let :math:`m` be the vector of latent moments
through order :math:`K`, including :math:`m_0=1`, and let
:math:`e` be the moments of the half difference. Write
:math:`p` for the moments of the pair mean. By symmetry and
independent error realizations, the error in the pair mean
has moments :math:`e`. Define the unit lower triangular
convolution matrix by

.. math::

   T(e)_{kj}=\binom{k}{j}e_{k-j},\qquad 0\leq j\leq k\leq K .

Then :math:`p=T(e)m`. Fit the exact triangular system
with any estimates :math:`\hat p,\hat e` having the
order-zero moment equal to one. Odd moments of :math:`e`
are zero by symmetry.

.. prf:proposition:: Joint covariance and a finite moment error bound
   :label: prop-paired-deconvolution-inference

   Suppose the pair observations are independent between
   coordinates and have moments through order :math:`2K`.
   Use empirical moments in the triangular system. Let
   :math:`P` be the single-pair vector of powers of the mean,
   and let :math:`E` be the powers of the half difference
   with odd orders set to zero. The first-order per-pair
   influence of the recovered moments is

   .. math::

      S=T(e)^{-1}\big[(P-p)-T(m)(E-e)\big].

   Its covariance is the full covariance of this vector.
   Fit a smooth local support model using the first fitted
   marginal moments and form the extra residual :math:`R_N`
   from :math:`N` pairs. Under that null model, let :math:`A`
   be the residual derivative in the recovered moments and
   suppose :math:`\operatorname{Cov}(AS)` is positive
   definite. The fitted covariance :math:`\hat\Omega`
   from the empirical transforms of the pair rows is consistent
   and :math:`N R_N^\top\hat\Omega^{-1}R_N` converges in law
   to a chi-squared variable with dimension equal to the
   number of extra residuals.

   More generally, suppose :math:`|X|\le1` and any moment
   estimates satisfy :math:`\|\hat p-p\|_\infty\le\beta_p`
   and :math:`\|\hat e-e\|_\infty\le\beta_e`. Then

   .. math::

      \|\hat m-m\|_\infty
        \le\|T(\hat e)^{-1}\|_\infty
                \big(\beta_p+(2^K-1)\beta_e\big).

   The matrix norm on the right is computable from the data.

.. prf:proof::

   Differentiate :math:`T(e)m=p`. The convolution derivative
   satisfies :math:`T(\delta e)m=T(m)\delta e`, giving the
   first-order influence. Independent pairs give a multivariate
   central limit theorem for jointly estimated :math:`p,e`.
   The triangular solve and local support fit are smooth near
   the truth, so the residual influence is :math:`AS`.
   Sample covariances of the raw pair powers converge by the
   law of large numbers. The plug-in linear transformations
   converge to the corresponding population ones. Studentizing
   the limiting Gaussian gives the chi-squared law.

   For the finite bound, subtract the two exact triangular
   equations and multiply by :math:`T(\hat e)^{-1}`.
   Since :math:`|m_j|\le1` and the order-zero moment of
   the error is exact, the maximum absolute component of
   :math:`T(\hat e-e)m` is at most
   :math:`(2^K-1)\beta_e`. Taking the induced maximum
   norm gives the bound.

Median-of-means estimates of the paired powers turn known
variance bounds into simultaneous intervals for :math:`p,e`.
A union bound applies even though the two observations in one
pair are dependent. For example, a finite size-controlled
rejection rule uses the distance from :math:`\hat m` to
the set of null moment vectors. Reject only if a verified lower
bound on that distance exceeds the displayed radius. On the
simultaneous moment event, a true null moment vector lies within
the radius.

Finite comparison with a variance-only correction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use the same uniform or tilted latent intervals and fit
marginal orders 1 through 5, retaining orders 6 and 7 for
the chi-squared test. Compare estimating only the variance
from the half differences with estimating every needed even
error moment. Both fits use an empirical joint covariance of
the pair transforms for their respective error model. Raw
error standard deviation is 0.12. The symmetric mixture
uses a Gaussian component of standard deviation 0.08 with
weight 0.85, and a second Gaussian with its variance chosen
to preserve the raw variance. The other noise law is
Gaussian with the same raw variance.

Each entry is the fraction of 256 independent clouds rejected
with the nominal five-percent cutoff. The count is pairs
(two raw readings each). All support fits displayed were
accepted under the stated numerical criteria.

.. list-table:: Rejection rates under paired calibration
   :header-rows: 1

   * - Pairs
     - Raw noise
     - Density tilt
     - Variance only
     - All needed even moments
   * - 8192
     - Gaussian
     - 0
     - 0.039
     - 0.035
   * - 8192
     - Gaussian
     - 0.15
     - 0.750
     - 0.750
   * - 8192
     - Mixture
     - 0
     - 0.137
     - 0.078
   * - 8192
     - Mixture
     - 0.15
     - 0.598
     - 0.336
   * - 32768
     - Mixture
     - 0
     - 0.754
     - 0.078
   * - 32768
     - Mixture
     - 0.15
     - 1.000
     - 0.789

With mixture noise the variance-only test can reject a uniform
latent density as the sample size grows. Calibrating the even
moments lowers that false rejection rate substantially in this
comparison. Its asymptotic cutoff still gives about eight-percent
false rejections in the displayed mixture runs. The finite
radius above provides a separate way to control size when a
conservative variance envelope is available. Run
:code:`python -m tools.risk_research.projected_pair_moment_experiment`
with NumPy 2.1.1 and SciPy 1.14.1 for seed 702019.


Learning variance bounds for finite paired-moment certificates
----------------------------------------------------------------

The finite radius for paired deconvolution needs upper bounds
on variances of the raw moment features. A finite pilot alone
cannot supply an honest bound over all laws of finite variance.
For example, take a law concentrated at zero. If the procedure returns a finite upper bound on its all-zero
data with probability greater than :math:`\delta`, choose
a finite threshold for which the probability of returning a
bound below it still exceeds :math:`\delta`. Change the law to
place small mass :math:`\eta` at a symmetric pair of large
values and leave its remaining mass at zero. Choose
:math:`\eta` so small that the all-zero data probability
:math:`(1-\eta)^n` times the previous probability exceeds
:math:`\delta`. The size of the two large values can make
the variance exceed the threshold.
Thus no such procedure has uniform coverage :math:`1-\delta`
over the finite-variance class. The contamination can keep
all moments finite.

A bound on the kurtosis of each feature gives enough structure.
This is a condition on the powers used as features, rather than
only on the raw measurement noise.

.. prf:proposition:: An independent variance pilot with bounded kurtosis
   :label: prop-paired-variance-envelope-pilot

   For each of :math:`d` features :math:`W_j`, assume
   :math:`\mathbb E[(W_j-\mathbb EW_j)^4]\le\kappa_j V_j^2`,
   where :math:`V_j=\operatorname{Var}(W_j)` and the
   :math:`\kappa_j` are known. For a pilot, use differences
   of independent feature vectors. Take the median of block
   averages of :math:`(W_j-W_j')^2/2` for each feature, and
   denote it by :math:`\hat V_j`. For :math:`0<\rho<1`,
   an odd number of blocks at least
   :math:`8\log(d/\delta)`, each with at least
   :math:`2(\max_j\kappa_j+1)/\rho^2` independent differences,
   gives, simultaneously with probability :math:`1-\delta`,

   .. math::

      V_j\le \overline V_j=\frac{\hat V_j}{1-\rho}
      \le \frac{1+\rho}{1-\rho}V_j .

   A subsequent independent median-of-means stage can use
   the learned envelopes. For block size :math:`m`, set the
   featurewise radius to :math:`2\sqrt{\overline V_j/m}`.
   Using an odd number of blocks at least
   :math:`8\log(d/\delta')` gives simultaneous radii with
   probability at least :math:`1-\delta-\delta'` across
   pilot and estimating samples.

.. prf:proof::

   A squared difference divided by two has mean :math:`V_j`.
   Its variance is half the fourth central moment plus
   :math:`V_j^2/2`, by expanding the fourth power of the
   difference. Chebyshev's inequality makes each pilot block
   accurate to :math:`\rho V_j` with probability at least
   three quarters. Hoeffding's inequality makes its median
   fail with probability at most :math:`\exp(-b/8)` for
   :math:`b` blocks. Union over the features and rescale the
   estimates to get the upper envelopes. Features of variance
   zero have identically zero differences. For the estimating
   sample, condition on the valid pilot and use Chebyshev's
   inequality for the main block averages with the stated
   radii. The same median and union bounds apply.

The dependence on kurtosis in the generic pilot is necessary.
For :math:`\kappa\ge2` take two symmetric laws with probability
:math:`p=1/\kappa` and :math:`p'=p(1+2\rho)`, respectively,
on the two values :math:`\pm1`, and their remaining mass at
zero. Both kurtoses are at most :math:`\kappa`, and the two
variances are :math:`p,p'`. For :math:`0<\rho\le1/4`,
the information divergence per observation is that of two
Bernoulli laws and is bounded above by a constant times
:math:`\rho^2/\kappa`. An upper estimate between the true
variance and :math:`1+\rho` times that variance, with
probability :math:`1-\delta` under either law, distinguishes
the two by thresholding. Data processing for relative
entropy requires divergence of order :math:`\log(1/\delta)`
for such a test when :math:`\delta\le1/4`. Hence the generic
sample order is at least
:math:`\kappa\rho^{-2}\log(1/\delta)` even for one feature.
See also `Catoni on bounded-kurtosis variance estimation`_.

.. _Catoni on bounded-kurtosis variance estimation: https://doi.org/10.1214/11-AIHP454

Propagating featurewise bounds
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The finite paired-deconvolution radius also improves if the
moment estimates keep their separate radii. Suppose
:math:`|m_j|\le u_j` is a known latent moment envelope,
and let :math:`\beta_p,\beta_e` denote the vectors of
coordinatewise moment radii. Put
:math:`B_{kj}=\binom{k}{j}u_{k-j}` for :math:`j\le k`
and zero elsewhere. The triangular equation gives the
entrywise bound

.. math::

   |\hat m-m|
      \le |T(\hat e)^{-1}|\,(\beta_p+B\beta_e).

Indeed the absolute :math:`k`-th component of the convolution
error is bounded by :math:`(B\beta_e)_k`. For symmetric
noise, odd entries of :math:`\beta_e` and the order-zero
entry can be set to zero exactly.

The following comparison uses orders through seven and
:math:`u_j=1` for the previous two-interval model. Use true
feature standard deviations and the population triangular
matrix to compare the coefficients multiplying a common
median-of-means block factor. In the common radius use
the largest standard deviation among powers of each of
the pair means and half differences. In the featurewise radius
use the bound above, and report the largest coordinate.
The last two columns are radius coefficients, before their
common factor :math:`2/\sqrt m`.

.. list-table:: Moment-feature kurtosis and latent moment radii
   :header-rows: 1

   * - Raw noise
     - Kurtosis of :math:`D^2`
     - Kurtosis of :math:`D^4`
     - Kurtosis of :math:`D^6`
     - Common radius
     - Featurewise radius
   * - Gaussian
     - 15.00
     - 207.00
     - 3037.65
     - 2.226231
     - 0.638708
   * - Mixture
     - 55.77
     - 2177.97
     - 75098.47
     - 2.992269
     - 0.841140

Separate feature radii reduce this worst-coordinate coefficient
by more than a factor of three in both cases. The kurtoses
also explain the sample cost of learning generic variance
envelopes for high-order noise powers. A specified noise
family can supply more informative bounds than a featurewise
kurtosis class. Run
:code:`python -m tools.risk_research.projected_paired_variance_envelopes`
for the Gaussian mixture moment calculations.


Variance envelopes for a bounded Gaussian scale mixture
---------------------------------------------------------

A bound on instrument noise can avoid learning the variance
of every high-order feature separately. Suppose each raw error
is centered Gaussian conditional on its random variance,
which has a known upper bound. Raw error realizations in a
pair are independent. Conditional on the two raw variances, the
half difference :math:`D` is Gaussian with variance
:math:`W` equal to their sum divided by four. Write
:math:`0\le W\le\bar w` and :math:`\mu=\mathbb E W`.
The pair mean has the same marginal error law as :math:`D`.

.. prf:proposition:: A common scale pilot for the paired-moment bounds
   :label: prop-paired-bounded-scale-envelope

   Let :math:`q_j=(2j-1)!!` for :math:`j\ge1` and
   :math:`q_0=1`. Suppose a pilot gives an interval
   :math:`[\mu_-,\mu_+]` for :math:`\mu`.
   On that interval event, for every :math:`j\ge1`,

   .. math::

      q_j\mu_-^j
        \le\mathbb E[D^{2j}]
        \le q_j\bar w^{j-1}\mu_+ .

   Therefore :math:`\operatorname{Var}(D^{2j})` is bounded
   by the upper moment of order :math:`4j` minus the
   square of the lower moment of order :math:`2j`. For a
   pair mean :math:`M` with :math:`|X|\le1`, its power
   variance satisfies

   .. math::

      \operatorname{Var}(M^k)
        \le \sum_{j=0}^k\binom{2k}{2j}U_{2j},

   where :math:`U_0=1` and
   :math:`U_{2j}=q_j\bar w^{j-1}\mu_+`.

   If the instrument also supplies a positive lower bound
   :math:`\mu_{\min}\le\mu`, use a median of block
   averages of :math:`D^2` to estimate :math:`\mu`.
   For relative tolerance :math:`0<\rho<1`, blocks of
   size at least
   :math:`4(3\bar w/\mu_{\min}-1)/\rho^2` and an odd
   block count at least :math:`8\log(1/\delta)` give
   relative accuracy :math:`\rho` with probability
   :math:`1-\delta`. Inverting that relative interval
   supplies :math:`[\mu_-,\mu_+]` for the whole set of
   moment variances.

.. prf:proof::

   By conditioning, :math:`\mathbb E[D^{2j}]=q_j\mathbb E[W^j]`.
   Jensen's inequality gives the lower moment bound. The upper
   bound follows from :math:`W^j\le\bar w^{j-1}W`.
   For :math:`M=X+\epsilon` the error is symmetric and
   independent of :math:`X`, so expanding
   :math:`\mathbb E[M^{2k}]` leaves only even error
   powers, with the accompanying even latent powers bounded
   by one. This bounds the variance of :math:`M^k`.
   Finally

   .. math::

      \operatorname{Var}(D^2)
        =3\mathbb E W^2-\mu^2
        \le (3\bar w/\mu_{\min}-1)\mu^2 .

   Chebyshev's inequality yields the stipulated single-block
   accuracy. The median bound is again Hoeffding's inequality
   applied to the indicators of inaccurate blocks.

The bounds supply radii for the main sample estimates of all
needed powers, including high powers of :math:`D`.
They use the scale-mixture restriction to bound variances;
the main sample still estimates the moments needed for the
triangular deconvolution.

The following calculation uses the preceding two noise laws and
illustrates the sizing formulas at their true ratio and nominal
scale variance. The radius coefficients use the population
triangular inverse, with the common block multiplier omitted.
The structured radius uses the variance bounds above with
:math:`\mu_-=\mu_+=\mu` and the support bound
:math:`|X|\le1`. The generic pilot column concerns just
the variance of :math:`D^6`, uses its true kurtosis as
the supplied bound, and counts both observations of each
difference of features. Both block formulas use relative
tolerance one half; a confidence guarantee also multiplies
the block sizes by the required number of independent blocks.

.. list-table:: Structured and generic variance-pilot calculations
   :header-rows: 1

   * - Raw noise
     - Scale ratio
     - Exact feature radius
     - Structured radius
     - Structured observations per block
     - Generic observations per block for :math:`D^6`
   * - Gaussian
     - 1.000
     - 0.639
     - 1.782
     - 32
     - 48620
   * - Mixture
     - 4.148
     - 0.841
     - 2.533
     - 184
     - 1201592

The structured guarantee uses a wider radius because it bounds
many variances using the same noise scale and a latent support
bound. Its pilot cost is far lower than the generic high-power
variance pilot in these examples. Run
:code:`python -m tools.risk_research.projected_structured_variance`
for the exact moment calculations behind the table.


Finite scalar tests with coarse support and paired data
-------------------------------------------------------

A scalar contrast can combine the paired measurements before
estimating its mean. This retains cancellations among the
moment coordinates. Suppose independent pilot data give
moment vectors :math:`\tilde m,\tilde e` and a contrast
:math:`\omega`. Use the remaining pairs to estimate the
mean of the scalar row

.. math::

   Z_\omega=\omega^\top T(\tilde e)^{-1}
                  [P-T(\tilde m)E],

where :math:`P,E` are the raw pair power rows with the
symmetry convention from
:prf:ref:`prop-paired-deconvolution-inference`.
Define the estimate of the latent contrast by adding
:math:`\omega^\top\tilde m` to the median-of-means estimate
of :math:`\mathbb E[Z_\omega\mid\text{pilot}]`.

.. prf:proposition:: An exact pilot remainder for the scalar paired contrast
   :label: prop-scalar-paired-orthogonal

   Conditional on the pilot, the population target of the
   scalar procedure differs from :math:`\omega^\top m`
   by exactly

   .. math::

      \omega^\top T(\tilde e)^{-1}T(e-\tilde e)(m-\tilde m).

   In particular both pilot errors must enter the remainder.
   If :math:`|\tilde m-m|\le b_m` and
   :math:`|\tilde e-e|\le b_e` componentwise, its absolute
   value is at most
   :math:`|\omega^\top T(\tilde e)^{-1}|\,T(b_e)b_m`.
   Conditional on a valid pilot variance bound
   :math:`V_\omega\ge\operatorname{Var}(Z_\omega\mid
   \text{pilot})`, main blocks of size :math:`n_b` give
   sampling radius :math:`2\sqrt{V_\omega/n_b}`
   using an odd number of blocks at least
   :math:`8\log(1/\delta)`. Add this radius to the
   pilot remainder bound.

.. prf:proof::

   Convolution is symmetric, so
   :math:`T(\tilde m)e=T(e)\tilde m`. Thus the expectation
   of :math:`P-T(\tilde m)E` equals
   :math:`T(e)(m-\tilde m)`. Multiply by the pilot inverse
   and add the pilot contrast to obtain the exact remainder.
   The absolute value bound follows entrywise. Given the
   pilot, the scalar rows are independent across pairs.
   Chebyshev's inequality bounds each block failure by
   one quarter and Hoeffding's inequality bounds the
   median failure by :math:`\delta`.

A coarse two-interval description can also bound the null
contrast. Write its fitted uniform moment map as :math:`F(\theta)`,
where :math:`\theta=(a_1,b_1,a_2,b_2,w)` includes one mass.
Let :math:`\theta_0` be a reference with
:math:`\|\theta-\theta_0\|_\infty\le r` under the null.
Assume both parameter values have ordered intervals within
:math:`[-1,1]` and masses between zero and one. Choose the
contrast so that
:math:`\omega^\top J_\theta(\theta_0)=0`.
For :math:`P_\omega(x)=\sum_k\omega_k x^k`, Taylor's
formula gives the explicit support allowance

.. math::

   |\omega^\top(F(\theta)-F(\theta_0))|
        \le \frac{r^2}{2}
               \big(\|P_\omega''\|_\infty+4\|P_\omega'\|_\infty\big),

with suprema over :math:`[-1,1]`. To see this, represent
each interval by affine interpolation at a uniform coordinate
:math:`t\in[0,1]`. On the path from :math:`\theta_0`
to :math:`\theta` the two interval points each have
derivative bounded by :math:`r`. The mass derivatives are
opposite and bounded by :math:`r`. Two derivatives of the
weighted polynomial averages give at most
:math:`r^2\|P_\omega''\|_\infty` from the two within-interval
terms and :math:`4r^2\|P_\omega'\|_\infty` from the mixed
terms. The first derivative vanishes by the choice of contrast.

Reject when the absolute difference between the estimated scalar
contrast and the reference null contrast exceeds the sum of this
support allowance, the pilot remainder, and the main sampling
radius. With valid pilot bounds this event has conditional
probability at most :math:`\delta` under the null. Add the
pilot failure probability for unconditional size control.

Reference width comparison
~~~~~~~~~~~~~~~~~~~~~~~~~~

For the extra order-seven contrast in the two-interval
example, the absolute latent signal at tilt 0.15 and fixed
support is 0.000712921. The coefficient bound
:math:`\sum_k (k(k-1)+4k)|\omega_k|` for the support
curvature term is 147.759609. At :math:`r=0.001` it
therefore charges about 0.000073880 of that signal.

The table compares sampling-radius coefficients using the
reference population moments. The featurewise column
transfers the separate standard deviations through the
triangular inverse, taking absolute values before adding
their contributions to the scalar contrast. The scalar
column uses the exact standard deviation of the paired
influence, including the mean--difference covariance.
The common main block factor :math:`2/\sqrt{n_b}`
is omitted in both columns. Pilot uncertainty and cost
are separate from these reference coefficients.

.. list-table:: Reference sampling coefficients for the scalar contrast
   :header-rows: 1

   * - Raw error
     - Featurewise coefficient
     - Scalar coefficient
   * - Gaussian
     - 1.773216
     - 0.026241
   * - Mixture
     - 2.097151
     - 0.046893

Combining the terms before bounding variance reduces the
coefficient by factors of about 68 and 45 in these examples.
The pilot remainder and the uncertainty of the scalar
variance must still be priced when converting that gain to
a finite test. Run
:code:`python -m tools.risk_research.projected_scalar_moment_bounds`
for the exact paired covariance calculations.


Allocating separate pilots for a scalar finite test
---------------------------------------------------

The scalar procedure has two pilot costs. The first controls
the product remainder from estimating the noise and latent
moments. The second can estimate the variance of the fixed
scalar row after conditioning on the first pilot. Let
:math:`N` be the budget in independent pairs,
:math:`s` pairs used for the moment pilot, and
:math:`t` pairs for the scalar variance pilot. Use
:math:`n=N-s-t` pairs for the final contrast.

Suppose the moment pilot gives componentwise errors
of order :math:`s^{-1/2}` with uniform constants and the
triangular inverse and contrast are bounded. The product
remainder is then at most :math:`A/s`, for a suitable
positive constant :math:`A`. After fixing the scalar row
using the first pilot, apply median-of-means to squared
differences of independent scalar rows from the second pilot.
A known conditional fourth-moment envelope yields an absolute
variance error radius proportional to :math:`t^{-1/2}`.
On the variance event the sample estimate plus this radius
is at most :math:`V+C/\sqrt t`, where :math:`V>0`
is the true conditional scalar variance and :math:`C`
is a positive constant. Pricing the main-stage variance and
support allowance separately gives the sampling radius model

.. math::

   {\cal R}(s,t)=\frac{A}{s}
           +B\sqrt{\frac{1+D/\sqrt t}{N-s-t}},
              \qquad A,B,D>0 .

Here :math:`B` includes the true standard deviation and
the main block cost. The ratio :math:`D` is the variance
uncertainty constant divided by :math:`V`. Pilot events
and the main sampling event can be combined by a union bound.

.. prf:proposition:: Optimal continuous allocations for the two pilot costs
   :label: prop-two-pilot-paired-allocation

   With fixed positive :math:`A,B,D`, the unique
   continuous minimizer of :math:`{\cal R}` satisfies,
   writing :math:`n=N-s-t`,

   .. math::

      s=\sqrt{2A/B}\;n^{3/4}(1+D/\sqrt t)^{-1/4},
      \qquad
      2t^{3/2}+2Dt=Dn.

   As :math:`N\to\infty`, these counts satisfy

   .. math::

      s\sim\sqrt{2A/B}\,N^{3/4},\qquad
      t\sim(D/2)^{2/3}N^{2/3},\qquad
      {\cal R}(s,t)\sim B/\sqrt N.

.. prf:proof::

   The radius grows without bound at the boundary
   :math:`s=0`, :math:`t=0`, or :math:`n=0`.
   Differentiating at an interior minimizer gives the
   two equations. For fixed :math:`n>0` the second
   equation has one positive solution :math:`t(n)`
   increasing in :math:`n`. Then the first gives
   :math:`s(n)` increasing in :math:`n` too.
   Consequently :math:`n+s(n)+t(n)=N` has a unique
   root. This also provides a nested scalar search for
   the optimal allocation.

   Choosing positive counts of orders :math:`N^{3/4}`
   and :math:`N^{2/3}` makes
   :math:`\sqrt N{\cal R}(s,t)` tend to :math:`B`.
   Since :math:`{\cal R}\ge B/\sqrt n`, the
   minimizing main count therefore satisfies
   :math:`n/N\to1`. The two equations give the claimed
   pilot asymptotics and the limiting radius.

Reference calculation for the order-seven contrast
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The table uses the reference scalar contrast of the preceding
section. For the moment pilot it uses the true feature
variances and the population inverse to evaluate the
coefficient of the product bound. The scalar variance
and its fourth central moment come from the exact joint
pair law. The moment, variance and main block counts used
in the constants are 53, 35 and 33, respectively. The
calculation describes a reference budget, with continuous
counts and without the separate support allowance.

.. list-table:: Reference fractions and radius after both pilots
   :header-rows: 1

   * - Raw error
     - Budget in pairs
     - Moment pilot fraction
     - Variance pilot fraction
     - Radius
   * - Gaussian
     - 32768
     - 0.419
     - 0.170
     - 0.009459
   * - Gaussian
     - 1000000
     - 0.296
     - 0.139
     - 0.000710
   * - Gaussian
     - 100000000
     - 0.140
     - 0.054
     - 0.000039
   * - Mixture
     - 32768
     - 0.317
     - 0.221
     - 0.029352
   * - Mixture
     - 1000000
     - 0.227
     - 0.223
     - 0.002017
   * - Mixture
     - 100000000
     - 0.122
     - 0.133
     - 0.000084

These radii price a conservative guarantee, whereas the previous
finite rejection rates used a studentized limit. The fact that a
reference radius exceeds the tilt signal at a given budget limits
this guarantee for that budget. Run
:code:`python -m tools.risk_research.projected_two_pilot_allocation`
for the population moment calculation and allocation search.


A clipped scalar rule with one moment pilot
-------------------------------------------

A known conditional fourth-moment envelope also permits a
variance-sensitive bound based on the main sample. After the
moment pilot fixes the row :math:`Z=Z_\omega`, suppose
:math:`\mathbb E[|Z|^4\mid\text{pilot}]\le U`. For
example, a bounded Gaussian scale model controls the
:math:`L^4` norms of powers of the pair mean and half
difference. Combining those norms with the absolute polynomial
coefficients yields a conditional envelope.

For independent main rows, let
:math:`Y_i=\max(-\tau,\min(Z_i,\tau))`. Write
:math:`\bar Y` and :math:`\hat V_Y` for their sample
mean and unbiased variance.

.. prf:proposition:: Finite radius for the clipped scalar contrast
   :label: prop-clipped-scalar-paired-certificate

   For a threshold :math:`\tau>0` fixed before the main
   sample, the following conditional bound holds with
   probability at least :math:`1-\delta`:

   .. math::

      |\bar Y-\mathbb E[Z\mid\text{pilot}]|
         \le
           \sqrt{\frac{2\hat V_Y\log(4/\delta)}{n}}
           +\frac{14\tau\log(4/\delta)}{3(n-1)}
           +\frac{27U}{256\tau^3} .

   Add the pilot remainder and coarse support allowance
   from the preceding scalar test to obtain the null rejection
   threshold. When :math:`U>0`, the two deterministic
   clipping terms are smallest at

   .. math::

      \tau=\left(
        \frac{(81U/256)\,3(n-1)}{14\log(4/\delta)}
      \right)^{1/4}.

   Their sum is of order :math:`n^{-3/4}` at this
   threshold for fixed :math:`U,\delta`.

.. prf:proof::

   On :math:`[-\tau,\tau]`, the empirical Bernstein
   inequality of `Maurer and Pontil`_ gives the first
   two terms for
   :math:`|\bar Y-\mathbb E[Y\mid\text{pilot}]|`
   by applying the one-sided result in both directions.
   For :math:`x\ge\tau` the maximum of
   :math:`(x-\tau)/x^4` occurs at :math:`x=4\tau/3`
   and equals :math:`27/(256\tau^3)`. This bounds the
   change in population mean under clipping by the third
   term. Minimizing :math:`a\tau+b/\tau^3` for the two
   positive coefficients gives the proposed threshold.
   The sample variance in the first term is evaluated
   at that threshold.

.. _Maurer and Pontil: https://arxiv.org/abs/0907.3740

Clipping is a contraction, so the clipped population variance
is at most that of :math:`Z`, by the independent-copy
variance identity. The population variance converges to that
of :math:`Z` as the threshold grows, and a bounded fourth
moment makes the sample variance consistent along this sequence.
The finite radius uses the observed clipped sample variance.

Reference comparison with a variance pilot
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For the order-seven contrast, keep the same nominal population
constants for the moment pilot. The reference calculation
uses the true scalar variance in place of the random clipped
sample variance, the exact fourth moment at the reference,
and main error probability 0.02. The clipping terms are kept.
Pilot counts minimize the respective reference radius. Both
columns omit the separate support allowance.

.. list-table:: Reference radius with clipping or a variance pilot
   :header-rows: 1

   * - Raw error
     - Budget in pairs
     - Clipped-rule moment pilot fraction
     - Clipped-rule radius
     - Two-pilot radius
   * - Gaussian
     - 32768
     - 0.643
     - 0.003876
     - 0.009459
   * - Gaussian
     - 1000000
     - 0.474
     - 0.000268
     - 0.000710
   * - Gaussian
     - 100000000
     - 0.237
     - 0.000013
     - 0.000039
   * - Mixture
     - 32768
     - 0.558
     - 0.009188
     - 0.029352
   * - Mixture
     - 1000000
     - 0.412
     - 0.000615
     - 0.002017
   * - Mixture
     - 100000000
     - 0.217
     - 0.000027
     - 0.000084

Clipping lowers the reference radius in both noise models,
even after charging its larger moment pilot. The feasible
fourth-moment envelope and the support allowance govern how
much of this gain transfers to a particular experiment. Run
:code:`python -m tools.risk_research.projected_clipped_allocation`
for the reference optimization.


Calibrated and scale-only fourth-moment envelopes
-------------------------------------------------

For the clipped test, a fourth-moment envelope can depend on
the amount of calibration information. Given the moment pilot,
write the scalar row as :math:`Z=P(M)-Q(D)`, for two
polynomials :math:`P,Q`. When the pair noise is a bounded
Gaussian scale mixture with effective variance cap
:math:`\bar w` and mean effective variance bound
:math:`\mu_+`, put

.. math::

   b_j=\left((4j-1)!!\,\bar w^{2j-1}\mu_+\right)^{1/4}
           \quad (j\ge1).

If :math:`|X|\le1`, one uniform fourth-moment envelope is

.. math::

   U_{\mathrm{scale}}=
   \left[
      \|P-Q(0)\|_\infty+
      \sum_{j\ge1}
      \left(\frac{\|P^{(j)}\|_\infty}{j!}+|q_j|\right)b_j
   \right]^4,

where :math:`q_j` is the coefficient of :math:`D^j`
in :math:`Q` and the suprema are over :math:`[-1,1]`.
To derive the bound, expand :math:`P(X+\epsilon)` exactly in
powers of the effective error about :math:`X`, then use the
:math:`L^4` triangle inequality. The moment bounds for both
the effective error and :math:`D` come from
:prf:ref:`prop-paired-bounded-scale-envelope`. Eight
subintervals and Bernstein coefficients give explicit bounds
on the polynomial suprema in the numerical example. On each
subinterval a polynomial is a convex combination of its
Bernstein coefficients, so its absolute supremum is at most
the largest absolute coefficient.

If the full raw noise law is known, one can retain more
cancellation. For a Gaussian scale mixture in particular,
conditioning on raw variances :math:`u,v` makes the mean
error and half difference a centered bivariate Gaussian
with equal variance :math:`(u+v)/4` and covariance
:math:`(u-v)/4`. Integrating :math:`[P(x+\epsilon)-Q(D)]^4`
under this law gives a polynomial :math:`G(x)` of degree
at most four times the maximum contrast order. Its maximum
over :math:`[-1,1]` bounds the fourth moment uniformly over
latent densities on that interval. The calculation keeps the
mean--difference cross terms and uses Gaussian product moments
before applying a Bernstein bound to :math:`G`.

For the order-seven contrast, the comparison below fixes the
moment pilot at the reference noise and uniform latent moments.
The error law stays fixed when the latent density is tilted.
Thus the paired contrast has zero product remainder in this
comparison. The oracle column uses the exact fourth moment under
the uniform null. The known-noise column uses the envelope over
all latent positions with the raw noise distribution given.
The scale-only column uses the variance cap and the true mean
effective variance as a supplied bound.


The three fourth-moment values in the Gaussian example are
0.00010937, 0.02734994 and 0.10254438. With the symmetric
Gaussian mixture they are 0.03560573, 1.69544400 and 48.29870941.
Each entry below is a rejection rate from 128 clouds at main
error probability 0.02. The fourth procedure adds the coarse
support allowance with :math:`r=0.001` to the scale-only
test. The latent intervals themselves stay fixed in the
simulations.

.. list-table:: Rejection rates at tilt 0.15 by available noise information
   :header-rows: 1

   * - Raw error
     - Pairs
     - Oracle
     - Known noise
     - Scale only
     - Scale and coarse support
   * - Gaussian
     - 32768
     - 0.031
     - 0
     - 0
     - 0
   * - Gaussian
     - 131072
     - 1.000
     - 0.008
     - 0
     - 0
   * - Gaussian
     - 524288
     - 1.000
     - 1.000
     - 1.000
     - 1.000
   * - Mixture
     - 131072
     - 0
     - 0
     - 0
     - 0
   * - Mixture
     - 524288
     - 1.000
     - 0.016
     - 0
     - 0

All corresponding uniform-null runs gave zero rejections
on these 128-cloud samples. With the mixture, even knowing
its full noise law leaves a loose envelope when it must cover
every latent position. The finite test uses the observed sample
variance, so this comparison isolates the fourth-moment envelope
and, in the last column, the extra support allowance.
Run :code:`python -m tools.risk_research.projected_clipped_experiment`
with NumPy 2.1.1 and SciPy 1.14.1 for seed 127087.


A fourth-moment envelope for the uniform null family
-----------------------------------------------------

A size guarantee for a test only needs a fourth-moment
envelope under the null fitted by that test. With the raw
noise law specified, retain the conditional fourth-moment
polynomial :math:`G(x)` of the clipped contrast. Its supremum
over positions can be much larger than its average over the
uniform null family.

Let the reference intervals be :math:`I_1^0,I_2^0` with
first mass :math:`w_0` and let :math:`h_1,h_2` be their
uniform averages of :math:`G`. Suppose the null intervals
remain within :math:`[-1,1]`, each endpoint is within
:math:`r` of the corresponding reference, and
:math:`|w-w_0|\le r`. A uniform null envelope is

.. math::

   U_{\mathrm{null}}
     =w_0h_1+(1-w_0)h_2
       + r\big(\|G'\|_\infty+|h_1-h_2|\big),

where the supremum is over :math:`[-1,1]`. Couple each
uniform interval to its reference at the same quantile.
Endpoint perturbations move every such quantile by at most
:math:`r`, so each average changes by at most
:math:`r\|G'\|_\infty`. Their two weights sum to one.
Then changing the mass on the reference averages contributes
at most :math:`r|h_1-h_2|`. This proves the bound for all
nulls in the coarse support and mass region. If a pilot defines
that region, combine its coverage event with the conditional
main test guarantee.

This envelope can be used together with the quadratic
support allowance in the latent contrast. The two allowances
price different changes: the former bounds a fourth moment
and the latter bounds the null mean contrast. Both use the
same coarse support radius.



In the two examples with :math:`r=0.001`, the null-family
fourth-moment envelopes are 0.001060279 for Gaussian noise
and 0.073792501 for mixture noise. The corresponding
position-uniform envelopes are 0.027349941 and 1.695444004.
As before, fix the contrast using the reference moment
pilot and keep the noise law unchanged under tilting. The
last column adds the coarse support allowance to the
null-family envelope.

.. list-table:: Rejection at tilt 0.15 using a null-family envelope
   :header-rows: 1

   * - Raw noise
     - Pairs
     - Position-uniform envelope
     - Null-family envelope
     - Null-family envelope and coarse support
   * - Gaussian
     - 131072
     - 0.008
     - 0.992
     - 0.938
   * - Gaussian
     - 524288
     - 1.000
     - 1.000
     - 1.000
   * - Mixture
     - 131072
     - 0
     - 0
     - 0
   * - Mixture
     - 524288
     - 0.016
     - 1.000
     - 1.000

Each cell uses the same 128 clouds per setting as the
preceding experiment. All uniform-null clouds were accepted.
The empirical gain comes from averaging the conditional
fourth moment over the null family, even with the support
uncertainty allowance. Run
:code:`python -m tools.risk_research.projected_null_envelope_experiment`
with NumPy 2.1.1 and SciPy 1.14.1 for the default seed 127087.


Allowing uncertainty in a two-scale calibration
-----------------------------------------------

Suppose the raw Gaussian scale mixture has known component
variances :math:`a<b` and unknown weight :math:`w` on
the larger variance. The half-difference variance is
:math:`\mu=(a+w(b-a))/2`. Thus an independent interval for
:math:`\mu` from the scale pilot gives an interval
:math:`W` for :math:`w` by affine inversion and
intersection with :math:`[0,1]`. Conditional on the first
pilot, hold the contrast polynomials fixed.

Let :math:`G_{aa},G_{ab},G_{bb}` be the conditional
fourth-moment polynomials for the three pairs of scale labels,
with :math:`G_{ab}` averaging the two orders of the
different labels. Let :math:`U_{aa},U_{ab},U_{bb}` be
their coarse uniform-null envelopes. The following is a
fourth-moment envelope over all nulls in the coarse support
region and all weights in :math:`W`:

.. math::

   \sup_{w\in W}
       \left[(1-w)^2U_{aa}+2w(1-w)U_{ab}+w^2U_{bb}\right].

The inequality follows by conditioning on the two independent
scale labels, then applying the earlier null-family bound to
each label pair. The maximum of this quadratic is obtained
by checking both endpoints and any interior stationary point.

The same interval prices the unknown error moments in the
pilot remainder. If :math:`\tilde e=e(w_0)`, set
:math:`(b_e)_k=\sup_{w\in W}|e_k(w)-e_k(w_0)|`.
These are maxima of absolute quadratics, with odd and
order-zero errors equal to zero. If the pilot latent moments
are those of the reference null support and mass
:math:`\theta_0`, then on the coarse null family

.. math::

   (b_m)_0=0,\qquad (b_m)_k=r(k+2)\quad(k\ge1)

is a valid componentwise error bound. Coupling interval
quantiles bounds the change of :math:`x^k` by
:math:`kr` on :math:`[-1,1]`. The difference in mass
contributes at most :math:`2r`. Use these vectors in
:prf:ref:`prop-scalar-paired-orthogonal`.

For the previous mixture, take :math:`w_0=0.15` and
:math:`r=0.001`. The table uses intervals centered at
:math:`w_0` and reports the fourth-moment envelope and
the absolute bound for the product remainder, separately
from the coarse support term and the main sampling radius.

.. list-table:: Calibration interval and two null allowances
   :header-rows: 1

   * - Weight interval half-width
     - Fourth-moment envelope
     - Pilot product allowance
   * - 0
     - 0.073793
     - 0
   * - 0.01
     - 0.082647
     - 0.000068
   * - 0.03
     - 0.101834
     - 0.000204
   * - 0.05
     - 0.122991
     - 0.000341

The fourth-moment envelope remains much smaller than the
position-uniform envelope. The direct product allowance
can take up a larger share of the order-seven tilt signal
of about 0.000713. Run
:code:`python -m tools.risk_research.projected_mixture_envelope`
for the exact extrema.


A joint null mean allowance for noise and support
-------------------------------------------------------

The support allowance and the pilot product allowance can
be combined before taking absolute values. Use the same
two-scale calibration interval :math:`W`. Let
:math:`e(w)` be the effective error moments, fix the
pilot noise moments at :math:`e(w_0)`, and use the
reference null moments :math:`F(\theta_0)` as the
pilot latent moments. For a weight :math:`w\in W` define
the transformed row

.. math::

   v(w)^\top=\omega^\top T(e(w_0))^{-1}T(e(w)).

Then the population null mean of the scalar row, centered
at the reference, is exactly

.. math::

   v(w)^\top\big(F(\theta)-F(\theta_0)\big).

This follows from convolution symmetry as in
:prf:ref:`prop-scalar-paired-orthogonal`. Under the coarse
support and mass condition, an allowance uniform over
the calibration interval is

.. math::

   r\sum_j \sup_{w\in W}
      |(v(w)^\top J_\theta(\theta_0))_j|
      +\frac{r^2}{2}
         \sum_k [k(k-1)+4k]\sup_{w\in W}|v_k(w)|.

Indeed, Taylor expansion in :math:`\theta` leaves the
displayed first derivative and a remainder bounded by the
same polynomial curvature argument as before, applied now
to the polynomial with coefficients :math:`v(w)`.
All terms maximized over :math:`w` are absolute quadratics
for a two-scale mixture. At :math:`w=w_0` the first
derivative vanishes. For nearby weights, keeping it in
matrix form retains cancellations lost by bounding each
moment error before convolution.

For the order-seven contrast, take the calibration interval
:math:`[0.12,0.18]` and :math:`r=0.001`. The separate
support and product allowances sum to 0.000278240. The
joint allowance is 0.000081710. Both use the fourth-moment
envelope 0.101834499 and the same main confidence rule.



The following comparison uses fixed pilot weight 0.15 and a
true weight inside the reported interval. Both rules are
evaluated on the same 128 clouds at each setting, with
nominal main error probability 0.02. They use the same
fourth-moment envelope. The budget counts main pairs after
the fixed pilot information.

.. list-table:: Rejections at tilt 0.15 with the two null mean allowances
   :header-rows: 1

   * - Pairs
     - True mixture weight
     - Separate allowances
     - Joint allowance
   * - 262144
     - 0.12
     - 0
     - 0.117
   * - 262144
     - 0.15
     - 0
     - 0.016
   * - 262144
     - 0.18
     - 0
     - 0
   * - 524288
     - 0.12
     - 0.500
     - 1.000
   * - 524288
     - 0.15
     - 0.055
     - 0.992

The corresponding uniform-null clouds in these settings were
all accepted. Using the joint null mean bound substantially
reduces the effect of calibration uncertainty on detection
in this example. Run
:code:`python -m tools.risk_research.projected_joint_null_allowance`
with NumPy 2.1.1 and SciPy 1.14.1 for seed 187469.


Recovering both noise scales from independent reset pairs
----------------------------------------------------------

The two component variances can be learned from repeat
differences as well. Assume a known positive upper bound
:math:`B_0` on the raw Gaussian variance. Normalize the
random raw variance by :math:`B_0`, calling the result
:math:`S\in[0,1]`. With two independent raw errors at
the same latent position, define the normalized difference

.. math::

   D_*=\frac{U_1-U_2}{\sqrt{2B_0}}.

Its conditional variance is
:math:`T=(S_1+S_2)/2`. Thus its even moments of orders
two, four and six, divided by :math:`1,3,15` respectively,
give the first three moments :math:`m_1,m_2,m_3` of
:math:`T`. The following are the corresponding mean,
variance, and third cumulant of :math:`S`:

.. math::

   \mu=m_1,\qquad
   v=2(m_2-m_1^2),\qquad
   c=4(m_3-3m_2m_1+2m_1^3).

.. prf:proposition:: Two-scale recovery and its conditioning
   :label: prop-unknown-gaussian-scale-inverse

   If :math:`S` takes two values :math:`a<b`, with
   mass :math:`w` at :math:`b`, suppose
   :math:`v>0`. Put :math:`t=c/v` and
   :math:`\Delta=\sqrt{t^2+4v}`. Then

   .. math::

      a=\mu-(\Delta-t)/2,\qquad
      b=\mu+(\Delta+t)/2,\qquad
      w=(1-t/\Delta)/2 .

   If :math:`v\ge\nu>0` and all three estimated
   :math:`m_j` are within :math:`\beta`, then for
   :math:`\beta` smaller than a fixed constant times
   :math:`\nu`, the errors in the two scale estimates are
   :math:`O(\beta/\nu)` and the weight error is
   :math:`O(\beta/\nu^{3/2})`, with universal constants
   under the normalization.

.. prf:proof::

   Cumulants add for independent variables and scale by the
   corresponding powers of a scalar. This gives the formulas
   for :math:`\mu,v,c` from the averaging law for :math:`T`.
   For the two-atom law,
   :math:`v=w(1-w)(b-a)^2` and
   :math:`c=v(1-2w)(b-a)`. These identities imply the
   displayed inverse.

   All true moments of :math:`T` lie in :math:`[0,1]`,
   so the three cumulant errors are :math:`O(\beta)`.
   With :math:`\beta` small compared with :math:`\nu`,
   the estimated variance is at least :math:`\nu/2`.
   Since :math:`|t|\le\Delta\le1`, subtracting the two
   ratios gives error :math:`O(\beta/\nu)` in :math:`t`.
   The separation is the Euclidean norm of
   :math:`(t,2\sqrt v)`. Its error is
   :math:`O(\beta/\nu)` by the reverse triangle inequality
   and the lower variance bound. The formulas for the scales
   preserve that order. In the weight formula, divide the
   errors by the estimated separation, which is at least
   :math:`\sqrt{2\nu}`. Using :math:`|t/\Delta|\le1`
   bounds the weight error by :math:`O(\beta/\nu^{3/2})`.

The normalized difference is a Gaussian scale mixture with
variance at most one, so its raw moments through order twelve
are bounded by their standard Gaussian counterparts. A
median-of-means estimate of the three divided even moments
therefore achieves :math:`\beta` with :math:`O(\beta^{-2}
\log(1/\delta))` independent pairs. Detecting
:math:`v\ge\nu` versus :math:`v=0` takes
:math:`O(\nu^{-2}\log(1/\delta))` pairs by thresholding
the recovered variance. Estimating the mixture weight to a
small absolute error :math:`\varepsilon` when :math:`v\ge\nu`
takes :math:`O(\varepsilon^{-2}\nu^{-3}\log(1/\delta))` pairs.

Noise-only lower bounds near coincident scales
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These orders already arise with known latent calibration
coordinates. Fix :math:`\mu=1/2` on the normalized scale.
Take :math:`\nu>0` small and choose two scale atoms
with mean :math:`\mu` and variance :math:`\nu`.
For weights in :math:`[1/4,3/4]`, the atoms are

.. math::

   a=\mu-\sqrt{\nu w/(1-w)},\qquad
   b=\mu+\sqrt{\nu(1-w)/w}.

They lie in :math:`[3/8,5/8]` for all such weights
when :math:`\nu` is sufficiently small. Write
:math:`f_s` for the density of a centered Gaussian with
variance :math:`s`, and use the norm
:math:`L^2(f_{3/8}^{-1})`. The first three derivatives in
:math:`s` have bounded norms for
:math:`s\in[3/8,5/8]`: each is a polynomial in the
observation times :math:`f_s`, and the ratio
:math:`f_s^2/f_{3/8}` has a uniformly decaying Gaussian
tail. Every mixture density in this variance range also
dominates a fixed multiple of :math:`f_{3/8}`.

For testing a single variance :math:`\mu` against a mixture
of the same mean, Taylor expansion at :math:`\mu` cancels
the first-order term. The norm of the density difference is
:math:`O(\nu)`, giving chi-squared divergence
:math:`O(\nu^2)`. For comparing weights at the same
:math:`\mu,\nu`, the second-order term is also common.
The remaining Taylor term has norm :math:`O(\nu^{3/2})`.
Its derivative in :math:`w` has the same order:
the differentiated weights multiply cubic remainders, and
each differentiated atom is :math:`O(\sqrt\nu)` times
a quadratic remainder derivative. Thus weights separated
by :math:`h` give divergence :math:`O(h^2\nu^3)`.

Relative entropy of independent raw readings adds and is
bounded above by this chi-squared divergence per reading.
A test with both errors at most :math:`\delta\le1/4`
requires relative entropy of order :math:`\log(1/\delta)`
by data processing to its binary decision. The detection
cost is therefore at least
:math:`\Omega(\nu^{-2}\log(1/\delta))`. Choosing weights
separated by :math:`3\varepsilon` inside
:math:`[1/4,3/4]`, for :math:`0<\varepsilon\le1/12`,
gives the weight-estimation lower order
:math:`\Omega(\varepsilon^{-2}\nu^{-3}\log(1/\delta))`.
Paired differences can be formed from those raw errors, so
using them cannot improve these lower orders. The paired
upper bounds have the same orders up to constants.

Run :code:`python -m tools.risk_research.projected_unknown_scales`
for exact inversion and local Jacobian calculations as the
two component variances approach one another.



The table shrinks the two component variances toward their
fixed average while keeping the larger-component weight at
0.15. Condition numbers are row sums of absolute entries of
the inverse Jacobian, for componentwise error in the three
moments of :math:`T`. The scale columns refer to normalized
variances.

.. list-table:: Inverse sensitivity as the noise scales coalesce
   :header-rows: 1

   * - Relative separation
     - Mixing variance
     - Lower variance condition
     - Upper variance condition
     - Weight condition
   * - 1
     - 0.1016422
     - 17.36
     - 71.55
     - 27.42
   * - 0.5
     - 0.0254106
     - 57.01
     - 274.15
     - 198.43
   * - 0.25
     - 0.0063526
     - 203.54
     - 1060.19
     - 1483.04
   * - 0.125
     - 0.0015882
     - 765.42
     - 4155.67
     - 11405.72


A moment-envelope certificate for an arbitrary scale law
---------------------------------------------------------

A fixed number of noise scales is unnecessary for bounding
the fourth moment of the scalar contrast. Let the independent
normalized raw variances be :math:`S_1,S_2\in[0,1]`, and
fix the contrast using the pilot. Conditional on these two
variances and the latent coordinate, the fourth moment of the
scalar paired row is a polynomial. Each monomial contribution
is a mixed Gaussian moment of the pair mean error and half
difference. If the contrast uses powers through order :math:`K`,
the degree in either scale is at most :math:`2K`.

Take a common Bernstein degree :math:`d` at least that
large and expand the conditional polynomial in the two
scale variables. Let :math:`B_{ij}` be an upper bound
on the null expected coefficient in positions :math:`i,j`.
For a specified uniform null these entries are integrals
over its two intervals. For a coarse null family, the
quantile-coupling envelope can be applied to each coefficient
as a function of the latent coordinate. The Bernstein weights
are nonnegative, so coefficientwise upper bounds also bound
their mixture.

.. prf:proposition:: A finite dual certificate from scale moment intervals
   :label: prop-unknown-scale-law-envelope

   Write :math:`p_i=\mathbb E[b_{i,d}(S)]` for the common
   scale law, where :math:`b_{i,d}` is the degree-:math:`d`
   Bernstein basis. The vector :math:`p` is a probability
   vector and the fourth moment is at most
   :math:`\sum_{ij}p_i p_j B_{ij}`. For
   :math:`0\le k\le d`, put
   :math:`\phi_{ik}=\binom{i}{k}/\binom{d}{k}`,
   with numerator zero if :math:`i<k`. Then

   .. math::

      \sum_i p_i\phi_{ik}=\mathbb E S^k .

   Suppose a noise pilot gives intervals
   :math:`[\ell_k,u_k]\subset[0,1]` for a selection of
   scale moments, including the exact order-zero moment.
   Any constants :math:`t,c_{kl}` with

   .. math::

      B_{ij}\le t+\sum_{k,l}c_{kl}\phi_{ik}\phi_{jl}
                    \quad\text{for every }i,j

   give the fourth-moment envelope

   .. math::

      t+\sum_{k,l}
         \max\{c_{kl}\ell_k\ell_l,\ c_{kl}u_ku_l\}.

.. prf:proof::

   Bernstein weights sum to one and the binomial factorial
   moment identity gives
   :math:`\sum_i b_{i,d}(s)\phi_{ik}=s^k`.
   Independence of the raw scales gives the two weight
   factors :math:`p_i p_j`. Multiplying the certificate
   inequality by those weights and summing gives products
   of the two scale moments on the right. Nonnegativity
   bounds each product by the interval endpoints in the
   stated sign-dependent expression.

A linear program can search for coefficients of this
certificate. Given any rational candidate coefficients,
set :math:`t` to the exact largest residual over
:math:`i,j`. The resulting upper bound is then certified
by finitely many rational inequalities. This also allows
numerical optimization followed by an exact check.

The raw scale moments for the pilot can be recovered to
any fixed order from normalized pair differences by the
same cumulant identity as in the two-atom example.
For :math:`T=(S_1+S_2)/2`,
:math:`\kappa_k(S)=2^{k-1}\kappa_k(T)`.
Gaussian divided even moments recover the moments of
:math:`T`. Interval propagation through the two
finite moment--cumulant transformations extends the
pilot to arbitrary bounded scale laws.



Reference envelope from a few calibrated moments
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For the earlier two-interval null, now fix the reference
latent distribution and allow any raw Gaussian scale law
on the given bounded range. Use degree 14 for the
order-seven scalar contrast. The benchmark draws the
moment interval centers from the reference mixture. A
zero interval radius gives the result when those moments
are supplied exactly. The true fourth moment under the
reference law is about 0.035606.

.. list-table:: Certified clipping envelopes with incomplete scale information
   :header-rows: 1

   * - Highest supplied scale moment
     - Radius of each moment interval
     - Fourth-moment envelope
   * - 0
     - 0
     - 1.370348
   * - 1
     - 0
     - 0.082873
   * - 2
     - 0
     - 0.037653
   * - 3
     - 0
     - 0.035774
   * - 5
     - 0
     - 0.035607
   * - 3
     - 0.001
     - 0.036227

Here three calibrated moments nearly give the reference-law
fourth moment without specifying the number of scales.
The numerical search supplies a candidate dual polynomial.
The reported bounds use an exact recalculation of its
intercept and objective after rationalizing its coefficients. The
displayed envelopes are rounded upward.
Run :code:`python -m tools.risk_research.projected_scale_moment_envelope`
with NumPy 2.1.1 and SciPy 1.14.1.


Charging calibration for an unknown bounded scale law
-----------------------------------------------------

The scale envelopes can be based on a finite pilot. Let
:math:`q_k=(2k-1)!!` and let :math:`m_k(T)` be the
normalized pair-scale moments. Each feature
:math:`D_*^{2k}/q_k` has mean :math:`m_k(T)` and
variance at most :math:`q_{2k}/q_k^2`, since
:math:`T\le1`. For a pilot with :math:`d` selected
features, use an odd number of blocks at least
:math:`8\log(d/\delta_p)`. With :math:`m` pairs per
block, their median radii are

.. math::

   \beta_k=2\sqrt{\frac{q_{2k}}{m q_k^2}}.

Chebyshev's inequality, the median bound and a union bound
give simultaneous coverage :math:`1-\delta_p`.

The raw scale moment intervals can also be propagated without
converting to cumulants. Independence and
:math:`T=(S_1+S_2)/2` give the triangular recursion

.. math::

   m_k(S)=2^{k-1}m_k(T)
          -\frac12\sum_{j=1}^{k-1}\binom{k}{j}
                       m_j(S)m_{k-j}(S) .

All true scale moments lie in :math:`[0,1]`. Bound
each product with its endpoints, apply the recursion, and
intersect with monotonicity and Jensen bounds such as
:math:`m_k(S)\ge m_1(S)^k`. The resulting intervals
supply the dual envelope of
:prf:ref:`prop-unknown-scale-law-envelope`. An independent
main sample then uses the clipped radius, with total
failure probability bounded by the sum of pilot and main
confidence errors.

Reference cost comparison
~~~~~~~~~~~~~~~~~~~~~~~~~

Keep the previous order-seven contrast and the uniform
reference supports. This comparison charges the scale
certificate pilot. It takes the contrast and support
information as given. The nominal pilot intervals are
centered at the reference scale moments and use the
finite block radii above. The main reference radius
uses the true scalar variance in place of the observed
clipped variance. The pilot and main confidence errors
are 0.02 and 0.03.

For each number of measured scale moments, compare assigning
one sixty-fourth, one sixteenth, or one quarter of the total
pair budget to the pilot. The table reports the best of that
grid, plus the option of using only the scale cap at full
main budget.

.. list-table:: Reference budget for learning a scale moment envelope
   :header-rows: 1

   * - Total pairs
     - Scale moments
     - Pilot pairs
     - Fourth-moment envelope
     - Main reference radius
   * - 524288
     - 0
     - 0
     - 1.370347
     - 0.000783
   * - 524288
     - 1
     - 32768
     - 0.172910
     - 0.000572
   * - 524288
     - 2
     - 32768
     - 0.179215
     - 0.000575
   * - 524288
     - 3
     - 32768
     - 0.185280
     - 0.000578
   * - 2097152
     - 0
     - 0
     - 1.370347
     - 0.000306
   * - 2097152
     - 1
     - 131072
     - 0.123784
     - 0.000223
   * - 2097152
     - 2
     - 131072
     - 0.126445
     - 0.000223
   * - 2097152
     - 3
     - 131072
     - 0.128998
     - 0.000224

In this grid, measuring the mean scale already reduces the
reference radius after charging the pilot. Higher-order
features share the pilot observations, but the simultaneous
confidence calculation uses more blocks and enlarges the
low-order radii. At these budgets that effect outweighs
the high-order constraints. Run
:code:`python -m tools.risk_research.projected_scale_pilot_budget`
for the pilot interval propagation and checked envelopes.


Learning the clipping envelope on independent observations
----------------------------------------------------------

The dual majorant can be fixed before collecting the scale
pilot. It certifies the pointwise Bernstein inequalities.
The realized pilot intervals only enter its objective
value. This permits a test with a learned envelope and an
observed main-sample variance.

In the following experiment, the contrast is fixed in
advance and the uniform null support is specified. Under
that null the scalar row is centered for every independent
symmetric error law, since its two polynomial terms have
matching convolution expectations. The noise scale count
is unspecified in constructing the certificate.

Compare a cap-only test using all 524288 pairs and error
probability 0.05 with a scale-pilot test that spends 32768
pairs estimating the mean scale. The pilot error probability
is 0.02 and the main error probability is 0.03. Use the
same cap and dual majorant in both noise examples. The
two-scale law is the preceding mixture. The three-scale
law adds a midpoint between its two variances and gives
weights 0.75, 0.20 and 0.05, preserving the mean scale.
The main sample uses the realized pilot envelope and its
observed clipped variance.

.. list-table:: Rejections at tilt 0.15 with an independent scale pilot
   :header-rows: 1

   * - Actual scale count
     - Average learned envelope
     - Cap-only rejection
     - Pilot-based rejection
   * - 2
     - 0.172825
     - 0.492
     - 0.992
   * - 3
     - 0.172697
     - 0.906
     - 1.000

Each row uses 128 clouds. All pilot intervals covered the
mean scale in the displayed runs and all uniform-null clouds
were accepted for both rules. This comparison isolates the
cost of learning the scale envelope conditional on the
reference support and the fixed test contrast.
Run :code:`python -m tools.risk_research.projected_learned_scale_experiment`
with NumPy 2.1.1 and SciPy 1.14.1 for seed 901903.
