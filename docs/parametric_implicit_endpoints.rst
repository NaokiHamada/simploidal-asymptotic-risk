Parametric endpoint accuracy for implicit polynomial charts
===========================================================

Signed derivative moments identify occupied intervals even when
their endpoint densities vanish. In the separated regime with
nonzero endpoint density, fitting the weighted polynomial
moment map directly improves the endpoint stability to
linear order in the moment error. For one uniform interval
per curve the method also uses a shorter moment list.

Fix a nonzero univariate polynomial weight :math:`w` of
degree at most :math:`W`. Let a density :math:`f` be
a polynomial of degree at most :math:`D` on each
of at most :math:`J` disjoint intervals in :math:`[-1,1]`
and zero elsewhere. The intervals have positive lengths
and positive separations. The weighted moments are
:math:`m_k=\int s^k w(s)f(s)\,ds`. In the implicit
graph setting :math:`w` is the restriction of the
other factors to a recovered curve.

.. prf:theorem:: Local and global weighted endpoint stability
   :label: thm-parametric-implicit-endpoints

   Let the interval count be fixed locally. Suppose
   :math:`w f` has a nonzero one-sided value at every
   endpoint. The weighted moment map through order
   :math:`W+J(D+3)-1` has an injective Jacobian in
   the endpoint and local polynomial parameters.
   Consequently it has a locally Lipschitz inverse
   on its image.

   The map through order
   :math:`W+(4J-1)(D+1)-1` is globally injective
   across the class of at most :math:`J` intervals.
   If each density is nonzero on its interior, the
   parameterization is unique up to ordering the
   intervals. With both moment lists, a closest
   moment fit on a compact class with strict margins
   has parameter error of order the moment error.
   The interval count is recovered for sufficiently
   small error in such a class. Perturbing the
   known weight coefficients by the same order
   preserves this conclusion.

   For one interval of constant positive density,
   moments through order :math:`W+2` suffice for
   both local and global claims.

.. prf:proof::

   Parameterize the density on interval
   :math:`[a_i,b_i]` by its coefficients in the
   fixed monomial basis. A tangent direction in
   the parameter vector changes the signed
   measure :math:`w f\,ds` by the distribution

   .. math::

      w(s)\sum_i\dot f_i(s)\mathbf 1_{[a_i,b_i]}(s)\,ds
      +\sum_i\big(
         w(b_i) f_i(b_i)\dot b_i\,\delta_{b_i}
        -w(a_i) f_i(a_i)\dot a_i\,\delta_{a_i}
      \big).

   If all its moments through the local order
   vanish, test this distribution against
   :math:`w(s)P(s)r(s)`, where
   :math:`P(s)=\prod_i(s-a_i)(s-b_i)` and
   :math:`r` is a sign polynomial for the
   piecewise polynomial function
   :math:`\sum_i\dot f_i\mathbf 1_{[a_i,b_i]}`.
   If this function is nonzero, a polynomial
   that changes sign at each of its sign changes
   has degree at most :math:`J(D+1)-1`.
   Thus the test degree is at most
   :math:`W+2J+J(D+1)-1=W+J(D+3)-1`.
   The point-mass terms vanish. The product
   :math:`P` is strictly negative in each
   interval interior, and the sign polynomial
   makes the surviving integrand of one sign,
   strictly nonzero on a set of positive
   measure. This contradicts the assumed zero
   moment functional, so all :math:`\dot f_i`
   vanish. The remaining endpoint masses are
   determined by the Vandermonde matrix on
   the distinct endpoints using degrees
   zero through :math:`2J-1`. Their coefficients
   must vanish, and the nonzero endpoint
   products imply :math:`\dot a_i=\dot b_i=0`.

   To prove global injectivity, take the
   difference of two candidate densities.
   The union of their endpoint grids
   gives at most :math:`4J-1` elementary
   intervals, and on each the difference
   is a polynomial of degree at most
   :math:`D`. A nonzero difference therefore
   admits a sign polynomial of degree
   at most :math:`(4J-1)(D+1)-1`.
   Testing against the weight multiplied
   by this sign polynomial gives the integral
   of the difference times :math:`w^2`
   and the sign polynomial. It has one
   sign and is strictly nonzero, contrary
   to equality of the weighted moments.
   For two constant densities each on one
   interval, their difference has at most
   two sign changes. This improves the
   global order to :math:`W+2`,
   which is also the local order when
   :math:`J=1,D=0`.

   The Jacobian calculation bounds the
   moment difference below by a positive
   multiple of parameter distance locally
   by Taylor expansion. The lower bound
   is uniform on a compact separated class
   with the specified margins. Global
   injectivity and compactness give positive
   separation for parameter pairs outside
   those local neighborhoods. Candidate
   classes of different interval counts
   are also compact and disjoint in moment
   space under the length, separation and
   density margins. A closest fit differs
   from the true moments by at most twice
   the estimation error. Finally, perturbing
   the weight perturbs the fixed-degree
   moment predictions uniformly by the same
   order on the compact model. This is
   absorbed into the total moment error.

For a union of implicit polynomial graphs,
:prf:ref:`prop-implicit-polynomial-graph-stability` gives order
:math:`\eta` error in the recovered factors, graph coordinates,
and their weighted moments. If the recovered intervals satisfy
the strict margins above, replacing the signed derivative-root
stage by the closest weighted moment fit gives order :math:`\eta`
embedded endpoint error. The additional endpoint condition
requires both positive endpoint density and nonzero values of
the other curve factors there. It allows transverse interior
crossings. At a crossing endpoint or a zero density endpoint
the earlier derivative-root certificate still applies under
its own assumptions.

For two quadratic graph arcs with one uniform interval each,
the weight degree is at most four in the local coordinate.
Thus weighted moments through order six suffice, and each
comes from a joint moment of total degree at most eight.
This is the same maximum degree as the Gram matrix used to
recover the two quadratic factors.

In this regular class the parametric endpoint order has a
matching local lower bound for fixed positive Gaussian reading
noise. For example, translate the two parameter endpoints of
one uniform interval by a small amount :math:`h`, keeping its
width fixed and the other components unchanged. Couple the
latent component labels and standardized uniform coordinates
under the two models. The two means of every Gaussian reading
then differ by at most :math:`C|h|` by bounded chart slope.
Even revealing these labels and coordinates gives relative
entropy at most order :math:`Nh^2/\sigma^2` at any hard
reading budget :math:`N`, by the conditional entropy chain rule.
The two endpoint sets are separated by order :math:`|h|`
because the graph coordinate is unit length and the endpoints
are distinct. A two-point bound at
:math:`h\asymp \sigma/\sqrt N` precludes a faster local
order. For iid observed sites, the fixed-moment accuracy
and Lipschitz inverse achieve the parametric order in
probability at any fixed confidence level.


Fitting the product structure to empirical moment equations
-----------------------------------------------------------

At population level, a unit coefficient vector :math:`c(Q)`
for the product of the defining forms satisfies :math:`G c(Q)=0`.
With noisy moments the estimated Gram matrix may have substantial
negative eigenvalues. A separate factor projection of its smallest
eigenvector can be unstable at finite budgets. One alternative
fits the factor parameters directly to the equation residual.

.. prf:proposition:: Stability of a constrained moment residual
   :label: prop-implicit-constrained-moment-residual

   Suppose the exact Gram matrix in the first singular
   degree has a one-dimensional kernel and positive
   spectral gap :math:`\gamma`. Let the candidate set of
   normalized products contain the true product.
   Let :math:`A` be a row-weighting matrix whose
   operator norm and inverse operator norm are
   bounded. If the estimated Gram matrix
   :math:`\widehat G` has operator error at most
   :math:`\eta`, any fit achieving a residual
   :math:`\|A\widehat G c\|` within order
   :math:`\eta` of the constrained minimum has
   product coefficient error of order
   :math:`\eta/\gamma`, up to sign.

.. prf:proof::

   The true product has empirical residual at most
   :math:`\|A\|\eta`. The fitted product then has
   :math:`\|\widehat G c\|=O(\eta)` by bounded
   inverse row weighting. The same inequality
   holds for :math:`G c` by the matrix error
   and unit coefficient normalization.
   Decompose :math:`c` along the exact kernel
   and its orthogonal complement. On the
   complement the norm of :math:`G c` controls
   coefficient error with factor :math:`\gamma`.
   Unit normalization then yields the stated
   signed error bound.

Finite-budget crossing experiment
---------------------------------

The experiment below fits two uniform quadratic arcs in
different directions using moments through total degree eight.
It compares projection of the smallest Gram eigenvector onto the
two-factor class, direct fitting of the moment equation residual,
and an oracle check with the true factors supplied. All three
versions use the same weighted endpoint solve, matching arcs
and endpoint orientations in the error calculation. The two factor
fits use a local initialization obtained by independently
perturbing the true curve parameters with standard deviation
0.05. The simulation therefore tests local fitting rather
than global factor discovery.

.. code-block:: console

   python -m tools.risk_research.parametric_implicit_endpoints_demo

.. list-table:: Median maximum embedded endpoint error, 24 trials, seed 7402817
   :header-rows: 1

   * - Sites
     - Noise SD
     - Kernel projection
     - Constrained residual
     - True factors
   * - 4096
     - 0.015
     - 0.7859
     - 0.0746
     - 0.0749
   * - 4096
     - 0.040
     - 0.7631
     - 0.0812
     - 0.0558
   * - 32768
     - 0.015
     - 0.7474
     - 0.0362
     - 0.0341
   * - 32768
     - 0.040
     - 0.7228
     - 0.0339
     - 0.0282

The constrained fit uses the deconvolved Gram residual with
each row divided by the estimated monomial standard scale, clipped
below at 0.03. In this fixture it keeps the endpoint error near
the true-factor check, while kernel projection has substantially
larger error. The initialization is local and the measured
ordering is specific to this fixture.


Data-driven initialization on a separate sample
-----------------------------------------------

A second replay constructs initial quadratic curves from noisy
points without using the true chart parameters. It proposes
quadratic graphs from six-point subsets in a grid of trial
directions, ranks candidates by a truncated residual score,
and initializes the second graph from points outside the
first graph's inlier band. The candidate filter uses bounded
quadratic curvature and slope on this fixture. Independent
half-samples are used for the random-subset initializer and
for factor-moment refinement and endpoint estimation.

.. code-block:: console

   python -m tools.risk_research.implicit_chart_initializer_demo

.. list-table:: Median maximum endpoint error, 8 trials per row, seed 64729
   :header-rows: 1

   * - Sites
     - Noise SD
     - Initial factors
     - Moment-refined factors
   * - 4096
     - 0.015
     - 0.0399
     - 0.0391
   * - 4096
     - 0.040
     - 0.5055
     - 0.0953
   * - 32768
     - 0.015
     - 0.1016
     - 0.0531
   * - 32768
     - 0.040
     - 0.5088
     - 0.0413

There were no missing initializers in these trials. The error
calculation matches the two recovered arcs to the true arcs
and allows either endpoint orientation. Refinement helps
substantially in the two larger-noise rows, where initial
factors alone give poor endpoint estimates. The random subset
stage is a finite-budget heuristic. The experiment does not
establish worst-case recovery or the range of supported
curvatures and intersection margins.
