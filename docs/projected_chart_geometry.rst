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
