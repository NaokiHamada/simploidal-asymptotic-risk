Calibrating a polynomial nuisance function in the query box
===========================================================

In the ZDT3 oracle of :doc:`zdt3_hidden_slice`, take

.. math::

   g(z)=1+c[F(z)-F(\theta)],

where :math:`F` is an unknown polynomial of total degree at most
:math:`p\ge2`, :math:`c>0` is known, and the stationary minimizer
:math:`\theta` belongs to the query box :math:`[0,1]^d`. Assume
:math:`mI\preceq\nabla^2F\preceq LI` on the box for given
:math:`0<m<L`. The other objective and the independent Gaussian
reading noise have the same definitions. This includes interactions of
degree higher than the quadratic model in :doc:`zdt3_coupled_slice`.

Feasible gradient contrasts, including on the boundary
------------------------------------------------------

For any current :math:`x` in the box and sign vector :math:`s`,
let :math:`v_\pm=(\mathbf 1\pm s)/2`. At a fraction
:math:`u\in[0,1]`, query both :math:`(1-u)x+uv_+` and
:math:`(1-u)x+uv_-` at :math:`t=0`. They lie in the box by
convexity, including when :math:`x` is a corner. The difference
of their oracle means divided by :math:`c` equals

.. math::

   D_s(u)=F((1-u)x+uv_+)-F((1-u)x+uv_-).

This polynomial has degree at most :math:`p`, with
:math:`D_s(0)=0` and :math:`D_s'(0)=s^\top\nabla F(x)`.
The common response at :math:`u=0` therefore cancels without any
readings there. The multivariate gradient problem reduces to estimating
a slope in regression without an intercept. Use the Chebyshev design
for that problem described by `Dette, Melas, and Shpilev`_. The
endpoint argument below also gives its variance coefficient directly.

.. prf:proposition:: Minimum variance for an endpoint contrast slope
   :label: prop-zdt3-polynomial-optimal-slope-contrast

   Observe any polynomial of degree at most :math:`p` that vanishes
   at zero, with independent observations of variance :math:`\tau^2`
   at freely chosen sites in :math:`[0,1]`. For :math:`N` observations
   and linear estimators unbiased over this polynomial space, the
   variance for its slope at zero is at least
   :math:`\tau^2 W_p^2/N`, where

   .. math::

      W_p=p\cot\!\left(\frac{\pi}{4p}\right).

   The continuous allocation attaining this bound uses the
   :math:`p` Chebyshev extrema of
   :math:`Q(u)=T_p((1+\beta)u-\beta)` lying in the interval,
   with :math:`\beta=\cos(\pi/(2p))`. Let these sites be
   :math:`0<u_1<\cdots<u_p=1`. Their observation counts are
   proportional to :math:`|w_i|`, where

   .. math::

      w_i=\frac{1}{u_i}\prod_{k\ne i}\frac{-u_k}{u_i-u_k}.

.. prf:proof::

   :math:`Q(0)=0` since :math:`-\beta` is the leftmost root of
   :math:`T_p`. Also :math:`|Q|\le1` on :math:`[0,1]`, and
   :math:`|Q'(0)|=(1+\beta)p/\sin(\pi/(2p))=W_p`.
   For an unbiased linear estimator with coefficients :math:`h_j`
   at arbitrary sites :math:`a_j`, apply it to :math:`Q` and use
   Cauchy–Schwarz to obtain
   :math:`W_p^2\le N\sum_{j=1}^N h_j^2`. This gives the lower
   bound since the observation errors are independent.

   Lagrange interpolation in the space of polynomials vanishing at zero
   gives the derivative coefficients :math:`w_i`. Their signs
   alternate in sorted node order. The values of :math:`Q` at the
   same nodes alternate, so :math:`\sum_i |w_i|=|Q'(0)|=W_p`.
   With :math:`n_i` repetitions at each site the variance is
   :math:`\tau^2\sum_i w_i^2/n_i`. The continuous allocation
   :math:`n_i=N |w_i|/W_p` attains the bound. For given sites
   and feasible integer counts, start with one reading per site and
   allocate remaining readings by largest marginal decrease of this
   same sum.

Calibration with a hard query budget
------------------------------------

Take :math:`B` orthogonal sign rows, with :math:`B` the smallest
power of two at least :math:`d`. At iteration :math:`j` use
:math:`n_{ji}\ge1` pairs per sign at each :math:`u_i`.
Combining the pair contrasts with the derivative weights and then
applying orthogonal least squares gives a Gaussian estimate of
:math:`\nabla F(x)`. Conditional on the past, its mean is the true
gradient and its covariance is :math:`\nu_j I` with

.. math::

   \nu_j=\frac{2\sigma^2}{c^2 B}\sum_i\frac{w_i^2}{n_{ji}}.

The indicators of cost are individual objective readings, so the
iteration costs :math:`2B\sum_i n_{ji}` calls. The sign block achieves
the same variance per coordinate as for a scalar slope estimate with
the full iteration budget, up to the rounding of repeats.

Start at the box center and use the gradient estimate with step
:math:`1/L` followed by projection onto the box. The mean-value
Hessian along any segment in the box has spectrum in
:math:`[m,L]`. Thus the noiseless update is a contraction of
factor :math:`\rho=1-m/L` and fixes :math:`\theta`. The conditional
mean-square and Gaussian concentration arguments of
:prf:ref:`thm-zdt3-coupled-slice-calibration` apply with

.. math::

   V=\frac1{L^2}\sum_{j=1}^J\rho^{2(J-j)}\nu_j,
   \qquad A=d\rho^{2J}/4+dV.

The expected squared error is at most :math:`A` and with probability
at least :math:`1-\alpha` the squared error is at most
:math:`(\sqrt A+\sqrt{2V\log(1/\alpha)})^2`.

For a total calibration budget :math:`R` with :math:`4BpJ\le R`,
write :math:`q_j=\rho^{J-j}` and :math:`Q_J=\sum_j q_j`.
Set

.. math::

   n_{ji}=\left\lceil\frac{R q_j |w_i|}{4B Q_J W_p}\right\rceil.

The rounding charges at most :math:`R/2+2BpJ\le R` calls.
The resulting bound is :math:`V\le 8\sigma^2W_p^2/(c^2m^2R)`.
At fixed :math:`p`, once the budget permits enough iterations to make
:math:`\rho^{2J}\le\sigma^2/(c^2m^2R)`, the calibrator attains the
minimax squared-error order
:math:`d\min(1,\sigma^2/(c^2m^2R))`. The center supplies the
high-noise bound, and the quadratic subfamily
:math:`(m/2)\|z-\theta\|^2` supplies the lower bound by the
hypercube argument in :doc:`zdt3_hidden_slice`.

Smoothness and stationarity give
:math:`F(\widehat\theta)-F(\theta)\le (L/2)\|\widehat\theta-\theta\|^2`.
Therefore :math:`(cL/2)(\sqrt A+\sqrt{2V\log(1/\alpha)})^2`
is a simultaneous upward bias allowance for structural probing on
the estimated slice. The structural objective retains the same
one-sided confidence intervals and fresh-reading cost accounting.

Approximate polynomial models
-----------------------------

Suppose the actual nuisance objective :math:`F` has the same smoothness,
strong convexity, and stationary minimizer as above, but is approximated
by a degree-:math:`p` polynomial :math:`P`. Assume
:math:`\|F-P\|_\infty\le\delta` on the box and the same Hessian
bounds for :math:`P`. The minimizer :math:`\theta_P` of :math:`P`
over the box can lie on its boundary.
Run the same degree-:math:`p` contrast procedure on readings from
:math:`F`. Its error relative to :math:`\theta` satisfies, with
probability at least :math:`1-\alpha`,

.. math::

   \|\widehat\theta-\theta\|
   \le \sqrt A+\sqrt{2V\log(1/\alpha)}
           +\frac{2\delta W_p}{m}+2\sqrt{\delta/m}.

For each sign row, the expected fitted slope differs from the polynomial
slope by at most :math:`2\delta W_p` because the two function values
in a contrast each differ by at most :math:`\delta`. The Euclidean
operator norm of the orthogonal reconstruction :math:`S^\top/B` is
:math:`1/\sqrt B`. Thus the norm of the gradient bias is at most
:math:`2\delta W_p`, with no factor of :math:`\sqrt d`.

Couple the actual trajectory with one driven by the exact
:math:`P` contrasts, using the same Gaussian errors and the same
schedule. The polynomial projected update is a contraction of factor
:math:`\rho` and fixes :math:`\theta_P` by optimality on the box.
At each iteration, the two trajectories are at most :math:`\rho`
times their previous distance apart plus :math:`2\delta W_p/L`.
Their final distance is at most :math:`2\delta W_p/m`. The
probability bound for the polynomial trajectory remains valid about
:math:`\theta_P`. Finally,

.. math::

   F(\theta_P)\le P(\theta_P)+\delta
               \le P(\theta)+\delta\le F(\theta)+2\delta.

Strong convexity of :math:`F` bounds
:math:`\|\theta_P-\theta\|\le2\sqrt{\delta/m}`, which gives
the asserted radius. To account for approximation in the dominance
rule, multiply the squared radius by :math:`cL/2` for the bias
allowance. With known approximation bounds across degrees, this
puts the approximation and query-variance terms on the same scale.

.. code-block:: console

   python -m tools.risk_research.zdt3_polynomial_slice_demo

The replay verifies the derivative identities for degrees one through
twelve and checks the gradient at a box corner for a polynomial with
rotated quartic interactions. It checks the contrast bias bound after
adding a small sinusoidal residual. It compares the Chebyshev nodes with
equally spaced nodes over the same calibration budget and separately
optimizes the integer counts for each set of nodes. At 1,536 objective
calls, the Chebyshev nodes reduce the conditional gradient variance per
coordinate from 0.00030317 to 0.00010311. Over 64 trials on the fixed
six-dimensional fixture, the median squared slice error falls from
0.00067006 to 0.00032445.

.. _Dette, Melas, and Shpilev: https://arxiv.org/abs/2009.08853
