Interpolation jitter with unknown observation covariance
========================================================

The same coordinate acceptance rule can control conditional risk
for every covariance matrix when the reference design is square
and the prediction Gram matrix is positive definite. The rule uses
the prediction measure to set the scale of a row displacement.

An exact certificate for all covariances
----------------------------------------

.. prf:theorem:: Covariance-uniform interpolation risk
   :label: thm-covariance-uniform-jitter

   Let :math:`F` and :math:`Z` be square invertible reference
   and displaced design matrices. Assume a correctly specified
   mean and centered observation errors with the same conditional
   covariance :math:`\Sigma\succcurlyeq0` for the comparison.
   Let :math:`G=H^\top H\succ0` be the prediction Gram matrix.
   Set :math:`A=HF^{-1}`, :math:`M=ZF^{-1}`, and
   :math:`N=AMA^{-1}=HF^{-1}ZH^{-1}`.

   The sharp lower and upper factors relating the two risks for
   all :math:`\Sigma` are :math:`\sigma_{\min}(N^{-1})^2`
   and :math:`\sigma_{\max}(N^{-1})^2`. Both factors are attained
   by rank-one covariances. In particular, if
   :math:`\|N-I\|_{\mathrm{op}}\le\varepsilon<1`,
   the factors lie in
   :math:`[(1+\varepsilon)^{-2},(1-\varepsilon)^{-2}]`.
   This condition also ensures invertibility if :math:`Z` is
   initially assumed only square.

.. prf:proof::

   For a square interpolation design the prediction risk is
   :math:`R_Z(\Sigma)=\|HZ^{-1}\Sigma^{1/2}\|_{\mathrm F}^2`.
   Since :math:`HZ^{-1}=N^{-1}A`, compare the norm of
   :math:`N^{-1}A\Sigma^{1/2}` with that of
   :math:`A\Sigma^{1/2}`. The singular values give the two
   inequalities. If :math:`v` is a right singular vector of
   :math:`N^{-1}` with an extremal singular value, use
   :math:`\Sigma=(A^{-1}v)(A^{-1}v)^\top` to attain the
   corresponding bound. The perturbation criterion gives
   :math:`1-\varepsilon\le\sigma_{\min}(N)`
   and :math:`\sigma_{\max}(N)\le1+\varepsilon`, proving the
   sufficient condition and invertibility.

Sitewise coordinate acceptance
------------------------------

Let :math:`z_i,f_i` be the rows of :math:`Z,F`.
For each moving site, let :math:`u_i=Ae_i` and accept its
coordinate when

.. math::

   \|u_i\|_2\|(z_i-f_i)H^{-1}\|_2\le r_i.

Write :math:`U` for the matrix with columns
:math:`u_i/\|u_i\|_2` at the moving sites only. The perturbation
is the sum of outer products
:math:`N-I=\sum_i u_i(z_i-f_i)H^{-1}`. It is therefore
:math:`UE` with row norms of :math:`E` bounded by
:math:`r_i`. Set the radii so that
:math:`\|U\|_{\mathrm{op}}^2\sum_i r_i^2\le\varepsilon^2`.
Every accepted design then meets the covariance-uniform bound.
This condition only uses fixed quantities and proposed coordinates.

The proposal probability at each site uses its local row map
:math:`z\mapsto\|u_i\|_2(z-f_i)H^{-1}`. One can use the
threshold allocations in :doc:`mixed_dimension_jitter` or
:doc:`logarithmic_jitter_allocation` with the allowance scaled
by :math:`1/\|U\|_{\mathrm{op}}`. The constant accounts for
alignment of the reference cardinal functions in the prediction
measure. When individual proposals are feasible, one may also
check the exact singular values after assembling the accepted design.

Observation covariance that changes with coordinates
----------------------------------------------------

For two different conditional covariance matrices, assume
:math:`(1-\eta)\Sigma_F\preccurlyeq\Sigma_Z
\preccurlyeq(1+\eta)\Sigma_F` for :math:`0\le\eta<1`.
At a fixed design the risk is a positive linear function of the
covariance. Applying the bounds at the displaced design and then
the common-covariance certificate gives

.. math::

   \frac{1-\eta}{(1+\varepsilon)^2}R_F(\Sigma_F)
   \le R_Z(\Sigma_Z)\le
   \frac{1+\eta}{(1-\varepsilon)^2}R_F(\Sigma_F).

The covariance change can determine the leading risk change even
when the cardinal row is stationary. For the quadratic loop in
:doc:`quadratic_jitter_degeneracy`, keep unit variance at the
endpoint and let the variance of the interior reading at
:math:`1/2+u` be :math:`1+\kappa u`. At :math:`u=0`, the
second cardinal function has integrated squared norm
:math:`8/15` and the total risk is :math:`11/15`.
Its exact shifted norm is :math:`(8/15)(1-4u^2)^{-2}`,
as follows from the lower-right entry of the cardinal matrix.
Combining this with the fixed-variance loop formula gives

.. math::

   \frac{R_Z(\Sigma_Z)}{R_F(\Sigma_F)}
      =1+\frac{8\kappa}{11}u+\frac{48}{11}u^2+O(u^3).

For :math:`\kappa>0` and positive offsets in a sufficiently
small fixed interval, the tolerated width for a relative risk
increase :math:`\delta` is now of order :math:`\delta`.
Under a uniform proposal on that interval, the expected count is
of order :math:`\delta^{-1}`. At constant variance its order is
:math:`\delta^{-1/2}`.

The replay uses cubic interpolation on an interval with the endpoints
kept fixed and both interior sites randomized. It checks the
uniform guarantee on the accepted designs and constructs the rank-one
covariance attaining the upper risk factor for one realized design.
It also checks the two loop coefficients for coordinate-dependent
variance with exact arithmetic.

.. code-block:: console

   python -m tools.risk_research.covariance_uniform_jitter_demo
