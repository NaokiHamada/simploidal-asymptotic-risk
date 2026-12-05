Exact interpolation risk under covariance intervals
===================================================

The covariance-uniform comparison in :doc:`covariance_uniform_jitter`
allows all positive semidefinite matrices. When there is information
about the covariance, a smaller family can give tighter risk factors.
A multiplicative matrix interval gives an exact test using one
eigendecomposition.

.. prf:theorem:: Exact covariance-interval risk factors
   :label: thm-covariance-interval-risk

   Let :math:`F,Z` be square invertible reference and displaced
   designs, and let the prediction Gram matrix satisfy :math:`G\succ0`.
   Assume a correctly specified mean and centered observation errors
   with the same covariance :math:`\Sigma` at both designs.
   Suppose a positive definite nominal covariance :math:`D`
   and a tolerance :math:`0\le\eta<1`
   give the interval
   :math:`(1-\eta)D\preccurlyeq\Sigma\preccurlyeq(1+\eta)D`.
   Define

   .. math::

      A=D^{1/2}Z^{-\top}GZ^{-1}D^{1/2},\qquad
      B=D^{1/2}F^{-\top}GF^{-1}D^{1/2},\qquad
      C_\gamma=A-\gamma B.

   The factor :math:`\gamma` is an upper bound on the risk
   ratio for all covariances in the interval exactly when

   .. math::

      \operatorname{tr}C_\gamma+\eta\|C_\gamma\|_*\le0,

   where :math:`\|C_\gamma\|_*` is the sum of the absolute
   eigenvalues. The sharp upper and lower factors are the unique
   roots of :math:`\operatorname{tr}C_\gamma\pm\eta\|C_\gamma\|_*=0`,
   respectively. They are attained by covariances
   :math:`D^{1/2}(I\pm\eta\,\operatorname{sign}C_\gamma)D^{1/2}`
   at the corresponding roots, with the sign applied spectrally.

.. prf:proof::

   Write :math:`\Sigma=D^{1/2}(I+E)D^{1/2}` with :math:`E`
   symmetric and :math:`\|E\|_{\mathrm{op}}\le\eta`.
   The difference :math:`R_Z-\gamma R_F` is
   :math:`\operatorname{tr}[(I+E)C_\gamma]`.
   In an orthonormal eigenbasis of :math:`C_\gamma`, only the
   diagonal of the transformed :math:`E` contributes. Each
   diagonal entry lies in :math:`[-\eta,\eta]`.
   Taking it equal to :math:`\eta` times the corresponding
   eigenvalue sign attains the upper bound; reversing the sign
   attains the lower bound. Hence the two trace formulas give
   the exact extrema of the difference.

   For every covariance in the interval the reference risk is
   at least :math:`(1-\eta)\operatorname{tr}B>0`.
   Consequently both extremal differences decrease strictly and
   continuously in :math:`\gamma`, with opposite signs at the two
   infinities. The zero of the maximum difference is the largest
   risk ratio and the zero of the minimum difference is the smallest.
   The displayed sign covariances attain them.

At :math:`\eta=0`, the two factors equal the nominal risk ratio
:math:`\operatorname{tr}A/\operatorname{tr}B`. At
:math:`\eta=1`, the upper test becomes
:math:`2\sum_{\lambda(C_\gamma)>0}\lambda(C_\gamma)\le0`,
so it is equivalent to :math:`A\preccurlyeq\gamma B`.
This is the upper test for all positive semidefinite covariances.
Indeed the risk comparison is homogeneous in the covariance,
and any covariance can be rescaled into the interval
:math:`[0,2D]`. The lower test gives the other end of the
all-covariance comparison.

The replay uses a quadratic interval with three observations and
nonuniform nominal variances. It leaves both endpoint sites fixed
and shifts the middle site. It finds the two roots for several
uncertainty sizes and verifies the extremal ratios using the
corresponding covariances.

.. code-block:: console

   python -m tools.risk_research.covariance_interval_risk_demo
