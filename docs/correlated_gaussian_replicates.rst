Covariance contrasts with correlated Gaussian replicates
========================================================

The independence in :doc:`reuse_gaussian_covariance_pilots`
extends to a separable Gaussian model with known dependence across
replicates. With unknown compound-symmetric dependence, the same
contrasts still support some risk comparisons.

.. prf:proposition:: Known covariance across replicate indices
   :label: prop-known-correlated-gaussian-replicates

   For candidate :math:`j`, let :math:`Y_j` be an
   :math:`m_j`-by-:math:`n` observation matrix with mean
   :math:`\mathbf 1(F_j\theta)^\top`, where :math:`F_j`
   is square and invertible. Assume the rows have centered joint
   Gaussian errors with covariances
   :math:`\operatorname{Cov}(Y_{j\ell},Y_{jk})=(K_j)_{\ell k}\Sigma`,
   where :math:`K_j\succ0` is known and :math:`\Sigma\succ0`
   is common. Different candidates are independent.

   Define the precision sum and mean by

   .. math::

      s_j=\mathbf1^\top K_j^{-1}\mathbf1,\qquad
      \bar y_j=s_j^{-1}Y_j^\top K_j^{-1}\mathbf1.

   After prewhitening the replicate index, each candidate supplies
   :math:`m_j-1` independent centered Gaussian contrast vectors
   of covariance :math:`\Sigma`. All the precision-weighted
   means are independent of the collection of those contrasts.
   If :math:`J` is selected using only those contrasts, the
   conditional prediction risk for a correctly specified mean and
   prediction Gram :math:`G\succ0` is

   .. math::

      R_J=s_J^{-1}
         \operatorname{tr}(G F_J^{-1}\Sigma F_J^{-\top}).

.. prf:proof::

   Prewhitening by :math:`K_j^{-1/2}` gives independent rows
   of covariance :math:`\Sigma`. Its mean is in the replicate
   direction :math:`K_j^{-1/2}\mathbf1`. Take an orthonormal
   change of basis with that direction first. The first row
   becomes :math:`\sqrt{s_j}\bar y_j^\top` and the remaining
   rows have zero mean. The orthogonal transform preserves their
   independence. Thus the choice of design has no effect on the
   conditional distribution of the selected weighted mean.
   Applying the inverse design and taking the prediction trace
   yields the risk formula.

Unknown common compound symmetry
--------------------------------

Now suppose every candidate has compound-symmetric replicate
covariance with the same unknown :math:`0\le\rho<1` and unknown
marginal covariance :math:`\Sigma\succ0`. That is,
:math:`K_j=(1-\rho)I+\rho\mathbf1\mathbf1^\top`.
Write :math:`V=(1-\rho)\Sigma` and
:math:`c=\rho/(1-\rho)`. Equivalently, each candidate has
independent within-replicate errors of covariance :math:`V`
plus a shared Gaussian error of covariance :math:`cV`.
The within-replicate and shared terms are independent before
addition, and different candidates are independent.

The ordinary mean is independent of the within-candidate contrasts,
since its covariance with any replicate direction orthogonal to
:math:`\mathbf1` is zero. The contrasts have Gaussian law
depending only on :math:`V`, while the mean covariance is
:math:`(c+1/m_j)V`. Therefore the contrast law can stay fixed
while the absolute selected-design risk grows without bound as
:math:`c\to\infty`.

Let :math:`E_j(V)=\operatorname{tr}(G F_j^{-1}V F_j^{-\top})`
and compare candidate :math:`j` to a design indexed by zero.
Conditional on a choice based on contrasts, the risk ratio is

.. math::

   \frac{R_j}{R_0}
     =\frac{c+1/m_j}{c+1/m_0}\frac{E_j(V)}{E_0(V)}.

For equal replicate counts the common correlation factor cancels.
For different counts the exact infimum and supremum over
:math:`0\le c<\infty` are obtained from the smaller and larger
of :math:`1` and :math:`m_0/m_j`, multiplied by
:math:`E_j(V)/E_0(V)`. This follows from monotonicity of the
first quotient in :math:`c` and its value at zero and limit
at infinity. When :math:`V` itself is in a covariance interval,
:doc:`covariance_interval_risk` bounds the second quotient.
The two extrema can be combined because the interval for :math:`V`
and the range for :math:`c` are independent restrictions.

The replay verifies the weighted mean risk for known serial
dependence. It also generates compound-symmetric replicates with
identical contrasts and different mean risks, then checks the
replicate-count bounds for a comparison of two quadratic designs.

.. code-block:: console

   python -m tools.risk_research.correlated_gaussian_replicates_demo
