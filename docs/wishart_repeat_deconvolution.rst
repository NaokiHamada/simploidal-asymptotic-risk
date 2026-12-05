Deconvolving moments with pooled repeat residuals
=================================================

The implicit graph methods use moments corrected for Gaussian
reading noise. With predetermined repeats, the same sites
supply both the means used for geometry and independent
residuals for calibrating the noise covariance. The Wishart
moment factors give an exact correction even for anisotropic
noise and mixed repeat depths.

At site :math:`i` observe :math:`m_i\ge1` readings
:math:`Y_{ij}=X_i+\epsilon_{ij}`. The :math:`X_i` are iid,
and the errors are independent centered Gaussian vectors of
common unknown covariance :math:`\Sigma`, independent of all
latent vectors. The depths are predetermined. Write
:math:`\bar Y_i` for the site mean and set

.. math::

   W=\sum_{i,j}(Y_{ij}-\bar Y_i)(Y_{ij}-\bar Y_i)^\top,
   \qquad
   \nu=\sum_i(m_i-1)>0,\qquad \widehat\Sigma=W/\nu.

The univariate idea of correcting noise using independent
Gaussian repeat variances also appears in McIntyre and
Stefanski's `replicate deconvolution analysis`_. For the
multivariate polynomial moments needed here, the pooled
correction can be expressed through directional quadratic
forms of :math:`W`.

.. _replicate deconvolution analysis: https://www.ism.ac.jp/editsec/aism/pdf/10463_2009_Article_220.pdf

.. prf:theorem:: Unbiased multivariate moments with unknown Gaussian covariance
   :label: thm-wishart-deconvolved-moments

   Let :math:`\alpha` be a multi-index of total degree
   :math:`q`, and put
   :math:`D_{\nu,k}=\prod_{\ell=0}^{k-1}(\nu+2\ell)`
   with :math:`D_{\nu,0}=1`. Define

   .. math::

      U_{\alpha,i}
       =\left.\partial_t^\alpha\left[
          e^{t^\top\bar Y_i}
          \sum_{k=0}^{\lfloor q/2\rfloor}
             \frac{(-1)^k(t^\top Wt)^k}
                  {k!(2m_i)^kD_{\nu,k}}
        \right]\right|_{t=0}.

   Then :math:`\mathbb E[U_{\alpha,i}\mid (X_j)_j]=X_i^\alpha`.
   This includes a singleton site if other repeats supply
   the positive residual degrees of freedom.

   For fixed output dimension and moment degree, assume
   bounded latent support and bounded :math:`\|\Sigma\|`.
   For deterministic real weights :math:`w_i` of sum one,
   the variance of :math:`\sum_i w_i U_{\alpha,i}`
   is bounded by

   .. math::

      C\left[\sum_i w_i^2+
        \frac{1}{\nu}\left(\sum_i \frac{|w_i|}{m_i}\right)^2\right],

   with constants depending on the support, covariance
   bound, dimension and degree.

.. prf:proof::

   Within each site take an orthogonal transform
   of the independent error rows. The scaled mean
   coordinate is independent of the
   :math:`m_i-1` independent centered Gaussian
   contrast coordinates, each of covariance
   :math:`\Sigma`. Their summed outer products
   equal the residual scatter. Thus
   :math:`W` is Wishart with :math:`\nu`
   degrees and is independent of the site
   means and latents. For each direction
   :math:`t`, the quadratic form
   :math:`t^\top Wt` is distributed as
   :math:`(t^\top\Sigma t)\chi_\nu^2`,
   including the zero-variance case. The
   chi-square moment of order :math:`k` is
   :math:`D_{\nu,k}`.

   Average the generating expression first
   over :math:`W` and then over
   :math:`\bar Y_i` conditional on :math:`X_i`.
   Up to total degree :math:`q`, the sum
   corrects by :math:`\exp(-t^\top\Sigma t/(2m_i))`.
   The Gaussian conditional mean generating
   function multiplies by the opposite
   exponential. The remaining coefficient
   is therefore exactly that of
   :math:`e^{t^\top X_i}`. This calculation
   uses only finitely many derivatives
   and moments.

   For the variance, condition on
   :math:`W`. Given it, the site means
   are independent and all polynomial
   coefficients in the correction have
   bounded moments of the required
   orders, uniformly in :math:`m_i,\nu\ge1`.
   This follows by writing each as a
   finite polynomial in the entries of
   :math:`W/\nu`, with bounded factors
   :math:`\nu^k/D_{\nu,k}\le1`, and
   using Gaussian moments and bounded
   latent support. The expected
   conditional variance is at most
   order :math:`\sum w_i^2`.

   For the variance of the conditional
   mean, let :math:`g_i(C)` denote the
   expected corrected site polynomial
   with :math:`C=W/\nu` held fixed.
   Every term involving :math:`C`
   has at least one factor :math:`1/m_i`.
   A finite-degree polynomial difference
   bound and Cauchy--Schwarz give

   .. math::

      \mathbb E[(g_i(W/\nu)-g_i(\Sigma))^2]
                  \le C/(m_i^2\nu).

   In detail the coefficient-bound factor
   is a polynomial in :math:`\|W/\nu\|`
   with uniformly bounded fourth moment,
   while the fourth moment of
   :math:`\|W/\nu-\Sigma\|` is of
   order :math:`\nu^{-2}` by the
   independent Gaussian contrast
   representation. Minkowski's inequality
   over :math:`i` then bounds the
   standard deviation of the weighted
   conditional mean by
   :math:`C\nu^{-1/2}\sum_i |w_i|/m_i`.
   Add the two variance terms.

For instance, the mixed moment with exponents two in
coordinates :math:`a,b` has the site estimator

.. math::

   \bar Y_a^2\bar Y_b^2
    -\frac{\widehat\Sigma_{aa}\bar Y_b^2+
           \widehat\Sigma_{bb}\bar Y_a^2+
           4\widehat\Sigma_{ab}\bar Y_a\bar Y_b}{m_i}
    +\frac{\nu}{(\nu+2)m_i^2}
        \left(\widehat\Sigma_{aa}\widehat\Sigma_{bb}
                       +2\widehat\Sigma_{ab}^2\right).

The final factor :math:`\nu/(\nu+2)` corrects the
finite-residual-degree bias of a direct covariance plug-in.
The corrected moments can be supplied to the implicit
endpoint method even when the reading covariance is
anisotropic. Confidence bounds can be formed by partitioning
whole sites into independent blocks, each with its own
residual scatter and enough repeat degrees.

Choosing a common repeat depth for the second moment
----------------------------------------------------

Project onto a fixed unit vector and write :math:`Z_i` for
the scalar latent value, :math:`\lambda=\mathbb E Z_i^2`,
:math:`V=\operatorname{Var}(Z_i^2)`, and
:math:`\sigma^2` for the projected reading variance. For
fixed depths and deterministic weights, the unbiased
second-moment estimate has exact variance

.. math::

   \sum_i w_i^2
       \left(V+\frac{4\lambda\sigma^2}{m_i}
                 +\frac{2\sigma^4}{m_i^2}\right)
        +\frac{2\sigma^4}{\nu}
                       \left(\sum_i \frac{w_i}{m_i}\right)^2.

Indeed the independent site means give the first sum by
expanding the square of a scalar with independent centered
Gaussian error. The pooled variance correction contributes
the second term, independently of those means.
At common depth :math:`m\ge2`, equal weights minimize
the first sum and leave the second invariant. If
:math:`N` is divisible by :math:`m`, the result simplifies to

.. math::

   \frac{1}{N}
       \left(mV+4\lambda\sigma^2+\frac{2\sigma^4}{m-1}\right).

For :math:`V>0` its continuous minimizer is
:math:`1+\sqrt 2\,\sigma^2/\sqrt V` clipped to the feasible
range. At equal feasible budget the objective decreases on
one side of that minimizer and increases on the other,
so compare the two neighboring feasible depths. For an
arbitrary budget use :math:`\lfloor N/m\rfloor` sites
and substitute their actual reading count. For Gaussian
latent data :math:`V=2\lambda^2`, giving the unclipped
depth :math:`1+\sigma^2/\lambda`. If :math:`V=0`,
the continuous objective decreases with depth unless
the reading variance also vanishes.


Optimal second-moment weights at mixed depths
---------------------------------------------

The exact variance also gives the optimal weights at any
predetermined mixed schedule. Put
:math:`a_i=1/m_i`,
:math:`v_i=V+4\lambda\sigma^2a_i+2\sigma^4 a_i^2` and
:math:`c=2\sigma^4/\nu`. If the variances are nonzero, define

.. math::

   \tau=\frac{c\sum_i a_i/v_i}{1+c\sum_i a_i^2/v_i},
   \qquad
   w_i=\frac{(1-\tau a_i)/v_i}
              {\sum_j(1-\tau a_j)/v_j}.

These weights minimize exact variance among weights of sum
one. Indeed the variance matrix is
:math:`\operatorname{diag}(v_i)+caa^\top` and its inverse
applied to the all-ones vector gives the displayed weights
before normalization. They are nonnegative. If
:math:`\sigma^2>0`, use :math:`v_i\ge2\sigma^4 a_i^2`
to see

.. math::

   c\sum_i \frac{a_i(1-a_i)}{v_i}
      \le \frac{1}{\nu}\sum_i(m_i-1)=1,

which is equivalent to :math:`\tau\le1`. Since
:math:`a_i\le1`, each numerator is nonnegative.
When :math:`\sigma^2=0` and :math:`V>0`, the same
formula reduces to equal weights. If both vanish,
any weights of sum one give the exact scalar moment.

For fourth moments, the difference between the exact
Wishart correction and direct substitution of the usual
sample covariance is already visible in the scalar case.
Direct substitution in the fourth Hermite polynomial adds
bias :math:`6\sigma^4/(\nu m_i^2)`. The correction instead
uses the factor :math:`\nu/(\nu+2)` on the squared variance
estimate, which removes this bias exactly.

See :doc:`independent_repeat_moments` for a seeded replay of the
pooled mixed-fourth correction and its finite-degree plug-in bias.
