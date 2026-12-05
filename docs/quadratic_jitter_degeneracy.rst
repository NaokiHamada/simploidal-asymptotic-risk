Randomized sites with a rank-deficient cardinal derivative
==========================================================

The acceptance probability for a small distance threshold can be
larger when some coordinate directions first move the cardinal row
to second order. This occurs at the midpoint of a quadratic loop,
where the two endpoints carry the same control.

Linear and quadratic coordinate directions
------------------------------------------

.. prf:theorem:: Proposal probability with quadratic kernel directions
   :label: thm-quadratic-jitter-degeneracy

   Let :math:`g` be a twice continuously differentiable map from a
   neighborhood of the origin in a :math:`d`-dimensional Euclidean
   chart to a Euclidean space, with :math:`g(0)=0` and derivative
   of rank :math:`p<d`. Put :math:`k=d-p`. Take orthonormal
   coordinates :math:`(s,t)` on the orthogonal complement of
   the derivative kernel and on the kernel, respectively. Write
   :math:`A s=Dg(0)(s,0)` and
   :math:`B(t,t)=D^2g(0)[(0,t),(0,t)]/2`.
   Suppose the orthogonal projection :math:`P` onto the complement
   of :math:`\operatorname{im} A` satisfies
   :math:`\|P B(t,t)\|\ge b\|t\|^2` for some :math:`b>0`.

   For proposals with density :math:`q` continuous and positive at
   zero, restrict acceptance to a sufficiently small fixed
   neighborhood of zero and require :math:`\|g(s,t)\|\le r`.
   Then the acceptance probability is asymptotic to

   .. math::

      q(0)\,\operatorname{vol}
      \{(y,z):\|Ay+B(z,z)\|\le1\}\,r^{p+k/2}.

   The volume is finite and positive. For independently repeated
   proposals, the mean count is the reciprocal of this probability.

.. prf:proof::

   Put :math:`L(s,t)=As+B(t,t)`. Projection first gives
   :math:`\|t\|^2\le \|L(s,t)\|/b`.
   The injectivity of :math:`A` on its domain and the upper bound
   :math:`\|B(t,t)\|\le C\|t\|^2` then bound
   :math:`\|s\|` by a constant times :math:`\|L(s,t)\|`.
   If :math:`p=0`, the latter estimate is vacuous. Consequently
   :math:`\|L(s,t)\|\ge c(\|s\|+\|t\|^2)` for some :math:`c>0`.

   Taylor's formula gives :math:`g(s,t)=L(s,t)+o(\|s\|+\|t\|^2)`.
   The omitted quadratic terms contain at least one factor
   :math:`s`, and the second-order remainder is
   :math:`o(\|s\|^2+\|t\|^2)`, which justifies the stated order.
   On a small fixed neighborhood,
   :math:`\|g(s,t)\|\ge(c/2)(\|s\|+\|t\|^2)`.

   Substitute :math:`s=ry,\ t=\sqrt r\,z`. For accepted points
   the rescaled variables stay in a fixed bounded set, and
   :math:`g(ry,\sqrt r\,z)/r\to L(y,z)`. The boundary of the
   limiting acceptance region has volume zero because
   :math:`\|L(y,z)\|^2-1` is a nonzero polynomial. Its sublevel
   set has finite volume by the lower bound and positive volume
   by continuity at zero. The Jacobian of the rescaling is
   :math:`r^{p+k/2}`, and dominated convergence with
   :math:`q(ry,\sqrt r\,z)\to q(0)` gives the formula.

Apply the theorem to the variance-weighted deviation of the cardinal
row in :prf:ref:`prop-variance-weighted-displacement`. The risk bound
still uses the sum of squared thresholds. The optimization in
:prf:ref:`thm-mixed-dimension-jitter` now uses the acceptance exponent
:math:`p+k/2` at each site with quadratic kernel directions and the
ordinary chart dimension at regular sites. Its convex allocation and
leading cost proof apply to these positive real exponents.

An indefinite quadratic term
----------------------------

The coercivity condition rules out kernel directions in which the
projected quadratic term also vanishes. For
:math:`g(s,u,v)=(s,uv)` with uniform proposals on :math:`[-1,1]^3`,
the derivative has rank one and the kernel dimension is two.
However, for :math:`0<r\le1` the acceptance probability is exactly

.. math::

   P(r)=\frac{\pi}{4}r^2\left(\log(2/r)+\frac12\right).

To see this, condition on :math:`|s|`, which is uniform on
:math:`[0,1]`. The inner acceptance probability at
:math:`|s|\le r` is :math:`w(1-\log w)`, where
:math:`w=\sqrt{r^2-s^2}`. This is the distribution function
of the product of two independent uniform variables on
:math:`[0,1]`. Integrate over :math:`|s|\le r` and use
:math:`s=r\sin\theta`. The resulting two integrals are
:math:`\int_0^{\pi/2}\cos^2\theta\,d\theta=\pi/4` and
:math:`\int_0^{\pi/2}\cos^2\theta\log\cos\theta\,d\theta
= (\pi/8)(1-2\log 2)`, the latter by differentiating the
beta integral. The two zero lines of the projected quadratic
term give the additional logarithmic factor.

Quadratic loop
--------------

A quadratic Bernstein interval with identified endpoints has global
basis :math:`(1-b(x),b(x))` with :math:`b(x)=2x(1-x)`. Observe the
shared endpoint at :math:`x=0` and keep it fixed. Let the reference
for the other observation be the midpoint. Moving it to
:math:`1/2+u` changes its cardinal row from :math:`(0,1)` to
:math:`(4u^2,1-4u^2)`. With common error variance, the deviation
has norm :math:`4\sqrt 2\,u^2`. Under uniform proposals on
:math:`[0,1]` its acceptance probability for :math:`0<r\le\sqrt 2`
is exactly :math:`2\sqrt{r/(4\sqrt 2)}`. Here the formula holds on
the full interval because the midpoint is the only preimage of its
cardinal row.

With unit error variances and uniform prediction on the interval,
the reference risk is :math:`11/15` and the relative risk is
:math:`1+(48/11)u^2+O(u^4)`. This follows from the two basis rows
and the uniform Gram
:math:`G=\left(\begin{smallmatrix}7/15&1/5\\1/5&2/15\end{smallmatrix}\right)`.
Under a small relative risk tolerance :math:`\delta`, the mean
proposal count for the moving site is of order
:math:`\delta^{-1/2}`. The information remains full rank near the
midpoint even though the derivative of the cardinal row vanishes.

The replay checks the loop formulas exactly and uses one-dimensional
quadrature for a two-dimensional map with both a linear and a
quadratic direction. The latter example tests the exponent
:math:`3/2` and its limiting acceptance constant. The replay also
checks the logarithmic correction for the indefinite example.

.. code-block:: console

   python -m tools.risk_research.quadratic_jitter_degeneracy_demo
