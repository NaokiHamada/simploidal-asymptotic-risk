Certified constants for the finite-degree crossover
===================================================

Use :math:`A_*` and the logarithmic correction from
:prf:ref:`thm-risk-proportional-crossover-correction`.
The localization in :eq:`risk-proportional-interior-box`
also permits sharper interval bounds on the constants.

.. prf:theorem:: Numerical enclosures for the crossover and its logarithmic shift
   :label: thm-risk-proportional-tight-constants

   The leading constant and logarithmic correction satisfy

   .. math::

      12.00774584172715815<A_*<12.00774584172715816,\qquad
      -8.294386<\frac{1}{2\mathcal R'(A_*)}<-8.294385.

   The risk prefactor and the constant shift satisfy

   .. math::

      0.215865<P(A_*)<0.215871,\qquad
      -25.433<-\frac{\log P(A_*)}{\mathcal R'(A_*)}<-25.431.

   These enclosures are computer-assisted.

.. prf:proof::

   **Bounds at one rational point.** Use the coordinates
   :math:`x=(u,k,m)` of the localization theorem, with
   :math:`j=1-u-k-m` and :math:`B=A-u`.
   For a rational radius :math:`0<r<1`, write
   :math:`P_{20}(r)=\sum_{n=0}^{20}c_n r^n` for the Taylor
   polynomial of :math:`\Psi`. Its coefficients are those in
   :doc:`skeleton_risk_proportional_growth` and satisfy
   :math:`0<c_n\leq1`. Thus

   .. math::

      P_{20}(r)\leq\Psi(r)\leq
                  U_{20}(r):=P_{20}(r)+\frac{r^{21}}{1-r}.

   For a lower witness at a rational point, start with masses
   :math:`m_n=Bc_n r^n/P_{20}(r)`. Adjust :math:`m_1`
   so the first moment is :math:`2j`, then adjust
   :math:`m_0` so the masses sum to :math:`B`.
   The verifier checks that every adjusted mass is positive.
   The same concavity argument as in
   :doc:`skeleton_risk_proportional_crossover_enclosure`
   lower-bounds the radial infimum by

   .. math::

      f(B)-\sum_{n=0}^{20}f(m_n)+\sum_{n=0}^{20}m_n\log c_n.

   For an upper bound, replace the infimum by its value at
   the chosen radius using :math:`U_{20}(r)` in place of
   :math:`\Psi(r)`. The resulting objective
   :math:`F_r^+(A,x)` majorizes :math:`F(A,x)`, and
   its radial term is affine in :math:`x`. The Hessian
   bound in the localization proof applies directly to
   this majorant because it was obtained by omitting the
   radial Hessian. In particular its Hessian is bounded
   above by :math:`-\operatorname{diag}(2/5,3,136)`
   throughout the box where :math:`k,m>0`.
   An outward bound on the tangent plane at a rational point
   therefore bounds the whole box. One maximizes the tangent
   by taking the larger endpoint value of each affine
   coordinate term, using derivative intervals for each
   component. The bound extends to the zero faces by
   continuity.

   Use the two rational endpoints in the theorem and the
   rational points and radii recorded in the verifier.
   The lower witness at the first endpoint is greater than
   :math:`3\cdot10^{-19}`. The tangent upper bound at the
   second endpoint is less than :math:`-2\cdot10^{-19}`.
   The strict decrease of :math:`\mathcal R` proves the
   enclosure for :math:`A_*`.

   **Bound the slope.** Let :math:`x_0` and
   :math:`r_0` be the point and radius used at the
   lower endpoint :math:`A_-`. Evaluate its tangent upper
   bound there, and evaluate the lower witness with the
   same point and radius at the upper endpoint :math:`A_+`.
   Their difference is less than :math:`6.5\cdot10^{-19}`.
   By pointwise monotonicity in :math:`A`, the upper
   majorant at :math:`A_-` bounds the value at any
   maximizer throughout the interval, and the lower witness
   at :math:`A_+` bounds the maximum below there.
   The uniform Hessian bound subtracts at least

   .. math::

      \frac15(u-u_0)^2+\frac32(k-k_0)^2+68(m-m_0)^2

   from the corresponding tangent at each point in the box.
   This confines each maximizer to deviations less than
   :math:`2\cdot10^{-9},10^{-9},10^{-10}` in the three
   coordinates. In particular it encloses :math:`j/B`.

   To enclose the minimizing radius, compare that interval
   to :math:`r\Psi'(r)/(2\Psi(r))` at
   :math:`r=0.035914850` and :math:`r=0.035914854`.
   The bounds on :math:`\Psi'` come from differentiating
   the polynomial prefix and bounding the remaining
   coefficients by one in its derivative series.
   Monotonicity of the logarithmic radial derivative
   confines the minimizing radius between these two values.
   The derivative of the optimized rate is

   .. math::

      \mathcal R'(A)
       =\log\frac{A^4}{(A-u)^2(A+2)(A+1)}+\log\Psi(r).

   Inserting the enclosures for :math:`A,u,r` yields a
   negative interval for this derivative. Reciprocal interval
   bounds give the stated enclosure for half its reciprocal.

   **Enclose the risk prefactor and constant shift.** Write
   :math:`\lambda=\log\Psi` and :math:`\mathcal G(x,y)=G(-x,-y)`.
   The two eigenvalues of the angular Hessian :math:`K(r)`
   in :doc:`skeleton_risk_interior_saddle` are

   .. math::

      \begin{aligned}
      e_+&=\frac{r\lambda'(r)+r^2\lambda''(r)}2,\\
      e_-&=e_+-2r^2\left(
           \frac{\mathcal G_{xy}(r,r)}{\Psi(r)}
            -\frac{\lambda'(r)^2}{4}\right).
      \end{aligned}

   These expressions follow by differentiating
   :math:`\log\mathcal G(r,r)=\lambda(r)` along the
   diagonal and comparing the mixed derivatives with the
   angular Hessian. Here
   :math:`\mathcal G_{xy}(r,r)=\sum_{n\geq1}
   \frac{n}{n+1} r^{2n-2}`. Prefixes and geometric
   remainder bounds enclose this expression and
   :math:`\Psi,\Psi',\Psi''` over the certified radial
   interval, by positivity of the series coefficients.

   To enclose the Hessian of the optimized objective, the
   negative entropy Hessian is a sum of rank-one matrices
   from the terms :math:`f` of affine arguments.
   The negative Hessian of the radial infimum adds the
   matrix

   .. math::

      \frac{v v^{\mathsf T}}{B(\lambda''+\lambda'/r)},
      \qquad v=(2/r-\lambda',2/r,2/r)^{\mathsf T}

   in the coordinates :math:`u,k,m`. This is the Schur
   complement contribution from eliminating the minimizing
   radius. It follows by differentiating the radial
   first-order condition and using
   :math:`B r\lambda'=2j`. Write :math:`H` for the full
   negative Hessian and :math:`\Gamma` for its angular
   block. The coordinate change has determinant of magnitude
   one for both matrices, so the values of their determinants
   agree with those in the prefactor theorem. The prefactor
   from that theorem satisfies

   .. math::

      P^2=\frac{2W^2\det\Gamma}{\pi(\det H)^2}.

   The expression for :math:`W^2` uses rational
   operations and :math:`\det K=e_+e_-`. Evaluate all
   factors on the certified intervals for
   :math:`A,u,k,m,r`. The arithmetic rounds every
   intermediate rational interval outward.
   For :math:`\pi` use the alternating series in Machin's
   identity :math:`\pi=16\arctan(1/5)-4\arctan(1/239)`.
   Comparison with the squares of the claimed endpoints
   bounds :math:`P`. Finally the logarithm enclosure for
   :math:`P^2` and the slope interval bound the constant
   term :math:`-\log(P^2)/(2\mathcal R'(A_*))`.

   The code uses the outward logarithm bounds of
   :doc:`skeleton_risk_proportional_crossover_enclosure`.
   The endpoint signs, location bound, slope and prefactor
   enclosures are replayed by

   .. code-block:: console

      python -m tools.risk_research.proportional_crossover_constants
