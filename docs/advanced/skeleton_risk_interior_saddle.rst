An interior saddle and the proportional risk prefactor
======================================================

Use the uniform-simplex assumptions and optimal allocation of
:doc:`skeleton_risk_joint_comparison`. Write
:math:`F(A,u,l,j)` for the objective in
:eq:`risk-proportional-growth-rate`, and
:math:`\mathcal R(A)` for its maximum.

For a strictly interior feasible point put
:math:`B=A-u,\ T=2+u`, and let :math:`r` be the minimizing
radius for :math:`I(B,j)`. Define the real angular Hessian

.. math::

   K(r)=-\left.\nabla^2_{t,v}
       \log G(-r e^{\mathrm it},-r e^{\mathrm iv})
                  \right|_{t=v=0},

using the analytic logarithm near its positive value at zero angles.
For :math:`0<y<x` write :math:`c(x,y)=\sqrt{x/(y(x-y))}` and set

.. math::

   \begin{aligned}
   W(A,u,l,j)={}&
       c(A,u)^2\sqrt{\frac{u(2+A)}{A(2+u)}}\,
       \left(\frac{u}{1-l}\right)^2 c(1-l,u)\\
     &{}\times\frac{c(l,j)c(T-l,j)}{c(T,l)}
            \frac{T(T-l-j)}{(T-l)^2}
       \sqrt{\frac{A+1}{A}}\,
       \frac{1}{B(1+r)^2\sqrt{\det K(r)}} .
   \end{aligned}

.. prf:theorem:: Proportional risk prefactor at a nondegenerate maximum
   :label: thm-risk-interior-saddle-prefactor

   Suppose that at :math:`A_0>0` the objective has a unique
   maximizer, strictly interior, with negative definite Hessian
   in :math:`(u,l,j)`. These properties persist in a
   neighborhood of :math:`A_0`. At its maximizer
   :math:`x_*(A)=(u_*(A),l_*(A),j_*(A))` let
   :math:`y=(l,j)` and put

   .. math::

      \Gamma=-F_{yy},\qquad
      \kappa=-F_{uu}+F_{uy}F_{yy}^{-1}F_{yu},\qquad
      P(A)=\frac{2W(A,x_*(A))}{\kappa\sqrt{2\pi\det\Gamma}}.

   Then, as :math:`D\to\infty` with :math:`A=M/D` in a
   sufficiently small fixed neighborhood of :math:`A_0`,

   .. math::
      :label: risk-proportional-interior-prefactor

      \frac{R_{\rm ind}(M,D)}{R_{\rm all}(M,D)}
        =P(A)D^{-1/2}\exp(D\mathcal R(A))(1+o(1)),

   uniformly in those integer pairs. The hypotheses hold at every
   sufficiently large fixed :math:`A_0`.

.. prf:proof::

   **A diagonal at an interior radius.** If :math:`q\to\infty`
   and :math:`J/q` lies in a compact subinterval of
   :math:`(0,\infty)`, let :math:`r` solve
   :math:`r(\log\Psi)'(r)=2J/q`. The radii then lie in a
   compact subinterval of :math:`(0,1)`. We claim uniformly that

   .. math::

      \delta_q(J)
        =\frac{\Psi(r)^q r^{-2J}}
               {2\pi q(1+r)^2\sqrt{\det K(r)}}(1+o(1)).

   To prove this, use the two-circle coefficient integral of
   :doc:`skeleton_risk_joint_large_ratio`. It is valid globally
   with the kernel ratio raised to the integer power :math:`q`.
   Near the saddle use the analytic logarithm to expand the
   phase. Away from it the positive square kernel representation
   and Cauchy--Schwarz give

   .. math::

      |G(-re^{\mathrm it},-re^{\mathrm iv})|
         \leq \sqrt{Q_r(t)Q_r(v)},\qquad
      Q_r(t)=2\operatorname{Re}g(-re^{\mathrm it})-g(r^2).

   The derivative with respect to cosine in the proof of
   :prf:ref:`thm-risk-proportional-growth` shows that
   :math:`\Psi(r)-Q_r(t)\geq c_0(1-\cos t)` with
   :math:`c_0>0` uniform over the compact radius interval.
   For example, restrict the integral in that derivative
   to its integration parameter in :math:`[0,1/2]` to
   obtain a uniform strictly positive magnitude. Since
   :math:`\Psi(r)` is bounded there, the normalized kernel
   power is bounded in modulus by
   :math:`\exp(-c_1 q(t^2+v^2))` on the integration square.
   The same bound locally shows that :math:`K(r)` is positive
   definite with eigenvalues bounded away from zero.
   Its entries are real because the Taylor coefficients of the
   logarithm at the positive radial point are real in the
   radial variables, and the second angular derivatives
   introduce only real signs.

   The radial equation cancels the two linear phases by
   symmetry. Rescaling both angles by :math:`q^{-1/2}`,
   the quadratic term has matrix :math:`-K(r)`. The
   denominator tends locally to :math:`(1+r)^2`. Taylor
   remainders and the Gaussian bound are uniform on the
   compact radius interval. Evaluating the two-dimensional
   Gaussian integral gives the displayed diagonal prefactor.

   **The coefficient summands.** In a compact interior region
   of :math:`(A,u,l,j)`, combine this estimate with Stirling's
   formula for the exact term in the proportional-growth proof.
   The term divided by :math:`R_{\rm all}` equals

   .. math::

      (2\pi D)^{-5/2} W(A,u,l,j)
             \exp(DF(A,u,l,j))(1+o(1))

   uniformly there. The squared binomial contributes
   :math:`(2\pi D)^{-1}c(A,u)^2`, and the rising-factorial
   ratio contributes :math:`\sqrt{u(2+A)/(A(2+u))}`.
   For the angular binomial, the two-unit shifts multiply the
   ordinary prefix by :math:`(u/(1-l))^2`. For the
   conditional probability the shifts in
   :math:`\binom{TD-L-1}{J}/\binom{TD-1}{L}` contribute
   :math:`T(T-l-j)/(T-l)^2`. The one-unit shift for
   :math:`R_{\rm all}=\binom{(A+1)D-1}{D}` gives the
   reciprocal prefix :math:`\sqrt{(A+1)/A}` after
   taking out the :math:`(2\pi D)^{1/2}` factor.
   These factors and the diagonal prefactor give :math:`W`.

   **Sum over the angular indices, then over the skeletons.**
   The implicit function theorem gives the maximizer smoothly in
   :math:`A` near :math:`A_0`. It remains the unique global
   maximizer after shrinking the neighborhood, by compactness
   and the strict gap outside an interior neighborhood of the
   original maximizer. This compactness argument also applies if
   the domain endpoint :math:`\min(A,1)` varies. For the same
   reason, contributions outside a fixed small neighborhood of
   the saddle are exponentially smaller, uniformly for nearby
   :math:`A`. To see this at the discrete level, use the
   proportional-growth upper bound at each fixed radial
   parameter. If a sequence of terms outside the neighborhood
   had normalized logarithms approaching the maximum, a
   subsequence of scaled indices would converge there and give,
   after taking the radial infimum, an objective attaining the
   maximum outside the neighborhood. The polynomial number of
   terms does not affect the exponential gap.

   Near :math:`u_*(A)`, the local maximizing angular pair
   :math:`y(A,u)` is smooth by invertibility of :math:`F_{yy}`.
   Write :math:`F_{\max}(A,u)=F(A,u,y(A,u))`. Summing over
   the two angular indices for that :math:`u` multiplies the
   local summand by
   :math:`(2\pi D)/\sqrt{\det(-F_{yy})}`,
   with the Hessian evaluated at :math:`y(A,u)`. Indeed the
   mesh after centering and multiplying by :math:`\sqrt D`
   is :math:`D^{-1/2}` in each coordinate. Taylor expansion
   gives the Gaussian exponential on bounded rescaled sets, and
   negative curvature bounds the unbounded rescaled tail by a
   Gaussian. Riemann sums with arbitrary offsets within one mesh
   interval have the same limit. The estimates are uniform for
   :math:`A,u` in smaller fixed neighborhoods.

   Taking square roots now gives a factor
   :math:`(2\pi D)^{-3/4}\sqrt W/(\det\Gamma)^{1/4}`
   at the full saddle. The last sum is over the skeleton index,
   with exponent :math:`D F_{\max}(A,u)/2`. Differentiating
   the maximizing equation for :math:`y(A,u)` shows that
   the negative second derivative of
   :math:`F_{\max}(A,u)` is :math:`\kappa>0` at
   :math:`u_*(A)`. The same one-dimensional Riemann sum
   argument multiplies the prefactor by
   :math:`\sqrt{4\pi D/\kappa}`. Squaring the result
   proves :eq:`risk-proportional-interior-prefactor`.

   **The hypotheses at large fixed ratios.** By
   :prf:ref:`thm-risk-large-proportional-ratio`, all
   maximizers are near :math:`u_\infty` with
   :math:`k=1-u-l` and :math:`m=l-j` positive and
   of order :math:`A^{-2}`. In these coordinates
   the angular and conditional entropies supply
   :math:`-f(k)-f(m)`. The remaining terms after
   subtracting the affine logarithmic penalty are smooth in
   a neighborhood of the limiting point with bounded second
   derivatives, by the uniform analytic radial expansion.
   The :math:`u,u` derivative tends to the strictly negative
   :math:`C_0''(u_\infty)` there. The other two diagonal
   derivatives have the additional terms :math:`-1/k` and
   :math:`-1/m`. Thus the Hessian is negative definite on
   a convex neighborhood containing all maximizers for large
   :math:`A`, for instance a small interval about
   :math:`u_\infty` times two intervals from zero to a
   sufficiently large constant times :math:`A^{-2}`,
   excluding their zero endpoints. The bounded mixed entries
   cannot offset both diverging negative diagonal entries,
   as follows by completing squares. Strict concavity on
   this neighborhood gives uniqueness and nondegeneracy.

.. prf:corollary:: Crossover correction under the interior saddle hypothesis
   :label: cor-risk-interior-crossover-prefactor

   If the interior saddle hypothesis holds at the proportional
   crossover :math:`A_*`, then

   .. math::

      M_{\rm loss}(D)
         = A_*D+\frac{\log D}{2\mathcal R'(A_*)}+O(1).

   Along sequences with
   :math:`M-A_*D-\log D/(2\mathcal R'(A_*))\to w` finite,
   the risk ratio tends to :math:`P(A_*)e^{\mathcal R'(A_*)w}`.
   Define

   .. math::

      \mu_D=A_*D+\frac{\log D}{2\mathcal R'(A_*)}
                     -\frac{\log P(A_*)}{\mathcal R'(A_*)}.

   For every fixed :math:`\varepsilon>0` and all sufficiently
   large :math:`D`,

   .. math::

      \lfloor\mu_D-\varepsilon\rfloor
         \leq M_{\rm loss}(D)
         \leq \lceil\mu_D+\varepsilon\rceil-1.

.. prf:proof::

   Under the hypothesis, :math:`\mathcal R` is smooth
   near :math:`A_*`, and the pointwise derivative bound in
   :prf:ref:`thm-risk-proportional-growth` gives
   :math:`\mathcal R'(A_*)<0`. Substitute the stated scale
   into :eq:`risk-proportional-interior-prefactor` and
   expand :math:`D\mathcal R(M/D)` about :math:`A_*`.
   The term :math:`(\log D)/2` cancels the power of
   :math:`D`. The Taylor error is
   :math:`O((\log D)^2/D)` for bounded offsets.

   The explicit logarithmic main term at the real centers
   :math:`\mu_D\pm\varepsilon` tends to
   :math:`\pm\mathcal R'(A_*)\varepsilon`. The witness
   :math:`\lfloor\mu_D-\varepsilon\rfloor` is in the
   local neighborhood and loses. For uniform victory at
   all integer counts at least :math:`\mu_D+\varepsilon`
   in the local neighborhood, the explicit
   logarithm :math:`D\mathcal R(A)-\tfrac12\log D+\log P(A)`
   decreases with :math:`A` for large :math:`D` and the
   remainder tends uniformly to zero. Beyond that neighborhood
   toward larger ratios, the strictly negative proportional
   rate and the uniform large-vertex region of
   :prf:ref:`thm-risk-uniform-dimension-tail` give victory
   by the same subsequence argument as in the leading
   crossover proof. This proves the integer bracket and the
   last-loss shift.

.. prf:theorem:: Interior maximum and finite-degree proportional crossover
   :label: thm-risk-proportional-crossover-correction

   For each :math:`A\in[12,97/8]` the proportional objective has
   a unique, strictly interior maximizer with negative definite
   Hessian. Consequently the actual large-vertex crossover satisfies

   .. math::

      M_{\rm loss}(D)=A_*D+
                   \frac{\log D}{2\mathcal R'(A_*)}+O(1).

   The risk profile in
   :prf:ref:`cor-risk-interior-crossover-prefactor` holds at
   :math:`A_*`. The localization of the maximizers is
   computer-assisted.

.. prf:proof::

   **Localize the maximizers.** In the coordinates
   :math:`u,k=1-u-l,m=l-j` we show that all maximizers lie in

   .. math::
      :label: risk-proportional-interior-box

      \frac34\leq u\leq\frac78,\qquad
      0\leq k\leq\frac1{50},\qquad
      0\leq m\leq\frac1{400}.

   Partition :math:`[12,97/8]` into two closed intervals
   of length :math:`1/16`. On one such interval
   :math:`[A_-,A_+]`, an upper bound for a feasible
   box at :math:`A_-` bounds that box throughout the
   interval by the pointwise monotonicity in the proof of
   :prf:ref:`thm-risk-proportional-growth`. The lower
   witness of :doc:`skeleton_risk_proportional_crossover_enclosure`
   remains feasible at :math:`A_+`: use the same
   :math:`u,l,j` and adjust the degree-zero mass to
   :math:`A_+-u-m_1-m_2-m_3`. Its lower rate bound at
   :math:`A_+` is also a lower bound for
   :math:`\mathcal R(A)` across the interval.

   For each interval start with the full feasible domain
   in the unit cube. Accept a clipped box if all of its
   feasible points lie in :eq:`risk-proportional-interior-box`.
   Discard it if the upper bound at :math:`A_-` is smaller
   than the witness lower bound at :math:`A_+`, and split
   a widest side in the remaining cases. All bounds use the
   rational intervals in the crossover verifier. The complete
   subdivision is replayed by

   .. code-block:: console

      python -m tools.risk_research.proportional_crossover

   An incomplete search raises an error. The retained boxes
   cover every maximizer for both parameter intervals,
   proving the localization.

   **Curvature in the localized region.** Here
   :math:`l=1-u-k`, :math:`j=1-u-k-m\geq41/400`,
   and :math:`T-l-j=3u+2k+m`. The variables
   :math:`k,m` at any maximizer are strictly positive:
   the terms :math:`-f(k),-f(m)` have infinite positive
   right derivatives at zero while all other terms there
   have finite one-sided derivatives. The other original
   feasibility inequalities are strict in the localized box.

   The radial infimum is concave in
   :math:`(B,j)`, being an infimum of affine functions,
   and is smooth at these interior points. Its Hessian
   after the affine coordinate change is nonpositive.
   For a direction :math:`(a,b,c)` in :math:`(u,k,m)`,
   the remaining entropy terms give the upper bound

   .. math::

      \begin{aligned}
       &-\frac4u a^2
          +\frac{(a+b)^2}{u+k}
          +\frac{2(2a+b)^2}{T-l}
          -\frac{(3a+2b+c)^2}{T-l-j}\\
       &\qquad-\frac{b^2}{k}-\frac{c^2}{m}
                    -\frac4j(a+b)c .
      \end{aligned}

   To obtain it, combine the :math:`2f(l)-2f(j)`
   terms using :math:`2/l-2/j\leq0` on the coefficient
   of :math:`(a+b)^2`. Their additional pure
   :math:`c^2` term, and the :math:`-2/(A-u)` term
   in the pure :math:`a^2` coefficient, are nonpositive
   and can be omitted. The :math:`f(T)` terms cancel.

   In :eq:`risk-proportional-interior-box`,
   :math:`u+k\geq3/4` and :math:`T-l\geq5/2`, while
   :math:`9/4\leq T-l-j\leq1067/400`.
   Bounding each coefficient of the displayed quadratic
   form gives

   .. math::

      -\frac{17}{5}a^2-49b^2-400c^2
                      +12|ab|+42|ac|+41|bc|.

   Bound the three products respectively by
   :math:`a^2+36b^2`, :math:`2a^2+(441/2)c^2`, and
   :math:`10b^2+(1681/40)c^2`. The coefficients of
   all three squares remain strictly negative. Thus the
   Hessian is negative definite throughout the localized
   box where :math:`k,m>0`. That region is convex
   in the chosen coordinates, so strict concavity rules out
   two distinct maximizers. This proves the saddle
   hypothesis on the full interval. Since the enclosure
   theorem places :math:`A_*` strictly inside it,
   :prf:ref:`cor-risk-interior-crossover-prefactor`
   gives the claimed logarithmic shift and risk profile.

:prf:ref:`thm-risk-proportional-tight-constants` gives certified
numerical enclosures for the rate zero, prefactor and both corrections.
