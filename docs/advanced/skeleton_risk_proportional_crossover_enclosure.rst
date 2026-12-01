A certified enclosure of the proportional crossover
===================================================

Let :math:`\mathcal R(A)` and :math:`A_*` be the rate and the
unique large-vertex crossover of
:prf:ref:`thm-risk-proportional-growth`. The following enclosure
uses the variational objective in
:eq:`risk-proportional-growth-rate`.

.. prf:theorem:: Certified signs at 12 and 97/8
   :label: thm-risk-proportional-crossover-enclosure

   The rates satisfy

   .. math::

      \mathcal R(12)>\frac{1}{2500},\qquad
      \mathcal R(97/8)\leq-\frac{1}{10^{10}}.

   Consequently :math:`12<A_*<97/8=12.125`.
   The two sign comparisons are computer-assisted.

.. prf:proof::

   **A lower witness.** At :math:`A=12` choose

   .. math::

      u=4/5,\qquad l=497/2500,\qquad j=9939/50000.

   Set :math:`B=A-u` and use
   :math:`\Psi(r)\geq\sum_{i=0}^3 c_i r^i` with
   :math:`(c_0,c_1,c_2,c_3)=(1,1,1/6,1/6)`. Put
   :math:`m_2=23/10000,\ m_3=1/12500`,
   :math:`m_1=2j-2m_2-3m_3` and
   :math:`m_0=B-m_1-m_2-m_3`. The masses are positive,
   sum to :math:`B`, and have first moment :math:`2j`.
   Concavity of the logarithm with weights :math:`m_i/B`
   gives

   .. math::

      B\log\Psi(r)-2j\log r
        \geq f(B)-\sum_{i=0}^3 f(m_i)-(m_2+m_3)\log 6.

   This lower bound holds for every radius. Substituting it into
   the objective and evaluating the logarithms with outward
   bounds gives the stated positive margin.

   **An upper bound on a box.** At :math:`A=97/8` start with the
   unit cube in :math:`(u,l,j)` and clip each box's coordinate
   ranges using :math:`u+l\leq1` and :math:`j\leq l`. A range
   becoming empty proves that the box is infeasible. For a
   remaining box denote its lower and upper endpoints by
   subscripts minus and plus.

   The part of the objective that is independent of :math:`l,j`
   increases with :math:`u`. Its derivative on :math:`0<u<1`
   is :math:`\log((A-u)^2(2+u)/u^3)>0`. Evaluate that part at
   :math:`u_+`. The angular entropy :math:`E(1-l,u)` decreases
   with :math:`l` and is maximized at :math:`u=(1-l)/2` for
   fixed :math:`l`. Use :math:`l_-` and project
   :math:`(1-l_-)/2` onto :math:`[u_-,u_+]`.

   Write the conditional entropy as

   .. math::

      2f(l)+2f(T-l)-2f(j)-f(l-j)-f(T-l-j)-f(T),
      \qquad T=2+u.

   It is nonpositive by the conditional probability bound in
   :doc:`skeleton_risk_proportional_growth`. For another upper
   bound, use interval maxima of :math:`f` on the positive terms
   and interval minima on the subtracted terms. Convexity places
   a maximum at an endpoint. When monotonicity does not select an
   endpoint for a minimum, use the global bound
   :math:`f\geq-46/125`, which follows from
   :math:`\sum_{k=0}^6 1/k!>125/46`.

   For the diagonal term, if :math:`j_+=0` use :math:`I(B,0)=0`.
   Otherwise take :math:`r=2j_+/(A-u_-)`, which lies strictly
   between zero and one. By the series coefficients of :math:`\Psi`,

   .. math::

      I(A-u,j)\leq
      (A-u_-)\log\!\left(1+r+\frac{r^2}{6(1-r)}\right)
                    -2j_+\log r.

   Sum the bounds for the four parts. The verifier recursively
   bisects a widest side of every feasible box whose upper
   bound exceeds :math:`-10^{-10}`. The closed children cover
   the parent, including their common boundary. The search
   finishes with every leaf infeasible or certified at the
   claimed negative margin, covering the full feasible set.

   **Arithmetic and replay.** The coordinates and arithmetic
   outside logarithms are rational. For a positive rational
   argument, directed decimal division encloses its value. By
   monotonicity, taking the logarithm at those two endpoints
   and stepping one representable number outward after each
   correctly rounded evaluation encloses the exact logarithm.
   The result is converted back to rationals for all sign
   decisions. The relevant decimal operations are specified in
   the Python documentation. `Decimal arithmetic <https://docs.python.org/3/library/decimal.html#decimal.Decimal.ln>`_.

   The complete deterministic check is

   .. code-block:: console

      python -m tools.risk_research.proportional_crossover

   The command succeeds only after the lower margin is verified
   and the subdivision stack is empty. Its finite box budget
   detects an incomplete search. Strict monotonicity of
   :math:`\mathcal R` on :math:`[11,\infty)` places the
   crossover between the two certified signs.
