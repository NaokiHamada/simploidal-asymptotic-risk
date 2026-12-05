Optimal sites on regular graphs of polynomial intervals
========================================================

Use the graph prediction model of
:prf:ref:`thm-graph-polynomial-prediction-sites`, with correctly
specified means and uniform evaluation within each edge. Each edge
has distinct endpoints. Vertex readings are shared by incident
edges. Here the graph has valence :math:`k` at every vertex,
all :math:`m` edges have equal evaluation weight, and every
edge uses polynomial degree :math:`d\ge1`.

A single local design for all edges
------------------------------------

.. prf:theorem:: Regular-graph reduction of optimal probability designs
   :label: thm-regular-interval-graph-design

   For a single interval, write :math:`E_j` for the uniform
   squared norm of the Lagrange cardinal at site :math:`j`
   among the two endpoints and :math:`d-1` ordered interior
   sites. Choose reflected interior sites to minimize

   .. math::

      L_k(t)
        =\frac{\sqrt{E_0(t)}+\sqrt{E_d(t)}}{\sqrt k}
           +\sum_{j=1}^{d-1}\sqrt{E_j(t)}.

   Use this pattern on every edge, with optimized mass
   :math:`\sqrt{kE_0}/(m L_k)` at each vertex and
   :math:`\sqrt{E_j}/(m L_k)` at each interior site of
   type :math:`j`. This is the unique globally optimal
   probability design. Its risk coefficient is :math:`mL_k^2`.
   The interior positions depend on :math:`k,d` and the local
   evaluation law. They do not require the adjacency matrix.

.. prf:proof::

   A minimum of :math:`L_k` over the reflected ordered sites is
   attained in the interior. A site collision makes the
   interpolation matrix singular in the limit, and its cardinal
   energies cannot all stay bounded because the evaluation Gram
   is positive definite. Reflection preserves :math:`L_k`.
   At the symmetric minimizer its gradient lies in the fixed
   subspace of the reflection. It vanishes on that subspace
   by stationarity of the constrained optimum, and so vanishes
   in all coordinates.

   The graph cardinal energies at the common site pattern are
   :math:`kE_0/m` at each vertex, since the two endpoint energies
   coincide, and :math:`E_j/m` at each interior site of type
   :math:`j`. The formula for the masses and risk follows
   from square-root allocation and :math:`|V|=2m/k`.

   Varying just one edge changes the sums of energies at its
   two endpoints through that edge's cardinal functions. The
   derivative of the graph sum of square roots in the edge
   coordinates is :math:`m^{-1/2}` times the derivative of
   :math:`L_k` there. Thus the proposed design is stationary
   within the saturated graph sites. The sensitivity polynomial
   proof of :prf:ref:`thm-graph-polynomial-prediction-sites`
   certifies global optimality at any such interior stationary
   point. The uniqueness statement gives the conclusion.

When midpoints are optimal for quadratics
------------------------------------------

For degree two the reflected site is the midpoint. The incident
vertex energy per edge is :math:`2/15` and the midpoint energy
is :math:`8/15`. This gives the explicit regular-graph coefficient

.. math::

   F_*=\frac{8m}{15}(1+k^{-1/2})^2.

The midpoint criterion also has a form for arbitrary positive
edge weights. Let :math:`w_v=\sum_{e\ni v} w_e`. At the
all-midpoint pattern, the derivative of the sum of square roots
of the cardinal weights with respect to the coordinate on
edge :math:`e=(v,u)`, measured from :math:`v`, is

.. math::

   \frac{w_e}{15}
     \left(\frac{1}{\sqrt{(2/15)w_v}}
                  -\frac{1}{\sqrt{(2/15)w_u}}\right).

To see this, use the quadratic weights in
:doc:`tree_mixed_degree_budget`. The interior variance term
has zero derivative at the midpoint. The two endpoint
transfer derivatives are :math:`-2,2` there, and the
derivative of the endpoint energy at transfer :math:`1/2`
is :math:`-1/15`. Hence all-midpoint sites are globally
optimal exactly when the weighted incidence is constant on
each connected component. Otherwise, on an edge whose endpoint
weights differ, moving the site away from the larger-weight
endpoint lowers risk to first order with the masses optimized.

Cubic sites depend monotonically on valence
--------------------------------------------

.. prf:proposition:: The optimal cubic sites contract toward the midpoint
   :label: prop-regular-cubic-sites

   Write the cubic interior sites as
   :math:`(1-\sqrt u)/2,(1+\sqrt u)/2`. At valence :math:`k`
   the unique optimum :math:`u_k` lies in

   .. math::

      u_\infty=\frac{\sqrt{65}-3}{28}<u_k<\frac5{21}.

   It strictly decreases with :math:`k` and approaches
   :math:`u_\infty` at rate :math:`\Theta(k^{-1/2})`.

.. prf:proof::

   On :math:`[-1,1]` with sites
   :math:`-1,-\sqrt u,\sqrt u,1`, integrating the squared
   cardinal polynomials under uniform evaluation gives

   .. math::

      E_{\rm v}(u)=
        \frac{35u^2-28u+9}{105(1-u)^2},\qquad
      E_{\rm i}(u)=
        \frac{2(7u+1)}{105u(1-u)^2}.

   By the graph reduction the site minimizes
   :math:`\sqrt{E_{\rm v}(u)}/\sqrt k+\sqrt{E_{\rm i}(u)}`.
   The derivatives of the energies have signs given by
   :math:`42u-10` and :math:`14u^2+3u-1`, respectively.
   Thus the optimum is strictly inside the displayed interval
   where the first energy decreases and the second increases.
   As the positive multiplier :math:`k^{-1/2}` decreases,
   comparison of the two minimizing inequalities shows that
   the optimal second energy decreases. Since it is strictly
   increasing on the interval, the optimal location decreases.
   The change is strict by the first-order equation.

   As :math:`k^{-1/2}\to0` the minimum approaches the
   unique minimum of :math:`\sqrt{E_{\rm i}}` at
   :math:`u_\infty`. That minimum has positive second
   derivative because the numerator of its first derivative
   has a simple root. The first derivative of
   :math:`\sqrt{E_{\rm v}}` there is strictly negative.
   Applying the implicit function theorem to the first-order
   equation gives a positive leading displacement proportional
   to :math:`k^{-1/2}`.

.. code-block:: console

   python -m tools.risk_research.regular_interval_graph_design_demo
