Optimal interval designs with repeated incidence types
=======================================================

Use the polynomial interval graph model of
:prf:ref:`thm-graph-polynomial-prediction-sites`. Orient every edge
from coordinate zero to coordinate one. Give each edge a type
:math:`\tau`, with a common degree :math:`d_\tau` and common positive
evaluation weight :math:`w_\tau` per edge of that type.
Give every vertex a class :math:`c`. Assume that all edges of a type
have the same ordered endpoint classes. Within a class, each vertex
has the same counts :math:`a_{c\tau s}` of incident edges of type
:math:`\tau` on side :math:`s\in\{0,1\}`.
Write :math:`n_c` and :math:`m_\tau` for the class size and type size.

.. prf:theorem:: Reduction by repeated incidence types
   :label: thm-interval-graph-design-types

   Use a common ordered set of interior sites :math:`t_\tau`
   within each edge type. Let :math:`E_{\tau 0},\ldots,E_{\tau d_\tau}`
   be the squared norms of their endpoint and interior cardinal
   polynomials under uniform evaluation on one edge. Define

   .. math::
      S_c=\sum_\tau w_\tau
           \left(a_{c\tau 0}E_{\tau 0}
                 +a_{c\tau 1}E_{\tau d_\tau}\right),
      \qquad
      L=\sum_c n_c\sqrt{S_c}
        +\sum_\tau m_\tau\sum_{j=1}^{d_\tau-1}
                  \sqrt{w_\tau E_{\tau j}}.

   Minimize :math:`L` over the interior sites of each type.
   The common sites thereby obtained, with mass :math:`\sqrt{S_c}/L`
   per class-:math:`c` vertex and :math:`\sqrt{w_\tau E_{\tau j}}/L`
   per type-:math:`\tau` interior site of index :math:`j`, form the
   unique optimal probability design on the full graph.
   Its prediction risk coefficient is :math:`L^2`.

.. prf:proof::

   In site-value coordinates a vertex cardinal function restricts to the
   corresponding endpoint cardinal on each incident edge. An interior
   cardinal vanishes on every other edge. This gives the energies in
   the statement and the masses by square-root allocation. A minimum
   of the reduced objective is attained away from collisions. A
   collision makes the local interpolation matrix singular and some
   cardinal norm unbounded because the evaluation Gram on that edge
   is positive definite. Its energy appears with positive weight in
   :math:`L`.

   At a common site pattern, a displacement on a single edge of
   type :math:`\tau` contributes the same gradient to the full sum
   of square roots for every edge of that type. Its two endpoint
   denominators are determined by their classes and its interior
   denominators by that type. The derivative in the reduced
   coordinates is the sum of those :math:`m_\tau` equal derivatives.
   Stationarity of the reduced minimum therefore gives stationarity
   for every edge separately. The sensitivity polynomial in
   :prf:ref:`thm-graph-polynomial-prediction-sites` certifies global
   optimality and uniqueness for that stationary saturated design.

A bipartite graph with constant valence on each side
-----------------------------------------------------

Consider an equal-weight bipartite graph with :math:`m` edges.
Every vertex on the first side has valence :math:`k_0` and every
vertex on the second side has valence :math:`k_1`. Orient the edges
from the first side to the second. At a common polynomial degree,
the reduced objective takes the single-edge form

.. math::
   L=\sqrt m
      \left(\sqrt{E_0/k_0}+\sqrt{E_d/k_1}
                          +\sum_{j=1}^{d-1}\sqrt{E_j}\right).

For quadratics and coordinate :math:`t`, the endpoint and interior
energies are

.. math::
   E_0=\frac15-\frac{r_0}5+\frac{2r_0^2}{15},\qquad
   E_2=\frac15-\frac{r_1}5+\frac{2r_1^2}{15},\qquad
   E_1=\frac{1}{30t^2(1-t)^2},
   \qquad r_0=\frac{1-t}{2t},\quad r_1=\frac{t}{2(1-t)}.

The energy formula follows by integrating the quadratic cardinals.
At the midpoint, the reduced derivative has the sign of
:math:`k_0^{-1/2}-k_1^{-1/2}`. The site is the midpoint for equal
valences. For unequal valences it moves toward the side of smaller
valence. Indeed the objective diverges at both endpoints, so the
midpoint derivative guarantees a stationary point on the stated
side. Every such point is certified by the theorem's sensitivity
argument and there is a unique optimum. This covers stars and
complete bipartite graphs without requiring separate site
optimization on each edge.

.. code-block:: console

   python -m tools.risk_research.interval_graph_design_types_demo
