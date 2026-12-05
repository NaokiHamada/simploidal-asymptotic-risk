Optimal fixed sites on interval graphs with loops
=================================================

In an interval graph, an edge is a loop when its two endpoints refer to
the same global vertex. A polynomial on a loop must take the same
value at both endpoints. Consider the prediction risk of a correctly
specified mean with independent readings of common variance. Evaluate
uniformly within each edge using positive relative edge weights.
Every vertex is incident to at least one edge.

.. prf:theorem:: Saturated optimal interpolation design with loops
   :label: thm-fixed-design-interval-loops

   Every vertex can be represented by one site. There is an optimal
   probability design on these vertices and exactly :math:`d_e-1`
   interior sites on each edge of degree :math:`d_e\ge1`.
   The normalized risk on these sites is minimized by mass
   proportional to the square root of each global cardinal energy.
   The optimum is unique after identifying every degree-one loop
   with its vertex as a sampling location. On a loop of higher
   degree, the global vertex cardinal restricts to the sum of the
   two local endpoint cardinals.

.. prf:proof::

   One value per vertex and :math:`d_e-1` ordered interior values
   per edge determine every local polynomial by interpolation.
   On a loop use the same vertex value twice. Conversely every
   assignment to these site values defines a graph polynomial, so
   the cardinal energies and probability masses follow from the
   square-root allocation in
   :prf:ref:`thm-graph-polynomial-prediction-sites`.

   If interior sites collide with one another or with an endpoint,
   the limiting interpolation operator on the graph space loses
   rank, even when the two endpoint conditions already share a
   value. The positive definite evaluation Gram then forces at
   least one global cardinal energy to diverge. Thus the optimal
   ordered sites among these saturated designs are attained in
   the interior. Let :math:`F` be the risk coefficient there and
   let :math:`s_e(t)` be the trace-criterion sensitivity on edge
   :math:`e`. The mass stationarity condition gives
   :math:`s_e=F` at every supported site. On a loop it gives the
   same equality at both endpoint coordinates. Position
   stationarity adds a double root of :math:`s_e-F` at every
   interior site.

   For an ordinary edge the sensitivity has degree :math:`2d_e`
   with positive leading coefficient. The same is true for a
   loop of degree at least two, because its allowed polynomial
   space contains the degree-:math:`d_e` function
   :math:`t^{d_e-1}(1-t)`. Hence

   .. math::
      F-s_e(t)=a_e t(1-t)\prod_{j=1}^{d_e-1}(t-t_{ej})^2,
      \qquad a_e>0 .

   The factorization holds also for any interior stationary
   saturated pattern with its masses optimized. On a degree-one
   loop the basis row is constant and equals that of its vertex,
   so the sensitivity is identically :math:`F`. The sign on
   every edge certifies global optimality by the first-order
   information criterion. Every other optimum must be supported
   on the same equality locations. After identifying the
   equivalent observations on degree-one loops, this is the
   original set of locations, with unique square-root masses.

Quadratic and cubic loops
-------------------------

On a quadratic loop the midpoint is optimal, even if other edges
are incident at the shared vertex. Reflection preserves the
evaluation norm and fixes the midpoint. Thus the derivative of
the optimized risk in its position is zero there. Minimize
over the other sites with that site fixed at the midpoint.
The resulting saturated design is stationary on every edge.
The sensitivity factorization therefore certifies the midpoint.
The local energies for the vertex and
midpoint at this placement are :math:`1/5` and :math:`8/15`.
For a single loop this gives coefficient
:math:`(\sqrt{1/5}+\sqrt{8/15})^2`. The vertex energy
includes the product of the two endpoint cardinals before
integration. On :math:`[-1,1]` the cross integral of the two
local endpoint cardinals is :math:`-1/30`, so combining both
endpoint values changes the vertex energy from :math:`4/15`
to :math:`1/5`.

On a single cubic loop, write the sites on :math:`[-1,1]` as
:math:`\pm\sqrt u`. Reflection and uniqueness give this symmetric
form. The vertex cardinal is
:math:`(x^2-u)/(1-u)`. Using the cubic interior cardinal energies
from :prf:ref:`prop-regular-cubic-sites`, minimize

.. math::
   \sqrt{\frac{u^2-2u/3+1/5}{(1-u)^2}}
   +2\sqrt{\frac{2(7u+1)}{105u(1-u)^2}} .

The vertex energy decreases up to :math:`u=1/5` and the interior
energy increases from :math:`u=(\sqrt{65}-3)/28`. Since the
two first derivatives have opposite signs between these extrema
and vanish at different points, the optimum lies strictly between
them. Its value is approximately :math:`u=0.184176`.

.. code-block:: console

   python -m tools.risk_research.fixed_design_interval_loops_demo
