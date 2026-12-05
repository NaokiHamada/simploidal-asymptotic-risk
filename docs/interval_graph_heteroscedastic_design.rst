Optimal graph sites with varying observation costs and variances
================================================================

Use the interval graph and the evaluation Gram :math:`G\succ0`
from :prf:ref:`thm-graph-polynomial-prediction-sites`.
The mean is correctly specified and observations are independent.
At a candidate location :math:`x`, let :math:`a(x)>0` be the
product of the variance and the cost of one observation.
A fraction :math:`q` of the total budget at :math:`x` contributes
:math:`q f(x)f(x)^\top/a(x)` to the information matrix per unit
budget, where :math:`f` is the global basis vector.
Use a common value of :math:`a` at every shared vertex.

.. prf:theorem:: Saturated sites under polynomial observation costs and variances
   :label: thm-interval-graph-heteroscedastic-design

   On each degree-:math:`d_e` edge, suppose the product
   :math:`a_e(t)` is a strictly positive polynomial of degree at most
   :math:`2d_e-1` on the closed interval.
   There is a unique optimal probability design in budget fractions.
   Its support consists of every vertex and exactly :math:`d_e-1`
   interior sites on edge :math:`e`.

   For any such sites, let :math:`E_j` be the squared evaluation norm
   of the global cardinal function at site :math:`j`. Optimize the
   positions by minimizing

   .. math::
      L=\sum_j\sqrt{a_j E_j},\qquad a_j=a(x_j).

   The optimal budget fractions are :math:`\sqrt{a_j E_j}/L`
   and the optimal prediction risk coefficient is :math:`L^2`.

.. prf:proof::

   The number of sites equals the dimension of the graph polynomial
   space. Interpolation is invertible since a polynomial on each edge
   is determined by its prescribed endpoint and interior values.
   In site-value coordinates the information is diagonal with entries
   :math:`q_j/a_j` and the diagonal of :math:`G` is
   :math:`(E_j)_j`. Minimizing :math:`\sum_j a_j E_j/q_j`
   gives the square-root allocation and :math:`L^2`.

   The minimum over interior positions is attained away from site
   collisions. If sites collide, the evaluation norm of at least one
   cardinal diverges as the interpolation matrix becomes singular.
   Each :math:`a_j` is bounded below by a positive constant.
   At the optimum fix the basis in its site-value coordinates and
   write :math:`I` for the information matrix. Define

   .. math::
      B_e(t)=f_e(t)^\top I^{-1}GI^{-1} f_e(t)-L^2a_e(t).

   Differentiating the trace risk with respect to the budget
   fractions gives :math:`B_e=0` at every support point. An interior
   site's location derivative of the trace risk, with its fraction
   fixed, is :math:`-q_j B_e'(t_j)/a_e(t_j)`.
   It vanishes by stationarity of the optimized risk because the
   mass gradient along the probability simplex is zero.
   Thus :math:`B_e` has both endpoints as roots and each interior
   site as a double root. Its degree is :math:`2d_e` and its
   leading coefficient is positive. The leading vector of
   :math:`f_e(t)` is nonzero, since the restriction of the space
   to edge :math:`e` contains every polynomial of degree at most
   :math:`d_e`. The polynomial :math:`a_e` does not contribute
   to that coefficient. Consequently

   .. math::
      B_e(t)=b_e t(t-1)\prod_{j=1}^{d_e-1}(t-t_{ej})^2,
      \qquad b_e>0 .

   The trace criterion is convex in the information matrix.
   The nonpositive sign of :math:`B_e` on every edge is its
   first-order optimality condition over all probability designs.
   Every optimum must be supported on the roots because any
   mass off them gives a strictly positive directional derivative
   from this optimum. Within that support the square-root allocation
   is unique.

The same support and uniqueness conclusion holds if each
:math:`a_e\in C^{2d_e}([0,1])` is positive and has
:math:`a_e^{(2d_e)}\le0`. The optimization and stationarity
argument is unchanged. Now :math:`B_e^{(2d_e)}>0` because the
polynomial sensitivity numerator has positive leading
coefficient. For a nonsupport point :math:`t`, subtract a
multiple of :math:`H(t)=t(t-1)\prod_j(t-t_{ej})^2` from
:math:`B_e` so that the difference vanishes at :math:`t`.
Counting multiplicities, repeated Rolle's theorem gives a point
:math:`\xi\in(0,1)` at which the :math:`2d_e`-th derivative
of the difference vanishes. The multiple is therefore
:math:`B_e^{(2d_e)}(\xi)/(2d_e)!>0`. This gives strict
negativity away from the saturated sites.

At degree :math:`2d_e` for the polynomial :math:`a_e`, the same
argument gives a certificate for any stationary saturated design
when the leading coefficient of :math:`B_e` is nonnegative
for every edge. A zero coefficient forces :math:`B_e\equiv0`
on that edge. A negative coefficient makes the stationary design
suboptimal, since unsampled interior locations on that edge
have positive :math:`B_e`.

An affine interval at the degree boundary
-----------------------------------------

On :math:`[-1,1]`, fit an affine mean and evaluate uniformly.
Let :math:`a(x)=\varepsilon+x^2` for :math:`\varepsilon>0`.
For :math:`0<\varepsilon<3`, the equal-budget two-site design at

.. math::
   x=\pm (\varepsilon/3)^{1/4}

is optimal. Another optimal design uses both endpoints and zero,
with budget fraction

.. math::
   q_0=\frac{\sqrt{3\varepsilon}-\varepsilon}
              {1+\sqrt{3\varepsilon}}

at zero and splits the remainder equally between the endpoints.
Any design supported solely at the two endpoints has higher risk.
For :math:`\varepsilon\ge3`, equal allocation to the two endpoints
is optimal.

To derive the result, symmetrize the design using convexity. Its
information matrix in basis :math:`(1,x)` is diagonal with
entries :math:`I_0,I_1` and satisfies
:math:`\varepsilon I_0+I_1=1`.
The possible slope information is
:math:`0\le I_1\le 1/(1+\varepsilon)`.
The trace risk as a function of :math:`I_1` is

.. math::
   \frac{\varepsilon}{1-I_1}+\frac{1}{3 I_1}.

Its unrestricted minimum is at
:math:`I_1=(1+\sqrt{3\varepsilon})^{-1}`.
This value is attainable in the interior exactly when
:math:`\varepsilon<3`. Matching this information with either
support gives the formulas above.

.. code-block:: console

   python -m tools.risk_research.interval_graph_heteroscedastic_design_demo

The replay also checks two joined quadratics with different observation
costs and variances on the two edges. It includes the polynomial case
and an edge with :math:`a_e(t)=2-\sin(\pi t)`, whose fourth
derivative is nonpositive.
