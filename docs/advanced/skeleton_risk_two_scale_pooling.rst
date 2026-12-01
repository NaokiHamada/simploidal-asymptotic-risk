Grouped risk on two composition scales
======================================

A sparse family of blocks can add a direction to the group label
even when its limiting share of the factors is zero. Use the
notation and the finite supports from
:doc:`skeleton_risk_rare_type_lattice`. Every support contains zero.

Split the block types into a first family with total count
:math:`k` and a second family with total count :math:`m`. Let
:math:`\alpha,\beta` be their respective within-family proportions,
converging to strictly positive weights :math:`a,b`. Suppose
:math:`k,m\to\infty` and :math:`m/k\to0`. The first family's
supports span a space of rank :math:`r`, with :math:`0<r<d`,
and together the two families have rank :math:`d`.

Take coordinates in the full support lattice in which the
first family has vanishing last :math:`d-r` coordinates. This
is possible because the intersection of the full lattice with
the first family's real span is a saturated sublattice. Write
:math:`(u,v)` for the corresponding dual tilt coordinates, and
let :math:`A_\alpha(u)=\sum_{i}\alpha_iH_i(u,0)` and
:math:`B_\beta(u,v)=\sum_j\beta_jH_j(u,v)`, with the sums over
the first and second family, respectively.

.. prf:theorem:: Allocation with two fluctuation scales
   :label: thm-risk-two-scale-pooling

   Let :math:`(u_{k,m},v_{k,m})` be the unique minimizing tilt
   for :math:`kA_\alpha+mB_\beta`. It converges to :math:`(u_*,v_*)`,
   where :math:`u_*` minimizes :math:`A_a` and :math:`v_*`
   minimizes :math:`B_b(u_*,\cdot)`.

   At the limiting tilt let :math:`P_F,P_G` be the average
   covariances of the first :math:`r` coordinates of the first
   family's tilted laws, weighted by :math:`a`. Let
   :math:`Q_F,Q_G` be the average covariances of the last
   :math:`d-r` coordinates of the second family's laws, weighted
   by :math:`b`. With
   :math:`C(X,Y)=2^j\sqrt{\det X\det Y}/\det(X+Y)` for
   :math:`j\times j` positive definite matrices, the optimal
   normalized risk is

   .. math::

      \exp\left(kA_\alpha(u_{k,m})
                +mB_\beta(u_{k,m},v_{k,m})\right)
      C(P_F,P_G)C(Q_F,Q_G)(1+o(1)).

   In the optimal allocation, center the group label by the
   common tilted mean. Scale the first :math:`r` coordinates by
   :math:`1/\sqrt k` and the remaining ones by :math:`1/\sqrt m`.
   The two coordinate blocks converge jointly to independent
   centered normals, with covariances
   :math:`2(P_F^{-1}+P_G^{-1})^{-1}` and
   :math:`2(Q_F^{-1}+Q_G^{-1})^{-1}`, respectively.

.. prf:proof::

   The width bound from the vector-pooling proof gives coercivity
   and strict convexity of the full objective. The first-family
   objective is coercive in :math:`u` uniformly near :math:`a`.
   Each term of the second-family objective is bounded below
   globally by a fixed constant, since one may use the same shape
   in both exponential sums. Comparing the minimum with its value
   at :math:`(u_*,0)` and using :math:`m/k\to0` confines
   :math:`u_{k,m}` to a bounded set and gives
   :math:`u_{k,m}\to u_*`. On bounded :math:`u` sets,
   the projected rare support widths give uniform coercivity
   in :math:`v`. Minimizing the second-family objective at each
   :math:`u_{k,m}`, and passing to the limit using strict
   convexity in :math:`v`, gives :math:`v_{k,m}\to v_*`.
   The two full tilted laws have equal means by stationarity.

   After the stated scaling the tilted covariance converges to
   :math:`\operatorname{diag}(P_F,Q_F)` or
   :math:`\operatorname{diag}(P_G,Q_G)`. Indeed the second family
   contributes :math:`O(m/k)` to the first covariance block and
   :math:`O(\sqrt{m/k})` to the off-diagonal block. Each limiting
   block is positive definite by the corresponding span condition.

   For the local limit, Fourier inversion in the full lattice
   gives a uniform bound away from the origin as follows. The
   first family's modulus-one set consists of finitely many
   points in the first coordinate torus, with arbitrary last
   coordinates. Off fixed neighborhoods of these fibers the
   first-family factors give exponential decay in :math:`k`.
   Inside those neighborhoods their modulus product is bounded
   by :math:`e^{-ck\|t'-t'_0\|^2}` in the first coordinates,
   where :math:`t'_0` is the corresponding peak. The only
   simultaneous modulus-one point of all types on the full torus
   is the origin, since their supports generate the full lattice.
   In the fiber neighborhoods off a fixed origin neighborhood,
   shrinking the neighborhoods if necessary, the second-family
   factors give an additional exponential bound in :math:`m`.
   Its integral, using the first-family bound, is
   :math:`o(k^{-r/2}m^{-(d-r)/2})`.

   In the origin neighborhood, the identity
   :math:`1-|\phi(t)|^2=\mathbb E[1-\cos(t\cdot(X-X'))]`
   for independent copies :math:`X,X'`, together with bounded
   support, bounds the modulus by an exponential in minus the
   variance quadratic form. The second-family covariance
   bounds this form below by
   :math:`c'\|t''\|^2-C'\|t'\|^2`: this follows by applying
   the Cauchy--Schwarz inequality to the two coordinate
   contributions to each variance and summing over the
   second-family types. The first-family term absorbs the
   negative term because :math:`m/k\to0`. Consequently the
   joint product is bounded by
   :math:`e^{-c''(k\|t'\|^2+m\|t''\|^2)}` locally.
   Expanding the centered characteristic functions yields the
   limiting Gaussian transform at the two scales. The combined
   cubic remainders converge to zero since the first family
   depends only on :math:`t'` and the second contains
   :math:`m` bounded-support variables. Dominated Fourier
   inversion now gives the uniform local limit at the lattice
   cell volume :math:`k^{-r/2}m^{-(d-r)/2}`.

   The Riemann sum and Chebyshev tail argument from the
   vector-pooling theorem applies in the two rescaled
   coordinates. The limiting Gaussian overlaps multiply
   across blocks. Squaring the overlap gives the two factors
   in the risk and normalizing it gives the stated allocation
   law.

As an example, label a quadratic segment's active dimensions by
:math:`(0,0),(2,0)`, and a cubic triangle's by
:math:`(0,0),(0,1),(1,2)`. The segment labels generate the even
first coordinates. The triangle labels, together with the
segment labels, generate all of :math:`\mathbb Z^2`. For
:math:`k` segments and :math:`m=o(k)` triangles with
:math:`m\to\infty`, the first coordinate fluctuates on the scale
:math:`\sqrt k` and the second on the scale :math:`\sqrt m`.
At the limiting tilt the segment's two laws are equal, so its
affinity factor is one. The remaining factor uses the triangle's
tilted projected variances at the same first-coordinate tilt.
