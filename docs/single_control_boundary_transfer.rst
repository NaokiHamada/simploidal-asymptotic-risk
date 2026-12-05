Optimal boundary transfer with one proper simplex control
==========================================================

Let :math:`K\ge2` be the number of barycentric coordinates and use
a simplex of polynomial degree :math:`K`. It has one proper control,
with basis proportional to :math:`P(x)=\prod_{i=1}^K x_i`. Fit it from
an interior probability design after an independent estimate of the
boundary controls. Use uniform evaluation :math:`\mu` and common
interior reading variance. We minimize the interior variance coefficient
subject to matching the uniform boundary transfer. This is the analogue
of the transfer condition in :doc:`advanced/finite_design_risk` for a
block with one proper control.

Cubature characterization
-------------------------

.. prf:proposition:: Transfer matching and product moments
   :label: prop-single-control-boundary-cubature

   For a probability design :math:`\xi` with positive proper
   information, set :math:`\nu=P\xi/\int P\,d\xi`.
   The design matches the uniform transfer if and only if
   :math:`\nu` integrates every polynomial of degree at most
   :math:`K` as does :math:`\operatorname{Dirichlet}(2,\ldots,2)`.
   With no mass on the boundary, its interior coefficient is

   .. math::

      F_0(\xi)
      =\frac{\int P^2\,d\mu}{\overline P}\int\frac1P\,d\nu,
      \qquad
      \overline P=\mathbb E_{\operatorname{Dirichlet}(2,\ldots,2)}[P].

   Boundary mass can only increase the coefficient for the same
   :math:`\nu`. In particular every transfer-matching design
   satisfies :math:`F_0\ge(\int P^2\,d\mu)/\overline P^{\,2}`,
   with equality precisely when the design has no boundary mass
   and :math:`\nu` is supported on :math:`P=\overline P`.

.. prf:proof::

   Use the unnormalized proper basis :math:`P`. For any boundary
   Bernstein basis function :math:`b`, matching the transfer means
   equating :math:`\int Pb\,d\xi/\int P^2\,d\xi` with the
   same ratio for :math:`\mu`. The ratio equality also holds for
   :math:`b=P`, so it holds for every polynomial of degree at
   most :math:`K`. Using :math:`b=1` gives equality of the
   normalizing ratios. Dividing by those ratios yields equality
   of degree-:math:`K` moments for the reweighted measures.
   The reweighted uniform law is Dirichlet with all shapes two.
   These steps also give the converse.

   Put :math:`a=\int P\,d\xi` and let :math:`\beta` be the
   boundary mass of :math:`\xi`. The moment condition gives
   :math:`\int P^2\,d\xi=a\overline P` and
   :math:`\int P^{-1}\,d\nu=(1-\beta)/a`. The interior
   coefficient is :math:`\int P^2\,d\mu/\int P^2\,d\xi`.
   This gives the claimed expression when :math:`\beta=0`.
   Jensen's inequality for :math:`1/P` gives the bound and its
   equality condition.

   Conversely, given a matching cubature :math:`\nu` with
   finite inverse product moment, weighting it by :math:`P^{-1}`
   and normalizing produces a boundary-free design with that
   coefficient.

Exact interval and triangle designs
-----------------------------------

.. prf:corollary:: Optimal transfer matching in the first two dimensions
   :label: cor-single-control-boundary-small-simplices

   At degree two on an interval, the optimum is :math:`5/6`, attained
   by the equally weighted pair obtained by permuting the roots of
   :math:`z^2-z+1/5`. At degree three on a triangle, the optimum
   is :math:`7/10`, attained at the six permutations of the roots of
   :math:`z^3-z^2+(2/7)z-1/42` with equal masses. Six sites are
   necessary among symmetric optimum designs on the triangle.

.. prf:proof::

   Both root lists consist of distinct positive numbers summing to one.
   For the cubic, the signs at :math:`0,1/5,2/5,1` alternate.
   The elementary symmetric polynomials of the root sets agree with
   the first moments of the corresponding shape-two Dirichlet law.
   Symmetrizing a polynomial of degree at most two or three expresses
   it in terms of those elementary symmetric polynomials and
   :math:`e_1=1`. At these degrees the nonconstant generators
   :math:`e_2,e_3` occur only linearly after that substitution.
   Thus the orbit measure is an exact cubature. Its product is
   constant at :math:`\overline P`, so it attains the Jensen
   bound and the reweighting leaves its masses unchanged.
   Uniform Dirichlet moments give :math:`5/6` and :math:`7/10`.

   A symmetric optimum on the triangle cannot use the barycenter,
   since its product differs from :math:`\overline P`. A symmetric
   support of fewer than six points would then be a single
   three-permutation orbit. Its coordinates would have a repeated
   entry and would still need the cubic's elementary symmetric
   moments. That cubic has three distinct roots.

A tetrahedron requires varying products
---------------------------------------

For degree four in three dimensions, the shape-two moments include
:math:`e_2^2` as well as :math:`e_2,e_3,e_4`. They are

.. math::

   \mathbb E[e_2]=1/3,\quad
   \mathbb E[e_3]=2/45,\quad
   \mathbb E[e_4]=1/495,\quad
   \mathbb E[e_2^2]=37/330.

In particular, :math:`\operatorname{Var}(e_2)=1/990`.
On the level :math:`P=1/495`, the second elementary symmetric
polynomial is contained in :math:`[5/16,3/8]`. The upper bound
follows from :math:`e_2=(1-\sum_i x_i^2)/2`. For the lower bound,
minimize :math:`e_2` on the compact positive product level.
Lagrange multipliers for the sum and the logarithm of the product
give a common quadratic equation for the coordinates. They have at
most two distinct values. For a two-plus-two split with values
:math:`a,b`, :math:`e_2=1/4+2ab=1/4+2/\sqrt{495}>5/16`.
For a three-plus-one split, write the repeated value as :math:`t`.
The product condition forces :math:`3/20<t<1/3` because
:math:`t^3(1-3t)` is increasing up to :math:`t=1/4` and its value
at :math:`3/20` is below :math:`1/495`. The concave expression
:math:`3t-6t^2` is then greater than :math:`5/16`.

Any variable in this interval with mean :math:`1/3` has variance
at most :math:`(1/3-5/16)(3/8-1/3)=1/1152`, by taking the
expectation of :math:`(e_2-5/16)(3/8-e_2)\ge0`.
This contradicts the needed cubature variance. Thus the Jensen
bound :math:`33/56` cannot be attained.

.. prf:proposition:: Certified design for the quartic tetrahedron
   :label: prop-single-control-tetrahedron-transfer-certificate

   For :math:`K=4`, the optimal transfer-matching interior coefficient
   lies between the exact bounds displayed by the replay, approximately
   :math:`0.657897049` and :math:`0.660862037`. The upper bound
   is achieved by a 46-site design and is less than 0.5 percent above
   the lower bound.

.. prf:proof::

   For the upper bound, use the five permutation orbits of the
   following integer tuples divided by 60.

   .. math::

      (5,18,18,19),\ (6,6,7,41),\ (6,7,7,40),\
      (6,18,18,18),\ (7,7,23,23).

   Their five orbit masses are the solution of the moment equations
   for :math:`1,e_2,e_3,e_4,e_2^2`. The replay solves this system
   over the rationals and verifies positive masses. These are all the
   symmetric moments needed through degree four. Give each site in
   an orbit equal cubature mass and reweight by :math:`P^{-1}`
   to obtain the design.

   For the lower bound, use
   :math:`q=A+B e_2+C e_3+D e_4+E e_2^2` with rational coefficients

   .. math::

      (A,B,C,D,E)=
      (11083.26578,-62479.92295,-42021.24324,-35951.32447,109153.82358).

   The certificate verifies :math:`Pq\le251/250` on the whole
   tetrahedron. Hence
   :math:`\int P^{-1}\,d\nu\ge(250/251)\int q\,d\nu`.
   Every feasible cubature gives the same :math:`\int q\,d\nu`.
   With :math:`\int P^2\,d\mu=1/415800`, substitution gives
   the lower coefficient bound.

   To verify the cap, homogenize :math:`Pq` to degree eight
   using :math:`e_1=1`. Parameterize the tetrahedron by
   :math:`(s,(1-s)t,(1-s)(1-t)u,(1-s)(1-t)(1-u))`.
   The map is onto from the unit cube. For a homogeneous
   monomial with exponents :math:`(i,j,k,\ell)`, its
   degree-eight tensor Bernstein coefficient at
   :math:`(i,j+a,k+b)` is

   .. math::

      \frac{\binom{i}{a}\binom{i+j}{b}}
           {\binom{8}{i}\binom{8}{j+a}\binom{8}{k+b}},
      \qquad 0\le a\le i,\quad 0\le b\le i+j.

   This follows by degree-elevating the factors in :math:`t`
   and :math:`u`. The replay uses these rational coefficients
   and midpoint de Casteljau subdivision to cover the cube with
   386 boxes. Every coefficient on every box is at most
   :math:`251/250`. The nonnegative Bernstein basis sums to one,
   giving the required bound.

.. code-block:: console

   python -m tools.risk_research.single_control_transfer_demo
