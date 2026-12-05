Fixed and uniform sites for a fifth-degree triangle
=====================================================

Consider the fifth-degree Bézier triangle with its boundary controls
known exactly. Use the standard triangle
:math:`T=\{(x,y):x,y\ge0,\ x+y\le1\}` and the uniform prediction
evaluation law. The proper regression space is
:math:`P\,\mathbb P_2(T)` where :math:`P=xy(1-x-y)`. The
conditional prediction risk :math:`R` is for independent readings
of common positive variance, including the readings at fixed sites.

.. prf:theorem:: Finite mean risk from four fixed and four uniform sites
   :label: thm-fifth-degree-hybrid-triangle

   Take one reading at each of the four fixed sites

   .. math::
      (a\pm s,b\pm s),\qquad a=\tfrac14,\quad b=\tfrac13,
      \quad s=\tfrac1{12},

   using both choices of each sign. With four further independent
   uniform sites on :math:`T`, the risk tail satisfies
   :math:`\mathbb P(R>z)\asymp z^{-7/6}` as
   :math:`z\to\infty`. The moment
   :math:`\mathbb E[R^p]` is finite exactly for
   :math:`0<p<7/6` among positive moment orders.
   In particular, the mean is finite.
   With two or three further uniform sites the mean is infinite.
   Fewer than two further sites give an underdetermined fit.

.. prf:proof::

   **Residual space after the fixed rows.**
   The four fixed rows have rank four. On the corners of the
   rectangle, the restrictions of :math:`1,x,y,xy` form an
   invertible evaluation matrix. Multiplication by :math:`P`
   only rescales the rows there. Set

   .. math::
      h_1=(x-a)^2-s^2,\qquad h_2=(y-b)^2-s^2.

   The polynomials in :math:`\mathbb P_2` that vanish at the
   fixed sites are exactly the span of :math:`h_1,h_2`.
   In the basis obtained by appending them to :math:`1,x,y,xy`
   and multiplying by :math:`P`, the design matrix has blocks

   .. math::
      X=\begin{pmatrix}A&0\\ C&D\end{pmatrix},\qquad
      D_i=P(X_i)(h_1(X_i),h_2(X_i)).

   Here :math:`A` is fixed and invertible. Row elimination by
   :math:`CA^{-1}` is bounded with bounded inverse, uniformly in
   the random coordinates for any fixed number of rows. Thus the
   smallest Gram eigenvalue is comparable to
   :math:`\min(1,\lambda_{\min}(D^\top D))`.
   The evaluation Gram is fixed positive definite. Hence the risk
   is comparable to :math:`1+\lambda_{\min}(D^\top D)^{-1}`
   on full-rank designs. The random block has full rank almost
   surely as soon as it has two rows because the determinant of
   two evaluations of the independent residual functions is a
   nonzero polynomial.

   **Negative moments away from corners.**
   Write :math:`h=\alpha h_1+\beta h_2` with
   :math:`\alpha^2+\beta^2=1`. We bound the integral of
   :math:`|Ph|^{-\eta}` for :math:`\eta=5/6` using
   local neighborhoods on the product of the parameter circle
   and the triangle. Interior simple
   zeros admit a uniformly regular coordinate given by
   :math:`h`. At an interior singular zero both coefficients
   are nonzero, the point is :math:`(a,b)`, and
   :math:`\alpha+\beta=0`. Near such a parameter, scaling and
   linearly recombining the two centered coordinates puts
   :math:`h` in the form :math:`uv-c` with Jacobian bounded
   above and below. At fixed :math:`u\ne0`, integration of
   :math:`|uv-c|^{-\eta}` in a bounded :math:`v` interval
   is at most :math:`C|u|^{-\eta}` uniformly in :math:`c`.
   This is integrable for :math:`\eta<1`.

   On the interior of an edge, :math:`P` is comparable to the
   inward coordinate :math:`z`. At a transverse zero of
   :math:`h`, the coordinates :math:`(z,h)` give a bounded
   integral. At a tangency the gradient of :math:`h` is
   nonzero because there are no singular zeros on the boundary.
   The restriction of :math:`h` to the edge cannot vanish
   identically. Otherwise the edge equation would be a factor,
   and the remaining linear factor would have to vanish at
   all four interior fixed sites. The tangency is therefore
   quadratic. The implicit function theorem locally gives
   :math:`|h|\asymp|z-\phi(w)|` with :math:`|\phi''|`
   bounded below for the tangential coordinate :math:`w`,
   uniformly in nearby parameters. For :math:`\eta>1/2`,
   integrating :math:`|z(z-\phi)|^{-\eta}` in :math:`z\ge0`
   gives at most :math:`C|\phi|^{1-2\eta}` for
   :math:`\phi\ne0`, by rescaling by :math:`|\phi|`.
   In a neighborhood of the tangency, write
   :math:`\theta` for the parameter angle and
   :math:`\theta_0` for its tangent direction.
   There is a smooth stationary point :math:`w_\theta`
   for :math:`\phi`, with
   :math:`|\phi(w_\theta)|\asymp|\theta-\theta_0|`.
   Indeed the angular derivative of :math:`h` at the zero
   is nonzero, since :math:`(h_1,h_2)` has no common
   boundary zero. A smooth change of tangential coordinate
   writes :math:`\phi(w)=\phi(w_\theta)\pm u^2`, by
   factoring the square at the nondegenerate stationary point.
   Rescaling :math:`u` by
   :math:`\sqrt{|\phi(w_\theta)|}` bounds the integral
   of :math:`|\phi|^{-(2\eta-1)}` by
   :math:`C|\theta-\theta_0|^{-(2\eta-3/2)}`.
   The exponent of :math:`|\phi|` lies between
   :math:`1/2` and one, so the rescaled integral is
   finite at infinity and at any simple zeros.
   A finite subcover away from fixed corner neighborhoods
   gives a bound :math:`J(h)` on the integral there,
   consisting of a constant and finitely many terms of order
   :math:`|\theta-\theta_0|^{-1/6}`.

   **Negative moments near a corner.**
   At each corner :math:`v`, the only parameter directions
   giving :math:`h(v)=0` are proportional to
   :math:`(h_2(v),-h_1(v))`. For these directions both
   derivatives along inward edges are nonzero. Using this
   unnormalized direction, the pairs of derivatives at
   :math:`(0,0),(1,0),(0,1)` are, respectively,

   .. math::
      (-5/96,1/27),\qquad(-5/32,185/864),\qquad
      (2/27,-125/864).

   In nearby parameters both derivatives stay bounded away from
   zero in a fixed corner neighborhood. Use inward coordinates
   :math:`x',y'\ge0`, where :math:`P\asymp x'y'`, and
   set :math:`\delta=|h(v)|`. On shells with
   :math:`r/2\le\max(x',y')\le r`, scale the coordinates
   by :math:`r` and divide :math:`h` by :math:`r`.
   On the part with :math:`x'/r\ge1/2`, integrate in
   :math:`x'/r` using :math:`\partial_{x'}h` bounded away
   from zero, then integrate :math:`(y'/r)^{-\eta}`.
   The other part exchanges the roles. Each shell integral
   is at most :math:`C r^{-1/2}` for :math:`\eta=5/6`.
   For the sublevel probability at threshold :math:`t`, the
   shells outside radius :math:`t^{1/3}` sum to
   :math:`O(t^{5/6}t^{-1/6})` by Markov's inequality.
   The remaining area is :math:`O(t^{2/3})`. This bound
   holds uniformly in the corner value.
   For :math:`r\le c\delta` with a small fixed :math:`c`,
   one instead has :math:`|h|\ge\delta/2`. Integrating
   the product there and summing the shells with
   :math:`r\ge c\delta` for :math:`\eta=5/6` gives
   :math:`C\delta^{-1/2}`.
   Parameters whose corner value is bounded away from zero
   have a bounded integral locally. Thus the conditional
   sublevel probability on a corner neighborhood is at most

   .. math::
      C\min(t^{2/3},t^{5/6}|h(v)|^{-1/2}).

   **Random anchor and smallest Gram eigenvalue.**
   For any one random row, choose a unit vector orthogonal to
   that row and denote the corresponding pencil polynomial by
   :math:`h`. For each corner, :math:`|h(v)|\le t` forces its
   coefficient direction within :math:`O(t)` of one of the
   two corner directions. The polynomial for that direction
   must then have absolute value :math:`O(t)` at the random
   anchor, since :math:`h` vanishes there. Its zero set has
   no singular points: the three values of
   :math:`\alpha+\beta` in the unnormalized corner directions
   are :math:`7/144,-65/144,55/144`.
   Compactness and the local submersion bound give
   :math:`\mathbb P(|h(v)|\le t)\le C t`. The same direction
   argument at an edge-tangent angle :math:`\theta_0` gives
   :math:`\mathbb P(|\theta-\theta_0|\le t)\le C_\kappa t^\kappa`
   for any :math:`0<\kappa<1`. Here the fixed polynomial
   at :math:`\theta_0` may have an interior crossing.
   The simple-zero and :math:`uv-c` bounds above applied
   to :math:`|h|^{-\kappa}` without the factor
   :math:`P^{-\kappa}` cover that case and all boundary
   zeros. Taking :math:`\kappa>1/2` shows
   :math:`\mathbb E[J(h)^3]<\infty`.

   Choose a row :math:`D_i` of maximum Euclidean norm.
   By Cauchy–Binet,

   .. math::
      \sum_{i<j}\det(D_i,D_j)^2
      =\lambda_{\min}(D^\top D)\lambda_{\max}(D^\top D).

   The largest eigenvalue is at most :math:`4\|D_i\|^2`
   with four rows. Hence
   :math:`\lambda_{\min}(D^\top D)\le t^2` implies that
   each of the three remaining row projections onto the unit
   normal of this row is at most :math:`2t` in absolute
   value. Take a union bound over the four possible anchors.
   For a fixed anchor, conditional independence bounds the
   probability by the cube of a conditional sublevel
   probability evaluated at :math:`2t`. Split that
   probability into the region away from corners and the
   three corner neighborhoods. The cube of this sum is
   bounded by a constant times the sum of the cubes.
   The contribution away from corners is
   :math:`O(t^{5/2})` by :math:`\mathbb E[J(h)^3]<\infty`.
   For one corner set :math:`\delta=|h(v)|`.
   Its contribution when :math:`\delta\le t^{1/3}`
   is :math:`O(t^{7/3})`. When
   :math:`\delta>t^{1/3}` it is bounded by
   :math:`C t^{5/2}\mathbb E[\delta^{-3/2};\delta>t^{1/3}]`.
   The bound :math:`\mathbb P(\delta\le r)\le Cr`
   makes the truncated expectation :math:`O(t^{-1/6})`.
   This contribution is also :math:`O(t^{7/3})`, giving
   :math:`\mathbb P(R>z)=O(z^{-7/6})`.

   **Corner configurations giving the sharp lower bound.**
   Fix a normalized direction :math:`h_v` that vanishes at
   one corner. Its zero set passes through a fixed site with
   nonzero gradient and thus has a regular interior arc.
   Choose a subarc away from the four common zeros of
   :math:`h_1,h_2`. The first random row falls within
   distance :math:`r` of this subarc in a fixed neighborhood
   with probability at least :math:`c r`.
   Its normal polynomial then lies within :math:`O(r)`
   in coefficient direction of :math:`h_v` up to sign.
   Require the other three random rows to fall within
   distance :math:`r` of the corner, an independent event
   with probability at least :math:`c' r^6`.
   There :math:`P=O(r^2)` and :math:`h=O(r)`.
   Evaluating the Gram quadratic form in that normal gives
   :math:`\lambda_{\min}(D^\top D)\le C r^6`.
   Therefore :math:`\mathbb P(R\ge c''r^{-6})\ge c'''r^7`,
   which implies divergence for :math:`p\ge7/6`.

   **Divergence with fewer uniform rows.**
   On an interior ball of positive probability, the normal
   selected by the first random row has a simple zero at that
   row, uniformly over a smaller ball. For example take the
   first row near :math:`(a,b+s/2)`. There is an interior
   segment of its zero set with a tube of measure at least
   :math:`c t` on which :math:`|Ph|\le t`, uniformly in
   the anchor. Requiring each of the remaining :math:`q`
   uniform rows to fall in that tube has probability at least
   :math:`c' t^q` by independence. On that event the smallest
   eigenvalue is at most :math:`q t^2`, by evaluating the
   Gram quadratic form in the anchor normal. This gives an
   infinite mean for :math:`q=1,2`, including logarithmic
   divergence at :math:`q=2`.

:prf:ref:`thm-fifth-degree-eight-uniform-sites` also gives finite mean
with eight uniform sites. The four fixed points used here exclude
repeated lines from the residual quadratic family and give a sharp
moment threshold for the hybrid design.
The random sites still cover the triangle under the uniform law.

Risk tails for other uniform counts and perturbed fixed sites
--------------------------------------------------------------

.. prf:theorem:: Sharp hybrid tails for every full-rank sample count
   :label: thm-fifth-degree-hybrid-all-counts

   Place the four fixed sites in sufficiently small neighborhoods of the
   four rectangle sites in :prf:ref:`thm-fifth-degree-hybrid-triangle`,
   one in each neighborhood. For :math:`m\ge2` further uniform sites,

   .. math::
      \mathbb P(R>z)\asymp
      \begin{cases}
         z^{-1/2}(\log z)^2,&m=2,\\
         z^{-(2m-1)/6},&m\ge3
      \end{cases}
      \qquad (z\to\infty).

   The neighborhoods can be chosen so that the comparison is uniform
   over the fixed sites, for each fixed :math:`m`.

.. prf:proof::

   First consider the exact rectangle. Write :math:`q=m-1` and
   take the maximum-norm random row as an anchor. The determinant
   bound from :prf:ref:`thm-fifth-degree-hybrid-triangle` gives a union
   bound over :math:`m` possible anchors and requires the other
   :math:`q` projections to be at most :math:`\sqrt m t` when
   the smallest eigenvalue is at most :math:`t^2`.

   **At least three uniform sites.**
   Use the local negative-moment bounds from the preceding proof
   with :math:`\eta=7/8`. At a corner with
   :math:`\delta=|h(v)|`, the inverse-moment bound is
   :math:`C\delta^{-5/8}`. The dyadic shell argument gives
   the same uniform sublevel bound :math:`Ct^{2/3}`, since the
   contribution outside radius :math:`t^{1/3}` is at most
   :math:`C t^{7/8}(t^{1/3})^{-5/8}`.
   On raising to the :math:`q`th power and averaging the anchor,
   the split at :math:`\delta=t^{1/3}`, with
   :math:`\mathbb P(\delta\le u)\le Cu`, gives order
   :math:`t^{(2q+1)/3}`. Here :math:`5q/8>1` for all
   :math:`q\ge2`, so the truncated inverse moment has order
   at most :math:`(t^{1/3})^{1-5q/8}`.

   At an edge tangency, the inverse-moment bound at angle distance
   :math:`\delta_\theta` from the tangency is
   :math:`C\delta_\theta^{-1/4}`. We also need a uniform
   sublevel bound. At fixed tangential coordinate :math:`w`,
   the length of :math:`|z(z-\phi(w))|\le t` for :math:`z\ge0`
   is at most :math:`C\min(\sqrt t,t/|\phi(w)|)`. This follows
   by separating the cases :math:`|\phi(w)|\le C'\sqrt t`
   and :math:`|\phi(w)|>C'\sqrt t`. The latter confines
   :math:`z` to disjoint intervals near the roots with length
   :math:`O(t/|\phi(w)|)`. The quadratic tangency gives
   length :math:`O(\sqrt u)` for the tangential sublevel
   :math:`|\phi(w)|\le u`. Integrating the length bound
   in :math:`w` with cutoff :math:`\sqrt t` yields
   :math:`Ct^{3/4}` uniformly in the anchor angle.

   The anchor-angle bound is
   :math:`\mathbb P(\delta_\theta\le u)\le C u^{4/5}`,
   by the simple-zero and crossing estimates for the tangent
   direction. Splitting the conditional sublevel bounds at
   :math:`\delta_\theta=t^{1/2}` and raising to the
   :math:`q`th power gives an expected contribution of order
   at most :math:`t^{\min(7q/8,\,3q/4+2/5)}`.
   Equality of the two powers would require :math:`q/4=4/5`,
   impossible for integer :math:`q`. Both powers exceed
   :math:`(2q+1)/3` for :math:`q\ge2`.
   Interior and transverse edge regions give order
   :math:`t^{7q/8}`, also smaller. Combining the contributions
   proves the upper bound from the corners. The lower-bound
   construction near a corner uses one anchor within distance
   :math:`r` of an interior arc, then all :math:`q` other rows
   within radius :math:`r` of the corner. Its probability is
   at least :math:`c r^{2q+1}`, with Gram eigenvalue of order
   at most :math:`r^6`. This proves the tail for :math:`m\ge3`.

   **Exactly two uniform sites.**
   The direction of a random anchor has probability at most
   :math:`C s\log(e/s)` in any angular interval of length
   :math:`s\le1`. For concentration near an angle, take the
   sublevel of its fixed pencil polynomial as in the preceding
   proof. Uniformly in that polynomial, a regular chart gives
   order :math:`s` and a crossing chart uses
   :math:`|uv-c|\le Cs`. At fixed :math:`u` the latter
   has length at most :math:`C\min(1,s/|u|)`, which integrates
   to :math:`O(s\log(e/s))`. In an angular neighborhood of a
   corner direction the bound improves to :math:`Cs`, since
   all its zeros are simple throughout that neighborhood.
   A bound below by :math:`cs` holds for intervals there as
   well, by taking the anchor in a small interior chart at a
   regular zero away from the common zeros of :math:`h_1,h_2`.
   In that chart the angle of the anchor normal is a smooth
   coordinate with derivative bounded away from zero.

   Conditional on the second row at :math:`X`, the small
   projection event restricts the anchor angle to within
   :math:`C t/[P(X)\|(h_1,h_2)(X)\|]` of the direction
   that vanishes at :math:`X`, up to sign. Near a corner that
   direction stays in the regular angular neighborhood and
   the norm is bounded below. Using both angular bounds,
   integration of :math:`\min(1,t/(x'y'))` in the corner
   gives order :math:`t(\log(1/t))^2`. Along the other edge
   regions the norm is still bounded below and :math:`P`
   is comparable to the inward coordinate :math:`z'`.
   Integrating the global angular bound for
   :math:`s=\min(1,Ct/z')` gives at most the same order.
   In the interior, the norm is bounded below away from the
   four common zeros. Near each common zero the norm is
   comparable to its distance, since the Jacobian is
   invertible. Radial integration of the same angular bound
   there gives :math:`O(t\log(1/t))`.
   The maximal-anchor upper bound and the corner lower bound
   for a fixed anchor prove the result. For the lower bound,
   the chosen anchor is annihilated by its normal, so the
   second projection being at most :math:`t` suffices for a
   Gram eigenvalue at most :math:`t^2`.

   **Perturbing the fixed sites.**
   Keep the invertible four-column evaluation matrix of
   :math:`1,x,y,xy` at the four fixed locations. Subtract
   from each of :math:`h_1,h_2` its interpolant in that
   four-dimensional span at the perturbed sites. These two
   updated polynomials span the new residual pencil and their
   coefficients depend smoothly on the sites. The common
   zeros retain their nonsingular Jacobians. The other
   estimates persist uniformly on small closed neighborhoods
   of the four sites. In detail, the only possible singular
   zeros lie near the original interior crossings by
   compactness. The Hessian stays indefinite and invertible
   there. Centering at its smoothly varying critical point
   and diagonalizing gives the uniform :math:`uv-c` charts.
   Corner directions remain regular on the whole triangle and
   retain their two nonzero inward derivatives. Edge zeros
   outside the tangency charts remain transverse. Within
   those charts the quadratic tangential derivative and the
   angle derivative of the stationary value remain bounded
   away from zero, so the same sublevel and angular bounds
   hold with nearby tangent directions. A regular interior
   arc for each corner direction also persists and can be
   kept away from the common zeros. These facts preserve both
   the upper estimates and the positive lower-bound constants.

The uniformity also applies when the four sites are drawn uniformly
and independently on their respective neighborhoods. Equivalently,
for eight independent uniform sites on the triangle, the same
risk tail holds conditional on the event that the first four fall
in the four specified neighborhoods. The last four are independent
uniform sites on the whole triangle under this conditioning.

.. code-block:: console

   python -m tools.risk_research.fifth_degree_hybrid_counts_demo

Five fixed sites on an interior circle
---------------------------------------

.. prf:proposition:: Risk tail with five fixed sites on an interior circle
   :label: prop-fifth-degree-five-fixed-circle

   In the same model, take one reading at each of five distinct points
   on a circle strictly inside the triangle. With :math:`m\ge1`
   further independent uniform sites the risk tail satisfies

   .. math::
      \mathbb P(R>z)\asymp z^{-m/2}(\log z)^m
      \qquad(z\to\infty).

   In particular, five fixed and three uniform sites have finite
   moments exactly for :math:`0<p<3/2` among positive orders.

.. prf:proof::

   The restriction of a quadratic to a circle is a trigonometric
   polynomial of order at most two. Multiplication by
   :math:`e^{2i\theta}` gives a polynomial of degree at most
   four in :math:`e^{i\theta}`. Five zeros force this polynomial
   to vanish on the circle. For a quadratic this makes it a
   multiple of the circle equation :math:`h`, as seen by
   comparing the constant, first, and second harmonics in
   centered circle coordinates. The residual space after the
   five fixed rows is therefore the span of :math:`Ph`.
   The same bounded row elimination as in
   :prf:ref:`thm-fifth-degree-hybrid-triangle` compares the risk
   to :math:`1+(\sum_{i=1}^m |P(X_i)h(X_i)|^2)^{-1}`.

   On a neighborhood of the triangle boundary, the circle
   equation is bounded in absolute value above and away from
   zero. Near a vertex, :math:`P` is comparable to the product
   of two inward coordinates, so the area where
   :math:`|Ph|\le t` is of order :math:`t\log(1/t)`.
   The remaining edge neighborhoods give :math:`O(t)`.
   On the interior compact region, :math:`P` is bounded below
   and the circle equation has a simple zero in the radial
   coordinate, giving another :math:`O(t)`. Thus the one-row
   probability is of order :math:`t\log(1/t)`.
   Requiring all :math:`m` absolute values to be below
   :math:`t/\sqrt m` implies the sum of squares is at most
   :math:`t^2`, which in turn implies all are at most :math:`t`.
   Independence and the risk comparison give the tail.

.. code-block:: console

   python -m tools.risk_research.fifth_degree_hybrid_triangle_demo
