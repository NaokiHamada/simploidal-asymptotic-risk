Coefficient density of a conic through five uniform sites
=========================================================

In the degree-five triangle with exact boundary controls, five
anchor rows determine a quadratic direction
in :prf:ref:`prop-finite-design-quadratic-proper-anchor-improvement`.
Multiplication by :math:`xy(1-x-y)` rescales each interior row,
so the conic is determined by the ordinary quadratic evaluations.
This chapter gives the density of its coefficients in a
completed-square chart.

.. prf:theorem:: Local density of the random anchor conic
   :label: thm-fifth-degree-conic-anchor-density

   Draw five independent uniform points
   :math:`(x_i,y_i)` in the standard triangle. Normalize their
   vanishing conic to have :math:`x^2` coefficient one and write

   .. math::
      h(x,y)=(x+u y+v)^2+g_2 y^2+g_1 y+g_0.

   The coefficient vector :math:`(u,v,g_2,g_1,g_0)` has a
   density. On bounded coefficient boxes it is bounded above by

   .. math::
      C J(g)^3,\qquad J(g)=\int_0^1|g_2 y^2+g_1 y+g_0|^{-1/2}\,dy.

   In particular, the density is locally in :math:`L^p` for
   every :math:`1\le p<2`. It fails to be locally in :math:`L^2`
   near the square of an interior vertical line.

.. prf:proof::

   **A change of variables.**
   The five rows have rank five almost surely, and the
   :math:`x^2` cofactor is nonzero almost surely. Indeed the
   five monomials after omitting :math:`x^2` are independent
   on the triangle, so their evaluation determinant is a
   nonzero polynomial in the five sites.
   For each chosen sign vector, the change of variables is

   .. math::
      x_i=-u y_i-v+s_i,qquad
      s_i=\pm\sqrt{-g(y_i)},\qquad
      g(y)=g_2y^2+g_1y+g_0.

   Use the domain where the roots are real, the
   points are interior, and the anchor conic is unique.
   Almost surely no anchor has :math:`s_i=0`. After clearing
   the normalization denominators, a zero of :math:`s_i`
   is an algebraic condition. It is proper because five
   generic points on an interior arc of the parabola
   :math:`x^2+y=c` with :math:`x>0` give a unique conic and
   all have nonzero :math:`\partial_x h`. On this arc the
   five-dimensional restriction of the quadratic space
   follows by polynomial division by :math:`y+x^2-c`.
   On the full-measure regular set the coefficient vector
   and the sign vector are recovered from the five sites,
   so the usual change of variables applies for every sign
   pattern.

   At fixed :math:`y_i`, implicit differentiation in
   :math:`u,v,g_2,g_1,g_0` gives the Jacobian as the
   absolute determinant of rows

   .. math::
      (2s_i y_i,\ 2s_i,\ y_i^2,\ y_i,\ 1)

   divided by :math:`\prod_i 2|s_i|`. The other five
   output coordinates are the :math:`y_i` themselves,
   so this is the determinant for the full transformation.
   Expanding in the first two columns bounds the determinant
   of the displayed rows by :math:`C\sum_{i<j}|s_i s_j|`,
   since the :math:`y_i` are in a bounded interval. After
   dividing, each term has only three remaining factors
   :math:`|g(y_k)|^{-1/2}`. Integrate over the five
   :math:`y_i`, extending their ranges to :math:`[0,1]`
   and summing the finitely many sign patterns. This
   proves the density bound.

   **Integrability of the upper bound.**
   Write :math:`g=r\bar g` with :math:`r=\max_j|g_j|`.
   Away from :math:`r=0`, the integral
   :math:`J(\bar g)` has at most a logarithmic singularity
   in the discriminant of the normalized quadratic.
   To see this, if its quadratic coefficient has sufficiently
   small absolute value, either the linear derivative is
   uniformly bounded away from zero, or the constant term
   dominates on :math:`[0,1]`. Otherwise complete the
   square in :math:`y` and integrate
   :math:`|w^2-D|^{-1/2}` over a bounded interval.
   The portion with :math:`|w|\le2\sqrt{|D|}` is bounded
   by rescaling, and the other portion is bounded by
   the integral of :math:`C/|w|` from that cutoff.
   The discriminant is linear in the constant term with
   derivative bounded away from zero in this case. Its
   logarithm has every finite moment on the coefficient
   faces where the constant term is free. On faces where
   the constant term is fixed to :math:`\pm1`, integrate
   in the quadratic coefficient instead. Thus the
   angular part has every finite moment. Radial integration
   in three variables gives

   .. math::
      \int J(g)^q\,dg\ \,<\infty
      \qquad(q<6)

   over bounded boxes, because the radial behavior is
   :math:`r^{2-q/2}\,dr`. Applying this for :math:`q=3p`
   yields the asserted :math:`L^p` range.

   **Sharpness near an interior double line.**
   Choose :math:`u,v` near :math:`0,-x_0` for
   :math:`0<x_0<1` and use
   :math:`g=r\bar g` with :math:`\bar g` near the constant
   polynomial :math:`-1`. For small :math:`r`, both branches
   are in the triangle when the :math:`y_i` lie in a fixed
   interval strictly inside :math:`(0,1-x_0)`.
   Take three plus signs and two minus signs, with five
   distinct reference :math:`y_i`.
   After pulling :math:`\sqrt r` from each of the
   first two determinant columns, the remaining
   determinant is nonzero at :math:`\bar g=-1`.
   In fact a linear combination of the columns that
   vanishes on the three plus rows is a quadratic
   polynomial with three distinct zeros, hence is zero
   identically on that branch. The two distinct minus
   rows then force the other affine part to vanish.
   By continuity the determinant is bounded away from
   zero after rescaling on small fixed neighborhoods
   of these five coordinates and of the normalized
   coefficient direction. The original numerator is
   therefore bounded below by :math:`c r`, while the
   Jacobian denominator is at most :math:`C r^{5/2}`.
   Integrating these neighborhoods yields a density
   lower bound :math:`c' r^{-3/2}` on a cone of
   :math:`g` directions of positive angular measure.
   Its square has a divergent radial integral.

Mean risk from nine uniform readings
-------------------------------------

.. prf:theorem:: Nine uniform sites suffice on a fifth-degree triangle
   :label: thm-fifth-degree-nine-uniform-sites

   In the degree-five triangle with exact boundary controls
   and nine independent uniform interior readings, the
   conditional prediction risk :math:`R` satisfies
   :math:`\mathbb E[R^s]<\infty` for :math:`0<s<9/8`.
   In particular, its mean is finite. The same conclusion
   holds for more readings, since adding design rows can only
   increase the proper information matrix.

.. prf:proof::

   Put :math:`P=xy(1-x-y)` and write :math:`I_\eta(h)`
   for the integral of :math:`|Ph|^{-\eta}` over the triangle.
   It suffices to prove
   :math:`\mathbb E[I_\eta(h)^4]<\infty` for each
   :math:`1/2<\eta<9/16`, where :math:`h` is the conic
   of five independent anchors with normalized coefficients.
   Indeed the maximal-volume anchor argument of
   :prf:ref:`prop-finite-design-quadratic-proper-anchor-improvement`
   and conditional Markov bounds for the four remaining
   independent projections give a smallest-Gram sublevel
   probability at :math:`t^2` of order :math:`t^{4\eta}`.
   The risk is comparable to the inverse smallest eigenvalue.

   **Uniform estimates below the boundary exponent.**
   Consider a compact family of nonzero quadratics and a
   bounded polygon. Weight by a product of distinct linear
   factors corresponding to some of its sides, with at
   most two weighted sides meeting at a vertex. In the
   applications the sides and factors can vary over a
   compact family of nondegenerate polygons. Away from
   quadratics proportional to the square of a weighted
   side equation, the weighted inverse-moment integral
   is uniformly bounded for any :math:`\eta_0<1/2`.
   We verify this locally.

   For a quadratic that is not a repeated real line, its
   unweighted inverse moments of orders below one are
   locally uniform in the coefficients. Near regular
   zeros use a nonzero first derivative. Near singular
   zeros the quadratic part has rank two. Center
   at the critical point, which varies smoothly. An
   indefinite form becomes :math:`uv-c` by a uniformly
   invertible linear change of variables, with the integral
   in :math:`v` bounded by :math:`C|u|^{-p}` for
   :math:`p<1`. For a definite form integrate the
   corresponding :math:`|r^2-c|^{-p}` with radial
   measure :math:`r\,dr`. Points where the quadratic is
   separated from zero have a bounded integrand. The
   weight has uniformly bounded inverse moments of
   orders below one by using the two side coordinates
   near a vertex and a normal coordinate along a side.
   Cauchy–Schwarz therefore gives the local weighted
   bound with :math:`p=2\eta_0<1`.

   Near a repeated line in the interior, integrate along
   a direction with nonzero quadratic coefficient.
   An order :math:`\eta_0<1/2` gives a uniform
   one-dimensional bound. The same applies along the
   tangent of an intersected weighted side, because
   the repeated line is distinct from that side.
   At a corner with two weighted sides and a repeated
   line through the corner, its two slopes in the
   inward coordinates are nonzero. Hence the squared
   coefficients in both those coordinates are bounded
   away from zero locally in parameter space.
   On a shell of radius :math:`r` in the maximum norm
   use the region where one coordinate is at least
   :math:`r/2`. Integrating the quadratic inverse
   moment in that coordinate costs at most
   :math:`C r^{1-2\eta_0}`, by scaling the interval
   and the uniform one-dimensional quadratic bound.
   The weight contributes at most another factor
   :math:`C r^{1-2\eta_0}` after the other coordinate
   is integrated. The shell bounds sum because
   :math:`2-4\eta_0>0`. A corner with only one
   weighted side follows from the single-side estimate
   on an enlarged local box. These bounds persist on
   fixed neighborhoods in position and in parameters.
   A finite cover then yields the common bound.

   **Averaging in the coefficient charts.**
   On a bounded completed-square chart separated from
   squares of weighted sides, the preceding argument
   bounds :math:`I_{\eta_0}` uniformly. For any
   :math:`\eta_1<1`, the integral :math:`I_{\eta_1}`
   has a finite coefficient average with respect to
   Lebesgue measure. Integrate first in the free
   constant term :math:`g_0`, using the uniform
   bound on the integral of
   :math:`|g_0+c|^{-\eta_1}` over a fixed bounded
   interval. Then integrate :math:`P^{-\eta_1}`.
   Let :math:`p<2` and
   :math:`q=4p/(p-1)>8`. With
   :math:`\eta=(1-1/q)\eta_0+\eta_1/q`,
   Hölder's inequality in the coordinates gives
   :math:`I_\eta^q\le C I_{\eta_1}`.
   Applying Hölder's inequality in the coefficients
   and the :math:`L^p` anchor density theorem implies
   integrability of :math:`I_\eta^4` under the
   anchor law. As :math:`p\to2`,
   :math:`\eta_0\to1/2`, and :math:`\eta_1\to1`,
   the exponent approaches :math:`9/16`.

   A finite set of transverse-coordinate choices
   covers the conics with quadratic part bounded below,
   normalizing a squared coefficient whose absolute
   value is bounded below. The anchor-density proof
   holds on each chart since it only uses a bounded
   interval of ordinates and a bounded input density.
   For a conic with small quadratic part, its vanishing
   at the anchor sites forces a non-small affine
   gradient. Normalize one linear coefficient to one
   in an axis with that derivative. In a chart small
   enough in the quadratic coefficients, the
   corresponding partial derivative stays bounded
   away from zero throughout the triangle.
   The change of variables solving for that coordinate
   at each anchor now gives a bounded coefficient
   density, since its numerator consists of bounded
   monomial evaluations and its denominator of these
   nonzero derivatives. Its constant coefficient is
   free as well. Restricting to finitely many such
   bounded charts proves the desired integrability
   except near squares of the three side equations.

   **Scaling near a square of a side equation.**
   By barycentric permutation take the side to be
   :math:`x=0`. Normalize as in the density theorem.
   Near :math:`h=x^2`, use

   .. math::
      r=\max(|u|,|v|,\sqrt{\max_j|g_j|}),\qquad
      u=rU,\quad v=rV,\quad g_j=r^2G_j .

   On :math:`x\ge6r`, the quadratic is bounded in
   absolute value below by :math:`c x^2`. Integrating
   in :math:`y` first gives the bound
   :math:`C\int_{6r}^1 x^{-3\eta}(1-x)^{1-2\eta}\,dx`
   on that part of :math:`I_\eta`, which is
   :math:`O(r^{1-3\eta})`. On :math:`x\le6r`, set
   :math:`x=r z` and obtain

   .. math::
      I_\eta(h)\le C r^{1-3\eta}(1+\widetilde I_\eta),\qquad
      \widetilde I_\eta
      =\int_{0\le z\le6,\ 0\le y\le1-rz}
        |z y(1-rz-y)((z+Uy+V)^2+G(y))|^{-\eta}\,dz\,dy .

   Take :math:`0\le r<1/12` in this normalized family.
   The new conic has :math:`z^2` coefficient one, so
   cannot be a square of :math:`y`. It cannot be
   a square of :math:`1-rz-y`, which would require
   a :math:`y^2` coefficient :math:`r^{-2}` for
   positive :math:`r`, while its actual coefficient
   has absolute value at most two. For :math:`r=0`
   this other side equation has no :math:`z` term.
   The square of :math:`z` itself is excluded by
   :math:`\max(|U|,|V|,\max_j|G_j|)=1`.
   The uniform subcritical estimates therefore
   apply to the normalized family, including at
   :math:`r=0`.

   On each face of the normalized coefficient cube
   with :math:`G_0` free, its integration bounds the
   Lebesgue average of :math:`\widetilde I_{\eta_1}`
   as before, uniformly in :math:`r`. On a face with
   :math:`G_0=\pm1`, split according to whether
   :math:`y\le1/4`. There :math:`|G(y)|\ge1/2`,
   so integrating in the free :math:`V` gives a
   bounded inverse moment for :math:`\eta_1<1`:
   the quadratic in :math:`V` has two uniformly
   separated real roots or stays bounded away from
   zero. On :math:`y>1/4`, integrate in the free
   :math:`G_1` to get the same bound. All these
   estimates reduce the remaining integral to inverse
   moments of the three linear weight factors.
   Interpolation thus gives uniform finite coefficient
   averages of :math:`(1+\widetilde I_\eta)^q`
   on the cube faces.

   In these variables the coefficient volume has
   factor :math:`r^7\,dr`, and the anchor density
   bound contributes :math:`r^{-3}J(G)^3`.
   The :math:`L^p` bound on :math:`J(G)^3` holds also
   on each cube face. When a :math:`G_j` is fixed
   at :math:`\pm1`, there is only the angular
   logarithmic bound. On the other faces the full
   :math:`G` box is available and the preceding
   radial estimate applies. Hölder's inequality
   now controls the angular integral of
   :math:`J(G)^3(1+\widetilde I_\eta)^4` uniformly
   in :math:`r`. The remaining radial integral has
   factor :math:`r^{8-12\eta}\,dr`, which converges.
   This covers the three side-square neighborhoods
   and completes the proof.

The corner estimates in :prf:ref:`thm-fifth-degree-eight-uniform-sites`
sharpen the mean-risk threshold to eight. The argument here gives
the larger moment bound at nine.

The second moment and large row counts
---------------------------------------

.. prf:corollary:: Sharp higher moments for uniform quintic triangle designs
   :label: cor-fifth-degree-uniform-higher-moments

   In the model of :prf:ref:`thm-fifth-degree-nine-uniform-sites`,
   with :math:`n\ge6` uniform interior readings,
   :math:`\mathbb E[R^s]<\infty` for

   .. math::
      0<s<\min\left\{\frac{n-5}{4}+\frac18,\frac n6\right\}.

   The second moment is finite exactly when :math:`n\ge13`.
   For each :math:`n\ge14`, the full range of finite positive
   moments is exactly :math:`0<s<n/6`.

.. prf:proof::

   Set :math:`m=n-5`. In the anchor argument, the number
   of remaining projections is :math:`m`. We thus need the
   anchor expectation of :math:`I_\eta^m`. In the coefficient
   averaging step use a density power :math:`p<2`
   and an integral power :math:`q=mp/(p-1)>2m`.
   The same interpolation between the uniform subcritical
   bound and the finite Lebesgue coefficient average allows
   :math:`\eta` up to :math:`1/2+1/(4m)`, as a strict
   bound. For :math:`\eta<1/2`, the uniform subcritical
   bound suffices directly outside the side-square neighborhoods.

   In a side-square neighborhood the radial factor
   is now :math:`r^{4+m(1-3\eta)}\,dr`. For any
   :math:`1/3<\eta<(m+5)/(3m)`, this radial integral
   converges. The uniform angular estimate uses the same
   interpolation and density powers as above. Combining
   both regions gives a smallest-Gram sublevel bound
   of order :math:`t^{m\eta}` at :math:`t^2` for
   all :math:`\eta` strictly below both limits and
   sufficiently close to their minimum. Integrating that
   tail gives the displayed range for :math:`s`.

   For divergence use the direction :math:`h=x^2`.
   With probability of order :math:`r^n`, all
   :math:`n` sites lie in :math:`0\le x\le r`. In
   that event each :math:`|Ph|` is at most a constant
   times :math:`r^3`, so the risk is bounded below by
   :math:`c r^{-6}`. Integration of this lower tail
   shows divergence for :math:`s\ge n/6`, including
   equality. This excludes the second moment at
   :math:`n\le12`, while the upper bound includes it
   at :math:`n=13`. For :math:`n\ge14`, the minimum
   in the upper bound equals :math:`n/6`.

For a full fifth-degree triangular skeleton with independent
uniform face designs, combine the corollary with
:prf:ref:`thm-finite-design-facewise-moments` and
:prf:ref:`thm-finite-design-interval-moments`. The second
moment is finite exactly when the triangle receives at least
thirteen rows and each edge receives at least seventeen rows,
with at least one reading at each vertex. The minimum total
is therefore 67 readings.

The interpolation in
:prf:ref:`thm-fifth-degree-sharp-uniform-higher-moments`
extends the exact range of finite positive moments to twelve and
thirteen readings and improves the sufficient range at eight
through ten readings. The corner estimates in
:prf:ref:`cor-fifth-degree-eleven-uniform-sites`
also give the exact cutoff at eleven readings.

.. code-block:: console

   python -m tools.risk_research.fifth_degree_conic_anchor_density_demo
