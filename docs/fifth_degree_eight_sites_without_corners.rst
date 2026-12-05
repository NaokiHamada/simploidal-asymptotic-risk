Eight uniform sites away from the triangle vertices
===================================================

For :math:`0<\epsilon<1/2`, let :math:`T_\epsilon`
be the part of the standard triangle where every
barycentric coordinate is at most :math:`1-\epsilon`.
The sampling distribution is uniform on :math:`T_\epsilon`.
The prediction evaluation law is still uniform on the
whole triangle, and all boundary controls are known exactly.

.. prf:theorem:: Eight sites suffice when the vertex neighborhoods are omitted
   :label: thm-fifth-degree-eight-sites-without-corners

   In the degree-five triangle, the above sampling law gives
   finite mean risk with eight independent sites. The mean
   is infinite with six or seven sites. Thus eight is the
   sharp mean-risk threshold among full-rank designs.

.. prf:proof::

   Put :math:`P=xy(1-x-y)`. The anchor reduction
   in :prf:ref:`thm-fifth-degree-nine-uniform-sites`
   now needs the finite third moment of the conditional
   integral of :math:`|Ph|^{-\eta}` for some
   :math:`\eta>2/3`. Here :math:`h` is the normalized
   conic through five fixed-choice random anchors.
   The third power accounts for the three remaining rows.

   The change of variables in
   :prf:ref:`thm-fifth-degree-conic-anchor-density`
   works for bounded sampling densities, so in a
   completed-square chart the anchor density is bounded
   by :math:`C J(g)^3`. Away from repeated real lines
   it is locally in every finite :math:`L^p`. Near a
   repeated line, use the estimate

   .. math::
      J(g)^3\le C\delta^{-3/2}
          \left(1+\log_+\frac{\delta^2}{|\Delta(g)|}\right)^3,
      \qquad \delta=\max_j|g_j|,

   with :math:`\Delta` the discriminant. This form of
   the bound is preserved under a change of normalized
   square chart with nonzero leading coefficient. The
   transverse coefficient norms are comparable, by
   smooth invertibility and the common zero set
   :math:`g=0` defining repeated lines. Also
   :math:`\Delta(g)` is a nonzero constant multiple
   of the determinant of the homogeneous conic matrix
   in the chart. The chart change multiplies the
   determinant by a factor bounded above and away
   from zero. The coordinate Jacobians are bounded
   as well. In affine-dominant charts the density
   is bounded, as in the nine-row proof. A finite
   set of these charts covers all conic directions.

   **Interior regions.**
   On a compact interior region, the factor :math:`P`
   is bounded below. In a square chart, completing
   the square and integrating in the squared coordinate
   gives an upper bound of order
   :math:`\delta^{-(\eta-1/2)}` for
   :math:`1/2<\eta<1`, as in
   :prf:ref:`prop-finite-design-quadratic-proper-anchor-improvement`.
   Its cube against the coefficient density is
   integrable because the radial part has order
   :math:`\delta^{2-3\eta}\,d\delta`.
   A bounded inverse moment follows directly in an
   affine-dominant chart with a derivative bounded
   away from zero.

   **Side strips away from side squares.**
   The sampled region meets the triangle sides away
   from their vertices. In a side strip use an inward
   coordinate :math:`x`, a tangential coordinate
   :math:`y`, and :math:`P\asymp x`.
   We consider the integrals over fixed small boxes
   in the side strip and the corresponding coefficient
   neighborhoods. At a point where :math:`h`
   stays bounded away from zero, or where the tangential
   derivative stays bounded away from zero, the integral
   is uniformly bounded for :math:`\eta<1`.

   If the tangential quadratic coefficient stays
   bounded away from zero, complete the square in
   :math:`y` and integrate there. With
   :math:`b=\eta-1/2>0`, the resulting integral
   is bounded by

   .. math::
      C\int_0^1 x^{-\eta}|g(x)|^{-b}\,dx.

   Write :math:`g=\delta\bar g` again. Its normalized
   integral has a finite coefficient moment of order
   :math:`q>3` when :math:`qb<1` and :math:`\eta<1`.
   On the coefficient faces where :math:`\bar g_0`
   is free, this follows from Minkowski's integral
   inequality and the bounded one-variable integral
   of an inverse power of order :math:`qb<1` in the
   constant term. On the faces where
   :math:`\bar g_0=\pm1`, the normalized polynomial
   is bounded away from zero near :math:`x=0`.
   On the rest of the interval use the uniform quadratic
   inverse-moment bound for :math:`b<1/2`.
   The angular logarithmic factor in the anchor density
   has every finite moment, so Hölder applies to the
   cube. The radial factor is again
   :math:`\delta^{2-3\eta}\,d\delta`, and hence this
   case allows :math:`\eta>2/3`.

   The remaining cases at a zero on the side have
   both tangential derivatives zero, so the reference
   quadratic has the side as a factor. Exclude the
   square of the side equation for now. Write nearby
   polynomials as :math:`x(Ax+By+C)+q(y)` on a chart
   normalized by one of their nonzero :math:`x`-dependent
   coefficients. All three coefficients of :math:`q`
   are free. The anchor density is locally in every
   finite :math:`L^p` because the reference conic is
   not repeated.

   If the normal derivative is nonzero at the
   reference zero, the implicit root
   :math:`x=\phi(y)` of a nearby polynomial obeys
   :math:`|\phi(y)|\asymp |q(y)|`. Integrating
   :math:`|x(x-\phi(y))|^{-\eta}` in :math:`x`
   gives at most :math:`C|q(y)|^{1-2\eta}`.
   With :math:`r=\max_j|q_j|`, the one-dimensional
   quadratic bound makes the integral at most
   :math:`C r^{1-2\eta}` for :math:`2\eta-1<1/2`.
   Averaging this bound to the fourth power over the
   three restriction coefficients is finite for
   :math:`\eta` sufficiently close to :math:`2/3`
   from above. This suffices by Hölder against the
   coefficient density in :math:`L^4`.

   If instead the normal derivative vanishes,
   :math:`|B|` is bounded away from zero nearby.
   On a dyadic coefficient shell where
   :math:`r/2<\max_j|q_j|\le r`, split at
   :math:`x=D r` with a sufficiently large fixed
   :math:`D`. On the outer portion the tangential
   derivative has magnitude at least :math:`c x`.
   Integration along :math:`y` and then :math:`x`
   gives :math:`O(r^{1-2\eta})`.
   On the inner portion set :math:`x=r z`. The
   integral there is of order at most
   :math:`r^{1-2\eta} K_\eta`, where :math:`K_\eta`
   integrates
   :math:`|zH(z,y)|^{-\eta}` and

   .. math::
      H(z,y)=z(r A z+By+C)+Q(y),\qquad Q=q/r .

   The Hessian is uniformly indefinite for small
   :math:`r`. At :math:`z=0`, the polynomial
   :math:`Q` has norm at least :math:`1/2`.
   Near a simple zero we can integrate in the
   tangent. At a double zero the tangent
   quadratic coefficient is bounded away from
   zero. Completing the square in the tangent
   gives a quadratic in :math:`z` with leading
   coefficient bounded away from zero by the
   Hessian determinant. The estimate
   :math:`\int z^{-\eta_0}|g(z)|^{-(\eta_0-1/2)}\,dz`
   is then uniform for :math:`1/2<\eta_0<2/3` by
   Hölder and the one-dimensional quadratic bound,
   since :math:`\eta_0+2(\eta_0-1/2)<1`.
   Away from :math:`z=0` the indefinite quadratic
   bound suffices. These local cases and compactness
   give a uniform bound on :math:`K_{\eta_0}`.
   A finite coefficient average of :math:`K_{\eta_1}`
   for :math:`\eta_1<1` follows by integrating the
   free constant term of :math:`Q` first. Interpolating
   gives a bounded fourth moment of :math:`K_\eta`
   for some :math:`\eta>2/3`, uniformly in the
   other parameters. The shell integral is bounded by
   :math:`C r^{3+4(1-2\eta)}`, summable for
   :math:`\eta` sufficiently close to :math:`2/3`.
   Hölder against the anchor density in :math:`L^4`
   completes this crossing case.

   **Near a square of a side equation.**
   Normalize the inward quadratic coefficient to one and
   use the notation of the nine-row proof. On dyadic
   shells of
   :math:`\max(|u|,|v|,\sqrt{\max_j|g_j|})`
   of size :math:`r`, scale
   :math:`x=r z`, :math:`u=rU`, :math:`v=rV` and
   :math:`g_j=r^2G_j`. The normalized coefficient
   family lies in a bounded box separated from
   :math:`(z+0y+0)^2` by the dyadic annulus.
   The outer strip integral for :math:`x\ge6r`
   is :math:`O(r^{1-3\eta})`. The inner integral
   is at most :math:`C r^{1-3\eta}` times the
   inverse-moment integral for the normalized conic
   on a bounded strip with one weighted side
   :math:`z=0`. Other barycentric coordinates
   are bounded away from zero there, by the
   vertex exclusion.

   The coefficient volume scales by :math:`r^8`
   and the density is at most
   :math:`C r^{-3}J(G)^3`. Under the angular
   measure with density :math:`J(G)^3`, the
   preceding non-side-square strip estimates
   apply to the normalized family. This density
   is in every finite :math:`L^p` away from
   repeated lines and has the same discriminant
   and radial bound near them in a tangent square
   chart. Charts and boxes can be chosen uniformly
   on the compact angular annulus. Thus a dyadic
   shell contributes at most
   :math:`C r^{8-9\eta}`, summable for the
   chosen :math:`\eta` close enough to :math:`2/3`.

   A finite cover and the smallest-Gram anchor argument
   now give finite mean risk. The lower construction with
   a regular conic in an interior ball in
   :prf:ref:`thm-finite-design-higher-degree-proper-moment-bounds`
   applies to the uniform distribution on
   :math:`T_\epsilon` and gives divergence at six
   and seven sites.

The full moment cutoffs for this truncated law are given in
:prf:ref:`thm-fifth-degree-trimmed-exact-cutoffs`.

.. code-block:: console

   python -m tools.risk_research.fifth_degree_eight_sites_without_corners_demo
