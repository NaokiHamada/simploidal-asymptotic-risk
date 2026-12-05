Eight uniform sites suffice on a fifth-degree triangle
======================================================

The weighted conic estimates for
:prf:ref:`thm-fifth-degree-eight-sites-without-corners`
control the part of the sampling domain away from the vertices.
Here we complete the estimate at the vertices.

.. prf:theorem:: Exact uniform mean-risk threshold on a fifth-degree triangle
   :label: thm-fifth-degree-eight-uniform-sites

   Under the exact-boundary assumptions of
   :prf:ref:`thm-fifth-degree-nine-uniform-sites`,
   eight independent uniform interior readings give
   finite mean risk. In fact
   :math:`\mathbb E[R^s]<\infty` for
   :math:`0<s<51/50`. The mean-risk threshold is
   exactly eight among full-rank uniform designs.
   The same upper moment bound holds for independent
   sites with bounded densities relative to the
   uniform law.

.. prf:proof::

   Fix :math:`\eta=17/25` in the corner estimates below.
   As before the aim is to bound the anchor expectation
   of :math:`I_\eta^3`, where :math:`I_\eta` integrates
   :math:`|Ph|^{-\eta}` and :math:`h` is the conic of
   five anchors. If an away-from-vertices estimate
   requires a smaller exponent still above :math:`2/3`,
   it suffices for the mean conclusion. In fact the
   side-strip proof permits :math:`17/25`: in the
   crossing case, for instance, interpolate the uniform
   :math:`\eta_0=33/50` estimate with the coefficient
   average at :math:`\eta_1=19/25`, using a fourth
   moment, and then decrease the resulting exponent
   to :math:`17/25`.

   At a vertex use inward coordinates :math:`x,y\ge0`,
   with :math:`P\asymp xy`. Let :math:`I_t` be the
   integral on the shell
   :math:`t/2\le\max(x,y)\le t` for dyadic
   :math:`t`. It suffices to bound its :math:`L^3`
   norm in the anchor law by a positive power of
   :math:`t`. Minkowski's inequality then sums the
   shells. On each shell after scaling by :math:`t`,
   split into the two strips where one coordinate is
   bounded below by :math:`1/2`. The scaled weight on
   each strip is comparable to the other coordinate.

   **A coefficient-average observation for the scaled strips.**
   For a compact nonrepeated family on a one-side strip,
   the fourth-moment averaging in the side-strip proof
   also works when only the constant and the two linear
   coefficients vary and the quadratic part is fixed.
   Where the tangential quadratic coefficient is
   nonzero, complete the square in the tangent.
   Minkowski in the free constant term and
   :math:`4(\eta-1/2)<1` give a bounded fourth
   moment of the strip integral. Near a side factor,
   the dyadic shells of the two free restriction
   coefficients have volume :math:`O(r^2)`.
   The two side-factor estimates in
   :prf:ref:`thm-fifth-degree-eight-sites-without-corners`
   therefore sum with factor :math:`r^{2+4(1-2\eta)}`.
   In the crossing estimate the normalized constant
   term is free for the coefficient average. A fixed
   tangent quadratic coefficient does not affect the
   uniform subcritical estimate on the restriction
   annulus. For nearly affine families with gradient
   bounded away from zero, only the regular and
   simple side-factor cases are needed. If a linear
   coefficient is normalized, either the tangent
   derivative stays bounded away from zero, or the
   normal coefficient is the fixed one and the two
   restriction coefficients remain free.

   **Corners with a nonrepeated reference conic.**
   Use a compact coefficient neighborhood of the
   reference conic; the anchor density belongs to
   :math:`L^4` there. Write the constant as :math:`c`
   and let :math:`a` denote the magnitude of the linear
   coefficients. If :math:`|c|` dominates
   :math:`t(a+t)`, the integrand gives
   :math:`I_t\le C t^{2-2\eta}|c|^{-\eta}`.
   On the region :math:`a\le Ct` the fourth-power
   coefficient integral is then
   :math:`O(t^{12-16\eta})`, by integrating the
   constant over :math:`|c|\ge c't^2` and the two
   linear coefficients over a box of side :math:`Ct`.
   On a dyadic shell of linear size :math:`a>Ct`
   the corresponding bound is
   :math:`O(t^{9-12\eta}a^{3-4\eta})`, by
   integrating :math:`|c|\ge c'ta`.

   Otherwise :math:`|c|\le C t(a+t)`.
   For :math:`a\le Ct` the scaled conic
   :math:`h(tX,tY)/t^2` has bounded free
   coefficients. This region is only needed near a
   singular zero of the reference conic, where its
   Hessian is invertible. Apply the scaled-strip
   observation. The parameter volume contributes
   :math:`t^4` and the integral contributes
   :math:`t^{2-4\eta}`, yielding the same fourth-power
   bound :math:`O(t^{12-16\eta})`.
   For :math:`a>Ct`, choose :math:`C` large and
   consider dyadic shells of :math:`a`. Use the
   scaled conic :math:`h(tX,tY)/(ta)`, which is
   nearly affine with nonzero gradient.
   The coefficient volume is :math:`O(ta^3)`,
   or only the constant is scaled by :math:`t`
   in a normalized affine chart with :math:`a`
   bounded away from zero. The integral contributes
   :math:`t^{2-3\eta}a^{-\eta}`.
   The fourth-power bound is again
   :math:`O(t^{9-12\eta}a^{3-4\eta})`.
   Both estimates have positive exponents in
   :math:`t`, and :math:`3-4\eta>0` permits
   the dyadic sum in :math:`a`.
   Hölder against the :math:`L^4` density now
   gives the desired :math:`L^3` shell bound.

   **A repeated line through the vertex that is distinct from the sides.**
   In a neighborhood of such a line use the chart

   .. math::
      h=(x+uy+v)^2+g_2y^2+g_1y+g_0,
      \qquad c=v^2+g_0 .

   Here :math:`|u|` is bounded above and away from
   zero, and :math:`g_2` is small. The linear
   coefficient magnitude is comparable to
   :math:`a=\max(|v|,|g_1|)`.
   Two estimates for the anchor density :math:`f`
   will be used. With :math:`p=5/4`, they are

   .. math::
      \begin{split}
      \int_{|v|,|g_1|\le Ct,\ |g_0|\le Ct^2} f^p
        &\le C' t^{5-3p/2}(1+|\log t|)^L,\\
      \nu\{|v|,|g_1|\le a,\ c\in J\}
        &\le C' |J| a^{13/10}(1+|\log a|)^L .
      \end{split}

   These estimates follow from the completed-square
   density bound in the preceding chapter. For the
   first, split at :math:`|g_2|=t`. Above that
   cutoff the conic scale is comparable to
   :math:`|g_2|`. The discriminant is affine in
   :math:`g_0` with slope :math:`-4g_2`, so the
   integral of the logarithmic factor over
   :math:`|g_0|\le Ct^2` costs at most
   :math:`C t^2(1+|\log t|)^L`. The other two
   small coefficient intervals supply :math:`t^2`
   and the :math:`g_2` integral supplies
   :math:`t^{1-3p/2}`. Below the cutoff set
   :math:`(g_2,g_1,g_0)=(t A,t B,t^2 C_0)`.
   The normalized discriminant is
   :math:`B^2-4tAC_0`. Its logarithm has uniform
   finite moments in :math:`B`, by the scalar
   quadratic sublevel bound with leading coefficient
   one. Hölder leaves an integrable
   :math:`\max(|A|,|B|)^{-3p/2}` factor with a
   slight exponent increase, since :math:`3p/2<2`.
   The coefficient volume contributes :math:`t^5`.
   For the second estimate, at fixed :math:`v,c`
   integrate in :math:`g_1,g_2`. Rescale
   :math:`g_1=aB` to bound the discriminant
   logarithm in :math:`B`. By Hölder with
   :math:`p=5/4`, the integral is bounded up to
   logarithms by
   :math:`a^{(2-3p/2)/p}a^{1-1/p}=a^{3/10}`.
   This uses the integral of
   :math:`\max(|g_1|,|g_2|)^{-3p/2}` on
   :math:`|g_1|\le a`, which is of order
   :math:`a^{2-3p/2}`. The :math:`v,c`
   intervals supply :math:`a|J|`.

   In the constant-dominated region
   :math:`|c|\ge C t(a+t)`, use the second
   bound with dyadic intervals in :math:`|c|`.
   If :math:`|c|\gtrsim a^2` and
   :math:`|c|\gtrsim t^2`, write
   :math:`w=\sqrt{|c|}` for the shell scale.
   Its probability is at most
   :math:`C w^{33/10}(1+|\log w|)^L`,
   since :math:`a\lesssim w`. Integrating the
   cube of :math:`t^{2-2\eta}|c|^{-\eta}`
   gives a bound of order
   :math:`t^{93/10-12\eta}` up to logarithms.
   In the remaining constant-dominated region
   :math:`a\gtrsim t`, and the :math:`c`
   shells begin at size :math:`ta`.
   The estimate is
   :math:`O(t^{7-9\eta}a^{23/10-3\eta})`
   up to logarithms, so the dyadic sum in :math:`a`
   converges.

   In the region :math:`|c|\le C t(a+t)`
   with :math:`a\le Ct`, use the first density
   bound and rescale the conic by :math:`t^2`.
   On either scaled strip the tangent quadratic
   coefficient is bounded away from zero, since
   :math:`|u|` is. The strip integral for this
   scaled conic has a bounded Lebesgue coefficient
   moment of order fifteen. To see it, complete
   the square in the tangent and use the reduced
   integral :math:`\int z^{-\eta}|g(z)|^{-b}\,dz`,
   :math:`b=\eta-1/2`. The radial coefficient
   power is integrable since :math:`15b<3`.
   On normalized coefficient faces the only
   remaining singularity is a double root at
   :math:`z=0`. Near it the quadratic coefficient
   is bounded below. Take shells of size
   :math:`d=\max(|g_1|,\sqrt{|g_0|})` for the
   normalized coefficients, and scale :math:`z`
   by :math:`d`. The integral grows at most as
   :math:`d^{2-3\eta}`: the inner normalized
   one-variable integral is uniform since its
   root at zero can at most be simple and
   :math:`\eta+b<1`. The outer integral uses
   the leading quadratic term. This angular
   region has volume of order :math:`d^3` and
   :math:`15(3\eta-2)<3`. Elsewhere the same
   one-variable bounds apply without this
   additional scaling.
   In physical coefficients the rescaling has
   volume :math:`t^4`. Hölder with the first
   density bound therefore gives, up to logarithms,

   .. math::
      \mathbb E[I_t^3; a\le Ct,\ |c|\le Ct^2]
      \le C t^{6-12\eta} t^{5/p-3/2} t^{4/5}
      = C t^{93/10-12\eta}.

   In the remaining case :math:`a>Ct` and
   :math:`|c|\le C'ta`, use dyadic
   :math:`a` shells and the scale :math:`ta`
   for the conic. It is nearly affine with
   normalized gradient bounded away from zero,
   since :math:`a` is comparable to the linear
   coefficient magnitude. Away from an angular
   neighborhood of the weighted side factor,
   the scaled strip integral is uniformly
   bounded. The second density bound gives
   the summable estimate
   :math:`O(t^{7-9\eta}a^{23/10-3\eta})`
   up to logarithms.

   In the angular neighborhood of a side factor,
   the normalized tangent linear coefficient
   and normalized constant are small. This
   forces :math:`|g_1|\asymp a`. Indeed the
   tangent coefficient is either :math:`2v`
   or :math:`2uv+g_1`, with
   :math:`|u|` bounded away from zero.
   Since :math:`|g_0|=O(a^2)` and
   :math:`|g_2|` is sufficiently small, the
   discriminant has magnitude at least
   :math:`c a^2`. The density bound can then be
   integrated in :math:`g_2` with cost
   :math:`O(a^{-1/2})`, by integrating
   :math:`\max(a,|g_2|)^{-3/2}
   (1+\log(\max(a,|g_2|)/a))^3`.
   The normalized normal derivative is bounded
   away from zero. The simple side-factor
   bound integrates the cube of the scaled
   strip integral over the normalized constant
   and normalized tangent linear coefficient:
   the bound is a negative power of their
   maximum with exponent :math:`3(2\eta-1)<2`.
   Their Jacobian, with the other linear
   coordinate, supplies :math:`ta^3`.
   Including the physical integral scale
   :math:`t^{6-9\eta}a^{-3\eta}`
   gives :math:`O(t^{7-9\eta}a^{5/2-3\eta})`.
   Both estimates are summable in the dyadic
   :math:`a` shells and give positive powers
   of :math:`t`.

   **Squares of side equations.**
   For a coefficient neighborhood of a side square,
   scale its inward coordinate and coefficients in
   dyadic shells of radius :math:`r` as in the
   preceding two chapters. Above distance
   :math:`6r` use the existing outer-strip estimate.
   Below that distance the domain is the bounded
   region :math:`0\le z\le6,\ 0\le y\le1-rz`
   and the weight is :math:`z y(1-rz-y)`.
   The normalized conic family excludes squares of
   all three weighted side equations by the same
   coefficient argument as in the nine-site proof.
   The non-side-square estimates just proved apply
   to its two weighted corners and the side-strip
   result applies elsewhere. They are uniform in
   :math:`r` because the side-coordinate changes
   remain uniformly invertible on this compact
   family. The angular density :math:`J(G)^3`
   obeys the same radial-discriminant density
   bound near repeated lines after changing
   square charts, and is in every finite
   :math:`L^p` away from them. The normalized
   angular integral of the cube is therefore
   bounded. Coefficient volume, density and
   the integrals on a dyadic coefficient shell
   give, respectively, factors :math:`r^8`,
   :math:`r^{-3}` and :math:`r^{3(1-3\eta)}`.
   Their product :math:`r^{8-9\eta}` sums.

   A finite subcover of conic directions and
   the away-from-vertices estimate complete
   the third moment bound. Three independent
   residual projections give a risk-tail
   bound of order :math:`z^{-3\eta/2}`.
   Here :math:`3\eta/2=51/50`. The regular
   conic construction for six and seven
   readings gives divergence, as before.
   If the sampling densities are bounded, their
   joint density is bounded relative to that of
   eight independent uniform sites. The same
   upper moment bound follows by integration.

.. code-block:: console

   python -m tools.risk_research.fifth_degree_eight_uniform_sites_demo
