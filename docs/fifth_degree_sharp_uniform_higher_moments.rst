Sharp higher moments from eleven uniform sites
==============================================

For the degree-five triangle with known boundary, the range of
finite risk moments is determined from eleven uniform readings onward.
The interpolation uses the eight-reading estimate locally in the
conic coefficients, before summing over neighborhoods of squared side
equations. This order retains the dependence of the boundary exponent
on the total number of readings.

.. prf:theorem:: Higher uniform risk moments from the eight-reading estimate
   :label: thm-fifth-degree-sharp-uniform-higher-moments

   In the model of :prf:ref:`thm-fifth-degree-eight-uniform-sites`,
   let :math:`n\ge8` be the number of independent uniform interior
   readings and :math:`R` the conditional prediction risk. Then

   .. math::
      \mathbb E[R^s]<\infty
      \qquad\text{for}\qquad
      0<s<\min\left\{\frac{n-8}{4}+\frac{51}{50},\frac n6\right\}.

   If :math:`n\ge12`, the range of finite positive moments is exactly
   :math:`0<s<n/6`. The upper bound also holds for independent interior
   sites with densities bounded relative to the uniform law.

.. prf:proof::

   Set :math:`m=n-5` and :math:`\eta_*=17/25`. For
   :math:`1/3<\eta_0<1/2`, put
   :math:`\eta_m=((m-3)\eta_0+3\eta_*)/m`. If :math:`K_\eta`
   integrates the inverse power of a weighted conic over a fixed
   region, Hölder in the site coordinates gives

   .. math::
      K_{\eta_m}^{m}\le K_{\eta_0}^{m-3}K_{\eta_*}^3.

   The case :math:`m=3` is equality. Away from squared side
   equations the bound on :math:`K_{\eta_0}` is uniform,
   by the local uniform estimates in
   :prf:ref:`thm-fifth-degree-nine-uniform-sites`.
   There the coefficient integral of :math:`K_{\eta_*}^3`
   against the five-anchor law is finite by
   :prf:ref:`thm-fifth-degree-eight-uniform-sites`.
   These bounds also control :math:`K_\eta^m` for every
   :math:`\eta_0\le\eta\le\eta_m`, by interpolation with
   the bounded :math:`K_{\eta_0}`.

   Near a squared side equation, use the normalized conic and the
   scaled strip in the proof of
   :prf:ref:`thm-fifth-degree-eight-uniform-sites`.
   For the scaled integral :math:`\widetilde I_\eta`, the uniform
   bound on :math:`\widetilde I_{\eta_0}` and the
   bounded angular integral of :math:`\widetilde I_{\eta_*}^3`
   hold on every dyadic coefficient shell after rescaling.
   Consequently the angular integral of
   :math:`(1+\widetilde I_\eta)^m` is bounded uniformly in the shell
   radius :math:`r` whenever :math:`\eta_0\le\eta\le\eta_m`.
   Here the angular density envelope is :math:`J(G)^3` on
   the normalized annulus, with finite mass by the conic
   anchor density bound.
   Return to the original coefficients and use
   :math:`I_\eta\le C r^{1-3\eta}(1+\widetilde I_\eta)`.
   The coefficient shell contributes at most a constant times
   :math:`r^{5+m(1-3\eta)}`. The factor :math:`r^5` comes
   from the coefficient volume :math:`r^8` and density factor
   :math:`r^{-3}`. Thus the bound sums for
   :math:`\eta<(m+5)/(3m)`.

   The maximal-volume anchor argument gives a risk-tail bound
   with power :math:`m\eta/2` for each
   :math:`1/3<\eta\le\eta_m` satisfying the strict radial
   constraint. For :math:`\eta<\eta_0`, the uniform subcritical
   estimates bound the integrals on both coefficient regions
   without interpolation. Letting :math:`\eta_0` increase
   to :math:`1/2` proves the sufficient range.
   The all-sites-near-one-side event from
   :prf:ref:`cor-fifth-degree-uniform-higher-moments`
   gives divergence for :math:`s\ge n/6`. The bounds
   meet for :math:`n\ge12`, since

   .. math::
      \frac{n-8}{4}+\frac{51}{50}-\frac n6
      =\frac{n-12}{12}+\frac1{50}.

   If the sampling densities are bounded, the joint density is
   bounded relative to that of :math:`n` independent uniform sites.
   This transfers the upper moment bound by integration.

The upper endpoints of the guaranteed range at nine and ten
uniform readings are :math:`127/100` and :math:`38/25`.
At twelve readings the second moment diverges at the endpoint,
while every strictly smaller positive moment is finite.

The corner refinements in
:prf:ref:`thm-fifth-degree-uniform-exact-all-counts`
give the remaining exact cutoffs below eleven readings.

Eleven uniform sites
--------------------

.. prf:corollary:: Sharp moment cutoff with eleven uniform sites
   :label: cor-fifth-degree-eleven-uniform-sites

   With eleven independent uniform interior readings under the
   same exact-boundary model, the range of finite positive moments
   is exactly :math:`0<s<11/6`. Bounded sampling densities preserve
   the sufficient range.

.. prf:proof::

   There are six residual points in the anchor argument. We bound
   the sixth moment of the projection integral at
   :math:`\eta=11/18` away from side squares and in the
   normalized angular regions near side squares. Put
   :math:`b=\eta-1/2=1/9`. On interior boxes the
   square-chart bound from
   :prf:ref:`thm-fifth-degree-eight-sites-without-corners`
   is :math:`C\delta^{-b}`, with density bounded by
   :math:`C\delta^{-3/2}` times an angular logarithmic factor.
   The radial integral converges since :math:`6b<3/2`.
   At a side zero with nonvanishing tangential quadratic
   coefficient, the same radial bound applies. The normalized
   tangent-square integral has a finite seventh angular moment
   since :math:`7b<1`, so Hölder absorbs the logarithmic factor.
   At a simple side factor or a crossing on the side, the strip
   bound on restriction-coefficient shells of radius :math:`r`
   is :math:`C r^{1-2\eta}`. In the crossing case the
   normalized bound is uniform because :math:`\eta<2/3`.
   The seventh-power shell bound sums since
   :math:`7(2\eta-1)<3`. Hölder with the anchor density,
   which is in every finite :math:`L^p` away from repeated
   conics, then gives the sixth moment. The regular cases
   with nonvanishing tangent derivative give a uniform bound.

   At a corner with a nonrepeated reference conic, use the scaled
   strips of :prf:ref:`thm-fifth-degree-eight-uniform-sites`.
   Take coefficient integral power :math:`Q=25/4` and density
   power :math:`25` so :math:`Q=6\cdot25/24`. The
   tangent-square coefficient average requires :math:`Qb<1`.
   The side-factor estimates with two free restriction
   coefficients require :math:`Q(2\eta-1)<2`. Both
   hold, and the normalized crossing bound is uniform at
   :math:`\eta<2/3`. For corner radius :math:`t`, the
   weak-gradient contribution to the coefficient integral
   is at most :math:`C t^{4+Q(2-4\eta)}`. A strong-gradient
   subshell of linear size :math:`a>t` contributes at most
   :math:`C t^{1+Q(2-3\eta)}a^{3-Q\eta}`. These bounds
   also hold in the constant-dominated regions by integrating
   the constant above the cutoffs :math:`t^2` and :math:`ta`.
   The sum in :math:`a` has a positive power of :math:`t`
   because :math:`4+Q(2-4\eta)>0` and
   :math:`1+Q(2-3\eta)>0`. Hölder gives a summable
   sixth-moment norm over the corner shells.

   For a repeated reference line through the corner distinct
   from the two sides, the weak-gradient density slab bound
   in the eight-site proof holds for any :math:`1<p<4/3`.
   Its proof requires :math:`3p/2<2` before slightly
   increasing the power to absorb the discriminant logarithm.
   Take :math:`p=13/10` and :math:`Q=6p/(p-1)=26`.
   In the region :math:`a\lesssim t`, :math:`|c|\lesssim t^2`,
   on either scaled strip the tangent-square integral has
   a bounded Lebesgue coefficient moment of order :math:`Q`.
   Its coefficient-radial condition is :math:`Qb<3`.
   On the normalized coefficient annulus, Hölder and the
   uniform one-variable quadratic estimate bound
   :math:`\int z^{-\eta}|g(z)|^{-b}\,dz` uniformly because
   :math:`\eta+2b<1`. Including the :math:`L^p` slab
   estimate and the transformed coefficient volume gives
   the positive sixth-moment shell power
   :math:`6(2-4\eta)+5/p-3/2+4(1-1/p)=47/78`,
   up to logarithms.

   For the other regions use the probability estimate for a
   constant-coefficient interval :math:`J` from the eight-site
   proof, of order :math:`|J|a^{13/10}` up to logarithms.
   If the constant dominates and :math:`|c|\gtrsim a^2`,
   summing over :math:`\sqrt{|c|}\gtrsim t` gives the
   power :math:`33/10+6(2-4\eta)=19/30`.
   On strong-gradient shells away from the scaled side-factor
   case the bound is of order
   :math:`t^{1+6(2-3\eta)}a^{23/10-6\eta}` up to
   logarithms. This applies when the constant dominates
   with cutoff :math:`ta` and when the scaled nearly affine
   conic is away from a side factor. Near that factor the
   :math:`O(a^{-1/2})` density integral in :math:`g_2`
   yields :math:`t^{1+6(2-3\eta)}a^{5/2-6\eta}`, since
   the moment in the two free restriction coefficients
   needs only :math:`6(2\eta-1)<2`. Summing
   :math:`a\gtrsim t` gives powers :math:`19/30` and
   :math:`5/6`, respectively. Lines separated from the
   corner give uniformly bounded local integrals. Minkowski
   now sums the dyadic corner shells. The charts and box
   estimates are uniform on the compact angular families
   used near squared side equations, as in the eight-site proof.

   Decrease the projection exponent to
   :math:`1/3<\eta'<11/18`. The angular bounds persist
   by Hölder with the finite site measure, and the
   side-square shells sum with factor
   :math:`r^{5+6(1-3\eta')}`. The risk-tail bound has
   power :math:`6\eta'/2`. The all-sites-near-one-side
   event gives divergence at and above :math:`11/6`.
   Density comparison transfers the upper moment bound.

The replay verifies the exponents with rational arithmetic and
evaluates the conditional risk along a sequence of designs
approaching a side to illustrate the predicted growth rate.

.. code-block:: console

   python -m tools.risk_research.fifth_degree_sharp_uniform_higher_moments_demo
