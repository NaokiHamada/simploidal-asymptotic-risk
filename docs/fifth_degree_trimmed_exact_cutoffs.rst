Exact risk moments after excluding triangle vertices
====================================================

.. prf:theorem:: Exact quintic cutoffs for uniform sampling away from vertices
   :label: thm-fifth-degree-trimmed-exact-cutoffs

   In the quintic exact-boundary model, take independently
   uniform sites on the vertex-truncated triangle

   .. math::
      T_\varepsilon=\{x\in T:\max_i\lambda_i(x)\le1-\varepsilon\},
      \qquad 0<\varepsilon<1/2.

   Evaluate uniformly over the full triangle.
   For :math:`n\ge6`, the positive risk moments are finite
   exactly for orders :math:`s<s_n^{\rm trim}`, where

   .. math::
      s_6^{\rm trim}=\tfrac12,\qquad
      s_7^{\rm trim}=1,\qquad
      s_n^{\rm trim}=\tfrac n6\quad(n\ge8).

   The sufficient range also holds for independent sites with
   densities bounded relative to the uniform law on
   :math:`T_\varepsilon`.

Removing vertex neighborhoods raises the cutoffs at seven, eight
and nine readings. Seven sites still have infinite mean risk at
the endpoint, while the eight-site cutoff rises from :math:`7/6`
to :math:`4/3`.

.. prf:proof::

   For ten or more readings the uniform upper bound from
   :prf:ref:`thm-fifth-degree-uniform-exact-all-counts`
   transfers by bounded density. For six and seven, the regular
   conic construction in
   :prf:ref:`thm-finite-design-higher-degree-proper-moment-bounds`
   can be placed in an interior ball of :math:`T_\varepsilon`.
   It gives divergence at and above
   :math:`s=(n-5)/2`. For eight and more, a nonempty interval
   on an original triangle side has the other barycentric
   coordinates strictly below :math:`1-\varepsilon`.
   There is therefore a side strip of probability comparable
   to its width. With all sites in a strip of width :math:`r`,
   the squared side equation gives :math:`R\ge c r^{-6}`.
   The event has probability of order :math:`r^n`, giving
   divergence at and above :math:`s=n/6`.

   We prove the remaining upper bounds with
   :math:`m=n-5\in\{1,2,3,4\}` residual projections.
   Fix :math:`\eta>1/2` just below
   :math:`\min\{1,(m+5)/(3m)\}`,
   put :math:`b=\eta-1/2`, and take
   :math:`Q>m` sufficiently close to :math:`m`.
   At these choices

   .. math::
      mb<\tfrac32,\qquad
      Q(2\eta-1)<3,\qquad
      Q(2\eta-\tfrac32)_+<1,\qquad
      Q(3\eta-2)_+<3 .

   The inequalities follow by checking the four upper projection
   exponents :math:`1,1,8/9,3/4`. In the second case the
   third inequality uses the strict decrease below one.

   **A one-variable angular bound.**
   Consider :math:`\int_0^L x^{-\eta}|g(x)|^{-b}\,dx`
   for a quadratic on a compact normalized coefficient annulus,
   with :math:`b<1/2`. Its :math:`Q`-th power is
   locally integrable in the coefficients under the third
   and fourth displayed inequalities. Only zeros near
   :math:`x=0` require a weighted estimate.

   At a simple zero at that endpoint, the local zero location
   is comparable to the constant coefficient in a neighborhood
   with derivative bounded away from zero. Splitting at a
   constant multiple of the absolute zero location gives
   the bound :math:`C(1+|g_0|^{1-\eta-b})` when
   :math:`\eta+b\ne1`, and a logarithm at equality.
   Its :math:`Q`-th power integrates in the constant
   coefficient by :math:`Q(\eta+b-1)_+<1`.
   Near a double zero at the endpoint the leading coefficient
   stays nonzero. On a dyadic shell
   :math:`r\asymp\max(|g_1|,\sqrt{|g_0|})`,
   scale :math:`x=r z`. The normalized polynomial has
   at most a simple zero at zero and the preceding
   coefficient average applies uniformly. The outer integral
   uses :math:`|g(x)|\gtrsim x^2` and costs at most
   :math:`C(1+r^{2-3\eta})` up to a logarithm.
   The inner integral has this same power times the
   normalized integral. The coefficient volume is
   :math:`O(r^3)`, and summation follows from
   :math:`Q(3\eta-2)_+<3`.
   The estimates are uniform on compact families with the
   indicated coefficient bounds. At non-endpoint zeros the
   unweighted quadratic bound applies since :math:`b<1/2`.

   **Projection estimates on truncated strips.**
   Use the charts of
   :prf:ref:`thm-fifth-degree-eight-sites-without-corners`.
   On interior boxes their normalized inverse moments are
   bounded by :math:`C\delta^{-b}`, with
   :math:`\delta=\max_j|g_j|` in a square chart.
   The anchor density contributes an order
   :math:`\delta^{-3/2}` factor up to angular
   logarithms. Since :math:`mb<3/2`, the radial bound sums.

   Where the tangent quadratic coefficient on a side strip
   is nonzero, integrate in the tangent variable first.
   This gives the one-variable weighted integral above.
   On dyadic shells of :math:`\delta` the normalized
   coefficient average is bounded by the angular estimate.
   Hölder with :math:`Q>m` absorbs the angular logarithms of
   the anchor density. The radial powers are the same as on
   the interior. A tangent derivative bounded away from zero
   gives a uniform bound directly.

   Near a simple factor equal to a side equation, use
   restriction-coefficient shells of radius :math:`r` as
   in the untrimmed proof. The bound on a strip is
   :math:`C r^{1-2\eta}` times the normalized integral of
   a quadratic to power :math:`-(2\eta-1)`. That
   normalized integral has a bounded :math:`Q`-moment:
   near a double zero, completing the square gives a
   negative power of the free constant with order
   :math:`Q(2\eta-3/2)_+<1`, up to a logarithm.
   The coefficient volume is :math:`O(r^3)`, giving
   summability by :math:`Q(2\eta-1)<3`.

   Near a crossing on the side, the same restriction
   scaling gives :math:`r^{1-2\eta}` times an integral
   on a bounded normalized strip. The scaled conic
   :math:`z(r A z+B y+C)+Q_2y^2+Q_1 y+Q_0`
   has uniformly indefinite Hessian and a nonzero
   tangent restriction on :math:`z=0`. When that
   restriction has a double root, the tangent quadratic
   coefficient :math:`Q_2` is bounded away from zero.
   Completing the square in :math:`y` gives a
   quadratic in :math:`z` with nonzero leading
   coefficient. Its linear and constant terms are free
   because they are shifts of :math:`C,Q_0` with all
   other coefficients fixed. Applying the one-variable
   angular estimate in those two coefficients gives a
   bounded normalized :math:`Q`-moment. On the rest of
   the normalized strip, use the regular tangential bound
   near the side or the indefinite Hessian bound away
   from it. Coefficient shells again sum because the
   :math:`Q`-power cost is :math:`r^{Q(1-2\eta)}`
   and the restriction-coefficient volume is
   :math:`O(r^3)`. Both kinds of side-factor estimates
   pair with the anchor density by Hölder, since the
   reference conics here are nonrepeated.

   **Scaling at a squared side equation.**
   Use the normalized one-side strips in
   :prf:ref:`thm-fifth-degree-eight-sites-without-corners`.
   The normalized conic stays away from the squared
   equation of the weighted side. The two other barycentric
   factors are bounded below on the truncated near-side strip,
   so the normalized estimates just proved apply uniformly.
   The coefficient volume times density scales as
   :math:`r^5`, and the projection integral scales as
   :math:`r^{1-3\eta}` times a normalized integral with
   bounded :math:`m`-moment. The shell contribution
   :math:`r^{5+m(1-3\eta)}` sums by the choice of
   :math:`\eta`. All side boxes and interior boxes now
   give a finite :math:`m`-moment of the projection
   integral under the five-anchor law. The anchor argument
   gives a risk-tail bound with power :math:`m\eta/2`.
   Letting :math:`\eta` approach its endpoint proves
   the upper ranges. Bounded densities transfer the
   sufficient range by comparison of joint distributions.

The replay checks the angular exponents with rational arithmetic
and compares conditional-risk quantiles under the two sampling laws.

.. code-block:: console

   python -m tools.risk_research.fifth_degree_trimmed_exact_cutoffs_demo
