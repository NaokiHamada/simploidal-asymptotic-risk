Quintic risk moments under Dirichlet sampling
==============================================

.. prf:theorem:: Dirichlet moment bounds and sharp regimes
   :label: thm-fifth-degree-weak-dirichlet-exact-cutoffs

   Use the exact-boundary quintic model of
   :prf:ref:`thm-fifth-degree-uniform-exact-all-counts`.
   Suppose the independent interior sites have densities
   bounded above and below by positive multiples of a common
   Dirichlet density with parameters :math:`\kappa_i\ge1`. Write
   :math:`\kappa_{\min}=\min_i\kappa_i` and
   :math:`\beta=\min_{i<j}(\kappa_i+\kappa_j)`.
   For :math:`n\ge6` and :math:`m=n-5`, define

   .. math::
      s_{\mathrm{lower}}=\min\left\{
         \frac m2,\frac{1+m\beta}{6},
         \frac{7/2+m\beta}{8},\frac{\kappa_{\min} n}{6}
      \right\}.

   The risk moment of positive order :math:`s` is finite for
   :math:`s<\min\{s_{\mathrm{lower}},m/4+1/2\}` and
   diverges for :math:`s\ge s_{\mathrm{lower}}`. The upper
   density bounds suffice for the finiteness result.

   If every parameter is at most :math:`21/20`, the range is
   exactly :math:`0<s<s_{\mathrm{lower}}`.
   In that box the cutoff is :math:`1/2` at six
   readings, :math:`(1+m\beta)/6` at seven and eight,
   :math:`(7/2+4\beta)/8` at nine, and
   :math:`\kappa_{\min}n/6` from ten onward.

   More generally, if :math:`\kappa_{\min}<3/2`,
   :math:`n\ge10`, and
   :math:`(3/2-\kappa_{\min})(n-5)\ge5\kappa_{\min}-3`,
   the exact cutoff is :math:`\kappa_{\min}n/6`.
   For example, any fixed Dirichlet law with smallest
   parameter :math:`5/4` has this cutoff from eighteen readings.

.. prf:proof::

   Constants in the comparison can depend on the parameters and
   the number of sites. Write :math:`\lambda_i` for the barycentric
   coordinates, :math:`P=\lambda_1\lambda_2\lambda_3`, and
   :math:`W=\prod_i\lambda_i^{\kappa_i-1}`. Use
   :math:`I_\eta=\int W|Ph|^{-\eta}` for the conditional
   projection integral. The five-anchor density away from side
   squares is bounded by a multiple of its uniform-design
   bound since the sampling densities are bounded.

   **Corner and side lower bounds.**
   The two corner configurations of
   :prf:ref:`thm-fifth-degree-uniform-exact-all-counts`
   use five anchors in a compact interior set. Hence their
   anchor probabilities still have lower bounds of order
   :math:`t` and :math:`t^{7/2}`, respectively.
   A remaining site in the corner square bounded by sides
   :math:`i,j` has probability at least a constant times
   :math:`t^{\kappa_i+\kappa_j}`. The risk orders
   :math:`t^{-6}` and :math:`t^{-8}` are unchanged.
   Choosing a corner that attains :math:`\beta` gives
   the second and third exponents. In a strip near a side which
   attains :math:`\kappa_{\min}`, choose the other barycentric
   coordinates in fixed interior intervals along the side. Each
   site costs probability of order :math:`t^{\kappa_{\min}}`,
   and the side-square direction gives risk at least
   :math:`c t^{-6}`. The regular interior conic construction
   in :prf:ref:`thm-finite-design-higher-degree-proper-moment-bounds`
   gives exponent :math:`m/2`, since the interior density is
   bounded below there. Tail integration gives divergence
   including equality at the minimum of these exponents.

   **Integrability away from side squares.**
   Take :math:`m\eta/2<\min\{s_{\mathrm{lower}},m/4+1/2\}`.
   If :math:`\eta<1/2`,
   the uniform subcritical bound of
   :prf:ref:`thm-fifth-degree-nine-uniform-sites` applies
   by :math:`W\le1`. If :math:`\eta>1/2`, put
   :math:`b=\eta-1/2` and choose :math:`Q>m` sufficiently
   close to :math:`m`. The constraint
   :math:`m\eta/2<m/4+1/2` gives :math:`mb<1`,
   allowing :math:`Qb<1`.

   On interior and one-side boxes all upper estimates of
   :prf:ref:`thm-fifth-degree-uniform-exact-all-counts`
   hold with :math:`W\le1`. Their radial and angular
   conditions are implied by :math:`Qb<1`, since the
   simple side-factor scale needs
   :math:`Q(2\eta-1)<2` even when only two restriction
   coefficients are free. In the corner strips of radius
   :math:`t`, insert the weight at the scaling step.
   The local parameter sum :math:`\beta_{ij}=\kappa_i+\kappa_j`
   replaces the site-volume exponent two by
   :math:`\beta_{ij}`. The normalized integrals can again
   use the unweighted bounds, because the additional powers
   of the normalized inward coordinates are nonnegative.
   The resulting site factors in the constant, weak-gradient
   and strong-gradient regions are

   .. math::
      t^{\beta_{ij}-2\eta}|c|^{-\eta},\qquad
      t^{\beta_{ij}-4\eta},\qquad
      t^{\beta_{ij}-3\eta}a^{-\eta}.

   All coefficient-volume and density estimates are the
   same as in the uniform case. In the nonrepeated case
   the sums use the strictly positive powers
   :math:`4+Q(\beta_{ij}-4\eta)`,
   :math:`1+Q(\beta_{ij}-3\eta)`, and
   :math:`Q(\beta_{ij}-2\eta)`. In the repeated case
   the corresponding powers are
   :math:`7/2+m(\beta_{ij}-4\eta)`,
   :math:`1+m(\beta_{ij}-3\eta)`, and
   :math:`m(\beta_{ij}-2\eta)`. These are positive
   by the cutoff constraints and :math:`\beta_{ij}\ge\beta\ge2`.
   Hence the :math:`m` moment of the projection integral
   is finite away from side squares, and the same estimates
   apply uniformly to the normalized angular strips near them.

   **Scaling at a square of a side.**
   Take a coefficient shell of radius :math:`r` near
   the square of side :math:`i`, with inward coordinate
   :math:`x=\lambda_i`. Every anchor of a conic on that
   shell has :math:`x\le6r` because the square-chart
   conic is separated from zero above that distance.
   Consequently, on the preimage of the coefficient shell,
   the joint anchor density is at most
   :math:`C r^{5(\kappa_i-1)}` times the uniform
   joint density. The same factor bounds the pushed-forward
   coefficient density relative to the uniform bound.
   Together with the coefficient-volume and uniform density
   factors :math:`r^8` and :math:`r^{-3}`, this yields
   :math:`r^{5\kappa_i}` times the angular density envelope.

   In the inner strip use :math:`x=rz`. The factor
   :math:`x^{\kappa_i-1}` in the density changes the
   site integral factor to :math:`r^{\kappa_i-3\eta}`.
   The normalized domain and other two barycentric
   coordinates vary over the same compact families as in
   the uniform calculation. Above :math:`6r`, the conic
   is bounded below by :math:`c x^2`. Integrating the other
   coordinate first then bounds the integral by
   :math:`C\int_{6r}^1 x^{\kappa_i-1-3\eta}
   (1-x)^{1-2\eta}\,dx`. This is bounded by a constant
   times :math:`1+r^{\kappa_i-3\eta}`, with an
   additional logarithm only at equality. The full
   shell bound therefore has exponent
   :math:`5\kappa_i+m\min(0,\kappa_i-3\eta)`,
   positive since :math:`3m\eta<\kappa_{\min}n`.
   Summing these shells and applying the anchor argument
   proves finite moments of every order below the
   sufficient bound. Exponents approaching the cutoff may
   be chosen to avoid :math:`\eta=1/2`.

   **Sharp regimes.**
   In the parameter box, at the lower-bound cutoff the
   requirement :math:`mb<1` is satisfied by approaching
   the cutoff from below. For :math:`m=1,2` this follows
   from :math:`\eta<1`. For :math:`m=3` use
   :math:`\eta<(\beta+1/3)/3` and for :math:`m=4`
   use :math:`\eta<(\beta+7/8)/4`, with
   :math:`\beta\le21/10`. For :math:`m\ge5` use
   :math:`\eta<\kappa_{\min}(m+5)/(3m)`, which gives
   :math:`mb<(35-3m)/20\le1`.
   To identify the active term in the box, compare the
   four terms in :math:`s_{\mathrm{lower}}`. For
   :math:`m=1` the regular-conic bound is smallest.
   For :math:`m=2,3` use :math:`2\le\beta\le21/10`
   to see that the nonrepeated corner controls the cutoff.
   For :math:`m=4` use :math:`\beta\le\kappa_{\min}+21/20`
   to compare the repeated corner with the side strip.
   For :math:`m\ge5` the side bound is smallest:
   :math:`\beta\ge2\kappa_{\min}` and
   :math:`\kappa_{\min}\le21/20` give this comparison,
   including the tie between side and repeated corner
   for ten sites at the symmetric upper endpoint.

   Outside the box, the stated inequality for :math:`n\ge10`
   is precisely :math:`\kappa_{\min}n/6\le m/4+1/2`.
   Since :math:`\beta\ge2\kappa_{\min}` and
   :math:`m\ge5`, the side cutoff is below the regular
   conic and simple corner cutoffs for
   :math:`\kappa_{\min}<3/2`. Comparison with the repeated
   corner reduces to :math:`4\kappa_{\min}(10-m)\le21`.
   This holds directly at :math:`m\ge7`, and for
   :math:`m=5,6` it follows from
   :math:`\kappa_{\min}\le(3m/2+3)/(m+5)`.
   The side cutoff is therefore sharp under the stated
   inequality.

Sample counts with Beta edge designs
------------------------------------

For a fitted quintic triangle, take independent designs with
interior Dirichlet parameters and edge Beta parameters all equal
to :math:`21/20`, with one reading at each vertex. By
:prf:ref:`thm-finite-design-beta-interval-moments` an edge with
:math:`k\ge4` readings has a finite moment of order :math:`s`
exactly when :math:`21k/20>8s` and :math:`k-1>6s`.
The facewise criterion then gives eight readings per edge
and eight in the interior for a finite mean, using 35 readings
in total. For a finite second moment the counts are sixteen
per edge and twelve in the interior, using 63 readings.
Both counts are minimum for these sampling laws.

The replay checks symmetric and asymmetric cutoff examples with
rational arithmetic and numerically verifies the probability scaling
of a side strip and corner square under a Dirichlet density.
For shapes :math:`(5/4,3/2,3/2)` it also computes exact side
strip probabilities at dyadic widths, using the
:math:`\operatorname{Beta}(5/4,3)` side-coordinate marginal.
The seeded conditional-risk comparisons use 27 sites under those
asymmetric shapes and eight under symmetric shape :math:`13/10`.

.. code-block:: console

   python -m tools.risk_research.fifth_degree_weak_dirichlet_exact_cutoffs_demo
