Product risk when factor proportions vary
=========================================

Use the product setting of
:prf:ref:`thm-risk-repeated-product-dimension`. Fix finitely many
product blocks indexed by :math:`b`. Block :math:`b` has
polynomials :math:`F_b,G_b` as in the repeated-product theorem and
control count :math:`N_b`. In a product with :math:`K` blocks
let :math:`k_b` be the number of blocks of type :math:`b` and
:math:`\alpha_b=k_b/K`. Put

.. math::

   h_b(\theta)=\log\frac{F_b(e^\theta)G_b(e^{-\theta})}{N_b},
   \qquad J(\alpha)=\min_{\theta\in\mathbb R}\sum_b\alpha_b h_b(\theta).

A block has a nonsingleton support when it has at least two active
total dimensions.

.. prf:theorem:: Varying block proportions and the pooling exponent
   :label: thm-risk-varying-product-composition

   Suppose :math:`K\to\infty` and :math:`\alpha\to w`,
   with positive total limiting weight on nonsingleton blocks.
   For :math:`\alpha` near :math:`w` let :math:`\theta_\alpha`
   be the unique minimizer in :math:`J`. Tilt each block law as
   in the repeated-product theorem at :math:`z=e^{\theta_\alpha}`.
   Write :math:`v_F(\alpha),v_G(\alpha)` for the weighted
   averages, with weights :math:`\alpha_b`, of the corresponding
   block variances. Then the dimension allocation satisfies

   .. math::
      :label: risk-varying-product-profile

      \frac{R_{\rm dim}(K)}{R_{\rm all}(K)}
        =C(\alpha)\exp(KJ(\alpha))(1+o(1)),\qquad
      C(\alpha)=\frac{2\sqrt{v_F(\alpha)v_G(\alpha)}}
                           {v_F(\alpha)+v_G(\alpha)}.

   The exponent :math:`J` is concave in the mixture weights.
   Along any direction :math:`d` with :math:`\sum_b d_b=0`
   that stays in the mixture domain, its second derivative is

   .. math::

      D^2J(\alpha)[d,d]
        =-\frac{\bigl(\sum_b d_b h_b'(\theta_\alpha)\bigr)^2}
                    {\sum_b\alpha_b h_b''(\theta_\alpha)}.

.. prf:proof::

   The two coefficient sequences for dimension pooling now
   come from :math:`\prod_b F_b^{k_b}` and
   :math:`\prod_b G_b^{k_b}`. At any :math:`\theta`,
   the tilting identity from
   :prf:ref:`thm-risk-repeated-product-dimension` expresses
   the normalized dimension risk as
   :math:`\exp(\sum_b k_bh_b(\theta))` times the square of
   the overlap of two sum laws. Each sum consists of independent
   tilted block variables, with the count of each type equal to
   :math:`k_b`.

   For each nonsingleton block, :math:`h_b''>0` and
   :math:`h_b'` tends to opposite signed limits as
   :math:`\theta` tends to the two infinities, by the
   endpoint concentration of the tilts. Singleton blocks have
   constant :math:`h_b`. The derivative of
   :math:`\sum_b w_bh_b` thus has its unique zero in a bounded
   interval with strictly opposite endpoint signs. Because the
   block family is finite, the same interval contains all
   :math:`\theta_\alpha` for :math:`\alpha` sufficiently
   close to :math:`w`. Moreover
   :math:`\theta_\alpha\to\theta_w`, by uniform convergence
   of the derivatives there and uniqueness of the zero.
   The first-order condition says that the two sums have
   the same mean. Their variances divided by :math:`K` are
   :math:`v_F(\alpha),v_G(\alpha)` and have positive limits.

   Apply the Fourier proof of the local limit from the
   repeated-block case to these sums. All centered characteristic
   functions have a uniform expansion at zero through the
   quadratic term because the support is uniformly bounded.
   On the scale :math:`K^{-1/2}` their product tends to the
   Gaussian transform with the limiting variance. A positive
   fraction of the variables belongs to a fixed nonsingleton
   type with limiting weight positive. Its tilted variances stay
   bounded away from zero and its support has span one. Thus
   the product has a uniform Gaussian upper bound on the
   scaled central interval and an exponentially small bound
   away from zero. Inversion gives the local limit uniformly
   in the integer sum, centered by its actual mean. The overlap
   argument using Riemann sums and Chebyshev tails then gives
   the prefactor evaluated at the limiting variances. Replacing
   these by :math:`v_F(\alpha),v_G(\alpha)` preserves its
   relative limit by continuity. This proves
   :eq:`risk-varying-product-profile`.

   The infimum of the affine functions in the definition of
   :math:`J` is concave. Implicit differentiation of the
   first-order condition gives the derivative of
   :math:`\theta_\alpha` in direction :math:`d` as

   .. math::

      -\frac{\sum_b d_b h_b'(\theta_\alpha)}
                   {\sum_b\alpha_b h_b''(\theta_\alpha)}.

   The first derivative of the optimum is
   :math:`\sum_b d_bh_b(\theta_\alpha)`. Differentiating it
   gives the stated second derivative. These formulas extend
   to feasible one-sided directions at a boundary with positive
   weight on nonsingleton blocks by the same local implicit
   function argument.

.. prf:example:: Two composition crossovers
   :label: ex-risk-varying-product-two-crossovers

   Use the quadratic segment and the cubic simplex with eleven
   vertices from :prf:ref:`ex-risk-repeated-product-two-pure-winners`.
   Write :math:`p` for the proportion of quadratic segments.
   There are exactly two zeros of :math:`J(p)`. They satisfy

   .. math::

      0.033878<p_-<0.033880,\qquad
      0.952487<p_+<0.952489.

   For limiting proportions between the roots, dimension fitting
   loses to all-at-once fitting. For limiting proportions strictly
   outside that interval it wins. Shape fitting wins for every
   mixture and every positive block count. The root enclosures
   use finite rational evaluations.

   Put :math:`\nu_\pm(K)=Kp_\pm-\log C(p_\pm)/J'(p_\pm)`.
   Let :math:`k_{\min}(K),k_{\max}(K)` be the first and last
   strictly losing integer segment counts among :math:`K` blocks.
   For each fixed :math:`\varepsilon>0` and all sufficiently
   large :math:`K` they satisfy

   .. math::

      \begin{aligned}
      \lfloor\nu_-(K)-\varepsilon\rfloor+1
         &\leq k_{\min}(K)\leq\lceil\nu_-(K)+\varepsilon\rceil,\\
      \lfloor\nu_+(K)-\varepsilon\rfloor
         &\leq k_{\max}(K)\leq\lceil\nu_+(K)+\varepsilon\rceil-1.
      \end{aligned}

.. prf:proof::

   **Strict concavity and the signs.** In order of type,
   with the segment first, the polynomials are

   .. math::

      \begin{aligned}
       F_1(z)&=2+z, &G_1(z)&=\tfrac14+z,&N_1&=3,\\
       F_2(z)&=11+55z+165z^2,
          &G_2(z)&=\tfrac{29}{546}+\tfrac{475}{728}z
                        +\tfrac{15}{26}z^2,&N_2&=286.
      \end{aligned}

   The pure segment optimum is at :math:`z=\sqrt8`.
   For the cubic type, the derivative of :math:`h_2` is
   positive at :math:`z=1` by direct rational comparison, so its
   optimum is below one. In every strict mixture the common
   tilt is strictly between the two pure tilts. Thus
   :math:`h_1'` and :math:`h_2'` have opposite signs there.
   The second-derivative formula makes :math:`J` strictly
   concave on :math:`(0,1)`. The pure signs are negative
   and the equal-mixture sign is positive by
   :prf:ref:`ex-risk-repeated-product-two-pure-winners`.
   Hence there are two simple roots with
   :math:`J'(p_-)>0>J'(p_+)`, and the signs on each
   interval follow.
   For shape allocation, the one-block optimum is at most
   its minimum tilted product by
   :prf:ref:`thm-risk-repeated-product-dimension`.
   Those minima are strictly below the all-at-once risks for
   both pure types. The exact product formula for shape risk
   then gives strict victory for every mixture.

   **Certify the root intervals.** For a positive rational
   :math:`z` between the pure tilts write
   :math:`d_i=h_i'(\log z)`. These derivatives are rational
   weighted means of the polynomial degrees, with the
   :math:`G_i` means subtracted from the :math:`F_i` means.
   The unique proportion for which this tilt is optimal is
   :math:`p(z)=d_2/(d_2-d_1)`. The following endpoints give
   the indicated enclosures and signs.

   .. list-table::
      :header-rows: 1

      * - Tilt :math:`z`
        - Enclosure of :math:`p(z)`
        - Sign of :math:`J(p(z))`
      * - 0.704599
        - (0.033878, 0.033879)
        - Negative
      * - 0.704600
        - (0.033879, 0.033880)
        - Positive
      * - 2.608058
        - (0.952487, 0.952488)
        - Positive
      * - 2.608060
        - (0.952488, 0.952489)
        - Negative

   To reproduce the signs, for each argument :math:`x`
   of a logarithm in
   :math:`p(z)h_1(\log z)+(1-p(z))h_2(\log z)`
   put :math:`t=(x-1)/(x+1)`. Use the partial
   sum :math:`2\sum_{j=0}^{19}t^{2j+1}/(2j+1)`
   and absolute error bound
   :math:`2|t|^{41}/(41(1-t^2))` from the geometric
   tail. Substitution with rational arithmetic gives
   the four strict signs. This places both roots in the
   stated intervals.

   **Locate the finite-count crossings.** At either root
   :math:`p_0`, for integer counts with bounded difference
   from :math:`Kp_0`, Taylor expansion of
   :eq:`risk-varying-product-profile` gives

   .. math::

      \log\frac{R_{\rm dim}(K)}{R_{\rm all}(K)}
         =J'(p_0)(k-Kp_0)+\log C(p_0)+o(1)

   uniformly on those offsets. The explicit logarithmic
   main term at :math:`k=\nu_\pm(K)\pm\varepsilon`
   tends to the signed value
   :math:`\pm J'(p_\pm)\varepsilon`. In a fixed
   neighborhood of either root the main term
   :math:`KJ(p)+\log C(p)` is strictly monotone in
   the direction of that derivative for large :math:`K`.
   The relative error in
   :eq:`risk-varying-product-profile` is uniform there
   by the compact-neighborhood local limit proof. Away
   from the two neighborhoods, the strict limiting signs
   hold uniformly for the discrete proportions by a
   subsequence compactness argument. This guarantees that
   all counts below the lower bracket and above the upper
   bracket win, and supplies a strict loss at each claimed
   inner integer endpoint. The two brackets follow.
