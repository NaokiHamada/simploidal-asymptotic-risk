Dimension allocation on repeated products
=========================================

Use the product Bernstein model and uniform product measures of
:prf:ref:`thm-skeleton-product-risk`. Fix a block of simplex
factors and repeat it :math:`k` times, with the sample-size limit
taken at each fixed :math:`k`. For a factor :math:`i` in the
block, let :math:`f_{i,r}` and :math:`a^{(i)}_r` be its
active face counts and normalized simplex coefficients. Define

.. math::

   F_i(z)=\sum_r f_{i,r}z^r,\qquad
   G_i(z)=\sum_r (a^{(i)}_r/f_{i,r})z^r,\qquad
   F=\prod_i F_i,\quad G=\prod_i G_i.

Let :math:`R_{\rm dim}(k)` and :math:`R_{\rm shape}(k)` be the
optimal normalized risk when allocation is by total dimension
or by shape, respectively.

.. prf:theorem:: Repeated-product risk and the dimension allocation penalty
   :label: thm-risk-repeated-product-dimension

   If at least one factor has at least two active dimensions, there is a
   unique :math:`z_*>0` minimizing :math:`F(z)G(z^{-1})`.
   Put :math:`L=F(z_*)G(z_*^{-1})`. The distributions with
   probability generating polynomials

   .. math::

      \frac{F(z_* z)}{F(z_*)},\qquad
      \frac{G(z_*^{-1} z)}{G(z_*^{-1})}

   have the same mean :math:`\mu` and strictly positive
   variances :math:`\sigma_F^2,\sigma_G^2`. Then

   .. math::

      R_{\rm dim}(k)
        = L^k\,\frac{2\sigma_F\sigma_G}{\sigma_F^2+\sigma_G^2}
                  (1+o(1)).

   Under the optimal dimension allocation, the total dimension
   centered by :math:`k\mu` and divided by :math:`\sqrt k`
   converges in distribution to a centered normal law with variance
   :math:`2\sigma_F^2\sigma_G^2/(\sigma_F^2+\sigma_G^2)`.

   Also,

   .. math::

      R_{\rm shape}(k)
        =\left(\prod_i\left(\sum_r\sqrt{a^{(i)}_r}\right)^2\right)^k,
      \qquad
      L\geq\prod_i\left(\sum_r\sqrt{a^{(i)}_r}\right)^2.

   Equality in the bound for :math:`L` holds exactly when there are
   constants :math:`C_i>0` and a common :math:`z>0` such that

   .. math::

      \frac{a^{(i)}_r}{f_{i,r}^2}=C_i z^{2r}

   on each factor's active dimensions. In the equality case the two
   risks agree at every :math:`k`. In the other case they differ
   for every :math:`k\geq2` and their ratio grows exponentially.
   If each factor has one active dimension, the two risks agree
   and are exact powers of the one-block risk.

   In the nonsingleton case, let :math:`N_{\rm block}` be the
   one-block control count. The risk ratio to uniform all-at-once
   fitting has exponential base :math:`L/N_{\rm block}` under dimension allocation.
   When :math:`L=N_{\rm block}` it is at most one at every
   :math:`k`, with equality exactly when the tilted block laws
   coincide.

.. prf:proof::

   **Exact pooling identity.** For total dimension :math:`m`,
   the two factors of the coefficient in
   :eq:`skeleton-product-coefficients` are
   :math:`[z^m]F(z)^k` and :math:`[z^m]G(z)^k`.
   For any :math:`z_0>0`, tilt the first coefficients by
   :math:`z_0^m` and the second by :math:`z_0^{-m}`
   and normalize each. Let :math:`p_k,q_k` be the
   resulting probability masses. They are the laws of sums
   of :math:`k` independent copies from the two tilted
   block laws. The optimal risk satisfies the exact identity

   .. math::

      R_{\rm dim}(k)=[F(z_0)G(z_0^{-1})]^k
             \left(\sum_m\sqrt{p_k(m)q_k(m)}\right)^2.

   The minimizing allocation weights over total dimensions are
   proportional to :math:`\sqrt{p_k(m)q_k(m)}`.

   **Choose the common center.** Write :math:`z_0=e^\theta`.
   The derivative of :math:`\log F(e^\theta)+\log G(e^{-\theta})`
   is the first tilted mean minus the second. The second
   derivative is the sum of the tilted variances and is
   strictly positive in the stated case. The derivative is
   negative as :math:`\theta\to-\infty` and positive as
   :math:`\theta\to+\infty`, because both blocks have the
   same nonsingleton support and the tilts concentrate at
   its opposite endpoints. This gives the unique minimizer
   and the common mean. The two supports are contiguous
   integer intervals, since the factor supports are
   contiguous and their coefficients are positive there.

   **Compute the affinity limit.** For either tilted block
   law with variance :math:`\sigma^2>0`, the local normal
   limit on the integer lattice gives

   .. math::

      \sqrt{k}\,p_k(m)=\phi_\sigma((m-k\mu)/\sqrt k)+o(1)

   uniformly in :math:`m`, with :math:`\phi_\sigma` the
   centered normal density with variance :math:`\sigma^2`.
   For completeness, Fourier inversion on :math:`[-\pi,\pi]`
   gives this estimate by centering the characteristic function
   and scaling the integration variable by :math:`k^{-1/2}`.
   Near zero the centered characteristic function is
   :math:`1-\sigma^2 t^2/2+O(|t|^3)`, so its scaled
   :math:`k`-th power converges to the Gaussian transform,
   dominated by a Gaussian in the scaled variable. Away from
   zero its modulus has a uniform bound strictly below one
   because the support has lattice span one. In the inversion
   integral the phase indexed by :math:`m` has modulus one,
   so the difference from the corresponding Gaussian inversion
   is bounded uniformly in :math:`m` by the integral of the
   absolute error.

   On every bounded rescaled interval the affinity sum tends
   by Riemann sums to the integral of
   :math:`\sqrt{\phi_{\sigma_F}\phi_{\sigma_G}}` there.
   The omitted tail outside rescaled absolute value
   :math:`b` is bounded by the square root of the product
   of the two tail probabilities. Chebyshev's inequality
   bounds it by :math:`\sigma_F\sigma_G/b^2`.
   Consequently the full limit is

   .. math::

      \int_{\mathbb R}\sqrt{\phi_{\sigma_F}(x)\phi_{\sigma_G}(x)}\,dx
         =\sqrt{\frac{2\sigma_F\sigma_G}{\sigma_F^2+\sigma_G^2}}.

   Normalizing the same product of densities gives the stated
   normal limit for the dimension allocation.

   **Compare with allocation by shape.** The exact shape
   risk is the product of the factor optima by
   :prf:ref:`cor-skeleton-product-shape-ratio`. For each factor,
   Cauchy--Schwarz gives
   :math:`F_i(z)G_i(z^{-1})\geq(\sum_r\sqrt{a_r^{(i)}})^2`.
   Equality holds if and only if
   :math:`f_{i,r}z^r` and
   :math:`(a^{(i)}_r/f_{i,r})z^{-r}`
   are proportional as sequences in :math:`r`.
   The same :math:`z` must work for every factor to give
   equality in the product. Then the two tilted block
   laws coincide and the affinity is one at every
   :math:`k`. Conversely, equality of the two risks at some
   :math:`k\geq2` forces equal traces within each total
   dimension by :prf:ref:`cor-skeleton-product-shape-ratio`.
   For any two factor types, take one occurrence of each in
   distinct copies of the block, which also works for the
   same type. For adjacent active dimensions :math:`r,r+1`
   and :math:`s,s+1` in the two factors, the pairs
   :math:`(r+1,s)` and :math:`(r,s+1)` have equal total
   dimension. Equating their product traces shows that the
   ratio of consecutive factor traces is common across
   all factors and active dimensions. This is exactly the
   geometric condition. When all supports are singletons, the
   single dimension contains a single shape and the
   exact pooling identity gives the stated powers directly.

   Finally the all-at-once risk is :math:`N_{\rm block}^k`.
   Cauchy--Schwarz bounds the affinity by one, with equality
   exactly when the two convolution laws coincide. If their
   generating polynomials raised to the :math:`k`-th power
   coincide, the polynomials themselves agree, since both
   are positive on positive arguments. This gives the
   assertion at equality of the exponential bases.

.. prf:example:: Opposite asymptotic decisions for shape and dimension
   :label: ex-risk-repeated-product-reversal

   Take a block of four cubic triangles and one linear segment.
   For :math:`k` repeated blocks, the normalized risk ratio to
   uniform all-at-once fitting tends to zero under optimal
   shape allocation and tends to infinity under optimal
   dimension allocation.

.. prf:proof::

   A cubic triangle has exact coefficients
   :math:`(41/280,99/28,1)`, face counts :math:`(3,3,1)`
   and all-at-once risk ten. Its shape optimum is less than
   :math:`1089/100`, by bounding the square roots of the
   first two coefficients by :math:`2/5` and :math:`19/10`.
   The linear segment has only one active dimension and risk
   ratio :math:`2/3`. The block shape ratio is consequently
   less than :math:`(1089/1000)^4(2/3)<1`.

   For the triangle, the Laurent coefficients of
   :math:`F_i(z)G_i(z^{-1})` in increasing powers from
   :math:`-2` to :math:`2` are

   .. math::

      3,\quad 183/28,\quad 1311/280,\quad 53/40,\quad 41/840.

   Apply the arithmetic--geometric mean inequality to the
   two pairs of opposite powers. The square roots of the two
   coefficient products exceed :math:`29/10` and :math:`3/8`,
   and the constant coefficient exceeds :math:`14/3`.
   Thus the Laurent polynomial exceeds :math:`56/5` at
   every positive argument. The segment contributes its
   exact constant risk ratio :math:`2/3`. The block's
   dimension exponent divided by its all-at-once risk is
   greater than :math:`(28/25)^4(2/3)>1`.
   The repeated-product theorem gives the claimed limits.

.. prf:example:: A mixture of two winning factor types loses under dimension allocation
   :label: ex-risk-repeated-product-two-pure-winners

   The quadratic segment and the cubic simplex with eleven vertices
   each give a winning family when repeated alone with optimal
   dimension allocation. Repeating a block containing one of each
   instead gives a losing family under dimension allocation.

.. prf:proof::

   The exact simplex coefficients are :math:`(1/2,1)` for the
   segment and :math:`(319/546,26125/728,2475/26)` for the
   cubic simplex. The face counts are :math:`(2,1)` and
   :math:`(11,55,165)`, respectively. Evaluating
   :math:`F_i(z)G_i(z^{-1})` at :math:`z=14/5` for the segment
   gives :math:`102/35<3`. At :math:`z=2/3` for the cubic
   simplex it gives :math:`1231417/4368<286`. The numbers
   three and 286 are the respective all-at-once risks, so both
   pure families have exponential base below one.

   For the mixed block, the coefficients of :math:`F` and
   :math:`G` in increasing order of degree are respectively

   .. math::

      (22,121,385,165),\qquad
      (29/2184,1889/8736,145/182,15/26).

   The constant Laurent coefficient of :math:`F(z)G(z^{-1})`
   is greater than 428. The square roots of the three
   products of opposite Laurent coefficients each exceed
   264, 59 and 5, respectively, by rational comparison
   after squaring. Pairing opposite powers as above gives
   the lower bound :math:`428+2(264+59+5)=1084` for every
   positive argument. This exceeds the block control count
   :math:`3\cdot286=858`, proving the losing limit.

:doc:`skeleton_risk_varying_product_composition` varies the
proportion of these two types and locates both crossovers.
:doc:`skeleton_risk_vector_pooling` shows how grouping by a
separate dimension for each type recovers a winning allocation.
