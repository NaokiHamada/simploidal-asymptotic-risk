Repeat depth for estimating spectral rotations
==============================================

The previous chapter treats uncertainty in eigenvalue magnitudes and
gives root-covariance guarantees at bounded rank. To isolate the cost
of estimating orientations at arbitrary rank, consider Gaussian
latent vectors in a known orthogonal decomposition into two-dimensional
planes, with one unknown rotation in each plane. The two latent
variances in plane :math:`j` are supplied as :math:`a_j>b_j\ge0`.
The latent vectors are independent between sites. Reading errors are
independent Gaussian with known covariance :math:`\sigma^2 I`,
where :math:`\sigma^2>0`. A reading measures all planes and a
predetermined schedule takes :math:`m\in\{1,\ldots,M\}` readings per
site. The total reading budget is :math:`N`.

In one plane, let :math:`P_\theta` be the orthogonal projector onto the
line at angle :math:`\theta`, and write :math:`g=a-b` and
:math:`h=\sqrt a-\sqrt b`. The loss for estimating the latent
covariance square root :math:`\sqrt b I+hP_\theta` is squared
Frobenius error. Define

.. math::

   q_j(m)=\frac{(a_j-b_j)^2}
                  {(a_j+\sigma^2/m)(b_j+\sigma^2/m)}.

For Gaussian data, eigenvector information in one rotation direction
has the squared covariance gap divided by the product of the two
observed eigenvalues. This is also the information factor in
`Wahl's invariant PCA bounds`_. Here the observed eigenvalues depend
on the site depth, which can be chosen before acquisition.

.. _Wahl's invariant PCA bounds: https://arxiv.org/abs/2005.06869

.. prf:theorem:: Predetermined design for independent spectral rotations
   :label: thm-spectral-rotation-depth

   For :math:`N\ge8`, the minimax summed root-covariance risk over
   predetermined schedules and their estimators is within universal
   constant factors of

   .. math::

      \min_{\substack{x_m\in\mathbb Z_{\ge0}\\\sum_m m x_m\le N}}
         \sum_j\frac{(\sqrt{a_j}-\sqrt{b_j})^2}
                        {1+\sum_m x_m q_j(m)}.

   The constants are uniform in the number of planes, their supplied
   spectra, the noise variance, and the repeat cap. The upper bound
   can use groups of eight independent sites with common depth within
   each group.

.. prf:proof::

   Gaussian within-site residuals are independent of the mean and
   carry no rotation information. At depth :math:`m` the site mean
   has covariance :math:`B I+gP_\theta`, with
   :math:`A=a+\sigma^2/m` and :math:`B=b+\sigma^2/m`. The
   Gaussian relative entropy between angles separated by
   :math:`\delta` is exactly
   :math:`q(m)\sin^2(\delta)/2`: determinants agree, and the inverse
   is :math:`B^{-1} I-gP_\theta/(AB)`. The two covariance square
   roots are separated by squared Frobenius distance
   :math:`2h^2\sin^2(\delta)`.

   For any fixed schedule, independent sites add their entropies.
   Take two angles per plane with
   :math:`\sin^2(\delta_j)=c/(1+\sum_m x_m q_j(m))` for a small
   universal constant :math:`c>0`. Use the uniform product prior
   over these pairs. Comparing signs in a single plane leaves
   all other observation laws unchanged, so the two-point testing
   bound applies in every plane. Orthogonal blocks contribute
   additively to squared loss. This proves the lower objective
   for the fixed schedule. If a predetermined schedule is
   randomized independently of the parameter, average its risks
   over the independent uniform angular prior instead. For each
   plane and each realized schedule, integrate the two-point bound
   over the starting angle. The shifted angle preserves its prior.
   Thus the same lower bound holds for randomized schedules after
   taking the minimum over feasible deterministic counts.

   For the upper bound, consider eight site means at a common
   depth. Use coordinates in the plane and identify the true
   line with :math:`v_\theta=(\cos(2\theta),\sin(2\theta))`. For
   bounded :math:`q=A/B+B/A-2`, the sample-mean vector of
   :math:`(X_1^2-X_2^2,2X_1X_2)/g` is unbiased for
   :math:`v_\theta` and has total variance of order at most
   :math:`1/q`. Indeed its squared fluctuation is rotation-invariant,
   and at :math:`\theta=0` the numerator has total variance
   :math:`2(A+B)^2` per site. When :math:`q` is bounded,
   :math:`(A+B)^2/(AB)=q+4` is bounded.

   For sufficiently large :math:`q`, use the leading line of the
   sample second-moment matrix and its doubled-angle unit vector
   :math:`\widehat v`. At true angle zero the two diagonal entries
   of the unnormalized matrix are :math:`AU` and :math:`BV`,
   where :math:`U,V` are independent chi-squares with eight degrees
   of freedom. Write :math:`C` for its off-diagonal entry. On
   :math:`BV\le AU/2`, the eigenvector formula bounds squared
   sine error by :math:`4C^2/(AU)^2`. Conditional on the first
   coordinate values, :math:`C` is centered with variance
   :math:`ABU`. The expectation of the bound is thus at most
   :math:`4(B/A)\mathbb E[1/U]`. The complementary event has
   probability at most :math:`2(B/A)\mathbb E[V/U]` by Markov's
   inequality. Both expectations are finite constants, so the
   squared sine risk is :math:`O(B/A)=O(1/q)`.

   Rotation and reflection equivariance give
   :math:`\mathbb E\widehat v=\rho v_\theta`, where :math:`\rho`
   depends on :math:`A/B` alone. Since
   :math:`1-\rho=2\mathbb E\sin^2(\widehat\theta-\theta)`,
   a universal high-contrast threshold ensures :math:`\rho\ge1/2`.
   Dividing by this known factor gives an unbiased vector with total
   variance at most order :math:`1/q` also at high contrast. Together
   the two constructions supply such a vector for every block.

   Average the independent block vectors with weights :math:`q`.
   In each plane the variance is at most a constant divided by the
   sum of the block weights. For small total weight output the
   midpoint of the covariance-root orbit. In either case the
   squared Frobenius risk is at most order
   :math:`h^2/(1+\sum_{\rm blocks}q)`: the affine map from the
   doubled-angle vector to the covariance root multiplies squared
   Euclidean distance by :math:`h^2/2`. Projecting the vector onto
   the closed unit disk, if necessary, gives a positive semidefinite
   root estimate and can only decrease the loss.

   To convert any integer schedule to blocks, split each site at
   depth :math:`m\ge8` into eight new sites at depth
   :math:`\lfloor m/8\rfloor`. Because
   :math:`q(m)=g^2 m^2/((am+\sigma^2)(bm+\sigma^2))`, decreasing
   depth by a factor of at most sixteen loses at most a factor
   :math:`16^2` in all information weights. Pool the raw cost of
   all sites at depths below eight and take as many depth-one
   blocks as this buys. When the pooled cost is at least eight,
   their block weights cover a fixed fraction of the original
   low-depth weights, since :math:`q(m)\le49q(1)` there. When that
   cost is smaller and a high-depth block exists, monotonicity
   lets its weight cover the missing low-depth contribution up
   to a universal factor. If only the small pooled cost exists,
   use one depth-one block, which is affordable since :math:`N\ge8`.
   The grouped schedule remains within the repeat cap and total
   budget and preserves the objective up to universal constants.

Depth choice in one plane
-------------------------

For a single plane the information per raw reading is

.. math::

   \frac{q(m)}{m}=\frac{(a-b)^2m}{(am+\sigma^2)(bm+\sigma^2)}.

When :math:`b>0`, its derivative has the sign of
:math:`\sigma^4-abm^2`. The optimal continuous depth is
:math:`\sigma^2/\sqrt{ab}` clipped to the available interval,
and the best integer depth is a neighboring integer. When :math:`b=0`,
the efficiency increases with depth toward :math:`a/\sigma^2`, so
the best feasible depth for this efficiency criterion is the cap.
For any hard budget with at least eight readings, a single common
depth gives the same order as the one-plane optimum. To see this,
maximize the efficiency over integers at most
:math:`\min(M,N)`, then use
:math:`\lfloor N/m\rfloor` sites of the chosen depth in the
schedule before constructing blocks. The floor costs at most a
factor two in total information. Constructing blocks for this
single-depth schedule also uses a common depth, either
:math:`\lfloor m/8\rfloor` or one.

In particular, the preferred depth for distinguishing two nonzero
directions is governed by their geometric-mean variance. The cost
of learning a small scalar variance and the cost of discriminating
between it and a larger neighboring variance can therefore favor
different depths. When both variances are supplied, the angular
objective adds information across depths before inverting it.
Unknown planes and adaptive allocations are outside the theorem's
scope.


Concentrating the budget at one site
------------------------------------

The lower objective for a fixed schedule may be loose when a single
site carries almost all its angular information. In one plane at
one site, with observed eigenvalues :math:`A>B>0`, a rotation-equivariant
estimator constrained to the latent root orbit has exact minimax risk

.. math::

   2h^2\frac{\sqrt B}{\sqrt A+\sqrt B}.

With the uniform angular prior the posterior density of the doubled
angle is proportional to the exponential of a positive multiple of
its cosine about the observed line. Its mean points along the observed
line by reflection and unimodality. Hence the Bayes action constrained
to the orbit is the projector onto the observed site mean. It has
constant risk in the true orientation by rotation equivariance.
In the true eigenbasis the squared sine error is
:math:`B Z_2^2/(A Z_1^2+B Z_2^2)` for two independent standard normals.
Integrating their uniform polar angle gives
:math:`\sqrt B/(\sqrt A+\sqrt B)`. For example, the substitution
:math:`u=\tan(\phi)` in the first quadrant reduces the average to

.. math::

   \frac{2}{\pi}\int_0^\infty
     \frac{B u^2}{(A+B u^2)(1+u^2)}\,du
       =\frac{\sqrt B}{\sqrt A+\sqrt B}.

Allowing an arbitrary covariance-root estimate changes the risk
by at most a factor two. Conditionally on the observed mean, if
the doubled-angle posterior mean has length :math:`\rho\in[0,1]`,
the Bayes risk divided by :math:`h^2/2` is
:math:`1-\rho^2` for an arbitrary estimate and :math:`2(1-\rho)`
for the constrained estimate. Thus at high contrast the one-site
risk is of order :math:`h^2/\sqrt q`. The bound from summed
relative entropy alone is of order :math:`h^2/q`. Splitting some
deep sites into independent sites in the theorem prevents this
loss from concentration at one site.
