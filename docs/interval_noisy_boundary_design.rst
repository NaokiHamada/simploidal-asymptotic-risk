Optimal interval sites with noisy endpoint estimates
=====================================================

On a degree-:math:`d` interval with :math:`d\ge2`, estimate the
two endpoint values independently of the interior observations. Use
the affine interpolant of the endpoint values and fit the
:math:`d-1` proper controls by least squares. The interior
coordinates are known, the proper reading errors have a common
variance, and the evaluation law :math:`\mu` is uniform.
Write :math:`P(t)=t(1-t)` and use the proper basis
:math:`a=P(1,t,\ldots,t^{d-2})^\top` and the boundary basis
:math:`b=(1-t,t)^\top`. This gives the same fitted space
as the Bernstein basis with those endpoints fixed.

For a probability design :math:`\xi` with positive definite
proper information, define

.. math::

   M=\int aa^\top\,d\xi,\quad L=\int ab^\top\,d\xi,\quad
   T=M^{-1}L,\quad G=\int aa^\top\,d\mu,\quad
   T_0=G^{-1}\int ab^\top\,d\mu.

The per-unit interior variance coefficient is
:math:`F_0=\operatorname{tr}(GM^{-1})`. Take the covariance
factor of the independent endpoint estimate to be
:math:`\varepsilon\Sigma`, where :math:`\Sigma\succeq0`
is fixed. The centered criterion, after subtracting the common
minimum boundary contribution, is

.. math::

   F_\varepsilon=F_0+
       \varepsilon\left\|G^{1/2}(T-T_0)\Sigma^{1/2}\right\|_F^2.

Completion of the square in the integrated endpoint error gives
this formula as in :doc:`advanced/finite_design_risk`.

The number of optimal sites
---------------------------

.. prf:theorem:: Support size across boundary noise scales
   :label: thm-noisy-interval-boundary-support

   At every finite :math:`\varepsilon\ge0` an optimal
   probability design exists and every optimum uses either
   :math:`d-1` or :math:`d` distinct interior sites. With exact
   endpoints, the optimum is unique and uses :math:`d-1` sites.
   Every optimum still uses :math:`d-1` sites for sufficiently
   small endpoint noise. If :math:`\Sigma` is positive definite,
   every optimum uses :math:`d` sites for sufficiently large
   endpoint noise.

.. prf:proof::

   The attainable moment pairs :math:`(M,L)` have compact
   closure, and bounded :math:`F_0` keeps :math:`M` away
   from singularity. A full-rank finite design gives a finite
   comparison at every noise scale, so a minimizer exists.

   For the unnormalized perturbation by a row at :math:`t`,
   the derivatives of :math:`M,L` are :math:`aa^\top,ab^\top`
   and the derivative of :math:`T` is
   :math:`M^{-1}a(b-T^\top a)^\top`. The resulting derivative is

   .. math::

      D(t)=-a^\top M^{-1}GM^{-1}a
        +2\varepsilon(b-T^\top a)^\top\Sigma
                        (T-T_0)^\top GM^{-1}a.

   Its degree is at most :math:`2d`. Scaling the whole design
   measure leaves :math:`T` unchanged and rescales
   :math:`F_0` inversely, so :math:`\int D\,d\xi=-F_0`.
   A probability perturbation toward :math:`t` has derivative
   :math:`D(t)+F_0`. At an optimum it is nonnegative everywhere
   and zero on the support. At either endpoint it equals
   :math:`F_0>0`. Its interior zeros have even multiplicity.
   There are at most :math:`d` such zeros, while full rank
   needs at least :math:`d-1` sites.

   At zero noise first optimize within designs on :math:`d-1`
   sites. A minimum exists with positive masses and distinct
   interior sites, since any loss of rank makes :math:`F_0`
   diverge. In site-mean coordinates, square-root allocation of
   cardinal energies makes the sensitivity
   :math:`a^\top M^{-1}GM^{-1}a` equal to :math:`F_0` at
   each site. Optimizing the sites makes its derivative zero
   there. Thus the sensitivity deficit is
   :math:`\prod_{j=1}^{d-1}(t-t_j)^2` times a quadratic.
   The quadratic has negative leading coefficient since the
   leading term of the sensitivity is positive. It is positive
   at both endpoints, where the sensitivity vanishes, and
   hence positive throughout the interval by concavity.

   For another full-rank information matrix :math:`N`, the
   Frobenius inner product of :math:`N^{1/2}M^{-1}G^{1/2}`
   and :math:`N^{-1/2}G^{1/2}` equals :math:`F_0`. The
   first squared norm is the average sensitivity of the competing
   design, bounded above by :math:`F_0`, and the second is its
   interior coefficient. Equality requires support on the selected
   sites, where the masses are unique. This proves uniqueness.

   As :math:`\varepsilon\to0`, all optimal moment pairs
   approach those of the unique exact-boundary design by
   compactness and comparison with that design. The directional
   polynomial and its derivatives converge uniformly. At
   exact-boundary parameters the deficit is positive away from
   the selected sites and has strictly positive second derivative
   at them. For sufficiently small noise, every zero lies in one
   of their neighborhoods and the directional polynomial is
   strictly convex on each. A nonnegative strictly convex function
   has at most one interior zero there. This gives :math:`d-1` sites.

   For positive definite :math:`\Sigma`, compare with the
   finite uniform-transfer design below. As endpoint noise dominates,
   the optimal :math:`M` stays bounded away from singularity and
   :math:`T\to T_0`. A sequence of optima with
   :math:`d-1` or fewer sites would have a limit with
   at most :math:`d-1` sites and transfer :math:`T_0`.
   The cubature characterization below excludes such a limit.

Exact matching of the uniform transfer
--------------------------------------

.. prf:theorem:: Gaussian quadrature gives the limiting interior design
   :label: thm-noisy-interval-boundary-transfer

   The design :math:`\xi` matches :math:`T_0` if and only if
   :math:`\nu=P\xi/\int P\,d\xi` is an exact cubature for
   :math:`\operatorname{Beta}(2,2)` through degree
   :math:`2d-2`. Transfer matching requires at least
   :math:`d` interior sites.

   The unique variance-minimizing design under this constraint
   uses the :math:`d` Gaussian nodes of :math:`\operatorname{Beta}(2,2)`.
   Divide each Gaussian weight by the product :math:`P` at its
   node and normalize to obtain the interior design masses.
   The coefficient is

   .. math::

      (d-1)\left(1-\frac{2}{(d+1)(d+2)}\right).

   When :math:`\Sigma` is positive definite, optimal designs
   converge to this law as endpoint noise dominates.

.. prf:proof::

   Let :math:`r_i=b_i-a^\top (T_0)_{:,i}` be the two uniform
   projection residuals. They are orthogonal to every polynomial
   of degree at most :math:`d-2` under the law
   :math:`\nu_0=P\mu/\int P\,d\mu=\operatorname{Beta}(2,2)`.
   They are linearly independent by their endpoint values,
   so they span consecutive orthogonal polynomial degrees
   :math:`d-1,d`. They are coprime. Otherwise the two consecutive
   orthogonal polynomials would share a root, and the three-term
   recurrence would propagate it down to the constant polynomial.

   Transfer equality holds exactly when :math:`\int r_i u\,d\nu=0`
   for each :math:`u` of degree at most :math:`d-2` and
   each residual. The two sets of products span a
   :math:`2d-2` dimensional space. A relation
   :math:`r_0u+r_1v=0` forces :math:`r_0` to divide
   :math:`v` and :math:`r_1` to divide :math:`u` by
   coprimality. Both residuals have degree at least :math:`d-1`.
   All the products have degree at most :math:`2d-2` and
   mean zero under :math:`\nu_0`. By dimension they span the
   entire mean-zero space at that degree. Both laws have unit
   mass, so vanishing of those product moments is precisely the
   cubature condition. With fewer than :math:`d` sites, the square
   of a nonzero polynomial of degree at most :math:`d-1` vanishing
   at those sites contradicts exactness.

   Write :math:`m_\xi=\int P\,d\xi` and
   :math:`\phi=(1,t,\ldots,t^{d-2})^\top`. For a matching design,
   cubature gives :math:`M=6m_\xi G` since each entry of
   :math:`P\phi\phi^\top` has degree at most :math:`2d-2`.
   For a boundary-free design
   :math:`m_\xi^{-1}=\int P^{-1}\,d\nu`. Hence minimizing
   the interior coefficient is equivalent to minimizing
   :math:`\int P^{-1}\,d\nu`, with a coefficient of
   :math:`(d-1)/6` times that integral. Boundary mass
   increases the coefficient for a fixed :math:`\nu`.

   Let :math:`\pi_d` be the monic orthogonal polynomial of
   degree :math:`d` for :math:`\nu_0`. Symmetry gives
   :math:`\pi_d(0)^2=\pi_d(1)^2`, so

   .. math::

      q(t)=\frac{1-\pi_d(t)^2/\pi_d(0)^2}{P(t)}

   is a polynomial of degree :math:`2d-2`. It is bounded
   above by :math:`P^{-1}` in the interior and equality holds
   exactly at the Gaussian nodes. Every matching law has
   the same integral of :math:`q`. The Gaussian cubature
   attains this lower bound and its weights are determined
   by moments through degree :math:`d-1`. This proves uniqueness.

   Since :math:`\nu_0` has density :math:`6P`, the coefficient
   is :math:`(d-1)\int_0^1(1-\pi_d(t)^2/\pi_d(0)^2)\,dt`.
   The polynomial :math:`\pi_d(t)` is proportional to
   :math:`P_{d+1}'(2t-1)`, where :math:`P_n` is the
   Legendre polynomial. Integration by parts with weight
   :math:`1-x^2` gives orthogonality of the derivative. Also
   :math:`\int_{-1}^1(P_n')^2=[P_n'P_n]_{-1}^1=n(n+1)`.
   The remaining integral vanishes by Legendre orthogonality,
   and the endpoint derivative follows from the Legendre
   differential equation in `DLMF Table 18.8.1`_. After
   rescaling to :math:`[0,1]`,
   the ratio of the integrated square to the endpoint square
   is :math:`2/[(d+1)(d+2)]`.

   For positive definite :math:`\Sigma` every noise-dominant
   limit matches :math:`T_0` by the support theorem's
   comparison argument. Its interior coefficient is at most
   the minimum matching coefficient by the same comparison.
   Uniqueness of the matching optimum gives convergence of the
   design laws.

Equivalently, remove the two endpoint nodes from the
:math:`(d+2)`-point uniform Gauss–Lobatto rule and renormalize
its remaining weights. Multiplying a polynomial of degree at
most :math:`2d-1` by :math:`P` raises its degree to at most
:math:`2d+1`, within that Lobatto rule's exactness. The endpoints
then contribute zero, so reweighting the interior rule by
:math:`P` yields the Gaussian rule for :math:`\operatorname{Beta}(2,2)`.
See `Gautschi's quadrature construction`_.

The approach to the transfer-matching design
--------------------------------------------

.. prf:corollary:: Inverse-scale transfer and risk gaps on an interval
   :label: cor-noisy-interval-boundary-rate

   Suppose :math:`\Sigma` is positive definite. Let :math:`F_{\rm tr}`
   be the optimal matching coefficient and let
   :math:`\xi_\varepsilon` minimize the centered criterion.
   Both :math:`\|T(\xi_\varepsilon)-T_0\|_F` and
   :math:`F_{\rm tr}-F_\varepsilon(\xi_\varepsilon)` have order
   :math:`\varepsilon^{-1}` as the boundary noise dominates.

.. prf:proof::

   Write :math:`\Delta=T-T_0` and use the reweighted law
   :math:`\nu` of the previous theorem. Orthogonality under the
   actual design gives

   .. math::

      \int u r_i\,d\nu=\int u\,a^\top\Delta_{:,i}\,d\nu
      \qquad (\deg u\le d-2).

   These moments are bounded by constants times
   :math:`\|\Delta\|_F`. The residual products span the mean-zero
   polynomials through degree :math:`2d-2`. Thus every fixed
   moment at those degrees differs from its uniform-transfer value
   by at most a constant times :math:`\|\Delta\|_F`.
   In particular,
   :math:`M/m_\xi=\int P\phi\phi^\top\,d\nu` differs from
   :math:`6G` by that order. Also
   :math:`1/m_\xi\ge\int 1/P\,d\nu\ge\int q\,d\nu`,
   with :math:`q` the reciprocal-product certificate above.

   At the optimizers, :math:`M` is uniformly nonsingular
   and :math:`\Delta\to0` by the support theorem's comparison.
   Since :math:`M/m_\xi` is uniformly bounded, this also keeps
   :math:`m_\xi^{-1}` bounded.
   Inverting the preceding matrix estimate and applying the
   integral bound yields :math:`F_0\ge F_{\rm tr}-C\|\Delta\|_F`
   for some constant :math:`C`. Positive definiteness gives
   a penalty of at least :math:`c\varepsilon\|\Delta\|_F^2`.
   Since the optimized centered criterion is at most
   :math:`F_{\rm tr}`, these bounds give both upper rates.

   The unique exact-boundary optimum has strictly smaller
   interior coefficient than :math:`F_{\rm tr}` because it
   uses fewer sites. Mix a mass :math:`\rho` of that design
   into the exact transfer optimum. Convexity of
   :math:`\operatorname{tr}(GM^{-1})` gives a strictly negative
   interior slope at :math:`\rho=0`. The transfer is smooth
   there and initially matches, so the boundary penalty is of
   order :math:`\varepsilon\rho^2`. Choosing a sufficiently
   small constant times :math:`\varepsilon^{-1}` for
   :math:`\rho` gives an improvement of that order. The
   interior lower bound converts this into the lower rate for
   the transfer discrepancy as well.

.. code-block:: console

   python -m tools.risk_research.noisy_interval_boundary_design_demo

The replay checks the polynomial certificate and the complete
transfer for degrees two through ten. For a quadratic and
:math:`\Sigma=I` the transition is at :math:`\varepsilon=8`.
This is the equal-endpoint result in
:prf:ref:`cor-finite-design-quadratic-two-interior-sites` with
the interior variance coefficient normalized to one unit of
measurement effort and the endpoint variance set to
:math:`\varepsilon`. The replay displays both the midpoint and
the two-site phase. At and above the transition the centered
risk improvement is :math:`5/[3(\varepsilon+2)]`, illustrating
the inverse-scale rate.

.. _DLMF Table 18.8.1: https://dlmf.nist.gov/18.8#T1
.. _Gautschi's quadrature construction: https://www.cs.purdue.edu/homes/wxg/selected_works/section_12/170.pdf
