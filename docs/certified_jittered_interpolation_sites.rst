Randomized interpolation sites with a uniform risk bound
========================================================

When exact placement is impractical, one can randomize each
interpolation site inside its own admissible region. Cardinal
functions of the reference design give regions with a uniform
prediction-risk bound and a rule for choosing their sizes.

.. prf:theorem:: Risk bound from cardinal-function displacement
   :label: thm-certified-jittered-interpolation

   Let :math:`F` be an invertible reference evaluation matrix
   at :math:`p` sites, and let :math:`G` be the evaluation
   Gram for prediction. Write :math:`\ell(z)` for the row of
   cardinal-function values at a candidate coordinate :math:`z`.
   Select one site :math:`z_i` for each reference row, with

   .. math::
      \|\ell(z_i)-e_i^\top\|_2\le r_i,\qquad
      \sum_{i=1}^p r_i^2\le\epsilon^2<1.

   With independent errors of common positive variance and known
   coordinates, the resulting conditional prediction risk
   :math:`R` is bounded in terms of the fixed reference risk
   :math:`R_0` by

   .. math::
      \frac{R_0}{(1+\epsilon)^2}
      \le R\le
      \frac{R_0}{(1-\epsilon)^2}.

   In particular a randomized design satisfying the displacement
   bounds has every positive risk moment finite with only
   :math:`p` readings. The candidate regions defined by the
   displacement inequalities are pairwise disjoint.

.. prf:proof::

   Let :math:`Z` be the matrix of realized evaluations.
   The matrix :math:`M=ZF^{-1}` consists of the cardinal
   rows at the realized sites. By the row bounds
   :math:`\|M-I\|_{\mathrm{op}}\le\|M-I\|_F\le\epsilon`.
   Every singular value of :math:`M` is therefore between
   :math:`1-\epsilon` and :math:`1+\epsilon`, so :math:`Z`
   is invertible. In the common noise scale the risk is
   :math:`\|G^{1/2}F^{-1}M^{-1}\|_F^2`, while the fixed
   risk is :math:`\|G^{1/2}F^{-1}\|_F^2`.
   The singular-value bounds on :math:`M^{-1}` give both
   inequalities. If a coordinate belonged to two regions,
   the distance :math:`\sqrt2` between the corresponding
   unit vectors would be at most :math:`r_i+r_j`
   by the triangle inequality. But
   :math:`r_i+r_j\le\sqrt2\,\epsilon<\sqrt2`.

Allocating the displacement allowance
-------------------------------------

Suppose all sites lie in smooth :math:`d`-dimensional coordinate
charts and :math:`J_i=D\ell(c_i)` at the reference site
:math:`c_i` has rank :math:`d`. For each site, use a proposal
density :math:`q_i` that is continuous and positive at :math:`c_i`.
Restrict the accepted region to a sufficiently small fixed chart
neighborhood of :math:`c_i`. If proposals are drawn independently
until acceptance, the expected total number of proposals is
:math:`\sum_i 1/P_i(r_i)`, where :math:`P_i(r_i)` is the
probability that a proposal meets the displacement bound.
There is one response observation per site.

.. prf:proposition:: Optimal small-radius allocation for rejection sampling
   :label: prop-certified-jittered-interpolation-radii

   Put :math:`a_i=\sqrt{\det(J_i^\top J_i)}/(\omega_d q_i(c_i))`,
   where :math:`\omega_d` is the volume of the unit
   :math:`d`-ball. Then

   .. math::
      P_i(r)=\frac{r^d}{a_i}(1+o(1)).

   Subject to :math:`\sum_i r_i^2\le\epsilon^2`, the
   least expected number of proposals is asymptotic, as
   :math:`\epsilon\downarrow0`, to

   .. math::
      \epsilon^{-d}\left(\sum_i a_i^{2/(d+2)}\right)^{(d+2)/2}.

   This asymptotic value is attained by
   :math:`r_i^2=\epsilon^2 a_i^{2/(d+2)}/\sum_j a_j^{2/(d+2)}`.

.. prf:proof::

   Differentiate the cardinal map at :math:`c_i`.
   In local coordinates,
   :math:`\ell(c_i+u)-\ell(c_i)=J_i u+o(\|u\|)`.
   Full column rank gives a positive uniform lower bound
   on :math:`\|J_i u\|/\|u\|`. Within a small fixed
   neighborhood, the accepted region is squeezed between
   the ellipsoids :math:`\|J_i u\|\le r/(1+\delta)`
   and :math:`\|J_i u\|\le r/(1-\delta)` for any
   fixed :math:`\delta>0` and sufficiently small :math:`r`.
   Their volumes and continuity of :math:`q_i` give the
   probability asymptotic by letting :math:`\delta` tend
   to zero.

   With :math:`t_i=r_i^2/\epsilon^2`, the leading
   objective is :math:`\epsilon^{-d}\sum_i a_i t_i^{-d/2}`.
   The leading approximation is uniform over the positive
   radii bounded by :math:`\epsilon`, since the scalar
   probability ratios converge for each of finitely many
   sites. The convex objective is decreasing in each
   :math:`t_i` and tends to infinity as any coordinate
   approaches zero. Solving the multiplier equations on
   :math:`\sum_i t_i=1` gives
   :math:`t_i\propto a_i^{2/(d+2)}`, and substitution
   gives the claimed minimum.

For the quintic proper block in triangle interiors, the coordinate
map has full rank everywhere. Its span contains :math:`P`,
:math:`xP` and :math:`yP` with :math:`P>0` in the interior,
so the two coordinates can be recovered by taking ratios of
linear combinations of the cardinal values.

Second-order acceptance correction
----------------------------------

If the cardinal map is :math:`C^3` and the proposal density
is :math:`C^2` near a site, the first relative correction
to the ellipsoid probability is quadratic in the radius.
Let :math:`T=(J^\top J)^{-1/2}`, write :math:`v=T\theta`
for unit :math:`\theta`, and expand along :math:`tv`:

.. math::
   \|\ell(c+tv)-\ell(c)\|^2
   =t^2+A(\theta)t^3+B(\theta)t^4+o(t^4).

Here :math:`A=\langle Jv,D^2\ell[v,v]\rangle` and
:math:`B=\|D^2\ell[v,v]\|^2/4
+\langle Jv,D^3\ell[v,v,v]\rangle/3`.
Put :math:`q_0=q(c)`, :math:`q_1=Dq(c)v` and
:math:`q_2=D^2q(c)[v,v]`. With angular averages
denoted by brackets, the coefficient is

.. math::
   P(r)=\frac{r^d}{a}\left(1+r^2 d
      \left\langle
         \frac{d+4}{8}A^2-\frac{B}{2}
         -\frac{Aq_1}{2q_0}+\frac{q_2}{2q_0(d+2)}
      \right\rangle+o(r^2)\right).

To derive it, invert the radial expansion to get the accepted
radial endpoint
:math:`t=r-Ar^2/2+(5A^2/8-B/2)r^3+o(r^3)`.
The solution is unique at small :math:`t`, since the
radial squared distance has derivative :math:`2t+O(t^2)`.
Integrate :math:`q(c+tv)t^{d-1}` to that endpoint
and apply the coordinate determinant :math:`\det T`.
The order :math:`r^{d+1}` integrand is odd in
:math:`\theta` from :math:`A` and :math:`q_1`.
The remaining order :math:`r^{d+2}` terms give the
displayed expression. Thus using the ellipsoid allocation at
small positive radius incurs a relative :math:`O(\epsilon^2)`
error in the leading proposal-cost objective under these
smoothness assumptions.

The replay uses six reference sites on a fifth-degree triangle.
It checks the risk bound across draws and compares local
acceptance probabilities with their ellipsoid predictions.
Polar quadrature at one site checks the quadratic correction.

.. code-block:: console

   python -m tools.risk_research.certified_jittered_interpolation_sites_demo
