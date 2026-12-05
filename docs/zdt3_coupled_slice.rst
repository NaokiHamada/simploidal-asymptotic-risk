Learning a coupled quadratic efficient slice
============================================

Keep the objective and noise model of :doc:`zdt3_hidden_slice` and use

.. math::

   g(z)=1+c(z-\theta)^\top H(z-\theta),
   \qquad mI\preceq H\preceq LI,\qquad 0<m<L.

The symmetric matrix :math:`H` and minimizer :math:`\theta\in[0,1]^d`
are unknown. The spectral bounds are given. The Pareto set still lies
on :math:`z=\theta`. Denote the box center by :math:`x_0`.

Centered probes can leave the slice ambiguous
---------------------------------------------

Consider all probes :math:`x_0+rs` with a common radius
:math:`0\le r\le1/2` across the coordinates and a sign vector
:math:`s`. The radius may vary between calls. Take two coordinates
with distinct diagonal curvatures :math:`p,q` in :math:`[m,L]` and
minimizer offsets :math:`b/p,b/q`, where :math:`0<b\le m/4`.
Their contribution is

.. math::

   (p+q)r^2-2rb(s_1+s_2)+b^2(1/p+1/q).

Exchanging the two curvature-offset pairs leaves every such reading
unchanged, for every :math:`t`. The slices differ. The ambiguity
persists with adaptive choices among these probes and without noise.

Shifted orthogonal contrasts
----------------------------

.. prf:theorem:: Calibration by shifted centers for a coupled quadratic
   :label: thm-zdt3-coupled-slice-calibration

   Let :math:`\rho=1-m/L` and let :math:`B` be the smallest power
   of two at least :math:`d`. For positive multiples
   :math:`M_1,\ldots,M_J` of :math:`B`, a procedure using
   :math:`4\sum_j M_j` oracle calls inside the box satisfies

   .. math::

      \mathbb E\|\widehat\theta-\theta\|^2\le A,\qquad
      \Pr\left(\|\widehat\theta-\theta\|>
                 \sqrt A+\sqrt{2V\log(1/\alpha)}\right)\le\alpha,

   where

   .. math::

      V=\frac{10\sigma^2}{c^2L^2}
             \sum_{j=1}^J\frac{\rho^{2(J-j)}}{M_j},
      \qquad A=d\rho^{2J}/4+dV.

   At budget :math:`R`, if there is an integer :math:`J\ge1` with
   :math:`8BJ\le R` and :math:`\rho^{2J}\le\sigma^2/(c^2m^2R)`,
   the minimax expected squared error has order
   :math:`d\min(1,\sigma^2/(c^2m^2R))`.

.. prf:proof::

   Write :math:`q(x)=H(x-\theta)`. At :math:`t=0`, the difference
   in the means at :math:`u+rs` and :math:`u-rs` is
   :math:`4cr\,s^\top q(u)`. Use radius :math:`r=1/4` and
   :math:`M_j` rows of repeated orthogonal sign blocks. Dividing by
   :math:`4cr` and applying orthogonal least squares estimates
   :math:`q(u)` with covariance :math:`2\sigma^2 I/(c^2M_j)`.

   A symmetric probe at the current estimate :math:`x` could leave
   the box. Use independent blocks at :math:`u=(x+x_0)/2` and
   :math:`x_0`. Both centers have coordinates in :math:`[1/4,3/4]`.
   Since :math:`q` is affine, :math:`q(x)=2q(u)-q(x_0)`. The
   two-block estimate :math:`\widehat q_j(x)` has centered Gaussian
   error of covariance :math:`10\sigma^2 I/(c^2M_j)` conditional
   on the past. Each step costs :math:`4M_j` readings.

   Start at the box center and project :math:`x-\widehat q_j(x)/L`
   onto the box at each step. The noiseless affine update has
   Lipschitz constant :math:`\rho` and fixes :math:`\theta`.
   Projection is nonexpansive. Before projection, the cross term
   between the current error and fresh Gaussian error has conditional
   expectation zero. Iterating the squared-error inequality gives
   :math:`A` since :math:`\|x_0-\theta\|^2\le d/4`.

   At each step the fresh standard Gaussian vector enters with
   coefficient :math:`\sqrt{10}\sigma/(cL\sqrt{M_j})`. For two
   sequences of these vectors, the final estimate distance is
   at most the sum of the perturbation distances weighted by those
   coefficients and :math:`\rho^{J-j}`. Cauchy–Schwarz bounds the
   Lipschitz constant of the final error norm by :math:`\sqrt V`.
   Apply `Gaussian concentration`_ around its mean, using
   :math:`\mathbb E\|\widehat\theta-\theta\|\le\sqrt A`.

   At budget :math:`R`, write :math:`w_j=\rho^{J-j}` and let
   :math:`W=\sum_j w_j\le L/m`. Round each
   :math:`R w_j/(8W)` up to a multiple of :math:`B`. The
   cost is at most :math:`R/2+4JB\le R` and
   :math:`\sum_j w_j^2/M_j\le 8W^2/R`. This gives
   :math:`V\le80\sigma^2/(c^2m^2R)` and the choice of :math:`J`
   bounds the initialization term by the same order. At high noise,
   the center estimate gives error at most :math:`d/4`. For a lower
   bound, apply the hypercube argument in :doc:`zdt3_hidden_slice`
   to :math:`H=mI` with :math:`cm` in place of :math:`c`.
   This gives the matching order even for adaptive queries anywhere
   in the box.

The upper derivative bound of one for the second objective as a
function of :math:`g` gives a structural bias allowance

.. math::

   D=cL(\sqrt A+\sqrt{2V\log(1/\alpha)})^2.

Use fresh structural probes with the same one-sided intervals as in
:doc:`zdt3_hidden_slice`. The slice estimate and the dominance rule
then share one hard budget, with the phase failure probabilities added.

.. code-block:: console

   python -m tools.risk_research.zdt3_coupled_slice_demo

For each feasible iteration count, the replay allocates additional
complete sign blocks in order of largest marginal decrease of
:math:`V`. The marginal decreases for each step form a nonincreasing
sequence, so this minimizes :math:`V` at that iteration count.
The replay chooses the count giving the smallest structural allowance.

In the twelve-coordinate fixture with 1,024 total calls, the median
squared slice errors from shifted calibration at 128, 256 and 512 calls
are 0.027643, 0.002034 and 0.000365 over 32 trials. The equal-budget
vertex comparator uses the identity-curvature estimator on the same
oracle, with median errors of 0.057093, 0.057157 and 0.057219. The
128-call allocation leaves a wide allowance and a median of one
represented Pareto component. The 256- and 512-call allocations both
give a median of five. The fixture has no false exclusions or missed
calibration bounds.

.. _Gaussian concentration: https://doi.org/10.1090/surv/089
