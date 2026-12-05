Risk control with symmetric pairs of sites
==========================================

A site with two independent readings can be replaced by a reflected pair
of coordinates on the same face. The information carried by the mean of
the pair changes only to second order in the displacement. The difference
between the readings contributes a positive semidefinite term.

Grouped information
-------------------

.. prf:theorem:: Risk bound from the means of displaced groups
   :label: thm-paired-site-jitter

   Let :math:`f_i(x)` be a regression basis row on the coordinate
   chart of site :math:`i`. Suppose responses have independent centered
   errors with known positive precisions :math:`w_{ij}` and fit by
   weighted least squares. Set :math:`W_i=\sum_j w_{ij}`, and let
   :math:`I_0=\sum_i W_i f_i(x_i)^\top f_i(x_i)` be positive
   definite for the reference site coordinates :math:`x_i`. Define
   :math:`\bar f_i=W_i^{-1}\sum_j w_{ij}f_i(x_{ij})` for the
   displaced coordinates. If

   .. math::

      \eta^2=\sum_i W_i
      \|(\bar f_i-f_i(x_i))I_0^{-1/2}\|_2^2<1,

   then the displaced information matrix satisfies
   :math:`I\succcurlyeq (1-\eta)^2 I_0`. For any positive
   semidefinite prediction Gram matrix, the conditional prediction
   risk is at most :math:`(1-\eta)^{-2}` times the reference risk.

.. prf:proof::

   Within group :math:`i`, expand each row as the group mean plus
   its deviation. The cross terms sum to zero by the precision-weighted
   mean identity, so

   .. math::

      I=\sum_i W_i \bar f_i^\top\bar f_i+
      \sum_{i,j}w_{ij}
        (f_i(x_{ij})-\bar f_i)^\top(f_i(x_{ij})-\bar f_i).

   The second sum is positive semidefinite. Normalize the first sum
   by :math:`I_0^{-1/2}` on both sides. The resulting matrix is
   :math:`(Q+E)^\top(Q+E)`, where the reference rows of :math:`Q`
   are :math:`\sqrt{W_i}f_i(x_i)I_0^{-1/2}` and those of
   :math:`E` are :math:`\sqrt{W_i}(\bar f_i-f_i(x_i))I_0^{-1/2}`.
   Since :math:`Q^\top Q=I_p` and :math:`\|E\|_{\mathrm F}=\eta`,
   the reverse triangle inequality gives
   :math:`\|(Q+E)v\|_2\ge(1-\eta)\|v\|_2` for every :math:`v`.
   Congruence gives the information bound. Inversion reverses positive
   definite order, and a trace against any positive semidefinite Gram
   matrix preserves the resulting inequality.

Symmetric offsets and proposal cost
-----------------------------------

Suppose each moving site has two readings of equal precision at
:math:`x_i\pm u_i`. Work in a local affine chart on its face and
restrict the proposals so that both coordinates stay inside that
chart. Let :math:`H_i` bound the operator norm of the Hessian of
:math:`f_i I_0^{-1/2}` along the allowed segments. Taylor's formula
with integral remainder gives

.. math::

   \|(\bar f_i-f_i(x_i))I_0^{-1/2}\|_2
      \le \tfrac12 H_i \|u_i\|_2^2.

Fixed groups contribute zero. Hence the condition
:math:`\sum_i W_iH_i^2\|u_i\|_2^4/4\le\varepsilon^2<1`
suffices for the risk bound with :math:`\varepsilon` in place
of :math:`\eta`. The same bound holds for groups with a
precision-weighted mean offset of zero, with the right hand side
of the row bound replaced by half the Hessian bound times the
precision-weighted mean squared offset.

For a target relative risk increase :math:`\delta>0`, take
:math:`\varepsilon=1-(1+\delta)^{-1/2}`. Fix positive constants
:math:`q_i` with :math:`\sum_i W_iH_i^2q_i^4/4\le1` and
accept an offset if :math:`\|u_i\|\le q_i\sqrt{\varepsilon}`.
If offsets are proposed independently from a density continuous and
positive at the origin on a :math:`d_i`-dimensional chart, their
acceptance probability is asymptotic to the density at zero times
the volume of the acceptance ball. Thus the expected proposal cost
at site :math:`i` is of order :math:`\delta^{-d_i/2}`.
Each accepted offset determines both coordinates, with two independent
response errors.

For the small-tolerance allocation across moving sites, write
:math:`b_i=W_iH_i^2/4` and assume :math:`b_i>0`. If the expected
proposal cost for a radius :math:`r_i` is asymptotic to
:math:`a_i r_i^{-d_i}`, set :math:`x_i=b_i r_i^4` and
:math:`A_i=a_i b_i^{d_i/4}`. The leading-order problem minimizes
:math:`\sum_i A_i x_i^{-d_i/4}` subject to
:math:`\sum_i x_i\le\varepsilon^2`. Its unique solution satisfies

.. math::

   x_i=\left(\frac{d_i A_i}{4\lambda}\right)^{4/(d_i+4)},
   \qquad \sum_i x_i=\varepsilon^2,

since the objective is strictly convex and decreases with each
:math:`x_i`. Let :math:`d_*=\max_i d_i` and
:math:`S=\sum_{d_i=d_*} A_i^{4/(d_*+4)}`. As
:math:`\varepsilon\downarrow0`, the highest-dimensional sites dominate
the constraint because their powers of :math:`1/\lambda` are smallest.
The formula gives
:math:`x_i/\varepsilon^2\to A_i^{4/(d_*+4)}/S` for
:math:`d_i=d_*` and
:math:`r_i=O(\varepsilon^{(d_*+4)/(2(d_i+4))})` for all sites.
The proposal cost also concentrates on the highest-dimensional sites
because :math:`d_i/(d_i+4)` is increasing in :math:`d_i`.
The minimized leading cost is therefore asymptotic to
:math:`S^{1+d_*/4}\varepsilon^{-d_*/2}`. Sites with vanishing
Hessian bounds can use any fixed admissible radius and contribute
only bounded proposal cost.

Correlated readings within a group
----------------------------------

For independent groups with positive definite within-group error
covariances, the same theorem holds for generalized least squares.
Let :math:`P_i` be the inverse covariance for group :math:`i` and
:math:`F_i` its observed design rows. Use the total precision
:math:`W_i=\mathbf 1^\top P_i\mathbf 1` and mean design row
:math:`\bar f_i=\mathbf 1^\top P_iF_i/W_i`. The information
decomposition is

.. math::

   F_i^\top P_iF_i = W_i\bar f_i^\top\bar f_i+
   (F_i-\mathbf 1\bar f_i)^\top P_i(F_i-\mathbf 1\bar f_i).

The residual term is positive semidefinite, and the normalized mean
rows obey the same argument. For two observations with common
marginal variance :math:`\sigma^2` and correlation
:math:`-1<\rho<1`, the row mean :math:`m` and half-difference
:math:`d` give contributions
:math:`2m^\top m/[\sigma^2(1+\rho)]` and
:math:`2d^\top d/[\sigma^2(1-\rho)]`. The symmetric-offset
Hessian bound still applies to the mean row.

Exact cubic example with four readings
--------------------------------------

For the cubic interval with known endpoints, use the proper basis
:math:`f(x)=(3x(1-x)^2,3x^2(1-x))`. Place two reference readings
at each of :math:`1/3,2/3`, with unit precisions. Uniform prediction
on the interval has Gram matrix and reference risk

.. math::

   G=\begin{pmatrix}3/35&9/140\\9/140&3/35\end{pmatrix},
   \qquad R_0=27/70.

Keep both readings at :math:`2/3` fixed. Moving one of the
readings at :math:`1/3` by :math:`u>0` gives
:math:`R(u)/R_0=1+(15/16)u+O(u^2)`. Moving both by offsets
:math:`\pm u` instead gives
:math:`R(u)/R_0=1+(27/8)u^2+O(u^4)`. These coefficients
follow by inserting the displaced rows in
:math:`R=\operatorname{tr}(G I^{-1})` and expanding at zero.

For a positive uniform proposal on a sufficiently small fixed
interval :math:`(0,b)`, these analytic risk expressions are strictly
increasing near zero. For relative tolerance :math:`\delta`, the
single displacement accepts widths asymptotic to
:math:`(16/15)\delta`, and the pair accepts widths asymptotic to
:math:`\sqrt{8\delta/27}`. The expected proposal costs are therefore
of orders :math:`\delta^{-1}` and :math:`\delta^{-1/2}`
respectively for the same four responses. The replay checks the exact
coefficients, certifies monotonicity on :math:`[0,1/20]`, and
computes numerical proposal costs using rational brackets.

If both reference pairs have the same within-pair correlation
:math:`\rho` and are independent of each other, the reference risk
scales by :math:`1+\rho`. The pair's relative quadratic
coefficient becomes

.. math::

   \frac{9}{16}\left(17-11\frac{1+\rho}{1-\rho}\right).

Indeed, after multiplying the displaced information by
:math:`1+\rho`, its quadratic change is
:math:`f^\top f''+(f'')^\top f+2(1+\rho)(f')^\top f'/(1-\rho)`
evaluated at :math:`x=1/3`. Insert this in the derivative of
:math:`\operatorname{tr}(G I^{-1})` to obtain the coefficient.
For fixed :math:`\rho>3/14`, sufficiently small nonzero symmetric
offsets strictly lower risk relative to repeated coordinates with the
same covariance. At the critical value :math:`\rho=3/14`, direct
expansion of the two-by-two information matrix gives
:math:`R(u)/R_0=1+(90801/352)u^4+O(u^6)`, where
:math:`R_0` is the reference risk at that correlation. A positive
uniform proposal in a sufficiently small fixed interval now gives
cost of order :math:`\delta^{-1/4}`. The replay computes the
quartic coefficient exactly.

.. code-block:: console

   python -m tools.risk_research.paired_site_jitter_demo
