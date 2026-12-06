Fractional relaxation and rounding for batch designs
====================================================

The integer search in :doc:`candidate_batch_designs` can grow
large when several candidate types share a budget. A fractional
relaxation gives a lower bound on the integer optimum. An
optimal fractional allocation can be chosen to use few
type-depth pairs, which can then be rounded to an integer
design with a relative guarantee.

Let an action :math:`a=(j,m)` open a batch of type :math:`j`
and depth :math:`m` at cost :math:`d_a=h_j+c_jm\le B`.
Write :math:`C_{ka}=S_{kj}+V_{kj}/m` for its covariance at
vertex :math:`k`, and let :math:`Q_k>0` be the
budget-feasible oracle risks from
:doc:`candidate_batch_designs`. Let :math:`G\succ0` be the
prediction Gram matrix, :math:`p` the coefficient dimension
and :math:`K` the number of vertices.

For a probability vector :math:`\lambda` on the vertices put

.. math::

   C_a(\lambda)=\sum_k\lambda_k C_{ka}/Q_k,\qquad
   D_a(\lambda)=\frac{F_j^\top C_a(\lambda)^{-1}F_j}{d_a}.

With fractional spending shares :math:`x_a\ge0`,
:math:`\sum_a x_a=1`, let

.. math::

   P_x(\lambda)=B\sum_a x_a D_a(\lambda),\qquad
   J_x(\lambda)=\operatorname{tr}(GP_x(\lambda)^{-1}),\qquad
   R(x)=\max_\lambda J_x(\lambda).

Take :math:`R(x)=+\infty` when the active types do not span
the coefficient space. The finite value is the mixed-covariance
risk for fractional batch counts :math:`n_a=Bx_a/d_a`.
For any positive real :math:`n_a` this formula is the risk of
generalized least squares for one mean with covariance
:math:`C_a(\lambda)/n_a`. Thus :math:`J_x` is concave in
:math:`\lambda` by the same affine-risk argument as in the
integer problem. When the counts are integers, the mixed
problem is identical to using the corresponding independent
batches. Spending any unused budget on fractional counts
cannot increase the risk. Hence
:math:`R_{\mathrm{frac}}=\min_x R(x)` is a lower bound on the
integer minimax risk ratio. A fractional optimum exists by
compactness of the spending simplex and lower
semicontinuity of the objective, with the stated value
at singular allocations.

A bound on the number of active actions
---------------------------------------

There is an optimal fractional design with at most
:math:`p(p+1)/2+K` actions. To prove this, fix an optimal
:math:`x` and any maximizer :math:`\lambda_*` of
:math:`J_x`. Write :math:`P=P_x(\lambda_*)` and
:math:`M=P^{-1}GP^{-1}`. To each action associate the
entries on and above the diagonal of :math:`D_a(\lambda_*)`
and the :math:`K-1` scalars

.. math::

   \operatorname{tr}\!\left(
      M\,\mathrm{d}D_a(\lambda_*)[e_k-e_K]
   \right),\qquad k=1,\ldots,K-1.

The :math:`x`-weighted average of these vectors has a
convex representation using at most their dimension plus
one actions. This follows by taking an affine dependence
whenever there are more actions, shifting the weights along
it until one reaches zero, and iterating. Let :math:`y` be
the new spending shares.

The new design preserves :math:`P_y(\lambda_*)=P`, so it
has full rank and the same value of :math:`J` at
:math:`\lambda_*`. It also preserves every simplex
directional derivative there. Indeed, the derivative of
:math:`J` in such a direction is
:math:`-\operatorname{tr}(M\,\mathrm{d}P)`, and
:math:`\mathrm{d}P=B\sum_a x_a\,\mathrm{d}D_a` for the
original design, with the analogous formula for
:math:`y`. Since :math:`J_y` is concave and the
first-order optimality inequalities at :math:`\lambda_*`
are preserved, :math:`\lambda_*` is also a maximizer of
:math:`J_y`. The support reduction therefore preserves
the robust objective.

Rounding within the budget
--------------------------

Let :math:`D=\sum_{a:x_a>0}d_a` be the total price of one
batch for each active action. If :math:`D<B`, set
:math:`\alpha=1-D/B` and use

.. math::

   \widehat n_a=\lceil \alpha Bx_a/d_a\rceil .

The total integer cost is at most
:math:`\alpha B+D=B`. Every action contributes at least
:math:`\alpha` times its original information for every
vertex mixture, so the rounded minimax risk ratio is at most
:math:`R(x)/\alpha`. For an optimal fractional design the
integer optimum is therefore bracketed by
:math:`R_{\mathrm{frac}}` and
:math:`R_{\mathrm{frac}}/(1-D/B)`.

One useful reduction of the fractional action set is available
when a type has :math:`S_{kj}\succeq\tau_j V_{kj}` for every
vertex and a common :math:`\tau_j>0`. In that case depths
larger than the first positive integer :math:`m_0` satisfying
:math:`m_0(m_0+1)\ge h_j/(c_j\tau_j)` can be removed from
the relaxation. For every mixture, whiten its within-reading
covariance as in :doc:`matrix_replicate_batches`, giving
eigenvalues :math:`t\ge\tau_j` for the shared covariance.
The reciprocal of precision per unit cost in each direction
has forward difference :math:`c_jt-h_j/[m(m+1)]`.
Consequently :math:`D_{(j,m_0)}(\lambda)\succeq
D_{(j,m)}(\lambda)` for :math:`m>m_0` and all
:math:`\lambda`. Moving the spending share to depth
:math:`m_0` can only improve the fractional objective.

Approximating continuous site choices by a grid
-----------------------------------------------

Suppose each type allows sites to vary in a compact metric
space and only its design matrix :math:`F_j(z)` depends on the
site choice :math:`z`. Keep the batch costs and covariance
pairs fixed for that type and depth. Replace every site
choice by a point of the same type within distance :math:`\delta`
in a finite grid. The budget is unchanged. The following
bound covers integer allocations and fractional spending
shares.

Assume uniformly that :math:`\|F_j(z)\|\le M_F` and
:math:`\|F_j(z)-F_j(z')\|\le L_F\,\mathrm{dist}(z,z')`
in operator norm. Let :math:`d_{\min}>0` be a lower bound on
the action costs and :math:`\mu>0` a lower eigenvalue bound
for the mixed, normalized covariances
:math:`C_a(\lambda)`. Such a bound exists for finitely many
types, allowable depths and covariance vertices. Expanding
the difference of the two quadratic products in each
:math:`D_a(\lambda)` gives

.. math::

   \|D_a(\lambda;z)-D_a(\lambda;z')\|
       \le \frac{2M_F L_F\delta}{d_{\min}\mu}.

For the accumulated information the error is at most
:math:`\eta=2BM_F L_F\delta/(d_{\min}\mu)`, uniformly in
:math:`\lambda`. Write :math:`g_0=\lambda_{\min}(G)>0`.
If the original design has worst ratio :math:`R<\infty`,
then :math:`\operatorname{tr}(GP_\lambda^{-1})\ge
g_0/\lambda_{\min}(P_\lambda)` implies
:math:`P_\lambda\succeq(g_0/R)I` for every mixture.
Thus for :math:`\eta R<g_0` the grid information satisfies

.. math::

   P_{\lambda,\mathrm{grid}}
       \succeq P_\lambda-\eta I
       \succeq (1-\eta R/g_0)P_\lambda.

Reoptimizing the fixed weights for the grid design yields
worst ratio at most :math:` R/(1-\eta R/g_0)` relative to
the original oracle. The guarantee uses the full covariance
uncertainty set, because the information comparison holds
for each mixture of its vertices.

If the oracle is also replaced by its grid optimum, let
:math:`Q_k^\mathrm{grid}` denote that optimum at vertex
:math:`k` and retain :math:`Q_k` for the original
continuous-site oracle. Apply the same information bound
to the original oracle design at that vertex, where the
normalized risk is one. Then

.. math::

   Q_k \le Q_k^\mathrm{grid} \le \frac{Q_k}{1-\eta/g_0}
   \qquad (\eta<g_0).

Hence a guarantee expressed relative to the grid oracle can
be converted to one against the original oracle by multiplying
the reported ratio by at most :math:`(1-\eta/g_0)^{-1}`.

In the replay, the worst mixture is the midpoint by symmetry.
Exact support reduction preserves its objective and derivative
while reducing eight actions to five. The rounded design then
costs 109 under a budget of 120. A separate example compares
the risks for two site grids against the information perturbation
bound.

.. code-block:: console

   python -m tools.risk_research.fractional_batch_designs_demo
