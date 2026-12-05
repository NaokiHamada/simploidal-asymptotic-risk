Joint allocation across candidate batch designs
===============================================

In :doc:`matrix_replicate_batches` all batches use a common
interpolation design. Let there now be a finite menu of
candidate designs :math:`F_j\in\mathbb{R}^{d_j\times p}`.
A type-:math:`j` batch at depth :math:`m` has mean
:math:`F_j\theta` and covariance :math:`S_j+V_j/m`.
All batches are independent. A batch of type :math:`j`
costs :math:`h_j+c_jm` with positive costs. The uncertainty
set is the convex hull of finitely many joint covariance
tuples :math:`(S_{kj},V_{kj})_j`, indexed by :math:`k`,
where :math:`S_{kj}\succeq0` and :math:`V_{kj}\succ0`.
This allows linked covariance changes across design types.
Assume that some budget-feasible stack of candidate matrices
has column rank :math:`p`.

Fix a design with type labels :math:`j_i` and batch depths
:math:`m_i`. An unbiased estimator
:math:`\widehat\theta=\sum_iL_iY_i` has
:math:`\sum_iL_iF_{j_i}=I`. Its risk against prediction
Gram matrix :math:`G\succ0` is

.. math::

   N(S,V;L)=\operatorname{tr}\left(
       G\sum_i L_i(S_{j_i}+V_{j_i}/m_i)L_i^\top\right).

Define the oracle risk :math:`Q(S,V)` by optimizing over all
budget-feasible full-rank designs and unbiased weights at the
given covariance tuple. As in the common-design setting,
:math:`Q` is positive and concave, and the worst relative
risk of any fixed design and weights is attained at a
vertex. At each vertex :math:`k`, write
:math:`Q_k=Q(S_k,V_k)`.

For a probability vector :math:`\lambda` on the vertices
define the two mixed covariances for each type by

.. math::

   A_{\lambda j}=\sum_k\frac{\lambda_k S_{kj}}{Q_k},
   \qquad
   B_{\lambda j}=\sum_k\frac{\lambda_k V_{kj}}{Q_k}.

At those covariances generalized least squares has information
matrix and weights

.. math::

   P_\lambda=\sum_i F_{j_i}^\top C_{\lambda i}^{-1}F_{j_i},
   \qquad C_{\lambda i}=A_{\lambda,j_i}+B_{\lambda,j_i}/m_i,
   \qquad L_i=P_\lambda^{-1}F_{j_i}^\top C_{\lambda i}^{-1}.

Its risk :math:`J(\lambda)=\operatorname{tr}(GP_\lambda^{-1})`
is the minimum of the mixed vertex objective. To verify this,
subtract the displayed weights from any other unbiased
weights. The differences :math:`E_i` satisfy
:math:`\sum_iE_iF_{j_i}=0`, so the cross terms vanish
and the remaining covariance is positive semidefinite.
The same identity eliminates the weight derivatives in a
directional derivative of :math:`J`. The derivative toward
vertex :math:`k` is the ratio at that vertex minus the
current weighted average. At a maximizer the derivatives
are nonpositive. Thus maximizing :math:`J` gives the
minimax weights for the chosen depths and design types.

Within-type balancing and finite search
---------------------------------------

For each type :math:`j`, fix the number of batches
:math:`g_j` and total number of readings :math:`N_j`.
Set each depth to either
:math:`\lfloor N_j/g_j\rfloor` or
:math:`\lceil N_j/g_j\rceil`, using the prescribed total.
Within that type, the eigenvalue argument of
:doc:`matrix_replicate_batches` shows that balancing
increases the sum of its batch precisions in positive
semidefinite order for every :math:`\lambda`. Multiplication
by :math:`F_j^\top` and :math:`F_j` preserves the
order even when :math:`F_j` is rectangular or rank
deficient. Adding over types improves :math:`P_\lambda`
pointwise, so it reduces both the value and the maximum
over :math:`\lambda` of
:math:`\operatorname{tr}(GP_\lambda^{-1})`. The same argument
at a known covariance pair computes each oracle value
over balanced designs.

Consequently it suffices to enumerate the integer
:math:`(g_j,N_j)_j` satisfying the cost bound
:math:`\sum_j(h_jg_j+c_jN_j)\le B`, with
:math:`N_j\ge g_j` for types in use and :math:`N_j=0`
otherwise. Retain only choices whose active type matrices
together have column rank :math:`p`. Comparing the minimax
ratio of these balanced choices gives the exact joint
design. This allows two rank-deficient types to be used
together when their rows span the coefficient space.

The replay compares the balanced search with all feasible designs at
three small budgets. At each budget the selected design uses two
complementary one-row candidates and improves on the only candidate
that can be used alone. The replay also checks the resulting risk
bound at interior covariance tuples.

.. code-block:: console

   python -m tools.risk_research.candidate_batch_designs_demo
