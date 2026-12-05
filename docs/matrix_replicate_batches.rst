Replicate batches under matrix covariance uncertainty
======================================================

The scalar uncertainty model in :doc:`replicate_batch_budget`
assumes that the shared and independent noise have proportional
covariances. Here let the two matrices vary independently in
a specified convex hull of pairs
:math:`(S_k,V_k)_{k=1}^K` with :math:`S_k\succeq0` and
:math:`V_k\succ0`. Both matrices are common across batches.

Take independent batches at the same fixed invertible design
:math:`F` with unknown mean :math:`F\theta`. The batch
mean :math:`Y_i` for depth :math:`m_i` has covariance
:math:`S+V/m_i`. With prediction Gram matrix :math:`G\succ0`,
set :math:`H=F^{-\top}GF^{-1}`. A fixed linear unbiased
combination uses matrix weights :math:`W_i` that sum to the
identity and estimates :math:`\theta` by
:math:`F^{-1}\sum_iW_iY_i`. Its risk is

.. math::

   N(S,V;W)=\operatorname{tr}\left(
       H\sum_i W_i(S+V/m_i)W_i^\top
   \right).

The cost of a batch is :math:`h+cm_i` with :math:`h,c>0`,
and the fixed budget is at least :math:`h+c`.

Vertex ratios and the covariance-aware oracle
---------------------------------------------

The oracle risk :math:`Q(S,V)` is the minimum over all
budget-feasible depths and unbiased matrix weights, with
knowledge of the covariance pair. It is positive and
concave in :math:`(S,V)` because it is the infimum of the
affine risk functions for fixed designs and weights.
For any fixed design and weights the worst risk ratio
:math:`N/Q` over the convex hull equals the largest vertex
ratio. Indeed, if :math:`N\le rQ` holds at each vertex,
affinity of :math:`N` and concavity of :math:`Q` carry the
inequality to every convex combination.

At a given covariance pair, write :math:`C_i=S+V/m_i`
and :math:`P=\sum_i C_i^{-1}`. Generalized least squares
uses :math:`W_i=P^{-1}C_i^{-1}` and gives a risk of
:math:`\operatorname{tr}(HP^{-1})`. To check optimality,
write any other unbiased weights as these weights plus
:math:`E_i` with :math:`\sum_iE_i=0`. In the covariance
expansion the cross terms vanish because
:math:`W_iC_i=P^{-1}`. The sum of the terms
:math:`E_iC_iE_i^\top` is positive semidefinite.

Exact minimax design
--------------------

Write :math:`Q_k=Q(S_k,V_k)`. For given depths and a
probability vector :math:`\lambda` on the vertices, form

.. math::

   A_\lambda=\sum_k\frac{\lambda_k S_k}{Q_k},\qquad
   B_\lambda=\sum_k\frac{\lambda_k V_k}{Q_k},\qquad
   P_\lambda=\sum_i(A_\lambda+B_\lambda/m_i)^{-1}.

The minimum of the :math:`\lambda`-weighted average of the
vertex risk ratios is :math:`J(\lambda)=
\operatorname{tr}(HP_\lambda^{-1})`. The minimizing
weights are the generalized least-squares weights for this
mixed covariance. The minimax ratio for the depths is
:math:`\max_\lambda J(\lambda)`, and a maximizer gives the
minimax weights.

To verify the last claim, :math:`J` is concave as a minimum
of affine functions and is differentiable since the mixed
covariances are positive definite. Along a simplex direction
the derivative is the corresponding linear combination of
the vertex ratios at the mixed-covariance weights. Terms
from differentiating the weights vanish by the same
zero-sum cross-term calculation as for generalized least
squares. If :math:`\lambda_*` maximizes :math:`J`, the
direction toward each vertex of the simplex has a
nonpositive directional derivative. The ratio at each
vertex is therefore at most the current weighted average
:math:`J(\lambda_*)`. This attains the lower bound given
by the mixed objective.

For each fixed number of batches, use all affordable
readings and split them so that the depths differ by at
most one. This minimizes :math:`J(\lambda)` for every
:math:`\lambda`. To see this, put
:math:`T=B_\lambda^{-1/2}A_\lambda B_\lambda^{-1/2}`.
Then

.. math::

   (A_\lambda+B_\lambda/m)^{-1}
       =B_\lambda^{-1/2}(T+I/m)^{-1}B_\lambda^{-1/2}.

On an eigenvector of :math:`T` of eigenvalue
:math:`t\ge0` the middle factor has value
:math:`m/(1+tm)`, which is increasing with nonincreasing
increments. Filling the budget and balancing the depths
therefore increase :math:`P_\lambda` in positive
semidefinite order. Inversion reverses that order, and
the trace against :math:`H` preserves it. The same argument
at a known covariance pair computes each :math:`Q_k`.
Comparing the maximized values of :math:`J` over the
balanced allocations for the feasible batch counts gives
a global minimax design. The original covariance matrices
can have different eigenvectors at different vertices.

The replay uses exact rational arithmetic for nonproportional
two-dimensional covariance pairs. It compares the balanced
design with an exhaustive enumeration of feasible depths and
checks the vertex bound at interior covariance pairs.

.. code-block:: console

   python -m tools.risk_research.matrix_replicate_batches_demo
