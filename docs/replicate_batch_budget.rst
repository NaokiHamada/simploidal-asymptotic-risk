Budgeting independent batches of correlated replicates
======================================================

The shared error in :doc:`correlated_gaussian_replicates`
can be reduced by opening independent batches. Opening a batch can
itself carry a cost. This section allocates the budget between
opening batches and repeating readings inside them.

Suppose a fixed square invertible design :math:`F` measures the same
mean :math:`F\theta` in every reading vector. In an independent
batch of size :math:`m`, the errors have a shared component of
covariance :math:`tV` with :math:`t\geq0` and independent
components of covariance :math:`V\succ0`. The components are
centered and the shared component is independent of the individual
components. The batch mean has covariance
:math:`(t+1/m)V` and contributes scalar precision

.. math::

   q(m)=\frac{m}{1+tm}.

Combining independent batch means with weights proportional to
these precisions gives covariance :math:`V/\sum_i q(m_i)`.
For a correctly specified model and prediction Gram matrix
:math:`G\succ0`, the resulting interpolation risk is
:math:`\operatorname{tr}(GF^{-1}VF^{-\top})/\sum_iq(m_i)`.
The weights minimize this covariance among linear unbiased
combinations of the batch means. Indeed, for matrix weights
summing to the identity, subtract the precision-weighted
combination and expand the covariance. The cross terms vanish
and the remaining covariance is positive semidefinite.

Exact finite-budget solution
----------------------------

Assume a positive opening charge :math:`h` per batch, a positive
price :math:`c` per reading vector and a budget
:math:`B\ge h+c`. For each feasible positive integer number of
batches :math:`g`, use

.. math::

   N_g=\left\lfloor\frac{B-gh}{c}\right\rfloor,\qquad
   d_g=\left\lfloor\frac{N_g}{g}\right\rfloor,\qquad
   r_g=N_g-gd_g.

Assign :math:`d_g+1` readings to :math:`r_g` batches and
:math:`d_g` readings to the others. An exact solution maximizes

.. math::

   (g-r_g)q(d_g)+r_gq(d_g+1)

over :math:`1\le g\le\lfloor B/(h+c)\rfloor`. For fixed
:math:`g`, monotonicity of :math:`q` gives the maximum
total count :math:`N_g`. Its increments are nonincreasing.
If two batch counts differ by at least two, moving one reading
from the larger count to the smaller weakly increases total
precision. Repeating produces the balanced allocation. When
:math:`t=0`, one batch is optimal because precision depends
only on the total reading count.

Precision per unit cost
-----------------------

For :math:`t>0`, the reciprocal of precision per unit cost
for depth :math:`m` is

.. math::

    \frac{h+cm}{q(m)}=\frac{h}{m}+ht+c+ctm.

Its difference from :math:`m` to :math:`m+1` is
:math:`ct-h/[m(m+1)]`. Thus the smallest optimal integer
depth :math:`m_*` is the first positive integer satisfying
:math:`m_*(m_*+1)\ge h/(ct)`. Equality gives a tie with
:math:`m_*+1`. Write :math:`d_*=q(m_*)/(h+cm_*)`.
Every feasible design has precision at most :math:`Bd_*`,
by summing the per-batch density bound. Repeating batches of
size :math:`m_*` uses
:math:`\lfloor B/(h+cm_*)\rfloor` batches and loses
less than :math:`q(m_*)` precision relative to that upper
bound. The design is exactly optimal if the budget is a
positive multiple of the cost of that batch. It is asymptotically
optimal in precision as the budget grows.

The replay checks the finite-budget solution against an
independent exact recursion and illustrates the change in the
preferred depth with the size of the shared error.

.. code-block:: console

   python -m tools.risk_research.replicate_batch_budget_demo

One depth when the shared covariance is uncertain
-------------------------------------------------

Suppose the shared variance multiplier is only known to lie in an
interval :math:`[a,b]` with :math:` 0\le a\le b`. Choose a depth
:math:`m` before sampling and open
:math:`g_m=\lfloor B/(h+cm)\rfloor` batches at that depth. Equal
weights on the batch means are optimal for every :math:`t` in
the interval, so the estimator can use those weights without
knowing :math:`t`.

Let :math:`P_B(t)` be the exact finite-budget precision of the
oracle that knows :math:`t` and can use unequal batch depths.
The worst ratio of prediction risk to the oracle risk for the
chosen uniform depth is exactly

.. math::

   \max_{a\le t\le b}\frac{P_B(t)}{g_m q(m)}
   =
   \max\left\{\frac{P_B(a)(a+1/m)}{g_m},
              \frac{P_B(b)(b+1/m)}{g_m}\right\}.

Evaluate the finite-budget oracle at the two endpoints and
minimize this expression over the feasible depths
:math:` 1\le m\le\lfloor(B-h)/c\rfloor`. This gives the
minimax relative-risk design among uniform depths, including
budget rounding and the possibility that the oracle uses
unequal depths.

For any fixed budget-feasible depths :math:`j_i` and fixed
weights :math:`v_i` summing to one, the risk after dividing out
the common trace factor is affine in :math:`t`. It is
:math:`\sum_i(t+1/j_i)v_i^2`. Its infimum over all depths and
weights is the oracle risk :math:`Q(t)=1/P_B(t)>0`, which is
concave as an infimum of affine functions. If the risk
:math:`N(t)` of a fixed design and weights satisfies
:math:`N(s)\le rQ(s)` at both endpoints :math:`s=a,b`, then this
inequality holds throughout the interval. Interpolate the two
inequalities and use affinity of :math:`N` and concavity of
:math:`Q`. The minimum such :math:`r` is the larger of the two
endpoint ratios.

For example, with :math:`(B,h,c)=(37,7,2)` and
:math:`t\in[0,1]`, one minimizer opens two batches of five
readings and has worst risk ratio :math:` 3/2`. The endpoint
oracles use one batch of fifteen at zero and three batches of
sizes two, three and three at one.

The replay also compares the endpoint calculation to exact
oracle values at interior points of several uncertainty
intervals, including intervals that contain zero.

Minimax allocation with unequal depths and fixed weights
--------------------------------------------------------

The endpoint reduction also applies when the batch depths
:math:`m_i` differ. Choose scalar weights :math:`w_i` in advance
with :math:`\sum_i w_i=1`. Then the relative risk is

.. math::

   P_B(t)\sum_i (t+1/m_i)w_i^2.

The fixed-weight risk is affine in :math:`t`. Thus only
the endpoint ratios :math:`L_a(w)` and
:math:`L_b(w)` need to be minimized in the worst case, where

.. math::

   L_s(w)=P_B(s)\sum_i(s+1/m_i)w_i^2 .

For :math:` 0\le\lambda\le1` define

.. math::

   D_i(\lambda)=\lambda P_B(a)(a+1/m_i)
                    +(1-\lambda)P_B(b)(b+1/m_i),\qquad
   J(\lambda)=\left(\sum_i D_i(\lambda)^{-1}\right)^{-1}.

The minimum of the mixed endpoint objective
:math:`\lambda L_a+(1-\lambda)L_b` is :math:`J(\lambda)`,
with unique weights :math:`w_i(\lambda)=J(\lambda)/D_i(\lambda)`.
This follows from Cauchy--Schwarz, and the weights are
positive. The function :math:`J` is concave as the pointwise
minimum of affine functions of :math:`\lambda`. By differentiating
its explicit formula,
:math:`J'(\lambda)=L_a(w(\lambda))-L_b(w(\lambda))`.
At an interior maximizer the endpoint risks are equal. At a
maximizer :math:`\lambda=0` the second endpoint is worst, and at
:math:`\lambda=1` the first endpoint is worst, by the one-sided
derivative signs. In every case the chosen weights attain the
lower bound :math:`\max_\lambda J(\lambda)` on the worst risk.
Bisection on the derivative therefore suffices when both
endpoint risks are active.

For a fixed number of batches :math:`g`, the budget-filling
balanced allocation from the known-variance problem is again
optimal. Indeed, :math:`D_i(\lambda)=A_\lambda+B_\lambda/m_i`
with :math:`A_\lambda\ge0` and :math:`B_\lambda>0`. For every
:math:`\lambda`, the reciprocal
:math:`m_i/(A_\lambda m_i+B_\lambda)` is increasing with
nonincreasing increments. Thus balancing with the full reading
count maximizes the sum of reciprocals and minimizes
:math:`J(\lambda)` pointwise. It also minimizes the maximum of
:math:`J(\lambda)`. Comparing the balanced allocations for all
feasible batch counts gives a global minimizer among fixed
scalar weights and deterministic batch depths. Here an oracle
that knows :math:`t` is still allowed to choose its own depths
and weights for each :math:`t`.

In the same :math:`(B,h,c)=(37,7,2)` example, the minimax
allocation opens batches of sizes five and six and uses
weights :math:`(5/11,6/11)`. The worst relative risk is
:math:` 15/11`, compared with :math:` 3/2` for a single
common depth.

The replay checks the fixed-weight construction by enumerating
all feasible depth multisets for small budgets. For each
multiset it evaluates a rational lower bound from the mixed
endpoint objective and an upper bound from the larger endpoint
risk of the proposed weights.
