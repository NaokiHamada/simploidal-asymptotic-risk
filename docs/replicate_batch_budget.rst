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
