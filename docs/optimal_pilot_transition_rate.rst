Optimal expected risk near a batch-depth transition
===================================================

Near one change between adjacent optimal batch depths,
the logarithmic factor in the upper bound of
:doc:`sequential_pilot_depth` can be removed from the
expected risk. The resulting rate
:math:`1+O(B^{-1/2})` matches the allocation lower bound
in :doc:`pilot_depth_lower_bound`.

Stage-dependent stopping radii
------------------------------

Use the same fixed-coordinate Gaussian model, uncertainty
interval :math:`[a,b]` with :math:`a>0` and one
transition :math:`t_\times`. Keep the geometric pilot
blocks :math:`g_j=2^j` and the cap of half the budget.
Let :math:`J` be the last possible block and
:math:`N=g_J`. Thus :math:`N\asymp B` for fixed costs.
The estimates :math:`\widehat t_j` from the individual
blocks are projected onto :math:`[a,b]`.

Write :math:`e_j=\widehat t_j-t`. The normalized
chi-squared bounds used in :doc:`sequential_pilot_depth`
give constants :math:`A,c_1>0`, uniform in
:math:`t\in[a,b]`, such that

.. math::

   \Pr_t(|e_j|\ge z)\le A\exp(-c_1g_j z^2),\qquad z>0.

For :math:`z\le b-a` apply those bounds with
:math:`x=z/[4(b+1/m_0)]<1/2` to the two factors of
the F statistic. Larger errors are impossible after
projection. Integrating the tail gives
:math:`\mathbb E_t e_j^2\le A/(c_1g_j)`.

At block :math:`j` use the radius

.. math::

   r_j=\left[\frac{2}{c_1g_j}
                     \log\left(\frac{\mathrm eN}{g_j}\right)\right]^{1/2}.

Stop when :math:`|\widehat t_j-t_\times|>r_j` or
at the cap. Use the stopping estimate to choose the fitting
depth and the weights for pooling the means. The radius
depends on the size of the current block relative to the
largest possible block.

Expected loss of the depth decisions
------------------------------------

Put :math:`\Delta=|t-t_\times|`. For an early wrong
stop in block :math:`j<J` we must have
:math:`|e_j|\ge\Delta+r_j`. At a wrong decision in the
last block we must have :math:`|e_J|\ge\Delta`.
Using the squared radius above and the tail inequality,

.. math::

   \Pr_t(\text{wrong depth})
   \le A e^{-c_1N\Delta^2}
       + A\sum_{j<J}
           \left(\frac{g_j}{\mathrm e N}\right)^2
                 e^{-c_1g_j\Delta^2}.

Multiplying by :math:`\Delta` gives
:math:`O(N^{-1/2})` uniformly, because
:math:`\Delta e^{-c_1g\Delta^2}=O(g^{-1/2})` and
the sum of :math:`(g_j/N)^{3/2}` is bounded for
geometric block sizes. The per-unit risk loss from a
wrong fitting depth is proportional to :math:`\Delta`.

Let :math:`G` be the total number of pilot batches.
To bound :math:`\Delta\mathbb E_t G`, write the expectation
as :math:`\sum_j g_j\Pr_t(\text{reach block }j)`.
The first block has fixed size. For :math:`j>1` with
:math:`\Delta\le2r_{j-1}`, the term for block :math:`j`
after multiplying by :math:`\Delta` is at most a
constant times
:math:`\sqrt{g_{j-1}\log(\mathrm eN/g_{j-1})}`.
The sum of these bounds is :math:`O(\sqrt N)` since the
block sizes run through powers of two up to :math:`N`.
For :math:`j>1` with :math:`\Delta>2r_{j-1}`,
reaching block :math:`j` implies the preceding estimate
had error at least :math:`\Delta/2`. Its contribution is
at most :math:`A\Delta g_j\exp(-c_1g_{j-1}\Delta^2/4)`,
which is :math:`O(\sqrt{g_j})`, again summing to
:math:`O(\sqrt N)`. Thus the expected cost of
using a suboptimal pilot depth contributes
:math:`O(B^{-1/2})` to relative risk when its mean
is pooled with the fresh mean.

Risk with estimated pooling weights
-----------------------------------

The pilot and fresh means are conditionally independent as
before. If the procedure stops at block :math:`j` and
then takes :math:`k` fresh batches, the relative
quadratic penalty for estimating the pooling weights is
bounded by a fixed constant times
:math:`(G/k)e_j^2`. This follows from the expression in
:doc:`joint_pilot_fitting_budget` and the bound
:math:`Gk/(G+k)^2\le G/k`. Use
:math:`G\le2g_j` and :math:`k=\Omega(B)`.
The expected penalty is at most a constant times
:math:`B^{-1}\sum_j g_j \mathbb E_t e_j^2`, which is
:math:`O(\log B/B)`.

The optimal pooled relative risk is bounded by the
spending-weighted arithmetic mean of the pilot and
fresh per-unit risk ratios and a factor
:math:`1+O(B^{-1})` for unused budget. That arithmetic
mean is uniformly bounded on :math:`[a,b]`. Combining
its expected excess with the pooling penalty yields

.. math::

   \sup_{t\in[a,b]}
      \mathbb E_t\!\left[\frac{R_{\mathrm{reuse}}}{Q_B(t)}\right]
       \le 1+O(B^{-1/2}).

The upper bound holds for the actual weighted fit. The
allocation lower bound, which even gives the true weights
after acquisition, supplies the matching order.

.. code-block:: console

   python -m tools.risk_research.optimal_pilot_transition_rate_demo
