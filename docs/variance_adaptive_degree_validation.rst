Reusing variance pilots in paired validation
============================================

The optimal fixed allocation in :doc:`paired_degree_validation`
uses the reading variances. When the variances differ across the
validation nodes and are unknown, repeats can estimate them.
This is a weighted form of adaptive Neyman allocation, as studied
by `Zhao`_. The Gaussian model permits finite-sample inference
using the initial and later readings in the same site mean.

Condition on the two fitted candidates and use their contrast
weights :math:`a_j` and constant term :math:`d_0`. At node
:math:`j` the independent readings have law
:math:`N(\mu_j,\sigma_j^2)` with positive variance. The target
contrast is :math:`D=d_0-2\sum_j a_j\mu_j`.

.. prf:proposition:: Conditional inference after variance-based allocation
   :label: prop-variance-adaptive-validation

   At each node, reveal only the successive centered increments

   .. math::

      Z_{j,t}=\sqrt{\frac{t-1}{t}}
         \bigl(Y_{j,t}-\overline Y_{j,t-1}\bigr),
      \qquad t\ge 2,

   when making allocation or stopping decisions. The final counts
   :math:`N_j\ge1` at nodes with nonzero weights obey a deterministic
   hard budget. Conditional on the variance-based history, the
   estimate :math:`d_0-2\sum_j a_j\overline Y_{j,N_j}`, which
   includes all readings, has law

   .. math::

      N\left(D,\ 4\sum_j \frac{a_j^2\sigma_j^2}{N_j}\right).

.. prf:proof::

   On a fixed prefix of length :math:`n` at one node, the coefficient
   rows of the :math:`n-1` increments and of
   :math:`\sqrt n\,\overline Y_{j,n}` form an orthonormal basis of
   :math:`\mathbb R^n`. Each increment row has unit norm, sums to
   zero, and is orthogonal to every earlier row because it is
   constant on that earlier row's support. Gaussianity then makes
   the prefix mean independent of the prefix increments.

   For each terminal count vector, the event that the policy stops
   at those counts with a given variance-based history depends only
   on increments from the corresponding prefixes and the policy's
   independent random seed. The fixed-prefix means are jointly
   independent of that information, with variances
   :math:`\sigma_j^2/N_j`. Apply their normal law on each terminal
   count event. The positive costs and hard cap allow finitely many
   count vectors.

For a fixed pilot size :math:`m\ge2` at all :math:`k` contributing
nodes, let :math:`S_j^2` be the pilot variance and
:math:`\nu=m-1`. Use the simultaneous upper bounds

.. math::

   U_j=\frac{\nu S_j^2}{\chi^2_{\nu}(\gamma/k)},

where :math:`\chi^2_{\nu}(p)` is the :math:`p` quantile of a
chi-square distribution. With probability at least :math:`1-\gamma`
these cover all :math:`\sigma_j^2`. The proposition gives a
two-sided normal interval with variance upper bound
:math:`4\sum_j a_j^2 U_j/N_j` and noncoverage at most
:math:`\alpha+\gamma`. The pilot bounds remain valid through
subsequent variance-based allocation. One can also spread the
chi-square error across all possible prefix lengths in advance
and intersect the upper bounds through the observed terminal prefix
to use additional variance contrasts for calibration.

Loss from estimating the variances
----------------------------------

Let a reading cost :math:`c_j>0` at node :math:`j`, write
:math:`C_0=\sum_j c_j`, and set :math:`T=B-(m+1)C_0>0`.
The pilot can determine final counts

.. math::

   N_j=m+
   \left\lceil
      \frac{T\,|a_j|S_j}{\sqrt{c_j}\sum_i|a_i|S_i\sqrt{c_i}}
   \right\rceil.

The cost is at most :math:`B` and includes the pilot. Put
:math:`b_j=|a_j|\sigma_j\sqrt{c_j}`,
:math:`q_j=b_j/\sum_i b_i` and :math:`e_j=S_j/\sigma_j`.
The known-variance continuous optimum has variance
:math:`V_B=4(\sum_j b_j)^2/B`. The rounded design satisfies

.. math::

   \frac{V(N)}{V_B}
   \le \frac{B}{T}
          \left(\sum_j q_j e_j\right)
          \left(\sum_j q_j/e_j\right).

Dropping the initial :math:`m` counts and replacing the rounded
counts by their fractional values can only increase the variance.
Substituting the fractional counts gives the displayed product.
If :math:`\ell\le e_j\le u` everywhere, the product is at most
:math:`(u+\ell)^2/(4u\ell)`. For :math:`e` on this interval,
:math:`e+u\ell/e\le u+\ell`. Average and use the arithmetic
mean bound on the product. Thus small uniform relative errors
in the pilot scale contribute quadratically to the allocation factor.
The chi-square quantiles at tail probability :math:`\gamma/(2k)`
give a simultaneous choice of :math:`\ell,u`.

Replaying the variance calibration
----------------------------------

.. code-block:: console

   python -m tools.risk_research.variance_adaptive_degree_validation_demo

The replay checks orthogonality of the unnormalized centered
increment rows in exact rational arithmetic and compares
allocation and confidence coverage for a 12-node contrast.
The allocation strategies use the same simulated reading streams.

With 360 total readings and eight pilot readings at each node, the
median conditional variance was 0.001304 for equal allocation,
0.000967 after one variance update, 0.000941 after two updates,
and 0.000909 for allocation with the true variance and the same
pilot count floor. The corresponding wrong-sign counts were 40,
18, 16 and 15 out of 512. These are sign decisions without a
confidence requirement. All intervals from the initial
variance upper bounds covered in this run. Median half-widths
ranged from 0.209 to 0.257 for a loss margin of 0.055.
The initial bounds were simultaneous in 509 of 512 runs.

.. _Zhao: https://arxiv.org/abs/2309.08808
