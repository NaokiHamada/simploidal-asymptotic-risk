Learning a hidden efficient slice before Pareto probing
=======================================================

The ZDT3 experiments in :doc:`zdt3_dominance_certificates`
and :doc:`zdt3_joint_structure_fit` supply the efficient slice.
The following variant keeps the same Pareto front and hides its
input location. The discovery budget now pays to estimate the
slice before certifying Pareto structure. Both phases query the
same noisy objective oracle.

For :math:`t\in[0,1]` and :math:`z\in[0,1]^d`, let

.. math::

   g(z)=1+c\|z-\theta\|^2,\qquad c=9/d,\qquad
   f_1(t,z)=t,\qquad
   f_2(t,z)=g(z)-\sqrt{tg(z)}-t\sin(10\pi t).

The unknown vector :math:`\theta\in[0,1]^d` is fixed.
The second objective is read with independent centered Gaussian
noise of known variance :math:`\sigma^2>0`. The oracle can be
queried at any specified input in the box. For fixed :math:`t`,
the second objective increases in :math:`g`, with derivative
between one half and one. Thus the efficient slice is
:math:`z=\theta` and its objective curve is the original ZDT3
slice. This is a translated quadratic-distance variant of the
benchmark, with known dependence on :math:`t` and unknown
nuisance coordinates.

Learning the slice by balanced contrasts
----------------------------------------

At :math:`t=0` the second objective is :math:`g(z)`. For a sign
vector :math:`s\in\{-1,1\}^d`, query both vertices
:math:`z_+=(1+s)/2` and :math:`z_-=(1-s)/2`. The expected
reading at :math:`z_+` minus the reading at :math:`z_-` is

.. math::

   -2c\,s^\top(\theta-\mathbf1/2).

Choose :math:`M` sign vectors as the rows of a matrix
:math:`S` with :math:`S^\top S=MI_d`. The first :math:`d`
columns of a Sylvester Hadamard matrix give such a design
at any power of two :math:`M\ge d`. With contrast vector
:math:`Y`, the linear estimate is
:math:`\widetilde\theta=\mathbf1/2-S^\top Y/(2cM)`.
It has independent component errors with variance
:math:`\sigma^2/(2c^2M)`. Clip coordinates into the feasible
box to obtain :math:`\widehat\theta`. This can only reduce
its Euclidean error. At :math:`R=2M` calls, the clipped fit
satisfies both

.. math::

   \mathbb E\|\widehat\theta-\theta\|^2
     \le \frac{d\sigma^2}{c^2R},\qquad
   \|\widehat\theta-\theta\|^2
     \le \frac{\sigma^2}{c^2R}\,q_{d,1-\alpha}

with probability at least :math:`1-\alpha` for the second
inequality, where :math:`q_{d,1-\alpha}` is the chi-square
quantile. A larger budget can repeat the orthogonal design
and use all full blocks. The concentration event concerns
new full objective calls, two per contrast.

This design attains the minimax order
:math:`d\min(1,\sigma^2/(c^2R))` for squared error once
:math:`R` permits a full balanced block. At high noise the
box center alone gives a squared error bound of :math:`d/4`.
For the lower bound, take the hypercube
:math:`\theta_i=1/2\pm a` with :math:`a\le1/4`. Flipping
one coordinate changes :math:`g(z)` at any query by at most
:math:`2ca`; since the derivative of :math:`f_2` in
:math:`g` is at most one, the same bound holds for the second
objective. The transcript relative entropy between neighboring
vertices is therefore at most :math:`2Rc^2a^2/\sigma^2`
by the Gaussian likelihood and the chain rule, also for
adaptive queries. Take
:math:`a=\min(1/4,\sigma/(4c\sqrt R))`. Total variation
between each neighboring pair is then bounded away from one.
A wrong coordinate sign costs at least :math:`a^2` in squared
error. Averaging the sign-testing bound over the hypercube and
summing over coordinates gives the stated lower order.

For comparison, querying one coordinate per complementary
pair with other coordinates held at one half gives one
scalar contrast. With evenly distributed calls its total
variance is of order :math:`d^2\sigma^2/(c^2R)` before
clipping. Balanced signs collect information on every
coordinate in each pair.

When each probe can change only a few coordinates
-------------------------------------------------

Some instruments can vary only :math:`k` nuisance coordinates
in one call. Model this by requiring at most :math:`k`
coordinates of each queried :math:`z` to differ from one half.
At budgets of at least a sufficiently large constant times
:math:`d`, the minimax slice squared error under this constraint
has order

.. math::

   d\min\left(1,\frac{d\sigma^2}{k c^2 R}\right).

For the upper bound, partition the coordinates into
:math:`q=\lceil d/k\rceil` groups of size at most :math:`k`.
In each group use complementary Hadamard probes, with every
other coordinate at one half. Divide the budget approximately
evenly over groups and use complete blocks. When
:math:`R` is a sufficiently large multiple of :math:`d`,
rounding to complete blocks leaves order :math:`R/q` calls
per group. The total coordinate variance is at most order
:math:`d q\sigma^2/(c^2R)`, and :math:`q\asymp d/k`.
At large noise the center of the cube gives the first bound.

For the lower bound use the same unknown-parameter hypercube
with coordinates :math:`1/2\pm a`. A coordinate flip at
index :math:`i` does not change the objective at all when the
query leaves that coordinate at one half. It changes its
mean by at most :math:`2ca` otherwise. For a fixed true
hypercube vertex, sum the entropy bounds for flipping each
of its :math:`d` coordinates. At each query only
:math:`k` contributions can be nonzero, so the sum is
at most :math:`2Rk c^2 a^2/\sigma^2`. Average over
vertices and coordinate flips, then use Jensen's inequality
for the corresponding total-variation bounds. Taking
:math:`a=\min(1/4,\sigma\sqrt d/(4c\sqrt{kR}))`
makes the average total variation bounded away from one.
The coordinate sign losses give the stated lower bound,
including for adaptive choice of the modified coordinates.

Using the approximate slice for structural certificates
-------------------------------------------------------

Freeze the estimated slice and spend the remaining calls on
sites :math:`(t,\widehat\theta)`. The true mean second
objective there exceeds the objective on the efficient slice
by an amount in :math:`[0,D]` on the calibration event, where

.. math::

   D=\frac{\sigma^2}{cR}q_{d,1-\alpha}.

This follows from the derivative interval for :math:`f_2`
and the chi-square bound. For a structural query with sample
mean :math:`\bar Y` and simultaneous radius :math:`r`, use
:math:`[\bar Y-r-D,\bar Y+r]` as the confidence interval for
the efficient slice response. Fresh errors in the structural
phase admit the same query-and-repeat union bound as in
:doc:`zdt3_dominance_certificates`. Using these intervals in
the Lipschitz dominance rule gives a joint error bound by
adding the two phase failure probabilities. It accounts for
both the cost of finding the slice and the risk of mistaking
its approximation error for Pareto structure.

Replaying the hidden-slice comparison
-------------------------------------

.. code-block:: console

   python -m tools.risk_research.zdt3_hidden_slice_demo

The experiment uses 29 unknown nuisance coordinates and Gaussian
noise of standard deviation 0.02. Each run has 640 oracle calls.
The two calibration designs spend 64, 128 or 256 of them learning
the slice before the same adaptive dominance policy uses the
remainder. The coordinate design cycles through complementary
one-coordinate pairs. The balanced design uses a Hadamard matrix
of order equal to its pair count.

.. list-table:: Median quantities over 24 noisy runs
   :header-rows: 1

   * - Calibration calls
     - Design
     - Slice squared error
     - Slice objective allowance
     - Certified dominated share
     - Represented Pareto components
   * - 64
     - Balanced
     - 0.001618
     - 0.000940
     - 0.70689
     - 5
   * - 64
     - Coordinate
     - 0.051858
     - 0.030091
     - 0.68145
     - 4
   * - 128
     - Balanced
     - 0.000901
     - 0.000470
     - 0.70441
     - 5
   * - 128
     - Coordinate
     - 0.029497
     - 0.015045
     - 0.69516
     - 5
   * - 256
     - Balanced
     - 0.000478
     - 0.000235
     - 0.69552
     - 5
   * - 256
     - Coordinate
     - 0.013529
     - 0.007523
     - 0.68231
     - 5

Reachability of the five components is scored from the known
benchmark at an objective tolerance of 0.14. There were no
false interval exclusions. The slice allowance failed to cover
the true squared error in one run for each design at 64 calls
and for the balanced design at 128 calls. The combined test is
calibrated by adding the two phase errors. In this fixture the
balanced design at 64 calls yields the largest certified share,
while additional calibration calls improve the slice itself.

A separate calibration replay restricts the number of coordinates
that can leave one half. It uses complete Hadamard blocks on groups
and spends at most 256 calls. Limits of 1, 3, 8 and 29 coordinates
use 232, 240, 256 and 256 calls, respectively. In 96 runs per
limit the median squared errors are 0.015142, 0.004941, 0.001886
and 0.000443. The replay checks the active-coordinate count for
every probe and reports the actual calls used by complete blocks.

Unknown coordinate-specific quartic terms
-----------------------------------------

Consider a separable nuisance function whose quartic distortion varies by
coordinate,

.. math::

   g(z)=1+c\sum_{i=1}^d\left[(z_i-\theta_i)^2+
                         \lambda_i(z_i-\theta_i)^4\right],
   \qquad 0\le\lambda_i\le1.

The quadratic coefficient is known and positive. Both :math:`\theta`
and :math:`\lambda` are unknown. The same efficient slice and
structural objective apply. Probing only vertices can fail even with
noiseless readings at every vertex and every :math:`t`. For two
coordinates write the parameter pair as the offset from one half and the
quartic coefficient. Choose :math:`(1/4,0)` and
:math:`(1/5,25/58)`. These pairs yield identical differences between
the readings at zero and one. Exchanging them therefore leaves the
sum of the two coordinate contributions unchanged at every vertex.
It exchanges two distinct coordinates of the efficient slice.

.. prf:proposition:: Two-radius calibration with unknown quartic coefficients
   :label: prop-zdt3-hidden-quartic-slice-calibration

   Use an orthogonal sign block of :math:`M\ge d` rows at each
   radius :math:`1/2` and :math:`1/4`. With independent Gaussian
   reading errors of common variance :math:`\sigma^2` and total
   calibration budget :math:`R=4M`, the clipped estimator below
   satisfies, with probability at least :math:`1-\alpha`,

   .. math::

      \|\widehat\theta-\theta\|^2
        \le \frac{562\sigma^2}{9c^2R}\,q_{2d,1-\alpha}.

   Once a complete block at both radii fits in the budget, the minimax
   expected squared error is of order
   :math:`d\min(1,\sigma^2/(c^2R))`. For subsequent structural probes,
   twice :math:`c` times the displayed upper bound is a simultaneous
   upper bound on the upward bias in the second objective.

.. prf:proof::

   Put :math:`h=\theta-\mathbf 1/2`,
   :math:`v_i=\lambda_i h_i`, and :math:`w_i=h_i+2v_i h_i^2`.
   Expand the objective difference at :math:`t=0` between
   :math:`\mathbf 1/2+r s` and :math:`\mathbf 1/2-r s`.
   Its mean is :math:`-4cr\,s^\top(w+2r^2 v)`.
   Let :math:`D_r` be the least-squares estimate of
   :math:`w+2r^2 v` obtained by dividing the difference by
   :math:`-4cr` and using the orthogonal sign matrix. Its
   covariance is :math:`\sigma^2 I/(8c^2r^2 M)`.
   Use independent readings at the two radii, including any
   coincident probes, and put

   .. math::

      \widehat w=(4D_{1/4}-D_{1/2})/3,\qquad
      \widehat v=8(D_{1/2}-D_{1/4})/3.

   For each coordinate, solve the following equation for the nonnegative
   root.

   .. math::

      x+2\max(0,\operatorname{sign}(\widehat w_i)\widehat v_i)x^2
        =|\widehat w_i|.

   Clip the root at
   :math:`1/2`, give it the sign of :math:`\widehat w_i`,
   and add one half to obtain :math:`\widehat\theta_i`.
   When the estimated sign is correct, the inverse has Lipschitz
   constant one in the right-hand side. At the true root
   :math:`|h_i|`, the perturbation in the quadratic term is at
   most :math:`|\widehat v_i-v_i|/2`, since projecting the coefficient
   onto the correct half-line reduces its error. Clipping reduces the
   root error. When the signs disagree, the estimated root is at most
   :math:`|\widehat w_i|` and the true root at most
   :math:`|w_i|`, so the signed error is at most
   :math:`|\widehat w_i-w_i|`. In either case,

   .. math::

      |\widehat\theta_i-\theta_i|
          \le|\widehat w_i-w_i|+|\widehat v_i-v_i|/2.

   For the errors :math:`e_r=D_r-(w+2r^2v)` this is at
   most :math:`5|e_{1/2,i}|/3+8|e_{1/4,i}|/3`. The two
   variances are :math:`2\sigma^2/(c^2R)` and
   :math:`8\sigma^2/(c^2R)`. Standardize the Gaussian errors
   and apply Cauchy–Schwarz to each coordinate. The constant is
   :math:`2(5/3)^2+8(8/3)^2=562/9` and the sum of the
   standardized squares has :math:`2d` degrees of freedom.
   Its expectation gives the upper risk order, with the box center
   supplying a bound at high noise. The quadratic subfamily
   :math:`\lambda=0` gives the matching lower order for all
   adaptive queries by the hypercube argument above.

   The displacement lies in :math:`[-1,1]^d` by clipping.
   Fourth powers are at most squares in that box, so
   :math:`g(\widehat\theta)-1\le 2c\|\widehat\theta-\theta\|^2`.
   The upper derivative bound of one transfers this to the one-sided
   structural allowance. Use fresh structural readings and add the
   two phase error probabilities as in the quadratic benchmark.

Choosing the radii and repeat counts
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The pair of radii above minimizes the preceding confidence bound when
the repeat counts can also be optimized. Write :math:`0<a<b\le1/2`
for the inner and outer radii and :math:`M_a,M_b` for their numbers
of sign rows. For arbitrary radii, the same inversion bound gives
the coordinate error upper bound

.. math::

   \frac{a^2+1/4}{b^2-a^2}|e_b|
       +\frac{b^2+1/4}{b^2-a^2}|e_a|.

After inserting the contrast variances and applying Cauchy–Schwarz,
the coefficient multiplying the chi-square quantile is

.. math::

   \frac{\sigma^2}{8c^2}
      \left(\frac{u_a^2}{M_a}+\frac{u_b^2}{M_b}\right),
   \qquad
   u_a=\frac{b^2+1/4}{a(b^2-a^2)},\qquad
   u_b=\frac{a^2+1/4}{b(b^2-a^2)}.

With :math:`M_a+M_b=R/2`, the continuous minimum allocates
rows in proportion to :math:`u_a,u_b`. The minimized coefficient
is proportional to the square of

.. math::

   u_a+u_b=\frac{a^2-ab+b^2+1/4}{ab(b-a)}.

At fixed ratio :math:`t=a/b` this strictly decreases with
:math:`b`. At :math:`b=1/2` it becomes
:math:`4/[t(1-t)]-2`, minimized at :math:`t=1/2`.
Thus the optimal radii for this bound are one quarter and one half,
and the ideal outer-to-inner row ratio is :math:`5:16`. The factor
in the confidence bound drops from :math:`562/9` to :math:`49`
before rounding to complete sign blocks. At the chosen radii, the
best feasible block allocation is found by minimizing the displayed
one-variable expression over the possible outer counts.

.. code-block:: console

   python -m tools.risk_research.zdt3_quartic_slice_calibration_demo

The replay checks the exact rational alias at the vertices and compares
equal and optimized two-radius allocations with the quadratic estimator
applied to the same number of vertex readings. At 256 of 1,024 calls for
calibration, the outer and inner radii receive 32 and 96 sign pairs in
the optimized allocation. The median squared slice errors over 32
trials are 0.001651, 0.001297, and 0.342068, respectively. The adaptive
dominance rule spends the remaining calls using the optimized
two-radius allowance. The certified dominated share at that split has
median 0.77901. The 128, 256 and 512 call splits all have median five
represented components, with no false exclusions or missed calibration
bounds in this fixture.
