Repeated proxy labels for support validation
============================================

With a single noisy binary chart label, the positive false
label rate can make the required site count quadratic in the
inverse omitted mass. Independent new proxy labels at the
same site create a different budget trade-off. The calculation
below compares adaptive and predetermined label counts, with
an opening price and a cap on labels per site.

Use the two-chart model of :doc:`noisy_chart_labels`, with
known symmetric label error :math:`0<\eta<1/2`. The exact
coordinate is observed at the opened site. Each independent
proxy label disagrees with that coordinate with probability
:math:`\eta` at a retained site or :math:`1-\eta` at an
omitted site. Opening a site costs :math:`p\ge0`, and each
proxy label costs one. Site tests use at most :math:`H`
labels and the total cost is bounded on every outcome. Write

.. math::

   \gamma=1-2\eta,\qquad L=\log((1-\eta)/\eta),\qquad D=\gamma L.

Here :math:`D` is the relative entropy per proxy label in either
direction between the two site types. The opening model has no
additional observation that reveals the omitted status. Repeated
labels are independent at a site conditional on its true chart
and coordinate. The first proxy label is charged at every site.

.. prf:theorem:: Sharp budget with repeatable binary chart labels
   :label: thm-repeated-chart-label-budget

   Fix type-I and type-II error bounds strictly between zero and
   one half. For :math:`0<\varepsilon\le1/8` and a cap at least
   a sufficiently large multiple of
   :math:`\gamma^{-2}+\log(1/\varepsilon)/D`, the least budget
   for testing zero omission against weighted omission at least
   :math:`\varepsilon` has order

   .. math::

      \frac{p+\gamma^{-2}}{\varepsilon}

   under adaptive acquisition. If the number of labels at each
   site is fixed before observing the proxy labels, the least
   budget has order

   .. math::

      \frac{p+\max\{1,\log(1/\varepsilon)/D\}}{\varepsilon}.

   The constants are uniform in the label error, opening price
   and omitted-mass tolerance. Both lower bounds hold for any
   repeat cap.

.. prf:proof::

   For adaptive acquisition, consider a sequential test at one
   site. A disagreement adds :math:`L` to the log likelihood
   ratio of the omitted type against the retained type, and
   agreement subtracts :math:`L`. Stop on crossing above
   :math:`a=\log(CS)` or below :math:`-b`, where :math:`S`
   is the planned number of sites, :math:`b` is a sufficiently
   large constant, and :math:`C` depends only on the error
   bounds. Stop at the cap if neither boundary is hit. The
   likelihood-ratio martingale bounds a false confirmation
   by :math:`e^{-a}` per site. Under a retained site, the mean
   log increment is :math:`-D`. The bounded stopping time
   :math:`T` therefore has expected count at most
   :math:`(b+L)/D`, because the final log likelihood ratio is
   always at least :math:`-b-L`. This is order at most
   :math:`\gamma^{-2}` using :math:`L\ge2\gamma`.

   Under an omitted site, the chance of crossing the lower
   boundary is at most :math:`e^{-b}`. Generate the full cap of
   readings before analyzing that event. If the unstopped sum
   at the cap is at least :math:`a` and the lower boundary was
   not crossed, the site is confirmed. Its mean at the cap is
   :math:`HD`. When :math:`HD\ge2a`, Hoeffding's inequality on
   the signed unit increments bounds the chance of falling
   below :math:`a` by :math:`e^{-H\gamma^2/8}`. Thus the cap
   condition gives an omitted-site confirmation probability at
   least one half. With :math:`S` of order
   :math:`1/\varepsilon`, and site independence, the
   probability of no confirmation under the alternative is
   at most :math:`(1-\varepsilon/2)^S`. The null expected
   cost of the planned tests is at most a constant times
   :math:`S(p+\gamma^{-2})`. Stop and reject if the allowed
   budget is about to be exceeded. Under the null, Markov's
   inequality controls this event at a sufficiently large
   multiple of the expected cost, and the union bound
   controls false confirmations. Stopping for the budget can
   only lower the alternative acceptance probability.

   For the adaptive lower bounds take the symmetric alternative
   whose omission probability per site equals :math:`\varepsilon`,
   independently of its uniform coordinate. Couple the null
   and alternative using independent omission marks. The
   null labels ignore all marks, and the alternative changes
   the label distribution at marked sites. The transcript
   agrees until a marked site is opened, giving total
   variation at most :math:`N\varepsilon/(p+1)` at budget
   :math:`N`. Also augment both laws by the same marks, without
   giving them to the procedure. Under the null the choices
   of sites and repeat counts are independent of their marks.
   The chain rule for relative entropy from the null to the
   alternative on the augmented transcript charges :math:`D`
   per label at a marked site. The null expected charge is
   at most :math:`N\varepsilon D`. The total-variation bound
   by relative entropy gives the lower bound of order
   :math:`1/(\varepsilon D)`. When :math:`\eta\ge1/4`,
   :math:`D` is comparable to :math:`\gamma^2`. When
   :math:`\eta<1/4`, :math:`\gamma^{-2}\le4` and opening
   sites already gives the claimed lower bound.

   For a predetermined upper bound, classify each site by
   majority at a common depth :math:`m`. The opposite
   hypothesis error at either site type is at most
   :math:`e^{-m I}`, where
   :math:`I=-\tfrac12\log(1-\gamma^2)` is the Chernoff rate
   for reaching one half. The logarithm power series gives
   :math:`D\le4I`. Choose :math:`m` of order
   :math:`\max\{1,\log(1/\varepsilon)/D\}`, with a constant
   large enough to control false confirmations over :math:`S`
   sites. The cap allows that depth. Omitted-site confirmation
   again has probability at least one half. This proves the
   fixed-design upper bound.

   For the predetermined lower bound use the same symmetric
   mixture at each site. For depth :math:`m`, let :math:`P_0`
   and :math:`P_1` be the all-retained and all-omitted label
   laws. The mixture :math:`(1-\varepsilon)P_0+\varepsilon P_1`
   has squared Hellinger distance from :math:`P_0` bounded
   above, up to a universal constant, by

   .. math::

      \min\{\varepsilon,\varepsilon^2(e^{mD_2}-1)\},\qquad
      D_2=\log\left(1+\frac{\gamma^2}{\eta(1-\eta)}\right).

   The first bound follows by domination by
   :math:`(1-\varepsilon)P_0` and the second by chi-square
   divergence and tensorization for the two site types.
   The order-two rate :math:`D_2` is comparable to :math:`D`
   uniformly. For :math:`\gamma\le1/2`, both are comparable
   to :math:`\gamma^2`. For :math:`\gamma>1/2`, use the
   inequalities :math:`D\le D_2\le L\le2D`. The first is
   Jensen's inequality and the second follows from
   :math:`1+3\gamma^2\le(1+\gamma)^2` after writing
   :math:`e^{D_2}=(1+3\gamma^2)/(1-\gamma^2)`.

   Put :math:`k=\log(1/\varepsilon)/D_2`. When
   :math:`m\ge\max(1,k)`, the distance per unit charge is
   at most a constant times :math:`\varepsilon/(p+\max(1,k))`.
   When :math:`1\le m<k`, convexity on :math:`[0,k]` gives
   :math:`e^{mD_2}-1\le(m/k)(1/\varepsilon-1)`. The same
   per-cost bound follows since :math:`m(p+k)\le k(p+m)`.
   Sum these per-site distances using tensorization and the
   hard budget, then use the bound on total variation by
   Hellinger distance. A predetermined random schedule can
   be conditioned on its ancillary random seed.

For a fixed positive proxy error the adaptive budget is of order
:math:`1/\varepsilon` at a bounded opening price, while the fixed
budget has an additional logarithmic factor. A large opening price
can dominate both depth terms. As :math:`\eta` tends to zero, the
fixed penalty diminishes because a single disagreement can become
strong evidence. These conclusions depend on the independent
proxy label channel available for repeats on one site.

Replaying the comparison
------------------------

.. code-block:: console

   python -m tools.risk_research.repeated_chart_labels_demo

The seed uses label error 0.15, opening price 1, total budget
1,600 and cap 48. Sequential and fixed-depth thresholds both
use a nominal family error bound of 0.05. Each line below
uses 512 independent trials per hypothesis. The fixed tests
confirm a site when the count of disagreements exceeds a
Bonferroni-adjusted binomial threshold.

.. list-table:: Support detection with 1 percent omitted sites
   :header-rows: 1

   * - Design
     - Planned sites
     - Null rejections
     - Alternative rejections
   * - Sequential
     - 260
     - 30
     - 472
   * - Fixed depth 1
     - 800
     - 0
     - 0
   * - Fixed depth 4
     - 320
     - 0
     - 0
   * - Fixed depth 8
     - 177
     - 30
     - 427
   * - Fixed depth 16
     - 94
     - 6
     - 316
   * - Fixed depth 24
     - 64
     - 9
     - 239
   * - Fixed depth 48
     - 32
     - 23
     - 145

No simulation exceeded the hard budget. The sequential median
charge was 1,000 under the null and 258.5 under the alternative.
The fixed designs charged 1,568 to 1,600 units. The simulation
compares these particular fixed-depth rules; the theorem's
lower bound also applies to other tests at predetermined depths.
