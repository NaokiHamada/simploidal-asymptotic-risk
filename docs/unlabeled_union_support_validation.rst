Support validation for an unlabeled union of fitted charts
==========================================================

A candidate point-cloud fit can describe several occupied chart
regions without assigning a chart label to every validation
site. This section tests outside mass of their geometric union
using repeated coordinate readings. Each region is represented
by a finite intersection of halfspaces. This allows a practical
conditional certificate after fitting several occupied arcs.

Let region :math:`i` be

.. math::

   S_i=\bigcap_{f=1}^{m_i}\{x:a_{if}^\top x\le b_{if}\},
                         \qquad \|a_{if}\|=1.

A latent point :math:`x` is covered under the null if it belongs
to the union of the :math:`S_i`. A point separated from the
union by a facet gap :math:`\Delta>0` has for each region
at least one facet with :math:`a_{if}^\top x\ge b_{if}+\Delta`.
It is the mass separated by this condition that the test targets.
Repeated readings at a site are independent :math:`N(x,\sigma^2 I)`
conditional on its latent point. A fixed known upper bound
:math:`\sigma_U\ge\sigma` can be supplied by an independent
scale calibration. Fit all regions independently of the validation
observations, and then condition on those regions.

Sequential validation without chart assignments
-----------------------------------------------

For each facet of each region, accumulate the log likelihood
ratio designed to distinguish projected mean zero from mean
:math:`\Delta` after subtracting its facet intercept. Its
increment at reading :math:`Y` is

.. math::

   \frac{\Delta}{\sigma_U^2}
           (a_{if}^\top Y-b_{if}-\Delta/2).

Record the first crossing of an upper threshold :math:`A`
and the first crossing of a lower threshold :math:`-B` for
each facet, independently of their order. Confirm that a site
is outside the union once each region has an upper-crossing
facet. Discard the site once some region has lower crossings
for every facet. Stop at cap :math:`H` when neither rule has
applied. Both crossing rules use the same vector readings.
If they trigger at the same reading, a confirmation can take
precedence. Only accepted candidates have completed the whole
planned validation with no confirmations.

.. prf:proposition:: Union validation under a common hard budget
   :label: prop-unlabeled-union-sequential-validation

   Suppose there are :math:`r` regions with at most :math:`m`
   facets each, and plan :math:`S` independent validation sites.
   Choose :math:`A=\log(CmS)` and :math:`B=\log(Cr)` for a
   sufficiently large constant :math:`C`. When the read cap
   is at least a sufficiently large multiple of

   .. math::

      1+\frac{\sigma_U^2}{\Delta^2}(A+\log(r+1)),

   at a separated site the probability of confirmation is
   at least one half. Acceptance under an alternative with
   separated mass at least :math:`\varepsilon` has probability
   at most :math:`e^{-S\varepsilon/2}`. Under a covered null,
   false confirmation probability is at most :math:`1/C`.
   The expected read cost per null site is at most a constant
   times

   .. math::

      1+\frac{\sigma_U^2}{\Delta^2}(B+\log(m+1)).

   A global budget can be enforced by reporting an inconclusive
   outcome whenever the next reading or opening would exceed
   the budget. For arbitrary opening price, a sufficiently
   large multiple of the total planned expected null cost makes
   the inconclusive probability small under the null.

.. prf:proof::

   Under a null site, choose one region containing the latent
   point. Its facet means after subtracting intercepts are all
   nonpositive. For each such facet the exponential of the
   likelihood sum is a nonnegative supermartingale because
   the nominal noise variance bounds the actual variance.
   A confirmation at that site requires an upper crossing
   on at least one of those facets, with probability at most
   :math:`m e^{-A}` by a union bound. Summing over the planned
   sites proves the null confirmation claim. The facets need
   no independent observation noises for this argument.

   Each facet of the containing region has negative nominal
   drift at least :math:`\Delta^2/(2\sigma_U^2)` in magnitude.
   For :math:`h\ge4B\sigma_U^2/\Delta^2`, failure to cross
   the lower boundary by time :math:`h` implies the unstopped
   sum exceeds :math:`-B` at time :math:`h`. Its Gaussian
   upper tail is at most :math:`\exp(-h\Delta^2/(32\sigma_U^2))`.
   A union bound over the containing region's facets and
   summation of this tail bounds the expected time needed
   for all its lower crossings by the stated expression.
   The actual site test can only stop earlier.

   For a separated site choose one separated facet per
   region. On each selected facet the negative exponential
   of the likelihood sum is a supermartingale. The chance
   of any selected lower crossing is at most :math:`r e^{-B}`.
   Without one of those crossings, no region can cause the
   site to be discarded. The sum at time :math:`H` on each
   selected facet has positive drift at least
   :math:`\Delta^2/(2\sigma_U^2)`. The symmetric Gaussian
   bound makes the probability that any selected sum falls
   below :math:`A` at the cap at most
   :math:`r\exp(-H\Delta^2/(32\sigma_U^2))` for the stated
   cap with a suitable constant. On the complementary event
   the site is confirmed. Independence of the preassigned
   sites then bounds the probability of no confirmation.
   Exhaustion ends in an inconclusive result and cannot
   increase acceptance. Adding the opening costs to the
   expected null charge and applying Markov's inequality
   gives the budget assertion.

The coverage and separation assumptions refer to the fitted
regions. A dependent label learned from the same noisy
coordinates is unnecessary in this test. A support envelope can
be too wide to expose a particular omitted arc, in which case
the geometric separation assumption limits its power. For a
curve segment with curvature one can cover it with a union of
several smaller polytopes to change this resolution. The number
of regions affects the thresholds.

Replaying the test on fitted crossing arcs
------------------------------------------

.. code-block:: console

   python -m tools.risk_research.unlabeled_union_support_demo

A common total budget of 12,288 includes 3,072 training readings
and 96 readings for independent fresh noise calibration. The
training is an unlabeled mixture with omitted fraction 0.008 at
far extensions. The pilot fits two quadratic chart factors with
independent random subsets and uses nearest-factor residuals
within the training set to choose padded rectangles. Neither
held-out test uses a chart label. The fixed-depth test compares
projected means with Bonferroni Gaussian thresholds. It uses 72
readings at each of 126 sites and costs 12,240 in total. The
sequential plan visits up to 500 sites with the same site cap.

For each angle and curvature configuration, six independent
fitted candidates each get 16 validation trials per condition.
The validation conditions share those candidates. The alternative
uses fraction 0.008 and one of two signed distances beyond the
parameter endpoint, 0.45 or 0.24. The labels and true curves are
used only to generate the data and to check fitted coverage and
separation. The true retained arcs were covered in all fitted
candidates in the replay. No held-out null run rejected and no
run exhausted the budget.

.. list-table:: Rejections over 96 trials per alternative condition
   :header-rows: 1

   * - Crossing angle
     - First curvature
     - Extension 0.45 sequential / fixed
     - Extension 0.24 sequential / fixed
   * - 0.86
     - 0.55
     - 79 / 53
     - 43 / 15
   * - 0.86
     - 0.36
     - 56 / 33
     - 12 / 7
   * - 0.48
     - 0.55
     - 93 / 62
     - 52 / 47
   * - 0.48
     - 0.36
     - 61 / 22
     - 31 / 14

Only the larger extensions gave any candidate with the stated
facet gap at both omitted endpoints. The number of such candidates
was between zero and six, depending on the configuration. The
shorter extensions often fell close to or inside a candidate
rectangle. This is a resolution limitation of the fitted
envelopes, so a rejection count on one fixture does not imply a
uniform certificate for those short extensions. Under the null
the sequential median totals were 3,668 or 3,669, including both
pilot phases.
