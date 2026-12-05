When covariance calibration pays for coordinate proposals
=========================================================

Covariance pilots can widen the region of acceptable coordinates.
The gain has to cover the cost of the pilot readings. A rule that
keeps the designs already certified for all covariances gives a
uniform bound on the number of proposals. A second ceiling also
controls the risk when the pilot covariance interval fails.

.. prf:theorem:: Proposal savings with a pilot risk safeguard
   :label: thm-covariance-calibration-break-even

   Fix a reference design with positive risk :math:`R_0`, a
   correctly specified mean, and a common unknown covariance
   for the reference and final fits. Let :math:`Q` be the
   proposal distribution for square interpolation designs, and
   fix relative risk ceilings :math:`0<\gamma\le\Gamma`.
   For any :math:`h`, let :math:`U_h` be the designs whose
   risk is at most :math:`h` times the reference risk for all
   positive semidefinite covariances. Suppose :math:`q_0=Q(U_\gamma)>0`.

   Let :math:`P` be pilot data yielding a covariance interval
   with coverage at least :math:`1-\alpha`. Denote the
   designs certified at level :math:`\gamma` over that interval
   by :math:`V_\gamma(P)`. Use independent proposals until
   the first design in

   .. math::

      W(P)=U_\gamma\ \cup\ \bigl(V_\gamma(P)\cap U_\Gamma\bigr).

   The final errors are centered conditionally on the pilots
   and the accepted design, with the common covariance.
   Then the expected risk ratio is at most
   :math:`\gamma+\alpha(\Gamma-\gamma)`.
   Conditional on the pilots, the mean proposal count is
   :math:`1/q(P)`, where :math:`q(P)=Q(W(P))\ge q_0`.

   Let :math:`C_{\rm pilot}` be the cost of calibration,
   :math:`c_{\rm prop}>0` the price of a coordinate proposal,
   and :math:`K` the number of final fits sharing the pilot.
   Use the same response budget per fit in the two procedures.
   Calibration saves expected total cost exactly when

   .. math::

      Kc_{\rm prop}
      \bigl(q_0^{-1}-\mathbb E[q(P)^{-1}]\bigr)>C_{\rm pilot}.

.. prf:proof::

   The true covariance belongs to the pilot interval with
   probability at least :math:`1-\alpha`. On that event,
   each set in the union only accepts designs with risk
   ratio at most :math:`\gamma`. On every event the ratio
   is at most :math:`\Gamma`, since
   :math:`U_\gamma\subseteq U_\Gamma`.
   Averaging the two ceilings bounds the expected ratio.

   Given the pilots, the number of proposals is geometric
   with success probability :math:`q(P)`. Since
   :math:`U_\gamma\subseteq W(P)`, this probability is
   at least :math:`q_0`. Without calibration the mean
   count is :math:`q_0^{-1}` per fit. With calibration the
   expectation is :math:`\mathbb E[q(P)^{-1}]` per fit;
   independence of the counts across fits is unnecessary
   for summing their expectations. Compare their total costs
   after adding the pilot charge to obtain the criterion.

It follows from Jensen's inequality that replacing
:math:`\mathbb E[q(P)^{-1}]` by :math:`1/\mathbb E[q(P)]`
can overstate the savings. The pilot-free ceiling is evaluated
with :prf:ref:`thm-covariance-uniform-jitter` and the
conditional interval ceiling with
:prf:ref:`thm-covariance-interval-risk`.

The replay uses the same finite set of candidate placements and
Gaussian calibration model as :doc:`gaussian_covariance_pilots`.
It counts coordinate proposals by charging the reciprocal of each
pilot-specific acceptance fraction. It reports the observed savings
and the resulting number of fits to break even at several proposal
prices. Those break-even estimates use finite replay averages.
The risk ceiling on the calibration event follows from the
theorem independently of those averages.

.. code-block:: console

   python -m tools.risk_research.covariance_calibration_break_even_demo
