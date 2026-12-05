.. prf:corollary:: Directional excess and two-unit reciprocal matching
   :label: cor-finite-design-directional-excess-two-unit-matching

   Consider integer row and column clone margins
   :math:`R_v,S_v` and finite nonnegative integer directed
   capacities :math:`C_{uv}` on a simple off-diagonal support.
   Each label has a free integer diagonal cap and may offer
   paid integer caps with nondecreasing nonnegative rational
   fees. The largest increase above the free cap at any
   label is at most two after clipping the caps to
   :math:`\min(R_v,S_v)`. Put
   :math:`D=\sum_{\{u,v\}}|C_{uv}-C_{vu}|`,
   :math:`K=\sum_v(R_v-S_v)_+`, and let :math:`\beta`
   be the cycle rank of the graph of pairs with positive
   capacity in both directions. A missing direction has
   capacity zero. Exact minimum-fee saturation and an
   integer original witness take time

   .. math::

      2^D\bigl(2(K+D)+1\bigr)^\beta

   times a polynomial in the binary input length.

.. prf:proof::

   Use the directional excess split and signed-net
   enumeration in
   :prf:ref:`cor-finite-design-nonbipartite-directional-excess-parity`.
   In each direction with surplus capacity over its
   reverse, guess how much of that surplus carries load.
   Reserving those integer loads leaves reciprocal
   capacities and total positive imbalance at most
   :math:`K+D`. There are at most :math:`2^D` splits.
   In a feasible fixed original mode, an integral clone
   witness permits such a split. Cancel positive net
   cycles in its reciprocal remainder to keep all net
   loads integral and bound their magnitudes by the
   remaining total positive imbalance.

   Choose a spanning forest of the reciprocal support.
   Enumerate the signed nets on its :math:`\beta`
   nonforest edges in the integer interval
   :math:`[-(K+D),K+D]` and recover the forest nets from
   their cut balances. Discard impossible balances.
   Reserve each net in its indicated direction and
   subtract its magnitude from the common capacity on
   its pair. Reject negative capacities or margins.
   The residual clone margins are equal at each label.
   Their common margin there is at most the smaller
   original margin, so clipping its diagonal caps
   again leaves at most two effective paid units.
   Retain a cheapest fee at each effective cap and
   keep its associated original mode.

   Apply
   :prf:ref:`cor-finite-design-reciprocal-two-unit-diagonal-matching`
   to minimize the fee in this residual problem.
   For its selected modes, average its integral clone
   witness with its transpose. The resulting symmetric
   off-diagonal load on each pair is bounded by the trimmed
   reciprocal cap. Adding back the reserved signed net and
   the directional excess therefore respects each original
   directional capacity and recovers the original clone
   margins. The diagonal loads stay within the selected
   original caps. The lifted witness is feasible and may
   be fractional. An ordinary maximum flow using the
   original capacities and these fixed modes gives an
   integer witness at the same fee.

   Conversely, for any feasible fixed original mode, the
   branch corresponding to its integral directional excess
   and cycle-adjusted net leaves a feasible common-margin
   reciprocal residual in that mode. Thus the lowest branch
   fee equals the original optimum. Each branch takes
   polynomial time. The bound is independent of the
   numerical value of :math:`K` on a reciprocal forest.
