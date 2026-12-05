.. prf:corollary:: One unit of adjacent imbalance with a free diagonal buffer
   :label: cor-finite-design-buffered-adjacent-clone-imbalance

   Keep the integer reciprocal geometry, one unit
   of imbalance at :math:`s,t`, and two-unit fee tiers
   of :prf:ref:`cor-finite-design-adjacent-single-clone-imbalance`.
   Suppose :math:`st` has positive capacity. At either
   endpoint, say :math:`t`, put
   :math:`r_t=\min(R_t,S_t)`. Assume its free
   diagonal cap is at least :math:`r_t` and

   .. math::

      r_t \ge \sum_{u\ne s,t} C_{ut}.

   Then the same fixed-edge reduction gives exact
   minimum-fee saturation and an integer original
   witness in polynomial time on arbitrary reciprocal
   support.

.. prf:proof::

   Take an integral witness in a fixed original mode
   and cancel positive net cycles. Its remaining
   net is one unit on a simple path :math:`P` from
   :math:`s` to :math:`t`. Keep the fixed-edge
   relocation of
   :prf:ref:`cor-finite-design-adjacent-single-clone-imbalance`
   if :math:`P` is direct or odd, or if the pair mean
   :math:`q_{st}\in[1/2,C_{st}-1/2]`. It remains to
   treat an even bypass and :math:`q_{st}` at zero or
   at :math:`C_{st}`. The means on the path are in
   :math:`[1/2,C_{uv}-1/2]`, so alternating half-unit
   changes are within the pair bounds after removing
   the path net.

   If :math:`q_{st}=0`, increase it by one half
   and take alternating changes along :math:`P`,
   starting at :math:`s` with minus one half.
   All incident mean sums stay fixed except at
   :math:`t`, where the path and edge changes
   increase the sum by one. Before this change the
   path edge incident to :math:`t` contributes at
   most its cap minus one half, and the direct edge
   contributes zero. The diagonal load at :math:`t`
   is therefore at least

   .. math::

      r_t+\tfrac12-\left(\sum_{u\ne s,t}C_{ut}
          -\tfrac12\right)\ge 1.

   Decrease that diagonal load by one. If instead
   :math:`q_{st}=C_{st}`, decrease it by one half
   and reverse the alternating signs. The incident
   mean sum at :math:`t` decreases by one. Before
   the change that sum is at least
   :math:`C_{st}+1/2\ge 3/2`, so the old diagonal
   load is at most :math:`r_t-1`. Increase it by
   one. The adjusted diagonal fits the free cap
   and carries no fee. In both cases the vertex
   net divergences stay fixed when the net moves
   to :math:`st`, and the diagonal change offsets
   the sole change in incident means. Thus every
   original row and column margin is preserved.
   The direct net has its required half-unit slack
   in each direction. The rest of the reduction
   and integral recovery are the same as in the
   preceding corollary. If :math:`s` is the
   buffered endpoint instead, transpose the transport
   to interchange the roles.

   For an even bypass in the unit triangle on
   :math:`(s,v,t)`, retain the margins
   :math:`(2,1,1)` and :math:`(1,1,2)` of the
   preceding example but give :math:`t` a free
   unit diagonal cap. The hypothesis holds at
   :math:`t`. A direct-net witness uses one unit
   from :math:`s` to :math:`t`, one unit in
   each direction on :math:`sv`, and one on
   the diagonal of :math:`t`. The diagonal cap
   at :math:`t` alone does not suffice for this
   reduction without the incidence bound. Attach
   a unit-capacity leaf to each of :math:`s,t`,
   give both leaves common margin one and diagonal
   cap zero, and keep the original margins at
   :math:`s,v,t`. Routing the net along the
   bypass and one reciprocal unit on each leaf
   edge is feasible. The fixed-edge residual has
   common margins one at all labels. Its leaf
   edges consume both endpoint margins, leaving
   :math:`v` unsatisfied.
