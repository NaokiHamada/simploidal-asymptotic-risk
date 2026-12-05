.. prf:corollary:: Concentrated clone imbalance on an adjacent pair
   :label: cor-finite-design-adjacent-concentrated-clone-imbalance

   Keep the integer geometry and two-unit fee tiers of
   :prf:ref:`cor-finite-design-adjacent-single-clone-imbalance`,
   with equal opposite capacities. Suppose the row
   margin exceeds the column margin by an integer
   :math:`K>0` at :math:`s`, the column margin exceeds
   the row margin by :math:`K` at :math:`t`, and the
   margins agree elsewhere. Assume :math:`C_{st}\ge K`
   and either that the block of :math:`st` is bipartite,
   or that one endpoint satisfies the free diagonal
   and incidence conditions of
   :prf:ref:`cor-finite-design-buffered-adjacent-clone-imbalance`.
   Then reserving the entire net on :math:`st` gives
   exact minimum-fee saturation and an integer original
   witness in polynomial time in the binary input
   length, using one reciprocal equal-margin
   optimization.

.. prf:proof::

   Fix a feasible mode and an integral clone witness.
   Cancel positive net cycles as in
   :prf:ref:`cor-finite-design-directional-excess-two-unit-matching`.
   The remaining integral net is acyclic and has
   divergence :math:`K` at :math:`s`, :math:`-K`
   at :math:`t`, and zero elsewhere. Each positive
   net arc can be extended backwards and forwards
   to a path from :math:`s` to :math:`t`. Indeed,
   in an acyclic net only :math:`s` can have outgoing
   net without incoming net, and only :math:`t` can
   have incoming net without outgoing net. In
   particular there is no incoming net at
   :math:`s` or outgoing net at :math:`t`.

   Let :math:`p` be the net on the direct edge
   from :math:`s` to :math:`t`. If :math:`p<K`,
   choose a path that omits that edge. Decrease the
   net by one along the path and increase :math:`p`
   by one. This preserves the divergences and introduces
   no cycle, since no net leaves :math:`t`. For an
   edge of capacity :math:`C` with net magnitude
   :math:`n`, the pair mean has allowable interval
   :math:`[n/2,C-n/2]`. The operation widens this
   interval at each path edge by one half at each
   end. On :math:`st` it shortens the interval by
   one half at each end. The means are half-integral
   after cycle cancellation, and stay so after the
   changes below. If the direct mean falls outside
   its new interval, it was at an old endpoint.
   Raise it by one half at the lower endpoint, or
   lower it by one half at the upper endpoint.
   This fits the new interval because
   :math:`p+1\le K\le C_{st}`. If no direct mean
   change is needed, all means may stay fixed.

   When the direct mean changes, alternate half-unit
   changes along the bypass, beginning with the
   opposite change at :math:`s`. These fit the widened
   intervals. Interior incident mean sums stay fixed.
   For an odd path the sum stays fixed at both
   endpoints as well. The bypass is always odd in
   the bipartite-block case, since adjoining
   :math:`st` closes a cycle in its block.

   For an even bypass, assume the buffered endpoint
   is :math:`t`, using transposition if needed.
   Write :math:`r_t=\min(R_t,S_t)` and
   :math:`A_t=\sum_{u\ne s,t} C_{ut}`. The mean
   of the two clone margins there is
   :math:`r_t+K/2`. The net on the other edges
   is incoming and totals :math:`K-p`. When the
   direct pair mean is :math:`p/2`, the mean
   load on the other edges totals at most
   :math:`A_t-(K-p)/2`. Hence the diagonal load
   at :math:`t` is at least
   :math:`r_t-A_t+K-p\ge 1`. Decrease it by one
   to absorb the increase of one in the incident
   mean sum. When the direct pair mean is
   :math:`C_{st}-p/2`, the other mean loads total
   at least :math:`(K-p)/2`, so the diagonal
   load is at most
   :math:`r_t-C_{st}+p\le r_t-1`. Increase it by
   one to absorb the decrease in the incident
   mean sum. The adjusted diagonal is within the
   free cap. All mean margins and divergences
   are preserved, so each row and column margin
   is preserved.

   Repeating this argument proves existence of a
   witness with the entire net on :math:`st`
   in every feasible original mode. The algorithm
   directly subtracts :math:`K` from row :math:`s`,
   column :math:`t`, and the common pair cap on
   :math:`st`. It does not carry out the unit
   moves. The remaining common margins are the
   smaller original margins. The reciprocal
   matching theorem supplies the exact optimum
   and an integral residual witness. Every such
   witness lifts by adding the reserved
   :math:`K` units in the direct direction.

   The cap condition cannot be dropped. On a
   unit-capacity four-cycle with adjacent
   :math:`s,t`, route one unit on :math:`st`
   and one on the other three-edge path from
   :math:`s` to :math:`t`. Give each vertex
   one free diagonal unit and define its clone
   margins by this witness. The imbalance is
   two and all clone margins are positive, but
   the direct edge carries at most one unit.
