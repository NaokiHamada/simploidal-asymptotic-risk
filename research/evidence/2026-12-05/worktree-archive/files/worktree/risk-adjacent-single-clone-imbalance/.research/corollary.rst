.. prf:corollary:: One unit of clone imbalance across a bipartite block
   :label: cor-finite-design-adjacent-single-clone-imbalance

   Use finite reciprocal integer off-diagonal capacities
   on a simple support, nonnegative integer clone margins
   and diagonal caps, and the explicit rational fee tiers of
   :prf:ref:`cor-finite-design-directional-excess-two-unit-matching`.
   Suppose the row margin exceeds the column margin by one
   at :math:`s`, the reverse holds at :math:`t`, and the
   margins agree elsewhere. Suppose :math:`st` is a
   positive-capacity edge in a bipartite block. An edge
   that is a bridge is itself such a block. Other blocks
   may be nonbipartite. Then exact minimum-fee saturation
   and an integer original witness take polynomial time
   in the binary input length, with one reciprocal
   equal-margin optimization.

.. prf:proof::

   In a feasible fixed mode, take an integer clone
   witness. Cancel positive net cycles as in
   :prf:ref:`cor-finite-design-directional-excess-two-unit-matching`.
   The remaining integral net is acyclic, with one unit
   of divergence at :math:`s` and one unit of excess
   inflow at :math:`t`. Thus its positive arcs form
   a simple unit path :math:`P` from :math:`s` to
   :math:`t`. If this path is the edge :math:`st`,
   the desired direct net is already present. Otherwise,
   :math:`P` and :math:`st` form a simple cycle in
   the block of :math:`st`, so :math:`P` has odd
   length.

   Write :math:`q_{uv}=(x_{uv}+x_{vu})/2` for the
   mean load on a pair. Cycle cancellation preserves
   each pair mean, so every mean is half-integral.
   At every edge of :math:`P`, its mean belongs to
   :math:`[1/2,C_{uv}-1/2]`, since the two
   directional loads have difference one. When
   :math:`q_{st}\in[1/2,C_{st}-1/2]`, keep all
   means and move the net from :math:`P` to the edge
   :math:`st`. Otherwise :math:`q_{st}` is zero or
   :math:`C_{st}`. In the zero case increase
   :math:`q_{st}` by one half and change the means
   along :math:`P` by alternating minus and plus
   one half, beginning with minus. In the saturated
   case decrease :math:`q_{st}` by one half and
   take the opposite alternating changes. Since
   :math:`P` is odd, the changes at both endpoints
   of the path compensate the change on :math:`st`.
   At each interior vertex the changes cancel.

   Set the net to one from :math:`s` to :math:`t`
   on the edge :math:`st` and zero on all other
   pairs. On that edge the new mean lies within
   :math:`[1/2,C_{st}-1/2]`, and the means on
   the former path satisfy their ordinary reciprocal
   bounds. The directional loads equal the pair mean
   plus or minus half the new signed net. Because the
   incident means and vertex net divergences are
   unchanged, all clone margins and diagonal loads
   are preserved. This gives a feasible witness in
   the same mode with only the direct net.

   Reserve that unit, subtracting it from row
   :math:`s` and column :math:`t`. Reduce the
   common pair capacity of :math:`st` by one. The
   remaining problem has equal integer clone margins,
   and every original feasible mode has a residual
   witness by the preceding argument. In the other
   direction a residual witness lifts by adding the
   reserved unit. Thus the exact reciprocal optimizer
   of
   :prf:ref:`cor-finite-design-reciprocal-two-unit-diagonal-matching`
   solves the problem. The new common margins are
   the smaller original clone margins, so the
   two-unit bound on effective increases still holds.
   An integral reciprocal witness lifts directly to an
   integral original one.

   An even bypass can change the optimum of the
   fixed-edge reduction. Take a unit-capacity triangle
   on :math:`(s,v,t)`, row margins :math:`(2,1,1)`,
   column margins :math:`(1,1,2)`, and zero closed
   diagonals. Route one unit along :math:`s\to v\to t`
   and one unit in each direction on :math:`st`.
   This is feasible at zero fee. Reserving the direct
   net instead gives equal margins one and deletes
   the pair :math:`st`. With closed diagonals both
   endpoints then need a unit from :math:`v`,
   whose margin is only one. If a unit diagonal at
   :math:`s` is offered for fee one, the direct
   residual optimum is one while the original remains
   zero.
