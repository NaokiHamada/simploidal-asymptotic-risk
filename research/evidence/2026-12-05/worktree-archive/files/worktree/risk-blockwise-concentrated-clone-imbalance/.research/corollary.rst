.. prf:corollary:: Blockwise reservation of clone imbalance
   :label: cor-finite-design-blockwise-concentrated-clone-imbalance

   Use nonnegative integer clone margins and finite
   nonnegative integer off-diagonal capacities with
   :math:`C_{uv}=C_{vu}` on a simple support. Use the
   integer diagonal caps and rational two-unit fee
   tiers of
   :prf:ref:`cor-finite-design-directional-excess-two-unit-matching`.
   Write :math:`\delta_v=R_v-S_v` and assume each
   support component has zero total imbalance. For
   each block :math:`B`, including a bridge as a
   two-vertex block, delete its edges. For :math:`v\in B`
   let :math:`b_B(v)` be the sum of :math:`\delta`
   in the remaining component of :math:`v`.

   Suppose each block either has :math:`b_B=0`, or
   is bipartite and has just two nonzero entries
   :math:`b_B(s_B)=K_B=-b_B(t_B)>0` at adjacent
   vertices with :math:`C_{s_B t_B}\ge K_B`. Then
   exact minimum-fee saturation and an integer
   original witness are computable in polynomial
   time by reserving all prescribed loads and
   performing one reciprocal equal-margin matching
   optimization.

.. prf:proof::

   Distinct vertices of a block are in distinct
   components after its edges are deleted. Indeed,
   an outside path between two block vertices,
   with no internal vertex in the block, would
   form a cycle with a simple path in the block.
   This would put the outside path's edges in that
   block. Each cut separating the component of
   :math:`v\in B` from the remaining vertices
   therefore crosses precisely the edges of
   :math:`B` incident to :math:`v`. Summing
   divergences across this cut shows that any
   signed net of divergence :math:`\delta` has
   divergence :math:`b_B(v)` at :math:`v` when
   restricted to :math:`B`. In particular

   .. math::

      \sum_{B\,\ni\,v} b_B(v)=\delta_v.

   This identity holds even when the capacities
   make transport infeasible: on a spanning tree
   of each balanced component one can assign a
   signed net with divergence :math:`\delta` by
   subtree sums without imposing capacities.

   Fix a feasible original mode and choose an
   integral witness. Cancel positive net cycles
   as in
   :prf:ref:`cor-finite-design-directional-excess-two-unit-matching`.
   The remaining net is acyclic in each block.
   A zero-divergence block has no remaining net,
   since any nonempty acyclic directed flow has a
   source of positive divergence. In a nonzero
   block, use the odd-bypass relocation of
   :prf:ref:`cor-finite-design-adjacent-concentrated-clone-imbalance`
   on its restricted net. That argument needs
   only its two block divergences, pair means,
   and pair capacities. Each relocation preserves
   the incident means at every vertex within the
   block as well as the block divergences. It
   therefore preserves both clone margins in the
   full graph, including at articulation vertices,
   and never changes a diagonal load. Processing
   one block leaves the edge loads of all the
   others untouched. After these operations
   every block net is on its prescribed direct
   edge, or is zero.

   For each nonzero block subtract :math:`K_B`
   from row :math:`s_B`, column :math:`t_B` and
   the common pair cap on their edge. The displayed
   identity shows that the remaining clone margins
   agree at each label. If a remaining margin is
   negative, the preceding construction rules out
   every original mode. Otherwise each feasible
   original mode admits a feasible residual, by
   subtracting the relocated loads. Each residual
   witness also lifts by restoring the reservations
   in their indicated directions. At an articulation
   the common residual margin can be smaller than
   the smaller original clone margin. Clip the
   diagonal caps to the residual margin, retaining
   a cheapest original mode for each effective cap.
   This preserves the bound of two effective units.

   Use
   :prf:ref:`cor-finite-design-reciprocal-two-unit-diagonal-matching`
   for the residual problem. It yields an integral
   residual witness, which lifts integrally. Blocks
   and the component sums defining their
   divergences are computable in polynomial time,
   even using a separate component search for each
   block. The algorithm subtracts the prescribed
   loads at once, so it uses no numerical iteration
   in the margins or the :math:`K_B`.

   For example, take two four-cycles meeting only
   at a vertex :math:`v`. In each four-cycle a
   direct edge and a three-edge bypass connect its
   two designated endpoints. Use endpoints
   :math:`s,v` and :math:`v,t`, respectively.
   Give each direct edge cap two, each bypass
   edge cap one, and every vertex a free unit
   diagonal. Route a unit on each direct edge
   and a unit on each bypass to define clone
   margins together with the free diagonals.
   The physical imbalance at :math:`v` is zero,
   but its block divergences are minus two and
   plus two. Reserving the two direct loads
   reduces its common margin from three to one.
   A balanced odd block attached at :math:`v`
   is allowed by the same argument.
