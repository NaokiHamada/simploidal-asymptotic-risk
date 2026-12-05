.. prf:corollary:: Tighter directional layers in balanced transport blocks
   :label: cor-finite-design-blockwise-directed-cap-dominance

   Consider nonnegative integer equal clone margins
   at every label, finite nonnegative integer
   directed off-diagonal capacities, and the
   two-unit diagonal fee tiers of
   :prf:ref:`cor-finite-design-directional-excess-two-unit-matching`.
   The original simple undirected support has an
   edge if either direction has positive capacity.
   Missing directions have capacity zero. In every
   block with any unequal opposite capacities,
   suppose there is a bipartition :math:`L_B,R_B`
   such that

   .. math::

      C_{uv}\ge C_{vu}\qquad
      (u\in L_B,\ v\in R_B,\ uv\in B).

   No bipartition is required in blocks whose
   opposite capacities all agree. Replace the
   capacity in both directions of each pair by
   their minimum. This preserves the entire
   feasible diagonal-mode family and permits
   exact minimum-fee saturation with an integer
   witness in polynomial time.

.. prf:proof::

   Fix a feasible mode and take an integral
   original witness. Its signed net has zero
   divergence at every vertex. The block-side cut
   identity in
   :prf:ref:`cor-finite-design-blockwise-concentrated-clone-imbalance`
   implies zero divergence within each original
   block at each of its vertices. The identity is
   an edge-cut sum and does not require equal
   opposite capacities. Thus the incoming and
   outgoing loads contributed by a block agree
   at every vertex, including at an articulation.

   In an asymmetric block keep the loads from
   :math:`R_B` to :math:`L_B`, which use the
   smaller capacity on every pair. Set each
   opposite load equal to its kept load. At a
   left vertex the kept layer supplies its
   original incoming load from the block. At a
   right vertex it supplies its original outgoing
   load into the block. Mirroring preserves both
   incidences because they were equal at every
   vertex. The new loads satisfy the minimum
   caps and remain integral. In a block whose
   opposite capacities all agree keep its loads
   unchanged. Every diagonal load stays fixed,
   and the block incidences still sum to the
   original clone margins at articulation
   vertices.

   In the other direction, a witness using the
   smaller capacities already satisfies the
   original directed ones. Thus all feasible
   modes and their fees are preserved. The
   resulting reciprocal equal-margin problem is
   solved by
   :prf:ref:`cor-finite-design-reciprocal-two-unit-diagonal-matching`.
   Blocks, bipartitions and the uniform direction
   inequalities can be checked in polynomial time,
   even if some minimum caps are zero. The
   reduced integer witness lifts directly to the
   original problem.

   The direction condition matters. On a
   four-cycle give capacity one to each arc
   around the directed cycle and zero to its
   reverse. With common margins one and closed
   diagonal caps zero, following this cycle
   is feasible. All pairwise minimum caps are
   zero. If every label has a paid unit
   diagonal of price one, the minimum-cap
   problem costs four while the directed
   problem costs zero.
