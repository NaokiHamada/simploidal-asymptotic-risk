.. prf:corollary:: SCC and balanced-block preprocessing for directed clone transport
   :label: cor-finite-design-directed-clone-preprocessing

   Use the integer clone margins and capacities
   and the two-unit diagonal fee tiers of
   :prf:ref:`cor-finite-design-directional-excess-two-unit-matching`.
   Write :math:`\delta_v=R_v-S_v`. In the directed
   support of the positive off-diagonal arcs,
   form the condensation into strongly connected
   components. In any weak component of the
   condensation where every strongly connected
   component has total :math:`\delta` zero, delete
   all arcs between distinct strongly connected
   components.

   Next form the blocks of the remaining undirected
   union support. For a block :math:`B`, use the
   block-side sums :math:`b_B` of :math:`\delta` as
   in
   :prf:ref:`cor-finite-design-blockwise-concentrated-clone-imbalance`.
   In any bipartite block with :math:`b_B=0` for
   which all larger opposite capacities have the
   same direction between the shores, replace both
   caps of each pair by their minimum.

   Both steps preserve the entire feasible
   diagonal-mode family. The positive imbalance
   :math:`K` and reciprocal cycle rank :math:`\beta`
   are unchanged. If the directional capacity
   difference drops from :math:`D` to :math:`D'`,
   exact minimum-fee saturation with an integer
   original witness takes time

   .. math::

      2^{D'}\bigl(2(K+D')+1\bigr)^\beta

   times a polynomial in the binary input length.

.. prf:proof::

   Off-diagonal flow has vertex divergence
   :math:`\delta` because diagonal loads subtract
   equally from the two clone margins. On each
   condensation arc, aggregate the nonnegative
   directed loads between its strongly connected
   components. The divergence at a condensation
   vertex is its prescribed total :math:`\delta`.
   A weak component with all these divergences
   zero carries no positive flow. Otherwise the
   subgraph of positive arcs would be an acyclic
   directed graph with a source of positive
   divergence. Thus the first deletion preserves
   feasibility in each fixed mode.

   In the remaining support, the divergence of
   the restricted net in a block is :math:`b_B`
   by its block-side cuts. If :math:`b_B=0`,
   the argument of
   :prf:ref:`cor-finite-design-blockwise-directed-cap-dominance`
   applies within that block alone. Mirroring
   the tighter layer preserves both local
   incidences at every vertex, all diagonals,
   and all loads outside the block. This can be
   done independently in all selected blocks.
   Conversely every witness using the reduced
   caps already satisfies the original caps.

   The procedures are polynomial and leave all
   margins unchanged. An arc between distinct
   strongly connected components has no positive
   opposite arc, and trimming a pair to its
   minimum preserves whether both capacities
   are positive. Thus the positive reciprocal
   support stays unchanged even when the union
   support changes, and :math:`D'\le D`.
   Apply the directional-excess matching bound
   to the reduced instance and retain its
   integer witness in the original capacities.

   A zero-imbalance strongly connected component
   alone may still carry transit. Take the
   directed path :math:`a\to b\to c` with unit
   capacities, row margins :math:`(2,2,1)`,
   column margins :math:`(1,2,2)`, and free
   unit diagonal caps. Sending one unit on
   each arc and each diagonal is feasible.
   The strongly connected component :math:`\{b\}`
   has zero imbalance, but both crossing arcs
   are required by the endpoint imbalances.
