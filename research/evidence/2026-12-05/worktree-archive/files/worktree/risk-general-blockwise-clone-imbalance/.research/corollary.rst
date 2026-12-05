.. prf:corollary:: Blockwise net bounds on arbitrary reciprocal support
   :label: cor-finite-design-general-blockwise-clone-imbalance

   Keep the integer reciprocal geometry, component
   balance and two-unit diagonal tiers of
   :prf:ref:`cor-finite-design-blockwise-concentrated-clone-imbalance`.
   Allow arbitrary block divergences :math:`b_B`.
   Select any subset of blocks that are bipartite
   and have exactly two nonzero divergences,
   :math:`K_B` and :math:`-K_B`, at adjacent labels.
   In each selected block make the reservation
   of
   :prf:ref:`cor-finite-design-partial-blockwise-clone-imbalance`.
   Leave every other block untouched. Let
   :math:`k_B` be the sum of positive block
   divergences after these choices and let
   :math:`\beta'_B` be the cycle rank of the
   positive residual edges of the original block.
   Exact minimum-fee saturation, with an integer
   witness, takes time

   .. math::

      \prod_B (2k_B+1)^{\beta'_B}

   times a polynomial in the binary input length.
   This search factor is at most
   :math:`(2K+1)^\beta`, where
   :math:`K=\sum_v(R_v-S_v)_+` and :math:`\beta`
   is the original support cycle rank.

.. prf:proof::

   The odd-bypass relocation only changes loads
   in the selected block and keeps its incident
   means, divergences and diagonals. Therefore
   the reservation preserves the feasible modes
   without any sign or topology assumption on
   the untouched blocks. In those blocks keep
   their full divergence vectors :math:`b_B`.
   In a selected block subtract the reserved
   load from its source divergence and add it
   to its sink divergence.

   The proof of
   :prf:ref:`cor-finite-design-partial-blockwise-clone-imbalance`
   uses the two-entry assumption only for the
   reservation. With arbitrary local divergences,
   each acyclic residual net edge is still bounded
   by :math:`k_B`: sum divergences over a
   topological prefix containing its tail and
   omitting its head. Thus the same component
   balance tests, forest cut recovery, and exact
   reciprocal solve for each combined choice
   apply. Integer witness recovery and mode fees
   are as in that proof.

   The original block-side components partition
   the corresponding support component. The sum
   of positive parts of their imbalances is no
   larger than the sum of positive physical
   imbalances in that component. Reservations
   only reduce the local positive sum, so
   :math:`k_B\le K`. Also
   :math:`\sum_B\beta'_B\le\beta`: trimming edges
   cannot increase the cycle rank of a block,
   and the original cycle spaces of the blocks
   sum directly because every simple cycle lies
   in one block and their edge sets are disjoint.
   These inequalities give the comparison of
   search factors.

   For example, glue a four-cycle with designated
   endpoints :math:`s,v` to a triangle
   :math:`v,w,t`. Give every edge capacity two.
   Route two units on the three-edge bypass
   from :math:`s` to :math:`v`, two along
   :math:`v\to w\to t`, and two in each
   direction on :math:`vt`. Add one free diagonal
   unit at :math:`s` and use zero diagonal caps
   elsewhere to define the margins. Reserve the
   qualifying square's direct two units and leave
   the triangle untouched. The search factor is
   :math:`5` instead of :math:`25`. Forcing the
   triangle's direct net would delete :math:`vt`
   and leave its three common residual margins
   all equal to two, which the remaining two
   edges cannot meet.
