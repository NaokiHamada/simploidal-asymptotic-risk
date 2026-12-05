.. prf:corollary:: Partial reservations with blockwise net enumeration
   :label: cor-finite-design-partial-blockwise-clone-imbalance

   Keep the hypotheses of
   :prf:ref:`cor-finite-design-blockwise-concentrated-clone-imbalance`,
   but only require positive capacity on the
   designated adjacent pair of each nonzero block.
   In a nonzero block :math:`B` let
   :math:`a_B=\min(K_B,C_{s_Bt_B})` and reserve
   :math:`a_B` units from :math:`s_B` to :math:`t_B`.
   Put :math:`k_B=K_B-a_B`, or :math:`k_B=0` for
   a balanced block. Let :math:`\beta'_B` be the
   cycle rank of the positive residual edges of
   the original block :math:`B`. Then exact
   minimum-fee saturation and an integer original
   witness take time

   .. math::

      \prod_B(2k_B+1)^{\beta'_B}

   times a polynomial in the binary input length.

.. prf:proof::

   Run the blockwise relocation proof up to the
   reservation :math:`a_B` in each imbalanced
   block. At each step before that amount the
   direct net is below :math:`K_B` and can be
   raised by one within its cap, as in
   :prf:ref:`cor-finite-design-partial-adjacent-clone-imbalance`.
   The odd-bypass operations preserve all incident
   means and diagonal loads in the other blocks
   and at articulations. Each reservation reduces
   the relevant source row, sink column and
   shared pair cap. A negative remaining margin
   certifies infeasibility. Otherwise these
   reservations preserve feasibility in each
   fixed mode: subtract the relocated loads in
   one direction and restore them in the other.

   Keep the original block indexing and each
   block's restricted divergence. In a nonzero
   block it is now :math:`k_B` at :math:`s_B`,
   :math:`-k_B` at :math:`t_B`, and zero elsewhere.
   In a balanced block it stays zero. Their sum
   at a vertex is its residual physical
   row-minus-column margin, by the original
   block divergence identity and the reservations.
   Conversely any residual witness must have
   these restricted divergences, since restoring
   its reserved loads gives an original witness.
   If an original block has split after zero-cap
   edges were deleted, check that each of its
   remaining components has zero total restricted
   divergence.

   For any feasible fixed mode take an integral
   residual witness by maximum-flow integrality.
   Cancel positive net cycles inside its original
   blocks. The resulting integral net in each
   block is acyclic and bounded in magnitude by
   :math:`k_B` on every edge. This follows by
   summing the restricted divergences across a
   topological prefix containing the tail of a
   positive net edge and omitting its head. Take
   a spanning forest of each positive residual
   block. Enumerate its signed nonforest nets
   from :math:`-k_B` through :math:`k_B` and
   recover tree nets by their cut balances.
   The combined enumeration uses the stated
   product. Each edge lies in exactly one
   original block, so independently chosen
   block nets recombine with the correct vertex
   divergences.

   For each combined choice reserve its net
   loads and reduce the two reciprocal caps of
   each pair by the net magnitude. Discard
   negative capacities or margins. The remaining
   margins agree at each label and are no larger
   than the smaller original clone margins.
   Clip the diagonal caps again, retaining a
   cheapest original mode for each effective
   cap, and apply
   :prf:ref:`cor-finite-design-reciprocal-two-unit-diagonal-matching`.
   Adding both sets of reservations to its
   integral residual witness restores an integer
   original witness at the selected fee. For
   every feasible original fixed mode, its
   cycle-adjusted residual net is present in
   the enumeration and leaves that same mode
   feasible. Thus the least fee over the
   combined choices is exact.

   The residual sum of positive physical
   imbalances can grow. Arrange three blocks
   in a chain with designated pairs
   :math:`s,a`, :math:`a,b`, and :math:`b,t`.
   Let the middle block be a bridge of cap
   three. Each end block is a four-cycle with
   direct cap one and three-edge bypass caps
   three. Route three units along the two
   bypasses and the bridge from :math:`s` to
   :math:`t`, and add one free diagonal unit
   at every label to define the original
   margins. The original total positive
   imbalance is three. The reservations are
   one, three, and one, leaving two residual
   components of positive imbalance two each.
   The new global total is four, while all
   residual block cycle ranks are zero.
