.. prf:corollary:: Two-unit diagonal prices with directed capacities
   :label: cor-finite-design-directional-excess-two-unit-matching

   Consider nonnegative integer row and column clone
   margins :math:`R_v,S_v` and finite nonnegative integer
   directed capacities :math:`C_{uv}` on a simple
   off-diagonal support. Each label has a free
   nonnegative integer diagonal cap and an explicit
   list of paid nonnegative integer diagonal caps
   with nondecreasing nonnegative rational fees.
   The largest increase above the free cap is at
   most two after clipping the caps to
   :math:`\min(R_v,S_v)`. Define
   :math:`D=\sum_{\{u,v\}}|C_{uv}-C_{vu}|`,
   :math:`K=\sum_v(R_v-S_v)_+`, and let :math:`\beta`
   be the cycle rank of the graph of pairs with
   positive capacity in both directions. A missing
   direction has capacity zero. Exact minimum-fee
   saturation and an integer original witness take
   time

   .. math::

      2^D\bigl(2(K+D)+1\bigr)^\beta

   times a polynomial in the binary input length.

.. prf:proof::

   Reject unequal total row and column margins.
   For each pair with :math:`C_{uv}>C_{vu}`, guess
   an integer excess load :math:`e_{uv}` between zero
   and :math:`C_{uv}-C_{vu}`. Reserve it from row
   :math:`u` and column :math:`v` and use the smaller
   capacity in both directions. Discard splits with
   negative margins. There are at most :math:`2^D`
   splits, since :math:`d+1\le 2^d` for each integer
   capacity difference :math:`d`. The remaining
   positive imbalance is at most :math:`K+D`:
   reserving :math:`e_{uv}` lowers the row-minus-column
   margin at :math:`u` and raises it at :math:`v`,
   each by :math:`e_{uv}` in magnitude.

   For any feasible fixed original mode, an integral
   clone witness determines a split by taking exactly
   the load above the smaller pair capacity in the
   larger direction, when positive. In the reciprocal
   remainder let :math:`y_{uv}=x_{uv}-x_{vu}` be the
   signed net. If positive nets form a directed cycle,
   transfer half the smallest positive net on that cycle
   from each forward load to its reverse. This stays
   within the common pair caps because every reverse
   load is raised by at most half the gap to its former
   forward load. At every vertex of the cycle the
   changes preserve its row and column totals. Each
   operation removes at least one positive net, creates
   none and preserves integrality of the nets. When the
   positive net graph is acyclic, any positive net is
   bounded by the total positive imbalance. Indeed, a
   topological prefix containing its tail and omitting
   its head has no incoming net and hence its outward
   net is the sum of its row-minus-column margins.

   For each excess split, take a spanning forest of
   the reciprocal support. Enumerate the signed nets
   on its :math:`\beta` nonforest edges in the integer
   interval :math:`[-(K+D),K+D]`. Subtract their
   contributions from the vertex imbalances. Each
   forest edge net is forced by the sum of these
   remaining imbalances on the subtree below it,
   directed out of that subtree. Discard nonzero
   component balances. Reserve each net in its indicated
   direction, subtracting its load from the corresponding
   row and column and its magnitude from the common pair
   capacity. Discard negative margins or capacities.
   The residual row and column margins now agree at
   each label. The cycle-adjusted witness on the branch
   just described remains feasible after subtracting
   these reservations. Its two remaining loads on each
   pair equal the smaller load before net reservation
   and fit within the trimmed cap.

   At each label the common residual margin is at most
   the smaller original clone margin. Clipping the
   diagonal caps again therefore preserves the bound of
   two effective paid units. Retain a cheapest original
   mode giving each effective cap. Apply
   :prf:ref:`cor-finite-design-reciprocal-two-unit-diagonal-matching`
   to minimize the residual fee. For its selected modes,
   average the integral reciprocal witness with its
   transpose. The common load on each pair is at most
   the trimmed reciprocal cap. Restoring the reserved
   net and directional excess then respects each
   original directional capacity and restores the
   original clone margins. The diagonal loads stay
   within the selected caps. The lifted witness may be
   fractional, so use ordinary maximum flow with the
   selected original modes to recover an integer
   witness at the same fee.

   Every feasible original mode has a feasible branch,
   and every branch solution lifts at its selected fee.
   Taking the minimum over branches is therefore exact.
   There are at most :math:`(2(K+D)+1)^\beta` net
   choices per split, and the work for each branch is
   polynomial. On a reciprocal forest the bound is
   independent of the numerical value of :math:`K`.
