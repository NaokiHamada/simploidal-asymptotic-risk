.. prf:corollary:: Partial reservation of adjacent clone imbalance
   :label: cor-finite-design-partial-adjacent-clone-imbalance

   Use the hypotheses of
   :prf:ref:`cor-finite-design-adjacent-concentrated-clone-imbalance`,
   except that :math:`C_{st}` is only required to be
   positive. Put :math:`a=\min(K,C_{st})`. Subtract
   :math:`a` from row :math:`s` and column :math:`t`
   and subtract :math:`a` from the common pair
   capacity on :math:`st`. This preserves the entire
   family of feasible diagonal modes. The residual
   imbalance is :math:`K'=K-a` and the smaller
   clone margin at every label is unchanged, so the
   effective diagonal tiers are unchanged. In
   particular exact optimization takes time

   .. math::

      (2K'+1)^{\beta'}

   times a polynomial in the binary input length,
   where :math:`\beta'` is the cycle rank of the
   positive reciprocal residual support.

.. prf:proof::

   In any feasible fixed mode, cancel net cycles and
   apply the unit relocation argument of
   :prf:ref:`cor-finite-design-adjacent-concentrated-clone-imbalance`.
   The direct net :math:`p` starts between zero and
   :math:`a`. Every step before :math:`a` has
   :math:`p<K` and :math:`p+1\le C_{st}`, the
   only size bounds used to relocate another unit.
   In the buffered case the inequalities for the
   diagonal adjustment still use the full original
   :math:`K`, since relocations preserve the
   original divergences. Thus they apply until the
   direct net reaches :math:`a`. Subtract those
   reserved units. The two direct-edge loads left
   over are equal and at most :math:`C_{st}-a`,
   so the residual fixed mode is feasible. Its
   capacities and margins are integers. Maximum
   flow in the fixed mode therefore gives an
   integer residual witness, even when the
   relocation used fractional pair means in its
   proof. Conversely an integer residual witness
   lifts by restoring the :math:`a` units from
   :math:`s` to :math:`t`. These operations leave
   all diagonal modes and their fees unchanged.

   The residual directional difference is zero.
   Apply
   :prf:ref:`cor-finite-design-directional-excess-two-unit-matching`
   with :math:`D=0` to obtain the stated bound.
   When :math:`C_{st}\le K`, the edge disappears.
   Its deletion lowers the cycle rank by one
   exactly when it was in a cycle.

   In the four-cycle example of the preceding
   corollary, reserve the one direct unit. This
   leaves one unit to route along the three-edge
   path and deletes the cycle. For an even-bypass
   example, use two paths :math:`s,v,t` and
   :math:`s,w,t` with respective common edge
   caps two and one, and direct cap one. Route
   two net units on the first path and one on
   the second. Give :math:`s` one and
   :math:`t` three units of free diagonal load
   to define the original clone margins. The
   incidence bound holds at :math:`t` with
   :math:`r_t=3`. Reserving one direct unit
   leaves a feasible reciprocal residual with
   two units of imbalance and cycle rank one.
