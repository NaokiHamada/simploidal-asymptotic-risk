Choosing interval degrees and observation counts on a tree
==========================================================

Let a known tree have one interval chart per edge. Give edge :math:`e`
positive evaluation weight :math:`w_e` and use uniform evaluation
within the interval. The weights sum to one. The true mean on edge
:math:`e` is its affine endpoint interpolant plus
:math:`\gamma_e\,2t(1-t)`. Means agree at shared vertices. All
readings are independent conditional on their coordinates and have
common positive variance :math:`\sigma^2`. Read each vertex at least
once. At each edge choose an affine fit or a quadratic fit. In the
quadratic case use one or more midpoint readings. Midpoint placement
defines the design family for this benchmark.

Risk conditional on the fitted degrees
--------------------------------------

Each edge's endpoint readings come from the shared vertex estimates.
For counts :math:`n_v,n_u` at its endpoints, let :math:`k` denote
its number of interior readings, with zero denoting the affine fit.
The edge contribution to total prediction risk divided by
:math:`\sigma^2` is

.. math::

   L_e(n_v,n_u,k)
    =\begin{cases}
      w_e\left[\dfrac13\left(\dfrac1{n_v}+\dfrac1{n_u}\right)
                 +\dfrac{2\gamma_e^2}{15\sigma^2}\right], & k=0,\\[6pt]
      w_e\left[\dfrac2{15}\left(\dfrac1{n_v}+\dfrac1{n_u}\right)
                 +\dfrac8{15k}\right], & k>0.
     \end{cases}

For the affine fit, the endpoint shape energies are one third and the
integrated squared bias is :math:`2\gamma_e^2/15`. In the quadratic
case the midpoint transfer is one half for either endpoint. The
resulting endpoint shapes have energy :math:`2/15`, and the proper
innovation has energy :math:`8/15` after division by the squared
midpoint Bernstein value. The quadratic fit has zero approximation
bias. Although shared vertex estimates give correlated prediction
errors across edges, the integrated loss sums the marginal squared
errors over the separate intervals.

For a fixed choice of degrees, combine all weights on each shared
vertex count before applying
:prf:ref:`thm-finite-design-integer-allocation`. This gives an
exact enumeration baseline by repeating that calculation for every
degree pattern.

Budget allocation by subtrees
-----------------------------

.. prf:theorem:: Exact mixed-degree selection on a rooted tree
   :label: thm-tree-mixed-degree-budget

   With the midpoint design family above, the best joint choice of
   degrees and integer counts at feasible budget :math:`N` is the
   minimum over root counts of :math:`F_\rho(n,N)`, where
   :math:`F_v(n,b)` is the minimum risk of the edges in the subtree
   rooted at :math:`v` with :math:`n` readings at :math:`v`
   and :math:`b` readings altogether. The following recursion gives
   all its required values. For each child :math:`u`, use

   .. math::

      H_{vu}(n,\ell)
        =\min_{\substack{0\le k<\ell\\1\le m\le\ell-k}}
           \bigl[F_u(m,\ell-k)+L_{vu}(n,m,k)\bigr].

   Then

   .. math::

      F_v(n,b)=\min_{\sum_{u}\ell_u=b-n}
                      \sum_{u} H_{vu}(n,\ell_u).

   At a leaf, :math:`F_v(n,n)=0` and all other values are
   infinite. Direct evaluation uses :math:`O(|E|N^4)`
   arithmetic operations and :math:`O(|V|N^2)` storage.

.. prf:proof::

   Once :math:`n` is fixed, different child subtrees use disjoint
   remaining counts, and their contributions to total risk are additive.
   Choosing :math:`k` for the connecting edge leaves
   :math:`\ell-k` for the child subtree. The count
   :math:`m` at the child root is already included there, while
   its contribution to the connecting edge is evaluated using
   :math:`L_{vu}`. Minimizing over the edge and child choices
   gives the first recursion. Splitting the remaining budget
   gives the second. Each finite transition corresponds to a
   feasible design, and every feasible design decomposes into
   these transitions.

   To evaluate :math:`H` for one edge, there are
   :math:`O(N^2)` parent-count and budget pairs and
   :math:`O(N^2)` choices at each pair. The second minimization
   is a sequence of pairwise minimum-sum budget convolutions
   at each fixed parent count, using
   :math:`O(N^3)` operations per child. Storing minimizing
   transitions permits reconstruction of the degrees and counts.

A single upgrade can miss a profitable pair
-------------------------------------------

On a four-edge path, take weights
:math:`(1/20,1/20,1/200,179/200)`, budget 40 and affine bias
contributions :math:`(27/4000,281/40000,0,0)` in normalized
risk units. Optimizing counts after any one upgrade increases
risk relative to the all-affine design. Upgrading the first two
edges together decreases risk. This is a counterexample to selecting
degrees by the best strictly improving single upgrade, even with exact
reallocation at each step.

.. code-block:: console

   python -m tools.risk_research.tree_mixed_degree_budget_demo

The replay evaluates all degree patterns with exact reciprocal-count
allocation and compares their minimum with the tree recursion. It
prints the count vectors and signed risk differences with rational
arithmetic.
