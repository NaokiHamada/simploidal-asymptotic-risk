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

Globally optimal probability designs for polynomial prediction
--------------------------------------------------------------

Fix a positive polynomial degree :math:`d_e` on each interval edge,
with distinct endpoints and shared vertex controls. Use correctly
specified means and an evaluation measure giving every edge positive
weight and a positive definite evaluation Gram. The degrees can vary
across edges and the graph can have cycles. For one interval the
support size is the one in the classical de la Garza phenomenon.
See `Dette and Melas`_ for that setting.

.. prf:theorem:: Optimal fixed sites on polynomial interval graphs
   :label: thm-graph-polynomial-prediction-sites

   The unique optimal probability design uses every vertex and
   :math:`d_e-1` distinct interior sites on each edge
   :math:`e`. For any such set of sites, let :math:`A_j`
   be the squared integrated norm of the cardinal function
   for site :math:`j` in the interpolating graph space.
   The optimum chooses the sites that minimize
   :math:`L=\sum_j\sqrt{A_j}` and assigns each site mass
   proportional to :math:`\sqrt{A_j}`. The coefficient is
   :math:`L^2` for both joint and skeleton least squares.

.. prf:proof::

   Each edge has :math:`d_e+1` sites including its endpoints.
   Polynomial interpolation of the independent site means identifies
   every coefficient and agrees at shared vertices. Both fitting
   procedures yield this interpolant. At fixed sites the risk
   coefficient is :math:`\sum_j A_j/p_j`, where :math:`p_j`
   is the design mass at site :math:`j`. Minimizing it over the
   masses gives the square-root allocation.

   A minimum over these saturated designs is attained with
   positive masses and distinct sites. The attainable information
   matrices have compact closure. Vanishing mass or a collision
   of sites in a chart, including at a vertex, leaves fewer
   distinct positive-mass sites than the dimension of the model.
   The information becomes singular. Since the evaluation Gram
   is positive definite, the variance diverges at such a limit.

   Let :math:`M` be the information of this saturated design
   and :math:`G` the evaluation Gram. The sensitivity argument
   in :prf:ref:`thm-interval-degree-pilot-graph` applies to this
   quadratic loss. In site-mean coordinates all support sites
   have the same sensitivity, equal to
   :math:`\operatorname{tr}(GM^{-1})`. On edge :math:`e` the
   sensitivity has degree :math:`2d_e` with positive leading
   coefficient because the degree-:math:`d_e` term of its
   evaluation row is nonzero and :math:`G` is positive definite.
   Its deficit below the support value vanishes at zero and one
   and has a double zero at every interior support site, by
   stationarity while the masses are fixed. Those zeros exhaust
   the degree. Thus the deficit is a positive multiple of

   .. math::

      s(1-s)\prod_j(s-t_{e,j})^2.

   The Frobenius comparison proves global optimality for joint
   least squares. Equality confines the support to the stated
   sites, where the masses are unique. This also excludes a
   different site vector attaining the same optimum.

   For any full-rank design, a linear unbiased skeleton fit has
   covariance at least that of joint least squares. In fact the
   difference of their coefficient estimation matrices annihilates
   the design matrix after whitening the site means by their
   counts. It is thus orthogonal to the joint
   least-squares estimator under independent errors of common
   variance, giving a positive semidefinite covariance increment.
   It follows that the same location and mass optimum is global
   for skeleton fitting.

.. prf:corollary:: Exact rounding loss at optimized probability sites
   :label: cor-graph-polynomial-rounding-loss

   Write :math:`F_*=L^2` and let :math:`p_j` be the optimal masses.
   With integer counts :math:`n_j\ge1` at these sites and budget
   :math:`N=\sum_jn_j`, define :math:`\delta_j=n_j-Np_j`.
   Per unit noise variance the risk coefficient satisfies

   .. math::

      R(n)-\frac{F_*}{N}
       =\frac{F_*}{N^2}\sum_j\frac{\delta_j^2}{n_j}.

   Since :math:`F_*/N` lower-bounds the risk of every fixed design
   of size :math:`N`, the right-hand side bounds the gap to the
   integer placement and count optimum. For bounded rounding errors
   and fixed positive masses it is :math:`O(N^{-3})`.

.. prf:proof::

   At the chosen sites, :math:`A_j=F_*p_j^2`. Substitute
   :math:`Np_j=n_j-\delta_j` into :math:`R(n)=\sum_j A_j/n_j`
   and use :math:`\sum_j\delta_j=0`. The same identity applies
   to the curvature variance when masses are proportional to
   square roots of its site weights.

For degree two and uniform evaluation on each edge, let
:math:`c_{v,e}(t_e)` be the vertex Bernstein value divided by
the proper value :math:`h(t_e)` at the selected interior site.
Writing :math:`b(c)=1/5-c/5+2c^2/15` gives

.. math::

   A_v(t)=\sum_{e\ni v}w_e b(c_{v,e}(t_e)),\qquad
   A_e(t)=\frac{2w_e}{15h(t_e)^2}.

These are the endpoint cardinal energies
:math:`\int(b_v-c_{v,e}h)^2` and the proper cardinal
energy :math:`\int[h/h(t_e)]^2`, with the respective
evaluation weights.

For two equally weighted edges sharing the endpoint at coordinate
zero, symmetry makes the optimal interior sites equal. At the
midpoint, the derivative of :math:`L` in this common
coordinate is
:math:`(1-\sqrt 2)/(15\sqrt{2/15})<0`, so the minimum is to
the right. Indeed any stationary point in this symmetry class
is stationary in both coordinates, and the uniqueness proof
shows there is only one. The replay finds the site at about
0.507688 after optimizing the masses. The average-curvature
pilot in :prf:ref:`thm-interval-degree-pilot-star` instead uses
0.480217 for the same graph. The two losses call for offsets
in opposite directions.

The replay also uses a quadratic and a cubic edge meeting at one
endpoint, with evaluation weights 0.4 and 0.6. It checks the
sensitivity factor on each edge. The coefficient is 4.55784743
at the optimized sites and 4.76762030 at equally spaced sites,
with optimal masses for both choices.

.. _Dette and Melas: https://arxiv.org/abs/1105.3575
