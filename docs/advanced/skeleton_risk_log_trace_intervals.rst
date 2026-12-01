Pooling by intervals of log trace
=================================

Use the positive face traces :math:`\tau_s` and normalized risk of
:doc:`skeleton_risk_vector_pooling`. Allow arbitrary groups with equal
shares within each group. Let :math:`P(s)=\sqrt{\tau_s}/\sum_t\sqrt{\tau_t}`
be the shape-optimal face distribution, and put :math:`X_s=\tfrac12\log\tau_s`.
For a group with count :math:`F_g` and trace sum :math:`G_g`,

.. math::

   \frac{\sqrt{F_gG_g}}{\sum_{s\in g}\sqrt{\tau_s}}
   =\sqrt{\mathbb E_g e^X\,\mathbb E_g e^{-X}}
   =\min_{t\in\mathbb R}\mathbb E_g\cosh(X-t),

where :math:`\mathbb E_g` conditions on the group under :math:`P`.
The two expectations in the product have numerators
:math:`G_g,F_g`, respectively. The minimum follows by writing out
the two exponentials in the hyperbolic cosine. Its center is half
the log ratio of the expectations. The square root of the ratio
to the shape optimum is the sum of the displayed group ratios
weighted by :math:`P(g)`.

.. prf:proposition:: Conditional variance bounds the pooling excess
   :label: prop-risk-pooling-variance

   For each group let :math:`w_g` be its width in half-log trace
   and let :math:`v_g=\operatorname{Var}_g(X)`. Write
   :math:`\rho=R_{\rm groups}/R_{\rm shape}`. Then

   .. math::

      \frac12\sum_g P(g)v_g
      \ \le\ \sqrt\rho-1\
      \le\ \sum_g P(g)\kappa(w_g)v_g,\qquad
      \kappa(w)=\frac{\cosh(w)-1}{w^2},\quad\kappa(0)=\frac12.

.. prf:proof::

   For every center :math:`t`, the group expectation of
   :math:`\cosh(X-t)` is at least
   :math:`1+\frac12\mathbb E_g(X-t)^2\geq1+v_g/2`.
   For the upper bound take independent draws :math:`X,X'`
   in the group. The square of the group root ratio is
   :math:`\mathbb E_g\cosh(X-X')`. The power series gives
   :math:`\cosh(d)-1\leq\kappa(w_g)d^2` for
   :math:`|d|\leq w_g`, and
   :math:`\mathbb E_g(X-X')^2=2v_g`. Using
   :math:`\sqrt{1+u}\leq1+u/2` and averaging the group root
   ratios gives the bound, including zero-width groups.

For groups of width at most :math:`w`, the root-risk excess
is half the mean within-group variance with relative error at
most :math:`2\kappa(w)-1=O(w^2)` as :math:`w\downarrow0`.
For example, a group with 198 faces of trace :math:`1` and
one of trace :math:`4` gives conditional probabilities
:math:`99/100,1/100` in half-log trace. Its root-risk excess
is :math:`\sqrt{1+99/20000}-1`, bounded by :math:`99/40000`
using its variance. The midpoint width bound alone gives
:math:`\cosh((\log 2)/2)-1>0.06`.

.. prf:theorem:: Minimum number of groups for a relative excess
   :label: thm-risk-log-trace-group-count

   Fix a block with finitely many positive face traces and repeat
   it :math:`k` times. For any fixed :math:`\epsilon>0`, if the
   block traces are nonconstant, the minimum number of groups
   attaining risk at most :math:`(1+\epsilon)R_{\rm shape}`
   is :math:`\Theta(\sqrt k)`. The upper bound is attained by
   intervals of the total half-log trace. For constant block
   traces one group gives the shape optimum.

   More precisely, for :math:`0<\epsilon\leq1`, the number of
   groups in the interval construction is at most
   :math:`C\sqrt{k/\epsilon}` with :math:`C` depending only
   on the block. Grouping equal traces also provides the exact
   shape optimum with as many groups as there are distinct traces.

.. prf:proof::

   Under :math:`P`, the total half-log trace :math:`X` sums
   :math:`k` independent block values. Let :math:`\mu` be
   its mean and :math:`L>0` the width of the block support.
   On both sides of the mean, use intervals starting at an
   absolute distance :math:`a` from it, with width
   :math:`w(a)=\delta(1+a^2/k)`. Begin with :math:`a=0`
   and take successive outer endpoints up to distance
   :math:`kL`. Assign boundary points consistently to
   one interval.

   Evaluating the group expectation of :math:`\cosh` at the
   midpoint bounds its root ratio by :math:`\cosh(w(a)/2)`.
   Every point in the interval has :math:`|X-\mu|\geq a`.
   With :math:`Z=(X-\mu)/\sqrt k` and :math:`Y=1+Z^2`,
   we have :math:`w(a)\leq\delta Y` throughout the interval.
   Using :math:`\cosh(u)-1\leq u^2 e^u/2` for :math:`u\geq0`
   bounds the root-risk excess by
   :math:`\delta^2\mathbb E[Y^2 e^{\delta Y/2}]/8`.
   The variance bound in the quantization proof gives a
   log moment generating function for a centered block value
   of at most :math:`t^2L^2/8`. Independence and exponential
   Markov bounds give :math:`P(Z^2\geq u)\leq2e^{-2u/L^2}`.
   Integrating this tail shows that the expectation above
   is uniformly bounded in :math:`k` and in
   :math:`0<\delta\leq\min(1,2/L^2)`.
   Taking :math:`\delta=c\sqrt\epsilon` with a sufficiently
   small block-dependent :math:`c>0` gives risk at most
   :math:`(1+\epsilon)R_{\rm shape}` for
   :math:`0<\epsilon\leq1`. The choice for :math:`\epsilon=1`
   also works for larger tolerances.

   For :math:`a\leq kL`, the width satisfies
   :math:`w(a)\leq\delta(1+La)`, so
   :math:`1+(a+w(a))^2/k\leq C(1+a^2/k)` for a constant
   :math:`C` depending only on :math:`L` when
   :math:`\delta\leq1`. Each full
   interval contributes at least :math:`\delta/C` to the
   integral of :math:`(1+x^2/k)^{-1}` on that side.
   The integral over the positive half-line is
   :math:`\pi\sqrt k/2`. Including the last, possibly
   truncated interval, gives :math:`O(\sqrt k/\delta)` groups.

   For the lower bound, let :math:`t_g` be the minimizing
   center for the group that contains the sampled face.
   If the risk ratio is at most :math:`1+\epsilon`, the
   inequality :math:`\cosh(u)\geq1+u^2/2` gives
   :math:`\mathbb E(X-t_g)^2\leq2(\sqrt{1+\epsilon}-1)`.
   Hence intervals of a fixed radius around the group
   centers cover probability at least one half.

   To bound the mass of any such interval, choose two
   distinct block values with positive probabilities
   :math:`p,q`. Condition on which blocks take these two
   values and on the other block values. The number
   :math:`m` of selected blocks is binomial with parameters
   :math:`k,p+q`. It is at least :math:`k(p+q)/2` with
   probability :math:`1-O(1/k)` by Chebyshev's inequality.
   Conditional on these choices, the sum is a shifted,
   scaled binomial with parameters :math:`m,p/(p+q)`.
   Its largest atom is :math:`O(m^{-1/2})` by Stirling's
   bounds at its mode. A fixed-length interval meets a
   bounded number of the equally spaced atoms. Its
   unconditional probability is :math:`O(k^{-1/2})`,
   uniformly in its location. Covering probability one
   half takes :math:`\Omega(\sqrt k)` intervals.

.. prf:corollary:: Products from a fixed collection of blocks
   :label: cor-risk-log-trace-mixed-group-count

   Choose the factors of a product from a fixed finite collection
   of positive-trace blocks. Let :math:`m` be the number of
   factors with nonconstant traces. For each fixed relative
   tolerance :math:`\epsilon>0`, the minimum count of groups
   is :math:`\Theta(\sqrt m)` as :math:`m\to\infty`.
   For :math:`0<\epsilon\leq1` and :math:`m\geq1`, at most
   :math:`C\sqrt{m/\epsilon}` groups suffice with :math:`C`
   depending only on the collection.

.. prf:proof::

   Constant-trace factors shift the total log trace by a
   deterministic amount. The upper bound uses the other
   :math:`m` independent terms with their support widths
   bounded by the largest width in the collection. For the
   lower bound, one nonconstant type occurs a positive fraction
   of :math:`m` times, with this fraction bounded below by
   the reciprocal of the number of types. Conditional on the
   other factors, the sum over that type obeys the same uniform
   interval bound as in the repeated-block proof. The finitely
   many types give a uniform constant. The group-center
   argument then gives the claimed lower bound.

.. prf:theorem:: Group counts at small tolerances for lattice traces
   :label: thm-risk-pooling-lattice-tolerance

   Consider products from a fixed finite collection as in
   :prf:ref:`cor-risk-log-trace-mixed-group-count`. Write
   :math:`m\geq1` for the number of nonconstant factors and
   :math:`G_{\min}(m,\epsilon)` for the minimum number of
   groups attaining risk at most :math:`(1+\epsilon)R_{\rm shape}`
   for the given product. There are constants :math:`c>0`
   and :math:`0<\epsilon_0<1` depending only on the collection
   such that for :math:`0<\epsilon\leq\epsilon_0`,

   .. math::

      G_{\min}(m,\epsilon)
      \ \geq\
      c\min\{m,\sqrt{m\log(1/\epsilon)}\}.

   Suppose further that for a fixed :math:`h>0`, every type's
   half-log traces lie in a translate of :math:`h\mathbb Z`.
   Then an interval grouping attains the reverse inequality
   up to a constant factor depending on the collection and
   :math:`h`.

.. prf:proof::

   For the lower bound, take a nonconstant type that occurs
   :math:`K` times with :math:`K` at least a fixed positive
   fraction of :math:`m`. Choose two of its half-log traces
   separated by :math:`\Delta>0`. Condition on which of
   those factors take the chosen pair of values, and on the
   values taken by all remaining factors. With probability
   bounded below uniformly for large :math:`K`, the number
   :math:`b` of selected factors is at least a fixed positive
   fraction of :math:`K`. This follows from Chebyshev's
   inequality since both values have positive probabilities.
   Conditional on these choices, the total half-log trace
   has the form :math:`x_0+\Delta J` where :math:`J` is
   binomial with parameters :math:`b,p` and :math:`0<p<1`
   depends only on the chosen type and pair.

   Each group has an optimal hyperbolic cosine center
   :math:`t_g`. At most one conditional lattice atom per
   center lies at distance strictly less than
   :math:`\Delta/2` from it. Consequently, for :math:`G`
   groups at most :math:`G` of the conditional atoms can
   avoid contributing at least :math:`\cosh(\Delta/2)-1`
   per unit probability to the root-risk excess. This
   holds even when different faces with the same trace
   belong to different groups.

   For a binomial law with :math:`b` trials, if
   :math:`G\leq c_0 b` with :math:`c_0>0` sufficiently
   small, choose :math:`G+\lfloor\sqrt b\rfloor`
   consecutive atoms starting at :math:`\lfloor bp\rfloor`.
   For large :math:`b` these stay in a fixed closed
   subinterval of :math:`(0,1)` after dividing their indices
   by :math:`b`. Stirling's bounds and the quadratic
   upper bound on the binary relative entropy near
   :math:`p` give each atom probability at least

   .. math::

      c_1 b^{-1/2}\exp[-C_1(1+G^2/b)].

   At least :math:`\lfloor\sqrt b\rfloor` of these atoms
   are outside the :math:`G` center neighborhoods.
   Since the event :math:`b\geq c_2 m` has probability
   bounded below, the root-risk excess is at least
   :math:`c_3\exp(-C_3 G^2/m)` whenever
   :math:`G\leq c_0c_2 m`. Comparing with
   :math:`\sqrt{1+\epsilon}-1\leq\epsilon/2` gives the
   lower bound for sufficiently small :math:`\epsilon`.
   When :math:`G>c_0c_2m` the linear term already gives
   the bound. The constants can be chosen over the
   finite collection of types and decreased to include
   the bounded values of :math:`m`, for which at least
   one group is needed.

   For the upper bound, the total half-log trace lies on
   a translate of the common lattice. Form one group for
   each distinct trace within distance :math:`r` of its
   mean :math:`\mu`. These groups incur no excess and
   use at most :math:`1+2r/h` labels. Use the intervals
   of width :math:`\delta(1+a^2/m)` from the preceding
   construction on the two tails, starting at distance
   :math:`r`. Fix a small positive :math:`\delta`
   independent of :math:`m,\epsilon`. The same integral
   bound counts at most :math:`O(\sqrt m)` tail intervals.
   With :math:`Z=(X-\mu)/\sqrt m`, the midpoint
   bound shows that the root-risk excess is at most

   .. math::

      \mathbb E\!\left[e^{\delta(1+Z^2)/2}
          {\bf1}_{\{|Z|\geq r/\sqrt m\}}\right]
      \leq C_4\exp(-c_4r^2/m).

   The last inequality is Cauchy–Schwarz and the uniform
   subgaussian tail of :math:`Z`, taking :math:`\delta`
   small enough to bound :math:`\mathbb E e^{\delta(1+Z^2)}`.
   Choosing :math:`r=A\sqrt{m\log(B/\epsilon)}` for fixed
   suitable :math:`A,B` makes the last display at most
   :math:`\epsilon/3`, which gives risk at most
   :math:`(1+\epsilon)R_{\rm shape}` for
   :math:`\epsilon\leq1`. The entire lattice support
   has only :math:`O(m)` trace values, so grouping each
   trace separately supplies the linear bound.

In particular, repeated quadratic segments have only
two factor trace values and hence a common lattice.
For small tolerances, their minimum group count has
order :math:`\min\{m,\sqrt{m\log(1/\epsilon)}\}`.

.. prf:theorem:: Rational traces at small tolerances
   :label: thm-risk-pooling-prime-exponent-tolerance

   Repeat a fixed block with finitely many positive rational
   face traces :math:`\tau_s` a total of :math:`m\geq1` times.
   Let :math:`d>0` be its prime-exponent rank in
   :prf:ref:`thm-risk-minimal-exact-integer-summary`.
   For :math:`0<\epsilon\leq 1/2`, the minimum group count
   attaining risk at most :math:`(1+\epsilon)R_{\rm shape}`
   obeys the bound below with :math:`C` depending only on
   the block.

   .. math::

      G_{\min}(m,\epsilon)\leq C\min\left\{\sqrt{m/\epsilon},\
          [m\log(1/\epsilon)]^{d/2},\ m^d\right\}.

   Write :math:`\tau_s=b_s/D` with positive integers
   :math:`b_s,D`, let :math:`B=\max_s b_s` and
   :math:`p_*=\min_s P(s)`, where :math:`P` is the
   one-block shape-optimal distribution. If

   .. math::

      \epsilon<\frac{1}{16}(p_*/B^2)^m,

   every grouping within tolerance uses at least as many
   groups as there are distinct product traces. The minimum
   group count then equals the exact shape-optimal count.

.. prf:proof::

   The interval construction already gives the first bound.
   The third follows by taking one group per exact trace.
   For the middle bound write :math:`V\in\mathbb Z^d` for
   the block exponent vector in a lattice basis. Under the
   product distribution, :math:`S_m=\sum_{i=1}^m V_i`
   has independent, identically distributed summands.
   Each coordinate is bounded, so the same exponential Markov
   argument as for half-log traces and a union bound give

   .. math::

      P(\|S_m-\mathbb E S_m\|_\infty>r)
      \leq C e^{-c r^2/m}

   for block-dependent constants :math:`C,c>0`.
   Use one group per exponent vector in this central box.
   These groups have zero excess because their traces are
   constant. There are at most :math:`(2r+2)^d` groups.
   On the complement, use the half-log trace intervals of
   width :math:`\delta(1+a^2/m)` with fixed small
   :math:`\delta>0` and :math:`a` measured from the mean
   of the half-log trace :math:`X` on each side.
   The count of these intervals is :math:`O(\sqrt m)`.
   Restricting an interval to the complement preserves its
   bound on width and its minimum distance from the mean.
   With :math:`Z=(X-\mathbb E X)/\sqrt m`, the complement's
   contribution to the overall root-risk excess is at most

   .. math::

      \mathbb E\!\left[e^{\delta(1+Z^2)/2}
          {\bf1}_{\{\|S_m-\mathbb E S_m\|_\infty>r\}}\right]
      \leq C' e^{-c' r^2/m}.

   This uses Cauchy–Schwarz and the bounded exponential
   moment of :math:`Z^2` for small :math:`\delta`.
   Choosing :math:`r=A\sqrt{m\log(H/\epsilon)}` with
   appropriate block-dependent :math:`A,H` gives
   root-risk excess at most :math:`\epsilon/3`.
   Together the central and complementary groups have
   the asserted count.

   For the necessity claim, distinct product traces have
   distinct positive integer numerators bounded by
   :math:`B^m` with common denominator :math:`D^m`.
   Integrating :math:`1/t` between two such numerators shows
   that distinct half-log traces are separated by at least
   :math:`h_m=1/(2B^m)`. Each reachable trace has probability
   at least :math:`p_*^m` because some sequence of block
   faces attains it. A group center can be within distance
   strictly less than :math:`h_m/2` of at most one trace.
   With too few groups, an uncovered trace contributes at least
   :math:`p_*^m(\cosh(h_m/2)-1)\geq p_*^m h_m^2/8`
   to the root-risk excess. The relative risk excess is
   at least twice this amount, which gives the threshold.

For cubic triangles, :math:`d=2`, so the middle bound is
:math:`O(m\log(1/\epsilon))`. The central-box construction uses exact
integer trace summaries only for central faces and log-trace
intervals for the rest.

.. prf:proposition:: Optimal finite interval partitions
   :label: prop-risk-optimal-log-trace-partition

   For a finite positive-trace face set, an optimum using
   at most :math:`G\geq1` groups can be chosen as consecutive
   intervals in sorted half-log trace, with all faces of
   each equal trace assigned together. For :math:`d`
   distinct traces, write :math:`g=\min(G,d)` and :math:`e=d-g`.
   For :math:`1<g<d`, the partition can be found in
   :math:`O(g(e+1)\log(e+1))` arithmetic operations and
   linear storage in :math:`d`, given the sorted trace values
   and their multiplicities. If the input lists :math:`n`
   individual faces in trace order, a separate linear pass in
   :math:`n` supplies these multiplicities.

.. prf:proof::

   At fixed centers, assigning each face to the nearest center
   minimizes its cost pointwise and gives intervals. Ties
   can be settled consistently for equal traces, so each
   trace value acts as one point with its multiplicity.
   Consecutive equal entries in a sorted face list can be
   counted in one pass.
   Starting from an optimal partition and then reoptimizing
   the reassigned centers proves interval optimality.
   Splitting between distinct traces can only decrease the
   objective, so exactly :math:`\min(G,d)` intervals
   suffice. If :math:`d=1`, one group is optimal.

   Write :math:`w(I)=\sqrt{F_I G_I}` for an interval cost.
   An optimal center lies between the smallest and largest
   half-log traces of the interval. For three consecutive
   nonempty intervals :math:`A,B,C`, compare the centers of
   :math:`B` and :math:`ABC`. If :math:`t_B\leq t_{ABC}`,
   evaluate :math:`AB` at the center of :math:`B` and
   :math:`BC` at the center of :math:`ABC`. All points in
   :math:`A` are closer to the former center, so

   .. math::

      w(AB)+w(BC)\leq w(ABC)+w(B).

   If the center of :math:`B` is larger, exchange the two
   assigned centers and use the points in :math:`C`.

   The dynamic program for :math:`h` intervals and the first
   :math:`j` distinct traces minimizes the cost for the first
   :math:`i` distinct traces in :math:`h-1` intervals plus
   :math:`w([i+1,j])` over :math:`h-1\leq i<j`.
   Prefix sums give constant-time interval costs. The
   displayed inequality is the Monge inequality for the
   split costs. If two columns :math:`j<j'` had smallest
   minimizing splits :math:`i>i'`, the inequality would
   bound the sum of costs at the swapped splits by the sum
   of the two minima. The swapped splits would then also
   be minimizing, contradicting smallestness at :math:`j`.
   Thus the smallest minimizing split is nondecreasing.
   Evaluate the middle column of a range and recurse on
   each half with split bounds restricted by that column's
   minimizer. The total number of candidates per recursion
   depth is linear in the number of feasible columns.
   A computation with :math:`g` groups may restrict row
   :math:`h` to prefixes of sizes :math:`h,\ldots,h+e`,
   leaving at least one trace for every remaining group.

   To recover the partition with linear storage, compute
   forward prefix costs for the first half of the groups
   and reverse suffix costs for the second half. The
   sum of these two costs gives the best partition for
   each possible middle boundary. Choose a minimizing
   boundary, discard the cost arrays, and recurse on
   the two sides. A side with one group or with as
   many groups as distinct traces has an immediate
   partition. Among the remaining subproblems at each
   recursion depth, the sum of excess trace counts is
   at most :math:`e`, and each excess is positive. The
   largest number of groups in a subproblem at depth
   :math:`j` is at most :math:`\lceil g/2^j\rceil`.
   Thus the row work summed over all depths is
   :math:`O(g(e+1)\log(e+1))`. The interval prefix sums
   and the current pair of cost arrays fit in linear storage.

.. prf:corollary:: Error from rounded interval costs
   :label: cor-risk-log-trace-rounded-dp

   Suppose every interval cost is rounded downward by at most
   :math:`\eta`. In the preceding reconstruction algorithm
   with :math:`1<g<d`, the returned partition's sum of true
   interval costs exceeds the optimum by at most

   .. math::

      2g\eta\bigl(1+2\lceil\log_2(e+1)\rceil\bigr)
          \lceil\log_2 g\rceil.

.. prf:proof::

   The rounded split costs, including any previous row
   as additive constants per split, satisfy the Monge
   inequality with an additive error at most :math:`2\eta`.
   The two previous-row values cancel, and the two rounded
   terms on the upper-bound side each differ from their
   true costs by at most :math:`\eta`.

   At a middle column let the chosen split be :math:`b`.
   For a column to its left and an excluded split
   :math:`i>b`, apply this inequality to splits
   :math:`b,i` at the left and middle columns. Since
   :math:`b` minimizes the rounded cost at the middle
   column over the available range, its cost at the left
   column is at most the cost of :math:`i` plus
   :math:`2\eta`. The analogous inequality for
   :math:`i<b` holds to the right. Thus each depth of
   split-range restriction increases the best available
   rounded cost by at most :math:`2\eta`.

   With :math:`D=\lceil\log_2(e+1)\rceil`, interval
   rounding and split restriction together give a row
   error at most :math:`\eta(1+2D)` beyond the errors
   inherited from the preceding row. In a subproblem
   with :math:`h` groups this bounds the sum of forward
   and reverse errors by :math:`h\eta(1+2D)`. Selecting
   the middle boundary from these approximate costs
   can therefore raise the exact minimum at that
   boundary by at most twice this amount. The sums of
   the group counts at each depth are bounded by
   :math:`g`, and at most :math:`\lceil\log_2 g\rceil`
   nontrivial depths are needed. Adding the boundary
   losses gives the stated bound.

.. prf:proposition:: Diminishing risk improvements from additional groups
   :label: prop-risk-convex-pooling-budget

   For a finite set of positive traces with :math:`d`
   distinct values and positive counts, let :math:`V(g)`
   be the minimum sum of group root costs with at most
   :math:`g` groups, for :math:`1\leq g\leq d`.
   This sequence is strictly decreasing and satisfies

   .. math::

      2V(g)\leq V(g-1)+V(g+1)
      \qquad (1<g<d).

   The optimal relative risk :math:`V(g)^2/V(d)^2` is
   also strictly decreasing and its successive improvements
   are strictly decreasing for :math:`d\geq3`.

.. prf:proof::

   By :prf:ref:`prop-risk-optimal-log-trace-partition`, use
   consecutive intervals of the distinct traces. If there
   are fewer than :math:`d` groups, some interval has
   at least two traces. Separate its lowest trace from the
   remaining traces. The two groups then have different
   mean traces, and strict Cauchy–Schwarz shows that their
   total root cost is smaller. Thus :math:`V(g)` strictly
   decreases and one can use exactly :math:`g` groups.

   Write :math:`w(a,b)` for the root cost of traces
   :math:`a+1,\ldots,b`. Write the endpoints of optimal partitions with
   :math:`g-1` and :math:`g+1` groups as
   :math:`0=a_0<\cdots<a_{g-1}=d` and
   :math:`0=b_0<\cdots<b_{g+1}=d`, respectively.
   Since :math:`a_0<b_1` and :math:`a_{g-1}>b_g`,
   take the first :math:`j\geq1` with
   :math:`a_j\geq b_{j+1}`. Then
   :math:`a_{j-1}<b_j<b_{j+1}\leq a_j`.
   Exchange the two right endpoints of these intervals and
   exchange the path suffixes after them. In the first new
   path there are :math:`j-1` intervals before the exchange,
   one exchanged interval and :math:`g-j` after it.
   In the other new path the counts are
   :math:`j,1,g-1-j`. Both paths therefore use
   :math:`g` groups. The Monge inequality for the two
   exchanged intervals gives

   .. math::

      w(a_{j-1},b_{j+1})+w(b_j,a_j)
      \leq w(a_{j-1},a_j)+w(b_j,b_{j+1}),

   with equality when :math:`a_j=b_{j+1}`. Their combined
   cost is at most :math:`V(g-1)+V(g+1)`. Each new path
   costs at least :math:`V(g)`, giving the desired bound.
   Squaring the midpoint inequality and using strict
   convexity of the square at the unequal positive values
   :math:`V(g-1),V(g+1)` proves the claim for relative risk.

Let :math:`\delta_g=V(g)-V(g+1)` for :math:`g<d`, with
:math:`\delta_0=+\infty` and :math:`\delta_d=0`. If each
group carries the same penalty :math:`\lambda\geq0` in
root-cost units, :math:`g` is optimal for
:math:`V(g)+\lambda g` exactly when
:math:`\delta_g\leq\lambda\leq\delta_{g-1}`.
This follows by looking at the consecutive differences
:math:`\lambda-\delta_g`, which are nondecreasing.
Every group count is supported by some penalty, allowing
ties at the endpoints of these ranges.

.. prf:corollary:: Penalized interval search with selectable ties
   :label: cor-risk-penalized-pooling

   For any fixed group penalty, an optimal interval partition
   can be found with :math:`O(d\log d)` exact comparisons and
   :math:`O(d)` storage using prefix sums for interval costs.
   The same bounds apply when finding the smallest and
   largest group counts among optimal interval partitions
   whose groups keep equal traces together. Given two such
   optimal partitions at the same penalty, one with any
   intermediate group count can be constructed in
   :math:`O(d)` operations.

.. prf:proof::

   For a fixed penalty :math:`\lambda`, the optimum for
   the first :math:`j` traces is

   .. math::

      U(0)=0,\qquad
      U(j)=\min_{0\leq i<j}\{U(i)+w(i,j)+\lambda\}.

   Regard each finalized index :math:`i` as a row of
   candidate values on all later columns. For rows
   :math:`i<i'` and columns after :math:`i'`,
   the Monge inequality makes the newer row's value
   minus the older row's value nonincreasing in the
   column. Thus the columns where the newer row wins
   form a suffix. This still holds when equal values
   are compared using the group counts of the two
   prefixes, which are fixed for each row.

   Maintain the minimizing rows with their first columns
   of optimality on the unprocessed suffix. The next
   column is evaluated from the first active row.
   To insert a finalized row, compare it with the last
   row from the start of its remaining interval through
   the last column. If the new row
   wins at the start of that interval, discard the last
   row and repeat with its predecessor temporarily
   extended to the last column. If the new row loses at
   the last column, retain the old rows. Otherwise, binary
   search the first column where the new row wins and
   append it there. If all active rows were discarded,
   insert the new row at the first unprocessed column.
   The single-crossing property justifies
   each deletion and preserves the earlier part of the
   lower envelope. Each row is inserted and removed at
   most once, and each insertion performs at most one
   binary search. Storing the chosen predecessor for each
   column recovers the partition. Comparing group counts
   as a secondary key in either order gives the two
   extreme optimal counts.

   For the last claim, let the two optimal paths with
   counts :math:`p<q` have endpoints :math:`a_j,b_j`,
   and let :math:`s` be an intermediate count. Put
   :math:`t=q-s` and take the first :math:`j` with
   :math:`a_j\geq b_{j+t}`. Such a crossing exists
   because :math:`a_0<b_t` and :math:`a_p>b_{p+t}`.
   Exchange the nested arcs with endpoints
   :math:`(a_{j-1},a_j)` and :math:`(b_{j+t-1},b_{j+t})`
   and exchange their suffixes, as in the convexity proof.
   The new paths have :math:`s` and :math:`p+q-s`
   arcs. Their total cost cannot increase by Monge,
   and their combined penalty is unchanged. Each new
   path is therefore optimal.

For rational traces and a rational penalty,
``tools.risk_research.penalized_pooling.penalized_trace_partition``
implements the interval search. Integer square roots enclose
each prefix cost and resolve strict comparisons. The starting
precision accounts for the scale of the smallest trace. The search
keeps exact totals for rational roots and roots in one irrational
square class along a common predecessor path.
For long comparisons it refines cached prefix bounds before
expanding the roots. When bounds still overlap, the search
cancels the shared predecessor path and refines the remaining
terms. Square-class totals can certify exact ties. Unequal costs
with overlapping bounds at the precision limit raise a precision
error.

.. prf:corollary:: Selecting a budget from a relative tolerance
   :label: cor-risk-pooling-budget-bracket

   For a relative tolerance :math:`\epsilon\geq0`, the
   minimum feasible group count and one optimal interval
   partition at that count can be found by a shrinking
   bracket of penalized searches. Each search uses the
   slope determined by two known optimal partitions.

.. prf:proof::

   Put :math:`T=\sqrt{1+\epsilon}\,V(d)`. The goal is the
   first :math:`g` for which :math:`V(g)\leq T`.
   Both endpoint paths, with one group and with all
   distinct traces separated, are known directly. If
   one group is feasible, return that partition. Otherwise
   start with :math:`p=1,q=d` and maintain
   :math:`V(p)>T\geq V(q)`, along with optimal endpoint
   paths. An adjacent bracket returns the path for :math:`q`.

   For a wider bracket, use the penalty

   .. math::

      \lambda=\frac{V(p)-V(q)}{q-p}.

   Then :math:`p,q` have the same penalized value.
   Convexity gives :math:`V(r)-V(p)\geq\lambda(p-r)`
   for :math:`r<p`, and
   :math:`V(q)-V(r)\leq\lambda(r-q)` for :math:`r>q`.
   Thus every group count outside the bracket has at least
   the common penalized value.
   If a penalized search finds a strict improvement, its
   group count :math:`r` satisfies :math:`p<r<q`.
   Its path attains :math:`V(r)`, since penalties are
   constant over paths with :math:`r` groups. Replace
   the infeasible endpoint if :math:`V(r)>T`, and the
   feasible endpoint otherwise.

   If the penalized minimum equals the common endpoint
   value, convexity shows all intermediate counts have
   that value. In this case
   :math:`V(g)=V(p)-\lambda(g-p)` on the bracket.
   The first feasible integer is
   :math:`p+\lceil(V(p)-T)/\lambda\rceil`.
   Use the two endpoint paths and the exchange in
   :prf:ref:`cor-risk-penalized-pooling` to obtain the
   corresponding optimal partition, or use the known
   path directly if this integer is :math:`q`.

   Each strict improvement reduces the bracket by at
   least one. The procedure terminates in at most
   :math:`d-2` penalized searches when :math:`d\geq2`.

For rational traces and rational :math:`\epsilon`, the
threshold and secant penalties are rational linear
combinations of square roots of rational numbers. Exact
comparisons can use the square-class criterion of
:prf:ref:`prop-risk-equality-two-groupings` and outward
intervals. Rational factors in a radical sum can be absorbed
by squaring their magnitudes and multiplying the radicands.

The research function
``tools.risk_research.penalized_pooling.minimum_trace_partition``
implements this selection for a rational tolerance. It uses
the exact secant penalties in the interval comparisons and
returns the partition at the smallest feasible count. When
a tolerance lies exactly on the risk threshold, that count
is feasible.

.. prf:proposition:: Exact risk of the first reduction in group count
   :label: prop-risk-first-pooling-loss

   For distinct positive traces
   :math:`0<\tau_1<\cdots<\tau_d` with face counts
   :math:`n_i>0` and :math:`d\geq2`, let
   :math:`S=\sum_i n_i\sqrt{\tau_i}`. Define

   .. math::

      \Delta_i =
      \frac{n_i n_{i+1}(\sqrt{\tau_{i+1}}-\sqrt{\tau_i})^2}
      {\sqrt{(n_i+n_{i+1})(n_i\tau_i+n_{i+1}\tau_{i+1})}
          + n_i\sqrt{\tau_i}+n_{i+1}\sqrt{\tau_{i+1}}},
      \qquad \Delta=\min_{1\leq i<d}\Delta_i.

   The minimum relative risk excess with at most :math:`d-1`
   groups is :math:`2\Delta/S+(\Delta/S)^2`. This is also
   the smallest tolerance at which the number of groups can
   be reduced below :math:`d`.

.. prf:proof::

   By :prf:ref:`prop-risk-optimal-log-trace-partition`, an
   optimum with the given budget can be chosen as
   :math:`d-1` consecutive intervals of distinct traces.
   Such a partition leaves every trace separate except one
   adjacent pair. Its root-risk sum replaces
   :math:`n_i\sqrt{\tau_i}+n_{i+1}\sqrt{\tau_{i+1}}` by
   :math:`\sqrt{(n_i+n_{i+1})(n_i\tau_i+n_{i+1}\tau_{i+1})}`.
   Subtracting the square of the former term from the square
   of the latter yields the numerator in :math:`\Delta_i`.
   Dividing by their sum gives the increase.
   Minimizing this increase and squaring the ratio to
   :math:`S` gives the formula.

The upper and lower guarantees for rational traces give the
scale of grouping as the product grows. For a finite product,
this formula gives its exact threshold by a single scan in
trace order. The numerator can also be written using
:math:`(\tau_{i+1}-\tau_i)^2/
(\sqrt{\tau_i}+\sqrt{\tau_{i+1}})^2` in place of the
squared root difference.

In the product of 32 cubic triangles, the minimum is attained
by merging the trace classes of histograms :math:`(32,0)`
and :math:`(31,1)`, where the two entries count vertices
and edges among the factors. Use :math:`F_{ij},G_{ij}`
from :doc:`skeleton_risk_quantized_pooling` and sort by
:math:`G_{ij}/F_{ij}`. For each pair, enclose the three
roots in the difference by scaling each by :math:`2^{128}`
and using outward integer square roots. The scaled increase
for the first pair is at most :math:`23428890460537672238509787`.
For all other adjacent pairs it is at least
:math:`91073095585298935711206148`. Using the same precision to
enclose :math:`S` places the relative risk excess of the
560-group optimum between :math:`5.0484\cdot10^{-30}` and
:math:`5.0485\cdot10^{-30}`.

.. prf:proposition:: Exact risk for a small number of group reductions
   :label: prop-risk-few-pooling-reductions

   For :math:`d` ordered distinct positive trace classes, let
   :math:`W(i,j)` be the root cost of pooling classes :math:`i+1`
   through :math:`j`, and set

   .. math::

      D(i,j)=W(i,j)-\sum_{a=i}^{j-1}W(a,a+1).

   Let :math:`F(t,h)` be the minimum additional root cost for
   grouping the first :math:`t` classes into exactly :math:`t-h`
   intervals. Take :math:`F(0,0)=0` and set infeasible entries to
   :math:`+\infty`. For :math:`0\leq h<t`,

   .. math::

      F(t,h)=\min_{0\leq b\leq h}
      \{ F(t-b-1,h-b)+D(t-b-1,t)\}.

   If :math:`S=\sum_{a=0}^{d-1}W(a,a+1)`, the optimum relative
   risk excess at :math:`d-h` groups is
   :math:`2F(d,h)/S+(F(d,h)/S)^2`. All values for reductions
   :math:`h\leq r<d` can be computed together in
   :math:`O(d(r+1)^2)` arithmetic operations and comparisons,
   with :math:`O((r+1)^2)` stored values in addition to the input.

.. prf:proof::

   Each interval of length :math:`b+1` accounts for :math:`b`
   reductions relative to singletons. Subtracting the singleton
   costs makes the objective additive in :math:`D`. For the last
   interval of a feasible partition of the prefix, the remaining
   prefix has length :math:`t-b-1` and needs :math:`h-b`
   reductions. Conversely, every feasible predecessor extends
   by that interval. The optimal interval theorem and positivity
   of the improvement from splitting cover the original problem
   with at most :math:`d-h` groups.

   On visiting each endpoint :math:`t`, compute the :math:`r+1`
   candidate costs using count, trace and singleton-cost sums for
   the last :math:`r+1` classes. Only the preceding :math:`r+1`
   rows of :math:`F` are needed. These bounds count arithmetic
   operations and comparisons, with the cost of certifying a
   radical comparison depending on the input.

For :math:`d\geq3` and two reductions, the candidates are one
interval of length three or two disjoint adjacent pairs. For a
pair starting at class :math:`j+1`, the best compatible pair to
its left costs :math:`\min_{0\leq i\leq j-2}D(i,i+2)`. Updating
this running minimum and scanning the triples gives the optimum
with linear work and constant stored values beyond the input.

The best single reduction need not belong to a best double
reduction. With four classes of count one and traces
:math:`100,169,225,324`, the middle pair costs less than
:math:`1/10` while each outer pair costs more than :math:`1/10`.
The two outer pairs together cost less than :math:`1/3` since
their losses are less than :math:`39/200` and :math:`137/1000`,
respectively. Each triple costs more than :math:`2/5`. These
strict bounds follow by squaring the corresponding rational
bounds on the pair and triple roots. Thus the second optimum
keeps the boundary removed by the first optimum.

For 32 cubic triangles, the optimal 559-group partition
merges the first three histograms in trace order,
:math:`(32,0),(31,1),(31,0)`, into one interval. Using the
same :math:`2^{128}` root bounds as for 560 groups, the scaled
additional root cost of this triple lies in

.. math::

   [120919838860727114583205881,\;120919838860727114583205885].

Every other candidate has scaled loss at least
:math:`907836167630760503678444434`. To reproduce the lower
bound, subtract the upper singleton bounds from each lower
pair or triple bound. Use the running minimum of these lower
pair losses to enumerate the best lower bound for each possible
right pair, then take the minimum over these and the remaining
triples. Dividing the winning loss bounds by the opposing bounds
on :math:`2^{128}S` places the relative excess of the 559-group
optimum between :math:`2.60556\cdot10^{-29}` and
:math:`2.60557\cdot10^{-29}`.

.. prf:proposition:: Evaluate a pooling loss without subtracting risk totals
   :label: prop-risk-positive-pooling-loss

   Give every block :math:`A` the count :math:`N_A` and trace
   sum :math:`T_A`. For disjoint nonempty blocks :math:`A,B`,
   define :math:`X=N_BT_A`, :math:`Y=N_AT_B`, and write

   .. math::

      E(A,B) =
      \frac{(X-Y)^2}
      {(\sqrt{X}+\sqrt{Y})^2
       \bigl(\sqrt{(N_A+N_B)(T_A+T_B)}
             +\sqrt{N_AT_A}+\sqrt{N_BT_B}\bigr)}.

   For any partition of the trace classes, start with singleton
   classes and merge pairs of blocks within each group until the
   partition is obtained. Let :math:`E` be the sum of the merge
   increments and :math:`S=\sum_i n_i\sqrt{\tau_i}`. Then the
   logarithm of the risk relative to unrestricted sampling is

   .. math::

      2\log(1+E/S).

   The required number of merge increments is the number of
   trace classes minus the number of groups. The value of
   :math:`E` is independent of the order of the merges.

.. prf:proof::

   For a block let :math:`W(A)=\sqrt{N_AT_A}`. The difference
   between :math:`W(A\cup B)^2` and :math:`(W(A)+W(B))^2`
   is :math:`X+Y-2\sqrt{XY}=(\sqrt X-\sqrt Y)^2`. Rationalize
   this last root difference and divide by
   :math:`W(A\cup B)+W(A)+W(B)` to obtain :math:`E(A,B)`.
   Thus each term equals :math:`W(A\cup B)-W(A)-W(B)`.
   Summing over the merges leaves the final root cost minus
   :math:`S`. Squaring the ratio of root costs proves the
   log-risk identity.

For rational input, :math:`X-Y` can be evaluated exactly and
all other additions in the formula are of nonnegative terms.
Once the root bounds in a denominator are positive, taking
their reciprocals in reverse order gives outward bounds on
the loss. The strictly positive contributions can also be
summed in the log domain and passed to a log-one-plus
calculation. In particular, a loss smaller than the floating
point spacing of either of the risks can still be representable
as a relative excess.

If each merge increment and :math:`S` is available with
relative error at most :math:`\eta<1`, keeping zero increments
exact, the sum of the perturbed increments obeys the same
relative error bound in exact arithmetic. The quotient
:math:`E/S` then has relative error at most
:math:`2\eta/(1-\eta)`. For :math:`E>0`, the same bound holds
for the logarithm in the proposition since
:math:`z\mapsto\log(1+z)` is increasing and concave on
:math:`[0,\infty)` and vanishes at zero.

For the 32 cubic triangles of :doc:`skeleton_risk_quantized_pooling`,
24 intervals suffice to keep the excess below five percent.
Sort the 561 histograms by increasing rational per-face trace.
Counting from the start of this ordered list, use the following
exclusive endpoints.

.. math::

   \begin{gathered}
   228,261,284,302,318,331,344,354,364,376,385,394,\\
   403,410,418,427,436,446,457,469,479,494,509,561.
   \end{gathered}

Sum counts and traces in each interval using the histogram
formulas in the quantization chapter. Its 32-bit outward
rounding gives integer bounds
:math:`119950262864786049927412850` and
:math:`119950262864786049927412874` for the scaled sum of
the 24 square roots. Dividing the square of the upper
bound by the square of the lower shape bound
:math:`117151041358768864766619254` gives a rational upper
bound below :math:`21/20`.

Twenty-four is also the minimum group count at this tolerance.
The exact secant search returns the displayed endpoints for
:math:`\epsilon=1/20`. For an independent lower certificate,
round each interval root cost downward at scale :math:`2^{128}`
to obtain an integer :math:`w_-(i,j)`. Evaluate

.. math::

   L(1,j)=w_-(0,j),\qquad
   L(g,j)=\min_{g-1\leq i<j}\{L(g-1,i)+w_-(i,j)\}
   \quad(2\leq g\leq23,\ g\leq j\leq561).

Because every interval root was rounded down, this recurrence
keeps a lower bound on the optimal root sum without assuming
that rounded split indices remain monotone. The resulting
integer and the unrestricted upper root sum :math:`S_+`
at the same scale are

.. math::

   \begin{aligned}
   L(23,561)&=9526327722476143442914021149126786192070307134252365417,\\
   S_+&=9281661743487842421046965225513144625456329154595217553.
   \end{aligned}

They satisfy :math:`20L(23,561)^2>21S_+^2`. Thus even the
best 23-group partition exceeds the five-percent tolerance.
