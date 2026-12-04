Risk at a finite design
=======================

The population coefficients in :prf:ref:`thm-skeleton-assembled-risk`
describe the large-budget limit. For a realized design, the conditional
risk uses its empirical proper blocks and boundary transfers. This
distinction matters even when every face is fitted with full column rank.

Finite-design prediction risk
-----------------------------

Use the assembled notation :math:`T_s,B_s,G_\mu` from
:eq:`assembled-risk-grams`--:eq:`assembled-risk-traces`. Bare simplices
and simploids fit the same notation by treating each active face as its
own cell. Fix the parameter rows and write :math:`Z_{s,T}` and
:math:`Z_{s,B}` for the proper and boundary design blocks. Identified
occurrences of a boundary control use one global column, with their basis
values added in that column.

.. prf:theorem:: Conditional skeleton risk
   :label: thm-finite-design-skeleton-risk

   Assume the model is correctly specified, every :math:`Z_{s,T}` has full
   column rank, and observation errors conditional on the design are
   independent with mean zero and common output covariance :math:`\Sigma`.
   Define :math:`\widehat C[T_s,B_s]=Z_{s,T}^+Z_{s,B}` and let other entries
   be zero. Put :math:`\widehat P=(I+\widehat C)^{-1}` and write
   :math:`\widehat E_s=\widehat P[:,T_s]`. Conditional on the design
   :math:`\mathcal X`, the integrated squared prediction error is

   .. math::
      :label: finite-design-skeleton-risk

      R(\mathcal X)
      =\operatorname{tr}(\Sigma)\sum_s
          \operatorname{tr}\!\left[
           (Z_{s,T}^{\top}Z_{s,T})^{-1}
           \widehat E_s^{\top}G_\mu\widehat E_s\right].

.. prf:proof::

   The control error on :math:`T_s` is
   :math:`Z_{s,T}^+\varepsilon_s-\widehat C[T_s,B_s]e_{B_s}`.
   The block triangular solve expresses the full error matrix as
   :math:`e=\sum_s\widehat E_s Z_{s,T}^+\varepsilon_s`. Different terms
   have zero cross covariance. If :math:`D` is a symmetric matrix on the
   rows of :math:`\varepsilon_s`, then
   :math:`E[\operatorname{tr}(\varepsilon_s^\top D\varepsilon_s)\mid
   \mathcal X]=\operatorname{tr}(\Sigma)\operatorname{tr}(D)`.
   Apply this identity to each term of
   :math:`E[\operatorname{tr}(e^\top G_\mu e)\mid\mathcal X]` and use
   :math:`Z_{s,T}^+(Z_{s,T}^+)^\top=(Z_{s,T}^\top Z_{s,T})^{-1}`.

For independent uniform sampling on each active face with
:math:`n_s/N\to q_s>0`, the strong law gives
:math:`N R(\mathcal X)/\operatorname{tr}(\Sigma)\to\sum_s c_s/q_s`
almost surely when :math:`\operatorname{tr}(\Sigma)>0`. The inverse moments
in :prf:ref:`lem-skeleton-inverse-moments` also justify the corresponding
limit of expectations for large budgets. At small budgets, almost-sure
full rank by itself gives no integrability bound.

.. prf:proposition:: Sharp interior count for a quadratic curve
   :label: prop-finite-design-quadratic-tail

   Fit the endpoints with fixed positive row counts and the middle
   control of a quadratic Bézier curve with :math:`k\geq 1` independent
   uniform interior coordinates on :math:`(0,1)`. Use uniform evaluation
   and positive total noise variance. The conditional risk is finite
   almost surely and its design average is finite exactly when
   :math:`k\geq 3`.

.. prf:proof::

   Let :math:`a_i=2t_i(1-t_i)`, :math:`S=\sum_{i=1}^k a_i^2`, and write
   :math:`b_0(t)=(1-t)^2`, :math:`b_2(t)=t^2` for the end bases. The
   middle-control innovation contributes :math:`(2/15)S^{-1}` to the
   normalized risk, because :math:`\int_0^1[2t(1-t)]^2\,dt=2/15`.
   Every other innovation contributes a nonnegative term.
   On a neighborhood of the origin in the positive orthant,
   :math:`S\leq 4\sum_i t_i^2`. The integral of the reciprocal of this
   upper bound includes a constant times
   :math:`\int_0^\delta r^{k-3}\,dr`, which diverges for :math:`k\leq2`.

   For finiteness, :math:`a_i\geq\min(t_i,1-t_i)`. Fold the cube in each
   coordinate at :math:`1/2` and bound the integral of :math:`S^{-1}` by
   the integral of :math:`\lVert t\rVert^{-2}` on that smaller cube,
   multiplied by :math:`2^k`. This is finite for :math:`k\geq3`. By
   Cauchy--Schwarz each squared endpoint transfer
   :math:`(\sum_i a_i b_j(t_i)/S)^2` is at most :math:`k/S`.
   Thus the endpoint terms are bounded by a constant times
   :math:`1+S^{-1}`.

When all interior rows are fixed at :math:`1/2`, the endpoint error
shapes are :math:`b_j(t)-t(1-t)`, for :math:`j=0,2`. They each have
squared integral :math:`2/15`. The normalized risk is
:math:`(2/15)(1/n_0+4/n_1+1/n_2)` for positive left, middle and right
counts. At total budget 12, :math:`(3,6,3)` attains the minimum
:math:`8/45`. The continuous lower bound follows from
Cauchy--Schwarz and equality requires counts proportional to
:math:`(1,2,1)`.

Risk tails with one proper control
----------------------------------

.. prf:theorem:: Uniform design tails on a face with one proper control
   :label: thm-finite-design-one-proper-control-tail

   Let a face be a product of one or more positive-dimensional simplices.
   Factor :math:`j` has :math:`k_j\geq2` vertices and degree :math:`k_j`,
   so there is one proper control. Put :math:`r=\sum_j(k_j-1)`.
   Use :math:`n\geq1` independent uniform interior observations and
   uniform evaluation. Keep the boundary controls at their exact values
   and assume correct specification with independent mean-zero errors
   of common positive total variance conditional on the design.
   Let :math:`R` be the conditional risk divided by that variance,
   and put

   .. math::

      \gamma=\prod_j
      \frac{(k_j!)^2 (k_j-1)!\,2^{k_j}}{(3k_j-1)!}.

   Then, as :math:`x\to\infty`,

   .. math::
      :label: finite-design-one-proper-control-tail

      \Pr(R>x)\sim
      \gamma^{n/2}\frac{\Gamma(3/2)^n}{\Gamma(1+n/2)}
      \left(\frac{1}{2^{r-1}(r-1)!}\right)^{n}
      x^{-n/2}(\log x)^{n(r-1)}.

   In particular, :math:`\mathbb E[R^q]<\infty` exactly when
   :math:`n>2q` for :math:`q>0`.

.. prf:proof::

   The one proper basis function is
   :math:`b(t)=\prod_j(k_j!\prod_{\ell=1}^{k_j}t_{j\ell})`.
   Uniform simplex moments give :math:`\int b^2=\gamma`.
   The proper least-squares variance gives :math:`R=\gamma/\sum_i b(t_i)^2`.

   To find the small-value distribution of :math:`b`, partition the
   product domain according to which coordinate is largest in each
   factor, and omit those coordinates from the simplex charts.
   The remaining :math:`r` coordinates lie in :math:`[0,1]^r`
   with constant joint density :math:`\prod_j(k_j-1)!` in each
   chart. The omitted coordinates are bounded below by :math:`1/k_j`.
   For small fixed :math:`\delta>0`, the cube :math:`[0,\delta]^r`
   lies in every such chart. On it the product of omitted coordinates
   lies between :math:`1-r\delta` and :math:`1`.

   For independent uniform unit-interval variables, the distribution
   function of the product of :math:`r` variables at :math:`u\leq1`
   is :math:`u\sum_{h=0}^{r-1}(\log(1/u))^h/h!`, by integrating
   the sum of :math:`r` independent exponential variables. Rescaling
   gives volume asymptotic :math:`u(\log(1/u))^{r-1}/(r-1)!`
   for the product at most :math:`u` inside any fixed cube
   :math:`[0,\delta]^r`. In the rest of a chart some independent
   coordinate exceeds :math:`\delta`. Since the omitted coordinates
   are bounded below, the other :math:`r-1` independent coordinates
   then have product at most a constant times :math:`u`. For
   :math:`r\geq2` this part has volume
   :math:`O(u(\log(1/u))^{r-2})`, and for :math:`r=1` it is empty
   at sufficiently small :math:`u`.

   There are :math:`\prod_j k_j` charts. Their number times the
   constant density equals :math:`\prod_j k_j!`, the multiplier in
   :math:`b`. Comparing on the small cubes and then sending
   :math:`\delta\downarrow0` yields

   .. math::

      \Pr(b(t)\leq u)\sim \frac{u(\log(1/u))^{r-1}}{(r-1)!}.

   Write :math:`Y=b(t)^2`. Its distribution function at :math:`v`
   is asymptotic to :math:`v^{1/2}(\log(1/v))^{r-1}/[2^{r-1}(r-1)!]`.
   Given all :math:`n` copies satisfy :math:`Y_i\leq v`, the scaled
   copies :math:`Y_i/v` are independent and converge in distribution
   to independent variables on :math:`[0,1]` with distribution
   function :math:`y^{1/2}`. The event that their sum is at most one
   has a boundary of probability zero in this limit. Its limiting
   probability is the Dirichlet integral
   :math:`\Gamma(3/2)^n/\Gamma(1+n/2)`. Multiplying by
   :math:`\Pr(Y\leq v)^n` and setting :math:`v=\gamma/x` proves
   the tail formula. Tail integration gives the moment criterion,
   including divergence at :math:`n=2q`.

For a cubic triangle, :math:`\gamma=1/70` and :math:`r=2`.
With two interior rows the tail is
:math:`\Pr(R>x)\sim(\pi/1120)x^{-1}(\log x)^2`.
The conclusion also describes the conditional contribution of the
proper innovation alone when the boundary controls are estimated.

Inverse moments for uniform interval designs
--------------------------------------------

.. prf:theorem:: Sharp risk moment thresholds on an interval
   :label: thm-finite-design-interval-moments

   Fix a Bézier curve of degree :math:`D\geq2` with known observation
   coordinates. Fit each endpoint from a fixed positive number of rows
   and the :math:`p=D-1` proper controls from :math:`n` independent uniform
   interior rows on :math:`(0,1)`. Assume correct specification and
   independent observation errors conditional on the design, with mean
   zero and common positive total variance. Evaluate uniformly. The
   proper design has full column rank almost surely exactly when
   :math:`n\geq p`. In that range, for any real :math:`q>0` the conditional
   risk :math:`R` satisfies

   .. math::
      :label: finite-design-interval-moments

      \mathbb E[R^q]<\infty \quad\Longleftrightarrow\quad n>2qp.

   Thus the mean is finite starting at :math:`2D-1` interior rows and the
   second moment starting at :math:`4D-3`.

.. prf:proof::

   The proper polynomial space consists of :math:`t(1-t)h(t)` with
   :math:`\deg h\leq p-1`. Distinct interior rows identify this space
   exactly when there are at least :math:`p` of them. Write :math:`A`
   for the proper design and :math:`G` for its uniform evaluation Gram.
   After dividing by the common total noise variance, the proper
   innovation contributes :math:`\operatorname{tr}(G(A^\top A)^{-1})`.
   Since :math:`G` is fixed positive definite, this is bounded below by
   a positive constant times :math:`\|A^+\|^2`, where :math:`\|\cdot\|`
   denotes the operator norm. The total risk is bounded above by a
   constant times :math:`1+\|A^+\|^2`. Indeed, the two endpoint
   innovations have bounded observation design columns and their
   effects on the proper controls are obtained by multiplication
   by :math:`A^+`. The constants may depend on the fixed degree,
   row counts, and noise variance.

   For necessity, use the proper polynomial :math:`t^p(1-t)` as
   a test coefficient direction in the Rayleigh quotient for
   :math:`A^\top A`. Its observed squared norm is at most
   :math:`n\,t_{(n)}^{2p}`, where :math:`t_{(n)}` is the largest
   observation. Therefore the risk is at least a positive constant
   times :math:`t_{(n)}^{-2p}`. The largest observation has density
   :math:`n t^{n-1}`, giving divergence at and below :math:`n=2qp`.

   For sufficiency let :math:`\beta=2q` and sort the observations between
   the fixed endpoints 0 and 1. Consider each possible strict order
   of the :math:`n+1` spacings between consecutive positions. In one
   such region let :math:`x_1<\cdots<x_{n+1}` be the spacings in
   increasing size. The largest is at least :math:`1/(n+1)`.
   Select :math:`p` observations, to be specified below. The inverse of
   their square proper design maps each observation impulse at
   :math:`t_i` to the polynomial

   .. math::

      \ell_i(t)=\frac{t(1-t)}{t_i(1-t_i)}
        \prod_{\substack{j\ne i\\ j\ \mathrm{selected}}}
        \frac{t-t_j}{t_i-t_j}.

   Its numerator has bounded coefficients on the unit interval. Thus
   :math:`\|A^+\|^{2q}` is bounded above by a constant times the sum of the
   absolute denominators to the power :math:`-\beta`. Here we used that
   adding rows to the square design can only increase its Gram matrix.
   Bound each distance in the denominator below by the largest spacing
   on the path between its endpoints. This bounds each term by a
   monomial in :math:`x_1,\ldots,x_n` with nonpositive powers. The
   density of the sorted sample in spacing coordinates is constant.
   Such a monomial is integrable on :math:`0<x_1<\cdots<x_n<1` if the
   sum of the absolute exponents of its first :math:`s` variables is
   strictly below :math:`s` for every :math:`1\leq s\leq n`. This follows
   by nested integration. Eliminating the largest spacing restricts the
   domain to a subset of that ordered region.

   To count those exponents, join neighboring positions across the
   :math:`s` smallest spacings. In the connected component of
   :math:`t_i`, let :math:`k` be its selected count and :math:`b` its
   number of fixed endpoints. Since the largest spacing is omitted,
   :math:`b\leq1`. The exponent sum is
   :math:`\beta(k-1+b)`. If :math:`\beta<1`, any selection works, as
   :math:`k-1+b` is at most the number of joined spacings. Otherwise,
   impose the component cap
   :math:`k\leq\lceil s/\beta\rceil-b`.
   For a component with a selected observation, the cap gives the
   required strict inequality.

   It remains to show that this cap permits :math:`p` observations
   when :math:`\beta\geq1` and :math:`n>\beta p`. The components form a
   nested or disjoint family as joins are added. Keep each component's
   cap at its first appearance, which is its most restrictive cap.
   A singleton never restricts selection. For a nonsingleton component
   with :math:`g` joined spacings first appearing at step :math:`s`,
   its observation count is :math:`g+1-b` and its cap alone discards
   at most :math:`\max(0,g+1-\lceil s/\beta\rceil)` observations.
   In a component tree, the number discarded is the larger of the
   loss imposed by its own cap and the sum of the losses in its
   immediate subcomponents. This follows by first choosing as many as
   possible in the disjoint subcomponents and then trimming to the
   parent cap. Hence the total loss is the sum of cap deficits over
   some pairwise disjoint components with positive deficits.

   Order those components by appearance. Let :math:`G_j` be the
   cumulative number of their spacings through component :math:`j`.
   Its appearance time is at least :math:`G_j` because all of those
   spacings have joined by then. The cumulative deficit is at most
   :math:`G_j+1-\lceil G_j/\beta\rceil` by induction. For the first
   component this is its individual bound. At the next step add at
   most :math:`g_j+1-\lceil G_j/\beta\rceil` to the preceding bound
   and use :math:`\lceil G_{j-1}/\beta\rceil\geq1`.
   Since :math:`G_j\leq n` and :math:`\beta\geq1`,
   :math:`G_j+1-\lceil G_j/\beta\rceil\leq n+1-\lceil n/\beta\rceil`.
   Thus at least :math:`\lceil n/\beta\rceil-1\geq p` observations
   can be selected. Integrating over the finitely many spacing
   orders proves the upper moment bound.

For instance, a cubic interval uses two proper controls. Two interior
rows yield a nonsingular fit almost surely, but five are needed for a
finite mean conditional risk and nine for a finite second moment.


Beta sampling on an interval
----------------------------

.. prf:theorem:: Risk moments under Beta interval sampling
   :label: thm-finite-design-beta-interval-moments

   In :prf:ref:`thm-finite-design-interval-moments`, replace the uniform
   interior sampling distribution by one with density comparable to
   :math:`t^{a_L-1}(1-t)^{a_R-1}` on :math:`(0,1)`, with
   :math:`a_L,a_R\geq1`. Here comparability means that the density
   lies between two positive constant multiples of this function.
   Write :math:`a=\min(a_L,a_R)` and let :math:`q>0`. For
   :math:`n\geq p`, the conditional risk moment
   :math:`\mathbb E[R^q]` is finite exactly when

   .. math::

      na>2qp,\qquad n-1>2q(p-1)\quad\text{if }p\geq2.

   This includes :math:`\operatorname{Beta}(a_L,a_R)` sampling.
   The evaluation measure remains uniform.

.. prf:proof::

   The comparisons with the inverse proper Gram from
   :prf:ref:`thm-finite-design-interval-moments` hold for each design.
   When all rows are within distance :math:`r` of the endpoint
   with exponent :math:`a`, the probability is comparable to
   :math:`r^{na}`. A proper polynomial with a zero of order :math:`p`
   there gives risk at least a positive multiple of :math:`r^{-2p}`.
   For :math:`p\geq2`, consider the event that the first row lies in
   :math:`[1/3,2/3]` and all others are within :math:`r` of it, of
   probability at least a positive multiple of :math:`r^{n-1}`.
   The polynomial :math:`t(1-t)(t-t_1)^{p-1}` has squared observation
   norm at most a constant times :math:`r^{2(p-1)}` and evaluation norm
   bounded away from zero uniformly in :math:`t_1\in[1/3,2/3]`.
   Integrating these tail lower bounds gives both strict inequalities.

   For :math:`p=1` the proper Gram is proportional to the sum of
   :math:`[t_i(1-t_i)]^2`, comparable to its largest term.
   For one row :math:`\Pr(t_i(1-t_i)\leq r)` is comparable to
   :math:`r^a` as :math:`r\downarrow0`. Independence gives exponent
   :math:`na` for the maximum of the :math:`t_i(1-t_i)`, proving
   sufficiency in this case.

   Suppose :math:`p\geq2` and let :math:`\beta=2q`. If :math:`\beta<1`,
   the density is bounded and the uniform result gives sufficiency.
   For :math:`\beta\geq1`, repeat the spacing decomposition of the
   uniform proof. The density is comparable to a monomial in the
   ordered spacings, since every distance to an endpoint is between
   its largest intervening spacing and :math:`n+1` times that spacing.
   Write :math:`m_L(s),m_R(s)` for the observation counts in the two
   endpoint components after joining across the :math:`s` smallest
   spacings. The strict upper bound for the sum of interpolation
   denominator exponents on these spacings becomes

   .. math::

      h_s=s+(a_L-1)m_L(s)+(a_R-1)m_R(s).

   A component with :math:`b` endpoints may be capped at
   :math:`\lceil h_s/\beta\rceil-b` selected observations. Its first
   cap is strongest since :math:`h_s` is nondecreasing. As in the
   uniform proof, the total loss is attained by an antichain of
   disjoint components with positive cap deficits. Order these by
   first appearance. Give a component with :math:`g` spacings weight
   :math:`g` if interior, and :math:`a_Lg` or :math:`a_Rg` if at
   the corresponding endpoint. Let :math:`G_j,W_j` be the cumulative
   spacings and weights. At appearance step :math:`s` for component
   :math:`j`, all :math:`G_j` spacings have joined, and the earlier
   endpoint components' observations count toward the endpoint
   bonuses. Thus :math:`h_s\geq W_j`. The individual deficit is at
   most :math:`g_j+1-\lceil W_j/\beta\rceil`. Adding these bounds
   inductively, using :math:`\lceil W_{j-1}/\beta\rceil\geq1` for
   :math:`j>1`, bounds the total loss by
   :math:`G+1-\lceil W/\beta\rceil` for the final totals :math:`G,W`.

   If there is an interior component in the antichain, then
   :math:`G\leq n-1` because this component uses one more observation
   than spacings. Also :math:`W\geq G`. The number selectable is
   at least :math:`n-G-1+\lceil G/\beta\rceil`, smallest at
   :math:`G=n-1`, where it is :math:`\lceil(n-1)/\beta\rceil\geq p`.
   If there are only endpoint components, then :math:`G\leq n`
   and :math:`W\geq aG`. For :math:`a\leq\beta`, the lower bound
   :math:`n-G-1+\lceil aG/\beta\rceil` is smallest at :math:`G=n`,
   where :math:`na>\beta p` ensures at least :math:`p`. For
   :math:`a>\beta`, it is at least :math:`n-1\geq p` by
   the interior-clustering condition. An empty antichain discards
   no observations. Each spacing region therefore admits a
   selection satisfying all the strict integrability inequalities.

For example, :math:`\operatorname{Beta}(2,2)` sampling on a cubic interval
needs four interior rows for a finite mean conditional risk and six for
a finite second moment. The uniform counts are five and nine.

.. _integer-allocation-and-interior-interpolation:

Unrestricted population-risk allocation
---------------------------------------

.. prf:theorem:: Minimum-count allocation for the population objective
   :label: thm-finite-design-integer-allocation

   Let :math:`p_s\geq1` be the proper-control counts, :math:`c_s\geq0` the
   population coefficients, and :math:`N\geq\sum_s p_s` an integer. Among
   integer allocations with :math:`n_s\geq p_s` and :math:`\sum_s n_s=N`,
   the population objective :math:`\sum_s c_s/n_s` is minimized by starting
   at :math:`n_s=p_s` and repeatedly assigning an extra row to a face with
   largest marginal decrease :math:`c_s/[n_s(n_s+1)]`.

.. prf:proof::

   For each face, the decrease after successive additions is a
   nonincreasing sequence. A feasible allocation takes a prefix of that
   sequence from each face. Once the first unused term on each face is
   known, every other remaining term on that face is at most its first
   unused term. Selecting the largest such first term at each step
   therefore takes the globally largest remaining decrease while
   respecting the prefix constraint. Summing the chosen decreases
   proves optimality, including ties and zero coefficients.

.. prf:proposition:: The fewest counts at the unrestricted optimum
   :label: prop-finite-design-marginal-tie-counts

   Suppose at least one coefficient is positive and the feasible
   budget exceeds the sum of the floors. Let :math:`\eta>0` be
   the smallest selected gain in an unrestricted optimal allocation.
   Let :math:`L` be the number of gains equal to :math:`\eta`
   that must be selected. Among all optimal allocations, one using
   the fewest distinct counts can be found in
   :math:`O(d\log(d+1)+U(L+1))` arithmetic operations and
   :math:`O(d+U(L+1))` storage once the unrestricted optimum is
   given. Here :math:`U` is the number of distinct counts after
   selecting the gains strictly above :math:`\eta`.

.. prf:proof::

   Every optimum selects all gains strictly above :math:`\eta`,
   exactly :math:`L` gains equal to it, and none below it.
   The positive marginal sequences strictly decrease, so each
   face contributes at most one gain equal to :math:`\eta`;
   the zero-coefficient faces contribute none. Remove every tied
   gain from the supplied optimum. This gives the counts after
   the strict gains on each face and identifies ties by the next
   marginal gain.

   Group these counts by value. At value :math:`v`, write
   :math:`a_v` for the number of faces and :math:`t_v` for
   the number eligible for a tied gain. Raising :math:`x_v`
   faces, where :math:`0\leq x_v\leq t_v`, places them at
   count :math:`v+1`. It leaves count :math:`v` occupied
   whenever :math:`x_v<a_v` or a preceding class at
   :math:`v-1` supplied raised faces. These are all possible
   ways to occupy :math:`v`.

   Process the classes in increasing order. Keep the total ties
   selected so far and a flag indicating whether faces in the
   preceding class were raised. If the next class is more than
   one away, a set flag contributes one distinct count in the gap;
   otherwise it contributes to occupancy at the new class. The
   choice :math:`x_v=0` clears the outgoing flag and occupies
   :math:`v`. Choices
   :math:`1\leq x_v\leq\min(t_v,a_v-1)` set the flag and
   also occupy :math:`v`. If :math:`t_v=a_v`, the last
   choice :math:`x_v=a_v` sets the flag and occupies
   :math:`v` only if raised faces from the preceding class
   reached it. After the last class, add one if the final flag
   is set. The minimum with a total of :math:`L` selected
   ties therefore gives the required number of counts.

   In each of the three choice ranges, the added cost and outgoing
   flag are constant. For a fixed outgoing total, the allowed
   preceding totals form a sliding interval. A deque maintains its
   minimum in linear work across all totals. There are two incoming
   flags and at most three ranges, so each class takes
   :math:`O(L+1)` work. Storing the minimizing transitions
   recovers the tie counts and hence the chosen faces.

For floors :math:`(4,1,2)`, coefficients :math:`(20,2,6)`
and budget 8, all three first gains are one. Raising the first
face gives :math:`(5,1,2)`, with three distinct counts. Raising
the second gives :math:`(4,2,2)`, achieving the same risk with
two counts. The research function
``tools.risk_research.marginal_ties.minimum_distinct_marginal_optimum``
implements the dynamic program.

.. prf:corollary:: A positive risk gap when the count limit excludes every optimum
   :label: cor-finite-design-marginal-tie-gap

   Under :prf:ref:`prop-finite-design-marginal-tie-counts`,
   write :math:`K_0` for the fewest counts at the unrestricted
   optimum. Let :math:`\delta` be the smaller distance from the
   cutoff :math:`\eta` to the nearest different gain on either
   side, omitting the upper side when no gain lies above the
   cutoff. For a limit :math:`K<K_0`, every feasible allocation
   using at most :math:`K` distinct counts has excess risk at least

   .. math::

      \delta\left\lceil\frac{K_0-K}{2}\right\rceil.

.. prf:proof::

   Fix an allocation satisfying the limit and let :math:`T`
   be its selected gains. Choose an unrestricted optimum
   :math:`S` that selects as many of the cutoff ties in
   :math:`T` as possible. If :math:`T` selects at most
   :math:`L` ties, select all of them in :math:`S`; otherwise
   select any :math:`L` from :math:`T`. This is feasible
   since the strict prefixes in :math:`S` precede every tie.

   The two gain sets have equal size. Pair each gain in
   :math:`S\setminus T` with a gain in
   :math:`T\setminus S`. The former is at or above the cutoff
   and the latter at or below it. The construction prevents
   both sets from containing cutoff ties, so each pair differs
   by at least :math:`\delta`. On each face the two selections
   are prefixes, making the number of pairs half the sum of
   absolute count differences. This is also the number of
   individual row transfers needed to convert the allocation
   to :math:`S`. Each transfer changes two face counts and
   can increase the number of distinct counts by at most two.
   At least :math:`\lceil(K_0-K)/2\rceil` pairs are therefore
   needed.

For coefficients :math:`(1,3,6)`, unit floors and budget 6,
the unrestricted optimum is :math:`(1,2,3)`. The cutoff is
one, with the closest different gains :math:`1/2` and
:math:`3/2`. A two-count allocation must therefore cost at
least :math:`1/2` more. Counts :math:`(2,2,2)` attain this
bound.

.. prf:proposition:: Batched exact marginal allocation without a count limit
   :label: prop-finite-design-batched-marginals

   With positive integer floors, nonnegative rational coefficients
   and a feasible integer total :math:`N`, the unrestricted
   allocation can select the optimal marginal gains in
   :math:`O(d\log(N+1)+d\log(d+1))` arithmetic operations
   and :math:`O(d)` integer words of storage, counting integer
   square roots, exact integer division and comparisons as
   unit operations. There are :math:`O(d\log(N+1))` integer
   square-root calls. The number of comparisons is
   independent of the ratio of nonzero coefficients. An order
   for breaking ties among faces can be preserved.

.. prf:proof::

   Write :math:`B=N-\sum_i p_i` and
   :math:`\Delta_i(n)=c_i/[n(n+1)]` for the gain from adding
   a row at count :math:`n\geq p_i`. There is nothing to allocate
   for :math:`B=0`; if every coefficient is zero, give the
   discretionary rows to the first face in the tie order.
   Otherwise let :math:`c_*=\max_i c_i>0` and consider only
   indices :math:`n<N`, which suffice to realize any allocation.
   Normalize every gain by multiplying by
   :math:`N(N+1)^2/c_*`. Denote the normalized gain by
   :math:`a_i/[n(n+1)]`.

   The first :math:`B` gains for a face with coefficient
   :math:`c_*` are strictly above :math:`N+1`, because
   they have :math:`n\leq N-1`. The cutoff :math:`N+1`
   therefore leaves at least :math:`B` gains above it.
   The cutoff :math:`N(N+1)^2/2` leaves none. At any positive
   integer cutoff :math:`t`, the condition for a gain to
   be strictly above the cutoff is

   .. math::

      n(n+1)\leq\lceil a_i/t\rceil-1.

   Counting such gains for a face takes one integer square root,
   clipping to the allowed indices. For a zero coefficient
   there are no gains above a positive cutoff.

   Binary search for adjacent integer cutoffs with at least
   :math:`B` gains above the lower cutoff and at most
   :math:`B` above the higher cutoff. If a cutoff has exactly
   :math:`B` gains, they already give the answer. Any pair
   of consecutive gains on a face above :math:`N+1` differs
   by more than one, since the gap from a normalized
   gain :math:`D` at index :math:`n` to the next is
   :math:`2D/(n+2)`. Thus the ranks of adjacent cutoffs
   differ by at most :math:`d`. Select every gain above the
   higher cutoff. At most :math:`d` more gains are needed,
   found by a heap containing the next remaining gain on each
   face. Comparisons in that heap can use the prescribed
   index order at equal gains. No selected gain can be tied
   with an unselected one across the cutoff, which was strict.

   The cutoff range is of order :math:`N^3`, hence the
   binary search needs :math:`O(\log(N+1))` rounds with one
   rank calculation per face per round. The heap finishes in
   :math:`O(d\log(d+1))`. Each face's selected gains form
   an initial segment of its gains, giving a feasible count
   allocation and attaining the sum of the largest :math:`B`
   gains.

The research function
``tools.risk_research.finite_marginals.minimum_marginal_allocation``
implements the integer cutoff search.

.. prf:corollary:: A finite work reserve for batched row reconstruction
   :label: cor-finite-design-batched-reconstruction-work

   Use the cutoff search of
   :prf:ref:`prop-finite-design-batched-marginals` with the hybrid
   dispatch below. Let :math:`B` be the number of rows beyond the
   initial floors on :math:`d` faces and :math:`b` the bit length
   of the total :math:`N`.
   Charge :math:`d` units to initialize, one unit per face visited
   in each cutoff scan, and one per final heap step. Use the direct
   heap for :math:`B\leq db` and the batched scan above that threshold.
   The charge is at most :math:`d+3\min(B,db)`.

   Now let block :math:`j` contain :math:`d_j` faces and let
   :math:`p_j` be the sum of its initial floors. Suppose each final
   block total is at least its hard lower bound :math:`H_j\geq p_j`
   and at most :math:`s` additional rows are available beyond all
   hard lower bounds combined. Put :math:`b_j` equal to the bit
   length of :math:`H_j+s`. A reserve that can be computed before
   choosing any block totals is

   .. math::

      \sum_j d_j + 3\min\!\left(
          \sum_j(H_j-p_j)+s,\ \sum_j d_j b_j\right).

.. prf:proof::

   The direct heap uses :math:`B` steps after initialization.
   In the batched branch, :math:`N<2^b` and :math:`N+1\leq2^b`.
   The integer cutoff interval therefore has width less than
   :math:`N(N+1)^2/2<2^{3b-1}`. Halving it to adjacent integer
   cutoffs needs at most :math:`3b-1` scans. Each scan visits
   :math:`d` faces, and the strict-cutoff argument of the proposition
   bounds the final heap by :math:`d` further steps. Thus the charge
   after initialization is at most :math:`3db`, which is less than
   :math:`3B` in this branch. When all coefficients are zero, the
   batched branch assigns the remainder without a cutoff search
   or further heap steps.

   Every admissible total on block :math:`j` is at most
   :math:`H_j+s`, and its additional rows are its total minus
   :math:`p_j`. The sum of the additional rows is at most
   :math:`\sum_j(H_j-p_j)+s`. Summing the two single-block
   bounds gives two independent upper bounds, so their minimum
   is also a valid reserve.

The proportional sampler uses the hybrid crossover :math:`B=db`.
The research helper above starts cutoff scans at :math:`B>d`.
Its single-block charge under the same scan meter is bounded by
:math:`d+3db`.

.. prf:proposition:: The least unrestricted budget for a target risk
   :label: prop-finite-design-target-risk-budget

   Let :math:`p_i\geq1` be integer floors and :math:`c_i\geq0`
   be coefficients. For a target :math:`\tau>0`, let
   :math:`B_{\rm real}` be the least total over real counts above
   the floors with risk at most :math:`\tau`.
   If the floors alone do not attain the target, the least integer
   budget lies between :math:`\lceil B_{\rm real}\rceil` and
   :math:`\lceil B_{\rm real}\rceil+a-1`, inclusive, where
   :math:`a` is the number of counts strictly above their floors
   at a continuous optimum. Exact finite allocation can locate the
   minimum by binary search in that interval.

.. prf:proof::

   Suppose the target is below the risk at the floors. Choose
   :math:`t>0` so the real counts
   :math:`x_i=\max(p_i,t\sqrt{c_i})` attain risk
   :math:`\tau`. Such a :math:`t` exists because the risk
   varies continuously from that at the floors to zero.
   Put :math:`\lambda=1/t^2`. The convex tangent
   inequality for :math:`c_i/y_i` gives for any
   :math:`y_i\geq p_i`

   .. math::

      \sum_i\frac{c_i}{y_i}
      \geq \tau-\sum_i\frac{c_i}{x_i^2}(y_i-x_i)
      \geq \tau-\lambda\sum_i(y_i-x_i).

   For counts above the floor, :math:`c_i/x_i^2=\lambda`.
   At the floor it is at most :math:`\lambda` and
   :math:`y_i-x_i\geq0`. Thus attaining the target requires
   :math:`\sum_i y_i\geq\sum_i x_i=B_{\rm real}`.
   Rounding every :math:`x_i` upward preserves the target and
   adds strictly fewer than :math:`a` rows. The integer
   budget bound follows. Optimal risk decreases with budget
   because extra rows can always be added. Hence a binary
   search needs at most :math:`O(\log(a+1))` evaluations of
   the optimal integer allocation.

   The continuous solution can be computed by sorting the
   positive coefficients by :math:`p_i/\sqrt{c_i}`.
   These are the breakpoints at which a face can leave its floor.
   With active set :math:`A`, put :math:`Z_A=\sum_{i\in A}\sqrt{c_i}`
   and :math:`D=\tau-\sum_{i\notin A}c_i/p_i`.
   If :math:`D>0`, the candidate scale is :math:`t=Z_A/D`.
   At a breakpoint :math:`b`, the risk at scale :math:`b`
   is the inactive baseline plus :math:`Z_{<b}/b`, where the
   preceding breakpoints supply the root sum. Ties at the
   breakpoint can be included in the preceding sum because
   their count is exactly the floor. The risk is nonincreasing
   at successive breakpoints. A face is active exactly when
   the risk at its breakpoint exceeds the target. The first
   inactive face can therefore be found with a binary search
   on the sorted breakpoints. Each comparison uses a prefix
   rational sum and one radical comparison. Equal radicands
   in the root sum can be collected by multiplicity.

   The exact real total is
   :math:`\sum_{i\notin A}p_i+Z_A^2/D`. Its integer
   ceiling can be computed by comparing :math:`Z_A`
   with :math:`\sqrt{mD}` at integer candidates
   :math:`m`. The research function
   ``tools.risk_research.target_risk_budget.minimum_target_risk_budget``
   does these comparisons with rational enclosures, then
   evaluates the integer objective by batched marginal allocation.
   If a comparison exhausts its precision, assigning every face
   at least :math:`\lceil\sum_i c_i/\tau\rceil` rows gives
   a certified upper budget for a longer integer search.

The same inverse calculation applies to the exact repeat risk
on the fixed interpolation lattice, using unit floors on its nodes.
For a quadratic segment the integrated cardinal squares at
:math:`0,1/2,1` are :math:`(2,8,2)/15`. At budget four the
least risk is :math:`8/15`; at five it is :math:`4/9`.
Thus five rows are necessary and sufficient for a conditional
normalized risk target of :math:`1/2` on that lattice.

Pooling continuous sampling shares
----------------------------------

The lower bound :math:`n_s\geq p_s` is necessary for proper-block rank.
The following continuous comparison describes what happens if a
bound on the number of distinct sampling shares is imposed as well.
A sample budget of :math:`N` induces the lower share
:math:`\ell_s=p_s/N`. The continuous comparison bounds the integer
population objective, which is :math:`N^{-1}\sum_s c_s/q_s` at
:math:`q_s=n_s/N`.

.. prf:proposition:: Pooling with minimum per-face shares
   :label: prop-finite-design-pooling-floor

   Let each face :math:`s` have :math:`c_s>0` and a required
   sampling share :math:`\ell_s>0`, with :math:`\sum_s\ell_s\leq1`.
   Minimize :math:`\sum_s c_s/q_s` subject to
   :math:`\sum_s q_s=1`, :math:`q_s\geq\ell_s` and at most
   :math:`K` distinct shares. Assume this set is nonempty.
   If the floors are nondecreasing in an ordering of the faces
   by nondecreasing :math:`c_s`, there is an optimum whose equal
   shares form intervals in that ordering.

   For a fixed partition, let :math:`m_G=|G|`,
   :math:`\overline c_G=m_G^{-1}\sum_{s\in G}c_s` and
   :math:`\ell_G=\max_{s\in G}\ell_s`. Its optimal per-face shares,
   whenever :math:`\sum_Gm_G\ell_G\leq1`, are

   .. math::

      q_G=\max\!\left\{\ell_G,\sqrt{\overline c_G/\lambda}\right\},
      \qquad \sum_Gm_Gq_G=1,

   for some :math:`\lambda>0`.

.. prf:proof::

   The constraint on the number of shares is a finite union of
   closed conditions from the possible partitions. Positive
   floors and the total share make the feasible set compact, so
   an optimum exists. Order the faces as in the statement. If
   two successive faces :math:`s,t` have :math:`q_s>q_t`, then
   :math:`q_t\geq\ell_t\geq\ell_s` and the shares can be swapped.
   The risk before the swap minus the risk after is
   :math:`(c_t-c_s)(1/q_t-1/q_s)\geq0`. The swap preserves the
   total and the number of distinct shares. Sorting by successive
   swaps therefore yields an optimum with ordered shares. The
   swaps also preserve integer counts at a fixed budget.

   For the fixed partition, minimize each term
   :math:`m_G(\overline c_G/q_G+\lambda q_G)` over
   :math:`q_G\geq\ell_G`. Differentiation gives the stated
   maximum of the floor and the unconstrained stationary point.
   The sum of shares, with multiplicities, varies continuously
   from infinity down to :math:`\sum_G m_G\ell_G` as
   :math:`\lambda` increases, reaching that value at finite
   :math:`\lambda` since all floors are positive. At a multiplier
   with sum one the added linear term is constant across feasible
   allocations, proving optimality.

.. prf:corollary:: Monge costs with ordered minimum shares
   :label: cor-finite-design-pooling-floor-monge

   Under the ordering assumption of
   :prf:ref:`prop-finite-design-pooling-floor`, fix
   :math:`\lambda>0` and give every interval :math:`I` the cost

   .. math::

      W_\lambda(I)=\min_{q\geq\max_{i\in I}\ell_i}
                     \sum_{i\in I}(c_i/q+\lambda q).

   For consecutive nonempty intervals :math:`A,B,C`,

   .. math::

      W_\lambda(AB)+W_\lambda(BC)
      \leq W_\lambda(ABC)+W_\lambda(B).

   The minimum sum of interval costs with at most :math:`K`
   intervals, minus :math:`\lambda`, is a lower bound on the
   optimal continuous risk with at most :math:`K` shares and
   total share one. The bound is attained if a minimizing
   partition has interval minimizers whose shares sum to one,
   counting each face.

.. prf:proof::

   Let :math:`u` and :math:`v` minimize the costs of :math:`B`
   and :math:`ABC`, respectively. Write :math:`f_i(q)=c_i/q+\lambda q`.
   For :math:`u\leq v`, use :math:`u` on :math:`AB` and
   :math:`v` on :math:`BC`. Both choices are feasible by the
   floor ordering. Relative to the costs on the right, the
   only changes are :math:`f_i(u)-f_i(v)` on :math:`A`, equal
   to :math:`(1/u-1/v)(c_i-\lambda uv)`. These are nonpositive
   because :math:`\lambda uv\geq\lambda u^2\geq\overline c_B`.

   For :math:`u>v`, use :math:`v` on :math:`AB` and
   :math:`u` on :math:`BC`. Since :math:`v` is feasible on
   :math:`ABC`, the larger :math:`u` is feasible on :math:`BC`.
   The changes are now on :math:`C`, where :math:`c_i\geq\overline c_B`.
   The optimizer :math:`u` is above the floor of :math:`B`, since
   :math:`v` already satisfies that floor. Thus
   :math:`\lambda uv<\lambda u^2=\overline c_B`, so the changes
   are again nonpositive.

   A feasible optimum at total share one has an interval
   representative. Its cost plus :math:`\lambda` is at least
   the sum of the interval minima of that representative. Taking
   the minimum of these sums over interval partitions gives
   the lower bound. An attaining choice at total share one is
   feasible for the original objective.

.. prf:example:: A strict multiplier gap with ordered minimum shares
   :label: ex-finite-design-pooling-floor-gap

   Work in continuous row counts with total :math:`N=135/4`,
   so the multiplier lower bound subtracts :math:`\lambda N`.
   Take coefficients :math:`(1,49,289)` and ordered floors
   :math:`(1/2,22/3,33/2)`, with at most two counts.
   Both two-interval partitions are feasible, while one count
   is infeasible. The optimal risk is :math:`240/11`, and the
   best multiplier bound is :math:`2869/132`. Their difference
   is :math:`1/12`.

   At :math:`\lambda=1`, splitting after the first or second
   face gives, respectively, the minimizing counts
   :math:`(1,33/2,33/2)` and :math:`(22/3,22/3,17)`.
   Both have penalized objective :math:`1831/33`, and their
   total counts satisfy :math:`95/3<N<34`. Allowing a single
   interval cannot lower the penalized objective, because its
   count is also allowed on either two-interval partition.
   For a multiplier below one, the first set of counts gives
   a strictly lower bound than :math:`1831/33-N`. Above one,
   the second set does. Therefore the best bound occurs at one.

   At the fixed budget, the larger count in the first split
   is clipped at :math:`33/2`; the smaller count in the second
   split is clipped at :math:`22/3`. The resulting risks are
   :math:`240/11` and :math:`55323/2519`, respectively. Ordered
   floors ensure an interval optimum, so the smaller of the
   two is the global value. The same example uses integer
   floors :math:`(6,88,198)` and budget :math:`405` after
   multiplying the counts by twelve, with the optimization
   still over real counts.

Arbitrary floors can force a noninterval optimum. For traces
:math:`(1,2,100)` and floors :math:`(2/5,1/100,1/100)`, take
:math:`K=2`. One share for all faces is infeasible. If the
last two faces share a weight in an interval partition, their
common share is at most :math:`3/10` and their contribution
alone is at least :math:`340`. If the first two share a weight,
the last share is at most :math:`1/5` and contributes at least
:math:`500`. The noninterval shares :math:`(9/20,1/10,9/20)`
are feasible with risk :math:`2200/9<340`.

The same obstruction occurs on a single degree-five Bézier
edge with a mixed evaluation measure. Give the uniform edge
mass :math:`1/1000` and its endpoints masses :math:`1/20` and
:math:`949/1000`. By :prf:ref:`thm-skeleton-curves`, in increasing
trace order the coefficients are

.. math::

   \left(\frac1{250},\,\frac{1751}{35000},\,\frac{4152}{4375}\right).

The order is the edge, the first endpoint and the second
endpoint. At budget :math:`N=10` the floors are
:math:`(2/5,1/10,1/10)` because the edge has four proper controls.
Pooling the edge and the second endpoint with shares
:math:`(2/5,1/5,2/5)` gives objective :math:`18429/7000<3`,
while the two possible interval partitions have lower bounds
:math:`34967/10500>3` and :math:`4152/875>3`, respectively.
In the integer problem, the noninterval pair must take at
least four rows per face and leave a row for the remaining
endpoint. Thus the counts :math:`(4,2,4)` give the unique
integer optimum with at most two distinct values.

Fixed budgets with a count limit
--------------------------------

.. prf:proposition:: Exact search for two finite row counts
   :label: prop-finite-design-two-count-pooling

   Let :math:`d` faces have nonnegative coefficients :math:`c_s`
   and positive integer lower counts :math:`p_s`. At integer
   budget :math:`N`, a feasible allocation minimizing
   :math:`\sum_s c_s/n_s` with at most two distinct row counts
   can be found with :math:`O(d^2)` arithmetic operations and
   comparisons after sorting the floors. The search also
   detects infeasibility. The corresponding continuous
   problem with real row counts has the same bound.

.. prf:proof::

   Check the single-count allocation directly. For two counts,
   write :math:`x\leq y` for the smaller and larger values,
   and :math:`l` and :math:`h=d-l` for their positive face counts.
   The budget imposes :math:`y=(N-lx)/h`. Feasibility requires
   :math:`x\leq N/d`, :math:`y\geq \max_s p_s`, and at least
   :math:`l` floors no greater than :math:`x`. Among faces with
   :math:`p_s\leq x`, give the smaller count to the :math:`l`
   smallest coefficients. This minimizes the contribution
   proportional to :math:`1/x-1/y\geq0` and leaves all other
   faces feasible at :math:`y`.

   Between successive floor values, and from the largest floor
   onward, the eligible set is fixed.
   If the selected coefficient sum is :math:`A` and the
   remaining sum is :math:`B`, the objective on this interval is

   .. math::

      \frac{A}{x}+\frac{hB}{N-lx},\qquad
      x_* = \frac{N}{l+\sqrt{lhB/A}}.

   It decreases up to its stationary point :math:`x_*` and
   increases thereafter when both sums are positive. If
   :math:`A=0`, use the least feasible count. If only :math:`B=0`,
   use the largest. Clip the interval by the feasibility
   bounds above. Its upper endpoint may be included since
   the previously eligible faces are still eligible there.
   In the continuous case use the stationary point clipped
   to this interval. In the integer case, feasible values of
   :math:`x` satisfy :math:`lx\equiv N\pmod h`. There are none
   if :math:`\gcd(l,h)` does not divide :math:`N`. Otherwise
   there is one residue class modulo :math:`h/\gcd(l,h)`.
   Compare the nearest feasible elements of that progression
   on either side of :math:`x_*`, keeping the boundary element
   if the entire feasible progression lies on one side.

   Sweep the floors in increasing order and maintain the
   eligible faces sorted by coefficient. Inserting all faces
   into a list costs :math:`O(d^2)` operations. A prefix sum of
   coefficients gives :math:`A` for every possible :math:`l`
   at each floor threshold in linear work. Each pair of a
   threshold and a count :math:`l` then takes constant work in
   the real problem and a bounded number of arithmetic steps
   using a congruence in the integer problem. For the stated
   arithmetic bound, precompute the reduced moduli and their
   inverses for the :math:`d-1` values of :math:`l` in
   :math:`O(d\log d)` steps by the Euclidean algorithm. The
   operation count treats square roots and integer rounding
   as arithmetic operations. For rational coefficients the
   required rounding is exact with integer square roots.
   Rationalize :math:`x_*` to write it as
   :math:`(U\pm\sqrt{R})/V` with integers :math:`U,V`,
   :math:`V>0`, and rational :math:`R\geq0`, unless :math:`x_*`
   is already rational. To obtain its floor, replace
   :math:`\sqrt R` by its floor for addition and its ceiling for
   subtraction before dividing by :math:`V`.

The research function
``tools.risk_research.finite_two_counts.minimum_two_count_allocation``
implements the integer search with rational coefficients.

.. prf:proposition:: Assign faces to prescribed finite count levels
   :label: prop-finite-design-assigned-count-levels

   Given increasing counts :math:`x_1<\cdots<x_K` with
   positive multiplicities :math:`m_j` summing to the number
   of faces, there is a feasible assignment if and only if

   .. math::

      \#\{s:p_s\leq x_j\}\geq\sum_{i=1}^j m_i
      \qquad (1\leq j\leq K).

   A risk-minimizing assignment repeatedly gives the current
   count to the :math:`m_j` lowest-coefficient unassigned faces
   among those whose minima are at most :math:`x_j`.

.. prf:proof::

   The first :math:`j` counts can serve only the faces on the
   left side of the inequality. Conversely, all earlier
   assignments at step :math:`j` use faces already counted on
   that side, so the inequality leaves at least :math:`m_j`
   eligible faces unassigned. This proves feasibility of the
   sweep. Within an optimum consistent with the earlier
   assignments, a chosen face with a smaller coefficient can
   swap its later count with any larger-coefficient face at
   :math:`x_j`. The smaller-coefficient face satisfies the
   current minimum constraint and the other face receives a
   larger count. The swap cannot increase risk. Induction
   gives an optimum consistent with all choices in the sweep.

Sorting by minimum and maintaining the eligible faces in a
heap keyed by risk coefficient evaluates this assignment in
:math:`O(d\log d)` operations for :math:`d` faces. The prescribed
counts use budget :math:`\sum_j m_jx_j` regardless of the
assignment.

.. prf:proposition:: Finite count pooling with ordered floors and any group limit
   :label: prop-finite-design-ordered-count-dp

   Let :math:`c_1\leq\cdots\leq c_d` be nonnegative coefficients
   with positive integer floors :math:`p_1\leq\cdots\leq p_d`.
   For integer budget :math:`N\geq\sum_{i=1}^d p_i`, put
   :math:`B=N-\sum_i p_i` and let :math:`x_1<\cdots<x_R` list
   the distinct integers in

   .. math::

      \bigcup_{i=1}^d\{p_i,p_i+1,\ldots,p_i+B\}.

   The minimum risk with at most :math:`K` different row
   counts, or infeasibility, can be found with
   :math:`O(KRd(B+1))` arithmetic, comparison and dictionary
   operations after sorting the candidate levels. Two layers
   indexed by group count suffice to store the costs.

.. prf:proof::

   The ordered-floor exchange from
   :prf:ref:`prop-finite-design-pooling-floor` preserves integer
   counts, so choose an optimum with nondecreasing counts.
   Every face receives at most :math:`B` rows above its
   minimum. Hence the candidate levels contain every count in
   the optimum. Equal counts form consecutive groups.

   Write :math:`P_t=\sum_{i=1}^t p_i` and
   :math:`C_t=\sum_{i=1}^t c_i`. Let :math:`A_{k,r}(t,b)` be the
   least risk on the first :math:`t` faces using exactly
   :math:`k` counts among the first :math:`r` levels and
   :math:`P_t+b` rows. Set :math:`A_{0,r}(0,0)=0` and take other
   impossible states to be :math:`+\infty`. The answer is the
   least :math:`A_{k,R}(d,B)` for :math:`k\leq K`.

   The optimum either skips level :math:`x_r` or uses it on
   the last interval :math:`s+1,\ldots,t`, with :math:`s<t` and
   :math:`x_r\geq p_t`. That interval consumes
   :math:`(t-s)x_r-(P_t-P_s)` rows above the floors. The cost
   of adding it is :math:`(C_t-C_s)/x_r`. The earlier groups
   must use levels strictly below :math:`x_r`.

   For fixed :math:`k,r`, sweep :math:`t` in increasing order.
   Just before computing a state at :math:`t`, add the prefix
   :math:`s=t-1` to a dictionary. For each
   :math:`0\leq b'\leq B`, use key
   :math:`b'-s x_r+P_s` and take the minimum at that key of
   :math:`A_{k-1,r-1}(s,b')-C_s/x_r`. Only finite values need
   entries. The preceding-prefix state needed for slack
   :math:`b` and last level :math:`x_r` has that key equal to
   :math:`b-tx_r+P_t`. Thus the dictionary already minimizes
   over all possible starts. When :math:`x_r\geq p_t`, add
   :math:`C_t/x_r` to the lookup and take its minimum with
   :math:`A_{k,r-1}(t,b)`. When the floor is too large, only the
   state that skips this level is feasible.

   Each sweep inserts and queries at most
   :math:`d(B+1)` entries. The previous group layer and the
   current layer require :math:`O(Rd(B+1))` stored costs.
   Saving the winning transitions across all layers also
   recovers an optimal allocation. For rational coefficients,
   all finite state values and comparisons use rational
   arithmetic.

The research function
``tools.risk_research.ordered_finite_counts.minimum_ordered_count_allocation``
implements the recurrence and reconstructs an exact optimal allocation.

.. prf:proposition:: Finite count pooling for arbitrary floor order
   :label: prop-finite-design-arbitrary-count-dp

   Let :math:`p_i` be positive integer minima and :math:`c_i`
   nonnegative risk coefficients with arbitrary relative order.
   At budget :math:`N`, put :math:`B=N-\sum_i p_i\geq0`. With
   a limit of :math:`K` distinct integer counts, the minimum
   risk or infeasibility can be determined in
   :math:`O(d(K+1)(B+1)^2 e^{2\sqrt B})` arithmetic, comparison
   and dictionary operations after sorting :math:`d` faces
   by their minima. The resulting bound is subexponential
   in the rows above the minima.

.. prf:proof::

   Process the faces in nondecreasing order of :math:`p_i`.
   Before face :math:`i`, store the rows :math:`b` already
   allocated above the floors, the number :math:`g` of used
   counts strictly below :math:`p_i`, and the set of all
   other used counts. A count already below :math:`p_i`
   cannot be used by this or a later face. All other used
   counts lie in :math:`[p_i,p_i+B]`, since earlier floors
   are at most :math:`p_i` and their excesses at most :math:`B`.
   Represent those counts by bits in an integer :math:`M`,
   with bit :math:`j` corresponding to count :math:`p_i+j`.

   For each state, try an excess :math:`e` between zero and
   :math:`B-b`. Charge :math:`c_i/(p_i+e)` and set bit
   :math:`e` in :math:`M`. Discard any resulting state with
   :math:`g+\operatorname{popcount}(M)>K`. On advancing to
   the next floor, let :math:`\delta=p_{i+1}-p_i`. Shift
   :math:`M` right by :math:`\min(\delta,B+1)` positions and
   add the number of dropped set bits to :math:`g`. This
   preserves the number of used counts and records exactly
   the values still available for reuse. If there is no
   next face, the final count check needs no shift.

   Start with zero excess, zero retired counts and an empty
   mask. Every feasible allocation gives a path in the
   recurrence. Conversely, every surviving path with
   :math:`b=B` is a feasible allocation. Future choices
   depend only on the state because the identities of the
   retired counts cannot affect reuse. Keeping the lowest
   risk at each state therefore yields the minimum.

   At spent excess :math:`b`, the sum of all positive
   offsets represented by :math:`M` is at most :math:`b`.
   Choose one earlier face for each distinct count still in
   the mask. Its excess is at least the corresponding offset
   because its floor is at most :math:`p_i`. The selected
   faces are distinct. Thus the positive offsets form a set
   of distinct positive integers with sum at most :math:`b`.

   For :math:`b>0`, put :math:`t=1/\sqrt b`. The number of
   such sets is at most

   .. math::

      e^{tb}\prod_{j\geq1}(1+e^{-tj})
      \leq \exp\!\left(tb+\frac1{e^t-1}\right)
      \leq e^{2\sqrt b}.

   The product counts sets weighted by the exponential of
   their sum. Bit zero adds at most a factor of two, and
   the same bound holds at :math:`b=0` with only bit zero
   permitted. Summing over :math:`b` and :math:`g` gives
   :math:`O((K+1)(B+1)e^{2\sqrt B})` states per face, each
   with at most :math:`B+1` choices. Two consecutive layers
   suffice for the costs, and winning transitions recover
   an allocation.

The research function
``tools.risk_research.arbitrary_finite_counts.minimum_arbitrary_count_allocation``
uses this recurrence with rational costs and reconstructs an optimal allocation.

Feasibility under a count limit
-------------------------------

.. prf:proposition:: Minimum budget that permits a count limit
   :label: prop-finite-design-minimum-count-budget

   Let :math:`p_1<\cdots<p_U` be the distinct positive
   minimum row counts and let :math:`a_i` be the number of
   faces with minimum :math:`p_i`. For a positive limit
   :math:`K` on distinct integer counts, the least feasible
   total number of rows can be found in
   :math:`O(U\min(K,U))` arithmetic operations after forming
   the sorted floor classes. The risk coefficients do not
   enter this budget.

.. prf:proof::

   Sort faces by their minima. An inversion of two row counts
   can be swapped without changing their total or violating
   either minimum, so consider nondecreasing counts. Faces
   with equal minima can all take the smallest count used by
   any of those faces. This preserves feasibility and cannot
   increase either the total or the number of counts. Thus an
   optimum uses intervals of distinct minimum values. Each
   interval can take its largest minimum as its common count.
   Splitting such an interval can only reduce the row budget,
   so it is enough to use exactly :math:`\min(K,U)` intervals.

   Write :math:`A_j=\sum_{i=1}^j a_i` and let
   :math:`F_k(j)` be the least total for the first :math:`j`
   floor classes in exactly :math:`k` intervals. With
   :math:`F_0(0)=0` and infeasible entries infinite,

   .. math::

      F_k(j)=A_jp_j+\min_{0\leq i<j}\{F_{k-1}(i)-A_i p_j\}.

   At fixed :math:`k`, visit :math:`j` in increasing order.
   Each finite preceding value defines a line with intercept
   :math:`F_{k-1}(i)` and slope :math:`-A_i`. The lines enter
   in decreasing slope order, and the queries :math:`p_j`
   increase. Keep the lines on a lower envelope in a deque.
   Before adding a line, discard a middle line if its
   intersection with the preceding line is at least its
   intersection with the new line. Such a line cannot be
   strictly below both neighbors. For each query, discard the first line
   while the second line is no larger at the query. The
   discarded line has larger slope and cannot win later.
   Intersections compare by integer cross products. Each line
   is added and removed at most once, giving linear work in
   each row of the recurrence.

The least budget is feasible. A larger specified integer budget
can still be infeasible. For two single faces with minima 1
and 2 and a single allowed count, the least budget is 4, and
only even budgets are feasible. If one minimizing partition
has an interval with a single face, any larger budget is
feasible by putting its extra rows on that face. This changes
one of the used counts and maintains the count limit.

The research function
``tools.risk_research.minimum_count_budget.minimum_count_budget``
evaluates the least budget with integer comparisons throughout.

.. prf:corollary:: Least risk at the first feasible grouped budget
   :label: cor-finite-design-first-grouped-budget-risk

   At the least feasible budget in
   :prf:ref:`prop-finite-design-minimum-count-budget`, every allocation
   uses consecutive intervals of distinct floor values and assigns
   to each interval its largest floor. For arbitrary nonnegative
   risk coefficients, minimizing risk at that budget therefore
   requires :math:`O(U^2\min(K,U))` arithmetic operations
   after forming the class counts and coefficient sums.

.. prf:proof::

   Fix the set of counts used by an allocation at the first
   feasible budget. If a face uses a larger count than the
   least member of this set meeting its floor, reducing that
   count alone preserves feasibility and contradicts minimality.
   All faces with a common floor therefore receive the same count,
   and the allocation is monotone in the floor. Each occupied
   count is the largest minimum in its group, since reducing
   the entire group to that minimum otherwise gives a smaller
   feasible budget. There are exactly :math:`\min(K,U)` groups,
   since splitting a group containing distinct floors strictly
   reduces the budget when an additional group is allowed.

   With :math:`A_j` as above, write :math:`C_j` for the sum of
   coefficients through floor class :math:`j`. A final interval
   of classes :math:`i+1,\ldots,j` contributes the pair
   :math:`((A_j-A_i)p_j,(C_j-C_i)/p_j)` of rows and risk.
   Apply the prefix recurrence with pair addition and take the
   lexicographic minimum over preceding splits. Lexicographic
   order is preserved by adding the same pair to both labels.
   The recurrence thus minimizes total budget first and risk
   second. There are :math:`O(U\min(K,U))` states and at most
   :math:`U` preceding splits per state.

.. prf:proposition:: A budget above which every total is feasible
   :label: prop-finite-design-guaranteed-count-budget

   Suppose there are :math:`d\geq2` faces and at least two
   counts are permitted. Reserve a count for one distinguished
   face, and allow at most :math:`K-1` distinct counts on the
   remaining faces. The minimum total over these choices is
   a budget above which every integer total is feasible with
   at most :math:`K` counts. This minimum can be computed in
   :math:`O(U\min(K,U))` arithmetic operations on the
   :math:`U` sorted floor classes and their multiplicities.

.. prf:proof::

   Give the distinguished face its minimum and order the
   remaining counts by the floors as in
   :prf:ref:`prop-finite-design-minimum-count-budget`.
   If :math:`K>U`, every face can take its floor. Otherwise,
   removing one face leaves at least :math:`U-1\geq K-1`
   floor classes, so use exactly :math:`K-1` ordinary
   intervals. At the resulting budget, adding all further
   rows to the distinguished face preserves the limit.

   Write :math:`p_1<\cdots<p_U` for the floor classes,
   :math:`a_i` for their multiplicities and
   :math:`A_t=\sum_{i=1}^t a_i`. Let :math:`G_k(t)` be the
   least total for :math:`k` ordinary intervals among the
   first :math:`t` classes. Let :math:`H_k(t)` be the analogous
   total with one distinguished face. Set :math:`G_0(0)=0`
   and :math:`H_0(1)=p_1` if :math:`a_1=1`, with other base
   states infeasible. The preceding proposition gives
   :math:`G_k`. For :math:`H_k(t)`, there are three cases.

   The distinguished face can be in the last class
   :math:`t`. If :math:`a_t=1`, it can stand alone after the
   ordinary prefix, costing :math:`G_k(t-1)+p_t`. If
   :math:`a_t>1`, it can share a floor with the last ordinary
   interval. For an interval containing only class :math:`t`,
   the cost is :math:`G_{k-1}(t-1)+a_t p_t`. If the interval
   starts earlier, moving the distinguished face to the
   first class of that interval cannot raise the cost and
   leaves the ordinary maximum :math:`p_t` in place. Denote
   the relevant last-class term by :math:`J_k(t)`.

   If the distinguished face is already in the first
   :math:`s<t` classes, the last ordinary interval costs
   :math:`(A_t-A_s)p_t`. If it is inside the last interval
   but before class :math:`t`, choose it in class
   :math:`s+1`. The remaining ordinary faces have maximum
   :math:`p_t`, so the total for this interval and the
   distinguished face is :math:`(A_t-A_s-1)p_t+p_{s+1}`.
   Thus

   .. math::

      H_k(t)=\min\left\{
      J_k(t),\quad
      A_t p_t+\min_{s<t}\bigl(H_{k-1}(s)-A_s p_t\bigr),\quad
      (A_t-1)p_t+\min_{s<t-1}\bigl(G_{k-1}(s)+p_{s+1}-A_s p_t\bigr)
      \right\}.

   Both inner minima are line-envelope sweeps with decreasing
   slopes :math:`-A_s` and increasing queries :math:`p_t`.
   Insert the line with :math:`s=t-1` into the first envelope
   and the line with :math:`s=t-2` into the second, skipping
   infeasible preceding entries. The same integer hull rule
   evaluates both sweeps and the ordinary recurrence in
   linear work per group layer. When :math:`K\leq U`, the
   guaranteed budget is :math:`H_{K-1}(U)`.

For floors :math:`(1,1,4,4)` with two counts, the least
feasible budget is 10. The distinguished-face construction
gives 13, while budget 12 is feasible using
:math:`(2,2,4,4)`. At budget 11, a count of at least four
must serve both high-floor faces and cannot serve a third.
The two remaining counts would be equal, making the total
even. Thus 11 is infeasible and the
construction can exceed the least threshold above which
every total is feasible.

The research function
``tools.risk_research.minimum_count_budget.guaranteed_count_budget``
returns the least sufficient budget for the distinguished-face
construction in :prf:ref:`prop-finite-design-guaranteed-count-budget`.

.. prf:proposition:: The exact eventual-feasibility threshold for two counts
   :label: prop-finite-design-two-count-threshold

   Let :math:`C_r` be the minimum feasible total congruent to
   :math:`r\pmod d` when at most two distinct counts are permitted.
   Each :math:`C_r` is finite. An integer budget :math:`N` is
   feasible exactly when :math:`N\geq C_{N\bmod d}`, and the least
   threshold from which every budget is feasible is
   :math:`1-d+\max_r C_r`. All residue minima can be computed in
   :math:`O(d^2)` arithmetic operations and :math:`O(d)` storage,
   independently of the magnitudes of the floors.

.. prf:proof::

   Sorting the floors as :math:`p_1\leq\cdots\leq p_d`, any
   feasible row counts can be reordered to match them. Indeed,
   an inverted pair of counts can be swapped because the smaller
   count already meets the larger floor. With one count, the
   smallest feasible total in residue zero is :math:`d p_d`.
   With two counts, take the higher count on :math:`m` faces,
   where :math:`1\leq m<d`. Write the two counts as :math:`a`
   and :math:`a+g` with :math:`g\geq1`. At fixed :math:`g`,
   the least total is

   .. math::

      T_m(g)=d\max(p_{d-m},p_d-g)+m g.

   It is congruent to :math:`m g\pmod d`. The first
   :math:`d/\gcd(d,m)` positive gaps give all reachable residues,
   each once. Gaps in the same residue then form an arithmetic
   progression with that period. On each such progression the
   minimum of :math:`T_m` occurs at one of the two terms
   straddling :math:`p_d-p_{d-m}` or at the first positive
   term if the progression starts above this point. This follows
   from the two slopes :math:`m-d<0<m`. Comparing these totals
   across :math:`m` gives all :math:`C_r` in quadratic work.
   In particular :math:`m=1` gives every residue for
   :math:`d\geq2`. For a single face every total at least
   :math:`p_1` is feasible.

   Adding one row to every count preserves the number of distinct
   counts and raises the total by :math:`d`. Thus the largest
   infeasible integer in each residue is exactly :math:`C_r-d`,
   yielding the threshold.

For floors :math:`(1,1,4,4)`, the residue minima in order
are :math:`(12,13,10,15)`, so every budget from 12 onward
is feasible. The research function
``tools.risk_research.minimum_count_budget.exact_two_count_budget_threshold``
returns this least threshold.

.. prf:proposition:: The exact eventual-feasibility threshold for any count limit
   :label: prop-finite-design-general-count-threshold

   Suppose :math:`2\leq K\leq d` and all :math:`p_i` are positive
   integers. For each residue modulo :math:`d`, a least feasible total
   with at most :math:`K` counts can be attained with every count in
   the finite set

   .. math::

      \mathcal Q=\bigcup_{p\in\{p_1,\ldots,p_d\}}
          \{p,p+1,\ldots,p+Kd-1\}.

   All residue minima can be computed in
   :math:`O(|\mathcal Q|Kd^2)` arithmetic operations after sorting
   the floors and in :math:`O(Kd^2)` storage. The work is independent
   of the floor magnitudes, since :math:`|\mathcal Q|\leq UKd`
   for :math:`U` distinct floors.

.. prf:proof::

   Sort the floors and match sorted counts to them. For any feasible
   allocation, fix the consecutive blocks of faces assigned to
   distinct counts and fix the residue of each count modulo :math:`d`.
   Process the blocks from smallest to largest. Replace each count by
   the smallest integer in its residue that meets the maximum floor
   in its block and strictly exceeds the new preceding count, when
   there is a preceding block. By induction each replacement is at
   most the original count. The total stays in its original residue,
   because each term is multiplied by an integer block size.

   The first new count is within :math:`d-1` of its block maximum
   floor. At step :math:`j`, if the floor determines the lower
   bound, the same bound holds. Otherwise the count increases over
   its predecessor by at most :math:`d`. Thus the :math:`j`-th
   count is between some floor and that floor plus :math:`jd-1`.
   This proves the restriction to :math:`\mathcal Q`.

   If a sufficient budget is :math:`T`, the least total in each
   residue is at most :math:`T+d-1`. Any allocation using a count
   :math:`q` has total at least :math:`q+\sum_i p_i-p_d`, since
   the remaining faces must still meet their floors. Thus
   candidates above :math:`T+d-1-\sum_i p_i+p_d` can be skipped.

   Sweep the candidate counts in increasing order. Write
   :math:`D_k(t,r)` for the best total of residue :math:`r` on
   the first :math:`t` faces with exactly :math:`k` counts
   from the candidates already processed. Initially only
   :math:`D_0(0,0)=0` is feasible. At the candidate :math:`q`,
   update :math:`k` in decreasing order. The new block may end at
   any :math:`t` with :math:`p_t\leq q`, with a preceding
   prefix of length :math:`s<t`. Its ordinary contribution is
   :math:`(t-s)q`. As :math:`t` advances, keep a running
   minimum of :math:`D_{k-1}(s,r)-sq` for each shifted
   residue :math:`r-sq\bmod d`. Add :math:`tq` to each
   entry to include the new block, and compare with the entries
   already in :math:`D_k(t,\cdot)`. This uses :math:`O(d^2)`
   operations per group layer and candidate. The decreasing
   group order ensures that the new block uses the candidate
   once.

   Taking the lowest cost at :math:`t=d` over all group
   counts gives :math:`C_r`. Every residue has a finite entry:
   at most two counts suffice to realize any residue, and the
   reduction to :math:`\mathcal Q` preserves it. As in
   :prf:ref:`prop-finite-design-two-count-threshold`, the exact
   threshold is :math:`1-d+\max_r C_r`.

The research function
``tools.risk_research.minimum_count_budget.exact_count_budget_threshold``
implements the sweep. With a single allowed count and multiple
faces, it returns ``None`` because the feasible totals are multiples
of the face count.

Large-budget risk with a count limit
------------------------------------

.. prf:proposition:: Residue-dependent leading risk with a count limit
   :label: prop-finite-design-residue-leading-risk

   Fix :math:`d` positive coefficients :math:`c_i`, positive
   integer floors, and a limit :math:`K` on the distinct counts.
   For a partition :math:`P` of the faces into at most :math:`K`
   groups, let :math:`m_G=|G|`, :math:`C_G=\sum_{i\in G}c_i`,
   and :math:`g_P=\gcd_{G\in P}m_G`. Define

   .. math::

      S_r=\min_{P:\,g_P\mid r}
           \left(\sum_{G\in P}\sqrt{m_G C_G}\right)^2,
      \qquad r=0,\ldots,d-1,

   taking an empty minimum to be infinite. Along budgets
   :math:`N\equiv r\pmod d` with finite :math:`S_r`, the
   minimum finite-design objective is
   :math:`S_r/N+O(N^{-3})`. For an infinite entry every
   budget in the residue is infeasible. An optimal partition
   for :math:`S_r` can be chosen to have consecutive groups
   in sorted order of the coefficients.

.. prf:proof::

   A common count :math:`n_G` on each group gives objective
   :math:`\sum_G C_G/n_G` and budget :math:`\sum_G m_Gn_G=N`.
   Thus :math:`g_P\mid N` is necessary. Since :math:`g_P\mid d`,
   the condition is equivalent to :math:`g_P\mid r`.
   Cauchy–Schwarz gives the lower bound :math:`Z_P^2/N`, where
   :math:`Z_P=\sum_G\sqrt{m_G C_G}`, and equality holds over
   positive real counts at
   :math:`x_G=N\sqrt{C_G/m_G}/Z_P`.

   For a partition with :math:`g_P\mid N`, start at
   :math:`\lfloor x_G\rfloor`. The remainder
   :math:`R=N-\sum_Gm_G\lfloor x_G\rfloor` lies in
   :math:`[0,d)` and is divisible by :math:`g_P`.
   Fix a Bézout vector :math:`z_G` with
   :math:`\sum_Gm_Gz_G=g_P` and add :math:`z_G R/g_P`
   to each rounded count. The new counts are integers with
   the required total, and their deviations :math:`e_G=n_G-x_G`
   are bounded independently of :math:`N`. The counts meet all
   floors for sufficiently large :math:`N` because each
   :math:`x_G/N` is positive. Coincident group counts are
   permitted when the constraint is an upper bound on their number.

   Expanding each reciprocal by an exact identity gives

   .. math::

      \sum_G\frac{C_G}{n_G}
      =\frac{Z_P^2}{N}
        -\frac{Z_P^2}{N^2}\sum_G m_G e_G
        +\sum_G\frac{C_G e_G^2}{x_G^2 n_G}.

   The middle term is zero by the budget constraint. The last
   term is :math:`O(N^{-3})`, since both counts in its
   denominator grow linearly. Using a minimizing partition
   establishes the asserted estimate together with the lower bound.

   Finally order the relaxed group counts :math:`x_G`.
   At these counts, exchanging a larger coefficient on a smaller
   count with a smaller coefficient on a larger count cannot
   increase the risk. Sort all coefficients in this way while
   keeping each group size. Reoptimizing their relaxed counts
   can only lower the risk, and the size gcd is preserved.
   Therefore a minimizing partition exists in interval form.

The interval characterization gives a dynamic program on the
prefix length, the group count, and the gcd of the lengths so far.
Appending an interval of length :math:`m` replaces the preceding
gcd :math:`g` by :math:`\gcd(g,m)` and adds the interval's
root cost. The gcd at a nonempty prefix of length :math:`t`
must divide :math:`t`. Since
:math:`\sum_{t=1}^d\sum_{a\mid t}1
=\sum_{a=1}^d\lfloor d/a\rfloor=O(d\log d)`, this takes
:math:`O(Kd^2\log d)` candidate comparisons of sums of at
most :math:`K` roots. The research function
``tools.risk_research.residue_risk.residue_leading_risk_terms``
compares these sums using rational enclosures and returns the
radicands of a minimizing sum.

For example, with coefficients :math:`(1,1,100,100)` and two
counts, even budgets have :math:`S_0=S_2=484` by putting equal
coefficients together. At odd budgets the sizes must be one and
three. The minimum is attained by isolating a coefficient of one,
which gives :math:`S_1=S_3=604+2\sqrt{603}`. Thus the scaled
minimum objective :math:`N\sum_i c_i/n_i` has distinct limits
for the two parities even though every sufficiently large budget is
feasible.

.. prf:proposition:: The second term when some risk coefficients vanish
   :label: prop-finite-design-zero-residue-risk

   Let the coefficients be nonnegative with at least one positive.
   Fix a partition :math:`P` with at most :math:`K` groups.
   Write :math:`Z_P=\sum_G\sqrt{m_G C_G}`, and let :math:`h_P`
   be the gcd of the sizes of the groups with :math:`C_G>0`.
   For a zero-coefficient group :math:`G`, write :math:`p_G`
   for its maximum floor. Let :math:`B_P(N)` be the least
   :math:`B=\sum_{G:\,C_G=0}m_G n_G` with every :math:`n_G\geq p_G`
   an integer and :math:`B\equiv N\pmod{h_P}`.
   A partition with no such :math:`B` is infeasible at
   :math:`N`. For each residue modulo
   :math:`\operatorname{lcm}(1,\ldots,d)` with a feasible partition,
   let :math:`(S,B_*)` be the lexicographic minimum of
   :math:`(Z_P^2,B_P(N))` over those partitions. The optimal
   objective along this residue is

   .. math::

      \frac{S}{N}+\frac{S B_*}{N^2}+O(N^{-3}).

   A minimizing partition can be chosen to have consecutive blocks
   in coefficient order, using floor order to break ties among
   zero coefficients.

.. prf:proof::

   Every admissible allocation on the positive groups requires
   their total to be a multiple of :math:`h_P`. This gives
   the zero-group congruence. The reachable remainders of
   :math:`\sum_{G:\,C_G=0}m_G(n_G-p_G)` are the subgroup
   of :math:`\mathbb Z/h_P\mathbb Z` generated by the
   zero-group sizes. Nonnegative multiples suffice because
   all elements of this group have finite order. The floor
   total of the zero groups is itself a multiple of the gcd
   of all group sizes, so :math:`B_P(N)` exists exactly
   when the gcd of all group sizes divides :math:`N`.
   In particular the leading term can still use the classes
   modulo :math:`d`, while :math:`B_P(N)` can require
   a different period.

   The positive-group contribution is at least
   :math:`Z_P^2/(N-B_P(N))` by Cauchy–Schwarz and the
   minimality of :math:`B_P(N)`. Conversely fix a minimizing
   zero-group allocation. Using the Bézout correction from
   :prf:ref:`prop-finite-design-residue-leading-risk`
   on the positive groups with total :math:`N-B_P(N)`
   attains this lower bound to order :math:`O(N^{-3})`.
   Here :math:`B_P(N)` is constant within each residue modulo
   :math:`h_P`. Expanding the lower bound proves the formula
   for a fixed partition. There are finitely many partitions,
   and :math:`Z_P^2>0`, so the first two coefficients can
   be minimized lexicographically.

   For the interval assertion, start with a lexicographic
   minimizer and put the zero groups first,
   in increasing order of their chosen finite counts, and
   the positive groups next, in increasing order of their
   relaxed counts. Reassign the zero faces that have the
   smallest floors to the zero groups. When these selected
   faces are sorted by floor, each floor is no larger than
   the corresponding ordered floor of the original zero
   faces. They can therefore meet the same counts at the
   same total. The remaining coefficients can then be sorted
   among the positive groups at their old relaxed counts by
   the exchange from
   :prf:ref:`prop-finite-design-residue-leading-risk`.
   This preserves block sizes and cannot raise the relaxed
   risk. If a previously positive group became all zero,
   its strictly positive relaxed share could be transferred
   to the remaining positive groups, strictly reducing the
   leading cost. The size gcd over all groups would still
   divide the budget, so this contradicts leading optimality.
   The set of positive groups therefore keeps its size gcd,
   and the original zero total remains feasible. Hence the
   smallest zero total cannot increase. Floors in the positive
   groups are met eventually because their counts grow linearly.

The reference search uses two interval recurrences. Positive
groups are appended from the right, keeping the number of
groups and the gcd of their sizes. Residue feasibility can
be checked without evaluating the zero budget. If the
remaining prefix can use two groups, one can have size one.
If it can use only one group, add that prefix size to the gcd
test. With an empty prefix the positive gcd alone must divide
the budget.

After selecting the least leading cost, compute the zero
budgets only for the leading minimizers. For every such
zero prefix and needed positive gcd :math:`h`, a second recurrence keeps the
least budget in each residue modulo :math:`h` as blocks of
zero faces are appended. Appending a block of size :math:`m`
and maximum floor :math:`p` shifts the cost and residue by
:math:`mp`. Any further rows for that block add multiples of
:math:`m`. The residues under addition of :math:`m` break
into cycles. Walking each cycle twice, adding :math:`m`
to the running cost and lowering it whenever a better preceding
state is available, evaluates this transition in :math:`O(h)`
operations. The second pass sees every preceding residue in
its cycle. Traversing any complete cycle again cannot lower the
cost because every step adds a positive integer.
The minimum compatible zero budget over the remaining allowed
group counts breaks the leading-cost ties. Both recurrences
avoid enumerating interval partitions.

For :math:`(0,1,1)` with unit floors and two counts, the
unique minimizing group sizes and assignments for the
leading term give the zero face a separate count. The two
positive faces must share the remaining rows, so the zero
face takes one row at odd budgets and two rows at even
budgets. The leading constant is 4, and the second
coefficient is 4 for odd budgets and 8 for even budgets.
The number of faces is three, so a residue modulo the face
count alone cannot determine the second term.

.. prf:proposition:: The third risk term is a weighted lattice minimum
   :label: prop-finite-design-lattice-risk-term

   Use the setting of :prf:ref:`prop-finite-design-zero-residue-risk`
   in a feasible residue class. Let :math:`(S,B_*)` be the best
   leading constant and zero-group budget, and let :math:`\mathcal P_*`
   be the partitions attaining this pair. For a partition in
   :math:`\mathcal P_*`, let
   :math:`\alpha_G=\sqrt{C_G/m_G}/Z_P` on its positive groups.
   For :math:`M=N-B_*`, define

   .. math::

      Q_P(M)=\min_{\substack{n_G\in\mathbb Z\;(C_G>0)\\
                      \sum_{C_G>0}m_G n_G=M}}
          \sum_{C_G>0}\frac{C_G}{\alpha_G^3}
                      (n_G-M\alpha_G)^2 .

   The optimal risk has the expansion

   .. math::

      \frac{S}{N}+\frac{S B_*}{N^2}
      +\frac{S B_*^2+\min_{P\in\mathcal P_*}Q_P(N-B_*)}{N^3}
      +O(N^{-4}).

   For positive coefficients one has :math:`B_*=0`.
   If the :math:`\alpha_G` are rational for every optimizing
   partition, the third coefficient is periodic in the budget.

.. prf:proof::

   Consider first a fixed partition and its least zero budget
   :math:`B_P(N)`. Increasing this by at least one raises the
   continuous positive-group lower bound by at least :math:`Z_P^2/N^2`.
   Using the least zero budget gives an integer allocation within
   :math:`O(N^{-3})` of the continuous bound, so the least zero
   budget is used for all sufficiently large :math:`N`.
   Partitions outside :math:`\mathcal P_*` are also excluded
   eventually, by the strict difference in either the first or
   second term and finiteness of the partition set.

   For a remaining partition, use :math:`M=N-B_*` and
   :math:`e_G=n_G-M\alpha_G`. The exact reciprocal identity
   gives the gap from :math:`Z_P^2/M` as

   .. math::

      \sum_{C_G>0}\frac{C_G e_G^2}{M^2\alpha_G^2 n_G}.

   An integer minimizer has a bounded vector of deviations.
   Indeed, the bounded Bézout correction gives a gap of order
   :math:`M^{-3}`, while :math:`n_G\leq M` gives a lower
   bound of :math:`C_G e_G^2/(M^3\alpha_G^2)` on each term.
   A minimizer of :math:`Q_P(M)` also has bounded deviations
   by comparison with the same correction. It meets the floors
   for sufficiently large :math:`M` because all
   :math:`M\alpha_G` grow linearly.

   For either minimizing vector, replacing :math:`n_G` by
   :math:`M\alpha_G` in the denominator changes the gap by
   :math:`O(M^{-4})`. Evaluating the exact objective at a
   quadratic minimizer gives the upper bound, and evaluating
   the quadratic objective at an exact minimizer gives the
   lower bound. Thus the gap is
   :math:`Q_P(M)/M^3+O(M^{-4})`. Expanding in :math:`N`
   and minimizing over the remaining partitions proves the
   formula.

   If :math:`T\alpha_G\in\mathbb Z` for all positive groups,
   the translation :math:`n_G\mapsto n_G+T\alpha_G`
   preserves the deviations and increases the weighted total
   by :math:`T`. Hence :math:`Q_P(M+T)=Q_P(M)`. A common
   multiple of these periods and the residue period works for
   the third coefficient.

For two faces with coefficients :math:`(1,4)` and two counts,
:math:`S=9` and :math:`\alpha=(1/3,2/3)`. The quadratic cost is
:math:`\tfrac{81}{2}\operatorname{dist}(N/3,\mathbb Z)^2`,
which is zero at multiples of three and :math:`9/2` otherwise.
With coefficients :math:`(1,2)`, the first relaxed share is
:math:`\sqrt{2}-1`. Its budget multiples are dense modulo
one, so the scaled third-order gap has a nontrivial interval of
accumulation values.

.. prf:proposition:: Exact large-budget search with bounded count windows
   :label: prop-finite-design-large-budget-windows

   Let :math:`c_i>0`, let :math:`p=\max_i p_i`, and put
   :math:`A=\sum_i c_i/\min_i c_i`. Suppose at least two counts
   are permitted, and the integer budget :math:`N` satisfies

   .. math::

      \lfloor N/d\rfloor\geq p,\qquad
      \lfloor N/d\rfloor>(p-1)A,\qquad
      N\geq A(p+d+1).

   An exact optimum can be found by searching interval partitions
   in coefficient order and restricting each group count to an interval
   of bounded width independent of :math:`N`. Such an interval can
   be located with :math:`O(\log N)` comparisons of radical sums.

.. prf:proof::

   Counts :math:`\lfloor N/d\rfloor` and
   :math:`\lceil N/d\rceil` can use the exact total while meeting
   every floor. Their objective is at most
   :math:`\sum_i c_i/\lfloor N/d\rfloor`. For :math:`p>1`,
   a count below :math:`p` alone contributes at least
   :math:`\min_i c_i/(p-1)`, which is strictly larger.
   Thus all counts in an optimum are at least :math:`p`;
   for :math:`p=1` the conclusion is automatic. Sorting the
   optimal counts with the coefficients preserves feasibility and
   cannot increase the objective. It suffices to check contiguous
   groupings in that order.

   Fix such a grouping whose size gcd :math:`g` divides :math:`N`.
   On group :math:`G` with size :math:`m_G` the relaxed count
   is :math:`x_G=N\alpha_G` as in
   :prf:ref:`prop-finite-design-residue-leading-risk`.
   Cauchy–Schwarz gives :math:`Z_P^2\leq d\sum_i c_i`;
   also :math:`C_G/m_G\geq\min_i c_i`. Together these
   imply :math:`\alpha_G\geq 1/A`, since :math:`A\geq d`.
   Round all :math:`x_G` down. Their weighted deficit is less than
   :math:`d` and is a multiple of :math:`g`.

   To correct the deficit, divide sizes and the deficit by
   :math:`g`. In residues modulo the first normalized size
   :math:`u=m_{G_1}/g`, the remaining normalized sizes generate
   the full cyclic group. Reach the deficit residue in at most
   :math:`u-1` additions of those sizes, each addition increasing
   the corresponding count by one. Correct the remaining multiple
   of :math:`u` in the first count. The added normalized total is
   at most :math:`(u-1)d/g`, so even a negative correction of the
   first count has magnitude at most :math:`d/g`. A positive
   correction is also at most :math:`d/g` because the normalized
   deficit is less than :math:`d/g`. Hence all deviations
   from the relaxed counts are at most :math:`d+1`. They meet
   the common floor by the third budget inequality. Let
   :math:`R_0` be the exact risk of these reference counts.

   An admissible one-group partition has the singleton window
   :math:`\{N/d\}` and its risk can be computed directly.
   For partitions with at least two groups, write
   :math:`Z_{-G}=\sum_{H\ne G}\sqrt{m_HC_H}`.
   Fixing a count :math:`v` on :math:`G` bounds the risk
   below by

   .. math::

      f_G(v)=\frac{C_G}{v}+\frac{Z_{-G}^2}{N-m_Gv}.

   This function is convex on positive :math:`v` with positive
   remaining budget. The sublevel set :math:`f_G(v)\leq R_0`
   is an interval containing the reference count. Both endpoints
   can be found by integer bisection. Testing the sublevel
   requires comparing :math:`Z_{-G}` with
   :math:`\sqrt{(N-m_Gv)(R_0-C_G/v)}` when the radicand is
   nonnegative. The relaxed counts used in the reference are
   also rounded by bisection using radical comparisons.

   At any competitive :math:`v`, the real allocation attaining
   :math:`f_G(v)` has nonnegative reciprocal-expansion terms
   about the fully relaxed optimum. Its group :math:`G` term
   alone bounds the gap below by
   :math:`C_G(v-x_G)^2/(N^3\alpha_G^2)`, since :math:`v\leq N`.
   The full gap is at most :math:`R_0-Z_P^2/N=O(N^{-3})`
   by the bounded reference deviations. The count windows
   therefore have bounded width as the budget increases.
   After subtracting their lower endpoints, the remaining
   weighted budget for an integer dynamic program is bounded
   independently of :math:`N` as well.

The research implementation
``tools.risk_research.large_finite_budget.minimum_large_budget_count_allocation``
uses exact integer and rational comparisons, including for the
search windows. The count of candidate partitions can still grow
with the number of faces and allowed counts.
For a sum of two roots, comparing its square with a rational
threshold requires only rational arithmetic after isolating
the cross term and checking the sign of the remainder. Longer
sums use progressively tighter enclosures, with an exact
square-class test for equality. An explicit precision cap can
stop the reference search when the enclosures still overlap.

.. prf:proposition:: Exact large-budget windows with zero coefficients
   :label: prop-finite-design-zero-large-budget-windows

   Let :math:`c_i\geq0` with at least one positive coefficient,
   :math:`p=\max_i p_i`, :math:`A=\sum_i c_i/\min_{c_i>0}c_i`,
   and :math:`E=d+1`. Suppose at least two distinct counts
   are allowed, :math:`\lfloor N/d\rfloor\geq p`,
   :math:`\lfloor N/d\rfloor>(p-1)A`, and

   .. math::

      N-dp-d^2 \;\geq\; d A\max(p+E,2dE^2).

   Search interval partitions in coefficient order, sorting the
   zero coefficients by floor. In each feasible partition, the
   zero groups can be assigned at their least congruent total.
   The positive groups can then be optimized by the bounded
   windows of :prf:ref:`prop-finite-design-large-budget-windows`.
   The resulting search is exact.

.. prf:proof::

   The balanced feasible allocation bounds the optimum by
   :math:`\sum_i c_i/\lfloor N/d\rfloor`. Hence any face
   with positive coefficient must have count at least :math:`p`:
   for :math:`p>1` a lower count alone would exceed the
   bound. If a zero face has more rows than a positive face,
   they can exchange counts without breaking either floor and
   strictly reduce the risk. Thus the zero faces can be placed
   before the positive faces in count order. Sorting zero faces
   by floor and positive faces by coefficient preserves
   feasibility and cannot increase the risk. This gives interval
   groups, including a possible mixed group with positive total
   coefficient.

   Fix an interval partition, and let :math:`B` be the least
   congruent total of its zero groups. Their baseline is at most
   :math:`dp`. In the cyclic group modulo the positive-group
   size gcd, any reachable residue has a simple path of at
   most :math:`d-1` steps of size at most :math:`d`. Taking
   that path shows :math:`B\leq dp+d^2`. If the residue is
   unreachable, this partition is infeasible.

   Put :math:`M=N-B`. For a positive group,
   :math:`C_G/m_G\geq\min_{c_i>0}c_i/d` and
   :math:`Z_P^2\leq d\sum_i c_i`. These bounds imply
   :math:`\alpha_G=\sqrt{C_G/m_G}/Z_P\geq 1/(dA)`.
   Rounded relaxed counts with the cyclic deficit correction
   deviate from :math:`M\alpha_G` by at most :math:`E`.
   The budget hypothesis ensures that these counts meet floor
   :math:`p` and are at least :math:`M\alpha_G/2`. By
   the reciprocal identity their risk gap above
   :math:`Z_P^2/M` is at most

   .. math::

      \frac{2E^2 Z_P^2}{M^3}
      \sum_{C_G>0}\frac{m_G}{\alpha_G}
      \leq \frac{2E^2d^2A Z_P^2}{M^3}
      \leq \frac{Z_P^2}{M^2}.

   Spending one more row on zero groups raises the
   continuous lower bound by
   :math:`Z_P^2/[M(M-1)]>Z_P^2/M^2`. So the least zero
   budget is optimal for this partition. Given that total,
   the positive-only subproblem uses the same count windows,
   computed with :math:`M` in place of :math:`N`.
   With a single positive group its count is fixed by the total.
   Minimizing over interval partitions completes the proof.

Risk targets with a count limit
-------------------------------

.. prf:proposition:: Two candidate budgets per residue at small target risk
   :label: prop-finite-design-capped-target-budget

   Suppose at least one coefficient is positive and a fixed limit
   applies to the number of distinct counts. In a feasible residue
   class :math:`r\pmod L` of
   :prf:ref:`prop-finite-design-zero-residue-risk`, take the
   leading constant :math:`S_r` and minimum zero-group budget
   :math:`B_r`. For target risk :math:`\tau>0`, let
   :math:`A_r(\tau)` be the first integer in the residue at
   least :math:`B_r+S_r/\tau`. For all sufficiently small
   :math:`\tau`, the least feasible budget in this residue
   meeting the target is either :math:`A_r(\tau)` or
   :math:`A_r(\tau)+L`. Globally, only the residues with
   the smallest leading constant can minimize the budget
   for sufficiently small :math:`\tau`.

.. prf:proof::

   Fix a feasible residue. For all sufficiently large budgets,
   partitions with a strictly larger leading constant, or with
   the same leading constant and larger minimum zero budget,
   cannot minimize the risk. Their gap is of order
   :math:`N^{-1}` or :math:`N^{-2}`, respectively, and
   finitely many partitions are involved. For the remaining
   partitions, the Cauchy–Schwarz lower bound and the bounded
   rounding construction give, with some constant :math:`C`,

   .. math::

      \frac{S_r}{N-B_r}\leq F(N)
      \leq\frac{S_r}{N-B_r}+\frac{C}{(N-B_r)^3}.

   The finitely many smaller budgets can be excluded by making
   the target smaller, since every finite risk is positive.
   The lower bound now requires :math:`N\geq A_r(\tau)`.
   Write :math:`M=A_r(\tau)-B_r` and use
   :math:`S_r/M\leq\tau`. At the next budget the slack in
   the target is at least

   .. math::

      \tau-\frac{S_r}{M+L}
      \geq \frac{S_rL}{M(M+L)}.

   This dominates :math:`C/(M+L)^3` as the target goes to
   zero. Thus :math:`A_r(\tau)+L` always suffices in that
   regime. Across residues the least budget is
   :math:`S_r/\tau+O(1)`, so a strictly larger leading
   constant eventually loses to any minimal one.

For two counts and coefficients :math:`(1,1,100,100)`, use
unit floors and :math:`L=4`. The minimum leading constant is
484 on both even residues. At target :math:`484/(22k+2)`
the first candidate even budget is :math:`22k+2`. This
budget cannot attain the Cauchy–Schwarz bound because that
would require an integral low count of :math:`(22k+2)/22`.
At :math:`22k+4`, the reduction in the leading term
outweighs rounding for sufficiently large :math:`k`. The
least global total is therefore the next even budget after
the first candidate.

.. prf:proposition:: An exact inverse for a two-count limit
   :label: prop-finite-design-two-count-target-budget

   For nonnegative rational coefficients, positive integer floors
   and any positive rational target, the least budget meeting the
   target with at most two counts can be found by searching
   separately in each residue modulo the number of faces.

.. prf:proof::

   If an allocation is feasible at :math:`N`, increasing
   every count by one gives a feasible allocation at
   :math:`N+d` with no increase in risk. The target predicate
   is therefore nondecreasing within each residue. An upper
   bound for the global optimum is :math:`da`, where
   :math:`a=\max(\max_i p_i,\lceil\sum_i c_i/\tau\rceil)`.
   The uniform count :math:`a` is feasible and meets the
   target. The minimum floor-compatible total provides a
   lower bound for every residue.

   For group sizes :math:`m,d-m`, let :math:`x` be the
   sum of the coefficients in the first group and
   :math:`C=\sum_i c_i`. Their relaxed root cost is
   :math:`\sqrt{mx}+\sqrt{(d-m)(C-x)}`. Its concavity in
   :math:`x` gives a minimum at one of the two extreme
   coefficient sums attainable with :math:`m` faces.
   Checking every prefix of the sorted coefficients covers
   both extremes, since a largest-coefficient group is
   the complement of a smallest-coefficient group.

   At a budget :math:`N`, retain only splits whose size
   gcd divides :math:`N`. Write :math:`u,v` for their
   two radicands. A split's relaxed lower bound is at most
   the target if and only if

   .. math::

      N\tau-u-v\geq0,\qquad
      (N\tau-u-v)^2\geq4uv.

   These are rational comparisons. To find the first integer
   passing the test for this split, add the ceilings of
   :math:`(u+v)/\tau` and :math:`2\sqrt{uv}/\tau`,
   using an integer square root for the latter. This upper
   bound is at most one above the desired value, so a single
   rational test determines whether to subtract one. The
   one-count partition has a single radicand :math:`dC`,
   and is available at residue zero.

   For each residue, align the least compatible lower bound
   to the budget progression and use the exact two-count
   allocator to invert the actual risk on the remaining
   interval. Checking the first two candidates directly
   can avoid a longer integer search. Visiting the residues
   in order of their first candidate lets any successful
   allocation discard all later candidates whose lower
   bound is already as large. The least answer over the
   residues is the exact global minimum.

The research function
``tools.risk_research.capped_target_budget.minimum_two_count_risk_budget``
implements this search using the exact two-count allocator.

.. prf:proposition:: A finite search window for every target and count limit
   :label: prop-finite-design-general-capped-target-window

   Let :math:`d` be the number of faces. With positive integer
   floors, nonnegative coefficients and a positive target risk,
   minimize the budget subject to the same risk and count limit
   over positive real counts. Write :math:`B_*` for this
   minimum. The least integer budget belongs to

   .. math::

      [\lceil B_*\rceil,\ \lceil B_*\rceil+d-1].

   If a relaxed minimizer leaves some groups at their floors,
   replace :math:`d` in the upper bound by the number of faces in
   its remaining groups. When that number is zero, the relaxed
   budget is already the least integer budget. If floors and
   coefficients share a nondecreasing order, it suffices to
   minimize over consecutive groups in this order.

.. prf:proof::

   Fix a partition into at most the number of permitted counts.
   For group :math:`j`, write :math:`m_j` for its size,
   :math:`C_j` for its coefficient sum and :math:`p_j`
   for its maximum floor. The relaxed objective is to minimize
   :math:`\sum_j m_j x_j` subject to :math:`x_j\ge p_j`
   and :math:`\sum_j C_j/x_j\le\tau`.
   A finite feasible point is obtained by increasing every
   count. Restricted to budgets no larger than the budget of
   this point, the feasible set is compact. The overall
   minimum exists because there are finitely many partitions.
   Group counts are allowed to coincide.

   The optimal count in a group with zero coefficient is its
   floor. If the floor profile already meets the target, it is
   optimal. Otherwise the risk constraint is tight, and the
   multiplier equations give

   .. math::

      x_j=\max\{p_j,\,t\sqrt{C_j/m_j}\},

   with :math:`t>0` chosen to reach the target. This follows
   from minimizing :math:`m_jx+\lambda C_j/x` above each
   floor, with :math:`t=\sqrt\lambda`. By continuity, the
   risk of these counts reaches every positive target below
   the floor risk as :math:`t` increases. For the set
   :math:`A` of groups above their floors, the relaxed budget is

   .. math::

      \sum_{j\notin A}m_jp_j +
      \frac{(\sum_{j\in A}\sqrt{m_jC_j})^2}
           {\tau-\sum_{j\notin A} C_j/p_j}.

   Evaluate the activation thresholds in order to identify
   :math:`A`. A group exactly at its threshold can remain at
   its floor in this formula.

   Every integer feasible budget is at least
   :math:`\lceil B_*\rceil`. Round each relaxed count up.
   The risk can only decrease, the floors remain satisfied,
   and rounding can only merge groups. Each group outside
   :math:`A` is already integral. If :math:`A` is nonempty,
   rounding adds strictly fewer than :math:`\sum_{j\in A}m_j`
   rows. The rounded total is an integer, yielding the upper
   bound.

   In a common nondecreasing order of coefficients and floors,
   swap any inverted pair of counts. The smaller count
   satisfied the larger floor, so both new counts satisfy
   their floors. The swap changes the risk by
   :math:`(c_i-c_j)(1/x_j-1/x_i)\le 0` for
   :math:`i<j` with :math:`x_i>x_j`. Repeating the swaps
   gives a monotone count profile with the same budget and
   count limit, whose groups are consecutive.

The window bounds the number of budget candidates independently
of the target and floor magnitudes. Computing its lower endpoint
still requires the grouped relaxation. The reference implementation
``tools.risk_research.general_target_budget.capped_target_budget_window``
enumerates consecutive partitions in a common order and general
partitions otherwise. Its radical comparisons can exhaust the
requested precision. An exact fixed-budget allocator can check
the candidate totals in increasing order once the window is certified.



.. prf:proposition:: Monge interval costs with binding floors
   :label: prop-finite-design-floor-penalty-monge

   Let the per-face floors :math:`p_i\ge 1` and risk coefficients
   :math:`c_i\ge 0` be nondecreasing in a common order. Fix
   :math:`\lambda\ge0`, and for a nonempty interval :math:`I`
   define

   .. math::

      W(I)=\min_{x\ge\max_{i\in I}p_i}
           \sum_{i\in I}(x+\lambda c_i/x).

   Set :math:`W(\varnothing)=0`. For consecutive intervals
   :math:`X,Y,Z` in that order,

   .. math::

      W(XY)+W(YZ)\le W(XYZ)+W(Y),

   where juxtaposition denotes union. Therefore a minimum of total
   relaxed rows plus :math:`\lambda` times risk under a count
   limit :math:`K` can be computed using monotone interval
   dynamic programming. Each dynamic programming layer uses
   :math:`O(d\log d)` segment comparisons by dividing the range
   of right endpoints in half.

.. prf:proof::

   Write :math:`H_U(x)=\sum_{i\in U}(x+\lambda c_i/x)`
   and let :math:`x_U` be the minimizer defining :math:`W(U)`.
   It is the maximum of the largest floor and
   :math:`\sqrt{\lambda\sum_{i\in U}c_i/|U|}`.
   Consequently :math:`x_X\le x_Y\le x_Z` for nonempty
   consecutive intervals. The unconstrained derivative of
   :math:`H_U` changes sign at the square-root term. If the
   floor binds, :math:`H_U` increases on its feasible domain.

   Suppose first that :math:`x_Y\le x_{XYZ}`. Use
   :math:`x_Y` for :math:`XY` and :math:`x_{XYZ}` for
   :math:`YZ`. Both values meet their floors. The difference
   from :math:`W(XYZ)+W(Y)` is
   :math:`H_X(x_Y)-H_X(x_{XYZ})\le0`, since both
   values are at least :math:`x_X`. In the other case use
   :math:`x_{XYZ}` for :math:`XY` and :math:`x_Y`
   for :math:`YZ`. The latter is feasible for :math:`Z`
   because :math:`x_Y>x_{XYZ}`. Both values are at most
   :math:`x_Z`, so :math:`H_Z(x_Y)-H_Z(x_{XYZ})\le0`.
   Indeed, if the floor binds for :math:`Z`, the two distinct
   feasible values below its minimizer cannot arise. This proves
   the inequality. With an empty middle interval it follows by
   splitting the feasible common count for :math:`XZ`, and
   with an empty outer interval the two sides agree.

   The rearrangement in
   :prf:ref:`prop-finite-design-general-capped-target-window`
   sorts the counts while preserving the row budget and reducing
   risk, so one can use consecutive groups. Dividing an interval
   preserves its feasible count, so allowing exactly
   :math:`\min(K,d)` consecutive groups gives the same value
   as allowing at most that many. Group counts may coincide.

   In a fixed dynamic programming layer, adding the cost of a
   prefix to each candidate split preserves the displayed Monge
   inequality. If a later right endpoint had a smaller leftmost
   minimizing split, the inequality and optimality at both right
   endpoints would force equality and give the earlier endpoint
   the same smaller minimizer. Thus the leftmost minimizing split
   grows monotonically. Once the midpoint split is found, it
   bounds the candidate splits in both half ranges. The total
   number of split candidates at a recursion depth is
   :math:`O(d)`, since these ranges overlap only at their
   split endpoints.

.. prf:corollary:: Integer penalty certificates at a fixed budget
   :label: cor-finite-design-floor-penalty-integer

   With positive integer floors, the same Monge inequality holds
   when each group count is required to be an integer. If an
   integer penalty minimizer for :math:`\lambda>0` has total
   :math:`B`, it also minimizes risk among all feasible integer
   designs with total :math:`B`.

.. prf:proof::

   For an interval :math:`U`, let :math:`a=\lambda\sum_{i\in U}c_i/|U|`.
   The discrete difference of its penalty from count :math:`x` to
   :math:`x+1` is :math:`|U|(1-a/[x(x+1)])`.
   The smallest minimizing count is the first feasible integer
   with :math:`x(x+1)\ge a`. It grows monotonically with the floor
   and :math:`a`, and the objective is nonincreasing before it
   and nondecreasing after it. The two count choices in the Monge
   proof are integers and meet their floors, so those comparisons
   apply with these discrete monotonicities. At total :math:`B`
   the row term is constant and a smaller risk would strictly
   decrease the penalty.

For a feasible target :math:`\tau`, subtracting
:math:`\lambda\tau` from the minimum penalized value gives a
lower bound on the least feasible relaxed budget. This holds for
every nonnegative :math:`\lambda`, so the fixed-penalty calculation
can be used to certify lower bounds for the inverse search.

The bound can be strict even after optimizing the penalty. For
floors :math:`(1,1,1,3)`, coefficients :math:`(1,1,9,9)` and
two permitted counts, only the split after the third face is
feasible at totals from six through seven. The last count stays
at its floor because its unconstrained optimum at total
:math:`B` is :math:`3B/(\sqrt{33}+3)<3` on this interval.
The minimum risk is therefore :math:`33/(B-3)+3`, and target
:math:`45/4` has least relaxed budget seven. The feasible
budget-risk points :math:`(6,14)` and :math:`(8,8)` imply
that every penalty bound is at most

.. math::

   \sup_{\lambda\ge0}\min(6+11\lambda/4,\,8-13\lambda/4)
   =83/12.

Multiplying the floors and the counts by twelve divides the
risks by twelve. At target :math:`15/16`, the least integer
budget is then 84, achieved by counts :math:`(16,16,16,36)`.
Every penalty bound is at most 83 in this scaled problem.


Robust targets across evaluation profiles
-----------------------------------------

.. prf:proposition:: Exact budgets with interval-constrained point weights
   :label: prop-finite-design-robust-box-weights

   Let :math:`d\geq1` be the number of disjoint evaluated point cells, with
   scores :math:`r_i(n_i)=a_i/n_i`, coefficients :math:`a_i\geq0`,
   and integer floors :math:`p_i\geq1`. Suppose that the evaluation
   distribution satisfies :math:`\ell_i\leq w_i\leq u_i`,
   :math:`\sum_iw_i=1`, where :math:`0\leq\ell_i\leq u_i\leq1`
   and :math:`\sum_i\ell_i\leq1\leq\sum_i u_i`.
   Set :math:`C_i=u_i-\ell_i` and :math:`R=1-\sum_i\ell_i`.
   For each count vector its worst-case risk is

   .. math::

      \max_w \sum_i w_i r_i(n_i)
      =\min_{t\geq0}
       \left\{Rt+\sum_i\left[
       \ell_i r_i(n_i)+C_i(r_i(n_i)-t)_+\right]\right\}.

   Given a target :math:`\tau\geq0` and an allowance of :math:`K\geq0`
   integer rows above the floors, a minimum-total design, or
   infeasibility within the allowance, can be determined by testing

   .. math::

      \mathcal T_K=\{0\}\cup\left\{
      a_i/j \;:\; C_i>0,\quad p_i\leq j\leq p_i+K,\quad j\in\mathbb Z
      \right\}.

   For each :math:`t\in\mathcal T_K` take successive largest marginal
   decreases of the expression inside braces, starting from the floors.
   Stop at the first total meeting the target, or when the allowance
   is exhausted. Among the feasible results take the smallest total.

   Write :math:`w_i=\ell_i+x_i`, so :math:`0\leq x_i\leq C_i`
   and :math:`\sum_i x_i=R`. For any :math:`t\geq0`,
   :math:`x_i(r_i-t)\leq C_i(r_i-t)_+` gives the upper bound.
   To attain it when :math:`R>0`, fill the capacities in descending score
   order and take :math:`t` to be the score of the last filled or partially
   filled coordinate. All scores strictly greater than :math:`t` then
   use their full capacities and all scores strictly below :math:`t`
   use zero. If :math:`R=0`, take the maximum score among coordinates of
   positive capacity, or zero if there are none. In every case an
   attaining threshold belongs to :math:`\mathcal T_K` for a design
   within the allowance.

   For fixed :math:`t`, each function
   :math:`x\mapsto\ell_i a_i/x+C_i\max(a_i/x-t,0)` on :math:`x>0`
   is convex and nonincreasing. Its successive decreases at integer
   counts are thus nonnegative and nonincreasing. The largest available
   decrease at each step selects one of the largest remaining decreases
   across all coordinates, since each list is ordered. With any tie order
   the resulting prefix minimizes the expression at each total. Every
   candidate meeting the threshold expression also meets the robust
   target. Conversely, any minimum-total robust design within the
   allowance attains its worst-case expression at a tested threshold, so
   the search there reaches the target at a total no larger.

   For a positive target :math:`\tau`, a necessary integer
   floor on point :math:`i` is
   :math:`\max(p_i,\lceil a_iU_i/\tau\rceil)`, where
   :math:`U_i=\min(u_i,1-\sum_{j\ne i}\ell_j)` is the largest
   feasible weight of that point. A distribution attaining
   :math:`U_i` gives the lower bound
   :math:`a_iU_i/n_i` on the worst risk, since all other
   contributions are nonnegative. All the resulting floors
   are necessary simultaneously, even if different distributions
   attain their weights. Their increases can be debited from the
   additional-row allowance before the threshold search.

   These mandatory floors can be combined with a lower bound on a
   subset of points. If an admissible distribution assigns the
   same weight :math:`\rho` to all points in a nonempty subset :math:`S`
   with common coefficient :math:`a`, its contribution on that
   subset is at least :math:`a\rho |S|^2/\sum_{i\in S}n_i`
   by Cauchy--Schwarz. Thus the subset requires
   :math:`\lceil a\rho |S|^2/\tau\rceil` rows. Add the mandatory
   floors of the complementary points to obtain a bound on the
   total.
   When :math:`d\geq2`, all one-point complement bounds can also be added.
   Each point's count then occurs :math:`d-1` times, so dividing
   the sum of the complement bounds by :math:`d-1` and rounding up
   gives a further total lower bound.


   A zero-cost point can stay at its floor, as can a point with
   upper weight zero. Let :math:`P` be the remaining points.
   Their largest feasible total weight is
   :math:`M=\min(\sum_{i\in P}u_i,1-\sum_{i\notin P}\ell_i)`.
   Any feasible weight vector on :math:`P` with total below
   :math:`M` can be raised coordinatewise to total :math:`M`;
   the eliminated points can take the residual mass. Since the
   point scores are nonnegative, this can only increase the risk.
   If :math:`M=0`, the floors have zero risk. Otherwise divide
   the remaining weights and their bounds by :math:`M`, cap the
   resulting upper bounds at one, and multiply their risk
   coefficients by :math:`M`. The resulting problem uses the same
   extra-row allowance on :math:`P`.

For equal caps :math:`u_i=1/k` with integer :math:`1\leq k\leq d`
and zero lower bounds, the worst case is the mean of the :math:`k` largest point scores. The threshold
representation then has the form of the
`positive-part formula for expected shortfall <https://doi.org/10.21314/JOR.2000.038>`__.
The finite candidate set gives an exact integer-budget calculation
without listing the possible subsets of points. There are at most
:math:`1+d(K+1)` tested thresholds. A heap visits at most :math:`K`
marginal decreases at each threshold after building its initial
:math:`d` entries.

If all lower bounds vanish and each upper bound is zero or one,
the admissible distributions include a point mass at each allowed cell.
For a positive target, the optimal count on an allowed cell is
:math:`\max(p_i,\lceil a_i/\tau\rceil)`, and all other cells stay
at their floors. Compare this total directly with the allowance.


For equal point coefficients and heterogeneous weight intervals, a
balanced count vector at a fixed total has :math:`r` larger counts
:math:`m+1` and :math:`d-r` smaller counts :math:`m`. Let
:math:`A` be the set of smaller counts. The largest mass on
:math:`A` is :math:`\min(\sum_{i\in A}u_i,1-\sum_{i\notin A}\ell_i)`.
Minimizing this expression over the choice of :math:`A` reduces
to two sums. First reserve any larger counts forced by the floors.
A floor above :math:`m+1` or more than :math:`r` forced larger counts
makes a balanced witness unavailable. Among the remaining cells,
minimize the first sum by putting the :math:`d-r` smallest
upper bounds in :math:`A`. Minimize the second by leaving as many
of the largest lower bounds outside :math:`A` as there are unassigned
larger counts. Include the forced larger counts in the second sum.
The smaller of
these two minima gives the best balanced witness. If the uniform
weight vector is admissible and the common coefficient is :math:`a`,
Cauchy--Schwarz implies a total of at least
:math:`\lceil da/\tau\rceil` for target :math:`\tau>0`. A balanced
witness at that total certifies optimality when it meets the target
and obeys the floors. The exact integer budget inverse for the
uniform profile can strengthen this lower bound when equality in
Cauchy--Schwarz would require a noninteger common count.

If the box contains the uniform weights, it also contains the
symmetric sub-box :math:`[\max_i\ell_i,\min_i u_i]^d` intersected
with the probability simplex. For equal coefficients, its exact
floor-constrained budget gives a lower bound for the original box.
A feasible witness for the original box at that total certifies
optimality.

With unequal row floors, the uniform-profile minimizers at a fixed
total have base counts :math:`\max(p_i,m)`, where :math:`m` is the
largest common level whose base total fits. The leftover rows can
each go to a distinct index with :math:`p_i\leq m`. At each threshold,
choose the required number of those indices with the greatest
decrease in the separable positive-part objective. Testing the
base scores and the raised score :math:`a/(m+1)` attains the best
box risk over the tied uniform-profile minimizers.

For unequal positive coefficients :math:`a_i`, let
:math:`A=\sum_i a_i`. When the box admits the proportional weights
:math:`w_i=a_i/A`, Cauchy--Schwarz gives
:math:`\sum_i a_i^2/(A n_i)\geq A/\sum_i n_i`.
The exact integer budget inverse for this profile accounts for the floors.
If its witness also meets the worst-case box risk target, it attains the
minimum robust budget. In particular, proportional counts :math:`n_i=a_i/\tau`
provide such a witness whenever they are integers and respect the floors.

Suppose the common coefficient is positive and the uniform distribution
is admissible. If the target equals the minimum uniform-weight integer
risk at the given total with only the unit floors, every feasible robust
allocation must be balanced. The equality comparison uses that minimum
even when the actual floors are higher. Indeed, if two counts differ by at least two,
transferring a row from the larger to the smaller strictly decreases
the uniform risk, even when the comparison ignores floors. If the best
floor-feasible balanced assignment misses the target at this equality
case, the integer budget lower bound increases by one.


.. prf:corollary:: A closed form for identical point-weight intervals
   :label: cor-finite-design-robust-identical-weight-intervals

   Suppose every point has the same coefficient :math:`a>0`, floor
   :math:`p`, and probability interval :math:`[\ell,u]` with
   :math:`d\ell\leq1\leq du`. For a positive target :math:`\tau`,
   all floors are optimal if :math:`\tau\geq a/p`. Otherwise set

   .. math::

      m=\lfloor a/\tau\rfloor,\qquad
      \gamma=m\bigl((m+1)\tau/a-1\bigr).

   If :math:`\gamma=1`, the least total is :math:`dm`. If
   :math:`0\leq\gamma<1`, the least total is :math:`dm+r`, where

   .. math::

      r=\begin{cases}
         \lceil d-\gamma/u\rceil,&\ell=0,\\[2pt]
         \min\bigl(\lceil d-\gamma/u\rceil,
                   \lceil(1-\gamma)/\ell\rceil\bigr),&\ell>0.
      \end{cases}

   Assign :math:`m+1` rows to any :math:`r` points and :math:`m`
   rows to the others.

   The worst-case risk on positive real counts is convex because it
   is a maximum of nonnegative weighted sums of convex functions.
   Equal intervals and coefficients make it invariant under
   permutations. If two integer counts differ by at least two, moving
   one row from the higher to the lower count forms a convex combination
   of the old vector and its transposition on those coordinates.
   Thus the move never increases worst-case risk and does not violate
   the common floor. The sum of squared counts strictly decreases,
   so repeating these moves gives an optimal balanced vector at
   every total.

   At total :math:`dm+r`, with :math:`0\leq r\leq d`, the smaller
   counts have combined mass at most
   :math:`v_r=\min((d-r)u,1-r\ell)`. This bound is attained because
   the attainable masses of the smaller-count group are the
   intersection of :math:`[(d-r)\ell,(d-r)u]` and
   :math:`[1-ru,1-r\ell]`. The worst risk is
   :math:`a/(m+1)+av_r/[m(m+1)]`. A total below :math:`dm` has
   some counts less than :math:`m` in its balanced vector. Its
   worst-case risk is strictly above :math:`a/m` because the uniform
   distribution is admissible. The balanced vector at :math:`d(m+1)`
   meets the target; between these totals the condition is exactly
   :math:`v_r\leq\gamma`. At least one of the two upper bounds defining :math:`v_r` must
   be at most :math:`\gamma`. Solving for the first integer
   :math:`r` gives the formula.

The symmetry argument also applies to unequal floors. At a fixed
total, first find the largest integer :math:`m` for which
:math:`\sum_i\max(p_i,m)` is within that total. Give the remaining
rows to distinct points with :math:`p_i\leq m`. Call the resulting
vector :math:`b`. To reach it from any other feasible vector, transfer
a row from a coordinate above its entry of :math:`b` to one below its
entry. A recipient must be in the group with :math:`p_i\leq m`; its
current count is at most :math:`m`. A donor count is at least
:math:`m+1` and the transfer respects its floor. A difference of one
swaps the two counts, and a larger difference is a convex combination
with their transposition. Thus the risk never increases. The distance
to :math:`b` decreases at each transfer, so this gives an optimal
vector for the fixed total. Its risk is nonincreasing in the total,
and bisection finds the first total meeting the target. If the
floor-free closed-form counts already fit the floors after a
permutation, that total is optimal directly.


.. prf:proposition:: Continuous saddle allocation for interval-constrained point weights
   :label: prop-finite-design-box-weight-continuous-saddle

   Let all point coefficients :math:`a_i` and upper weight bounds
   :math:`u_i` be positive. Suppose
   :math:`0\leq\ell_i\leq u_i\leq1` and
   :math:`\sum_i\ell_i<1<\sum_i u_i`. Define
   :math:`\widehat w_i=\min(u_i,\max(\ell_i,a_i\lambda))`, where the
   common :math:`\lambda>0` gives :math:`\sum_i\widehat w_i=1`.
   Such a :math:`\lambda` exists by continuity and monotonicity of
   the sum. Put :math:`S=\sum_i\sqrt{a_i\widehat w_i}`. At any
   fixed total :math:`N>0`, the minimax risk over positive real
   counts summing to :math:`N` is :math:`S^2/N`, attained at

   .. math::

      \widehat n_i=N\frac{\sqrt{a_i\widehat w_i}}{S}.

   The same risk and witness apply to real floors :math:`p_i>0`
   whenever :math:`N\geq\max_i p_i S/\sqrt{a_i\widehat w_i}`.

   Set :math:`d_i=\sqrt{a_i/\widehat w_i}`. At a coordinate
   clipped to its lower bound, :math:`d_i\leq1/\sqrt{\lambda}`
   and :math:`w_i-\widehat w_i\geq0`. At a coordinate clipped to
   its upper bound the two inequalities reverse. Unclipped
   coordinates have :math:`d_i=1/\sqrt{\lambda}`, and a fixed
   interval has :math:`w_i-\widehat w_i=0`. Thus

   .. math::

      \sum_i d_i(w_i-\widehat w_i)
      =\sum_i (d_i-1/\sqrt{\lambda})(w_i-\widehat w_i)\leq0.

   At :math:`\widehat n`, the coefficient of :math:`w_i` in
   the risk is :math:`(S/N)d_i`. The inequality makes
   :math:`\widehat w` a maximizing admissible weight vector.
   For any positive real design of total :math:`N`,
   Cauchy--Schwarz gives

   .. math::

      \sum_i \frac{a_i\widehat w_i}{n_i}
      \;\geq\;\frac{(\sum_i\sqrt{a_i\widehat w_i})^2}{\sum_i n_i}
      =\frac{S^2}{N},

   with equality at :math:`\widehat n`. This supplies both
   inequalities for the saddle value. The floor condition follows
   by substituting the displayed count vector.

For a positive risk target :math:`\tau`, every robust integer
allocation therefore needs at least :math:`\lceil S^2/\tau\rceil`
rows. Let

.. math::

   N_0=\max\left(S^2/\tau,\max_i p_i S/\sqrt{a_i\widehat w_i}\right).

Rounding each count of the displayed allocation at :math:`N_0`
upwards preserves the target, since each chart score is
nonincreasing in its count. The rounded total is at most
:math:`\lceil N_0\rceil+d-1`, where :math:`d` is the number of
points. When :math:`S^2/\tau` is already large enough for the floors,
the upper and lower budget certificates differ by at most
:math:`d-1` rows.

For rational inputs, the maximizing weight vector is rational.
The sum of clipped weights is affine between the sorted breakpoints
:math:`\ell_i/a_i` and :math:`u_i/a_i`. Sweeping these breakpoints
locates a segment where the sum attains one and obtains a rational
:math:`\lambda` by linear interpolation. Flat portions at level one
give the same weight vector for every :math:`\lambda` on that portion.


.. prf:proposition:: A continuous saddle with binding row floors
   :label: prop-finite-design-box-weight-continuous-floors

   Let :math:`a_i,p_i>0`, and let :math:`W` be a nonempty
   probability box. At a prescribed real total
   :math:`N>\sum_i p_i`, choose :math:`\nu>0` and maximize
   :math:`\sum_i\phi_i(w_i;\nu)` over :math:`W`, where

   .. math::

      \phi_i(w_i;\nu)=
      \min_{n_i\geq p_i}\bigl(a_iw_i/n_i+\nu n_i\bigr)
      =\begin{cases}
          a_iw_i/p_i+\nu p_i,& a_iw_i\leq \nu p_i^2,\\[2pt]
          2\sqrt{\nu a_iw_i},&a_iw_i\geq \nu p_i^2.
        \end{cases}

   If :math:`w(\nu)` is any maximizer, set

   .. math::

      n_i(\nu)=\max\left(p_i,\sqrt{a_iw_i(\nu)/\nu}\right).

   The vector :math:`n(\nu)` is independent of the chosen
   maximizer. Some :math:`\nu>0` satisfies
   :math:`\sum_i n_i(\nu)=N`. At any such :math:`\nu`,
   :math:`(n(\nu),w(\nu))` is a saddle for the continuous robust
   allocation problem with floors.

   The displayed minimizer in :math:`n_i` follows by
   differentiation. Each :math:`\phi_i` is concave in :math:`w_i`,
   with an affine part up to :math:`\nu p_i^2/a_i` and a strictly
   concave part thereafter. The sum attains a maximum because
   :math:`W` is compact. If two maximizers differ in coordinate
   :math:`i` and either coordinate lies above that breakpoint, their
   midpoint strictly increases the objective. Hence coordinates
   that vary across maximizers always give the floor :math:`p_i`,
   so :math:`n(\nu)` is well defined.

   The vector :math:`n(\nu)` is continuous for :math:`\nu>0`.
   For any sequence of positive parameters approaching :math:`\nu`,
   a subsequence of their maximizing weights converges in :math:`W`.
   Its limit is maximizing at :math:`\nu` by continuity of
   :math:`\phi_i`. All such subsequences give the same induced counts,
   so the counts converge. For large :math:`\nu` all counts are at
   their floors. As :math:`\nu` decreases to zero some coordinate has
   weight at least :math:`1/d`, so the total counts tend to infinity.
   The intermediate value theorem gives a parameter attaining the
   required total.

   The derivative of :math:`\phi_i` with respect to weight equals
   :math:`a_i/n_i(\nu)` at the maximizing weight, including at
   the join of the two pieces. The first-order condition on the
   convex set :math:`W` gives

   .. math::

      \sum_i\frac{a_i}{n_i(\nu)}
         \bigl(w_i-w_i(\nu)\bigr)\leq0
      \qquad(w\in W).

   Thus :math:`w(\nu)` is a worst distribution for these counts.
   In the other direction, :math:`n(\nu)` minimizes the displayed
   sum of risk plus :math:`\nu\sum_i n_i`. The latter term
   is constant at total :math:`N`, so :math:`n(\nu)` minimizes
   the risk for :math:`w(\nu)`. This proves the saddle property.

At fixed :math:`\nu`, the weights can be determined with a common
mass multiplier :math:`\eta>0`. Maximize
:math:`\phi_i(w_i;\nu)-\eta w_i` over each interval and choose
:math:`\eta` so that the chosen weights sum to one.
If :math:`\eta>a_i/p_i`, choose :math:`\ell_i`. If
:math:`\eta<a_i/p_i`, clip :math:`\nu a_i/\eta^2` to the
interval. At equality the allowable coordinates form
:math:`[\ell_i,\max(\ell_i,\min(u_i,\nu p_i^2/a_i))]`.
The intervals in the equality case absorb any remaining mass.
This rule follows from the nonincreasing derivative of
:math:`\phi_i`. As :math:`\eta` grows, the sum of coordinate
maximizers decreases from the sum of the upper bounds to the sum of
the lower bounds. The equality intervals fill the jumps, yielding
a sum of one.

If all :math:`a_i` and all :math:`p_i` agree, the weights are
particularly simple. The clipped uniform vector
:math:`\widehat w_i=\min(u_i,\max(\ell_i,\lambda))` with total
one maximizes the fixed-:math:`\nu` objective for every
:math:`\nu>0`. All coordinates have the same nonincreasing
derivative function. Coordinates clipped to their lower bounds
have derivative at most the derivative at :math:`\lambda`;
coordinates clipped to upper bounds have derivative at least as
large. The first-order inequality follows by subtracting this
common derivative from every coordinate and using the fixed total
weight. The same worst distribution can therefore be used at
every real row budget with common coefficients and floors.


.. prf:corollary:: Interval-constrained weights for disjoint chart supports
   :label: cor-finite-design-robust-box-disjoint-charts

   Let the fitted faces of an evaluated chart :math:`j` form a
   block :math:`S_j` with risk
   :math:`g_j(n)=\sum_{i\in S_j}c_{ji}/n_i`, where the coefficients are
   nonnegative and the sets :math:`S_j` are nonempty and pairwise disjoint.
   Use integer floors :math:`p_i\geq1`, and put
   :math:`P_j=\sum_{i\in S_j}p_i`. For :math:`k\geq0`, define

   .. math::

      q_j(k)=\min_{\substack{n_i\geq p_i,\,n_i\in\mathbb Z\\
                            \sum_{i\in S_j}n_i=P_j+k}}
                 \sum_{i\in S_j}\frac{c_{ji}}{n_i}.

   Let the evaluation probabilities range over
   :math:`\ell_j\leq w_j\leq u_j` and :math:`\sum_jw_j=1`,
   under the feasibility assumptions of
   :prf:ref:`prop-finite-design-robust-box-weights`. Set
   :math:`C_j=u_j-\ell_j` and :math:`R=1-\sum_j\ell_j`. The
   least total meeting a robust target within :math:`K` extra rows
   is found by testing thresholds in

   .. math::

      \{0\}\cup\{q_j(k):C_j>0,\ 0\leq k\leq K,\ k\in\mathbb Z\}.

   At a fixed threshold :math:`t`, start each block at :math:`k_j=0`
   and repeatedly select the largest available decrease in
   :math:`\ell_j q_j(k_j)+C_j(q_j(k_j)-t)_+`. Meet the target when
   the sum of these terms plus :math:`Rt` is at most :math:`\tau`.
   Use the feasible threshold requiring the fewest rows and
   realize each block by its minimizing allocation. Faces outside
   the blocks stay at their floors.

   Fix the block totals. Because all admissible weights are nonnegative
   and the blocks are disjoint, minimizing each chart's risk
   simultaneously minimizes the entire vector of chart risks in
   coordinate order. The proof of
   :prf:ref:`prop-finite-design-robust-box-weights` applies to the new
   scores :math:`q_j(k_j)`. It gives the threshold formula and
   shows that an attaining threshold is in the displayed set.

   Inside a block the unrestricted marginal optimizer takes a prefix
   of nonincreasing gains, so :math:`q_j(k)` is nonincreasing with
   nonnegative, nonincreasing successive decreases. For fixed
   :math:`t`, the rescaling :math:`x\mapsto\ell_jx+C_j(x-t)_+` is
   convex and nondecreasing. The midpoint inequality for :math:`q_j`
   and these two properties give the midpoint inequality for the
   transformed sequence. Its successive decreases are therefore
   nonincreasing, and greedy allocation across blocks is exact at
   every total. Every allocation it certifies obeys the robust target.
   Conversely, a minimum feasible allocation supplies an attaining
   threshold, where greedy allocation can use no more rows.

If the bounds determine a single weight vector, multiply each
chart's coefficients by its fixed weight and solve one ordinary
target budget problem across the disjoint faces. If all lower bounds
are zero and the upper bounds are zero or one, the adversary can
concentrate its entire mass on any allowed chart. Each allowed
chart must meet the target independently. The minimum total sums
their local minima, the floors of excluded charts, and the floors
of any fitting faces outside all chart blocks. Charts with
zero upper weight always stay at their floors. If each retained chart
has a single face with positive risk coefficient, this reduces to the
point-budget problem from
:prf:ref:`prop-finite-design-robust-box-weights`.

A chart with zero risk at every count also stays at its floors.
Its admissible mass still matters. Apply the same weight projection
as for zero-risk points in the proposition, with each active
chart's entire coefficient vector scaled by the maximum mass
that can lie on the active charts. Before testing thresholds,
one may evaluate each chart's risk with the whole allowance.
Every feasible design gives each chart at most that many rows.
The resulting scores give a componentwise lower bound, and
their worst-case risk can rule out the allowance.

A positive coefficient chart with maximum admissible weight
:math:`\min(u_j,\ell_j+R)` must reach the target after weighting by
that maximum, regardless of the other charts. Add the minimum
required local totals to check the shared allowance. Starting
each chart at a minimizing allocation for its mandatory subtotal
preserves the subsequent optimal risks. Its consumed marginal
decreases are a prefix of the sorted decreases up to ties, and
can be extended by the usual largest-decrease rule.

The stated support condition concerns the fitting faces contributing
to each chart's risk. For example, distinct components of an assembled
space with disjoint control sets satisfy it if one evaluation chart
is chosen in each component.


.. prf:corollary:: Limiting candidate thresholds by residual weight capacity
   :label: cor-finite-design-robust-box-threshold-capacity

   In the box-constrained chart problem, suppose
   :math:`R=1-\sum_j\ell_j>0` and write
   :math:`C_j=u_j-\ell_j`. Let :math:`h` be the smallest positive
   integer for which the :math:`h` largest capacities sum to more
   than :math:`\sum_j C_j-R`. For a design with at most :math:`K`
   extra rows, write :math:`k_j` for the number of extra rows in a
   chart. At most :math:`h-1` charts can have
   :math:`k_j>\lfloor K/h\rfloor`. The other charts carry capacity
   at least :math:`R`. Since the chart scores are nonincreasing in
   their extra rows, a maximizing probability vector can use a
   threshold at least

   .. math::

      \min_{j:C_j>0}q_j\bigl(\lfloor K/h\rfloor\bigr).

   There are enough capacity units with risk at or above this
   lower bound to distribute all residual weight. Filling those
   units in descending risk order yields an attaining threshold
   at the score of the last filled or partially filled chart.

   For equal-coefficient point scores :math:`a/n_i` and floors
   :math:`p_i`, this argument bounds the attaining threshold
   count by :math:`\max_{i:C_i>0}p_i+\lfloor K/h\rfloor`.
   Intersect this count bound with each interval
   :math:`[p_i,p_i+K]` of a positive-capacity point. The union of
   those integer intervals gives all count values the exact
   search needs, with overlapping ranges listed only once.

.. prf:corollary:: Balanced extras for identical disjoint charts
   :label: cor-finite-design-symmetric-disjoint-chart-budgets

   In :prf:ref:`cor-finite-design-robust-box-disjoint-charts`,
   suppose the :math:`d` chart risk sequences coincide, with common
   function :math:`q(k)`. This holds when the coefficients and floors
   coincide up to permutation. Suppose the weight intervals are all
   :math:`[\ell,u]` after tightening by the unit-sum constraint.
   At total allowance :math:`K=dm+r` with
   :math:`0\leq r<d`, the smallest worst-case risk is

   .. math::

      q(m+1)+[q(m)-q(m+1)]\min((d-r)u,\,1-r\ell).

   Allocate :math:`m+1` extra rows to :math:`r` charts and
   :math:`m` to the others. Since this risk is nonincreasing in
   :math:`K`, bisection gives the first feasible extra-row total
   within any given allowance. Each trial evaluates at most two local
   marginal allocations.

   If two charts have extra counts :math:`s<t-1`, replace them
   by :math:`s+1,t-1`. At the new counts, a worst-case admissible
   distribution can place at least as much weight on the first
   chart as the second. Its score is at least as large, and the
   equal intervals permit swapping their weights. The score
   reduction on the first chart is at least the increase on the
   second by discrete convexity. For this maximizing distribution
   the transfer therefore cannot increase risk relative to the
   old counts, and the old worst-case risk is at least its risk
   under this same distribution. Repeating these transfers yields
   the balanced counts. The maximum total weight on the
   :math:`d-r` charts of score :math:`q(m)` is the minimum of
   their summed upper bound and the mass left by the others'
   lower bound, which gives the displayed formula.


.. prf:corollary:: Discrete-convex row splits for two disjoint charts
   :label: cor-finite-design-two-chart-convex-splits

   In :prf:ref:`cor-finite-design-robust-box-disjoint-charts`,
   suppose there are exactly two charts. The first weight ranges over
   :math:`[a,b]=[\max(\ell_1,1-u_2),\min(u_1,1-\ell_2)]`.
   At total extra rows :math:`K`, fix the first chart's extra
   count :math:`x`. The worst risk is the larger of the two
   endpoint values

   .. math::

      wq_1(x)+(1-w)q_2(K-x),\qquad w\in\{a,b\}.

   Both sequences are discretely convex as nonnegative sums of
   discretely convex local scores, including after reflecting the
   second chart's count. Their maximum is also discretely convex
   by the midpoint inequalities. Its first nonnegative successive
   difference gives a minimizing split by bisection, including
   a boundary minimum. Increasing :math:`K` cannot increase
   the best risk, since an extra row can be given to either
   chart. A second bisection therefore finds the minimum
   feasible total within the allowance.

   A fixed admissible distribution also supplies an integer lower
   bound from its single-profile budget. If a minimizing allocation
   for that distribution passes the worst-case box test, its total
   is optimal for the entire box. The same certificate works for any
   number of disjoint charts. One choice is to clip weights in
   proportion to the continuous chart coefficients
   :math:`(\sum_i\sqrt{c_{ji}})^2`. A positive rational
   approximation of these coefficients can select the weights,
   since the budget inverse and the final risk check use the
   selected admissible rational profile exactly.


.. prf:corollary:: Row splits between two classes of interchangeable charts
   :label: cor-finite-design-two-chart-classes

   Suppose the charts can be partitioned into two classes of sizes
   :math:`d_1,d_2`, with a common risk sequence and common weight interval
   within each class. Fix the total allowance :math:`K`. Within each class,
   the pairwise transfers in
   :prf:ref:`cor-finite-design-symmetric-disjoint-chart-budgets` apply
   with every other chart held fixed. Thus at any split :math:`x,K-x`
   of the allowance, balancing each class is optimal for that split.

   Put :math:`L=\operatorname{lcm}(d_1,d_2)`. On each residue
   :math:`x\bmod L`, the numbers of charts receiving the extra row
   above their class quotient stay constant. Their balanced counts
   are affine in the number of steps of size :math:`L`, with
   steps :math:`L/d_1` and :math:`-L/d_2` in the respective classes.
   Subsampling a discretely convex sequence at a fixed integer stride
   preserves discrete convexity. For each admissible weight vector the
   resulting weighted risk is therefore discretely convex on the
   residue, as is the maximum over the box. Search each residue by
   bisection and retain the best split. The optimal risk decreases
   weakly with :math:`K`, so the minimum feasible allowance can be
   found by searching up from an admissible fixed-profile lower bound.

   This search is used when the two class sizes have a small least
   common multiple. The case of two individual charts has :math:`L=1`
   and agrees with :prf:ref:`cor-finite-design-two-chart-convex-splits`.


.. prf:proposition:: Chart budget windows from a fixed evaluation profile
   :label: prop-finite-design-chart-budget-windows

   Let :math:`q_j(k)` be the minimum risk of chart :math:`j` with
   :math:`k` extra rows above its fitting floors. For one admissible
   weight vector :math:`w`, let :math:`b_j` be its optimal chart
   subtotals at total :math:`B=\sum_j b_j`. Write
   :math:`S=\sum_j w_j q_j(b_j)`. Let :math:`\lambda` be the largest next
   weighted marginal decrease. The greedy characterization implies that
   every selected marginal is at least :math:`\lambda` and every
   unselected marginal is at most :math:`\lambda`. Consequently each
   sequence

   .. math::

      E_j(k)=w_j[q_j(k)-q_j(b_j)]+\lambda(k-b_j)

   is nonnegative, discretely convex, and minimized at :math:`b_j`.
   A feasible robust design of total at most :math:`C` must satisfy

   .. math::

      \sum_j E_j(k_j)
      \le \tau-S+\lambda(C-B)=:\Delta.

   Indeed the weighted risk at that design is at most :math:`\tau`,
   and its total does not exceed :math:`C`. A negative :math:`\Delta`
   proves infeasibility. Otherwise bisection of :math:`E_j(k)\le\Delta`
   bounds the possible subtotal of each chart.

   The same supporting inequality gives weighted risk at least
   :math:`\tau-\Delta`. If
   :math:`(1-\alpha)w+\alpha e_j` is admissible for some
   :math:`0<\alpha\le1`, its constraint implies

   .. math::

      q_j(k_j)\le \tau+\frac{1-\alpha}{\alpha}\Delta.

   Inverting this chart target may further raise the necessary subtotal.
   These bounds only use admissible rational profiles and do not depend
   on the accuracy of an approximation used to select :math:`w`.
   With binding floors, first invert the target separately on each chart.
   The reciprocal of each chart's largest local rate
   :math:`c_{ji}/n_{ji}^2` gives a floor-sensitive scale for clipping
   the candidate weights. The resulting profile is tested with exact
   integer counts and the worst-case risk.

   To obtain a feasible upper budget, let :math:`Q` be the worst risk of
   a tentative design with positive chart risks :math:`s_j`. When
   :math:`0<\tau<Q`, independently attain chart risks at most
   :math:`s_j\tau/Q`. The resulting design is feasible by monotonicity
   and homogeneity of the maximum over weights. If it fits the row cap,
   search for an improvement below its budget. Local score tables need
   only cover the remaining subtotal intervals. The bounds can still
   leave a wide search when the fixed evaluation profile is weak.
   In that case merge the sorted local threshold sequences while
   evaluating scores on demand. This keeps one threshold cursor per
   chart and a bounded score cache. Using the smallest local risks
   across the remaining intervals gives a lower bound on each hinge
   objective. Above the smallest minimizer of that convex bound,
   the bound is nondecreasing. Stop the sorted threshold search when
   the bound exceeds the target. The bound is piecewise affine with
   breakpoints at the smallest available chart risks. Its sublevel
   interval can be found in one sorted pass and intersected with
   the chart threshold streams before requesting their scores.
   If the number of distinct remaining thresholds times the number
   of charts exceeds a separate search-work cutoff, continue refining
   the trial weights from the saved bisection interval. This cutoff
   also applies when the local score tables fit in memory.
   Each candidate still needs an exact integer budget check and
   an exact worst-case risk check.
   Keep the largest minimizer of the optimistic hinge as the lower
   threshold. Below it, every attainable hinge objective is
   nonincreasing because chart risks are at least their optimistic
   minima.
   The joint row cap can further raise the smallest threshold to check.
   For positive residual probability mass :math:`Q`, let :math:`h` be
   the first number of largest optional capacities whose sum exceeds the
   slack capacity :math:`\sum_j d_j-Q`. With at most :math:`B` extra
   rows available, at most :math:`h-1` charts receive more than
   :math:`\lfloor B/h\rfloor` extra rows. The other charts have
   enough optional capacity to fill :math:`Q`. The greedy threshold
   is therefore at least the smallest risk of a chart with positive
   optional capacity when given :math:`\lfloor B/h\rfloor` extra rows
   or its smaller local upper count.
   At target zero, finite counts are
   feasible exactly when all charts that can receive positive
   probability have zero risk.
   At any threshold the separable hinge risks have decreasing
   one-row gains. Binary searches in these sequences give the
   number of gains above a pivot and the score of the entire
   resulting prefix. The target selects the side of the pivot,
   and equal gains can be counted together. This handles large
   row increments without revisiting each row.


.. prf:remark:: Floor-constrained continuous profiles as trial weights

   For a fixed total and fixed evaluation weights, relaxing counts to
   real values gives :math:`n_{ji}=\max(p_{ji},h\sqrt{w_j c_{ji}})`
   with a common level :math:`h` chosen to match the budget when at
   least one weighted coefficient is positive. This follows by equating
   the marginal decreases on faces above their floors and keeping the
   others at their floors. If all weighted coefficients are zero, the
   weighted risk is zero for every feasible allocation.

   The minimum weighted risk at that budget is concave in the weights
   because it is an infimum of linear functions. Chart risks at a
   minimizing continuous design give a supergradient. Thus the risk
   difference of two charts is a directional supergradient for
   moving weight between them, allowing an approximate line search
   inside the weight box. A second search over the continuous budget
   selects trial weights near the robust target. Project the trial
   profile onto the exact rational weight intervals and the unit-sum
   constraint. The fixed-profile integer inverse and the exact
   worst-case risk test determine whether it certifies an optimum.


   The scalar level for a trial allocation can be found in one sweep
   through the sorted floor breakpoints. Write each positive-weight
   face's continuous count as :math:`\max(f_i,\lambda b_i)`, where
   :math:`f_i` is its floor and :math:`b_i>0` is its square-root
   coefficient. Let :math:`D=T-\sum_i f_i` be the available extra
   rows, with the sum including faces of zero weight. At :math:`D=0`,
   take the floors. If an unconstrained allocation on the
   positive-weight faces satisfies all their floors, it gives the
   level directly. When a floor binds, fixing that face at its floor
   lowers the level for the remaining faces, so the fixed face stays
   at its floor. The bounded trial retains these linear checks.
   When the refinement resumes, the checks can switch to a sorted
   sweep for cascading floors. Seed its ordered prefix with a
   remaining face of smallest breakpoint. On a nonempty prefix :math:`I` of the
   ordered breakpoints
   :math:`f_i/b_i`, the candidate level is
   :math:`(D+\sum_{i\in I} f_i)/\sum_{i\in I} b_i`. The next face
   enters the prefix exactly when that level exceeds its breakpoint.
   After entry the new level is a weighted average of the old level
   and the new breakpoint, so previous faces remain active. Faces
   with :math:`b_i=0` retain their floors. Repeated floor and coefficient
   pairs may be counted together with their multiplicity.


.. prf:corollary:: Forced evaluation weights from chart risk ranges
   :label: cor-finite-design-chart-score-order-weights

   Suppose every risk under the row cap is between :math:`a_j` and
   :math:`b_j` for chart :math:`j`. Write
   :math:`d_j=u_j-\ell_j` and :math:`\rho=1-\sum_j\ell_j`.
   The worst risk is unchanged, throughout this row cap, if the
   following coordinates are fixed in the probability box.

   * Fix :math:`w_j=\ell_j` when
     :math:`\sum_{i:a_i>b_j} d_i\ge\rho`.
   * Fix :math:`w_j=u_j` when
     :math:`\sum_{i:b_i\ge a_j} d_i\le\rho`.

   In the first case the charts that always have strictly greater risk
   can absorb all of the residual mass. They appear ahead of
   :math:`j` in every greedy fill. In the second case the residual mass
   covers the capacities of every chart that can precede or tie
   :math:`j`, including :math:`j` itself. Thus greedy maximizers
   satisfy all of the fixings simultaneously, including under ties.
   The smallest local risk with the entire remaining allowance gives
   a valid :math:`a_j`. The risk at the current fitting floors gives
   :math:`b_j`. Sorted endpoints and cumulative capacities suffice to
   evaluate the tests without enumerating the possible chart orderings.


.. prf:proposition:: A robust target budget for two faces
   :label: prop-finite-design-robust-two-face-target

   Let each profile in a finite nonempty collection specify
   nonnegative rational coefficients :math:`(a_j,b_j)` for
   the same two faces. Fix positive integer floors
   :math:`p_1,p_2` and a positive rational target :math:`\tau`.
   For total :math:`N\ge p_1+p_2`, the first count
   :math:`x` is admissible precisely when it belongs to the
   intersection of :math:`[p_1,N-p_2]` and one integer interval
   for each profile. The least admissible total can be found by
   binary search. Each step takes one integer square root per
   profile.

.. prf:proof::

   For :math:`0<x<N`, multiply the constraint
   :math:`a_j/x+b_j/(N-x)\le\tau` by :math:`x(N-x)`.
   After clearing denominators the result is

   .. math::

      A_jx^2+B_jx+C_j\le0,

   with positive integer :math:`A_j` and integer
   :math:`B_j,C_j`. If the discriminant
   :math:`\Delta_j=B_j^2-4A_jC_j` is negative, the interval
   is empty. Otherwise for integral :math:`x` the inequality
   is equivalent to

   .. math::

      -\lfloor\sqrt{\Delta_j}\rfloor
      \le 2A_jx+B_j
      \le \lfloor\sqrt{\Delta_j}\rfloor.

   Division and integer rounding give the endpoints, including
   equality at the target. The floors keep both denominators
   positive. Increasing either count decreases the risk of
   every profile, so an admissible total makes every larger
   total admissible. A finite upper bound is obtained by giving
   each face at least
   :math:`\max_j\lceil(a_j+b_j)/\tau\rceil`
   rows in addition to meeting its floor.

It is possible for every mixture of evaluation profiles to meet
the target at a budget that fails the robust constraint. Take
unit floors and profiles :math:`(1,0),(0,1)` at total three.
Every allocation has worst-profile risk one. For a mixture with
first-profile mass :math:`w`, the best risk is
:math:`\min((1+w)/2,1-w/2)\le3/4`. Thus a target of
:math:`3/4` meets every mixed-profile optimum at total three,
while a common allocation meeting both targets requires four
rows.

The reference
``tools.risk_research.robust_two_face_target.minimum_two_face_robust_counts``
returns an exact minimum-budget witness.

.. prf:proposition:: Robust budgets encode minimum vertex cover
   :label: prop-finite-design-robust-budget-vertex-cover

   Let :math:`G=(V,E)` be a finite simple graph with at least one
   edge. Use one isolated vertex chart for each :math:`v\in V`.
   For each edge :math:`\{u,v\}\in E`, prescribe an evaluation
   profile with mass :math:`1/2` on each endpoint and zero
   elsewhere. For any common target :math:`\tau\in[3/4,1)`, the
   least robust budget is

   .. math::

      |V|+\operatorname{vc}(G),

   where :math:`\operatorname{vc}(G)` is the minimum size of a
   vertex cover. This remains true when counts are limited to
   :math:`\{1,2\}`.

.. prf:proof::

   At an isolated vertex chart the risk is its evaluation mass
   divided by its repeat count, and every vertex needs one
   observation. For an edge profile the risk is
   :math:`1/(2n_u)+1/(2n_v)`. If both counts are one, its value
   is one and the constraint fails. If at least one count is
   two or more, its value is at most :math:`3/4`.
   Thus the set of vertices with counts exceeding one must be
   a vertex cover. Every such vertex costs at least one extra
   observation. Conversely, give two observations to each member
   of a minimum cover and one to every other vertex. This meets
   every profile at the claimed budget.

The construction uses normalized chart measures and unit floors.
The exact robust inverse for unrestricted numbers of faces and
profiles is NP-hard by the vertex-cover reduction
:cite:p:`karp1972reducibility`. For example, on five isolated
vertices with profiles indexed by a five-cycle, the robust minimum
budget is eight at target :math:`3/4`.


.. prf:corollary:: An exact polynomial algorithm for bipartite evaluation profiles
   :label: cor-finite-design-robust-bipartite-evaluation

   For the normalized edge profiles and target range of
   :prf:ref:`prop-finite-design-robust-budget-vertex-cover`,
   suppose the support graph is bipartite. A maximum matching
   and its alternating reachability sets give a minimum-budget
   design with counts one and two. Breadth-first augmenting
   paths give :math:`O(|V|(|V|+|E|))` graph operations.

.. prf:proof::

   A cover must contain at least one endpoint of each edge
   in a matching. Starting with an empty matching, search for
   paths from unmatched left vertices by following unmatched
   edges to the right and matched edges to the left. A reached
   unmatched right vertex terminates an augmenting path.
   Flipping its edges increases the matching size by one.

   When there is no such path, let :math:`Z_L,Z_R` be the sets
   reached on the left and right. The set
   :math:`(L\setminus Z_L)\cup Z_R` covers every edge.
   Indeed, when its left endpoint is reached, its right endpoint
   is also reached, either by an unmatched edge in the search
   or because the matched edge led to that left endpoint.
   Every reached right vertex is matched. Both endpoints of
   a matched edge are either reached together or unreached
   together, so the displayed cover contains exactly one endpoint
   of each matched edge. It also contains no unmatched vertices.
   Its size therefore equals the matching size, certifying
   that the cover is minimum. Give its vertices two rows each
   and give the remaining vertices one row each.

The reference
``tools.risk_research.robust_bipartite_evaluation.minimum_bipartite_evaluation_counts``
returns the minimum-budget counts from the graph of evaluation
profiles. It augments vertex-disjoint shortest paths in each
matching phase, giving :math:`O((|V|+|E|)\sqrt{|V|})` graph
operations by the
`Hopcroft–Karp bound <https://doi.org/10.1137/0202019>`__.

.. prf:corollary:: A finite work bound for bipartite rounding
   :label: cor-finite-design-matching-phase-work

   Let a bipartite deficit graph have :math:`v` vertices and :math:`e`
   edges. Let :math:`m` be any integer upper bound on its matching size,
   such as :math:`\lfloor v/2\rfloor`. Starting with the empty matching,
   a shortest-path blocking algorithm with one breadth-first search per
   phase needs at most

   .. math::

      b=p+\left\lfloor\frac{m}{p+1}\right\rfloor,
      \qquad p=\lfloor\sqrt m\rfloor,

   successful phases and one terminal search. Under the metering
   defined below, a reserve of :math:`b(3v+2e)+3v+e` suffices.

.. prf:proof::

   The shortest augmenting path length increases after each blocking
   phase by the Hopcroft–Karp phase lemma. Its lengths are odd, so after
   :math:`p` successful phases each remaining augmenting path uses at
   least :math:`p+1` edges from the other matching when the current
   matching is compared with a maximum one. Their symmetric difference
   has vertex-disjoint alternating components. The number of components
   that augment the current matching is at least the difference in
   matching sizes. These components therefore use at least
   :math:`p+1` distinct maximum-matching edges each. At most
   :math:`\lfloor m/(p+1)\rfloor` augmentations remain, and every
   successful phase takes at least one. If the search terminates before
   reaching :math:`p` successful phases, the same bound holds.

   Use one shared adjacency iterator per left vertex during the
   depth-first part of each phase. Breadth-first search examines each
   left incidence at most once, and the iterators examine each at most
   once more in the entire phase. There are :math:`e` left incidences.
   The meter charges one unit per examined incidence. It also charges
   :math:`|L|` for collecting the unmatched vertices on the left side
   :math:`L` and :math:`v` for initializing the distances, including
   assigning the roots distance zero. It charges another :math:`v` for
   preparing the shared iterators in a successful phase or :math:`|L|`
   for extracting the cover after the terminal search. This gives at
   most :math:`3v+2e` for each successful phase and :math:`3v+e` for
   the terminal phase.

The same reserve can be computed before a feasible half-integral
witness is available. Use upper bounds on :math:`v`, :math:`e`, and
:math:`m` from the support, since the deficit graph is a subgraph.
The phase bound and the per-phase estimates are nondecreasing in
these bounds.

.. prf:corollary:: A bounded exact algorithm for additional robust rows
   :label: cor-finite-design-robust-bounded-cover

   In the graph construction of
   :prf:ref:`prop-finite-design-robust-budget-vertex-cover`,
   feasibility with at most :math:`k` rows beyond the unit
   floors can be decided in :math:`O(2^k\operatorname{poly}(|V|+|E|))`
   time. A solution uses counts only one and two.

.. prf:proof::

   Keep a cover of the edges already removed and consider the
   remaining graph and remaining allowance :math:`k'`. A vertex
   with degree greater than :math:`k'` must be selected. Otherwise
   all its neighbors would be required. If a leaf is present, some
   optimum cover contains its neighbor. Replacing a selected leaf
   with that neighbor covers the only edge of the leaf and keeps
   the cover size. In each case, select the required vertex and
   delete its incident edges.

   Any matching gives a lower bound on the remaining cover size.
   If the allowance is smaller, the branch is infeasible. For an
   endpoint of a remaining edge, a cover selects that vertex or selects all
   its neighbors. Branch on the two possibilities, reducing the
   allowance in either branch by at least one. Stop successfully
   when no edges remain and fail when no rows remain with an edge
   still uncovered. Each node does polynomial work and the search
   depth is at most :math:`k` after forced selections are included.
   This proves the bound.

A maximal matching provides two initial bounds. Its size is a
lower bound, and its endpoints form a feasible cover. Search
these integer allowances to find the minimum. Disconnected
components can be solved independently because no edge crosses
between their vertex sets and their row costs add. The reference
``tools.risk_research.robust_bounded_cover.minimum_bounded_evaluation_counts``
returns the counts, including for nonbipartite graphs.

.. prf:corollary:: Exact robust budgets at every target under a perfect matching
   :label: cor-finite-design-robust-perfect-matching

   Consider the equal-edge profiles of
   :prf:ref:`prop-finite-design-robust-budget-vertex-cover`
   and any positive target :math:`\tau`. If the nonisolated
   support graph is bipartite and admits a perfect matching,
   the smallest budget is the number of isolated vertices plus
   the matching size times the smallest budget for one edge.
   On each nonisolated component, give the two parts the two
   counts of a minimum-budget edge design.

.. prf:proof::

   The perfect matching partitions the nonisolated vertices
   into disjoint edges. Each matched edge meets the same target
   and therefore uses at least the minimum edge budget. Each
   isolated vertex needs one row. Assign the two counts from
   any minimum-budget edge to the two parts of the graph.
   Every edge then meets the target and the lower bound is
   attained.

   At a fixed edge total the convex reciprocal risk is minimized
   by counts differing by at most one. The least feasible total
   is at least :math:`M=\max\{2,\lceil2/\tau\rceil\}`.
   If :math:`M` is even, equal counts already meet the target.
   If :math:`M` is odd, check the two adjacent counts at
   :math:`M`, then use equal counts at :math:`M+1` if needed.
   The latter always meet the target because
   :math:`2/(M+1)\le\tau`.

The reference
``tools.risk_research.robust_perfect_matching.minimum_matched_evaluation_counts``
checks the matching and returns the exact counts. For a four-cycle
and target :math:`7/12`, the minimum edge total is four, so the
robust budget is eight.

.. prf:proposition:: An exact cut formulation for bipartite robust edge targets
   :label: prop-finite-design-robust-bipartite-cut

   Consider the equal-edge evaluation profiles on isolated
   vertices and a positive common target :math:`\tau`.
   If their support graph is bipartite, the least integer
   budget can be obtained by a minimum cut in a directed
   graph of count thresholds. The construction is
   pseudopolynomial in a feasible budget bound.

.. prf:proof::

   At any nonisolated vertex the reciprocal of its count is
   strictly smaller than :math:`2\tau`, since the other
   endpoint contributes a positive reciprocal. Use lower
   count :math:`\ell=1+\lfloor1/(2\tau)\rfloor`.
   Reserve one row on an isolated vertex. A feasible upper
   total :math:`U` follows by giving all nonisolated vertices
   :math:`\max(1,\lceil1/\tau\rceil)` rows. Given lower
   counts :math:`\ell_v`, each count can be restricted to
   :math:`[\ell_v,h_v]` with
   :math:`h_v=\ell_v+U-\sum_w\ell_w`. An isolated vertex
   can instead keep upper count one.

   For a left vertex, place the threshold variable
   :math:`x_{u,k}=\boldsymbol{1}_{\{n_u\ge k\}}` on the
   source side exactly when it is true. For a right vertex
   use :math:`y_{v,k}=\boldsymbol{1}_{\{n_v<k\}}`.
   Only thresholds :math:`\ell_v<k\le h_v` need nodes,
   and other thresholds are constants. The implications
   :math:`x_{u,k+1}\Rightarrow x_{u,k}` and
   :math:`y_{v,k}\Rightarrow y_{v,k+1}` are enforced by
   directed arcs of prohibitive capacity. Any assignment
   respecting them corresponds to a count in each interval.

   On edge :math:`uv`, let
   :math:`r(k)=\lceil1/(2\tau-1/k)\rceil`.
   The required risk inequality holds if and only if for
   every integer :math:`k\in[\ell_u,h_u]`,

   .. math::

      y_{v,r(k)}\Rightarrow x_{u,k+1}.

   Indeed, when :math:`n_u=k` the implication is exactly
   :math:`n_v\ge r(k)`. When :math:`n_u<k` the constraint
   at its actual count is stronger because :math:`r(k)`
   decreases with :math:`k`; when :math:`n_u>k` the
   consequence is already true. Add a directed prohibitive
   arc for each nontrivial implication.

   A unit arc from each left threshold node to the sink
   charges one per true left threshold. A unit arc from the
   source to each right threshold node charges one per false
   right threshold. Their total cut capacity is exactly
   :math:`\sum_v(n_v-\ell_v)`. Set a prohibitive capacity
   larger than the number of threshold nodes. Some feasible
   count vector lies in the intervals, so a minimum cut
   crosses only unit arcs. Its counts attain the least
   budget. There are at most :math:`O(|V|U)` threshold nodes
   and :math:`O((|V|+|E|)U)` arcs.

The interval can be tightened on a nonisolated vertex :math:`v`
to the maximum of its floor and :math:`r(\ell_u)` over
neighbors :math:`u`. Once that count is reached, the incident
constraints hold at every neighboring count above its floor.
The exact reference
``tools.risk_research.robust_bipartite_cut.minimum_bipartite_edge_target_counts``
uses this tighter interval. At target :math:`3/5` a star with
seven leaves is optimally sampled with five rows at its center
and one at each leaf.

.. prf:corollary:: Weighted bipartite target constraints with individual floors
   :label: cor-finite-design-robust-weighted-bipartite-cut

   Let the floors be arbitrary positive integers and the
   coefficients nonnegative rationals. Each evaluation profile
   has at most two positive coefficients. Join the two faces
   of each profile with two positive coefficients, and suppose
   the support graph is bipartite. For a positive common target
   :math:`\tau`, the threshold cut of
   :prf:ref:`prop-finite-design-robust-bipartite-cut`
   still returns a least-budget design. Multiple weighted
   profiles may have the same two faces as their support.

.. prf:proof::

   A profile with one positive coefficient :math:`a` only
   raises that face's floor to at least :math:`\lceil a/\tau\rceil`.
   For a pair profile with coefficients :math:`(a,b)`, both
   positive, the first face needs more than :math:`a/\tau`
   rows since the other contribution is positive. The same
   argument gives a strict lower bound on the second face.
   Take the maximum of all these bounds and the given floor
   at each face. A feasible upper total is obtained by giving
   every face at least its new floor and at least
   :math:`\lceil(a+b)/\tau\rceil` for each incident pair
   profile.

   In the threshold implications for this profile, replace
   the required count by

   .. math::

      r_{a,b}(k)=\left\lceil\frac{b}{\tau-a/k}\right\rceil.

   Its denominator is positive at every permitted count and
   it is nonincreasing in :math:`k`. The same implication
   proof therefore applies to each profile. Using all its arcs
   imposes all constraints, including parallel profiles on the
   same two faces. The unit arcs and decoding of the minimum
   cut depend only on the floors and caps, so their objective
   is still the total number of rows.

.. prf:corollary:: Independent components of a threshold network
   :label: cor-finite-design-robust-cut-network-components

   After forming a threshold network, ignore the directions of
   the arcs joining nonterminal nodes and take their connected
   components. Give each component a copy of the two terminals
   and retain the initial capacities, including any prohibitive
   arcs to those terminals. The source-reachable side after a
   maximum flow in the whole network consists of the source and
   the union of the reachable nonterminal nodes after a maximum
   flow in each component. This includes the case of zero
   nonterminal components. Decoding this side gives the same
   count vector with the original labels and orientation.

.. prf:proof::

   Each arc involving a nonterminal is charged within its
   component. The total cut cost is the sum of these component
   costs plus the capacity of any direct source-to-sink arc,
   which is constant over all cuts. Thus a cut is optimal exactly
   when its restriction to each component is optimal. If there
   are no nonterminal nodes, the source alone is the only
   possible source side.

   For any maximum flow, every minimum cut has zero residual
   capacity from its source side to its sink side. Consequently
   each minimum source side contains the residual nodes reachable
   from the source. The reachable side is itself a minimum cut,
   so it is the unique inclusion-minimal minimum source side.
   Adding the source to the union of the reachable nonterminals
   in those least component sides therefore gives the least side
   in the whole network.

The implementation splits the constructed graph after fixing
labels, threshold orientations and capacities. It partitions
terminal arcs in one pass and also applies the split to the
network in :prf:ref:`prop-finite-design-bipartite-chart-block-cut`.

.. prf:corollary:: Removing redundant count thresholds from the robust cut
   :label: cor-finite-design-robust-cut-breakpoints

   In the weighted bipartite cut, each face needs only its floor
   and the first integer counts where an incident required-count
   function changes on its neighbor's feasible count interval.
   Replacing the intervening thresholds by arcs with their
   exact count increments preserves the minimum budget.

.. prf:proof::

   Clip each required count to the interval from the neighbor's
   floor through one above its cap. All requirements below the
   floor are equivalent, and all requirements above the cap are
   infeasible for that neighbor. For a face, collect its floor
   and every drop of any clipped incident requirement. Lower
   its current count to the most recent retained count. Each
   incident constraint is unchanged for every neighboring count
   in its interval. Repeat this operation at each face to obtain
   an allocation using the retained counts with no increase
   in budget or risk beyond the target. Since the retained
   allocations are a subset of the original ones, both minima
   agree.

   Given a clipped requirement :math:`r` above the neighbor's
   floor, its next drop occurs at the first later integer count
   :math:`k` with :math:`b/(\tau-a/k)\le r-1`. When
   :math:`\tau-b/(r-1)>0`, solve this inequality as
   :math:`k\ge\lceil a/(\tau-b/(r-1))\rceil`. Otherwise
   no later drop exists. This enumerates breakpoints without
   visiting intervening integer counts.

   The threshold implications are enforced at each retained
   left count. A required right count is mapped to the first
   retained right count at or above it. Replace each unit
   objective arc by an arc whose cost is the difference
   between adjacent retained counts. The objectives telescope
   to the total rows above the floors. As before, choose the
   capacity of an implication arc larger than the total of
   all finite objective costs.

The improvement depends on the number of changes in the clipped
requirements. For example, let :math:`M\ge2` and a star have at
least two leaves. Give each edge profile center weight
:math:`1-M^{-3}`, leaf weight :math:`M^{-3}`, and target
:math:`1/M`. The center needs at least :math:`M` rows. With
exactly :math:`M` center rows every leaf needs :math:`M` rows.
With :math:`M+1` center rows one per leaf suffices. The compressed
cut retains only the first two effective counts per incident
profile in this example, even when :math:`M` is very large.



.. prf:proposition:: Robust interval budgets from one extra row per profile
   :label: prop-finite-design-robust-interval-cover

   For each evaluation profile :math:`j`, let :math:`g_j`
   be its risk at the integer floors :math:`p_i\ge1` minus
   the positive common target. Suppose the faces have a fixed
   order. For every profile with :math:`g_j>0`, assume its
   positive coefficient support is an interval in that order
   and each member :math:`i` satisfies

   .. math::

      \frac{c_{ji}}{p_i(p_i+1)}\ge g_j.

   The minimum budget is the floor total plus the minimum
   number of faces hitting all these intervals. Choosing the
   right endpoint of the earliest-ending uncovered interval
   at each step gives an exact minimum.

.. prf:proof::

   A binding profile requires some extra row on its support,
   since rows elsewhere leave its baseline risk unchanged.
   Conversely, the assumed marginal reduction makes one
   extra row on any supporting face sufficient. The set of
   faces given extra rows must therefore hit every support.
   Assign one extra row to each face in any hitting set to
   obtain a corresponding feasible allocation of the same
   extra-row budget.

   Let an earliest-ending interval have right endpoint
   :math:`r`. An optimum hitting set contains some point
   :math:`x\le r` in that interval. Every remaining interval
   containing :math:`x` has left endpoint at most
   :math:`x\le r` and right endpoint at least :math:`r`.
   Replacing :math:`x` by :math:`r` retains coverage and
   gives an optimum containing the greedy choice. Remove
   the covered intervals and repeat.

For example, take unit floors on seven isolated faces and
two uniform profiles with supports :math:`\{1,2,3,4\}`
and :math:`\{4,5,6,7\}`. At target :math:`7/8`, just
one extra row is needed, on face four. The reference
``tools.risk_research.robust_interval_cover.minimum_interval_robust_counts``
checks the marginal condition in rational arithmetic.

.. prf:corollary:: Vertex covers for weighted pair targets
   :label: cor-finite-design-robust-weighted-pair-cover

   Allow each evaluation profile its own positive target
   :math:`\tau_j`. Discard profiles meeting their targets at
   the floors. Suppose every binding profile has exactly two
   positive coefficients and satisfies the one-row marginal
   condition of :prf:ref:`prop-finite-design-robust-interval-cover`
   at both endpoints. The least total budget is the sum of the
   floors plus the size of a minimum vertex cover in the graph
   of binding pairs. The same cover can certify profiles with
   unequal weights and faces with unequal floors.

.. prf:proof::

   An allocation meeting every profile has some count above
   its floor at an endpoint of each binding pair. The faces
   with raised counts therefore form a vertex cover, and
   each costs at least one extra row. Conversely, taking
   one additional row on each face of a minimum cover
   satisfies the one-row condition for every binding pair.
   All other profiles retain feasibility by monotonicity.
   The minimum-cover algorithms and certificates apply to
   this graph without further conditions on the coefficients.

For any family with individual targets, replacing the coefficient
vector of profile :math:`j` by :math:`c_j/\tau_j` gives the
equivalent common target one. This rescaling leaves the positive
supports and all one-row conditions unchanged. It also lets a
weighted threshold cut use one target while keeping the relative
scale of each profile.

.. prf:proposition:: Exact robust search with a bounded number of extra rows
   :label: prop-finite-design-robust-bounded-profiles

   Let each evaluation profile have nonnegative coefficients
   and its own positive target. Let :math:`s` bound the positive
   support size of any profile. Given an allowance of :math:`k`
   rows above the control floors, one can find a minimum-budget
   feasible allocation within that allowance or certify that
   none exists. For :math:`s\ge2` the search visits
   :math:`O(s^k)` states with polynomial work per state.

.. prf:proof::

   Absorb unary targets into the floors and deduct their
   required additions from the allowance. All remaining
   profiles that already meet their targets stay feasible
   as counts grow. At any subsequent count vector, choose
   a violated profile and branch by adding one row at a face
   in its positive support. Every feasible extension raises
   at least one of these counts. The branch that adds one
   row at such a face remains coordinatewise below that
   extension. Induction on the remaining allowance therefore
   preserves a path to a feasible extension if one exists.

   A violated profile with excess :math:`g>0` and largest
   next marginal reduction :math:`\Delta` needs at least
   :math:`\lceil g/\Delta\rceil` more rows. Every later
   gain is at most :math:`\Delta` by diminishing returns.
   A state can be discarded if this lower bound exceeds
   the remaining allowance. Each retained branch adds one
   row; its depth is at most :math:`k` and its branching
   factor at most :math:`s`. After finding a feasible
   total, only strictly smaller totals need be searched.
   The reference
   ``tools.risk_research.robust_bounded_profiles.minimum_bounded_robust_counts``
   also discards count vectors that have already been visited.

.. prf:proposition:: Continuous dual certificates for simultaneous risk targets
   :label: prop-finite-design-robust-dual-budget

   Let there be finitely many risk profiles
   :math:`R_j(x)=\sum_i c_{ji}/x_i` with :math:`c_{ji}\ge0`,
   positive integer floors :math:`p_i`, and positive targets
   :math:`\tau_j`. Let :math:`B_*` be the minimum real
   total satisfying every target and the floors. Then

   .. math::

      B_*=\max_{\lambda\ge0}\left[
      \sum_i\min_{x\ge p_i}\left(x+
           \frac{\sum_j\lambda_jc_{ji}}{x}\right)
      -\sum_j\lambda_j\tau_j\right].

   The one-face minimum for :math:`a_i=\sum_j\lambda_jc_{ji}`
   occurs at :math:`\max(p_i,\sqrt{a_i})`. Rounding the
   component counts of a real optimum up gives a feasible
   integer total at most :math:`\lceil B_*\rceil+d-1` for
   :math:`d\ge1` faces.

.. prf:proof::

   Consider the set of upper bounds :math:`(B,r_1,\ldots,r_m)`
   attained by some real count vector above the floors, with
   total at most :math:`B` and profile risks at most
   :math:`r_j`. It is convex by convexity of the reciprocal
   functions. It is closed because a convergent family of upper
   bounds gives uniformly bounded counts above the floors, and
   any convergent subsequence of their witnesses preserves the
   inequalities. The point :math:`(B_*,\tau_1,\ldots,\tau_m)`
   belongs to its boundary, since reducing the first coordinate
   while holding the others fixed makes it infeasible.

   Take a nonzero supporting normal pointing into the set.
   All its coordinates are nonnegative by upward closure.
   Its first coordinate is positive because choosing sufficiently
   large counts gives strict slack in every risk target.
   Divide by the first coordinate and call the remaining
   coordinates :math:`\lambda_j`. The supporting inequality
   then says the displayed penalized infimum is at least
   :math:`B_*`. Every nonnegative multiplier gives the
   opposite bound by evaluation at a feasible optimum.
   Minimization separates over faces.

   Rounding each count up preserves every target by
   monotonicity. The total increases by strictly less than
   :math:`d`, giving the integer bound. The bound is sharp
   with one unit-mass profile per face, unit floors, and
   common target :math:`d/(d+1)` for :math:`d\ge2`.
   In that case the real total is :math:`d+1` and every
   integer count must be at least two.

The reference
``tools.risk_research.robust_dual_budget.robust_budget_dual_lower_bound``
rounds a dyadic lower enclosure of the radical terms outward.
Any supplied rational vector of nonnegative multipliers thus
gives a certified integer lower bound.

.. prf:corollary:: Exact inverse budgets for disjoint binding profiles
   :label: cor-finite-design-robust-disjoint-profiles

   Omit every profile whose floor risk already meets its
   target. If the remaining positive supports are disjoint,
   the robust minimum is the sum of the exact unrestricted
   target budgets on those supports and the floors outside them.

.. prf:proof::

   Every feasible design solves the individual target problem
   on each disjoint support, yielding the sum as a lower bound.
   Concatenate the minimum-budget solutions there and leave all
   other faces at their floors. Omitted profiles still meet their
   targets because no count decreases. This attains the sum.

The exact reference
``tools.risk_research.robust_dual_budget.minimum_disjoint_robust_counts``
returns this concatenated count vector.

More generally, join two faces whenever they both belong to the
positive support of a binding profile. Every binding profile then
lies in one connected component of this graph. Projecting a
feasible design onto each component gives a feasible local design,
so its budget is at least the sum of the local minima. Conversely,
combining local minimizers attains that sum. Unused faces can stay
at their floors. Different components can therefore use different
exact solvers, even when the full set of profiles does not meet
the assumptions of any one solver.

.. prf:proposition:: Exact inverse budgets for profiles sharing one face
   :label: prop-finite-design-robust-shared-face

   Absorb a profile supported on one face into that face's floor,
   then discard every profile that meets its target at the floors. Suppose
   the remaining positive supports are disjoint after removing one
   shared face. Let :math:`x` be the shared count. A profile with
   shared weight :math:`a_j`, target :math:`\tau_j`, and a nonempty
   private support has private target :math:`\tau_j-a_j/x`.
   The least total budget for this :math:`x` is the sum of
   :math:`x`, the individual least private budgets, and the floors
   outside all supports. To minimize this sum, it suffices to
   visit the smallest feasible :math:`x` and successive decreases
   of any private budget.

.. prf:proof::

   With the shared count fixed, the private counts can be
   optimized independently. The first feasible shared count is
   the least integer meeting its augmented floor and every strict bound
   :math:`x>a_j/\tau_j` for a profile with positive private weights.
   Private budgets are nonincreasing once the shared count is feasible.
   On an integer interval where they are constant, the total is
   strictly increasing.

   Let :math:`b_j` be a current private budget above the sum of its
   floors, and write :math:`R_j(b_j-1)` for the minimum risk with
   one fewer private row. A decrease first occurs at
   :math:`\lceil a_j/(\tau_j-R_j(b_j-1))\rceil` when
   :math:`a_j>0` and the denominator is positive. All smaller
   values of :math:`x` fail even at :math:`b_j-1`, which is at
   least as good as every smaller private budget. Otherwise the
   private budget cannot decrease. The minimum of these next
   values gives the first point at which the total can improve.
   If :math:`x` plus all nonshared floors has reached the best
   total already found, every later point also fails to improve.

   The scan can start closer to the minimum. For each coupled
   private block, let :math:`P_j` be its floor sum and let
   :math:`A_j` be any nonnegative lower bound on the square
   of its coefficient root sum. By Cauchy–Schwarz, a total
   lower bound at fixed :math:`x` is

   .. math::

      L(x)=x+C+\sum_j\max\left(P_j,
                 \frac{A_j}{\tau_j-a_j/x}\right),

   where :math:`C` is the contribution of all other faces
   and independent profiles. Each ratio is proportional to
   :math:`x/(\tau_j x-a_j)`, convex on this domain.
   Taking a maximum with a constant preserves convexity.
   Thus the discrete forward differences of :math:`L`
   are nondecreasing and a minimizing integer can be found
   by bisection in the interval admitted by any feasible
   budget. At a feasible incumbent total :math:`B`, only
   integers with :math:`L(x)\le B-1` can improve it. This
   convex sublevel set is an interval, whose left endpoint
   can be found by bisection before scanning breakpoints.
   The ceiling of the minimum relaxed budget still certifies
   optimality if a later candidate reaches it.
   Dyadic lower enclosures for the root sums preserve
   the lower bound and allow these comparisons to use
   rational arithmetic.

   A tighter bound replaces each private coefficient by the
   square of a rational lower enclosure for its root and
   then minimizes the continuous private budget with all
   floors imposed. For the new coefficients, the active
   counts are proportional to their rational roots. Sorting
   the activation thresholds :math:`p_i/\sqrt{c_i'}` gives
   the budget by rational arithmetic at any rational
   :math:`x`. The resulting budget function is convex in
   :math:`x`, since its epigraph is the projection of the
   convex constraints
   :math:`a_j/x+\sum_i c_i'/n_i\le\tau_j`,
   :math:`n_i\ge p_i` and the linear row budget. Thus the
   same bisection and sublevel argument applies to this
   floor-aware bound.

.. prf:corollary:: Skipping shared counts that cannot fit a total cap
   :label: cor-finite-design-robust-shared-face-total-cap

   After applying the unary floors and allocating disjoint
   profiles, suppose the remaining binding profiles share only
   one fitted face. Let its count be :math:`x` and let
   :math:`P` be the sum of all other floors. For a total cap
   :math:`B`, the floors rule out every count with
   :math:`x+P>B`. For :math:`x+P\leq B`, each private block can
   use at most its floor total plus :math:`B-x-P` rows above
   those floors.

   For profile :math:`j`, denote the least private risk at
   that maximum private budget by :math:`q_j`. Let
   :math:`a_j>0` be its shared coefficient and :math:`\tau_j`
   its target. If :math:`q_j\geq\tau_j`, there is no feasible
   shared count at least :math:`x` under the cap. Otherwise every
   feasible shared count at least :math:`x` is at least

   .. math::

      \left\lceil\frac{a_j}{\tau_j-q_j}\right\rceil.

   For a later count :math:`y\geq x`, the private budget can
   only decrease, so the private risk is at least :math:`q_j`.
   The claimed condition is obtained by imposing
   :math:`a_j/y+q_j\leq\tau_j`. When a block passes this test
   at the current count, its maximum private budget supplies a
   proven upper bound for the ordinary exact budget inverse.
   These checks therefore allow the search to skip an infeasible
   interval, or terminate, before solving any private problem
   above the total cap.

   If only one binding profile uses the designated face, its
   whole support is an independent block and the direct capped
   budget inverse applies.

   The convex joint lower bound from
   :prf:ref:`prop-finite-design-robust-shared-face` can first reject
   a total cap that is too small for the private blocks together.
   Bisection on its feasible interval also rules out a prefix of
   shared counts before the exact private checks.
   On the increasing side of the convex bound, bisection
   also gives the last shared count that can satisfy the cap.
   The search checks the minimizer of the relaxation first.
   A feasible incumbent lowers the cap and the convex sublevel
   interval can be narrowed again before checking more plateaus.

   For many blocks, a cheaper joint bound uses only two rational
   aggregates. Put :math:`s_j=(\sum_i c_{ji})/\tau_j`,
   :math:`b_j=a_j/\tau_j`, :math:`S=\sum_j s_j`, and
   :math:`\bar b=\sum_j s_j b_j/S`. Since
   :math:`(\sum_i\sqrt{c_{ji}})^2\geq\sum_i c_{ji}`, the
   relaxed private total is at least
   :math:`\sum_j s_j x/(x-b_j)`.
   Jensen's inequality in :math:`b_j` gives the lower bound
   :math:`Sx/(x-\bar b)`. Taking its maximum with the summed
   private floors preserves convexity. Adding the other rows
   supplies a joint cap certificate without summing a distinct
   rational function for each block at every trial. If its
   candidate interval is wide, the floor-aware bound tightens
   the interval before exact enumeration.


   A residue certificate on the :math:`d\geq2` private block
   totals can reject additional shared counts. Let :math:`B` be
   the cap after subtracting fixed rows outside the private blocks
   and the shared face. Write :math:`f_j(x)` for a convex lower
   bound on the necessary private total in block :math:`j`, such
   as the floor-aware continuous bound above. For a one-face block
   use :math:`f_j(x)=\max(p_j,c_j/(\tau_j-a_j/x))`.
   Any unused rows can be added to the private faces. At fixed
   :math:`x`, the private block totals can therefore be required to sum
   to :math:`B-x`. Choose nonnegative integers :math:`h_j` with
   sum :math:`D>0`. The integers :math:`z_j=D n_j-h_j(B-x)`
   must sum to zero, be congruent to :math:`h_j(x-B)` modulo
   :math:`D`, and be at least :math:`D f_j(x)-h_j(B-x)`.
   Minimize each of these convex lower bounds over the current
   shared-count interval and round up. For each residue class of
   :math:`x`, round each lower bound further to the required
   congruence class of :math:`z_j`. A positive sum rules out that
   entire class. When an incumbent lowers the cap, recompute the
   bound on the narrower interval. Equal shares use :math:`D=d`
   and :math:`h_j=1`. When the blocks have unequal budget demands,
   shares close to their relative relaxed row totals can tighten
   this certificate.


.. prf:corollary:: Probability-weight reductions on overlapping chart supports
   :label: cor-finite-design-overlapping-chart-weight-reductions

   Let chart :math:`j` have risk
   :math:`g_j(n)=\sum_i c_{ji}/n_i` on a common set of fitted faces.
   The coefficients are nonnegative and the counts have positive
   integer floors. For a zero target, the floors are optimal if
   every chart that can receive positive weight has zero coefficients.
   Otherwise no finite row count can attain zero. For a positive
   target, if the intervals fix the weights to :math:`w`,
   use the combined coefficients :math:`\sum_j w_j c_{ji}` in
   the single-profile budget inverse.

   If the feasible weight set consists exactly of all distributions
   supported on a set of charts, the robust target is equivalent to
   requiring that every chart in that set meet the target. The maximum over the probability simplex
   is the largest of the chart risks because each point mass is
   admissible. With binding profiles that share only one fitted
   face, :prf:ref:`cor-finite-design-robust-shared-face-total-cap`
   gives the exact solution within a row cap, including unary
   constraints and disjoint fitting supports.

   If exactly two charts have positive upper weight, test the two
   endpoints of the first chart's admissible weight interval. Each
   endpoint defines a fixed weighted sum of the chart coefficients.
   Since risk at any fixed design is affine in the weight, both
   resulting profile targets are equivalent to the entire box
   constraint, even when the fitting supports overlap. The capped
   profile search can solve these two targets on the original
   fitting faces and original row floors. When both targets together
   use two fitting faces, the two-face inverse applies directly.
   An endpoint dominated coefficientwise by the other adds no
   constraint, so its budget can be computed from the dominating
   profile alone.
   Otherwise each endpoint and their mean give lower bounds.
   The minimizing allocation for any of these fixed profiles
   certifies the robust budget if it also meets both endpoints.
   More generally, any convex combination of the endpoints
   gives a lower bound. At a fixed integer budget, the minimum
   combined risk is concave in the mixture weight. The difference
   of the two endpoint risks at a minimizing design is a
   supergradient. Bisection can use that difference to choose
   another candidate mixture, which is then checked at its own
   minimum budget.
   Use the largest certified lower budget to select the next
   mixture. This keeps the choice close to the relevant allocation
   when the row cap is loose and some floors bind.
   At a positive marginal cutoff, each face contributes at most one
   tied gain since its positive reciprocal-risk gains strictly decrease.
   Fix every gain above the cutoff and remove the chosen ties. The
   remaining rows may be assigned to any subset of the tied faces of the
   prescribed cardinality, preserving the mixture risk and row total.
   Each candidate face has two endpoint gains. Their mixture is the
   cutoff, so ordering by the first gain from smallest to largest puts
   the second in the opposite order, with ties resolved by the other
   gain. This also holds when the mixture is either endpoint.
   The largest attainable gain at each endpoint bounds the search over
   subsets. Identical gain pairs can be considered by multiplicity.
   When both mixture weights are positive and the rational
   first-endpoint gains are distinct, their differences
   from one reference gain generate a one-dimensional lattice.
   Sums of a fixed number of gains lie in the corresponding
   translated lattice. The second endpoint bounds those sums
   from above through the common mixture gain. An admissible
   interval missing the lattice eliminates the tied optima.
   Repeat this test on the remaining gains after deciding the
   multiplicity of an extreme gain. A few outlying gains may make the
   full lattice finer than the lattice of the remaining gains.
   A subset certifies the minimum if it supplies the remaining risk
   reduction at both endpoints.

   When the tied optima fail, a mixture optimum :math:`b` still bounds
   any robust design of total at most :math:`C`. Let :math:`S` be the
   mixture risk at :math:`b` and let :math:`\lambda` be the last chosen
   marginal gain. The unselected gains are at most :math:`\lambda`.
   For each face with mixture coefficient :math:`m_i`, the nonnegative
   excess

   .. math::

      E_i(k)=m_i/k-m_i/b_i+\lambda(k-b_i)

   is nonincreasing up to :math:`b_i`. A feasible robust allocation has
   :math:`\sum_i E_i(n_i)\le\tau-S+\lambda(C-\sum_i b_i)`. Thus lower
   counts can be discarded by bisection before testing the endpoints
   together. The solver starts at the certified mixture budget and
   expands toward the row cap as needed.
   For a fixed total, transferring :math:`t` rows between two faces
   leaves each endpoint risk as a sum of a constant and two convex
   reciprocal functions of :math:`t`. Their maximum is convex, so
   adjacent integer comparisons locate its minimizer by bisection.
   A feasible transfer at the certified lower total proves optimality
   even when the transfer changes the mixture risk.

   Endpoint-specific tangent inequalities can further narrow the
   count ranges. At any positive reference count :math:`b_i`,
   :math:`c_{ji}/n_i\ge c_{ji}(2b_i-n_i)/b_i^2`. With
   necessary floors :math:`f_i` and additional allowance
   :math:`A=C-\sum_i f_i`, the weighted increments at an endpoint
   must be at least the tangent risk at the floors minus the target.
   For a fixed increment :math:`u_i=n_i-f_i`, the contribution from
   all other increments is at most
   :math:`(A-u_i)\max_{k\ne i}c_{jk}/b_k^2`. This affine bound gives
   integer lower or upper limits for :math:`u_i`. Incompatible limits
   from the endpoints certify infeasibility. If the upper limits
   sum to fewer rows than :math:`C`, infeasibility also follows because
   a feasible allocation can be extended to total :math:`C`.
   For a fixed total, suppose the two tangent slope vectors satisfy
   :math:`g_{2i}=a-bg_{1i}` for all faces with :math:`b>0`.
   Then the endpoint inequalities give lower and upper bounds on
   :math:`\sum_i g_{1i}(n_i-b_i)`, where :math:`b_i` are the
   reference counts. The count differences sum to
   :math:`C-\sum_i b_i`, so these weighted sums lie on the
   rational lattice generated by differences of the first slope
   vector, translated by that total difference times one slope.
   If the necessary interval misses this lattice, the cap is
   infeasible. Any positive reference counts give valid tangents.
   For nearly affine slope vectors, widen the upper bound by
   the largest possible residual contribution under the current
   floors and row cap. That contribution is bounded by its value
   at the floors plus the remaining rows times the largest
   residual slope. Either endpoint can supply the lattice.
   A coarse lattice can also come from rational approximations
   to one endpoint's normalized slope differences. Then both
   endpoint inequalities need residual bounds. The solver prunes only when the resulting exact
   widened interval misses the proposed lattice.

   At a fixed trial total, faces with identical pairs of endpoint
   coefficients can share a subtotal. For any subtotal above their
   fitting floors, transferring a row from a larger free count to
   a smaller count reduces the sum of reciprocals whenever the
   counts differ by at least two. Hence balancing above the floors
   minimizes both endpoint risks within that group.
   More generally, suppose the two coefficients of face :math:`i`
   are :math:`d_i(a,b)` with :math:`d_i>0` and the same pair
   :math:`(a,b)` throughout a group. At a fixed subtotal, minimizing
   the weighted sum :math:`\sum_i d_i/n_i` minimizes both risks.
   Its exact optimizer allocates the largest weighted marginal gains,
   so the subtotal risk remains discretely convex. Its remaining
   one-row gains decrease because the local optimizer always takes
   the largest available marginal decrease.
   When there are two groups, the remaining risk is a convex
   function of the first subtotal for a fixed total. Its minimum
   on the integer interval is found by adjacent comparisons.
   A mixture-optimal design at the trial total supplies a supporting
   marginal and a nonnegative excess for each group. The sum of
   these excesses must fit the target slack since the group totals
   sum to the trial total. Enumerating only the corresponding
   subtotal windows is exact. Partial assignments can be discarded
   if their loss exceeds the slack or if even the largest remaining
   group counts cannot bring both endpoint risks within target.
   The search visits counts near the mixture optimum first. Once two
   group subtotals remain, their exact convex risk minimum decides
   the rest of that slice by bisection.
   With more groups remaining, the tangents to their convex
   reciprocal-score sequences give a lower risk at each remaining
   subtotal. Maximize the linear marginal term by assigning the
   remaining rows in decreasing slope order up to the proven caps.
   The resulting lower bound is convex in the remaining subtotal.
   Use it together with the next group's exact score to exclude
   intervals of candidate subtotals before branching.


.. prf:proposition:: Exact separation for overlapping chart profiles
   :label: prop-finite-design-chart-box-separation

   Let every chart have a nonnegative coefficient vector :math:`c_j`
   indexed by the same fitted faces. The chart supports may overlap.

   Charts with identical coefficient vectors may be grouped before
   separation. Their weighted contribution depends only on their total
   probability. For a group :math:`G`, the following interval gives
   coordinate bounds for its total

   .. math::

      \left[\sum_{j\in G}\ell_j,\ \min\!\left(1,\sum_{j\in G}u_j\right)\right].

   The image of the original probability box consists of exactly the
   group totals that satisfy these bounds and sum to one. Summing an
   admissible profile preserves both properties. Conversely, for each group
   independently, start at its lower bounds and distribute its residual
   total among the available capacities. This realizes every admissible
   group profile with the same weighted risk.

   Put :math:`Q=1-\sum_j\ell_j` and :math:`d_j=u_j-\ell_j`.
   After grouping identical profiles, let :math:`D_j` contain the
   charts whose coefficients are at least those of chart :math:`j` on
   every face, with a strict inequality on at least one face. The
   upper bounds can simultaneously be reduced to

   .. math::

      \ell_j+\min\!\left(d_j,\left[Q-\sum_{i\in D_j}d_i\right]_+\right).

   For any positive row counts, the risk of every chart in
   :math:`D_j` is greater than that of chart :math:`j`. In the greedy
   maximizer, these charts are processed before :math:`j`. If optional
   mass remains when chart :math:`j` is processed, each of those
   charts has used its full optional capacity. Thus the original
   greedy maximizer satisfies all the reduced bounds at once.
   The reduced box is a subset of the original box and contains
   a maximizer for every allocation, so their worst-case risks
   agree at every allocation. Using any subset of :math:`D_j` in
   the sum also gives a valid tightening.

   When every active chart has the same support consisting of
   exactly two fitting faces, sort the distinct coefficient pairs
   by decreasing first coefficient and
   then decreasing second coefficient. Every dominating chart has
   already been visited. Among visited charts, dominance is decided
   by whether the second coefficient is at least the current one.
   A Fenwick tree over the sorted second coefficients maintains
   sums of original optional capacities and evaluates this query
   in logarithmic time per chart. When optional capacities are all
   equal, the tree can store integer counts instead of rational
   capacities. Multiplying a query by the common capacity recovers
   the exact mass. The same idea uses integer increments
   :math:`D d_j` when all capacities lie on a grid with denominator
   :math:`D`. Dividing a prefix sum by :math:`D` then gives the
   exact optional mass.

   Suppose the nonzero profiles lie on two proportional families,
   with coefficients :math:`c_j=a_jv_g` for a direction :math:`v_g`
   and a positive scale :math:`a_j`. For any prescribed family
   mass :math:`x`,
   the largest effective coefficient on :math:`v_g` is found by
   starting at the lower bounds and filling the optional mass in
   descending order of :math:`a_j`. Call this effective coefficient
   :math:`A_g(x)`. It is a nondecreasing piecewise-affine function
   of the family mass and its breakpoints are cumulative capacities
   added to the sum of the lower bounds.

   For fixed counts, each direction has nonnegative reciprocal risk.
   A maximizing probability can therefore use the largest feasible
   combined mass :math:`U` in the two positive families. If zero-risk
   charts have total lower mass :math:`L_0` and the positive families
   have upper masses :math:`U_1,U_2`, then
   :math:`U=\min(1-L_0,U_1+U_2)`. Any feasible probability
   with smaller positive mass can transfer mass from zero-risk
   charts to positive charts until it attains :math:`U`.
   Let :math:`x` be the mass of the first family. Its admissible
   interval is the intersection of the first family's mass interval
   with :math:`U` minus the second family's mass interval. The
   worst weighted risk for each :math:`x` uses :math:`A_1(x)`
   and :math:`A_2(U-x)` simultaneously. Their weighted sum is affine
   between successive breakpoints of these two functions. Taking the
   maximum over the endpoints of the admissible interval and the
   intervening breakpoints gives the exact worst risk. Each checked
   point corresponds to an admissible original weight profile, so
   the resulting coefficient vectors can be used as the finite
   robust constraints directly.

   Any convex combination of these coefficient vectors also gives
   a necessary risk inequality. In particular, the mean of the
   distinct vectors attaining the largest risk at the fitting floors
   yields a lower bound on the minimum feasible row count. If a
   minimum allocation for that mean satisfies every frontier
   inequality, it is optimal for the box. The exact mean can be
   accumulated by summing separately over breakpoints of
   :math:`A_1(x)`, breakpoints of :math:`A_2(U-x)`, and the two
   endpoints. Assign each distinct vector to a single group before
   summing. Adding the three subtotals and dividing by the total
   number of vectors gives the same equal weights even when the
   groups lie on independent rational grids.
   Equivalently, average the two scalar family coefficients
   separately and apply them to the two directions once, using
   linearity of the coefficient vector in the family weights.
   When the tied profiles have positive risk in both directions
   at the floors, the common floor risk determines the second
   coefficient from the first. If :math:`W` is the common floor risk,
   :math:`r_1,r_2>0` are the directional floor risks and :math:`J_2`
   contains those knots summed on the second family's original grid,
   their contribution to the sum of first-family moments is
   :math:`(|J_2|W-r_2\sum_{j\in J_2}A_2(U-x_j))/r_1`. The other knots
   can be summed directly on the first grid. A fixed moment contributes
   its value times the number of terms, so it can be restored once
   after summation. Choosing a first coefficient between the extremes
   of the tied profiles also supplies an exact convex combination.
   Each family fills capacities in descending scale order, so its
   moment curve is concave. The sum of the two floor risks is
   concave in the mass of the first family, even though the second
   family uses the remaining mass. The signs of successive knot
   differences therefore locate the first and last maximizing
   knots by binary search. A rational mass inside that interval
   gives an exact candidate cut without expanding every profile.

   The least denominator of a rational in a closed nonnegative interval
   can be found from its endpoints alone. If the interval contains an
   integer, its first integer minimizes both the reduced numerator and
   the denominator. Otherwise the endpoints share an integer part
   :math:`k`. Subtract :math:`k`, take the reciprocals, and exchange
   the endpoints. The inverse map sends coprime numerator and denominator
   :math:`(p,q)` to :math:`(kp+q,p)`. It preserves coprimality and is
   componentwise nondecreasing, so the two minima are recovered together
   by reversing the steps. Each inversion replaces an endpoint's
   denominator by a smaller remainder, so the process terminates.
   With a fixed denominator limit, one can stop
   once the denominator of the inverse map would exceed it even at
   :math:`p=q=1`. The midpoint approximation and the least-denominator
   point can give different cuts on the same maximizing interval.

   Each family moment is affine over the whole maximizing interval.
   Indeed, a slope drop in either concave term would strictly decrease
   the slope of the sum because both directional floor risks are
   positive. After grouping identical charts, the positive scales in
   each family are distinct. Each interior family knot then strictly
   reduces its slope, so at most the two endpoints of the maximizing
   interval can be tied. Their midpoint gives the exact mean of the
   coefficient vectors because the family moments are affine there.
   To obtain a compact approximation, round each tied mass down
   to a common dyadic grid and average the integer numerators. For a
   reflected knot, subtract the integer parts of the scaled available
   mass and scaled native knot. Subtract one further step exactly when
   the first fractional remainder is smaller than the second. A shared
   denominator permits a direct comparison of the remainders.
   For unequal denominators, dividing both by their positive greatest
   common divisor preserves the cross-product inequality. A shared
   power of two is removed by shifts before charging the products.
   The solver schedules further reduction using the comparison budget
   before binary savings. This can save work for later comparisons
   even when the shifted products fit on their own.
   Speculative reduction for a fitting comparison and required
   reduction each have a separate, fixed allowance.
   It charges each Euclidean division before computing the
   remainder. It reuses the last factors from each allowance and the
   last proved coprime pair across cheaper comparisons on other grids.
   If the available remainder is close to its denominator, the solver
   first tries a pass on the original denominators using complemented
   remainders. For remainders :math:`a/b` and :math:`c/d` the strict
   comparison :math:`a/b<c/d` is equivalent to
   :math:`(d-c)/d<(b-a)/b`, so equality never incurs a borrow.
   The complemented products are formed only if both complements
   fit within 256 bits and their combined word-product estimate is
   smaller than that of the original products. The solver charges this
   estimate before multiplication, so neither product in this pass
   multiplies two wide integers. The pass uses no denominator reduction.
   If a bound fails, the original pass starts with fresh allowances and
   reads the same knots in their original order.
   The result differs from the true mean by less than the grid spacing.
   For denominators below :math:`2^b`, distinct reduced rationals
   differ by more than :math:`2^{-2b}`. A grid with spacing
   :math:`2^{-(2b+2)}` therefore identifies the exact mean as the
   nearest admissible rational whenever the mean has such a denominator.
   The solver increases :math:`b` for narrower ties and larger row
   budgets, up to its arithmetic limit. For a mean with a larger
   denominator, the approximation still gives a valid cut if it belongs
   to the maximizing interval. The original grid estimate can remain
   admissible even when approximation with a smaller denominator leaves
   the interval. The exact midpoint is another candidate. The arithmetic
   budget bounds the products considered for each cut. The solver
   groups identical directional coefficient pairs by ordering their
   reduced numerators and denominators. Each group shares one expansion,
   with one coefficient payload and a reference for each column.
   When the directions share a face, weights in a small rational
   ratio can share a factor. The solver adds the remaining small
   integer multiples before the shared product. When the expanded normalized coefficients
   exceed the bounds, the original directions can yield a smaller weight
   ratio or narrower coefficients to combine.
   A separate arithmetic budget bounds the widths of the operands before these additions.
   The storage budget measures the reduced coefficients, so exact cancellations
   can yield a small cut even when the input directions are wide.
   If a cut would exceed that budget, dividing its coefficients and
   target by the first nonzero cut coefficient can yield an equivalent
   inequality with small coefficient ratios. The scale is stored once
   and the final allocation is still verified against the original box.
   If the compact candidates fail, a separate storage budget allows
   one exact midpoint cut before the solver tries multiple wide
   constraints. The midpoint can be evaluated directly on the two curves.
   When the first-family coordinate has shifted and none of those
   cuts certifies the result, the solver also searches the original
   mass coordinates. A second-family shift leaves the first coordinate
   unchanged because it adds the same amount to the second-family
   knots and the available mass. Translating the maximizing interval preserves
   every coefficient vector and can change which masses meet the denominator
   limit. The floor risk on the interval is constant and both directional
   floor risks are positive. The first moment therefore determines the
   second, so the solver can use it to identify a cut already generated
   in either coordinate.
   If a wide integer divides every nonzero coefficient denominator,
   the solver can multiply the coefficients and target by that integer
   for boxes eligible for the family-frontier search after the
   fitting floors fail the first feasibility check. The factor probe
   has its own work bound. Rescaling shares the result for repeated
   input coefficients and bounds the new payload before allocation.
   It preserves every feasible allocation and removes the shared
   factor from each denominator. When the lower
   or upper bounds sum to one, the resulting fixed weight vector gives
   a single profile directly.

   The reference solver initially reserves the sum of all lower
   bounds and usually parameterizes each curve by its added mass.
   This shifts the two axes by the fixed positive-family masses,
   so it preserves the same admissible interval and effective
   coefficients. If a capacity prefix cancels a large denominator
   in the family's lower mass, the solver can keep that curve
   in absolute coordinates and remove its lower mass from the
   reserved sum. The two curves can choose coordinates independently.
   The solver can also move the shorter curve to absolute coordinates
   when this reduces the denominator of the combined available mass.
   Adding the same fixed mass to that curve's knots and to the combined
   mass preserves both moment values and can keep the other curve's
   reflected knots on its original narrow grid.
   To admit a reflection shift, the solver compares feasible
   reflected knots with the short-curve knots needed to bracket the
   feasible interval. A tie can use the direct coordinate. For reduced
   denominators :math:`B,D`, the denominator of their difference is at
   least :math:`BD/\gcd(B,D)^2\ge B/D`: after taking a common
   denominator, the numerator is coprime to both :math:`B/\gcd(B,D)`
   and :math:`D/\gcd(B,D)`. If the shifted available mass has
   denominator :math:`B'`, the new denominator is at most
   :math:`B'D`. The resulting saving bound discounts cancellations
   already present on the original reflected grid.
   The solver checks the total denominator width of the shifted curve
   before keeping it. When trying absolute coordinates to cancel a
   fixed floor, it charges the extra width over the optional prefixes.
   Late cancellation can therefore leave the curve in optional
   coordinates if too many earlier prefixes would be widened.
   If the optional curve also exceeds its arithmetic budget, the solver
   can retry with a separate bound on the total width of the leading
   absolute prefixes. This retry requires an actual narrowing of the
   reduced mass denominator. Later prefixes still pay for any added
   width, and the moment budget applies throughout. Absolute prefixes
   are accumulated directly. With denominator widths :math:`b` for the
   fixed floor and :math:`a` for the absolute mass, the denominator of
   their difference has width at least :math:`b-a`. This follows because
   the floor denominator divides the least common multiple of the
   other two denominators. Thus when :math:`2a\le b` there is no added
   width to charge, and the optional mass need not be formed.
   The merged knots retain their original coordinates. The merge
   holds a single reflected second-family coordinate for comparison
   when the least common multiple of the native and available mass
   denominators adds only a bounded width. The smaller reduced
   cofactor bounds this additional width. On unrelated grids the
   merge instead compares the sum of the native coordinates with the
   available mass. Both comparisons order the knots and remove
   duplicates exactly. On the shared grid, the solver keeps the raw
   reflected numerator as an integer difference and compares it without
   reducing the fraction. With unequal dyadic denominators, shifts align
   the numerators to the shared grid before subtraction or comparison.
   The merge bounds non-dyadic scaling before forming a reflection.
   With a shared native denominator :math:`D` and available mass
   :math:`u`, it can compare the sum of the native numerators with
   :math:`\lfloor Du\rfloor`. A tie requires :math:`Du` to be an integer.
   The bounded quotient can be computed from the smaller of :math:`u`
   and :math:`1-u`.
   On other grids, the merge reuses bounded denominator reductions.
   If two wide denominators cannot be reduced within the work bound,
   comparing the sum of the native coordinates with the available mass
   gives the same order.
   On a dyadic grid the width of an optional prefix follows from the
   trailing zero bits of its difference numerator.
   For a wide floor, a guarded lower bound on the feasible
   absolute mass allows the solver to discard the earlier prefixes
   except for the last predecessor needed for interpolation.
   Per-prefix denominator checks still apply, and only retained knots
   pay for added width. A narrow terminal mass can certify that a
   cancellation occurs, permitting a clipped construction directly.
   Without this certificate, the early search retains its bounded
   discovery pass. A separate work bound limits the scan below the
   feasible window. If that scan reaches its bound, the untrimmed
   construction remains available under its original added-width budget.
   The late-cancellation probe still charges
   every visited prefix until the first narrowing, including prefixes
   below the feasible interval. The original floor remains the curve origin.
   If both families saturate their maximum masses, retaining the final
   knot preserves the resulting single feasible mass. A common grid
   that fits the denominator bound certifies the omitted mass prefixes
   in this case. The solver still checks the full moment curve.
   The optional curves accumulate only capacities and their
   weighted gains. If the least common multiple of the individual
   gain denominators fits the arithmetic budget, every optional
   prefix denominator divides it. The solver can then add gains
   directly to the fixed moment and retain early cancellations.
   Fixed lower masses can
   be combined across zero-risk and either positive family to
   preserve arithmetic cancellations in either chart order.
   A common positive scale can be factored out of a family's
   coefficients and restored to its risk curve at the end.
   For reduced scales :math:`n_j/d_j`, let :math:`G'` be
   the least common multiple of their denominators and
   :math:`g` the greatest common divisor of the integers
   :math:`n_jG'/d_j`. Every prime factor of :math:`G'`
   reaches its full exponent in some :math:`d_j`, so that
   integer is coprime to the prime. Thus :math:`g/G'` is
   reduced. For primes outside :math:`G'`, multiplying
   :math:`n_j` by :math:`G'/d_j` preserves its valuation,
   so :math:`g` is also the greatest common divisor of the
   original numerators. Each primitive coefficient is the product
   :math:`(n_j/g)(G'/d_j)`. The bit lengths of the two
   integer quotients bound the size of this product before
   the solver builds the normalized coefficients.

   Suppose the zero-risk capacities already have a grid
   with denominator :math:`G`. For positive-family capacity
   denominators :math:`d_j`, only the shared factor
   :math:`S=\operatorname{lcm}_j\gcd(G,d_j)` can account for
   existing factors of their prefixes. When :math:`S>1`,
   a denominator :math:`d` fits the shared grid budget if
   :math:`Gd/\gcd(S,d)<2^{B}`, where :math:`B` is the
   permitted bit length. This compares an integer quotient
   to :math:`\lfloor(2^B-1)/G\rfloor`, preserving the
   rounding at the bit limit. The capacity prefixes are
   checked before considering a change of coefficient units.

   The solver probes the curve construction with a
   rational arithmetic growth budget. If the probe reaches its
   limit, it first tests a minimum allocation for one necessary
   chart profile. A passing allocation certifies the full box
   optimum. If the single profile cannot certify the optimum,
   the solver retains the complete exact curve construction
   when the probe stops on curve arithmetic. When expanding the
   frontier would exceed its storage budget, the solver tries a
   compact cut from the maximizing mass interval and can then
   average tied scalar weights without storing the full profiles.
   If neither cut certifies the full box optimum, exact separation
   continues from the first necessary profile.

   At target zero, the original floors are optimal if every chart
   that can receive positive mass has zero coefficients. Otherwise
   a positive reciprocal term persists for every finite allocation.

   For a positive target, start at the fitting floors. At each tentative
   count vector, maximize the weighted risk over the probability box by
   filling the remaining mass in decreasing order of chart risk. If the
   maximum passes the target, return the counts. Otherwise append the combined
   coefficient vector to the finite-profile constraints and solve the
   minimum count problem for those constraints under the original row cap.
   Once unary profiles have raised their floors, solve each connected
   component of the binding fitting supports independently. Sum the
   local minimum additional counts against the remaining cap.

   Every appended constraint is necessary. Thus infeasibility of any
   finite-profile subproblem proves infeasibility of the box problem.
   Conversely, the minimum count for the accumulated constraints is a
   lower bound for the box optimum. If its counts pass the maximum-risk
   test, they attain that bound and are optimal. This argument includes
   the floors as the optimum for the empty constraint set.

   The greedy mass fill always returns a vertex of the probability box.
   All but at most one coordinate are at a bound, since the assignments
   fill each interval before starting the next. A violated combined
   coefficient vector is new because all previous constraints hold at
   the preliminary counts. A new profile may dominate earlier profiles
   coefficientwise. Those earlier constraints can be omitted, and any
   later dominating replacement still enforces them. The procedure
   therefore needs at most one constraint-addition round per box vertex.
   The number of vertices and the cost of the subproblems can both be
   large. When only a few constraints are needed, the method finds them
   without listing the remaining vertices.


.. prf:corollary:: Symmetric charts with common and private fitting blocks
   :label: cor-finite-design-symmetric-shared-chart-box

   Suppose :math:`m` charts share a nonempty block of fitted faces with
   the same coefficients on that block. The remaining blocks are nonempty,
   disjoint and identical up to a permutation of their coefficients and
   positive integer floors. All chart weights have the same interval
   :math:`[\ell,u]` with :math:`m\ell\le 1\le mu`. Write
   :math:`A(x)` for the least common-block risk at common subtotal
   :math:`x` and :math:`B(y)` for the least private-block risk at
   private subtotal :math:`y`. Each least risk is discretely convex
   because the optimal risk reductions from successive rows are
   nonincreasing.

   Fix the total :math:`T` over the fitted blocks and a feasible
   common subtotal :math:`x`. Write :math:`T-x=mt+r` with
   :math:`0\le r<m`. A minimum worst-case risk uses :math:`m-r`
   private subtotals at :math:`t` and :math:`r` at :math:`t+1`,
   with value

   .. math::

      A(x)+\omega B(t)+(1-\omega)B(t+1),
      \qquad \omega=\min\{(m-r)u,\,1-r\ell\}.

   At fixed block subtotals, minimizing each block risk minimizes each
   chart's risk simultaneously. Interpolate :math:`B(y)` linearly between
   integer subtotals. Its discrete convexity makes the resulting function
   convex throughout the feasible subtotal interval. For fixed
   :math:`x`, the maximum of the
   admissible weighted sums is convex in the private subtotals and
   invariant under their permutation. Moving one row from the larger
   of two subtotals that differ by at least two to the smaller preserves
   the floors and total. The resulting pair lies on the segment from
   the original pair to its permutation, so the worst risk cannot
   increase. Repeating this exchange balances the private subtotals.
   Greedy filling assigns the greatest possible total mass
   :math:`\omega` to the smaller subtotals.

   On each residue class of :math:`x` modulo :math:`m`, the values
   of :math:`r,\omega` are fixed, and :math:`x,t,t+1` are affine
   integer functions on the feasible interval of lattice indices.
   The sum in the display is discretely convex on that interval.
   Bisection on consecutive differences finds the least risk in the
   residue class. Taking the least across classes gives the optimum at
   total :math:`T`. This optimum is nonincreasing in :math:`T`
   because increasing any count never raises a chart's risk. Check the
   floors and the first available extra row directly. For higher totals,
   the fixed uniform-weight problem gives a necessary budget because
   uniform weights belong to the box. Start from that budget and double
   the search range up to the cap until a feasible total is bracketed.
   Bisection in the bracket gives the minimum feasible total.


.. prf:corollary:: Balanced budgets for repeated disjoint chart families
   :label: cor-finite-design-symmetric-chart-families

   Suppose the evaluated charts fall into families with disjoint fitted
   supports. Within a family, all coefficient vectors are proportional
   to a common positive direction, normalized to sum to one. Assume
   the directions and fitting floors agree up to permutation, and
   each family has the same multiset of triples
   :math:`(s,\ell,u)`, where :math:`s>0` is the coefficient scale
   of a chart and :math:`[\ell,u]` is that same chart's weight interval.

   At a fixed row total, there is a minimax allocation whose family
   subtotals differ by at most one. Faces outside all evaluated supports
   can stay at their fitting floors because extra rows can be moved from
   those faces to an evaluated support without increasing risk. The optimum at a given subtotal
   is found within a family by selecting the largest remaining exact
   reciprocal-risk decreases. The decrease from adding one more row
   is nonincreasing, so the best local reciprocal risk has a convex
   piecewise-affine extension in the subtotal.

   At each admissible weight vector, the total risk is a nonnegative
   sum of these convex local risks. The maximum over the probability
   box is convex in the family subtotals. It is also symmetric because
   the family data agree and the box is unchanged by permuting whole
   families. If two integer subtotals differ by at least two, moving
   one row from the larger to the smaller gives a point on the segment
   joining the original subtotals and their swap. Convexity and symmetry
   show that this move cannot increase risk. Repeating the move gives
   the claimed balanced subtotals.

   After minimizing the reciprocal risk within each family at
   balanced subtotals, charts have at most two local-risk levels
   per coefficient scale. Charts with the same level and scale can
   be grouped using their combined intervals. Greedy probability
   allocation then gives the exact worst risk.

   For a positive target :math:`\tau`, let :math:`W` be the largest
   admissible weighted sum of chart scales and :math:`B` the least
   local subtotal with minimal
   normalized risk at most :math:`\tau/W`. For :math:`k` families,
   total :math:`k B` is feasible on the evaluated support. At
   total at most :math:`k(B-1)`, a balanced allocation has every
   subtotal at most :math:`B-1` and hence fails the target.
   Add the sum of all unused-face fitting floors to both endpoints
   to obtain a bracket for the full-design total. Intersecting
   that bracket with the fitting floors and the full-design row cap
   leaves at most :math:`k` candidate totals. For this positive-scale
   case, every finite design has positive risk, so a zero target is
   infeasible.


.. prf:corollary:: A shared fitting block in repeated chart families
   :label: cor-finite-design-shared-chart-families

   The preceding balancing result extends to repeated families whose
   fitted supports share one common block and otherwise are disjoint.
   Assume all normalized directions agree on the common block, and the
   private directions, fitting floors, coefficient scales, and probability
   intervals agree up to permutation within the respective blocks.

   Fix the total row count and first fix the subtotal on the common
   block. Local marginal allocation minimizes the common-block risk
   for all charts at once. The private subtotals can be balanced by
   the same symmetry and convexity argument.

   If the common subtotal changes by the number of families, the
   remainder in the balanced private subtotals stays fixed. Along
   each such residue class the common-block risk and each local
   private risk are convex functions of the common subtotal.
   Each chart risk is a nonnegative sum of these risks. Maximizing
   over the probability box preserves convexity on that residue
   class, even when the order of chart risks changes. Bisection
   of the successive differences finds the minimum in each class.
   The least of those class minima gives the minimax risk at the
   fixed row total, and bisection of the total gives the least feasible
   row budget.


.. prf:corollary:: An integer budget bracket from the averaged profile
   :label: cor-finite-design-chart-family-integer-budget

   For a positive target in the repeated-family setting, average a
   probability vector attaining the largest weighted chart scale over
   all permutations of whole families. The averaged profile is
   admissible, has the same weighted scale, and gives every normalized
   private block the same weight. Let :math:`M` be its minimum
   feasible row total under the fitting floors. The robust minimum
   belongs to :math:`[M,M+k-1]`, where :math:`k` is the number of
   families.

   Admissibility gives the lower bound. If an averaged optimum
   satisfies the full probability box, it certifies the exact total.
   For the upper bound in general, fix the common subtotal from
   a minimizing design for the averaged profile. Its equal private
   weights allow the private subtotals to be balanced without
   increasing risk. Raising the smaller subtotals to the larger
   one adds at most :math:`k-1` rows. After local minimization the
   resulting private risks are equal, so the worst admissible scale
   is attained by the averaged profile. Its score has only
   decreased, proving the upper bound.

   The bound can be attained. Give each private family one unit
   coefficient, floor :math:`n-1` for :math:`n\geq2`, and allow
   arbitrary probabilities on the families. With an empty common
   block and target :math:`(1/n+(k-1)/(n-1))/k`, the averaged
   profile meets the target after raising one count to :math:`n`.
   The robust design must raise all :math:`k` counts.


.. prf:corollary:: Repeated chart families with independent common and private scales
   :label: cor-finite-design-mixed-scale-chart-families

   Let the risk of chart type :math:`j` in family :math:`i` be
   :math:`a_j S(n_C)+b_j U_i(n_i)`, with nonnegative :math:`a_j`
   and positive :math:`b_j`. Here :math:`S` is the common block's
   reciprocal risk and the :math:`U_i` are the private block risks
   with identical coefficients and floors up to permutation.
   Assume that the private blocks are disjoint from one another and
   from the common block, and that each family
   has the same multiset of :math:`(a_j,b_j,\ell_j,u_j)` quadruples
   describing the scales and weight intervals.

   At any fixed common subtotal, each block can minimize its own
   reciprocal risk. The exchange of rows between private blocks
   from :prf:ref:`cor-finite-design-symmetric-chart-families` then
   balances their subtotals. At fixed total and fixed residue of the
   common subtotal modulo the number of families :math:`k`, the
   common subtotal and both private subtotal levels are affine in the
   residue-class index. The resulting risk is convex in that index
   for every weight vector, and taking the maximum preserves convexity.
   This gives an exact search by bisection of first differences.

   Let :math:`M` be the minimum row total over the box restricted
   to weights invariant under permutations of the families. For that
   restricted box, each admissible weight vector multiplies the common
   block risk and the *average* private risk by nonnegative coefficients.
   The best average private risk at a given private total is the sum
   of the :math:`k` block minima divided by :math:`k`. Its successive
   decreases are the combined marginal decreases from the private
   blocks in nonincreasing order, so it is convex on every integer
   total. The restricted objective is therefore convex in the common
   subtotal over *all* its integer values, and one bisection minimizes
   it at a given total without separating residues.

   The unrestricted minimum is between :math:`M` and :math:`M+k-1`.
   The restricted box gives the lower bound. Starting at an optimum
   for that box, balance the private subtotals and raise the smaller
   levels to the larger one. This adds at most :math:`k-1` rows.
   The resulting chart scores are invariant under permuting families,
   so averaging a maximizing weight vector over those permutations
   preserves its score and gives a maximizer in the restricted box.
   Since the added rows can only lower the risk, the resulting design
   meets the target for the original box.

.. prf:corollary:: Two types of repeated chart families on disjoint fitting faces
   :label: cor-finite-design-two-disjoint-chart-orbits

   Suppose the chart families fall into two types with respectively
   :math:`k_1` and :math:`k_2` families. Their fitting supports are
   disjoint. Within each type, the normalized coefficients, fitting
   floors, and pairs of chart scales and probability intervals agree
   as in :prf:ref:`cor-finite-design-symmetric-chart-families`.
   The two types may have different data.

   For a fixed total number of additional rows, keep the split
   between the types fixed and balance the family subtotals within
   each type. The averaging argument applies to the permutations
   within that type while leaving the other type fixed. Each type
   then contributes at most two local-risk levels per chart scale.
   Evaluate all levels in a single probability box, since their
   weights must share the same total mass.

   Regard the additional rows in the first type as the split
   variable. In a fixed residue class modulo
   :math:`\operatorname{lcm}(k_1,k_2)`, the two private subtotal
   levels in each type are affine in the residue-class index, and
   their multiplicities are fixed. Each weight vector therefore
   defines a convex risk along the residue class. The maximum over
   the weight vectors is convex there as well, so bisection of first
   differences finds the best split in each residue class.

   For a positive target let :math:`M` be the least row total
   feasible for the box restricted to weights invariant under
   permutations within each type. The best average risk within a
   type is a discretely convex function of its total, because its
   successive decreases are the combined marginal decreases sorted
   in nonincreasing order. The restricted minimax risk is then
   convex in the split over all integers, giving a single bisection
   over the split at each trial total.

   The full robust minimum lies between :math:`M` and
   :math:`M+k_1+k_2-2`. The restricted box gives the lower bound.
   At an optimum for that box, equalize the family subtotals within
   each type by raising the smaller of the two levels. This uses
   at most :math:`k_t-1` additional rows in type :math:`t`.
   After local minimization, the chart risks are invariant within
   each type. Averaging any maximizing weight vector over
   permutations within each type leaves its score unchanged.
   Consequently the increased design meets the full robust target.

.. prf:proposition:: A sharp averaged-budget bound for multiple family types
   :label: prop-finite-design-multiple-chart-orbits-average-budget

   Suppose there are :math:`g` exchangeable types with
   :math:`k_t\geq1` families in type :math:`t`. Allow common fitted
   faces in addition to all the disjoint private supports. Once the
   common counts are fixed, require all charts in each family to
   have proportional private coefficients in one fixed ordering of
   that family's faces. Each type has identical private directions
   and fitting floors up to permutations between families. The common
   coefficients, private scales, and probability intervals are
   paired identically for the permuted chart types.
   For a positive target, let :math:`M` be the minimum row total
   in the box restricted to weights invariant under the within-type
   permutations. The full robust minimum :math:`N_*` satisfies
   :math:`M\leq N_*\leq M+\sum_{t=1}^g(k_t-1)`.

   The averaged box is a subset of the original box. At an averaged
   optimum, retain the common counts and balance each type's private
   subtotals. This reduces or preserves the averaged risk because
   the within-type weights are equal and the local minimum risks
   are convex in the subtotal. Equalize the private subtotals
   within type :math:`t` by adding at most :math:`k_t-1` rows.
   At the resulting design the scores are constant under the
   within-type permutations. Averaging any maximizing admissible
   weight vector preserves its score, so the resulting design
   satisfies the full robust target.

   The difference can attain the upper bound. Use no common faces
   and permit unrestricted weights. Give type :math:`t` a single
   private face per family with floor :math:`n_t-1` and coefficient
   :math:`k_t n_t(n_t-1)/(k_t n_t-1)`, with :math:`n_t\geq2`.
   At target one, each type needs one additional row in the averaged
   box. That box can concentrate its full mass on any one type,
   whose averaged reciprocal count becomes feasible as soon as one
   family has count :math:`n_t`. In the full box, any family can
   receive all the mass, so each of the :math:`k_t` families needs
   count :math:`n_t`.


.. prf:example:: A common block can produce nonconvex optimal integer splits
   :label: ex-finite-design-two-orbits-nonconvex-shared-split

   Consider two types of two families each and a common fitted face.
   Each chart gives that face coefficient :math:`1/20` and gives its
   own private face coefficient :math:`1` in the first type or
   :math:`2` in the second. Allow all probability vectors. Give the
   common face floor one, and the private faces floors two and three
   in the first and second types, respectively. Fix the total at
   19 rows.

   In the residue class where each type has an even private
   subtotal, let :math:`a` be the common count and let :math:`b,c`
   be the balanced private counts within the two types. At fixed
   :math:`a`, the minimum is
   :math:`1/(20a)+\min_{2(b+c)=19-a}\max(1/b,2/c)`, with
   :math:`b\geq2` and :math:`c\geq3`. For
   :math:`a=1,3,5,7,9`, these values are
   :math:`23/60,\,5/12,\,51/100,\,71/140,\,121/180`.
   They increase up to :math:`a=5`, then decrease at
   :math:`a=7`, then increase again. A first-difference bisection
   at :math:`a=5` sends the search away from the smallest value
   at :math:`a=1`.

.. prf:proposition:: Unrestricted weights reduce heterogeneous shared blocks to one subtotal
   :label: prop-finite-design-unrestricted-heterogeneous-blocks

   Suppose that every evaluation chart uses a common fitting block
   and at most one private fitting block, where the private blocks
   are pairwise disjoint. The chart scores on private block :math:`i`
   have the form :math:`a_{ij}U(s)+b_{ij}V_i(n_i)`, with
   :math:`a_{ij}\geq0` and :math:`b_{ij}>0`. Here :math:`U`
   and :math:`V_i` are the minimum reciprocal risks for the
   corresponding blocks at their fixed row subtotals. Let
   :math:`f_0,f_i` be their floor subtotals, let :math:`K\geq1`
   be the number of private blocks, and let :math:`\tau>0`.
   Let :math:`F` be the sum of the fitting floors outside these
   blocks. Those faces can stay at their floors.
   Require each common-only chart score to be :math:`a_jU(s)`
   with :math:`a_j\geq0`, using the same common coefficient
   direction as charts with private blocks.
   Let :math:`s_0` be the smallest common subtotal at least
   :math:`f_0` meeting the individual targets of the common-only
   charts. With no such charts, use :math:`s_0=f_0`.

   Extend the block risks between integer subtotals by linear
   interpolation. For a real :math:`s\geq s_0`, let
   :math:`h_i(s)` be the smallest real :math:`y\geq f_i` with
   :math:`a_{ij}U(s)+b_{ij}V_i(y)\leq\tau` for every chart
   :math:`j` of block :math:`i`, with value infinity on an empty
   slice. Then :math:`G(s)=s+\sum_i h_i(s)` is convex, and the
   exact minimum row budget is

   .. math::

      N_*=F+\min_{\substack{s\in\mathbb Z\\s\geq s_0}}
          \left(s+\sum_i \left\lceil h_i(s)\right\rceil\right).

   For :math:`M=F+\left\lceil\min_{s\in\mathbb Z,\,s\geq s_0}G(s)\right\rceil`,
   the sharp bound is :math:`M\leq N_*\leq M+K-1`.

.. prf:proof::

   With unrestricted probabilities the worst risk is the maximum
   chart score. Positive private scales make the exact block
   minimizers simultaneously optimal for all charts with that
   support. For each integer common subtotal, the private minimum
   budgets are independent, and monotonicity gives
   :math:`\lceil h_i(s)\rceil` for each of them. This proves the
   integer formula.

   Selecting the largest available reciprocal marginal decreases
   gives nonincreasing gains, so the linearly interpolated block
   risks are decreasing and convex. The epigraph of :math:`h_i`
   is the intersection of the floor half-space with the convex
   sublevel sets of :math:`a_{ij}U(s)+b_{ij}V_i(y)`. Hence
   :math:`h_i` and :math:`G` are convex on their finite domains.
   At an integer minimizer of :math:`G`, rounding the private
   subtotals adds strictly fewer than :math:`K` rows. Taking
   ceilings proves the claimed bound.

   For sharpness, take one common face and :math:`K` private
   singletons with every floor equal to one and target one.
   Give each chart coefficients :math:`a=1/(4K)` and
   :math:`b=1+1/(4K)`. Then every private subtotal is two,
   since the interpolation of :math:`V_i` from one to two rows gives
   :math:`1<h_i(s)=3-2(1-a/s)/b<2` for every integer :math:`s\geq1`.
   Also :math:`G(1)=K+1+4K/(4K+1)<K+2` while
   :math:`G(s)>K+2` for all integer :math:`s\geq2`.
   Thus :math:`M=K+2` and :math:`N_*=2K+1`.

At any candidate total :math:`B`, deduct the unused
fitting floors. The candidate common subtotals
with :math:`G(s)\leq B-F` form an interval. Its ends can be found on the finite
domain of the relaxed objective using first differences and bisection. Within the interval, evaluate
the first subtotal and then the subtotals at which some integer
private requirement falls. If block :math:`i` currently needs
:math:`n_i>f_i`, its next drop occurs at the first :math:`s`
for which

.. math::

   a_{ij}U(s)+b_{ij}V_i(n_i-1)\leq\tau
   \qquad\text{for every chart }j\text{ in block }i.

For positive common scales this gives one upper threshold for
:math:`U(s)` by taking the smallest bound from these inequalities.
Charts with zero common scale give constant feasibility checks.
A private block with zero common scale in all its charts has a
constant integer requirement. Retaining that integer value in the
relaxed objective preserves convexity and strengthens the lower bound.
Let :math:`K_v` count the private blocks with at least one chart
of positive common scale. A requirement in one of these blocks may
be constant and fractional, for example if a private-only chart
is binding throughout. Each such block adds strictly less than one
row on rounding. Thus this stronger relaxation adds at most
:math:`\max(0,K_v-1)` rows above the ceiling of the relaxed minimum.

Between successive drops the exact objective increases by one for
each extra common row, so no interior subtotal in such a stretch
can improve its first value.


.. prf:corollary:: The private-rounding bound also holds for capped probabilities
   :label: cor-finite-design-heterogeneous-block-box-rounding

   In the same block layout, take any nonempty probability box.
   At integer common subtotal :math:`s`, let :math:`H(s)` be
   the minimum sum of the real private subtotals with all
   interpolated block risks evaluated against the worst admissible
   weights. Extend :math:`H` to real common subtotals using the
   same interpolated risks. Use the actual common floor :math:`f_0`
   and keep common-only charts in the capped risk constraint.
   For :math:`M=F+\lceil\min_{s\in\mathbb Z,\ s\geq f_0}(s+H(s))\rceil`,
   the exact optimum again satisfies :math:`M\leq N_*\leq M+K-1`.
   The function :math:`s+H(s)` is convex.

.. prf:proof::

   For each fixed admissible weight vector the weighted chart risk
   is a nonnegative sum of convex block risks. The full constraint
   is the intersection of their convex sublevel sets, together with
   the block floors. Projecting the feasible set with the extra
   constraint :math:`\sum_i n_i\leq h` onto :math:`(s,h)`
   gives the epigraph of :math:`H`. At an integer minimizer
   of :math:`s+H(s)`, rounding each private subtotal up
   preserves the target and adds strictly fewer than :math:`K` rows.

   The bound is attained by boxes with positive lower bounds and
   upper bounds strictly below one. For :math:`K\geq2`, keep the
   singleton example from the proposition and set every upper
   bound to :math:`u=1-1/(8K+2)` and every lower bound to
   :math:`\ell=(1-u)/(2(K-1))`. A private count of one would
   permit a score at least :math:`ub>1`, by assigning mass
   :math:`u` to that chart and dividing the remaining mass
   equally. Thus :math:`N_*=2K+1`. The box contains the
   uniform distribution, so convexity of the interpolated private
   risk and Jensen's inequality give :math:`H(s)\geq Kh_i(s)`.
   Equality holds when all private subtotals equal :math:`h_i(s)`,
   since the chart scores then all equal the target. The relaxed
   minimum therefore remains :math:`M=K+2`.


   For example, let a common-only chart have score :math:`2/s`
   and weight at most :math:`1/4`. Two further charts have scores
   :math:`1/(4s)+1/(4n_i)` and may each take all the mass.
   With unit floors the worst risk at :math:`(s,n_1,n_2)=(1,1,1)`
   is :math:`7/8`. That design meets target one even though
   the unrestricted condition for the common-only chart would
   require :math:`s\geq2`.


.. prf:corollary:: An exact linear program for the private subtotal relaxation
   :label: cor-finite-design-heterogeneous-block-box-lp

   Fix an integer common subtotal :math:`s` and a finite row cap. Deduct the
   unused fitting floors from the cap before allocating rows.
   For every private block introduce a subtotal :math:`n_i` and
   a score variable :math:`z_i`. Constrain :math:`z_i` to lie
   above the affine extensions of the segments of :math:`V_i`
   intersecting the admissible subtotal range. Convexity makes
   their maximum equal to the interpolated risk. When the range
   has only one subtotal, constrain the score directly at that
   subtotal. A chart score is then the affine
   function :math:`r_j=a_jU(s)+b_jz_{i(j)}`. For a common-only
   chart use the constant :math:`r_j=a_jU(s)` and keep its weight
   bounds in the same constraints.

   Write :math:`L_j,H_j` for the chart weight bounds and introduce
   one threshold :math:`\theta` and variables :math:`y_j`.
   The full probability box is represented by the linear constraints

   .. math::

      y_j\geq0,\qquad
      y_j\geq r_j-\theta,\qquad
      \theta+\sum_j L_j(r_j-\theta)
      +\sum_j(H_j-L_j)y_j\leq\tau.

   Minimizing :math:`\sum_i n_i` under these constraints, the
   subtotal floors, and the row cap computes the private relaxation.
   Rational coefficients, probability bounds, and target give a
   rational linear program. An exact solver can add a block's
   current secant constraint whenever its interpolated risk is
   underestimated. The row cap gives finitely many such constraints.

.. prf:proof::

   At fixed scores split a feasible weight into its lower bound
   plus optional mass. For every threshold, the optional part of
   chart :math:`j` contributes at most
   :math:`(H_j-L_j)(r_j-\theta)_+` after the threshold is
   subtracted. The greedy worst distribution fills the optional
   capacities in decreasing score order. Choosing the threshold
   at its boundary score gives equality, including ties. When
   no optional mass is needed, a threshold at the maximum
   score gives equality. Thus the displayed inequalities are
   feasible precisely when the worst risk is at most :math:`\tau`.
   All scores are nondecreasing in each :math:`z_i`, so choosing
   the exact interpolated local risks preserves feasibility.
   This identifies the minimum with the private relaxation.


Subtotals arranged on a tree
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. prf:proposition:: Exact subtree budgets for unrestricted chart weights
   :label: prop-finite-design-tree-chart-subtotals

   Partition the active fitting faces into disjoint blocks indexed
   by a rooted tree. Each chart uses a single block or the two
   blocks on one edge. On each block all charts share the same
   coefficient direction, with nonnegative, chart-specific scales.
   Write :math:`g_i(s)` for the least local risk in that direction at
   block subtotal :math:`s` and :math:`\ell_i` for the block floor.

   After deducting unused fitting floors, fix an integer cap
   :math:`C\geq\sum_i\ell_i` and set
   :math:`u_i=C-\sum_{h\ne i}\ell_h`.
   At parent subtotal :math:`s`, let :math:`T_{ij}(s)` be the least
   allowed subtotal of child :math:`j` in :math:`[\ell_j,u_j]`
   that makes every chart on edge :math:`ij` meet the target.
   Set this threshold to infinity if no child subtotal suffices.

   Set :math:`G_i(s)=\infty` if a chart using only block :math:`i`
   fails its target. On the other allowed subtotals define

   .. math::

      G_i(s)=s+\sum_{j\text{ child of }i} M_j(T_{ij}(s)),
      \qquad
      M_i(t)=\min_{\substack{\ell_i\leq s\leq u_i\\s\geq t,\;s\in\mathbb Z}}G_i(s).

   The minimum over an empty set is infinity. At root :math:`r`,
   the least subtotal of a design within the cap is
   :math:`M_r(\ell_r)` if this value is at most :math:`C`.
   A larger value proves infeasibility within :math:`C`.

.. prf:proof::

   At fixed subtotals one can simultaneously realize each block's
   least local risk by an exact local allocation. The charts
   depend on that risk through nonnegative scale factors.
   With unrestricted evaluation weights the target must hold for
   each chart. Fixing the parent subtotal leaves each child
   subject to a lower bound :math:`T_{ij}(s)` because its local
   risk is nonincreasing. The remaining chart constraints in
   different child subtrees use disjoint blocks. The sum of
   their independent minima plus the parent subtotal is therefore
   optimal for the fixed parent subtotal. Induction from the
   leaves proves the recurrence. The per-block upper limits hold
   for every design within the cap, and the root test enforces
   the cap on the resulting total.

   Each child threshold is nonincreasing in the parent's
   subtotal, while each suffix minimum :math:`M_j(t)` is
   nondecreasing in :math:`t`. After the first subtotal with
   finite :math:`G_i`, the sum of the child terms is nonincreasing.
   Between consecutive drops of this sum, the objective increases
   by one per extra parent row. For each suffix defining
   :math:`M_i(t)`, its minimum can be found at the first finite
   subtotal in that suffix or at a subsequent drop.


Linearly interpolating the block risks also gives a convex
optimization problem once the root subtotal is fixed. Keep the
per-block upper limits derived from the cap. If the minimum over
integer root subtotals and real nonroot subtotals is :math:`L`, then
:math:`\lceil L\rceil` is a lower bound for integer designs within
:math:`C`. For a tree of :math:`K\geq2` blocks, rounding
up all nonroot subtotals preserves the chart constraints and
the integer upper limits. It gives a design with at most
:math:`\lceil L\rceil+K-2` rows. This design certifies feasibility
within :math:`C` whenever that row bound is at most :math:`C`.

.. prf:corollary:: Recovering the blocks of a tree from chart incidence
   :label: cor-finite-design-tree-chart-incidence

   Suppose the tree in
   :prf:ref:`prop-finite-design-tree-chart-subtotals`
   is connected and contains at least three blocks. Assume each
   common coefficient direction has positive entries and each
   edge carries a chart with positive scale on both endpoints.
   The partition of active faces by chart membership recovers
   the blocks exactly. The two-class chart supports then recover
   the tree edges.

.. prf:proof::

   All faces of a block occur in the same charts because every
   chart using the block has a positive coefficient on each face.
   Two nonadjacent blocks have different memberships since a chart
   on an edge incident to one cannot use the other. For two
   adjacent blocks, at least one endpoint has another incident
   edge in a connected tree of at least three vertices. A chart
   on that other edge distinguishes the two blocks.
   Thus the incidence classes separate every pair of blocks.
   Every two-block chart spans an edge and every edge has such a
   chart, giving the graph. To validate a proposed layout, require
   every nonzero chart support to span one or two recovered
   classes. Then verify proportionality within each class and
   that the resulting graph is a tree.

   Two blocks may have identical memberships if every chart
   uses both of them. In that case the incidence alone does not
   determine their partition.

.. prf:corollary:: Removing floor-feasible charts can expose a forest
   :label: cor-finite-design-floor-binding-chart-forest

   Under unrestricted weights, suppose the verified fitting blocks
   have proportional coefficient directions and each chart uses
   one block or two blocks. Discard any chart whose risk already
   meets the target at the fitting floors. If the graph of the
   remaining two-block chart supports is a forest, apply
   :prf:ref:`prop-finite-design-tree-chart-subtotals` to its
   connected components, including isolated blocks.
   Deduct the floors of fitting faces outside the verified blocks
   from the full row cap. Add the component minima and compare
   their sum with the remaining cap. Add back the unused floors
   when reporting the full-design minimum.

.. prf:proof::

   Increasing any row count weakly lowers every chart risk,
   so discarded charts remain feasible. The remaining charts
   constrain disjoint sets of blocks in distinct components.
   For a component, deduct the other components' fitting floors
   from the remaining cap to get a valid component cap. Every
   feasible global design respects these component caps. The
   sum of the independently attained component minima is a
   minimum for the verified blocks if it fits the remaining cap.
   If any component is infeasible or the sum exceeds that cap,
   no design fits the full cap.

   For example, let three singleton blocks have unit floors
   and target one. The two edges incident to the second block
   have coefficient :math:`3/5` on each endpoint. The remaining
   edge has coefficient :math:`1/10` on each endpoint and can
   be discarded. The path then requires four rows, attained
   at subtotals :math:`(1,2,1)`. An unused fitting face with
   floor one increases the full-design minimum to five.

.. prf:corollary:: Conditioning blocks whose removal leaves a forest
   :label: cor-finite-design-chart-cycle-cutset

   In the unrestricted problem with verified block directions
   and charts using at most two blocks, let :math:`S` be a set
   of blocks whose deletion leaves a forest of chart supports.
   Within a finite row cap, enumerate the allowed integer
   subtotals on :math:`S`. For each choice, enforce the charts
   supported entirely on :math:`S`, and deduct the chosen
   subtotals and unused fitting floors from the cap.
   An edge from :math:`i\in S` to :math:`j\notin S` gives
   a unary constraint on :math:`j`. Solve the remaining forest
   with these unary constraints. Taking the least feasible total
   across the choices gives the exact full-design budget.

.. prf:proof::

   Fixing a block subtotal fixes its optimal local risk.
   A chart on an edge to a remaining block requires
   :math:`b_jg_j(n_j)\leq\tau-a_ig_i(n_i)`. If the
   constraint is feasible, monotonicity turns it into a
   lower bound on the other subtotal. A chart on two fixed
   blocks is an exact check at their optimal local risks.
   The other chart constraints form the stated forest, whose
   least budget follows from
   :prf:ref:`cor-finite-design-floor-binding-chart-forest`
   with the reduced cap and the single-block requirements.
   Every capped design chooses one of the enumerated integers,
   and every accepted assignment combines to a feasible design.

   In particular, a single cycle can be reduced to a forest
   by fixing one of its block subtotals.

.. prf:corollary:: Subtree suffix minima increase by at most one
   :label: cor-finite-design-tree-suffix-increments

   For the suffix minima in
   :prf:ref:`prop-finite-design-tree-chart-subtotals`,
   for integer :math:`t` such that :math:`M_i(t)` and
   :math:`M_i(t+1)` are finite,

   .. math::

      0\leq M_i(t+1)-M_i(t)\leq1.

   Thus two finite endpoint values determine the whole interval
   whenever they are equal or differ by the interval length.
   In the first case all intermediate values are constant. In
   the second case they increase by one at each step.

.. prf:proof::

   The suffix feasible set shrinks as its lower bound increases.
   Take a minimizing design for :math:`M_i(t)`. If its subtotal
   at block :math:`i` is at least :math:`t+1`, the same design
   satisfies the higher requirement. Otherwise that subtotal is
   :math:`t`. Add one row at block :math:`i` and keep all other
   subtotals fixed. The new subtotal fits its fixed upper limit
   since the next suffix is nonempty. Local risk cannot increase,
   so the design stays feasible and costs one extra row.

   These suffix minima use the per-block upper limits before the
   final cap test. If both values fit the cap, their clipped
   counterparts have the same increment. Summing the increments
   between two finite endpoints gives the stated interval tests.

Bipartite chart blocks
~~~~~~~~~~~~~~~~~~~~~~

.. prf:proposition:: Exact cuts for bipartite chart block budgets
   :label: prop-finite-design-bipartite-chart-block-cut

   Use the disjoint fitting blocks and proportional chart directions
   of :prf:ref:`prop-finite-design-tree-chart-subtotals`, but allow
   any bipartite graph of two-block supports. Chart probabilities are
   unrestricted. For a finite total cap :math:`C`, the minimum
   subtotal of a feasible design within the cap, or infeasibility
   within the cap, is certified by a minimum cut. The cut can use
   just the first subtotal on each plateau of each incident
   required-subtotal function.

.. prf:proof::

   The local minima :math:`g_i(s)` are simultaneously attainable and
   nonincreasing in the block subtotal. Consequently a unary chart
   only raises its block floor. First deduct unused fitting floors,
   then apply these raised floors and set the individual integer caps
   as in :prf:ref:`prop-finite-design-tree-chart-subtotals`.
   Reject if the raised floors already exceed the total cap.

   For a two-block chart with positive scales :math:`a,b` on blocks
   :math:`i,j`, write :math:`R_{ij}(s)` for the first subtotal
   of :math:`j` in its allowed interval satisfying
   :math:`a g_i(s)+b g_j(R_{ij}(s))\leq\tau`. If no such subtotal
   exists, use one above the cap of :math:`j`. Define
   :math:`R_{ji}` using the same chart with its blocks reversed.
   Both functions are nonincreasing. For any allowed :math:`s` on
   block :math:`i`, if :math:`r=R_{ij}(s)` is above the floor of
   :math:`j`, the first later subtotal where the requirement drops
   is :math:`R_{ji}(r-1)`, provided that it lies within the cap of
   :math:`i`. This follows because the requirement drops precisely
   when the chart becomes feasible with :math:`j` fixed at
   :math:`r-1`. This also handles the sentinel because then
   :math:`r-1` is the cap of :math:`j`. A requirement that has
   reached the floor cannot drop further.

   Retain each block's floor and the first subtotal of every new
   plateau of every incident chart. For any feasible design in the
   individual intervals, lowering each block in turn to its preceding
   retained subtotal preserves feasibility against every allowed
   subtotal of each neighbor. Thus minimization over retained
   subtotals gives the same optimum as minimization over the full
   intervals.

   Use the two types of threshold variables and the chain arcs from
   :prf:ref:`prop-finite-design-robust-bipartite-cut`. For each
   retained subtotal :math:`s` on a left block, enforce the
   implication that a right subtotal below :math:`R_{ij}(s)` requires
   the left block to exceed :math:`s`. Map the right requirement
   to its first permitted retained subtotal, and use the source or
   sink for constant premises or consequences. At the actual left
   subtotal this implication is exactly the chart constraint. A
   smaller left subtotal generates a vacuous implication for that
   design because it already exceeds the smaller subtotal. Larger
   left subtotals require no more of the right block. Parallel
   charts each supply their own implications.

   The objective arcs have capacities equal to the differences of
   adjacent retained subtotals, so their cut costs telescope to rows
   above the raised floors. Give all other arcs a capacity larger
   than the sum of the objective capacities. If the minimum cut
   crosses one of these arcs the individual intervals contain no
   feasible vector. Otherwise it decodes a minimum-cost subtotal
   vector in those intervals. If its total exceeds :math:`C`, the
   original capped problem is infeasible because every design
   within :math:`C` lies in the intervals.

Each required subtotal can be evaluated with an exact local
budget inverse. A reverse inverse finds the next transition and
skips the intervening subtotals. The graph has one
node per retained subtotal above each floor and at most one
implication per incident chart at each retained left subtotal.

The exact reference function
``tools.risk_research.robust_bipartite_cut.minimum_bipartite_chart_block_subtotals``
accepts a supplied proportional block partition and a finite cap.


.. prf:corollary:: Recovering bipartite chart blocks from proportional columns
   :label: cor-finite-design-bipartite-chart-column-blocks

   Form the matrix with one row per chart and one column per fitting
   face. Set aside zero columns and their fitting floors. Group the
   remaining faces by equality of the columns after dividing each by
   its first positive entry. The resulting blocks have proportional
   directions. They satisfy the two-block and bipartite conditions of
   :prf:ref:`prop-finite-design-bipartite-chart-block-cut` if and only
   if some partition of the active faces does.

.. prf:proof::

   Within any block of an admissible partition the columns equal the
   column of chart scales multiplied by the respective positive
   entries of the fixed block direction. Therefore each such block is
   contained in one normalized-column class. Conversely, in a class,
   use each face's first positive entry as its direction coefficient
   and the shared normalized column as its chart scales. This recovers
   every original coefficient.

   Coarsening a partition by merging blocks cannot increase the number
   of blocks used by a chart. To check the graph condition, consider a
   class containing several blocks of an admissible partition. These
   blocks are used in exactly the same nonempty set of charts. Any
   chart using one of them uses them all, so there are at most two
   blocks in the class. If there are two, each chart using either one
   uses both and cannot use a third block. The two blocks thus form an
   isolated edge component in the original support graph. Merging
   them replaces that component by one vertex with unary charts.
   Every other component keeps its bipartition. This proves that the
   normalized-column partition works whenever an admissible partition
   exists. In the other direction it is itself such a partition.

The exact reference function
``tools.risk_research.robust_bipartite_cut.minimum_proportional_bipartite_chart_counts``
recovers the partition, applies the subtotal cut, and lifts the
subtotals to optimal face counts using local marginal allocation.
Faces with zero columns keep their fitting floors.


.. prf:corollary:: A one-row cover certificate for proportional chart blocks
   :label: cor-finite-design-proportional-block-cover

   Use the proportional block model of
   :prf:ref:`prop-finite-design-bipartite-chart-block-cut`.
   After imposing the unary charts' raised floors, keep the pair
   charts whose target fails at those floors. Suppose adding one row
   to either incident block alone makes each of these charts feasible.
   The least additional budget equals the minimum vertex-cover size
   in the graph of the remaining pair charts. The claim holds on
   arbitrary pair-support graphs. For bipartite graphs, maximum
   matching gives the cover size and an optimal allocation.

.. prf:proof::

   Any feasible design raises at least one block subtotal for each
   remaining pair chart. The set of raised blocks is therefore a
   vertex cover, and each raised block costs at least one row.
   Conversely, add one row to every block in a minimum cover
   and realize the local risk minima. Every remaining pair chart
   has an endpoint with the required increase. Monotonicity keeps
   all other charts feasible. The budget meets the finite cap
   exactly when the raised floors plus the cover size fit after
   deducting unused fitting floors.


.. prf:corollary:: Exact asymmetric alternatives for two-block chart targets
   :label: cor-finite-design-asymmetric-chart-block-cover

   Consider a pair chart that fails at the raised block floors
   :math:`\ell_i,\ell_j`. Let :math:`d_i,d_j` be the least positive
   increments that make this chart feasible when only the respective
   block is increased. Suppose both increments exist. When the
   extra rows on blocks :math:`i,j` are :math:`x_i,x_j`, the
   chart constraint is equivalent to
   :math:`x_i\geq d_i\ \text{or}\ x_j\geq d_j` on the entire
   nonnegative integer domain exactly when
   :math:`\min(d_i,d_j)=1`.

.. prf:proof::

   Suppose :math:`d_i=1`. If :math:`x_i\geq1`, the chart
   meets the target by monotonicity. If :math:`x_i=0`, the
   definition of :math:`d_j` makes the chart feasible exactly
   at :math:`x_j\geq d_j`. The same argument applies with
   the blocks reversed.

   For the converse, let :math:`\delta>0` be the deficit at
   the floors, meaning the chart risk there minus its target.
   On block :math:`i`, write :math:`D_i(k)` for the decrease
   in chart risk from placing :math:`k` extra rows there.
   Marginal allocation takes the largest available reciprocal
   risk decreases. Successive decreases are nonincreasing,
   so for :math:`d_i\geq2` the first :math:`d_i-1` rows
   give

   .. math::

      D_i(d_i-1)\geq\frac{d_i-1}{d_i}D_i(d_i)
      \geq\frac{\delta}{2}.

   If both thresholds are at least two, the same inequality
   holds for :math:`j`. The decreases add because the two
   blocks are disjoint. The increments
   :math:`(d_i-1,d_j-1)` thus meet the target and satisfy
   neither proposed alternative. This proves the converse.

If all remaining pair charts have this form and every incident
chart gives a block the same threshold :math:`d_i`, the
least additional budget is a minimum weighted vertex cover with
weights :math:`d_i`. In an optimum each block keeps its floor
or takes exactly :math:`d_i` extra rows. Any intermediate
increment can be removed without changing whether that block
satisfies the alternative on an incident chart. In particular,
the blocks with weights greater than one are an independent set.
If the support graph is bipartite, use a source arc of capacity
:math:`d_i` for each left vertex and a sink arc of capacity
:math:`d_j` for each right vertex. Direct each edge from left
to right with capacity greater than the sum of vertex weights.
The cut selects the left vertices on the sink side and the right
vertices on the source side. Each edge is covered because an
uncovered edge crosses a prohibitive arc. A cover defines a cut
with the same weight. The usual final total-cap test then applies.

On a bipartite graph with different thresholds at the same block,
retain the floor and every incident chart's first feasible
subtotal for that block. Rounding down to the preceding retained
subtotal preserves every alternative. Each chart contributes a
single implication from the right subtotal being below its
required threshold to the left subtotal reaching its required
threshold. Threshold chains and adjacent count increments give
the same minimum-cut objective as the general block cut.
An alternative above its individual cap is unavailable and
forces the other block to reach its threshold. The same rule
applies if that block can never meet the chart by itself. When
the other block needs one row, keeping it at its floor makes
the unavailable alternative the only possible way to meet the
target. Use the source terminal for an unavailable right
alternative or the sink terminal for an unavailable left one.

For example, with unit floors the constraint
:math:`3/s+1/t\leq13/4` holds exactly when :math:`s\geq2`
or :math:`t\geq4`. The two costs above the floors are one
and three rows.

.. prf:corollary:: A two-row cover certificate on arbitrary chart graphs
   :label: cor-finite-design-two-row-chart-block-cover

   Use disjoint fitting blocks with a common positive coefficient
   direction on each block and nonnegative chart-specific scales.
   Chart weights are unrestricted. Each chart uses at most two
   blocks, and the pair-support graph can be arbitrary. Local
   block risk minima are simultaneously attainable as in
   :prf:ref:`prop-finite-design-bipartite-chart-block-cut`.

   After imposing unary charts and removing pair charts that meet
   their targets at the raised floors, suppose both solo thresholds
   of each remaining pair chart are exactly two rows. The chart on
   blocks :math:`i,j` then imposes precisely
   :math:`x_i+x_j\geq2`, where :math:`x_i,x_j` are their
   integer increments. A bipartite matching on two copies of the
   block graph gives the least additional total, including when
   the original graph has odd cycles.

.. prf:proof::

   If either increment is at least two, the chart meets its
   target by the definition of the solo thresholds. One row
   on each block is also sufficient by the penultimate
   allocation in
   :prf:ref:`cor-finite-design-asymmetric-chart-block-cover`.
   A total below two raises at most one endpoint by one row,
   which fails by definition. This proves the equivalence.

   Make left and right copies :math:`i_L,i_R` of each block.
   For every original edge :math:`ij`, put edges
   :math:`i_L j_R` and :math:`j_L i_R` in the new bipartite
   graph. Any vertex cover defines :math:`x_i` as the number
   of selected copies of block :math:`i`. Covering both
   edges gives :math:`x_i+x_j\geq2`, and the total increment
   equals the cover size.

   Conversely, take any feasible increments and clip them
   at two, which preserves the edge constraints. Select
   :math:`i_L` if :math:`x_i\geq1` and :math:`i_R` if
   :math:`x_i=2`. On an edge with both increments positive
   the two left copies cover both new edges. If one increment
   is zero, its neighbor has increment two and both copies of
   the neighbor cover them. The cover size equals the clipped
   total. Thus a minimum cover in the doubled graph attains
   the least additional budget. Add the raised and unused
   floors before applying the total cap.

The graph calculation is available as
``tools.risk_research.robust_bipartite_evaluation.minimum_two_row_cover_increments``.
For a triangle of unit-floor singleton blocks, half-weight pair
charts at target :math:`7/10` have this form. Three extra rows,
one at each block, attain the least budget.


A common even threshold has a related certificate. Suppose each
binding pair has the same two solo thresholds :math:`d`, where
:math:`d` is even, and every split of :math:`d-1` extra rows
between its blocks fails. Then the chart constraint is
:math:`x_i+x_j\geq d`. Indeed, the first :math:`k\leq d` extra
rows on either block achieve at least :math:`k/d` of the deficit
by diminishing marginal gains. This proves sufficiency, and the
failure of all splits of :math:`d-1` gives necessity by
monotonicity. The least total is :math:`d/2` times the two-row
cover budget. Scale an optimal two-row cover to obtain the upper
bound. For the lower bound, sum :math:`x_i+x_j\geq d` over the
edges of a maximum matching on the doubled graph. Every original
block appears at most twice, so the total is at least :math:`d/2`
times the matching size. The equality of matching and cover sizes
on the doubled bipartite graph proves the claim.


.. prf:corollary:: Parity of uniform row demands on chart graphs
   :label: cor-finite-design-uniform-chart-cover-parity

   On any graph, let :math:`\tau_d` be the minimum total of
   nonnegative integer increments with :math:`x_i+x_j\geq d`
   on every edge. For integers :math:`t\geq0`,

   .. math::

      \tau_{2t}=t\tau_2,\qquad
      \tau_{2t+1}=t\tau_2+\tau_1,

   where :math:`\tau_1` is the minimum vertex-cover size
   and :math:`\tau_2` is the matching size on the doubled
   graph in :prf:ref:`cor-finite-design-two-row-chart-block-cover`.
   Each uniform demand can arise from equal-weight singleton
   pair charts with a common fitting floor and risk target.

.. prf:proof::

   The even case follows by scaling the two-row witness
   and summing the edge demands over a maximum matching
   in the doubled graph. The zero demand has zero minimum.

   For an odd demand :math:`2t+1`, take a feasible
   increment vector :math:`x` and select the vertices
   with :math:`x_i\geq t+1`. Any edge has at least one
   selected endpoint. Subtract one row from each selected
   vertex. An edge with just one selected endpoint still
   has at least :math:`2t` extra rows. If both endpoints
   are selected, their original total is at least :math:`2t+2`,
   so their new total is also at least :math:`2t`.
   Thus the original total is at least the sum of an even
   cover minimum and a unit cover minimum. Adding an
   optimal even cover to an optimal unit cover attains
   that sum.

   To realize any positive integer demand :math:`d` as a
   risk constraint, use singleton blocks with a common
   floor :math:`p>d^2` and use half-weight pair charts.
   Take the risk target

   .. math::

      \frac12\left(\frac1p+\frac1{p+d}\right).

   For total increment :math:`d`, convexity makes the
   risk largest when one block receives all :math:`d`
   extra rows. It therefore meets the target. Increased
   totals also meet it by monotonicity. For total increment
   :math:`d-1`, use the identity

   .. math::

      \frac1{p+x}=\frac1p-\frac{x}{p^2}
                 +\frac{x^2}{p^2(p+x)}.

   The sum of the two reciprocals at total increment
   :math:`d-1` is at least :math:`2/p-(d-1)/p^2`.
   The sum at total increment :math:`d` is at most
   :math:`2/p-d/p^2+d^2/p^3`, which is strictly smaller
   because :math:`p>d^2`. Thus every total below
   :math:`d` fails the risk target.

For any fixed positive even demand, the doubled matching
computes the exact budget in polynomial time. For any fixed
positive odd demand, computing the exact budget recovers
minimum vertex cover by subtracting the computable even term.
The reduction uses equal pair weights and holds on arbitrary
support graphs.


.. prf:corollary:: Exact doubled programs for varying even demands
   :label: cor-finite-design-varying-even-chart-demands

   Let each edge :math:`ij` require :math:`x_i+x_j\geq2d_{ij}`,
   with integer :math:`d_{ij}\geq0`. On the bipartite double,
   use nonnegative variables :math:`y_{i_L},y_{i_R}` and impose

   .. math::

      y_{i_L}+y_{j_R}\geq d_{ij},\qquad
      y_{j_L}+y_{i_R}\geq d_{ij}.

   The minimum sum of the :math:`y` variables has an integer
   optimum. Summing the two copies for each block recovers
   minimum-total integer increments on the original graph.

.. prf:proof::

   Any feasible original vector gives a feasible doubled
   vector by setting each copy to half its original value.
   The total is unchanged. The doubled minimum therefore
   gives a lower bound for the integer budget.

   At an extreme point of the doubled feasible polyhedron,
   keep the edges whose inequalities are tight. If a component
   of these edges has no variable equal to zero, add a small
   common amount to its left variables and subtract the same
   amount from its right variables. The reverse perturbation
   also preserves the tight constraints. Both perturbations
   respect the slack constraints for a small enough amount,
   so the point cannot be extreme. This includes an isolated
   variable as a one-vertex component. Every component at
   an extreme point thus has a zero variable. Propagating along
   the tight edges gives integers because their right-hand
   sides are integers.

   The optimum is attained at an extreme point. Indeed, the
   optimal face is nonempty and bounded by the finite sum of
   its nonnegative entries, so one of its extreme points is
   extreme in the feasible polyhedron. At this integer optimum,
   add the constraints for the two orientations of each edge.
   Their sum shows that :math:`x_i=y_{i_L}+y_{i_R}` is feasible
   on the original graph and has the same total, proving
   equality with the lower bound.

The doubled linear program has twice as many variables and
twice as many edge constraints. The reciprocal construction in
:prf:ref:`cor-finite-design-uniform-chart-cover-parity` also
realizes different even demands by using one sufficiently large
fitting floor and choosing the risk target of each edge separately.


.. prf:corollary:: Testing pair charts for a total-row threshold
   :label: cor-finite-design-pair-chart-row-sum-threshold

   Consider a pair chart on two disjoint proportional blocks.
   At integer subtotals above their imposed floors, let the
   local risk sequences be :math:`h_i(k),h_j(k)`, where
   :math:`k\geq0` is the increase and each sequence includes
   the positive coefficient of its block in the chart. Let the
   target be :math:`\tau` and the pair's combined allowance
   be :math:`B`. Define

   .. math::

      F(t)=\min_{0\leq k\leq t}\{h_i(k)+h_j(t-k)\}
      \qquad (0\leq t\leq B).

   If :math:`F(B)>\tau`, the chart is infeasible under the
   allowance. Otherwise let :math:`d` be the least
   :math:`t` with :math:`F(t)\leq\tau`. The chart constraint
   is exactly :math:`x_i+x_j\geq d` within the allowance if
   and only if

   .. math::

      \max\{h_i(d)+h_j(0),\ h_i(0)+h_j(d)\}\leq\tau.

.. prf:proof::

   Each local risk sequence is nonincreasing and discretely
   convex. Successive increases take the largest remaining
   marginal decrease in the corresponding block, so those
   decreases are nonincreasing. In particular :math:`F` is
   nonincreasing, and :math:`F(t)>\tau` excludes every split
   of a budget :math:`t<d`.

   For fixed :math:`d`, the sum :math:`h_i(k)+h_j(d-k)`
   is discretely convex as a function of :math:`k`.
   Along a discretely convex finite sequence the maximum is
   attained at an endpoint. Hence the two endpoint checks
   certify all splits of :math:`d`. Every allocation with
   total at least :math:`d` dominates one such split; by
   monotonicity it is feasible. Conversely, a pure
   total-row threshold must allow both endpoint splits at
   its first feasible total.

The value :math:`F(t)` can be computed by merging the two
nonincreasing lists of marginal decreases starting at the
imposed floors. One list represents each block. Their :math:`t`
largest decreases give the full decrease at the best split.
The first feasible total can therefore be located by binary
search. For demands one and two, the candidate totals have
only two and three splits respectively, so direct evaluations
suffice. When a collection of pair charts passes the test,
their thresholds can vary across edges and the mixed-demand
rounding result below applies.


The criterion also permits a search with only one evaluation
of :math:`F`. Let :math:`d` be the first total at which both
endpoint splits pass. The largest endpoint risk is
nonincreasing in the total, so binary search finds this
total, or certifies that no endpoint pair passes within the
allowance. For :math:`d>0`, the constraint is a pure
row-sum demand precisely when :math:`F(d-1)>\tau`.
Indeed, all splits at :math:`d` pass by convexity, and
every smaller total fails exactly when the preceding
total fails. The case :math:`d=0` imposes no increase.
A discrete convex search in the split coordinate evaluates
:math:`F(d-1)` with logarithmically many risk evaluations.
Together the two searches use :math:`O(\log(B+1))`
evaluations for a positive outer allowance :math:`B`.


.. prf:proposition:: Rounding exact mixed row demands by a tight-edge cover
   :label: prop-finite-design-mixed-cover-rounding

   For integer edge demands :math:`b_{ij}\geq0`, minimize
   :math:`\sum_i x_i` subject to :math:`x_i+x_j\geq b_{ij}`
   and :math:`x_i\geq0`. The real relaxation has a
   half-integral optimum :math:`z`. Fix any such optimum.
   The exact integer budget is

   .. math::

      \sum_i\lfloor z_i\rfloor+\operatorname{vc}(H),

   where :math:`H` contains the fractional vertices of :math:`z`
   and the edges between them that are tight at :math:`z`.
   An optimal integer allocation rounds up the vertices of a
   minimum cover of :math:`H` and rounds the others down.

.. prf:proof::

   The real optimum is attained at an extreme point, since its
   nonempty optimal face is bounded by the sum of its nonnegative
   coordinates. At an extreme point, consider the connected
   components of tight edges. A component containing a zero
   coordinate has integer values by propagation along its tight
   edges. A bipartite component without a zero admits positive and
   negative alternating perturbations, contradicting extremality.
   Each remaining component contains an odd cycle. Following the
   tight equalities along that cycle makes twice its starting
   coordinate an integer. Propagation along the remaining tight
   edges gives half-integers on the entire component.

   Write :math:`l_i=\lfloor z_i\rfloor` and
   :math:`u_i=\lceil z_i\rceil`. For any integer feasible vector
   :math:`y`, clamp each coordinate to :math:`[l_i,u_i]` to get
   :math:`w`. The only edges at which the lower endpoints
   could violate the demand have two fractional endpoints and
   are tight at :math:`z`. On such an edge,
   :math:`b_{ij}=l_i+l_j+1`. If both clamped coordinates
   equal their lower endpoints, the original coordinates were
   at most those endpoints and would have violated the edge.
   Hence :math:`w` is feasible.

   To compare costs, let :math:`r=y-w`. The direction
   :math:`r` preserves feasibility at :math:`z` for a
   sufficiently small positive step. A tight nonnegativity
   constraint is respected since :math:`z_i=0` implies :math:`w_i=0`.
   On a tight edge with integer endpoints,
   :math:`r_i+r_j=y_i+y_j-b_{ij}\geq0`.
   A tight edge cannot have exactly one fractional endpoint.
   When both endpoints are fractional, either both directions
   are nonnegative, or one original coordinate is below its
   lower endpoint. In the latter case, if
   :math:`y_i=l_i-a` for :math:`a>0`, feasibility gives
   :math:`y_j\geq u_j+a`, so :math:`r_i+r_j\geq0`.
   The remaining inequalities have positive slack at :math:`z`.

   Optimality of :math:`z` therefore gives
   :math:`\sum_i r_i\geq0`. Clamping cannot increase the
   cost. There is an integer optimum within the rounding
   intervals, and it is feasible exactly when the rounded-up
   vertices cover every edge of :math:`H`. Its cost is the
   sum of the lower endpoints plus the number rounded up,
   as claimed.


The same rounding result holds for positive row prices
:math:`w_i`. The optimal face remains bounded, and the
feasible direction comparison gives
:math:`\sum_i w_i r_i\geq0`. The integer optimum is the
cost of the lower endpoints plus a minimum weighted cover
of the tight graph on half-integral vertices, with vertex
weights :math:`w_i`.


.. prf:proposition:: Demand parity gives bipartite rounding deficits
   :label: prop-finite-design-parity-bipartite-rounding

   Let :math:`d_{uv}\geq0` be integer demands on the edges of a
   finite graph. Suppose there are labels :math:`c_v\in\{0,1\}`
   with :math:`c_u\oplus c_v=d_{uv}\bmod 2` on every edge,
   where :math:`\oplus` is addition modulo two. This is equivalent
   to every cycle containing an even number of odd demands.

   For any nonnegative half-integral vector :math:`z` satisfying
   :math:`z_u+z_v\geq d_{uv}` on every edge, let :math:`H` consist
   of the edges whose demands fail after rounding both endpoints
   down. Then :math:`H` is bipartite. The exact minimum
   among the feasible roundings of :math:`z` to its coordinatewise
   floors or ceilings is

   .. math::

      \sum_v\lfloor z_v\rfloor + \nu(H),

   where :math:`\nu(H)` is the maximum matching size.

.. prf:proof::

   Summing the label equations around any cycle gives zero modulo
   two. Conversely, in each component take a spanning tree and
   assign each vertex the parity sum along its tree path from the
   root. Every non-tree edge closes a cycle, so its demand parity
   agrees with the sum of its endpoint labels.

   Put :math:`l_v=\lfloor z_v\rfloor`. On a deficit edge the
   integer gap :math:`d_{uv}-l_u-l_v` is positive and is at most
   the sum of the two fractional parts, which is at most one.
   Both endpoints therefore have fractional part one half and
   :math:`d_{uv}=l_u+l_v+1`. Hence the colors
   :math:`c_v\oplus(l_v\bmod 2)` are opposite on every edge of
   :math:`H`. A rounding is feasible exactly when the rounded-up
   vertices cover :math:`H`. By K?nig's theorem a minimum
   cover of this bipartite graph has size :math:`\nu(H)`.

For example, on the square of a six-cycle give first-neighbor edges
demand three and second-neighbor edges demand two. Alternating
labels give the demand parities despite the triangles in the
support graph. The witness :math:`z_v=3/2` has the six-cycle as
its deficit graph. Rounding up three alternating vertices attains
the minimum budget :math:`6+3=9` among its roundings. Three
disjoint first-neighbor edges also give the lower bound nine on
the real objective, so this witness is optimal. For a relaxation
optimum in general, the global integer conclusion follows from
:prf:ref:`prop-finite-design-mixed-cover-rounding`.


.. prf:corollary:: A blockwise certificate for bipartite rounding deficits
   :label: cor-finite-design-block-parity-rounding

   Suppose every biconnected block of the support graph either
   is bipartite or admits the demand-parity labels of
   :prf:ref:`prop-finite-design-parity-bipartite-rounding`.
   Then the rounding-deficit graph of every feasible half-integral
   witness is bipartite, and the same matching formula applies.
   Bridges may be treated as two-vertex blocks.

.. prf:proof::

   Every simple cycle lies in a single block. In a bipartite block
   the support has no odd cycle. In a block with demand-parity
   labels the deficit edges are bipartite by
   :prf:ref:`prop-finite-design-parity-bipartite-rounding`,
   applied to the restriction of the witness. Thus the full deficit
   graph has no odd cycle.

For a strict example, glue a square with successive demands
:math:`(1,2,2,2)` to a triangle with demands :math:`(3,3,2)`
at a vertex incident to both demand-three edges. The square is
bipartite and has odd total demand. The triangle admits the
parity labels. The full graph therefore satisfies the blockwise
certificate even though it contains an odd cycle and its demands
have no global parity labels.


.. prf:lemma:: Odd cycles span each nonbipartite biconnected block
   :label: lem-finite-design-odd-cycle-basis

   In a finite simple nonbipartite biconnected graph, the edge
   incidence vectors of its odd simple cycles span the cycle
   space over :math:`\mathbb F_2`.

.. prf:proof::

   Fix an odd cycle :math:`C`. Any two distinct vertices
   :math:`a,b` have simple paths of both length parities between them.
   To see this, add a source adjacent to :math:`a,b` and a sink
   adjacent to the vertices of :math:`C`. Deleting any one original
   vertex leaves a connected graph with at least one of
   :math:`a,b` and at least one vertex of :math:`C`. By Menger's
   theorem there are two internally disjoint source-to-sink paths.
   Remove the added endpoints and truncate each link at its first
   contact with :math:`C`. The links start at :math:`a,b` and end
   at distinct vertices of :math:`C`. A link has length zero when
   its starting vertex lies on :math:`C`. The two arcs of
   :math:`C` between the contact vertices have opposite parities,
   and each arc with the links gives a simple path.

   Grow a subgraph from :math:`C` by adding paths with distinct
   endpoints in the current subgraph and all interior vertices
   outside it. These paths are open ears. Every component of the
   outside vertices meets the subgraph at two or more vertices,
   since a sole attachment would be a cut vertex. A path through
   such a component therefore supplies an ear. Once all vertices
   are present, each missing edge supplies an ear of length one.
   The subgraph stays biconnected at each step. After one vertex
   is deleted, the earlier subgraph is connected and every
   remaining piece of the new ear attaches to it.

   Each ear and one of the two old paths of opposite parity
   form an odd simple cycle. The resulting cycle is independent
   of the earlier cycles over :math:`\mathbb F_2` because it
   contains a new edge. The starting cycle contributes one
   vector, and each ear raises :math:`|E|-|V|+1` by one. As
   :math:`|E|-|V|+1` is the dimension of the connected graph's cycle
   space, the constructed odd cycles form a basis.


.. prf:corollary:: Odd-cycle form of the blockwise parity certificate
   :label: cor-finite-design-block-parity-odd-cycles

   The blockwise condition of
   :prf:ref:`cor-finite-design-block-parity-rounding` holds if and
   only if every odd simple support cycle has even total demand.

.. prf:proof::

   An odd cycle lies in one nonbipartite block. When that block
   admits demand-parity labels, the labels sum to zero modulo
   two on the cycle. Conversely, in each nonbipartite block
   the demand-parity functional on edge vectors vanishes on
   every odd cycle. By :prf:ref:`lem-finite-design-odd-cycle-basis`
   it vanishes on the whole cycle space. Hence every cycle in the
   block has even total demand, which is equivalent to the parity
   labels by :prf:ref:`prop-finite-design-parity-bipartite-rounding`.
   Bipartite blocks already qualify for the certificate.


.. prf:proposition:: Odd-cycle obstruction for bipartite rounding deficits
   :label: prop-finite-design-odd-cycle-rounding-obstruction

   There is a nonnegative feasible half-integral witness with a
   nonbipartite rounding-deficit graph if and only if the support
   contains an odd simple cycle of odd total demand whose unique
   solution obtained by making all cycle edges tight is
   nonnegative and satisfies every chord demand.

.. prf:proof::

   Take an odd simple cycle in a nonbipartite deficit graph.
   The deficit-edge calculation in
   :prf:ref:`prop-finite-design-parity-bipartite-rounding` shows
   that each edge is tight and has two fractional endpoints.
   On an odd cycle of length :math:`k`,
   write :math:`d_i` for the demand on its edge from vertex
   :math:`i` to vertex :math:`i+1`, with indices modulo :math:`k`.
   Alternating the tight equalities gives the unique solution

   .. math::

      2z_i=\sum_{j=0}^{k-1}(-1)^j d_{i+j}.

   Conversely, adjacent alternating sums add to :math:`2d_i`,
   so these values satisfy the tight equalities. The parity of
   every doubled value equals the parity of the total cycle
   demand. Thus the solution from a fractional deficit cycle
   has odd total demand, and its nonnegativity and chord
   inequalities follow from feasibility of the witness.

   If a cycle satisfies the stated conditions, its tight
   solution has strictly half-integral coordinates. Assign
   every vertex outside the cycle the maximum edge demand as
   a nonnegative integer. This satisfies all other constraints
   because the cycle coordinates are nonnegative and all chords
   have been checked. Rounding down misses every cycle edge,
   so the deficit graph contains that odd cycle.

The chord condition can decide the outcome. A five-cycle with
unit demands has a deficit cycle at the constant witness
:math:`z_v=1/2`. Adding a chord of demand two makes this witness
infeasible. The new triangle has even total demand, and the
five-cycle is the only remaining odd-total odd cycle. It defeats
the blockwise certificate in
:prf:ref:`cor-finite-design-block-parity-odd-cycles`.
Every feasible half-integral witness on the chorded graph still
has a bipartite deficit graph.


.. prf:proposition:: Exact rounding covers on mixed blocks
   :label: prop-finite-design-mixed-block-rounding-cover

   Let every biconnected block of a unit-weight vertex-cover graph
   be bipartite, a clique, or a simple cycle. A minimum cover can be
   found by two-state dynamic programming on the block incidence
   forest. Given the decomposition and block types, at most two
   unweighted bipartite vertex-cover solves per bipartite block
   suffice. The remaining graph and vertex-count operations,
   including reconstruction, are linear in the number of vertices
   and edges.

.. prf:proof::

   Use a node for every vertex and every block, with an
   incidence edge for each membership. This is a tree in
   each connected component, with non-articulation vertices as
   leaves. Treat a bridge as a two-vertex block. Root the tree
   at an original vertex and set :math:`F_v(s)` to the minimum
   subtree cost when vertex :math:`v` has selection state
   :math:`s\in\{0,1\}`. This cost includes :math:`s` for
   :math:`v` itself. For a child block :math:`B` of :math:`p`,
   let :math:`G_B(s)` be its subtree cost with :math:`p` fixed
   to state :math:`s`, excluding the cost of :math:`p`.

   The distinct child subtrees have disjoint choices, so

   .. math::

      F_v(s)=s+\sum_{B\text{ child of }v}G_B(s).

   Every conditioned state is feasible by selecting all other
   vertices in the subtree. Changing :math:`v` from excluded
   to included relaxes the edge constraints in each child block,
   while its own cost remains outside each :math:`G_B`.
   Thus :math:`G_B(1)\le G_B(0)` and the integer differences
   :math:`\Delta_v=F_v(1)-F_v(0)` are at most one.

   In block :math:`B` with parent :math:`p`, start with the
   constant :math:`\sum_{v\in B\setminus\{p\}}F_v(0)`.
   Selecting a vertex :math:`v\ne p` adds :math:`\Delta_v`.
   Force every neighbor of :math:`p` in :math:`B` when
   :math:`p` is excluded. Also force each nonparent vertex
   with :math:`\Delta_v\le0`, since including it weakly reduces
   cost and can only help cover edges. Delete :math:`p` and
   the forced vertices, together with their incident edges.
   The only remaining constraints are the vertex-cover
   constraints on the induced residual graph. Every remaining
   vertex has :math:`\Delta_v=1`. Consequently
   :math:`G_B(s)` is the starting constant, plus the
   differences of the forced vertices, plus the minimum
   cardinality of a residual cover.

   A bipartite residual uses matching and cover reconstruction.
   A residual clique with :math:`q` vertices needs
   :math:`\max(0,q-1)` vertices. Deleting the parent from a
   simple cycle leaves a path, and further deletions split
   it into paths. In each run of :math:`q` vertices, selecting
   every second vertex starting from the second covers all edges
   with :math:`\lfloor q/2\rfloor` vertices. A matching of that
   size proves minimality.

   Store the nonparent choices for each state of each block.
   At the root take the smaller of its two state costs.
   Following the stored choices toward the leaves reconstructs
   the cover, with each selected vertex paid for once in its
   own :math:`F_v`. Sum over the connected components. An
   isolated vertex contributes zero. The block edge sets
   partition the edges and the total vertex memberships in
   nontrivial blocks are at most twice the number of edges.
   Two scans and stored choices per block therefore give the
   stated overhead apart from the bipartite solves.

Applied to the deficit graph of a fixed feasible half-integral
witness, the cover gives its cheapest floor-or-ceiling rounding.
For an optimal witness of the relaxation, the global integer
conclusion follows from
:prf:ref:`prop-finite-design-mixed-cover-rounding`.


.. prf:corollary:: Split blocks in tight-graph rounding
   :label: cor-finite-design-split-block-tight-rounding

   The block-tree cover method of
   :prf:ref:`prop-finite-design-mixed-block-rounding-cover` also
   accepts split blocks, whose vertices can be partitioned into a
   clique and an independent set.
   A split block with :math:`v` vertices and :math:`e` edges needs
   :math:`O(v+e)` graph operations to recognize the partition, solve
   both conditioned residual covers, and store the choices for
   reconstruction. The other block types have their previous costs.

.. prf:proof::

   Let :math:`d_1\ge\cdots\ge d_v` be the degrees in a nonempty block
   and let :math:`k` be the largest index with :math:`d_k\ge k-1`.
   The degree condition for split graphs goes back to
   :cite:t:`hammer1981splittance`. To see that it gives a partition
   even when degrees tie, suppose a split partition exists and take
   one with a maximum clique part :math:`K`. Write :math:`r=|K|`.
   Every vertex in :math:`K` has degree at least :math:`r-1`.
   Each outside vertex has degree at most :math:`r-1` because the
   outside is independent and a vertex adjacent to all of :math:`K`
   could join it. Hence :math:`k=r`.

   Take any :math:`k` highest-degree vertices as :math:`C` and let
   :math:`I` be the rest. The degree sums on the two sides equal
   those of the original split partition. Subtracting the two sums
   cancels every crossing edge, so, writing :math:`e(S)` for the
   number of edges induced by :math:`S`,

   .. math::

      2e(C)-2e(I)=k(k-1).

   Since :math:`2e(C)\le k(k-1)` and :math:`e(I)\ge0`, the set
   :math:`C` is a clique and :math:`I` is independent. On an arbitrary
   block the same equality verifies the computed partition. Counting
   degrees and grouping vertices by degree :math:`0,\ldots,v-1`
   identifies :math:`C` and verifies the equality in linear time.

   In either conditioned state of the parent vertex, delete the
   parent and the vertices forced into the cover by the block-tree
   recurrence. The surviving subsets :math:`C'` and :math:`I'`
   still split the residual graph. An independent set either lies
   within :math:`I'` or contains one vertex :math:`u` of :math:`C'`.
   In the latter case it can also contain every vertex of :math:`I'`
   outside the neighbor set :math:`N(u)`. Thus the largest independent
   set has size

   .. math::

      \max\bigl(\{|I'|\}\cup
        \{1+|I'|-|N(u)\cap I'|:u\in C'\}\bigr).

   Scan residual edges once to count these neighbors and reconstruct
   an independent set from a maximizing choice. Its complement is a
   minimum residual cover. This calculation also handles an empty
   residual and a residual with only one of the two parts. Each of
   the two states therefore uses linear work. Summing block edge
   counts and memberships gives the claimed bound for the added
   block type.

For example, a triangle with two independent vertices each joined to
all three triangle vertices is a single split block. The triangle is a
minimum cover, and its size is certified by the maximum independent
set of size two. Assign the triangle vertices :math:`a,b,c` the
values :math:`3/2,5/2,7/2` and the independent vertices :math:`u,v`
the values :math:`1/2,3/2`. Give each edge the sum of its endpoint
values as demand. The whole block is tight, and weighting the edges
of the cycle :math:`u,a,v,b,c,u` by :math:`1/2` certifies optimality
for the relaxation. The floors sum to seven, so
:prf:ref:`prop-finite-design-mixed-cover-rounding` certifies a minimum
integer total of ten.


.. prf:corollary:: Block-tree rounding with positive row prices
   :label: cor-finite-design-weighted-block-tight-rounding

   Suppose every block of the tight rounding graph is bipartite,
   a clique, a simple cycle, or a split graph. With positive rational
   row prices, the integer minimum from an optimal half-integral
   witness is obtained with at most two weighted bipartite covers
   per bipartite block. Given the decomposition and block types, all
   other work to compute the cover is linear in the size of the
   tight rounding graph. Obtaining the full integer allocation and
   its cost adds one pass over the original vertices. The operation
   counts treat each rational addition, subtraction, multiplication,
   or comparison as one operation.

.. prf:proof::

   Use the rooted incidence forest and the states :math:`F_v(s)`
   and :math:`G_B(s)` of
   :prf:ref:`prop-finite-design-mixed-block-rounding-cover`.
   With price :math:`w_v`, the vertex recurrence is

   .. math::

      F_v(s)=w_v s+\sum_{B\text{ child of }v}G_B(s).

   In a block with parent :math:`p`, selecting a nonparent vertex
   :math:`v` adds :math:`\Delta_v=F_v(1)-F_v(0)` to the cost with
   that vertex omitted. Include the neighbors of :math:`p` when
   :math:`p` is omitted. Include every vertex with
   :math:`\Delta_v\le0`, since this weakly decreases cost and covers
   more edges. After paying for these forced choices and deleting
   them and the parent, the residual cover has positive prices
   :math:`\Delta_v`.

   A bipartite residual uses a weighted cover. A clique can omit at
   most one vertex, so omit one of greatest price if the residual
   is nonempty. Removing the parent from a cycle leaves a path,
   and deleting the forced vertices leaves paths. On a path with
   vertex prices :math:`q_1,\dots,q_m`, the greatest omitted price
   among the first :math:`i` vertices is

   .. math::

      A_i=\max(A_{i-1},A_{i-2}+q_i),\qquad A_0=A_{-1}=0.

   In a split residual with clique :math:`C'` and independent set
   :math:`I'`, the same two types of independent sets as in
   :prf:ref:`cor-finite-design-split-block-tight-rounding` give the
   greatest omitted price

   .. math::

      \sum_{v\in I'}\Delta_v+\max\left(\{0\}\cup
       \left\{\Delta_u-\sum_{v\in I'\cap N(u)}\Delta_v:u\in C'\right\}\right).

   Scan the crossing edges to obtain the neighbor-price sums and
   keep a maximizing choice. Complement the omitted sets to obtain
   covers. The path recurrence and split formula also handle empty
   residuals. Each block is solved for the two parent states. The
   stored choices reconstruct a minimum weighted cover on the
   incidence forest, with each price paid once. Each state scans
   the vertices and edges of its block a fixed number of times,
   apart from a bipartite cover solve. Edges occur in one block,
   and the total vertex memberships of nontrivial blocks are at most
   twice the edge count. Isolated vertices contribute zero. The weighted
   rounding rule of :prf:ref:`prop-finite-design-mixed-cover-rounding`
   converts this cover to a minimum integer chart allocation by adding
   one at exactly its selected vertices. Sum the costs of the floors
   on all original vertices and add the cover cost.

For the split example above, take the prices of :math:`a,b,c,u,v`
to be :math:`3,13,15,6,5`, respectively. The edge weights
:math:`1,2,3,10,5` around :math:`u,a,v,b,c,u` sum to these prices at
their incident vertices and certify the same fractional allocation.
The unique cheapest cover omits :math:`c` and includes the other
four vertices, for an increase costing :math:`27`. The floors cost
:math:`79`, giving an integer optimum of :math:`106`.


.. prf:corollary:: Scaling a doubled chart cover by a common demand factor
   :label: cor-finite-design-common-chart-demand-factor

   Suppose every positive row-sum demand is divisible by
   :math:`g\ge1`. Choose an integral optimum of the doubled
   program with demands divided by :math:`g`. Such an
   optimum exists by the integrality proof in
   :prf:ref:`cor-finite-design-varying-even-chart-demands`.
   Multiply the average of the two copies by :math:`g` to
   obtain an optimal half-integral solution for the original
   demands. Apply the tight-edge rounding from
   :prf:ref:`prop-finite-design-mixed-cover-rounding` at the
   original scale.

.. prf:proof::

   Multiplication by :math:`g` maps the reduced doubled
   feasible set bijectively to the original one, with
   objective multiplied by :math:`g`. Each copy is
   integral before scaling, so their scaled average is
   half-integral and minimizes the original relaxation.
   The integer rounding result applies to this optimum
   and the original right-hand sides. If :math:`g` is
   even, the scaled average is already integral.

In a threshold-cut implementation, each block therefore
needs labels only through its largest reduced incident
demand. In particular, a uniform positive demand of any
size needs only labels zero and one on each nonisolated
block in the doubled graph.

The constraints and objective separate over connected components of
the positive-demand graph. Each component can use its own common
factor and choose between its reduced threshold cut and another exact
solver. Restore the original demand scale before any integer rounding
in that component. Components with an even scale have integral counts
and contribute no edges to the tight rounding graph. Isolated blocks
contribute zero increments.


.. prf:corollary:: Exact budgets for affine families of mixed row demands
   :label: cor-finite-design-affine-demand-rounding

   Let :math:`b_{ij}\ge0` be integer base edge demands and
   let :math:`w_i>0` be rational row prices. Choose an optimal
   half-integral real allocation :math:`z` and optimal dual
   edge weights :math:`\gamma_{ij}\ge0`. Write
   :math:`a_i=\sum_{j\sim i}\gamma_{ij}\le w_i` and
   :math:`L=\sum_i w_i z_i`. Let :math:`I` be the minimum
   integer price for the base demands.

   For an integer :math:`g\ge1` and an integer vector
   :math:`t`, set

   .. math::

      b_{ij}(g,t)=g b_{ij}+t_i+t_j.

   Suppose :math:`g z+t\ge0` and :math:`t_i=0` when
   :math:`a_i<w_i`. An edge with a nonpositive updated
   demand is automatically feasible. The least integer
   price is

   .. math::

      gL+\sum_i w_i t_i+
      \begin{cases}
        0, & g\text{ even},\\
        I-L, & g\text{ odd}.
      \end{cases}

   One can reuse a single weighted tight-edge cover of
   :math:`z` to construct an optimum for every admissible
   odd :math:`g` and shift :math:`t`.

.. prf:proof::

   The vector :math:`g z+t` satisfies each updated edge by
   the original slack multiplied by :math:`g`. It is
   nonnegative by assumption. The original dual weights
   remain feasible since the prices and incidence matrix
   are unchanged. Their objective for the updated demands is

   .. math::

      g\sum_{ij} b_{ij}\gamma_{ij}+\sum_i a_i t_i
      =gL+\sum_i w_i t_i.

   This equals the price of :math:`g z+t` and proves its
   real optimality. If :math:`g` is even, the vector is
   integer. If :math:`g` is odd, the fractionally valued
   vertices and their tight edges are exactly those of
   :math:`z`. A fractional edge that is tight has positive
   demand, since both endpoints are nonnegative half-integers.
   Dropping nonpositive edges therefore leaves that graph
   unchanged.

   Let :math:`S` be a least-price vertex cover of the tight
   graph on the fractional vertices. By
   :prf:ref:`prop-finite-design-mixed-cover-rounding`,
   :math:`\lfloor g z+t\rfloor+\mathbf 1_S`
   is optimal. Its price exceeds the real optimum by the
   price of :math:`S` minus half the price of all fractional
   vertices. This is the same difference :math:`I-L` as at
   the base demands.

For example, take a triangle with demands :math:`1,3,3`
on edges :math:`12,13,23` and prices :math:`2,3,4`.
The count vector :math:`(1/2,1/2,5/2)` and edge weights
:math:`(1/2,3/2,5/2)` certify real cost :math:`25/2`.
The least-price tight cover consists of vertices one and
two, so :math:`I=13`. Under shift :math:`t=(2,1,0)`
the exact prices for :math:`g=1,2,3,4` are
:math:`20,32,45,57`.


.. prf:proposition:: Reserving work for independent component solves
   :label: prop-finite-design-component-work-reserve

   Consider exact half-integral covering solves on the connected
   components of the positive-demand graph. Suppose work is
   counted in additive integer units and an allowance for later
   steps has already been set aside. First solve the components
   without a certified fallback and subtract their actual work.
   Assume these solves succeed within the available
   allowance. For each remaining component :math:`i`, suppose an
   exact fallback is guaranteed to complete within :math:`f_i`
   units. Write :math:`R` for the remaining allowance and
   :math:`F=\sum_i f_i` for the total fallback bound.

   If :math:`R\geq F`, all remaining components can be solved
   within the allowance. An alternative exact route on component
   :math:`i`, such as a threshold cut, may be tried with a cap
   :math:`0\leq t_i\leq\min(f_i,R-F)` using the current values
   of :math:`R` and :math:`F`. Abort before a charge would
   exceed the cap and subtract all work already spent. Use the
   fallback if the trial returns no exact solution.

.. prf:proof::

   On a successful trial, at most :math:`f_i` is spent and the
   remaining fallback bound is :math:`F-f_i`. On an unsuccessful
   trial, the trial and fallback spend at most :math:`t_i+f_i`,
   leaving at least :math:`R-t_i-f_i\geq F-f_i`. In either case
   the new allowance covers every unprocessed fallback. Induction
   proves completion and preserves the allowance set aside for
   later steps. By component separation and
   :prf:ref:`cor-finite-design-common-chart-demand-factor`,
   restoring each scale yields a global half-integral optimum.
   Integer rounding then uses the original demands as in
   :prf:ref:`prop-finite-design-mixed-cover-rounding`.

In particular, the cap :math:`\min(f_i,\lfloor(R-F)/2\rfloor)`
spends at most half the current slack on a failed trial. The
completion guarantee uses the actual work of the required solves.
It can apply even when their upper bounds would have exhausted
the allowance during planning.


.. prf:corollary:: An aggregate work check for disconnected tight covers
   :label: cor-finite-design-disconnected-tight-cover-work

   Fix an optimal half-integral witness and its tight rounding
   graph :math:`H`. Suppose that the remaining allowance is :math:`W`
   and :math:`R` units suffice to reconstruct the rows for every
   minimum-total rounding of this witness. For each component
   :math:`H_i`, attempt to prepare an exact cover plan with
   a certified solve bound :math:`b_i`. Preparation reads the graph
   and stores a plan without consuming the solve allowance.

   If every component has a plan and :math:`\sum_i b_i\le W-R`,
   executing the plans gives a minimum cover of :math:`H` and retains
   at least :math:`R` work units. If a component has no plan or the
   running sum exceeds :math:`W-R`, the existing cover algorithm can
   start with its original inputs and full allowance.

.. prf:proof::

   The tight edges are partitioned by components with pairwise
   disjoint vertex sets. Restricting a cover to each component gives
   a feasible cover there. Conversely, the union of minimum covers
   is feasible, with total size equal to the sum of the component
   minima. The union is therefore minimum and the rounding rule of
   :prf:ref:`prop-finite-design-mixed-cover-rounding` applies.

   After solving the first :math:`j` components, the spent work is
   at most :math:`\sum_{i\le j}b_i`. The remaining allowance covers
   :math:`R` plus the bound for the unsolved components. These
   inequalities apply to every starting order of the plans. They
   leave enough work to reconstruct any of the certified roundings,
   including when separate solves use different choices at ties.
   Preparing all plans before executing any of them ensures the
   original inputs and solve allowance are available on refusal.

The planning pass is a scan of the tight components and the data
needed for their bounds. A direct cover needs a fixed number of
scans. A bipartite plan can use
:prf:ref:`cor-finite-design-matching-phase-work`. For a mixed block
plan with supplied deletion sets, the bound can add the work of
the conditioned matching solves from
:prf:ref:`cor-finite-design-block-local-bipartite-deletion`.
It also includes the block-state bookkeeping, witness recovery,
and the work for each deletion-set choice, including choices
rejected before matching. For the reference unit-price remainder
solver, on a conditioned residual with :math:`v` vertices,
:math:`e` edges, and :math:`k` supplied deletion vertices, a safe
charge for that solve is

.. math::

   v+k+e+2^k\bigl(4v+2e+(b+1)(v+2e)\bigr),

where :math:`b` bounds the successful phases by
:prf:ref:`cor-finite-design-matching-phase-work`. This reference
solver charges at most :math:`v+2e` for each phase and the final
search. The first terms
build the graph. Each choice charges at most :math:`4v+2e` before
any match because edges are assigned to disjoint groups and are
counted at most twice. Its remaining matching graph has no more
vertices or edges than the conditioned residual.

The separate reconstruction allowance can be obtained from
:prf:ref:`cor-finite-design-batched-reconstruction-work`.
If the original cover solver has already solved some components
exactly, keep those covers and apply the check to the remaining
components with the work allowance at that point.

The demand graph may be connected when its tight graph is
disconnected. Take two copies of the five-vertex block from
:prf:ref:`cor-finite-design-block-local-bipartite-deletion` and add
a common vertex with a floor of two and one demand-three edge to
each copy. Use demand three on the remaining edges. The real witness
has value two at the common vertex and :math:`3/2` on both copies.
It attains the lower bound of two from the common vertex and
:math:`15/2` from each copy. The two added edges already meet demand
at the floors. The tight fractional components are the original
copies, and their minimum integer totals of eight give an overall
minimum of eighteen.


.. prf:corollary:: A work lower bound for the unit threshold cut
   :label: cor-finite-design-unit-threshold-cut-work

   Start a single residual search from zero flow on one unsplit
   network. Suppose the search charges the length of each adjacency
   row it visits, including zero-capacity entries. The source has
   exactly :math:`S` outgoing arcs, all of unit capacity, and no
   incoming original arcs. Their heads are pairwise distinct vertices
   outside source and sink. None of their adjacency rows has an entry
   for the sink. Let :math:`r_1\leq\cdots\leq r_S` be the sorted lengths
   of those rows. If an integer :math:`F\geq0` lower-bounds the maximum
   flow, the breadth-first augmenting-path algorithm charges at least

   .. math::

      (F+1)S + \sum_{j=1}^{S} r_j\min(F,S-j+1)

   search units. The work to build the network is separate. If only a
   common row lower bound :math:`r_j\geq D` is available, this implies
   the lower bound :math:`(F+1)S + D F(2S-F+1)/2`.

.. prf:proof::

   Every augmenting path starts with a unit arc, sends at most one
   unit, and cannot revisit the source. At least :math:`F` augmentations
   take place. Before augmentation number :math:`i+1`, at most
   :math:`i` source arcs are saturated. Each breadth-first search scans
   the source row, so the first :math:`F` augmentations and the terminal
   search together charge at least :math:`(F+1)S`.

   Immediately after the source visit, the queue contains at least
   :math:`S-i` distinct unsaturated neighbors. None can reach the sink
   in one step, so the algorithm visits them all before discovering the
   sink. Their total row length is at least the sum of the smallest
   :math:`S-i` lengths. In the first :math:`F` augmentations the
   length at position :math:`j` appears in this bound whenever
   :math:`0\leq i<F` and :math:`i\leq S-j`. This gives the stated
   coefficient of :math:`r_j`. Replacing each length by :math:`D`
   gives :math:`D\sum_{i=0}^{F-1}(S-i)`.

In an unsplit doubled chart cover with unit threshold costs, combine
repeated requirements on a block pair by taking their maximum demand.
In this simple demand graph, the maximum incident demand :math:`m_i`
at block :math:`i` gives the number of source neighbors in its right
copy. The row for threshold :math:`k\in\{1,\ldots,m_i\}` has a reverse
source entry, one chain entry for each adjacent threshold, and a
separate implication for every incident demand at least :math:`k`.
These counts give the row lengths by threshold. Any matching in the
original demand graph gives a flow
lower bound :math:`F` equal to twice the sum of its demands. In each
of the two orientations of a matched edge of demand :math:`d`, its
:math:`d` threshold implications yield distinct unit paths from
source to sink, and matching edges use disjoint blocks.

If the solver first splits the network into nonterminal components,
apply the bound to each residual search with its own row lengths,
:math:`S`, and :math:`F`, then sum. Each of the certified unit paths
has both internal vertices in one component, so its contribution to
:math:`F` belongs to that component's search.

.. prf:corollary:: A work bound at a unit-cut search checkpoint
   :label: cor-finite-design-unit-cut-checkpoint-work

   Continue a search from
   :prf:ref:`cor-finite-design-unit-threshold-cut-work`
   at a checkpoint before the next breadth-first search
   with current flow value :math:`f`. Let :math:`s` of the
   :math:`S` source arcs remain unsaturated. Sort the fixed row
   lengths of their heads as :math:`d_1\le\cdots\le d_s`.
   If :math:`F` is an integer lower bound on the maximum flow,
   put :math:`t=\max(0,\lceil F-f\rceil)`. Completing the search and
   returning its cut requires at least

   .. math::

      (t+1)S+\sum_{j=1}^{s} d_j\min(t,s-j+1)

   additional search units. If the algorithm stops at a
   prescribed flow value of at least :math:`F` without a terminal
   search, omit the final :math:`S` from this bound.

.. prf:proof::

   Every augmentation adds at most one unit and can saturate
   at most one currently unsaturated source arc. Its path never
   revisits the source, so saturated source arcs stay saturated.
   At least :math:`t` augmentations are required to reach
   :math:`F`, and :math:`t\le s` follows from :math:`F\le S` and
   :math:`f\ge S-s`. After :math:`i` more augmentations, the
   algorithm scans the entire source row and queues at least
   :math:`s-i` distinct checkpoint heads at distance one. None
   of those rows can discover the sink directly. The
   breadth-first search therefore scans all their rows before
   discovering the sink.

   The lengths of these rows sum to at least the sum of the
   :math:`s-i` smallest lengths at the checkpoint. Over the
   first :math:`t` successful searches, the length :math:`d_j`
   appears in this lower bound exactly :math:`\min(t,s-j+1)`
   times. The source is scanned at each of those searches and
   once more at the final unsuccessful search when returning
   a cut.

This bound uses the remaining unsaturated source arcs, including
their actual row lengths. In the bipartite double with one unit
threshold per vertex, a perfect matching gives :math:`F=S` and
hence :math:`t=s` for integral flow. A smaller matching gives
a valid bound with
fewer necessary augmentations.


.. prf:corollary:: A matching certificate for the half-integral bound
   :label: cor-finite-design-half-integral-cover-matching-certificate

   With unit row prices and integer edge demands :math:`b_{ij}`,
   a maximum-weight matching on the bipartite double gives twice
   the optimum of the real relaxation in
   :prf:ref:`prop-finite-design-mixed-cover-rounding`.
   Both copies of an original edge have weight :math:`b_{ij}`.
   Consequently twice a feasible original vector :math:`2z`
   and a matching with total edge weight :math:`\sum_i 2z_i`
   certify optimality of the half-integral allocation :math:`z`.

.. prf:proof::

   Impose demand :math:`b_{ij}` on each copied edge. Duplicating
   any feasible original vector doubles its objective. Conversely,
   averaging the left and right coordinates of each vertex in a
   feasible doubled vector satisfies the original demands.
   The objective of the average is half the doubled cost.

   The dual of the doubled covering program assigns nonnegative
   edge variables with total at most one at every copied vertex.
   Its objective weights are the edge demands. Its extreme points
   are matchings. Indeed, a cycle of fractional edges admits
   alternating perturbations in both directions. A component of
   fractional edges without a cycle has a path between two
   leaves. The degree bounds are slack at its ends, and alternating
   perturbations along the path give the same contradiction to
   extremality. An integral edge of value one cannot meet a
   fractional edge because of the degree bound. Thus strong
   duality gives a matching attaining the doubled minimum.
   The doubled primal has an integer optimum by the tight-edge
   argument in
   :prf:ref:`cor-finite-design-varying-even-chart-demands`,
   which applies to arbitrary integer right-hand sides on the
   bipartite double. Averaging that optimum produces a
   half-integral original minimizer.

   For verification, sum the original demand inequalities on
   the edges of the proposed matching. Each original coordinate
   occurs at most twice because each copy is matched at most
   once. The matching weight is at most twice any feasible
   real objective. Equality with the supplied feasible objective
   therefore certifies optimality.

The exact verifier
``tools.risk_research.robust_bipartite_evaluation.verify_half_integral_cover_budget``
checks feasibility and equality using integer arithmetic.
The function
``tools.risk_research.robust_bounded_cover.minimum_rounded_cover_increments``
validates the certificate and solves the remaining exact
vertex-cover problem on the tight fractional edges.
It uses maximum matching on each bipartite component.


.. prf:corollary:: Assignment certificates for arbitrary chart demands
   :label: cor-finite-design-chart-demand-assignment

   On the bipartite double of a simple graph, give each
   doubled edge its original nonnegative integer demand
   as weight. Complete the bipartite graph by assigning
   weight zero to all missing pairs. A maximum-weight
   perfect assignment gives a maximum-weight matching
   certificate for the original doubled edges. Integral
   dual potentials for the assignment give a half-integral
   optimum of the original fractional cover after averaging
   each block's two copy potentials.

.. prf:proof::

   Restrict any perfect assignment to its positive-weight
   edges. This is a matching of the same weight in the
   doubled graph. Conversely, the unmatched left and right
   vertices of a maximum-weight matching have equal size.
   Every pair joining them has weight zero, since adding a
   positive edge would increase the matching weight.
   Matching these vertices arbitrarily therefore completes
   the matching to a perfect assignment of the same weight.

   Let :math:`a_i,b_j` be integral optimal assignment dual
   potentials, so each sum :math:`a_i+b_j` is at least the
   completed edge weight. All diagonal pairs have weight
   zero. Thus :math:`a_i+b_i\ge0` for every original block.
   For an original edge :math:`ij`, adding the constraints
   for its two orientations gives
   :math:`(a_i+b_i)+(a_j+b_j)\ge 2d_{ij}`.
   The vector with entries :math:`(a_i+b_i)/2` is therefore
   a feasible half-integral cover. Its objective is half the
   assignment weight and meets the lower bound from
   :prf:ref:`cor-finite-design-half-integral-cover-matching-certificate`.

The exact augmenting assignment search in
``tools.risk_research.robust_bipartite_evaluation.minimum_half_integral_row_cover``
computes both parts of this certificate within its work allowance.
Raise its ``work_limit`` argument when the default allowance is
insufficient. Scanning the supplied demands and returning all block
counts add linear work. The graph of positive demands can be
split into connected components because neither the constraints
nor the objective couple different components. The assignment
uses a cubic number of arithmetic operations in each component
size, independent of the demand magnitudes.
The bit lengths of the arithmetic still depend on those
magnitudes. The integer optimum uses the same tight-edge
rounding as :prf:ref:`prop-finite-design-mixed-cover-rounding`.


.. prf:corollary:: When half the maximum incident demand is optimal
   :label: cor-finite-design-maximum-demand-cover

   Let :math:`m_i` be the maximum incident demand at block :math:`i`
   in a simple graph of nonnegative integer demands, with
   :math:`m_i=0` when the block has no incident edges. On the blocks
   with positive maxima let :math:`H` have exactly the edges
   :math:`ij` with :math:`d_{ij}=m_i=m_j`. Then the feasible vector
   :math:`x_i=m_i/2` minimizes the fractional cover cost if and only
   if the bipartite double of :math:`H` has a perfect matching.
   Equivalently, the positive blocks can be partitioned into disjoint
   edges and odd cycles of :math:`H`. When every :math:`m_i` is even,
   either certificate also proves that :math:`x` is an integer optimum.

.. prf:proof::

   Both endpoint maxima of edge :math:`ij` are at least
   :math:`d_{ij}`, so :math:`x_i+x_j\geq d_{ij}`. Equality at a
   positive edge holds exactly when :math:`d_{ij}=m_i=m_j`. Put
   :math:`x_i` on both copies of block :math:`i` in the doubled
   graph. Every matching has weight at most the sum of the copied
   coordinates. Equality holds exactly when it saturates every
   positive copy and every matched edge is tight. A tight
   edge of zero demand has only zero endpoints, so it cannot help
   saturate a positive copy. By the doubled matching certificate
   :prf:ref:`cor-finite-design-half-integral-cover-matching-certificate`,
   the proposed feasible vector is optimal precisely when a matching
   in the double of :math:`H` saturates all its copies.

   Such a perfect matching maps each left block to a neighboring
   right block and defines a permutation of the positive blocks.
   A two-cycle of this permutation uses the two copies of a single
   edge of :math:`H`. A longer permutation cycle gives a simple
   cycle in :math:`H`. Every even cycle can be replaced by disjoint
   alternating edges. Conversely, orient each odd cycle and use both
   orientations of each single edge. These directed edges give the
   required perfect matching in the double. When the proposed vector
   is integral, its fractional lower bound certifies the same cost
   for the integer problem.

A greedy scan that matches every positive block using edges of
:math:`H` certifies the integer optimum directly when every maximum
is even. For example, in the square of an even cycle of length at
least six, give every edge demand six except one demand-five edge.
The remaining demand-six edges still contain a perfect matching, so
three additional rows per block are optimal. A cycle through the
modified edge has odd total demand, so this example has inconsistent
demand-parity labels. A demand-two triangle is certified by its
three-cycle and gives one additional row per block.


.. prf:corollary:: Rounding a certified maximum-demand cover
   :label: cor-finite-design-odd-maximum-rounding

   Under the matching criterion of
   :prf:ref:`cor-finite-design-maximum-demand-cover`, let
   :math:`H_{\mathrm{odd}}` be the subgraph of :math:`H` induced
   by the blocks with odd incident maxima. The exact integer budget is

   .. math::

      \sum_i \left\lfloor\frac{m_i}{2}\right\rfloor
      + \operatorname{vc}(H_{\mathrm{odd}}).

   Each connected component of :math:`H_{\mathrm{odd}}` lies in
   a single odd demand level. If :math:`H_{\mathrm{odd}}` is
   bipartite, the integer and fractional minimum budgets agree.

.. prf:proof::

   At the certified optimum :math:`x_i=m_i/2`, the fractional
   vertices are exactly the vertices with odd maxima. An edge
   between them is tight exactly when :math:`d_{ij}=m_i=m_j`.
   These are the edges of :math:`H_{\mathrm{odd}}` and they join
   equal demand levels. The budget formula follows from
   :prf:ref:`prop-finite-design-mixed-cover-rounding`.

   Since every edge of :math:`H` joins equal levels, the perfect
   matching on its double restricts to a perfect matching on
   the double of :math:`H_{\mathrm{odd}}`. If the latter graph
   before doubling has bipartition :math:`A,B`, keep the matched
   edges from left copies of :math:`A` to right copies of :math:`B`.
   They give a perfect matching of :math:`H_{\mathrm{odd}}`.
   Its minimum vertex cover therefore has half as many vertices
   as :math:`H_{\mathrm{odd}}`, which adds exactly the cost removed
   by rounding the half-integer entries down.

In particular, when there are exactly two odd maxima, their blocks
are joined by a tight edge and one additional row over the floors
suffices. With three equal odd demands on a triangle the exact cover
adds two rows over those floors.


.. prf:corollary:: Linear tree covers for arbitrary row demands
   :label: cor-finite-design-chart-demand-tree-recurrence

   In a tree component, choose a root and let
   :math:`\mathcal C(i)` be the children of vertex :math:`i`.
   Compute the following integer labels in postorder.

   .. math::

      p_i = \max\!\left(0,\,
                \max_{j\in\mathcal C(i)}(d_{ij}-p_j)\right).

   For a leaf use :math:`p_i=0`. These labels give an
   optimal integer allocation for the row-sum demands
   in the component. A maximum-weight matching gives a
   certificate of the same objective. The recurrence and
   matching recovery take linear work after rooting.

.. prf:proof::

   Let :math:`M_i` be the maximum matching weight in the
   subtree at :math:`i` and :math:`U_i` the maximum when
   vertex :math:`i` cannot be matched to any of its children.
   Thus :math:`U_i=\sum_{j\in\mathcal C(i)}M_j`.
   Matching :math:`i` to child :math:`j` changes its
   contribution by :math:`d_{ij}+U_j-M_j`. Choosing at
   most one child gives :math:`p_i=M_i-U_i` and the stated
   recurrence. Traversing from the root and selecting a
   maximizing child whenever the parent edge is absent
   recovers a matching of weight :math:`M_{\rm root}`.
   A vertex with no positive maximizing gain can stay free.

   On each parent--child edge the recurrence gives
   :math:`p_i+p_j\ge d_{ij}`, so the labels are feasible.
   The sum of :math:`M_i-U_i` over the component telescopes
   to :math:`M_{\rm root}`. Summing row demands over any
   matching gives a lower bound because each vertex occurs
   at most once. Thus the labels are optimal. Including both
   orientations of the chosen matching supplies the doubled
   certificate of
   :prf:ref:`cor-finite-design-half-integral-cover-matching-certificate`.


.. prf:corollary:: Removing a leaf from a mixed row-demand cover
   :label: cor-finite-design-chart-demand-leaf-reduction

   Assume unit row prices and nonnegative integer edge
   demands. If :math:`i` is a leaf of the positive-demand graph
   with neighbor :math:`j` and demand :math:`d`, delete :math:`i`
   and replace every other demand :math:`d_{jk}` incident
   to :math:`j` by :math:`\max(0,d_{jk}-d)`. The original
   minimum is :math:`d` plus the reduced minimum, for both
   the integer and the real problem. Restore a solution by
   adding :math:`d` at :math:`j` and zero at :math:`i`.

   A maximum-weight matching certificate on positive edges
   of the reduced bipartite double also extends to the
   original cover. Retain its edges and their original
   weights. Match an unmatched left copy of :math:`j` to the
   right copy of :math:`i` and an unmatched right copy of
   :math:`j` to the left copy of :math:`i`. The new weight
   is exactly :math:`2d` more than the reduced weight.

.. prf:proof::

   If a feasible vector has :math:`x_j<d`, then
   :math:`x_i\ge d-x_j`. Replace these two values by
   :math:`x_j=d` and :math:`x_i=0`. This weakly decreases
   cost, preserves the leaf edge, and increases the value
   available on every other incident edge. When
   :math:`x_j\ge d`, the leaf can be set to zero without
   increasing cost. These changes preserve integrality.
   Subtracting the now mandatory :math:`d` at :math:`j`
   leaves precisely the reduced constraints, which proves
   the optimum identity.

   In the doubled matching each copy of :math:`j` is either
   already matched to a positive reduced edge, or is
   unmatched. In the former case restoring the original
   weight increases that edge's contribution by :math:`d`.
   In the latter case the available opposite copy of the
   deleted leaf contributes the same :math:`d`. The two
   new leaf edges use distinct copies. Thus the doubled
   increase is exactly :math:`2d`, matching the restored
   cover's doubled objective.

Demands that have fallen to zero can be removed before
finding the next leaf. A recorded sequence of reductions
can be restored in reverse, including the matching
certificate when one is needed.

.. prf:corollary:: Removing several leaves at the same attachment
   :label: cor-finite-design-chart-demand-sibling-leaves

   With unit row prices and nonnegative integer edge
   demands, suppose several positive-demand leaves share
   an attachment vertex. Remove them and let :math:`D` be their
   largest demand. Shift the attachment by :math:`D`
   and reduce its remaining incident demands by :math:`D`,
   truncating at zero. The original minimum is the
   resulting minimum plus :math:`D`, over either the
   nonnegative reals or the nonnegative integers.

.. prf:proof::

   Apply the single-leaf reduction first to a leaf with
   demand :math:`D`. Every other leaf at that attachment
   now has zero demand and can be discarded with no
   further shift.


.. prf:corollary:: Lazy updates for repeated leaf reductions
   :label: cor-finite-design-chart-demand-lazy-leaves

   Under the same assumptions, let :math:`V` and :math:`E` count the
   vertices and initially positive edges, and let :math:`W\geq1` bound
   the initial demands. Repeated sibling leaf reductions can find all
   remaining positive demands and vertex shifts with
   :math:`O(E(1+\log W))` heap insertions and removals. The algorithm
   discovers newly exposed leaves as edges are removed.

.. prf:proof::

   Maintain a nondecreasing shift :math:`x_i` at each vertex, initially
   zero. The exact demand remaining on an edge :math:`ij` is the positive
   part of :math:`d_{ij}-x_i-x_j`. Store the original demands and
   keep only the positive edges in the current adjacency sets.

   When an edge is last examined at positive residual :math:`r`, put
   an alarm in each endpoint's min-heap at its current shift plus
   :math:`\lceil r/2\rceil`. If neither alarm has been reached, the
   sum of the two integer shift increases is at most
   :math:`2(\lceil r/2\rceil-1)<r`. The edge is therefore still
   positive. After increasing one shift, process all alarms reached at
   that vertex. Discard obsolete alarms. At a current alarm, remove
   the edge if its exact residual is nonpositive, or schedule new alarms
   at both endpoints. The new positive residual is at most
   :math:`\lfloor r/2\rfloor`. Each edge thus causes at most
   :math:`O(1+\log W)` alarm insertions, and each inserted alarm
   can be removed only once.

   An edge removal updates both endpoint degrees. Finish processing
   the shift before registering the vertices whose degrees have
   become one and are still one. Each vertex reaches degree one at
   most once. For each pending attachment, keep the largest residual
   among its registered leaves. Until the attachment shifts, a
   registered leaf can itself shift only when its attachment is also
   a leaf. That shift deletes their sole edge and leaves the pending
   attachment isolated. Otherwise the recorded maximum stays valid
   and applying it removes all registered leaf edges. These are exact
   applications of
   :prf:ref:`cor-finite-design-chart-demand-sibling-leaves`.

The reference ``tools.risk_research.robust_bipartite_evaluation.peel_chart_demand_leaves``
ignores obsolete heap entries using generations. With binary heaps the
total work is :math:`O(V+E\ell\log(2+E\ell))` and the memory use is
:math:`O(V+E\ell)`, where :math:`\ell=1+\log W`. These bounds count
integer operations. Scanning any supplied zero demands adds linear work
in their number.


.. prf:corollary:: Exact cycle covers by conditioning one row count
   :label: cor-finite-design-chart-demand-cycle-search

   In a simple cycle with unit row prices and
   nonnegative integer edge demands, fix one vertex's
   increment to :math:`t`. The remaining problem is a
   path with lower bounds on its endpoints. The minimum
   total as a function of integer :math:`t` is discretely
   convex. An exact integer cover is found with
   :math:`O(n\log(2+D))` arithmetic operations, where
   :math:`n` is the cycle size and :math:`D` is the
   larger demand incident to the fixed vertex.

.. prf:proof::

   For integer :math:`t`, subtract the minimum increments
   required at the path endpoints and decrease affected
   demands by those increments, truncating at zero.
   Apply :prf:ref:`cor-finite-design-chart-demand-tree-recurrence`
   to the resulting path. Its integer minimum equals its
   real minimum because the same matching certifies both.

   As a function of real :math:`t`, the minimum total is
   convex. Convex combinations of feasible cover vectors
   at two values of :math:`t` remain feasible at the
   interpolated value and have the interpolated cost.
   Its values at integer :math:`t` are also the integer
   minima, which proves discrete convexity.

   Values of :math:`t` greater than :math:`D` can be
   decreased to :math:`D` while respecting both incident
   demands. Search the integers from zero to :math:`D`
   by comparing adjacent objective values. Each comparison
   takes linear work in the cycle size, proving the bound.

Doubling all edge demands and solving the resulting integer
cycle yields twice an optimal half-integral cover of the
original cycle, by the half-integral optimum in
:prf:ref:`prop-finite-design-mixed-cover-rounding`.
The function
``tools.risk_research.robust_bipartite_evaluation.minimum_cycle_row_cover``
computes the exact integer cover using the linear specializations below.


.. prf:corollary:: Linear covers on odd demand cycles
   :label: cor-finite-design-chart-demand-odd-cycle-linear

   In an odd cycle, solve the cyclic equalities
   :math:`z_i+z_{i+1}=d_i` by alternating sums. If
   all coordinates are nonnegative, these are real
   optimal counts. If some coordinate is negative,
   choose a vertex :math:`r` with minimum :math:`z_r`.
   There is an optimal integer cover with :math:`x_r=0`,
   and fixing that count leaves a path. Both the integer
   optimum and a half-integral real optimum can thus be
   found in a linear number of arithmetic operations.

.. prf:proof::

   Adding the edge inequalities lower bounds the total
   by :math:`\sum_i d_i/2`. Nonnegative :math:`z`
   attains it. The coordinates of :math:`z` are integers
   or all have fractional part one half. In the latter
   case round up alternating vertices starting and ending
   at the first and last vertices in cyclic order.
   The rounded total attains the ceiling of the lower
   bound because the cycle has odd length.

   Otherwise let :math:`\alpha=-z_r>0`. For any feasible
   cover write :math:`y_i=x_i-z_i`. Then
   :math:`y_i+y_{i+1}\ge0` and :math:`y_i\ge-z_i`.
   Truncate every :math:`y_i` to :math:`[-\alpha,\alpha]`.
   This operation is odd and nondecreasing, so it
   preserves all edge inequalities. It also preserves
   the coordinate lower bounds because
   :math:`-z_i\le\alpha` throughout the cycle.
   Truncation leaves :math:`y_r=\alpha`.

   Any negative deviation below :math:`-\alpha` is
   offset by a positive deviation at least as large
   above :math:`\alpha` at its successor. The successors
   are distinct. Truncation therefore cannot increase
   the total. For an integer cover, truncating to either
   endpoint preserves integrality after adding
   :math:`z_i` back because every :math:`z_i` has the
   same fractional part as :math:`\alpha`.
   Thus an integer optimum exists with :math:`x_r=0`.
   The same argument applies to real covers.
   The remaining path can be solved in linear work,
   after taking its endpoint floors, by
   :prf:ref:`cor-finite-design-chart-demand-tree-recurrence`.


.. prf:corollary:: Linear covers on even demand cycles
   :label: cor-finite-design-chart-demand-even-cycle-linear

   An even cycle with unit row prices and nonnegative
   integer demands also has a linear-work exact integer
   cover. First find a maximum-weight matching, using
   each edge demand as its weight. Condition on whether
   the last edge is selected and solve the two resulting
   path matching problems.

.. prf:proof::

   The even cycle is bipartite. Its real cover optimum is
   the maximum matching weight, and that integer matching
   certifies the optimum. If the chosen matching leaves a
   vertex unmatched, the count at that vertex is zero in
   every cover attaining the matching weight. Otherwise
   there would be excess cost when summing the constraints
   on matched edges. Fixing the unmatched vertex to zero
   leaves a path, which has an integer optimum of the same
   weight by the tree recurrence.

   Otherwise the matching is perfect and occupies one
   parity of the cycle. Index the matched edge demands as
   :math:`a_i` and the following unmatched edge demands
   as :math:`b_i` in cyclic order. Tightness of matched edges
   gives counts :math:`s_i,a_i-s_i`. Feasibility is then

   .. math::

      0\le s_i\le a_i,\qquad s_{i+1}\ge s_i+b_i-a_i.

   The opposite parity is a feasible matching, so the sum
   of :math:`b_i-a_i` is nonpositive. Traverse the cycle
   twice, applying
   :math:`s_{i+1}=\max(0,s_i+b_i-a_i)`, starting at zero.
   One full pass sends its initial value :math:`t` to the
   maximum of :math:`t+\sum_i(b_i-a_i)` and a nonnegative
   constant determined by the final segments of the cycle.
   The first pass from zero reaches that constant, which is
   fixed by a second pass. The resulting labels satisfy
   the cyclic lower bounds. Each update starts from zero or
   a lower bound that every feasible solution satisfies, so
   the labels are no larger than any feasible labels. A real
   optimum saturating the matching exists by duality and
   provides such feasible labels. In particular the computed
   labels satisfy the upper bounds. The updates are integer,
   and the total is the matching weight.

For even and odd cycles this gives a linear arithmetic
operation count, with integer bit lengths determined by
the demand magnitudes.


.. prf:corollary:: Conditional costs of a cycle attached at one vertex
   :label: cor-finite-design-chart-demand-cycle-attachment

   Fix a vertex of a simple cycle and give it :math:`t`
   rows. Let :math:`G(t)` be the least total on the other
   vertices for nonnegative integer demands and unit row
   prices. There are nonnegative integers
   :math:`a\le b` and a constant :math:`C` such that

   .. math::

      G(t)=C+(a-t)_++(b-t)_+
      \qquad(t\in\mathbb Z_{\ge0}).

   The parameters can be determined in linear arithmetic
   work in the cycle size. If several cycles meet at just
   this vertex and are otherwise disjoint, their least total
   including the common vertex is the sum of their constants
   plus the largest of their thresholds.

.. prf:proof::

   Removing the common vertex leaves a path. Attach a
   separate leaf to each path endpoint, with demands equal
   to the original incident demands minus :math:`t`.
   Negative demands can be treated as zero. At each such
   leaf the demand can be transferred to the endpoint
   without increasing the cost by
   :prf:ref:`cor-finite-design-chart-demand-leaf-reduction`.
   Thus the augmented path has minimum cost :math:`G(t)`.

   By the tree matching certificate, :math:`G(t)` is the
   maximum-weight matching value on the augmented path.
   If a matching uses :math:`c` of the terminal edges,
   its weight before truncating negative edges has the
   form :math:`A-ct`. A maximum never requires a negative
   edge because dropping it increases weight.
   The two terminal edges have no common endpoint.
   For each of their four selection patterns, the remaining
   matching is on one path segment. Write :math:`A_c` for
   the best intercept when exactly :math:`c` terminal edges
   are used. Hence

   .. math::

      G(t)=\max\{A_0,A_1-t,A_2-2t\}.

   The value is discretely convex and nonincreasing.
   Each integer marginal decrease is zero, one, or two.
   Set :math:`C=A_0`. Let :math:`b` count the positive
   decreases and :math:`a` count the decreases equal to two.
   Discrete convexity puts the latter first, giving the
   stated formula. The thresholds are

   .. math::

      b=\max\!\left(0,A_1-A_0,
                \left\lceil\frac{A_2-A_0}{2}\right\rceil\right),
      \qquad
      a=G(0)-A_0-b.

   For cycles sharing only the chosen vertex, conditional
   optima add because the remaining vertices are disjoint.
   With :math:`B` the greatest threshold, the total is at
   least :math:`\sum C+t+(B-t)_+\ge\sum C+B`.
   Choosing :math:`t=B` attains it.

``tools.risk_research.robust_bipartite_evaluation.cycle_attachment_cost``
returns :math:`(C,a,b)` with an explicit work allowance.


.. prf:corollary:: Linear row-demand covers on cactus graphs
   :label: cor-finite-design-cactus-demand-cover

   Suppose the blocks of the demand graph are bridges
   or simple cycles. Root the blocks so each meets its
   parent at one attachment vertex. With unit row prices
   and nonnegative integer demands, an exact integer cover
   can be computed in linear arithmetic work given this
   rooted order.

.. prf:proof::

   Work towards the root. At a vertex with its own count
   fixed to :math:`t`, each child block contributes a
   constant plus one or two terms of form :math:`(e-t)_+`.
   A bridge with adjusted demand :math:`d` contributes
   one such term with :math:`e=d`. A cycle contributes
   two by :prf:ref:`cor-finite-design-chart-demand-cycle-attachment`.
   The conditional optima add because distinct child blocks
   share no other vertices.

   Include the vertex count itself in the objective and
   let :math:`B` be the largest of its thresholds, or zero
   if there are none. Raising the count to :math:`B`
   whenever it is smaller cannot increase the cost.
   The term with threshold :math:`B` decreases by exactly
   the increase in the count, and the other terms weakly
   decrease. Raising a count maintains every constraint
   in the parent block. Hence a child vertex can be
   assigned its floor :math:`B` before treating it as an
   internal vertex in its parent block.

   Subtract these floors from the incident demands of the
   parent block, truncating at zero. Above a child floor all
   its descendant terms vanish, so each remaining unit costs
   one. The bridge formula or the cycle attachment formula
   therefore gives the thresholds to transmit to the next
   vertex towards the root. At the root count :math:`B`
   all transmitted terms vanish and the root objective is
   minimum. Recover internal counts by solving each bridge
   or path at its already assigned attachment count, and
   add the child floors. This reaches the conditional
   optima by the same reasoning. The arithmetic work is
   linear in the sum of the block sizes.

The function
``tools.risk_research.robust_bipartite_evaluation.minimum_cactus_cover_from_blocks``
takes the blocks in attachment-first vertex order, with
parent blocks before child blocks. Doubling every demand
and applying the same solver gives twice a half-integral
optimum of the real cover.


.. prf:corollary:: Exact row-demand covers on internally disjoint paths
   :label: cor-finite-design-chart-demand-theta-cover

   Consider internally disjoint paths between two common
   endpoints, with unit row prices and nonnegative integer
   edge demands. Suppose the paths are given in order.
   For each path with an interior vertex, its least
   interior cost conditional on endpoint counts
   :math:`t,u` is the maximum of up to four terms,

   .. math::

      A_{00},\quad A_{10}-t,\quad A_{01}-u,\quad
      A_{11}-t-u.

   A one-edge path imposes its demand directly on
   :math:`t+u`. If there are :math:`p` paths and
   :math:`E` total edges, an exact integer cover can be
   found with :math:`O(E+p\log(2+\min\{D,p\}))` arithmetic
   operations, where :math:`D` is the largest incident
   demand at the left endpoint.

.. prf:proof::

   Each interior path has lower bounds from the two
   endpoint counts. Replace these by terminal leaf edges
   as in
   :prf:ref:`cor-finite-design-chart-demand-cycle-attachment`.
   A matching on the resulting path can use neither
   terminal edge, only the left, only the right, or both.
   When there is one interior vertex, the last case is
   unavailable. In each case maximize the contribution
   of the remaining path segment. The terminal weights
   account for its dependence on :math:`t,u`. This yields
   the stated maximum in linear preparation work.

   At a fixed :math:`t`, each interior cost is a constant
   plus a hinge in :math:`u` with threshold given by the
   difference between the best intercepts with and
   without the right edge. The one-edge paths give lower
   bounds on :math:`u`. Including the unit cost of
   :math:`u`, an optimum is the maximum of zero, the
   lower bounds, and the hinge thresholds. Raising
   :math:`u` to this maximum cannot increase the cost
   from any smaller feasible count, and all hinges
   vanish at the maximum. For integer :math:`t`,
   the resulting :math:`u` is integer.

   The minimized cost over real :math:`u` and path
   interiors is convex in :math:`t` by interpolating
   feasible vectors. At integer :math:`t`,
   the maximizing thresholds are integral and the
   remaining path optima have integer witnesses.
   The integer objective in :math:`t` is therefore
   discretely convex. Counts larger than :math:`D` at
   the left endpoint can be reduced to :math:`D`.
   Binary search of adjacent costs takes
   :math:`O(p\log(2+D))` arithmetic operations.

   There is also a search over at most two breakpoints per
   path. Write its four-term cost as
   :math:`\max\{B(t),C(t)-u\}`, with
   :math:`B(t)=\max\{A_{00},A_{10}-t\}` and
   :math:`C(t)=\max\{A_{01},A_{11}-t\}` (omit a missing term).
   Include the breakpoints of :math:`B,C` in :math:`[0,D]`
   and the two endpoints. Test the sign of the adjacent
   cost difference at each queried breakpoint. By discrete
   convexity, the first breakpoint with nonnegative
   difference and its predecessor bracket the smallest
   integer minimizer. If every tested difference is
   negative, the last interval contains it. A nonnegative
   difference at zero gives the minimum there.

   On the bracketed interval the sum of the :math:`B(t)`
   terms is affine. The maximizing right threshold is an
   envelope of affine terms of slopes :math:`-1,0,1`
   from :math:`C(t)-B(t)`, the direct edge, and zero.
   Retain the largest intercept for each slope. The
   objective is affine between the pairwise crossings of
   these at most three lines. The two interval endpoints
   and the adjacent integers at each crossing therefore
   include an integer minimizer. Sorting and testing the
   breakpoints takes :math:`O(p\log(2+p))` arithmetic
   operations. Either search returns the endpoint counts
   from which the paths reconstruct the interiors.

``tools.risk_research.robust_bipartite_evaluation.minimum_theta_row_cover``
returns both common endpoint counts and exact interior
counts. The same search with doubled demands gives
twice a half-integral optimum of the real cover.


.. prf:corollary:: Exact row-demand covers when one vertex meets every cycle
   :label: cor-finite-design-chart-demand-root-forest-cover

   Suppose deleting the specified vertex :math:`v` leaves a
   forest of positive-demand edges. Let :math:`D` be the maximum
   demand incident to :math:`v`, or zero if it has no such edge.
   An exact integer minimum with unit row prices takes at most
   :math:`2\lceil\log_2(D+1)\rceil+1` conditional forest evaluations
   and :math:`O((V+E)\log(2+D))` arithmetic operations.

.. prf:proof::

   Fix the count of :math:`v` to :math:`t\in[0,D]`. This puts
   a floor :math:`(d_{vi}-t)_+` on each neighbor's count. In
   each tree choose a root and visit children first.
   A leaf can be assigned its floor. Moving the leaf's
   excess to its parent maintains all edge constraints
   at the same cost, and the parent then inherits the
   floor given by that edge demand minus the leaf's count.
   This argument also works when a leaf inherited floors
   from previously processed children. An optimum assigns
   each vertex the maximum of its initial floor and the
   floors its children impose.

   For real :math:`t`, the conditional optimum, including
   the count of :math:`v`, is convex because convex
   combinations of feasible count vectors remain feasible.
   At integer :math:`t` the forest construction is integral.
   Its integer cost differences are therefore monotone,
   and a binary search of adjacent costs finds the least
   minimizing count on the integer interval :math:`[0,D]`.
   Each iteration evaluates two adjacent counts and keeps
   at most half of the candidate counts, rounded up. The
   final forest evaluation reconstructs the witness. Larger
   counts of :math:`v` can be reduced to :math:`D` while
   preserving feasibility. The forest traversal can be built
   once and reused.

For an unknown root in a connected graph, first remove
vertices of degree at most one, since they lie on no
cycle. If the core is empty, any original vertex is
valid. In the nonempty connected core with :math:`n`
vertices and :math:`m` edges, write :math:`k=m-n+1`.
The case :math:`k=1` is a single cycle.
For :math:`k\geq2`, removing a vertex of degree :math:`d`
can leave a forest only if :math:`m-d\leq n-2`, or
:math:`d\geq k+1`. The minimum core degree is two and
the sum of all degree excesses over two is
:math:`2(k-1)`. Hence there are at most two candidates,
each of which can be tested by a traversal of the core.

``tools.risk_research.robust_bipartite_evaluation.minimum_row_cover_with_forest_without_root``
also gives a doubled half-integral optimum when applied
to doubled demands. To obtain an integer witness in doubled
coordinates, search only the even root labels. The root-imposed
floors and all residual tree labels then remain even. The choice
of count grid matters under demand scaling. A triangle of demand
one requires two rows, and a triangle of demand three requires
five. If an odd factor is removed from the demands for a real
solve, an integer solve must still use the original count grid.

.. prf:corollary:: An exact integer cover when one vertex meets every odd cycle
   :label: cor-finite-design-chart-demand-root-bipartite-cover

   Suppose deleting the specified vertex :math:`v` leaves a
   bipartite graph of positive-demand edges. With positive
   row prices, an exact integer minimum can be found by
   :math:`O(\log(2+D))` solves of the conditional real
   bipartite cover, where :math:`D` is the largest demand
   incident to :math:`v`, or zero if it has no such edge.

.. prf:proof::

   Fix the count of :math:`v` to an integer :math:`t\in[0,D]`.
   Subtract the integer floors :math:`(d_{vi}-t)_+` they
   impose. Reduce each remaining edge demand by its two
   floors and truncate the result at zero. Let :math:`x`
   minimize the remaining real cover cost. For
   :math:`s\in[0,1)`, round each left count to
   :math:`\lfloor x_i+s\rfloor` and each right count to
   :math:`\lceil x_j-s\rceil`. The pair sum is at least
   :math:`\lfloor x_i+x_j\rfloor`, so the rounded vector
   obeys every integer demand. Its average over :math:`s`
   is :math:`x`, and the average cost equals the real
   minimum. Some rounding therefore attains that minimum.

   The conditional value including the price of the fixed
   count is convex on the real interval by interpolation
   of feasible solutions. At integer counts the conditional
   real and integer optima agree by the rounding argument.
   Searching adjacent costs on :math:`[0,D]` thus finds
   an integer minimum. Reducing a larger count to
   :math:`D` preserves feasibility and decreases cost.

At unit row prices the bipartite real solve can use a
doubled assignment. Its half-integral solution gives two
complementary rounding choices, with one side rounded up
and the other down. Both attain the conditional minimum.
The conditional search charges each solve for the connected components
of the positive demands after subtracting the root-imposed floors.
Removing edges can split a cycle into components solved by the
linear tree recurrence. The following bound permits using one real
solve of the full graph when the demand interval is large.

.. prf:corollary:: Rounding the real optimum at a common odd-cycle vertex
   :label: cor-finite-design-chart-demand-round-root-bipartite

   Under the preceding bipartite-remainder hypothesis,
   let :math:`t_*` be the root count of a real optimum.
   An integer optimum occurs at one of the two nearest
   integers bracketing :math:`t_*`. At unit row prices the
   integer minimum is exactly the ceiling of the real
   minimum. From a half-integral optimum, raise the root
   count to its ceiling and use the cheaper complementary
   rounding of the bipartite remainder.

.. prf:proof::

   The conditional real cost is convex and attains a
   global minimum at :math:`t_*`. On either side,
   monotonicity away from the minimum rules out a lower
   conditional cost at any more distant integer.
   The conditional real and integer minima agree at
   the two neighboring integers.

   For unit prices let :math:`L` be the cost of a
   half-integral optimum. Raising its root costs at most
   :math:`1/2` and leaves all root edges feasible.
   The two complementary roundings of the remaining
   vertices preserve feasibility on the bipartite
   edges. Each neighbor of the root can be rounded
   down because the integer root count gives it an
   integer lower bound. The cheaper rounding therefore
   gives an integer solution of cost at most
   :math:`L+1/2`. Since :math:`L` is half-integral
   and lower-bounds the integer cost, this cost is
   exactly :math:`\lceil L\rceil`.

The unit-price method is implemented in
``tools.risk_research.robust_bipartite_evaluation.minimum_row_cover_with_bipartite_remainder``.

.. prf:corollary:: Finding the vertices that meet every odd cycle
   :label: cor-finite-design-chart-demand-common-odd-cycle-vertices

   In a simple undirected graph, all vertices whose
   deletion leaves a bipartite graph can be found in
   :math:`O(V+E)` time.

.. prf:proof::

   Take a depth-first search forest. Every non-tree edge
   joins a descendant to an ancestor. Label it by the
   parity of its fundamental cycle, which is the edge
   together with the tree path between its endpoints.
   A candidate vertex :math:`v` must lie on every odd
   fundamental cycle.

   Deleting :math:`v` splits its search tree into the
   upper tree and one tree for each child. Under the
   preceding condition all edges internal to a tree
   piece agree with the depth coloring. Surviving edges
   across pieces go from one child subtree to a proper
   ancestor of :math:`v`, since depth-first search has
   no edges between distinct child subtrees. The color
   of an entire piece can be flipped. An even crossing
   edge requires a child piece to keep its relative
   coloring, whereas an odd crossing edge requires a
   flip. Thus a candidate works if and only if each
   child subtree has at most one crossing parity after
   ignoring edges incident to :math:`v`.

   Count the backedges crossing each tree edge by
   parity. For a backedge from :math:`u` to its ancestor
   :math:`a`, add one at :math:`u` and subtract one
   at :math:`a`. Subtree summation gives the number
   crossing each parent edge. Also count backedges
   separately at their ancestor and at the first child
   below their ancestor, which is available on the
   depth-first search stack. For a vertex :math:`v`,
   the odd count crossing its parent edge plus the odd
   count ending at :math:`v` counts all odd fundamental
   cycles containing it. For a child of :math:`v`, remove
   the recorded edges ending at its parent from each
   crossing count. The two remaining counts test the
   crossing parity condition. All counters can be
   maintained with one depth-first traversal and one
   pass over the vertices in reverse discovery order.

``tools.risk_research.robust_bipartite_evaluation.bipartite_remainder_vertices``
returns the vertices in numerical order.

.. prf:corollary:: Finding a pair of vertices that meets every odd cycle
   :label: cor-finite-design-chart-demand-find-two-odd-cycle-vertices

   A minimum set of at most two vertices whose deletion
   leaves a bipartite graph can be found in
   :math:`O(g(V+E))` time, where :math:`g` is the length
   of the shortest odd fundamental cycle in a selected
   depth-first search forest. The bipartite case takes
   :math:`O(V+E)` time.

.. prf:proof::

   If the forest has no odd fundamental cycle, the
   depth coloring proves bipartiteness. Otherwise apply
   the preceding linear test for a single vertex. If
   none works, any valid pair must meet the recorded
   odd fundamental cycle. Remove each vertex of that
   cycle in turn and apply the single-vertex test to
   the rest. A success gives a pair, and exhausting the
   recorded cycle rules out every pair. During the
   initial scan it is enough to record the endpoints
   of the shortest odd fundamental edge and reconstruct
   its tree path once.

   Consecutive degree-two vertices on the recorded cycle
   occur together in every cycle that contains either one,
   since a cycle through a degree-two vertex uses both of
   its incident edges. Therefore a maximal run of such
   vertices has the same effect on odd cycles no matter
   which representative is deleted. Examine each vertex of
   degree greater than two and one representative from each
   cyclic run of degree-two vertices. If the recorded cycle
   consists entirely of degree-two vertices, one test suffices.

``tools.risk_research.robust_bipartite_evaluation.bipartite_deletion_up_to_two``
returns a minimum witness, or ``None`` after ruling out
every set of at most two vertices. If the work allowance
runs out, it raises ``ArithmeticError``. A larger allowance can complete
the search.

.. prf:corollary:: Exact rounding with a small set meeting every odd cycle
   :label: cor-finite-design-chart-demand-small-odd-cycle-transversal

   Let :math:`H` be the tight rounding graph from
   :prf:ref:`prop-finite-design-mixed-cover-rounding`, with
   positive row prices. If deleting a supplied set of
   :math:`k` vertices makes :math:`H` bipartite, the integer
   minimum can be found using at most :math:`2^k` weighted
   bipartite vertex covers.

.. prf:proof::

   Enumerate the subsets of supplied vertices that
   will increase. Discard a decision if it omits
   both endpoints of an edge within the supplied
   set. Force an increase at every remaining
   neighbor of an omitted vertex. These decisions
   meet or remove all edges incident to the supplied
   set or to a forced neighbor. What remains is an
   induced subgraph of the bipartite remainder, so
   its minimum weighted cover complements the
   chosen and forced increases. Taking the least
   cost over all feasible decisions gives the
   minimum cover of :math:`H`.

   At unit row prices each remaining cover follows
   from bipartite matching. With differing prices,
   give arcs from the source to the left side and
   from the right side to the sink the corresponding
   vertex prices. Add an arc from left to right for
   each edge with capacity larger than the total
   price. An optimal cut crosses no such arc. Its
   left vertices on the sink side and right vertices
   on the source side form a cover of the same cost.

``tools.risk_research.robust_bipartite_evaluation.minimum_vertex_cover_with_bipartite_remainder``
implements the unit-price cover step.

With unit prices, let :math:`L` be the value of a
half-integral optimum before rounding. Increasing
every fractional count in the supplied set, then
taking the cheaper complementary rounding on the
remainder, costs at most :math:`L+k/2`. Edges meeting
the supplied set retain feasibility even when the
other endpoint is rounded down. Consequently the
integer optimum lies between :math:`\lceil L\rceil`
and :math:`\lfloor L+k/2\rfloor`. For two supplied
vertices and nonintegral :math:`L`, both bounds
equal :math:`\lceil L\rceil`.

The bound also applies to each tight component
independently. An optimal fractional dual assigns
nonnegative weight to the demand edges, with total
incident weight at most one per vertex. Each
fractional vertex has a positive count, so its
total incident dual weight is one. An edge with
positive dual weight is tight. Since the demands
are integers, a tight edge from a fractional vertex
joins another fractional vertex. The dual weights
on a tight component of size :math:`n` therefore sum to
:math:`n/2` and lower-bound the size of its vertex cover.
If deleting :math:`k` vertices leaves a bipartite
graph, taking all :math:`k` and a smaller color
class uses at most :math:`k+\lfloor(n-k)/2\rfloor`
vertices. This meets the lower bound after integer
rounding for :math:`k=1`, and for :math:`k=2` when
:math:`n` is odd. The construction only needs a
bipartite coloring in these cases.

.. prf:corollary:: A linear cover certificate after one tight vertex deletion
   :label: cor-finite-design-single-tight-vertex-deletion

   Let :math:`H` be one connected component of the tight rounding
   graph of an optimal half-integral solution for integer edge
   demands and unit row prices. Given a vertex :math:`a` such that
   :math:`H-a` is bipartite, a minimum cover is obtained with one
   coloring of :math:`H-a`. It consists of :math:`a` and a smaller
   side of each component of the coloring.

.. prf:proof::

   Write :math:`n=|V(H)|`. The dual weight incident at each
   fractional vertex is one, since its row count is positive.
   Edges with positive dual weight at that vertex stay in the
   tight component, since an integer demand and one fractional
   endpoint force another fractional endpoint on a tight edge.
   This gives a fractional matching of weight :math:`n/2` in
   :math:`H`, so every integer cover has size at least
   :math:`\lceil n/2\rceil`. The proposed cover uses at most
   :math:`1+\lfloor(n-1)/2\rfloor=\lceil n/2\rceil` vertices.
   A coloring also verifies the proposed deletion. The work is
   linear in the vertices and edges of the component.

The construction can be applied when a block-cover plan exceeds
its work allowance. A proposed deletion, for example a vertex
of maximum degree, only needs to pass the coloring check. The
lower bound uses the optimal half-integral witness, which is
essential for concluding exactness from the size of the cover.

For a family of examples, take :math:`k\ge1` seven-cycles sharing
one common vertex and otherwise disjoint. In each cycle add a
chord from the common vertex to a nonneighbor. Join one triangle
to that same vertex. Give every edge demand three. Assign
:math:`3/2` to every vertex. In each seven-cycle give its two
edges at the common vertex weight :math:`\epsilon=1/(4k)` and
alternate weights :math:`\epsilon,1-\epsilon` along the cycle,
ending with :math:`\epsilon`. In the triangle give the edges at
the common vertex weight :math:`1/4` each and its other edge
weight :math:`3/4`. Give every chord weight zero. Every vertex
has total incident weight one, so these weights prove optimality
of the all-:math:`3/2` witness for the real relaxation. The
positive edges span odd cycles, so equality in the dual bound
also forces that witness.

Deleting the common vertex leaves :math:`k` paths with six
vertices and one edge. The common vertex has maximum degree.
The cover uses :math:`3k+2` vertices, and the floors sum to
:math:`6k+3`. This certifies the integer total :math:`9k+5`
with a single coloring, even when the component contains many
nonbipartite blocks.


.. prf:corollary:: A valid tight vertex deletion can have smaller degree
   :label: cor-finite-design-tight-deletion-degree-decoy

   For integers :math:`k\ge1` and :math:`q\ge 3k+1`, there is a
   connected tight rounding graph with :math:`6k+3+2q` vertices
   whose only single-vertex deletion leaving a bipartite graph is
   a vertex of smaller degree than a maximum-degree vertex. With
   unit row prices and every edge demand equal to three, the
   unique real optimum assigns :math:`3/2` everywhere and the
   integer optimum is :math:`9k+5+3q`.

.. prf:proof::

   Start with the :math:`k` chorded seven-cycles and one triangle
   sharing a vertex :math:`a`, as in
   :prf:ref:`cor-finite-design-single-tight-vertex-deletion`.
   Choose an edge :math:`de` of a seven-cycle that is away from
   :math:`a`. Add :math:`q` internally disjoint three-edge paths
   from :math:`d` to :math:`e`, with new internal vertices. The
   direct edge :math:`de` stays in the graph.

   In the earlier dual certificate, the edge :math:`de` has
   weight :math:`y>0`. Put :math:`\eta=y/(2q)`. Replace its weight
   by :math:`y-q\eta` and assign weights
   :math:`\eta,1-\eta,\eta` on each new path. The total incident
   dual weight remains one at every old vertex and is one at
   every new vertex. All the old seven-cycle and triangle edges
   keep positive weights. Together with the new paths they form
   a connected spanning graph with an odd cycle. Dual equality
   on its edges forces every count to be :math:`3/2`, and the
   witness meets all demands.

   Deleting :math:`a` leaves the earlier bipartite graph, with
   new paths of odd length between vertices already on opposite
   sides. This preserves bipartiteness. Deleting a different
   vertex leaves the triangle or at least one seven-cycle
   intact. The degree of :math:`a` stays :math:`3k+2`, whereas
   each of :math:`d,e` has degree at least :math:`q+2>3k+2`.
   Thus a maximum-degree candidate fails the deletion check.

   The exact cover size follows from
   :prf:ref:`cor-finite-design-single-tight-vertex-deletion`
   and equals :math:`\lceil(6k+3+2q)/2\rceil=3k+2+q`.
   Adding one floor unit per vertex gives :math:`9k+5+3q`.


.. prf:corollary:: Color-class price imbalance after one tight vertex deletion
   :label: cor-finite-design-tight-deletion-price-balance

   Let :math:`H` be a connected tight rounding component of an
   optimal half-integral witness with positive rational vertex
   prices :math:`w`. Suppose :math:`H-a` is bipartite. For each
   component of :math:`H-a`, write :math:`U_i,V_i` for its two
   color classes and put :math:`d_i=w(U_i)-w(V_i)`.
   Then :math:`\sum_i|d_i|\le w_a`. The cover consisting of
   :math:`a` and the cheaper class in each component has cost

   .. math::

      \frac{w(V(H))}{2}+\frac{w_a-\sum_i|d_i|}{2}.

   The first term lower-bounds the cost of every cover of :math:`H`.

.. prf:proof::

   The real solution has positive counts at every fractional
   vertex. Thus an optimal dual has incident edge weights summing
   to the vertex price there. The same tightness argument as in
   :prf:ref:`cor-finite-design-single-tight-vertex-deletion`
   confines these weights to :math:`H`. Their total is
   :math:`w(V(H))/2`, a lower bound for every cover.

   Subtract the total incident weights of the two classes of a
   component of :math:`H-a`. Edges within that component cancel
   between the two sums. The difference :math:`d_i` is the total
   dual weight of edges from :math:`a` into :math:`U_i`, less the
   total into :math:`V_i`. Therefore :math:`|d_i|` is at most the
   total into the component. Summing gives at most the incident
   weight :math:`w_a` at :math:`a`. The displayed cost follows by
   writing each cheaper class price as
   :math:`(w(U_i)+w(V_i)-|d_i|)/2` and adding :math:`w_a`.

At unit prices, :math:`\sum_i|d_i|` is an integer of the same
parity as :math:`|V(H)|-1`. It is at most one. If the tight
component has odd order, each remaining color balance is zero.
If it has even order, exactly one remaining component has an
imbalance of one. In the latter case, all positive dual weight
incident to the deleted vertex goes to the larger class of that
component. This follows because the imbalance already accounts
for its full unit weight.

For a weighted example, take two triangles sharing an edge with
endpoints :math:`a,x`, and call the other vertices :math:`u,v`.
Use prices :math:`w_a=3` and :math:`w_x=w_u=w_v=2` and demand
three on every edge. The dual weights :math:`1/2` on :math:`ax`,
:math:`5/4` on each of :math:`au,av`, and :math:`3/4` on each of
:math:`xu,xv` certify the all-:math:`3/2` real optimum of
:math:`27/2`. After deleting :math:`a`, the color classes have
prices two and four. Here the imbalance term reduces the bound
on the integer allocation to fourteen. Select :math:`a,x` in
the cover, at cost five, and add the floor cost nine. Since
all prices are integers, :math:`\lceil27/2\rceil=14` is a lower
bound as well.


.. prf:corollary:: Color imbalance for a tight vertex deletion set
   :label: cor-finite-design-tight-deletion-set-balance

   Let :math:`H` be a connected tight rounding component of an
   optimal half-integral witness with positive rational row prices
   :math:`w`. Suppose that deleting :math:`S\subseteq V(H)` leaves
   a bipartite graph. With color classes :math:`U_i,V_i` on its
   components, put :math:`D=\sum_i |w(U_i)-w(V_i)|`. Selecting
   all of :math:`S` and the cheaper class of each remaining
   component gives a cover of cost

   .. math::

      \frac{w(V(H))}{2}+\frac{w(S)-D}{2}.

   For an optimal real dual :math:`y`, one has
   :math:`D\le w(S)-2\sum_{e\subseteq S}y_e`.

.. prf:proof::

   As in :prf:ref:`cor-finite-design-tight-deletion-price-balance`,
   dual weights saturate the prices at fractional vertices and
   stay in the tight component. Subtracting the incident dual
   sums on the two classes of a remaining component leaves only
   edges from that component to :math:`S`. Its price imbalance
   is bounded by the dual weight of those edges. The total dual
   weight crossing from :math:`S` to its complement is the sum
   of the prices in :math:`S` less twice the weight internal to
   :math:`S`. This proves the bound on :math:`D`. The cover cost
   follows by adding :math:`w(S)` to the cheaper price for each
   remaining component.

At unit prices, :math:`D` has the parity of :math:`|V(H)|-|S|`.
With two deleted vertices in an even-order component, it is zero
or two. The all-deletions-and-colors cover meets the fractional
lower bound exactly when :math:`D=2`. The choice of deletion set
can therefore affect whether coloring alone certifies optimality.

For example, use two disjoint triangles :math:`a,b,c` and
:math:`a',b',c'`. Attach leaves :math:`d,d'` to :math:`a,a'`
and join :math:`a` to :math:`a'`. Give every edge demand three
and every vertex price one. The matching with edges
:math:`ad,bc,a'd',b'c'` certifies the all-:math:`3/2` witness
of real cost twelve. Deleting :math:`a,a'` leaves two edges
and two isolated vertices, giving :math:`D=2`. The resulting
cover has size four and gives integer cost twelve. Deleting
:math:`b,b'` instead leaves a bipartite tree with two color
classes of size three. Then :math:`D=0` and that coloring
constructs a cover of size five.


.. prf:corollary:: A tight witness requiring two vertex deletions
   :label: cor-finite-design-certified-two-tight-deletions

   For positive integers :math:`k,l`, there is a connected demand
   graph whose unique real optimum assigns :math:`3/2` to each
   vertex. All demands equal three and prices equal one. Its
   tight graph has :math:`6(k+l)+7` vertices and requires two
   deletions to become bipartite. Its unique valid pair consists
   of the two vertices of greatest degree. A coloring after
   deleting them certifies the integer optimum :math:`9(k+l)+11`.

.. prf:proof::

   Take two disjoint copies of the construction of
   :prf:ref:`cor-finite-design-single-tight-vertex-deletion`, with
   :math:`k` and :math:`l` chorded seven-cycles, respectively.
   Let their common vertices be :math:`a,b`. Join them by a
   two-edge path through a new vertex :math:`c`.

   In the copy with :math:`m` seven-cycles, alternate dual
   weights :math:`\epsilon_m,1-\epsilon_m` on the edges of each
   cycle, starting and ending at the common vertex with weight
   :math:`\epsilon_m=1/(8m)`. In its triangle, use :math:`1/8`
   on each edge at the common vertex and :math:`7/8` on the
   opposite edge. Give each of the two new edges weight
   :math:`1/2` and every chord weight zero. These weights
   saturate every vertex. Since the graph of positive weights
   is connected and contains odd cycles, equality on those
   edges forces the all-:math:`3/2` solution.

   Each copy contains an odd seven-cycle and a triangle with
   only its common vertex in their intersection. A deletion pair
   must meet both copies. Hence one deletion must be the common
   vertex of each copy. These vertices have degrees
   :math:`3k+3` and :math:`3l+3`, and the remaining degrees are
   at most three.

   After the two deletions, each seven-cycle contributes a
   six-vertex path, each triangle contributes an edge, and
   :math:`c` is isolated. The smaller color classes contribute
   three vertices per path and one per edge. Together with the
   two deleted vertices this is a cover of size :math:`3(k+l)+4`.
   It attains the rounded fractional lower bound from
   :prf:ref:`cor-finite-design-tight-deletion-set-balance`.
   The floors contribute :math:`6(k+l)+7`, giving the stated
   integer optimum.


.. prf:corollary:: Tree-linked tight components with many required deletions
   :label: cor-finite-design-tree-linked-tight-deletions

   Let :math:`T` be a tree with :math:`r\ge2` vertices. At each
   tree vertex :math:`v`, attach :math:`m_v\ge1` seven-cycles
   and a triangle, all sharing :math:`v` and otherwise disjoint.
   Add one chord from :math:`v` to a nonneighbor of :math:`v`
   in each seven-cycle. Subdivide every tree edge once. Give
   every resulting edge demand three and every vertex price one.
   Write :math:`M=\sum_v m_v`.

   The unique real optimum assigns :math:`3/2` everywhere.
   The unique minimum-size deletion set leaving a bipartite
   graph is the original vertex set of :math:`T`. One coloring
   after this deletion gives the exact integer optimum
   :math:`9M+6r-1`.

.. prf:proof::

   For a tree edge :math:`uv`, let :math:`n_u,n_v` be the
   numbers of vertices on the :math:`u` and :math:`v` sides
   after removing the edge. Assign dual weights
   :math:`n_v/r` on the edge from :math:`u` to its subdivision
   vertex and :math:`n_u/r` on the edge from that vertex to
   :math:`v`. They sum to one at each subdivision vertex.
   At any original vertex, the far sides of its incident tree
   edges partition the other :math:`r-1` original vertices.
   The incident weight from subdivided edges is therefore
   :math:`(r-1)/r`.

   At original vertex :math:`v`, alternate dual weights
   :math:`\epsilon_v,1-\epsilon_v` around each seven-cycle,
   beginning and ending at :math:`v` with
   :math:`\epsilon_v=1/(4r m_v)`. On the triangle, use
   :math:`1/(4r)` on each edge at :math:`v` and
   :math:`1-1/(4r)` on its other edge. The cycles and triangle
   together contribute :math:`1/r` at :math:`v`. All vertex
   prices are saturated. Give the chords weight zero.
   The positive dual edges form a connected graph containing
   odd cycles, so equality on these edges forces every count
   to be :math:`3/2`. This feasible witness attains the dual
   bound.

   The cycles and triangle at distinct original vertices
   are vertex-disjoint. Each such group contains two odd
   cycles that intersect only at its original vertex. A
   deletion set meeting every odd cycle needs one vertex
   from each group, and with exactly one per group it must
   use that common vertex. Deleting all original vertices
   leaves six-vertex paths, one edge from each triangle,
   and isolated subdivision vertices. Thus the required
   deletion set has size :math:`r` and is unique.

   The tight graph has :math:`6M+4r-1` vertices, including
   :math:`r-1` subdivision vertices. Select the original
   vertices and the smaller color classes of the remaining
   components. This uses :math:`3M+2r` vertices, meeting the
   rounded fractional cover lower bound. The floors contribute
   :math:`6M+4r-1`, which gives the stated integer optimum.


.. prf:corollary:: When subdivided links preserve the half-integral optimum
   :label: cor-finite-design-center-link-half-witness

   Use the same cycle and triangle groups as in
   :prf:ref:`cor-finite-design-tree-linked-tight-deletions`, but
   connect their centers by subdividing every edge of a connected
   simple graph with :math:`r\ge2` vertices and :math:`e` edges.
   All demands are three and all prices are one. The allocation
   assigning :math:`3/2` to every vertex is optimal for the real
   relaxation exactly when :math:`e\le r`. It is the unique real
   optimum exactly when the center graph is a tree. In the
   unicyclic case, the integer optimum is :math:`9M+6r`, where
   :math:`M` is the total number of seven-cycles.

.. prf:proof::

   Connectivity gives :math:`e\ge r-1`. The case :math:`e=r-1`
   is the tree construction in the preceding corollary.
   If :math:`e=r`, the center graph has exactly one cycle.
   Orient that cycle cyclically and orient each tree attached
   to it away from the cycle. Each original center has one
   incoming edge. Match each subdivision vertex to the head of
   its original edge. This covers every center and every
   subdivision vertex once. Deleting the center from a
   seven-cycle leaves a path on six vertices, whose consecutive
   pairs give a matching. The two remaining vertices of each
   triangle form a matched edge. Together these edges give a
   perfect matching of the whole demand graph. Its dual lower
   bound equals the cost of the all-:math:`3/2` allocation.

   Deleting all centers leaves the paths, triangle edges, and
   isolated subdivision vertices. Select the centers and the
   smaller color classes of those components. The cover uses
   :math:`3M+2r` vertices, exactly half the :math:`6M+4r`
   vertices. Adding the floors gives the integer cost
   :math:`9M+6r`, equal to the real optimum. In particular,
   there is a different real optimum.

   If :math:`e>r`, change each center count from :math:`3/2`
   to two and each subdivision count from :math:`3/2` to one.
   Leave the other counts at :math:`3/2`. Each link edge still
   meets demand three, and no edge in a cycle or triangle group
   loses mass. The total changes by :math:`(r-e)/2<0`, so the
   all-:math:`3/2` allocation cannot be optimal in this case.


.. prf:corollary:: Exact costs for uniformly demanded subdivided center links
   :label: cor-finite-design-exact-uniform-center-links

   Start with a connected simple center graph on :math:`r\ge2`
   vertices and :math:`e` edges. Subdivide each edge once.
   At each center attach a nonempty collection of odd cycles.
   Each cycle meets the rest of the graph only at its center.
   Chords may join its center to vertices of that cycle.
   Write :math:`P=\sum_C (|C|-1)/2`, summed over the attached
   cycles. Give all vertices unit prices and floor one, and
   all edges the same integer demand :math:`d\ge3`.

   When :math:`e=r-1`, the unique real optimum assigns
   :math:`d/2` to each vertex. The integer minimum is
   :math:`\lceil d(2P+2r-1)/2\rceil`.
   When :math:`e\ge r`, the real and integer minima both equal

   .. math::

      d(P+r)+e-r.

   In particular, for :math:`M` seven-cycles and one triangle
   at each center with demand three, this gives :math:`9M+5r+e`
   whenever the center graph contains a cycle.

.. prf:proof::

   Deleting a center from an attached cycle of length
   :math:`2k+1` leaves a path on :math:`2k` vertices. Pairing
   consecutive vertices gives a matching of size :math:`k`.
   Thus the private vertices of all the cycles have total
   count at least :math:`dP`. Assigning
   :math:`\lfloor d/2\rfloor,\lceil d/2\rceil` alternately
   along each path attains this bound. Its edges to the center,
   including any chords, meet the demand whenever the center
   count is at least :math:`\lceil d/2\rceil`.

   In the tree case, choose a root center and orient the links
   away from it. Pair each subdivision with its child center.
   At the root, choose one attached odd cycle. Give its edges
   weight :math:`1/2`, give the center and subdivision pairs
   and all private pairs outside that cycle weight one, and
   give every other edge weight zero. The incident weights at
   each vertex sum to one. Averaging over every root and every
   choice of its cycle gives positive weight to both halves of
   every link, and to every attached cycle edge. The allocation
   assigning :math:`d/2` everywhere attains the resulting dual
   bound. Every optimum must make all positive-weight edges
   tight. Those edges connect the whole graph and contain an
   odd cycle, so their equalities force every count to be
   :math:`d/2`. The tree demand graph has :math:`2P+2r-1`
   vertices.
   For the integer optimum, assign :math:`\lceil d/2\rceil`
   to the centers and :math:`\lfloor d/2\rfloor` to the
   subdivisions, using the alternating assignments on the paths.
   The result costs :math:`d(P+r-1)+\lceil d/2\rceil`,
   which equals the rounded real bound.

   If :math:`e\ge r`, choose a spanning tree and one more
   edge in the center graph. Orient the resulting unique cycle
   cyclically and orient its attached trees away from the cycle.
   Each center has one incoming edge, so its subdivision
   vertex can be matched to that center. The :math:`r` edges
   of this matching require at least :math:`dr` rows, in
   addition to the :math:`dP` rows on the private vertices.
   The :math:`e-r` unmatched subdivisions each require their
   floor of one. Assign :math:`d-1` to all centers and one
   to every subdivision. Use the same alternating assignments
   on the paths, which are feasible because
   :math:`d-1\ge\lceil d/2\rceil`. Every demand holds
   and the total equals the lower bound.


.. prf:corollary:: Exact row demands on a bipartite core with attachments
   :label: cor-finite-design-conditioned-bipartite-core

   Consider edge constraints :math:`x_i+x_j\ge d_{ij}` with
   nonnegative integer demands, positive integer floors
   :math:`p_i`, and positive rational row prices :math:`w_i`.
   Let a set of vertices induce a bipartite core. Suppose each
   connected component outside the core is bipartite and has
   at most one neighboring core vertex. Components with a
   neighbor can attach to that vertex by any number of edges.
   The least price of an integer allocation can be found by
   computing one table for each attached component and solving
   one threshold cut on the core. Computing the table requires
   at most one bipartite solve per allowed attachment count.

.. prf:proof::

   Let :math:`U_i=\max(\{p_i\}\cup\{d_{ij}-p_j:j\sim i\})`.
   A count exceeding :math:`U_i` can be reduced to that value:
   the neighboring floors suffice on all incident edges.
   Thus use :math:`p_i\le x_i\le U_i` throughout.

   For a component attached at :math:`i`, fix
   :math:`x_i=k`. An incident edge to :math:`j` only raises
   the private floor to :math:`\max(p_j,d_{ij}-k)`, which
   is at most :math:`U_j`. All other private constraints still
   form the original bipartite graph. Their exact cost at
   each :math:`k` is obtained by the bipartite cut below with
   linear costs. Keep a minimizing allocation for each count
   or solve again at the selected count. Solve any component
   with no attachment once and add its price as a constant.
   Define :math:`c_i(k)` as :math:`w_i k` plus the sum of
   the table entries at :math:`k` for all components attached
   to :math:`i`.

   For the core cut, put :math:`t_i=x_i-p_i` on the left
   and :math:`t_j=U_j-x_j` on the right of the bipartition.
   A Boolean threshold node for :math:`t_v\ge h` has value
   one on the source side of the cut. Consecutive nodes give
   the implications from higher to lower thresholds. For an
   edge from left :math:`i` to right :math:`j`, write
   :math:`\alpha=p_i+U_j-d_{ij}\ge0`. The edge demand is
   equivalent to :math:`t_j\le t_i+\alpha`. For each
   right threshold :math:`h>\alpha`, add the implication
   to left threshold :math:`h-\alpha`. The left threshold
   is available because :math:`U_i+p_j\ge d_{ij}`.

   In the oriented order of :math:`t_v`, consecutive
   differences of the unary cost can have either sign.
   For a difference :math:`\Delta\ge0`, put an arc of
   capacity :math:`\Delta` from its threshold node to
   the sink. For :math:`\Delta<0`, put an arc of capacity
   :math:`-\Delta` from the source to that node and add
   :math:`\Delta` to the objective constant. With the
   value of each unary cost at :math:`t_v=0` included
   in the constant, these costs telescope to the tabulated
   objective. Make every implication capacity larger than the
   sum of the finite cost capacities. The all-zero oriented
   state satisfies every implication, so a minimum cut meets
   the hard constraints. Its counts and the minimizing table
   allocations together give a feasible design of the cut
   price plus the constants. Every feasible design costs at
   least its core counts' tabulated objective.

The final cut uses :math:`\sum_i(U_i-p_i)` threshold nodes
over the core, and each core edge contributes at most the
smaller of its endpoint widths in implications. A common
denominator for the prices has bit length bounded by the sum
of their input bit lengths. Scaling by it makes all cut costs
integers. The bit complexity, including the table solves,
is polynomial in the integer widths and the binary input
length. To compute the real
optimum, shift by the integer floors and use half-integrality
from :prf:ref:`prop-finite-design-mixed-cover-rounding` with
positive row prices. Doubling the demands and floors and
then dividing the optimum integer counts and cost by two
recovers a real optimum for the original instance.

For example, take a four-cycle core with unit floors and
prices and edge demands five. At one core vertex attach
two private vertices with prices three and one, floors one,
and mutual demand three. Give each of their edges to the
core vertex demand four. The unary values for that core
vertex at counts one through four are :math:`13,10,8,9`.
The exact price is 15, attained by counts :math:`3,2,3,2`
around the core starting at the attachment, and by counts
one and two on the private vertices in decreasing-price order.


.. prf:corollary:: Absorbing unit-price bipartite attachments into core floors
   :label: cor-finite-design-unit-price-attachment-floors

   Give a row-demand graph nonnegative integer edge demands,
   nonnegative integer vertex floors, and unit prices. Choose
   a core. Every connected component outside it is bipartite
   and has at most one neighboring core vertex. For each
   component, let :math:`L` be the least integer cost for its
   internal demands and private floors. If it attaches at :math:`i`, let
   :math:`f` be the first integer count at or above the floor
   of :math:`i` for which the conditional component cost is
   :math:`L`. Raise each core floor to the greatest such
   threshold among its attachments, or keep its original
   floor when it has none.

   The full integer minimum is the minimum on the core with
   the raised floors plus the sum of all private costs
   :math:`L`. Each threshold can be found by binary search,
   using one bipartite solve per trial count. A bipartite core
   then uses one more ordinary bipartite solve, even if its
   attachments create odd cycles in the full graph.

.. prf:proof::

   Fix an attachment and write :math:`g(k)` for its conditional
   real optimum at root count :math:`k`. Each edge to the
   root imposes a private lower bound of the form
   :math:`x_j\ge d_{ij}-k`. Increasing :math:`k` relaxes
   all these inequalities, so :math:`g` is nonincreasing.
   Interpolating two conditional solutions gives a feasible
   solution at the interpolated count, which proves convexity.
   At integer :math:`k` the constraint right-hand sides
   are integer. Changing column signs on one side of the
   private bipartition makes the edge rows oriented incidence
   rows, and adjoining coordinate bounds preserves total
   unimodularity. Thus the conditional real and integer
   optima coincide at every integer :math:`k`. Their value
   is an integer because the prices are one.

   Once :math:`k` reaches the maximum of its floor and all
   values :math:`d_{ij}-p_j` on its private edges, the
   private floors meet every root edge. Hence :math:`g(k)=L`
   by then. The predicate :math:`g(k)=L` is monotone and
   gives the binary search. Every integer step before the
   first such count strictly lowers :math:`g` by at least
   one. Indeed, a zero difference would force all later
   integer differences to be nonnegative by convexity and
   nonpositive by monotonicity, making the sequence constant.

   At a core vertex below its new floor, raise the count by
   one. An attachment with greatest threshold reduces its
   minimum cost by at least one, and the others weakly
   reduce theirs. The root increment costs one and relaxes
   all core edge constraints. Iterating gives a feasible
   allocation respecting the raised floors at weakly lower
   total cost. At those floors all private optimum costs are
   :math:`L`, so minimizing on the core and recovering the
   conditional private solutions attains the stated sum.

For a root and private pair with all residual floors zero, let
:math:`p` be its internal demand and :math:`a,b` its two
demands to the same root. Here :math:`L=p` and

.. math::

   g(k)=\max\bigl(p,(a-k)_+ +(b-k)_+\bigr),\qquad
   f=\max\left(0,a-p,b-p,\left\lceil\frac{a+b-p}{2}\right\rceil\right).

The formula for :math:`f` follows by writing the sum of the
two positive parts as the maximum of zero, either argument,
and their sum. For example, take integers :math:`r\ge3`,
:math:`q\ge1`, and :math:`0\le s\le q`. On a bipartite core with :math:`r`
vertices on each side, join left vertex :math:`i` to
right vertices :math:`i,i+1,i+2` modulo :math:`r` with
respective demands :math:`4+q,4+q,4+s`.
Attach a private pair to every core vertex with
:math:`(a,b,p)=(3,3,2)`. Starting at zero floors, the
core floors rise to two and the private pairs contribute
:math:`4r`. The first two edge types form an even cycle at
residual demand :math:`q`. Its perfect matching requires
:math:`qr` increments. Assigning :math:`q` to each vertex
on one side also meets the other edges' residual demand
:math:`s`. Including the new core floors, the least total is
:math:`(8+q)r`.


.. prf:corollary:: Half-integral floors for the real private-component reduction
   :label: cor-finite-design-half-integral-attachment-floors

   Use the hypotheses of
   :prf:ref:`cor-finite-design-unit-price-attachment-floors`.
   For an attachment, let :math:`\phi` be the first *real*
   root count at or above its original floor for which the
   conditional private cost equals its internal minimum
   :math:`L`. Then :math:`2\phi` is an integer. Raise each
   core floor to the greatest real threshold of its
   attachments, retaining the original floor when there
   are no attachments. The real minimum equals
   the core real minimum with these floors, plus the sum
   of private costs :math:`L`. For the integer minimum,
   take the ceilings of these same core floors and solve
   the integer core problem.

.. prf:proof::

   At fixed real root count :math:`k`, the conditional
   private dual has nonnegative variables on internal
   demand edges, on the private floors, and on the
   root-imposed lower bounds. Each variable consumes
   one unit of capacity at each private vertex in its
   constraint, and the total available at a vertex is
   one. Changing signs on one side of the private
   bipartition makes this an incidence system with
   singleton columns for floors and root-imposed bounds.
   Total unimodularity implies that the compact dual
   feasible polytope has integer extreme points.

   The conditional cost is therefore the maximum of
   finitely many affine functions of :math:`k`. Their
   slopes are nonpositive integers because each
   root-imposed bound is of the form :math:`d-k`. A
   zero-slope affine function uses no root-imposed
   bounds and has value at most :math:`L`. Thus wherever
   the cost is greater than :math:`L`, every active affine
   function has slope at most minus one. Increasing the
   root count to :math:`\phi` saves at least as much in
   private cost as it adds to the cost of the root.

   To see the half-integrality of :math:`\phi`, consider
   the covering polyhedron of the private component
   together with its root, including all its integer
   floors and edge demands. The equality that the
   private cost is :math:`L` defines a nonempty face:
   :math:`L` is a lower bound throughout and is attained
   for a sufficiently large root count. The minimum root
   count on this face is attained at one of its vertices,
   because the polyhedron is pointed and the objective
   is bounded below. A face vertex is also a vertex of
   the full covering polyhedron. After shifting the
   integer floors, the half-integrality argument in
   :prf:ref:`prop-finite-design-mixed-cover-rounding`
   applies to all its vertices. Hence :math:`2\phi`
   is an integer.

   At any root below its greatest real threshold, raising
   it to that threshold decreases the cost of an
   attachment attaining the greatest threshold by at
   least the increase. Every other private cost weakly
   decreases, and all edges on the core remain feasible.
   Thus the real minimization can impose those floors.
   An integer root count first reaches the private
   minimum at :math:`\lceil\phi\rceil` because conditional
   bipartite optima are integral at integer counts.
   The integer floor reduction then gives the stated
   integer minimum.

For a private pair with root demands three and four,
internal demand two, and zero floors, the real root
threshold is :math:`5/2` and :math:`L=2`. The real and
integer minima of the triangle are :math:`9/2` and five.
If one more core vertex is connected to the root by
demand three, both minima become five. The real core
can meet that edge with counts :math:`(5/2,1/2)`, while
the integer core can use :math:`(3,0)`.


.. prf:corollary:: Lifting a reduced real cover's dual certificate
   :label: cor-finite-design-lift-private-floor-dual

   In
   :prf:ref:`cor-finite-design-half-integral-attachment-floors`,
   let :math:`f_i` be the raised real floor at core
   vertex :math:`i`, and let :math:`\lambda_i` be the
   corresponding floor weight in an optimal dual of the
   reduced real problem. An optimal dual of the original
   problem can be constructed from this dual, an internal
   dual optimum for each private component, and at most
   one extra conditional dual solution per core vertex.

.. prf:proof::

   In the dual, each vertex has incident edge weights
   plus any floor weight bounded by one. Keep all core
   edge weights. When :math:`f_i` equals the original
   floor, assign :math:`\lambda_i` to that floor and use
   internal optimal duals for its attachments, with
   weight zero on root edges. A component without an
   attachment also keeps its internal optimum.

   When :math:`f_i` exceeds the original floor, choose
   one attachment whose threshold equals :math:`f_i`.
   Its conditional objective has an active affine
   piece just below :math:`f_i` with slope :math:`-s`
   for some integer :math:`s\ge1`. The corresponding
   dual remains optimal at :math:`f_i` by continuity.
   Its weights on the root-imposed private bounds
   sum to :math:`s`, and its conditional value there
   is the internal minimum :math:`L`. An internal
   optimum has the same value with all root-imposed
   weights zero.

   Since :math:`0\le\lambda_i\le1\le s`, take the
   convex combination with weight :math:`\lambda_i/s`
   on the conditional dual and the remaining weight
   on the internal dual. Interpret the root-imposed
   weights as original edge weights to the root.
   Their sum is now :math:`\lambda_i`, which replaces
   the raised-floor weight in the root capacity.
   Private capacities remain feasible. The conditional
   objective uses right-hand sides :math:`d_{ij}-f_i`
   on those root-imposed bounds; the original edge
   demands are :math:`d_{ij}`. Lifting the combination
   therefore adds :math:`f_i\lambda_i` to its value
   :math:`L`. Use the internal dual for each
   remaining attachment.

   The resulting dual is feasible on the full graph
   and its objective is the reduced core optimum plus
   the sum of internal minima. The real floor reduction
   proves that this is the original real optimum.

For the private triangle with edge demands three and
four to the root and internal demand two, the raised
floor is :math:`5/2` and has weight one in the dual for
the isolated core vertex. At that threshold the two
root-imposed bounds both have weight one in a conditional
dual, so :math:`s=2`. Mixing equally with the internal
dual gives weight :math:`1/2` on each of the three
original edges and certifies the value :math:`9/2`.


.. prf:corollary:: When weighted private components can raise a core floor
   :label: cor-finite-design-weighted-private-floor-criterion

   Use the same attachments and integer demands and
   floors as in
   :prf:ref:`cor-finite-design-half-integral-attachment-floors`,
   with positive rational row prices. At a core vertex
   :math:`i`, write :math:`w_i` for its price and
   :math:`G_i(k)` for the sum of conditional private
   costs at root count :math:`k`. Let :math:`f_i` be the
   first real count at or above the original floor at
   which all those costs attain their internal minima.
   Put :math:`F_i=\lceil f_i\rceil`.

   When the floor is raised, the real and integer tests
   for imposing it at vertex :math:`i` are respectively

   .. math::

      -G_i'(f_i-) \ge w_i,\qquad
      G_i(F_i-1)-G_i(F_i) \ge w_i.

   Each test is sufficient for that floor change in
   every core. If it fails, the same change can worsen
   the respective optimum even on an isolated core
   vertex with those attachments. The tests are vacuous
   when the corresponding floor is unchanged.

.. prf:proof::

   At fixed root count the private feasible set
   depends on the count through lower bounds. By
   linear programming duality, each conditional cost
   is convex, nonincreasing, and piecewise affine.
   At integer root counts the private bipartite
   program has an integral minimizer even at weighted
   prices, by incidence total unimodularity.

   Each breakpoint of :math:`G_i` above the original
   floor is half-integral. Choose a slope strictly
   between its two adjacent slopes. Subtracting that
   slope times the root count exposes precisely the
   given breakpoint among the minimizing root counts.
   This is a linear objective on the covering
   polyhedron of the root and its attachments. Its
   minimum is attained at a vertex of that
   polyhedron, which is half-integral by the argument
   in :prf:ref:`prop-finite-design-mixed-cover-rounding`.
   In particular, if the floor is raised, the plateau
   threshold :math:`f_i` is half-integral and
   :math:`-G_i'(f_i-)=2[G_i(f_i-1/2)-G_i(f_i)]`.

   The real left derivative of :math:`G_i` at
   :math:`f_i` is its largest slope below that point.
   If it is at most :math:`-w_i`, increasing any lower
   root count to :math:`f_i` saves at least the added
   price. For integer root counts, the consecutive
   differences of the convex cost are nondecreasing.
   Thus the last step to :math:`F_i` gives the smallest
   saving among the steps up to that floor, and the
   integer test permits all of them. Raising a root
   preserves all core demands and leaves other roots'
   private costs unchanged. At the raised floor the
   private objective is constant, so its minimum can
   be added to the reduced core price.

   If the real test fails, an isolated core vertex
   can choose a count just below :math:`f_i` and pay less
   than at :math:`f_i`. Larger counts keep the private
   cost constant and strictly increase root cost.
   If the integer test fails, the count :math:`F_i-1`
   gives the same strict improvement over
   :math:`F_i` on an isolated core.

Suppose each private component's prices are integer
multiples of :math:`\delta_C>0`. For the real test it
suffices that :math:`w_i\le\sum_C\delta_C` over
attachments with threshold :math:`f_i`. For the integer
test the sum can include every attachment with real
threshold greater than :math:`F_i-1`. In the private
dual, scaling by :math:`1/\delta_C` gives integer
capacities and a totally unimodular constraint
matrix. An active negative slope is therefore at
most :math:`-\delta_C` near a plateau. At integer
counts the private optimum price is a multiple of
:math:`\delta_C`, so any strict drop in the final
integer step is at least that large. This includes
the unit-price reduction.

For a single attachment, the greatest common price
unit is sharp as a bound uniform over all graphs
using a fixed finite collection of private prices.
After clearing denominators, B?zout's identity
provides two multisets from that collection with
total prices :math:`P_A=P_B+\delta`, where
:math:`\delta` is the common price unit. Both multisets
can be made nonempty by adding the same price to
both. Use them as the two sides of a complete
bipartite private graph with demand one on every
edge. Connect the root to each vertex on side
:math:`A`, also with demand one and zero floors.
With root count :math:`0\le k\le1`, the optimum
assigns :math:`1-k` on side :math:`A` and :math:`k`
on side :math:`B`: it suffices to assign the smallest
count on a side to all its vertices. The private cost
is :math:`P_B+\delta(1-k)` and becomes constant for
:math:`k\ge1`. Both floor tests therefore fail when
the root price is greater than :math:`\delta`.

For an example where the tests differ, let the root
price be :math:`3/2`, with one private pair priced at
one per row. Give its root edges demands three and
four and its internal edge demand two, with zero
floors. The plateau starts at :math:`5/2`. Its real
left slope is :math:`-2`, while the integer drop
from two to three is one. The real floor change is
valid, but the integer optimum can use root count two
with price six, below :math:`13/2` at the raised floor.
Now attach a unit-price private leaf with demand
three to the same root. The greatest threshold
becomes three. The real left slope is only
:math:`-1`, while the last integer drop is two.
The integer floor change is valid, and in the real
problem the root count :math:`5/2` costs
:math:`25/4`, below :math:`13/2` at count three.


.. prf:corollary:: A dual test for weighted private floors on a fixed core
   :label: cor-finite-design-weighted-private-floor-dual-capacity

   Use the positive rational prices, integer demands and
   floors, and bipartite private attachments of
   :prf:ref:`cor-finite-design-weighted-private-floor-criterion`.
   At root :math:`i`, let :math:`a_i` be the original floor,
   :math:`G_i` the sum of conditional private costs, and
   :math:`f_i` the first count at or above :math:`a_i`
   at which that sum reaches its minimum. Put
   :math:`F_i=\lceil f_i\rceil`.

   Raising the real floors to :math:`f_i` preserves the
   optimum if and only if the raised-core linear
   program has an optimal dual whose floor weights
   satisfy

   .. math::

      \lambda_i\le -G_i'(f_i-)

   at each genuinely raised floor. Raising the
   integer floors to :math:`F_i` preserves the integer
   optimum if the raised-core linear program has an
   optimal dual with

   .. math::

      \lambda_i\le G_i(F_i-1)-G_i(F_i)

   at each genuinely raised floor. This integer
   condition is also necessary on a bipartite core.

.. prf:proof::

   First consider any convex piecewise-affine
   private cost :math:`\Gamma_i` on
   :math:`[a_i,\infty)` that is nonincreasing and
   constant with value :math:`L_i` from a raised
   floor :math:`m_i` onward. The full core objective
   is the sum of :math:`w_i k_i+\Gamma_i(k_i)`,
   up to the costs of unattached components.
   Keep all core demand inequalities. Write the
   reduced linear dual with nonnegative edge
   weights :math:`y_e` and floor weights
   :math:`\lambda_i`, satisfying
   :math:`\sum_{e\ni i}y_e+\lambda_i=w_i`.
   If :math:`\lambda_i\le-\Gamma_i'(m_i-)` at
   each raised floor, the subgradient inequality
   gives

   .. math::

      \Gamma_i(k_i)\ge L_i-\lambda_i(k_i-m_i).

   At an unchanged floor this follows from
   :math:`\Gamma_i=L_i` and :math:`k_i\ge m_i`.
   Adding the core prices and using the edge
   constraints gives the reduced dual price plus
   :math:`\sum_i L_i` as a lower bound. It is
   attained when the reduced primal and dual are
   optimal.

   Conversely, suppose a raised optimum also
   minimizes the full convex objective. Express
   each :math:`\Gamma_i` as a maximum of finitely
   many affine pieces of slopes :math:`B_{ij}`.
   In an optimal epigraph dual let :math:`\alpha_{ij}`
   be the nonnegative weights on these pieces,
   summing to one at each vertex, and let
   :math:`\eta_i` price the original floors.
   The stationarity equations give

   .. math::

      \sum_{e\ni i} y_e
      +\eta_i-\sum_j B_{ij}\alpha_{ij}=w_i.

   Use :math:`\lambda_i=\eta_i-\sum_j B_{ij}\alpha_{ij}`
   as the reduced floor weight. Only active pieces
   can carry positive weight. At a raised floor
   the original floor is slack, and active slopes
   lie between :math:`\Gamma_i'(m_i-)` and zero.
   At a count above the reduced floor, both the
   original floor price and the active slopes
   vanish. Thus the reduced dual is feasible,
   satisfies the caps, and is complementary to
   the reduced primal. Applying this argument to
   :math:`\Gamma_i=G_i` and :math:`m_i=f_i`
   proves the real claim.

   For integer counts, interpolate :math:`G_i`
   linearly between consecutive integers. The
   interpolated :math:`\Gamma_i` is convex, agrees
   with the exact private optimum at integer
   counts by private incidence integrality, and
   is constant from :math:`F_i`. Its left
   derivative there is the negative of the
   stated last integer decrease. A capped dual
   therefore gives an unraised continuous
   optimum satisfying the raised integer floors.

   This optimum can be chosen half-integral.
   Intersect the raised core polyhedron with an
   integer-coordinate cell containing an
   optimum. The objective is affine there.
   A vertex has each connected component of its
   tight demand edges anchored by an integer
   bound or containing an odd cycle, by the
   alternating-perturbation argument in
   :prf:ref:`prop-finite-design-mixed-cover-rounding`.
   Integer bounds propagate integer values,
   and odd cycles give half-integer values.

   Let :math:`z` be that half-integral optimum.
   Clamp any unraised integer optimum
   :math:`y` to the coordinate intervals
   :math:`[\lfloor z_i\rfloor,\lceil z_i\rceil]`
   to obtain :math:`q`. The same rounding proof
   shows that :math:`q` is feasible and
   :math:`r=y-q` is a feasible direction at
   :math:`z`. Set :math:`H_i(k)=w_i k+\Gamma_i(k)`.
   At a fractional coordinate the affine slope
   on the cell is a subgradient at both
   endpoints. At an integer coordinate
   :math:`q_i=z_i`, so convexity gives the
   directional secant inequality. In both cases,

   .. math::

      H_i(y_i)-H_i(q_i)\ge H_i'(z_i;r_i).

   Here the derivative on the right is one-sided
   in direction :math:`r_i`. Its sum is nonnegative
   by optimality along :math:`r`. Hence :math:`q`
   is an integer optimum and satisfies the
   raised floors since both endpoints of each
   interval do. This proves sufficiency on
   any core.

   On a bipartite core, truncate each count at
   an integer at least its raised floor and
   largest incident demand. This preserves
   optima since later private costs are
   constant and row prices are positive.
   Replace the count above its original floor
   by a sum of unit-bounded segment variables
   with prices given by successive differences
   of :math:`H_i`. These prices are
   nondecreasing. Filling segments in this
   order realizes the interpolated objective.
   The core-edge matrix repeats columns of a
   signed incidence matrix. Repeating columns
   and adding coordinate bounds preserves total
   unimodularity, and the right-hand sides
   are integer. The interpolation and the
   reduced bipartite linear program both have
   integer optima. Equality in the integer
   problem therefore implies equality of the
   relaxed values and hence the capped dual.

For example, on the core edge :math:`x+y\ge1` take
prices :math:`2,3/2` and attach a unit-price private
leaf to :math:`x` with demand one. Start at zero
floors. The raised floor is :math:`x\ge1`, and
both optima cost two. A reduced dual with edge
weight :math:`3/2` prices the raised floor at
:math:`1/2`, within the cap of one. The dual with
edge weight zero also attains the reduced value
but prices the floor at two.

Integer necessity can fail on a nonbipartite
core. Use a unit-price triangle with unit edge
demands and attach a private leaf of price
:math:`1/2` by a single demand-one edge.
Both integer optima cost two. The raised
relaxation also costs two. The unraised
interpolated relaxation costs :math:`7/4`
at the all-half vector on the core. Truncating
counts at one preserves feasibility and cannot
raise the cost. On the unit cube its objective is :math:`1/2` plus
a linear price vector :math:`(1/2,1,1)`.
Dual edge weights :math:`1/4,1/4,3/4` attain
the linear minimum :math:`5/4`. Thus there is
no capped dual for the integer test in this
example.


.. prf:proposition:: Exact convex rounding for signed two-variable constraints
   :label: prop-finite-design-signed-convex-rounding

   In a finite integer-bounded box, impose integer
   inequalities :math:`s_{ei}x_i+s_{ej}x_j\ge d_e`
   on distinct endpoints, with
   :math:`s_{ei},s_{ej}\in\{-1,1\}`.
   Parallel rows may occur. Give each coordinate
   a continuous convex cost :math:`H_i` that is affine
   between consecutive integers.
   Every vertex of the feasible polytope is
   half-integral. A nonempty polytope admits a
   half-integral minimum of the separable cost.

   For any such minimizer :math:`z`, the integer
   problem is equivalent to rounding each
   coordinate to :math:`\lfloor z_i\rfloor` or
   :math:`\lceil z_i\rceil`. This is an exact
   weighted Boolean problem on two-literal
   clauses. If no rounding is feasible, the
   integer problem is infeasible.

.. prf:proof::

   Within a connected component of the tight
   rows, each equation expresses one endpoint
   as :math:`\pm x_i` plus an integer. Propagation
   on a spanning tree reduces the component
   to one starting coordinate. A tight
   coordinate bound fixes it to an integer.
   Otherwise a tight row outside the tree
   either imposes no root equation or forces
   twice the root coordinate to equal an
   integer. If every such coefficient is
   zero, the tree signs give a nonzero
   perturbation preserving all tight rows.
   Small steps in both directions then
   contradict extremality. This proves
   half-integrality. To choose a half-integral
   optimum, take a closed integer-coordinate
   cell containing an optimum, restrict to
   that cell, and minimize the affine
   objective at a vertex of the intersection.
   The new coordinate bounds are integers.

   Let :math:`y` be any integer feasible point.
   Clamp it to the rounding intervals of
   :math:`z` to obtain :math:`q`.
   For each row separately, reflect any
   endpoint having sign minus. Reflection
   commutes with clamping, since it swaps
   the lower and upper interval endpoints.
   In these signed coordinates the row is
   a lower bound on the sum of two counts.
   The clamping argument in
   :prf:ref:`prop-finite-design-mixed-cover-rounding`
   then gives feasibility of :math:`q` and
   shows that :math:`y-q` preserves the row
   to first order whenever it is tight
   at :math:`z`. At a tight coordinate bound,
   :math:`q_i=z_i` and :math:`y_i-q_i` points
   into the box. Thus :math:`r=y-q` is a
   feasible direction from :math:`z`.

   At each fractional coordinate, the slope
   on its rounding interval supports the
   convex cost at either endpoint. At an
   integral coordinate :math:`q_i=z_i`,
   compare the directional derivative with
   the secant from :math:`q_i` to :math:`y_i`.
   Exactly as in
   :prf:ref:`cor-finite-design-weighted-private-floor-dual-capacity`,
   the result is

   .. math::

      \sum_i (H_i(y_i)-H_i(q_i))
      \ge \sum_i H_i'(z_i;r_i)\ge0.

   Hence any integer solution can be clamped
   without increasing its cost.

   Give each fractional coordinate a Boolean
   variable :math:`b_i` that is true at its
   upper endpoint. In a given row the signed
   upper endpoint is the literal :math:`b_i`
   when :math:`s_{ei}=1` and :math:`\neg b_i`
   when :math:`s_{ei}=-1`. Only tight rows with
   two fractional endpoints impose a clause,
   requiring at least one signed upper
   endpoint. The objective is the sum of
   costs at the lower endpoints plus

   .. math::

      \sum_{i:\,z_i\notin\mathbb Z}
         \bigl(H_i(\lceil z_i\rceil)-H_i(\lfloor z_i\rfloor)\bigr)b_i.

   These Boolean weights may have either sign.

Satisfiability of the clauses tests integer
feasibility by the implication graph. To
represent the weighted optimization as a cut,
one may flip selected Boolean variables.
Writing :math:`\eta_i=-1` for a flip and
:math:`\eta_i=1` otherwise, every clause becomes
an implication if

.. math::

   \eta_i\eta_j=-s_{ei}s_{ej}

on each clause edge. This is equivalent to
consistency of signs around every cycle of
that multigraph. A hard directed arc encodes
each implication, and signed unary weights
use the terminal arcs in the threshold-cost
construction of
:prf:ref:`cor-finite-design-conditioned-bipartite-core`.

After substituting all globally forced values
in a satisfiable formula, this sign condition
is necessary as well as sufficient for
representing the exact feasible set by hard
cuts in some polarity, even with auxiliary
nodes. If a same-positive clause survives,
there are feasible assignments with a zero
at each respective endpoint. Their
coordinatewise meet violates the clause. A
same-negative clause gives a join violation
using ones. Source sides of cuts respecting all
hard arcs are closed under union and
intersection, and projection preserves that closure.
Implications give this closure directly.

At a fractional vertex, every connected
fractional tight component has an
inconsistent cycle. Indeed, the polarity
equations are exactly the equations for a
preserving perturbation of its tight rows.
No active integer bound can pin a fractional
coordinate. A nonvertex half-integral
optimum or elimination of forced variables
can still give a cut.

For example, on the unit box take

.. math::

   x-y\ge0,\qquad y+z\ge1,\qquad -x-z\ge-1.

The half-vector minimizes :math:`x+z`, which is
identically one on the feasible set. There
are two integer roundings, :math:`(0,0,1)`
and :math:`(1,1,0)`. Flipping the third
variable makes all three clauses implications,
despite the odd cycle in the support graph.

For a different example, take
:math:`x+y\ge1`, :math:`x-y\ge0`,
:math:`x+z\ge1`, and :math:`y+z\ge1`
in the unit box, minimizing :math:`2x+y+z`.
The half-vector is an optimal vertex.
Its first two clauses force the upward
rounding of :math:`x`. The remaining
clause :math:`b_y\lor b_z` becomes an
implication by flipping one endpoint. The
integer optimum costs three.


.. prf:corollary:: Blockwise cuts with local polarity deletion sets
   :label: cor-finite-design-signed-block-rounding

   Take the weighted two-literal clauses in
   :prf:ref:`prop-finite-design-signed-convex-rounding`.
   Form the simple support graph, retaining all
   signed clauses on each edge. In each block
   :math:`B` suppose a vertex set :math:`S_B`
   is given such that the clauses avoiding it
   admit consistent polarities on the rest of
   the block. A bridge counts as a block.

   Root each block-cut tree at a block. An exact
   optimizer uses at most :math:`2^{|S_B|}`
   cuts at a root block, and at most

   .. math::

      2^{|S_B|+\mathbf 1_{a\notin S_B}}

   at a nonroot block with parent articulation
   :math:`a`. It returns infeasibility if the
   clause system has no satisfying assignment.

.. prf:proof::

   Assign each non-articulation variable's cost
   to its unique block, and give an articulation
   its own cost at its node of the block-cut tree.
   A clause belongs to the block of its support
   edge, so parallel clauses stay together.
   A message from a block to its parent gives
   the optimal subtree cost conditional on each
   of the parent's two truth values. It excludes
   the parent's own cost. An articulation's
   message gives its own cost plus the child
   block messages at each of its truth values.
   These states refer to the original truth
   values, independent of block polarities.

   At a block, fix the parent value if present.
   Minimize over the block's clauses, with unary
   costs from its own variables and the messages
   at its child articulations. Each child
   subtree meets the block at its articulation
   alone. For fixed truth values, its optimal
   assignment can therefore be combined with
   those of the other subtrees. Conversely a
   feasible full assignment restricts to
   feasible subtree states. This proves the
   message rule and cost accounting by
   induction. Store a minimizing local
   assignment at each finite message state
   and trace the selected states back to
   recover a global optimizer.

   For the local minimization, enumerate the
   truth values of the deletion set, consistent
   with the parent if it belongs to the set.
   Substituting fixed values removes clauses,
   gives unit constraints, or rejects a branch.
   Also reject a branch if a fixed value has
   infinite unary cost. Sum the unary costs of
   all fixed values, counting each variable
   once and giving the parent zero unary cost.
   The remaining binary clauses admit the
   given polarities and can use hard arcs.
   Finite unary pairs give a terminal arc of
   capacity equal to their absolute difference
   and an additive constant equal to the lower
   cost. A unary pair with one infeasible state
   pins the other state by a hard arc and adds
   the finite cost as a constant. With both
   states infeasible discard the branch.

   Choose every hard capacity larger than
   the sum of the finite unary differences.
   A feasible cut costs at most that sum,
   while any cut violating a hard arc costs
   at least its capacity. This detects
   infeasibility and optimizes the remaining
   unary costs, including negative ones
   after their constants are extracted.
   To compare feasible branches in a message
   state, add the fixed unary costs and the
   remaining unary constants to each cut value.
   Testing polarities uses every surviving
   clause, including any opposing parallel
   constraints.

   A fixed parent outside the deletion set
   contributes a separate factor of two
   across its two states. If the parent is
   in the set, the deletion enumeration
   already accounts for those states. This
   yields the claimed counts. Isolated
   variables minimize their own costs
   directly, and disconnected components
   have additive objectives.

For example, make :math:`r` vertex-disjoint
triangles :math:`(a_i,b_i,c_i)`, and add
the bridges :math:`c_i a_{i+1}`. Give each
edge the positive clause requiring at
least one selected endpoint and each
vertex unit price. The integer minimum
is :math:`2r`, attained by selecting all
:math:`a_i,c_i`. These clauses are the
roundings of the half-vector, whose
relaxed price :math:`3r/2` is a lower
bound by summing the triangle rows.

Each positive triangle requires a deletion
for consistent polarities, so a global
deletion set has size at least :math:`r`.
Deleting all :math:`a_i` attains that size.
Rooting the block-cut tree at the first
triangle places the parent articulation
of every later triangle in its deletion
set. Each triangle and each bridge uses
at most two cuts, giving at most
:math:`4r-2` local cuts. Full enumeration
on a global minimum deletion set would
visit :math:`2^r` assignments.


.. prf:corollary:: Exact rounding on a tree of bags
   :label: cor-finite-design-signed-separator-rounding

   Take the weighted clauses of
   :prf:ref:`prop-finite-design-signed-convex-rounding`
   and a tree decomposition of their simple
   support graph. Each vertex occurs in a
   nonempty connected set of bags, and each
   edge occurs within a bag. Assign each
   unary cost and each clause to one bag
   containing all its variables. Parallel
   signed clauses retain their individual
   constraints. Suppose each bag :math:`B`
   is given a set :math:`S_B` such that
   its assigned clauses avoiding
   :math:`S_B` admit consistent polarities.

   Root the tree and let :math:`U_B`
   be the union of intersections of
   :math:`B` with its adjacent bags.
   An exact optimizer returns an assignment
   or infeasibility using at most
   :math:`2^{|S_B\cup U_B|}` local cuts
   at each bag, across all parent states.

.. prf:proof::

   Deleting an edge of the bag tree splits
   it into two parts. Their variable sets
   intersect exactly in the intersection
   of the incident bags by the connected
   occurrence of each vertex. Thus for a
   given bag assignment each child
   subtree can be optimized independently
   conditional on its intersection values.
   Send the parent the minimal subtree
   cost for each state on their intersection,
   with :math:`+\infty` for infeasibility.
   Add the costs assigned to the current
   bag and the chosen child table entries.
   This counts each original cost and
   constraint once even when the child
   intersections overlap.

   Enumerate values on :math:`S_B\cup U_B`
   once and group minima by parent state.
   Every child entry is fixed and
   contributes a constant if finite.
   Substitution can reject a branch
   or give unit constraints. Remaining
   binary clauses have consistent polarities.
   Solve by the hard and terminal arcs of
   :prf:ref:`cor-finite-design-signed-block-rounding`
   and add the fixed costs to each feasible
   cut value. The root has no parent state.
   Store a minimizing bag assignment at
   each finite entry and follow the chosen
   child states to recover an optimizer.


.. prf:proposition:: Binary separator costs in a signed rounding cut
   :label: prop-finite-design-signed-binary-separator-cuts

   In :prf:ref:`cor-finite-design-signed-separator-rounding`,
   suppose adjacent bags intersect in at
   most two vertices. Let :math:`A_B`
   be the intersection of :math:`B`
   with its parent, empty at the root.
   Start by assigning :math:`S_B\cup A_B`.

   Each remaining child table with two
   variables has a cut representation
   in the chosen polarities exactly when
   its costs satisfy

   .. math::

      f_{00}+f_{11}\le f_{01}+f_{10},

   where an infeasible state costs
   :math:`+\infty`. Joint polarities for
   the child tables and surviving binary
   clauses can be tested by parity propagation.
   A branch with joint polarities uses at
   most one cut. A branch without them can
   be refined by fixing the remaining
   variables of :math:`U_B`. The bound
   :math:`2^{|S_B\cup U_B|}` still holds,
   and improves to :math:`2^{|S_B\cup A_B|}`
   if every initial branch admits joint
   polarities or is rejected without a cut.

.. prf:proof::

   For polarized bits :math:`p,q`,
   value one means the source side. With
   four finite entries put
   :math:`\delta=f_{01}+f_{10}-f_{00}-f_{11}`.
   Then

   .. math::

      f(p,q)=f_{00}+(f_{10}-f_{00})p
            +(f_{11}-f_{10})q
            +\delta\,\mathbf 1_{p=0,\ q=1}.

   The last term is an arc from :math:`q`
   to :math:`p` with capacity
   :math:`\delta\ge0`. An empty finite
   support rejects the branch, equivalent
   to a hard arc from source to sink. For a
   nonempty proper support the inequality
   amounts to closure under coordinatewise
   meet and join. The only incomparable
   states are :math:`01` and :math:`10`,
   and admitting both requires the two
   diagonal states. If a coordinate is
   fixed, pin it by a hard arc, pinning
   both for a singleton support. If both
   coordinates vary, the proper closed
   supports are :math:`\{00,11\}`,
   :math:`\{00,01,11\}`, and
   :math:`\{00,10,11\}`. These are
   represented by hard implications.
   An affine function matches the finite
   values on each proper support because
   any three distinct vertices of the
   Boolean square are affinely independent.

   For necessity, a directed cut capacity
   satisfies the submodular inequality
   on source sides under intersection and
   union. This holds arc by arc, also
   for hard arcs interpreted as infinite
   capacities, and is unaffected by any
   additive constant. If the two crossed
   states have finite costs, take minimum
   cuts realizing them. Intersecting and
   uniting these source sides gives cuts
   for the diagonal states, so the
   inequality holds even when the network
   minimizes over auxiliary nodes. If a
   crossed state has infinite cost, the
   inequality already holds in the
   extended reals.

   Simultaneously flipping both bits
   exchanges the entries within each
   diagonal. At least one parity of the
   flips satisfies the inequality, since
   flipping one bit exchanges its sides.
   Thus the table either imposes no
   restriction or fixes the XOR of the two
   flips. The surviving binary clauses
   impose their edge parities as in
   :prf:ref:`prop-finite-design-signed-convex-rounding`.
   Propagate all requirements together.
   Alternatively, on one pair replace all
   binary child tables and assigned clauses
   there by their pointwise sum, giving
   each clause cost zero when satisfied
   and infinity otherwise. Test the new
   table in place of the individual
   parity requirements for those terms.

   Substitution can leave a child table
   with zero or one variable. Add each
   finite fixed cost as a constant.
   Combine affine terms and other unary
   costs at each variable. A finite unary
   pair gives its smaller cost as a
   constant and a terminal arc for the
   difference, including when the costs
   are negative. A sole finite state
   contributes its cost as a constant
   and a hard terminal pin. Reject a
   table with no remaining feasible
   state. Choose every hard capacity
   strictly greater than the sum of all
   finite arc capacities, including the
   soft binary arcs. A feasible cut
   costs at most this sum and crossing
   any hard arc exceeds it. Compare the
   capacity with this bound before adding
   the signed constants to a feasible
   cut value.

   Inconsistent parities require refinement.
   Write :math:`T=S_B\cup A_B`. Each
   assignment on :math:`T` uses at most
   one cut if compressed or at most
   :math:`2^{|U_B\setminus T|}` cuts
   if refined. In a refined branch every
   child entry is fixed, so the supplied
   deletion set suffices for the remaining
   assigned clauses. The refinements
   partition assignments on :math:`S_B\cup U_B`
   by their restriction to :math:`T`,
   giving both bounds.

For a support graph with no articulation,
take the positive crown on shores
:math:`\{a_i\}` and :math:`\{b_i\}` of
size :math:`m\ge3`, with all cross
edges except :math:`a_ib_i` and unit
prices at the crown vertices. At each
pair attach a positive triangle on
:math:`y_i,z_i,w_i` with prices
:math:`2,2,1`, adding the edges
:math:`a_i y_i` and :math:`b_i z_i`.
Each edge requires at least one selected
endpoint.

The crown matchings with cyclic shifts
one and two form a spanning cycle.
Deleting any central vertex leaves the
center connected and every private
triangle attached at least once.
Deleting :math:`y_i` or :math:`z_i`
leaves the other price-two vertex
and :math:`w_i` joined to the center.
Deleting :math:`w_i` leaves the edge
:math:`y_i z_i` with both attachments.
Thus there is no articulation. A global
polarity deletion set must meet all
:math:`m` private triangles, and deleting
all :math:`w_i` suffices. The remaining
private paths join opposite central
shores and have length three.

Use one central bag and one leaf bag
per triangle with intersection
:math:`\{a_i,b_i\}`. In each leaf
delete :math:`w_i` for polarity.
Its costs on pair states
:math:`00,01,10,11` are
:math:`4,3,3,3`. State :math:`00`
forces both price-two vertices,
whereas every other state permits
one price-two vertex and :math:`w_i`.
The costly state is feasible at the
center by selecting all its other
vertices. Flipping one shore makes
every table submodular and the
central clauses implications. There
is one central cut and at most eight
per leaf. A full interface enumeration
has :math:`2^{2m}` states, of which
:math:`2^{m+1}+m-1` already satisfy
the central clauses. The omitted
vertices either lie in one shore
or form one pair :math:`a_i,b_i`.
Each fixed feasible state can be
evaluated without a cut.

The integer optimum is :math:`4m`.
A shifted perfect matching gives
the central lower bound :math:`m`,
and each triangle contributes at
least three. Choosing the entire
:math:`a_i` shore and all
:math:`z_i,w_i` attains this
price. In the real unit box with
edge sums at least one, the half-vector
is optimal and costs :math:`7m/2`.
Assign multiplier one to the central
matching and multipliers
:math:`3/2,1/2,1/2` to the triangle
edges :math:`y_i z_i,y_i w_i,z_i w_i`,
respectively. Their sums at each
vertex are its price, and all
positive-multiplier rows are tight
at the half-vector. These are thus
actual signed convex rounding clauses.



.. prf:proposition:: Ternary cut costs with infeasible states
   :label: prop-finite-design-signed-ternary-cut-costs

   Let :math:`f` be a cost table on at most
   three Boolean variables, with costs in
   :math:`\mathbb R\cup\{+\infty\}`.
   An empty finite support is infeasible.
   For any chosen polarities on the variables,
   a directed cut represents the table if and
   only if it is submodular in those polarities.
   Here submodularity means

   .. math::

      f(x\wedge y)+f(x\vee y)\le f(x)+f(y)

   for all pairs of polarized states.
   In that case at most one auxiliary
   cut vertex is needed. The existence of
   suitable polarities can be checked by
   pairwise XOR requirements and tests on
   the table of at most eight entries.

.. prf:proof::

   Necessity follows from submodularity
   of directed capacities and minimization
   over auxiliary vertices, as in
   :prf:ref:`prop-finite-design-signed-binary-separator-cuts`.
   For finite third-order energies the
   characterization is the finite case of
   Theorem 5.3 of :cite:t:`kolmogorov2004graphcuts`.
   We give the one-vertex construction and
   handle infeasible states separately.

   For a finite table, write its multilinear
   polynomial in the polarized bits
   :math:`p,q,r`. Let :math:`b_{ij}`
   denote a pair coefficient and :math:`d`
   the cubic coefficient. The two second
   differences for pair :math:`i,j`, in
   the slices of the third bit, are
   :math:`b_{ij}` and :math:`b_{ij}+d`.
   Submodularity is equivalent to both
   being nonpositive for each pair.
   Indeed the pair inequalities make
   every one-bit marginal nonincreasing
   as the other bits are increased, and
   summing these marginals gives the
   inequality for any two states.
   Complementing the third bit permutes
   the slices. Complementing exactly
   one pair endpoint negates both
   differences, and complementing both
   leaves them unchanged. A nonzero
   difference thus fixes the XOR of
   the flips on the pair. Nonzero
   differences of opposite signs on
   the same pair preclude a common
   polarity, and zero differences add
   no requirement.

   For :math:`d\le0`, put :math:`w=-d`
   and replace the cubic term by

   .. math::

      d p q r = \min_{t\in\{0,1\}} w t(2-p-q-r).

   For :math:`d>0` use

   .. math::

      d p q r
      =d(pq+pr+qr)
       +\min_{t\in\{0,1\}} d t(1-p-q-r).

   Both identities follow by the number
   of ones in :math:`p,q,r`. The remaining
   original pair coefficients are
   :math:`b_{ij}` in the first case and
   :math:`b_{ij}+d` in the second. They
   are nonpositive, as are all pair
   coefficients involving :math:`t`.
   A term :math:`-h u v` with :math:`h\ge0`
   is an arc from :math:`u` to :math:`v`
   of capacity :math:`h` and a unary
   term :math:`-hu`. The binary construction
   handles the unary terms and constants.
   With fewer than three bits, use that
   construction directly.

   Now let :math:`D` be the nonempty
   finite support. Remove coordinates
   fixed throughout :math:`D` and keep
   their fixed values as hard terminal
   pins. In the remaining coordinates
   choose :math:`L>\max_D f-\min_D f`
   and define the finite table

   .. math::

      F(x)=\min_{y\in D}
        \bigl(f(y)+L\,d_H(x,y)\bigr),

   where :math:`d_H` is Hamming distance.
   This agrees with :math:`f` on
   :math:`D` and commutes with coordinate
   flips. If the extended table :math:`f`
   is submodular, its finite support is
   closed under meet and join, and so
   is its restriction to the unfixed
   coordinates. The joint extended cost
   :math:`f(y)+L\,d_H(x,y)` is submodular
   in the same polarities on both
   copies of the bits, since Hamming
   distance is a sum of submodular
   pair terms. Minimizing over :math:`y`
   preserves submodularity. Conversely,
   if :math:`F` is submodular and
   :math:`D` is closed under meet and
   join in those polarities, the sum
   of :math:`F` and the indicator of
   :math:`D`, zero on :math:`D` and
   infinity elsewhere, is the desired
   submodular extended table.

   To represent that indicator and test
   its polarities, first check that the
   pair projections describe :math:`D`
   after the fixed bits have been removed.
   This is automatic in dimension at
   most two, where one uses the full
   remaining support. In dimension three,
   if a missing state appears in all
   three pair projections, take one
   witness state for each pair. Their
   coordinatewise majority is the missing
   state. Meet and join closure implies
   majority closure, which is invariant
   under all coordinate flips, so that
   case rules out a cut representation.
   Otherwise enforce :math:`D` by the
   clauses excluding its forbidden pair
   values. Every remaining coordinate
   takes both values somewhere in
   :math:`D`. A same-positive clause
   after polarization rules out the
   meet of two support states with their
   respective zero bits, and a
   same-negative clause rules out the
   join of two states with their
   respective one bits. Thus the
   required polarities are exactly
   those making every such clause
   a hard implication. Combining their
   XOR requirements with the finite
   slice tests for :math:`F` gives the
   claimed test. When it succeeds,
   the hard implications and pins use
   no extra vertices, and the finite
   construction uses at most one.

Checking the pair slices directly on
the extended table can miss a
submodularity violation. For example,
take zero cost on :math:`100` and
:math:`011` and infinity elsewhere.
Every pair slice has at most one
finite entry, but the two finite
states have an infeasible meet and
join in those coordinates. Flipping
the first bit gives the support
:math:`\{000,111\}`, which is
representable by hard equalities.


.. prf:corollary:: Cuts for three-vertex separators
   :label: cor-finite-design-signed-ternary-separator-cuts

   In :prf:ref:`cor-finite-design-signed-separator-rounding`,
   suppose adjacent bags intersect in at
   most three vertices. With :math:`A_B`
   the intersection with the parent
   (empty at the root), start by assigning
   :math:`S_B\cup A_B`. Each initial
   branch whose remaining child tables
   and assigned clauses have joint
   polarities takes at most one cut.
   Each ternary table contributes at
   most one auxiliary vertex. The bound
   of :math:`2^{|S_B\cup A_B|}` cuts
   holds across all parent states if
   every initial branch has such
   polarities or is rejected without a
   cut. Otherwise refinement still
   guarantees :math:`2^{|S_B\cup U_B|}`.

.. prf:proof::

   Substitute the fixed values and test
   the remaining child terms individually
   using
   :prf:ref:`prop-finite-design-signed-ternary-cut-costs`.
   Combine their polarity constraints
   and those of the remaining binary
   clauses by XOR propagation. Termwise
   representability suffices because
   distinct child terms have separate
   auxiliary vertices and the sum shares
   only the bag bits. An empty support
   rejects a branch. In a represented
   branch, use the hard capacity test
   of :prf:ref:`prop-finite-design-signed-binary-separator-cuts`
   with the sum of all finite capacities,
   including the auxiliary arcs,
   keeping additive constants separate.
   A failed joint polarity test calls for
   assigning the still-unfixed vertices
   of :math:`U_B`. As in the binary
   separator proof, such refinements
   cover only the completions of that
   initial assignment. Once refined,
   each child table is fixed. The
   original deletion set suffices
   for the remaining assigned clauses.

For a three-vertex separator example,
use a positive :math:`K_{3r,3r}`,
:math:`r\ge1`, and partition one
shore into :math:`r` disjoint port
triples. For each triple attach a
private positive triangle and join
each of its vertices to all three
ports. All prices are one. Deleting
any two vertices leaves the center
connected and leaves a surviving port
and private vertex at every attachment,
so the graph is 3-connected.
A global polarity deletion set needs
at least two deletions per six-vertex
piece consisting of a port triple
and its private triangle. With
fewer deletions the piece retains
either the private triangle or two
adjacent private vertices and a
common port. Deleting two private
vertices from each piece suffices
by extending the central bipartition.

The central bag and the leaf bags
meet at the port triples. Each leaf
can delete two private vertices for
polarity. Its message on the original
port bits is :math:`3-pqr`. Any zero
port forces all three private vertices
selected, while three one ports permit
a price-two triangle cover. The cubic
coefficient is nonzero. The ports
are on one shore, so their common
central polarity makes every message
submodular. The root uses one cut
with one auxiliary per child, and each
child uses at most :math:`2^5` cuts
over its eight parent states. All
:math:`2^{3r}` full assignments of the
root interface satisfy its clauses
after selecting the opposite shore.

The integer optimum is :math:`5r`
by the central matching lower bound
:math:`3r` and two private selections
per triangle, attained by selecting
the port shore and two vertices per
triangle. In the real unit box with
edge sums at least one, the half-vector
costs :math:`9r/2` and is optimal.
Use row multipliers one on a central
perfect matching and one-half on each
private triangle edge. They sum to
one at every vertex, and the
half-vector is tight on every row.
Thus the messages arise from actual
signed convex rounding clauses.



.. prf:proposition:: A finite extension of a cut cost
   :label: prop-finite-design-signed-hamming-cut-extension

   Fix the polarities of a Boolean cost
   table :math:`f` on any number of bits,
   with nonempty finite support :math:`D`.
   For :math:`L>\max_D f-\min_D f` define

   .. math::

      F_L(x)=\min_{y\in D}\bigl(f(y)+L\,d_H(x,y)\bigr),

   where :math:`d_H` is Hamming distance.
   The table :math:`f` has a directed cut
   representation if and only if
   :math:`D` is closed under meet and
   join and :math:`F_L` has a directed
   cut representation. This holds for
   one such :math:`L` exactly when it
   holds for all of them.

.. prf:proof::

   Use the cut convention of
   :cite:t:`iwamasa2018network`, Section 2.2,
   with one visible vertex per bit,
   auxiliary vertices minimized over,
   and an additive constant. If :math:`f`
   is represented, intersecting and
   uniting finite realizing source sides
   shows that :math:`D` is closed under
   meet and join. Retain the network
   of :math:`f` on the old bits
   :math:`y` and add the new visible
   bits :math:`x`. Two opposite arcs
   of capacity :math:`L` between
   :math:`x_i` and :math:`y_i` charge
   :math:`L|x_i-y_i|`. Minimizing over
   the old bits and auxiliaries gives
   :math:`F_L`. Every fixed :math:`x`
   has a finite realizing cut. Thus
   hard arcs of the old network can
   use finite capacities larger than
   the sum of all finite capacities of
   the augmented network. This
   construction adds one auxiliary
   per old visible vertex.

   Conversely, :math:`F_L=f` on
   :math:`D` by the choice of
   :math:`L`. It remains to enforce
   membership in :math:`D` using hard
   arcs and no auxiliaries. Regard its
   states as sets of one bits and let
   :math:`B=\bigcap_{Y\in D}Y`. Pin
   every coordinate that is fixed on
   the support. For each free coordinate
   :math:`i` let

   .. math::

      K_i=\bigcap_{\substack{Y\in D\\i\in Y}}Y,

   and impose :math:`i\to j` for
   every :math:`j\in K_i` other than
   :math:`i`. These constraints hold
   on :math:`D`. Conversely a state
   :math:`X` satisfying them obeys

   .. math::

      X=B\cup\bigcup_{i\in X\setminus B}K_i.

   The pins and implications put the
   right side in :math:`X`, and each
   :math:`i\in X\setminus B` belongs
   to its own :math:`K_i`. By meet
   closure :math:`B` and every
   :math:`K_i` belong to :math:`D`,
   so join closure gives :math:`X\in D`.
   Adding these arcs to the finite
   representation yields :math:`f`.

An explicitly tabulated finite extension
can still have exponentially many entries.
The proposition reduces representability
to a finite table and a support condition.
Finite submodularity alone can fail to
give a cut representation already at
arity four, as shown by
:cite:t:`zivny2009expressive`.


.. prf:corollary:: Repeated and complementary separator coordinates
   :label: cor-finite-design-signed-adhesion-compression

   Take a nonempty finite support of a
   child cost table in
   :prf:ref:`cor-finite-design-signed-separator-rounding`.
   Use the original bits :math:`b_i`.
   Record the value :math:`k_i` of
   each fixed coordinate. On the
   others, group columns that are
   identical or complementary throughout
   the finite support. This is an
   equivalence relation. For a class
   representative :math:`g` record
   the offset :math:`d_i` of each
   member by :math:`b_i=b_g\oplus d_i`.
   The quotient table on representatives
   has the costs of their unique
   expansions, with infinite cost for
   expansions outside the support.

   For prescribed flips :math:`e_i`,
   the original table is cut-representable
   exactly when :math:`e_i\oplus e_g=d_i`
   in each class and the quotient table
   is cut-representable in the chosen
   representative polarities. The auxiliary
   vertex bound is the same in both
   representations. In particular,
   with at most three classes the
   quotient and polarity tests of
   :prf:ref:`prop-finite-design-signed-ternary-cut-costs`
   apply even to a longer separator.

.. prf:proof::

   The polarized bits are
   :math:`p_i=b_i\oplus e_i`. If
   the required equation fails,
   :math:`p_i,p_g` are complementary on
   the support. Both states :math:`01`
   and :math:`10` occur on that pair
   and their meet cannot be in the
   support, contrary to cut representability.
   When the equation holds, the
   polarized bits within the class
   are equal. Identify their visible
   vertices in any network for the
   original table and merge fixed
   vertices with the terminals
   prescribed by :math:`k_i\oplus e_i`.
   Drop self arcs and retain any
   source-to-sink capacity as a
   constant. Cuts of the resulting
   network evaluate the quotient
   table. Conversely, add hard
   equalities from each representative
   to its class members and pins for
   the fixed bits. Finite states
   expand uniquely in their original
   coordinates. Both operations
   preserve the number of auxiliaries.

   For unknown polarities include the
   class equations together with the
   quotient and other bag requirements
   in parity propagation. A fixed
   bit supplies a pin in its chosen
   polarity. To trace back, read
   each representative in its original
   orientation, restore every class
   member by :math:`b_i=b_g\oplus d_i`
   and every fixed value by
   :math:`b_i=k_i`, and pass those
   original states to the children.
   When bags share a vertex, they
   receive the same reconstructed
   state. If joint polarities fail,
   retain the full-interface refinement.

If the certificate for a grouping is
available before tabulation, a separator
of size :math:`a` with :math:`k`
free classes needs at most
:math:`2^k` conditioned child optimizations
to form the quotient table in place of
:math:`2^a` original states. This counts
entries and conditioned optimizations.
The cost of an individual optimization
still depends on the child subtree.
When starting with a full materialized
table, grouping saves subsequent
representation work.

For example, when feasibility in the
child subtree is given by a 2-CNF
formula with finite unary costs, the
classes can be found before any cost
entries are built. Test satisfiability
first, then test each coordinate value
by adjoining a unit clause to the
subtree formula. For a pair, adjoin
the two unit clauses specifying a
pair state and test satisfiability.
A common or complementary bit is
certified by the two corresponding
forbidden states. This uses
:math:`O(a^2)` Boolean satisfiability
queries on formulas still in 2-CNF,
to which the standard graph algorithm
applies :cite:p:`aspvall1979linear`.
When the original clauses already
certify the groups, these queries
are unnecessary.

For a long separator example, take
the construction after
:prf:ref:`cor-finite-design-signed-ternary-separator-cuts`
and replace each port by :math:`h\ge2`
copies with price :math:`1/h` each.
Use the same incident right vertices
and private triangle vertices for
each copy, and give each child the
equalities tying its ports' copies
to their respective representatives.
In the original box coordinates
complement some but not all copies
per port, using :math:`x` or
:math:`1-x` as the normalized coordinate
in all costs and constraints.
These substitutions give signed rows
and affine unary costs, including
their constants.

A child now has :math:`3h` interface
vertices. Its equality clauses certify
three free classes before tabulation.
All eight representative states
are feasible because selecting all
three private vertices always works,
and the quotient cost is
:math:`3-pqr` as before. Across the
eight states, two private deletions
give at most 32 child cuts.
Normalize the original flips on
the ports and flip the right shore.
The root uses one cut for the
central implications and all quotient
terms, with each class contracted
to one representative.

The integer optimum remains
:math:`5r` and the relaxed cost at
the half-vector is still optimal at
:math:`9r/2`. To see the central
lower bound :math:`3r`, take the
old central matching in which each
port was matched to a distinct right
vertex. Give the edges from its
:math:`h` copies to that right
vertex multiplier :math:`1/h` each.
These sums are the normalized prices
of the port copies and right vertices.
The private triangle bounds and the
old optimal assignments extend by
giving every copy its port's value
in normalized coordinates.



.. prf:proposition:: A single cut-representability test for unknown polarities
   :label: prop-finite-design-signed-single-polarity

   Let :math:`f` be an explicit Boolean cost
   table with real costs and a nonempty
   finite support. Pin all coordinates
   constant on its support, and write
   :math:`D` for the support on the
   :math:`n` remaining coordinates. Form
   its finite Hamming extension :math:`F`
   as in
   :prf:ref:`prop-finite-design-signed-hamming-cut-extension`.
   The existence of a polarity making
   :math:`f` cut-representable can be
   decided by tests on these two tables,
   pairwise XOR propagation, and at most
   one test of finite cut representability.

   First check that the pair projections,
   together with any unary projections,
   describe :math:`D` exactly. For each
   forbidden pair of values :math:`(a,b)`
   require :math:`e_i\oplus e_j=1\oplus a\oplus b`
   for the flips of its coordinates.
   For each pair of coordinates of
   :math:`F`, compare its second
   differences in all slices of the
   other bits. Opposite nonzero signs
   in the same pair rule out a solution.
   A positive sign requires an XOR of
   one, a negative sign an XOR of zero,
   and zeros give no requirement.
   If the support test passes and the
   XOR equations are consistent, use
   any solution to polarize :math:`F`
   for the finite test.

.. prf:proof::

   The support of a represented table
   is closed under coordinatewise meet
   and join, hence also under majority.
   Majority commutes with independent
   bit complements, so the original
   support must be majority-closed.
   To show that this implies the
   projection test at arbitrary arity,
   consider a proposed state matching
   all unary and pair projections.
   By induction it can be matched on
   any subset of :math:`k` coordinates.
   For :math:`k\ge3`, drop one of three
   distinct coordinates of that subset
   in turn. The three witnesses on
   the resulting subsets exist by the
   induction hypothesis. Their majority
   agrees on the whole subset because
   each coordinate agrees in at least
   two witnesses. Taking all coordinates
   gives the proposed state itself.
   The cases of zero or one unfixed
   coordinate have their support
   directly specified.

   When the projections describe the
   support, use the clauses forbidding
   the missing pair values. Every
   remaining coordinate takes both
   values somewhere on the support.
   A same-positive clause under the
   proposed polarity would exclude
   the meet of two support states
   with the respective zero bits. A
   same-negative clause would exclude
   a join. Thus all clauses must
   forbid opposite polarized bits,
   which is precisely the stated
   XOR condition. Conversely these
   clauses are hard implications
   and preserve meet and join.

   The finite extension commutes with
   flips because Hamming distance
   does. Complementing a bit outside
   a tested pair permutes its slices.
   Complementing exactly one of the
   pair negates every second
   difference. Second differences
   are all nonpositive exactly for
   a finite submodular table, as in
   :prf:ref:`prop-finite-design-signed-ternary-cut-costs`.
   The combined XOR equations therefore
   describe exactly the polarities
   that make the support closed and
   the finite extension submodular.
   By
   :prf:ref:`prop-finite-design-signed-hamming-cut-extension`,
   cut representability additionally
   requires that the polarized finite
   extension be cut-representable.

   To see that the choice of XOR
   solution cannot change this last
   result, form the graph of all
   the imposed pair equations, with
   isolated coordinates included.
   Any two solutions differ by a
   common complement on some of its
   connected components. Across
   distinct components all second
   differences vanish, since a nonzero
   one would impose an edge. Thus
   each one-coordinate marginal
   depends only on its own component.
   In chosen polarized coordinates,
   write :math:`x_C0_{-C}` for the
   state equal to :math:`x` on
   component :math:`C` and zero off
   it. Telescoping the marginals gives

   .. math::

      F(x)=F(0)+\sum_C\bigl(F(x_C0_{-C})-F(0)\bigr).

   A sum on disjoint variable sets
   has a cut representation if and
   only if each summand does. In
   one direction fix the other
   visible bits to zero and remove
   the constant. In the other,
   combine the component networks
   with shared terminals and
   disjoint auxiliaries. Simultaneously
   complementing a component's visible
   bits also preserves its cut
   representability. Swap source and
   sink and reverse every arc. The
   complement of each old source
   side realizes the new polarized
   bits with the same capacity,
   including the associated exchange
   of auxiliary states. This proves
   invariance of the finite test
   under the choice of solution.

For explicit tables, one can form the
Hamming extension in :math:`O(n2^n)`
minimum and addition operations.
Start with :math:`f` and visit each
coordinate once. For each pair of
entries differing there, replace
each by the minimum of its old
value and its partner's old value
plus the Hamming penalty. After each
coordinate the minimizing state can
differ only in coordinates visited
so far. The support and slice tests
take :math:`O(n^2 2^n)` comparisons
and arithmetic operations. These
bounds start after fixed coordinates
have been found and pinned. If the
original table has :math:`m` bits,
one initial pass uses at most
:math:`O(m2^m)` operations to locate
the finite entries and detect fixed
coordinates. The finite representability
test can be much larger.

For example, impose :math:`x_1=x_2`
as the support constraint on four
bits, and give every finite state
cost :math:`-x_3x_4`. The finite
extension is
:math:`L|x_1-x_2|-x_3x_4` for
:math:`L>1`. Admissible flips are
constant on the two pairs
:math:`\{1,2\}` and :math:`\{3,4\}`.
The four choices therefore lead to
a common representability answer.


.. prf:corollary:: A finite linear test using monotone cut patterns
   :label: cor-finite-design-signed-monotone-cut-test

   A finite rational table on :math:`n`
   Boolean bits can be tested for cut
   representability by a finite linear
   program. The network can be chosen
   from a directed graph with one
   vertex per monotone Boolean function
   on the visible bits. This uses the
   monotone auxiliary patterns and
   Dedekind bound of
   :cite:t:`ramalingam2017monotonic`,
   Sections 3.1 and 4. A formulation
   using designated cuts and flow
   witnesses follows.

.. prf:proof::

   In any representation of a finite
   table, a fixed visible state has
   some finite realizing cut. Replace
   any hard arc by a capacity exceeding
   the sum of all finite capacities.
   For visible state :math:`x`, let
   :math:`S_x` be the inclusion-minimal
   minimum source side among cuts
   fixing those visible states. Such
   a side exists and is unique
   because the minimum sides for a
   fixed state are closed under
   intersection. For known capacities,
   merge the visible vertices into
   their assigned terminals before
   computing a maximum flow. Then
   :math:`S_x`, with pinned vertices
   restored, is the set reachable from
   the source in the residual network.
   This reachable
   side is minimum and every minimum
   side contains it, since no residual
   arc leaves a minimum side.
   If :math:`x\le y`
   coordinatewise, then
   :math:`S_x\cap S_y` is admissible
   for :math:`x` and
   :math:`S_x\cup S_y` for :math:`y`.
   The cut inequality and the
   minimum values force both to
   minimize their respective
   capacities. Minimality gives
   :math:`S_x\subseteq S_y`.

   Each vertex's membership in
   :math:`S_x` is therefore a
   monotone Boolean pattern as a
   function of :math:`x`. Contract
   vertices with identical patterns,
   including those matching a visible
   vertex or terminal. Every
   chosen minimum side survives and
   the admissible cuts only decrease
   in number, preserving the minimum
   values. The source and sink have
   the constant one and zero patterns.
   The visible bits have the
   coordinate projection patterns.

   In the directed graph of all
   monotone patterns, take a
   nonnegative variable for each arc
   capacity and one unrestricted
   additive constant :math:`K`.
   For each :math:`x` choose the
   source side consisting of
   patterns evaluating to one on
   :math:`x`. Require its capacity
   to be :math:`F(x)-K`. To certify
   optimality for that state, merge
   its fixed visible vertices with
   their respective terminals and
   require an independent feasible
   flow of value :math:`F(x)-K`.
   Flow conservation, capacity bounds,
   and the prescribed value are
   linear constraints. Equality of
   the certified flow and cut values
   proves the represented cost.
   Conversely the contraction gives
   the designated optimal sides
   and maximum flows of the required
   values if the table is representable.
   Unused patterns can have zero
   capacities. The linear program is
   finite but the number of pattern
   vertices is the Dedekind number
   on :math:`n` bits.



.. prf:corollary:: Exact recognition on four effective separator bits
   :label: cor-finite-design-signed-four-separator-cuts

   Apply
   :prf:ref:`prop-finite-design-signed-single-polarity`
   to a nonempty separator cost table
   after fixing any pinned bits and
   compressing certified equality classes
   as in
   :prf:ref:`cor-finite-design-signed-adhesion-compression`.
   Suppose four free bits remain. For a
   consistent polarity, let :math:`F` be
   the polarized finite Hamming extension
   and write

   .. math::

      F(x)=\sum_{A\subseteq\{1,2,3,4\}}
        a_A\prod_{i\in A}x_i,

   with :math:`a_A` its Boolean
   Möbius coefficients. The table
   is cut-representable in some polarity
   exactly when the earlier support
   and polarity tests succeed and
   the six inequalities

   .. math::

      a_{ij}+a_{k\ell}+a_{ijk}+a_{ij\ell}\le0

   hold for the ordered complementary
   pairs :math:`(\{i,j\},\{k,\ell\})`.

.. prf:proof::

   Each coefficient is
   :math:`a_A=\sum_{B\subseteq A}(-1)^{|A\setminus B|}F(1_B)`,
   where :math:`1_B` is the indicator
   state of :math:`B`. For fixed pair
   :math:`\{i,j\}` the four second
   differences are

   .. math::

      a_{ij},\quad
      a_{ij}+a_{ijk},\quad
      a_{ij}+a_{ij\ell},\quad
      a_{ij}+a_{ijk}+a_{ij\ell}+a_{1234}.

   All are nonpositive by the finite
   polarity test. The extra inequalities
   are condition Sep in Theorem 22 of
   :cite:t:`zivny2009expressive`.
   That theorem characterizes which
   finite submodular four-bit tables are
   expressible by binary submodular
   costs after auxiliary minimization.
   Each binary submodular cost gives a
   directed arc, unary costs, and a
   constant, as in
   :prf:ref:`prop-finite-design-signed-binary-separator-cuts`.
   Hence Sep is exactly the remaining
   condition for cut representability
   of :math:`F`. By the single-polarity
   result, its answer is independent
   of the chosen consistent polarity.
   Add the hard support indicator of
   :prf:ref:`prop-finite-design-signed-hamming-cut-extension`
   to recover the extended table.

   At a bag one may therefore test
   the child tables term by term
   for simultaneous representation
   in jointly consistent polarities.
   A term that fails recognition calls
   for the full-interface refinement
   of
   :prf:ref:`cor-finite-design-signed-separator-rounding`
   if using this termwise method.


.. prf:corollary:: Two auxiliary vertices for admitted four-bit costs
   :label: cor-finite-design-signed-four-two-auxiliaries

   An admitted four-bit table from
   :prf:ref:`cor-finite-design-signed-four-separator-cuts`
   can be represented using at most two
   auxiliary cut vertices.

.. prf:proof::

   For the polarized finite table use
   Theorem 2 and Figure 4 of the journal
   version of :cite:t:`ramalingam2017monotonic`.
   The first auxiliary pattern takes
   value one on visible states with
   at least three one bits. The second
   takes value one on states with at
   least two one bits, with one of
   19 choices of exceptions among the
   two-element states: none, one
   two-element state, or two such
   states sharing one element.
   The two auxiliaries may interact.

   For a candidate pair of patterns,
   write a quadratic cost on six bits
   with an unrestricted constant and
   unary coefficients and all pair
   coefficients nonpositive. Require
   its value at each prescribed
   auxiliary pair to equal the
   finite table entry, and its values
   at the other three auxiliary pairs
   to be at least that entry.
   These are linear constraints on
   22 coefficients. The cited theorem
   ensures some pattern pair succeeds.
   The equalities and inequalities
   certify that minimizing over the
   two auxiliary bits gives the
   finite table. Interpret the
   quadratic as a directed cut and
   add the hard support arcs and
   pins for the original table,
   which introduce no additional
   auxiliary vertices.


For a signed rounding obstruction,
use the paper's function
:math:`\theta_{1100}`, equal to
:math:`-1` at :math:`0000` and
:math:`1111`, :math:`1` at
:math:`1100`, and zero elsewhere.
Its coefficients
:math:`a_{12}=0`, :math:`a_{34}=-1`,
and :math:`a_{134}=a_{234}=1`
give a positive Sep left side
for :math:`\{i,j\}=\{3,4\}`.
It is submodular, as in Definition 17
and Corollary 19 of
:cite:t:`zivny2009expressive`.
Every pair has a strictly negative
slice: at zero values of the other
bits its difference is :math:`-1`
except for pair :math:`\{1,2\}`,
which has difference :math:`-1`
when both other bits are one.
Hence the only submodular polarities
are the unflipped and globally
complemented ones. A global complement
preserves representability, so no
polarity represents the table.

This table is the conditional child
cost of a signed convex rounding
instance. Give four ports two private
reward bits :math:`u,v` and four
mismatch reward bits :math:`y_i`.
The implications from :math:`u`
require all ports zero, and those
from :math:`v` require all ports
one. Write :math:`\ell_i(x_i)`
for the mismatch literal with
respect to :math:`1100`:
:math:`1-x_i` for the first two
ports and :math:`x_i` for the
last two. Impose :math:`y_i\to\ell_i`
and pairwise at-most-one clauses
among the :math:`y_i`. The child
cost is :math:`1-u-v-\sum_i y_i`.
Conditioned on ports, the endpoint
reward is one at either endpoint,
and the mismatch reward is one
away from :math:`1100`. This gives
exactly :math:`\theta_{1100}`.

Use the real unit box and signed
rows of the form literal minus
reward bit at least zero for the
implications, with :math:`y_i+y_j\le1`.
Give the parent the affine cost
:math:`\sum_i\ell_i`. Weight each
endpoint implication row by
:math:`1/4` and each mismatch
implication row by one. Their sum
is the complete cost
:math:`1+\sum_i\ell_i-u-v-\sum_i y_i`.
Thus its lower bound zero is attained
at the half-vector, and these
clauses are its exact rounding.
The integer optimum is one: the
cost given an integral port state
is :math:`\theta_{1100}(x)+d_H(x,1100)`.

For an admitted case, attach all four
ports positively to each vertex of
a private positive triangle of unit
prices. The child table is
:math:`3-pqrs`: any zero port
forces all private vertices selected,
and all ones leave a price-two
triangle cover. It uses one auxiliary
since :math:`-pqrs` equals the minimum
of :math:`t(3-p-q-r-s)` over a bit
:math:`t`.
As in the three-port example,
take a central :math:`K_{4r,4r}`
with unit prices and partition one
shore into :math:`r` port quadruples,
each with its own attached triangle.
A central matching and the triangle
bounds give the integer optimum
:math:`6r` and the relaxed optimum
:math:`11r/2` at the half-vector.
The integer upper bound selects all
ports and two vertices per private
triangle. The relaxed lower bound
weights each matching edge by one
and each triangle edge by
:math:`1/2`. After flipping the
opposite shore, one root cut
absorbs all the child terms.
Every one of the :math:`2^{4r}`
port assignments extends through
the central clauses by selecting
the opposite shore.



.. prf:proposition:: Realizing signed rounding messages
   :label: prop-finite-design-signed-message-realization

   Let :math:`f:\{0,1\}^n\to\mathbb R\cup\{+\infty\}`
   be a table on shared port variables.
   It is the conditioned child cost
   of a signed two-variable rounding
   instance at an optimal real
   all-half vector exactly when its
   finite support :math:`D` is closed
   under coordinatewise ternary
   majority. In the construction the
   parent has optimized cost zero
   at every integral port state, and
   the all-half vector is the unique
   real optimum. Affine costs suffice
   to realize every specified finite
   value.

.. prf:proof::

   By
   :prf:ref:`prop-finite-design-signed-convex-rounding`,
   the rounding's feasible states
   satisfy a conjunction of two-literal
   clauses. Each such clause is
   majority-closed. If a majority
   falsified both literals, each
   literal would be false in at
   least two of the three inputs,
   and one input would falsify both.
   Taking the intersection preserves
   closure, and projecting to ports
   also preserves it by taking the
   majority of witnesses in the
   child subtree. The projected
   feasible states are exactly the
   finite support of the child cost.

   For the converse, first suppose
   :math:`D` is nonempty and
   :math:`n\ge1`. Use the clauses
   excluding the missing unary and
   pair projection values of :math:`D`.
   They describe :math:`D` by the
   argument in
   :prf:ref:`prop-finite-design-signed-single-polarity`.
   This correspondence between
   majority and Boolean formulas
   with at most two literals per
   clause is classical. See
   Proposition 5.4 and Example 5.8 of
   :cite:t:`jeavons1997closure`.
   Implement each required unit
   literal :math:`\ell` by the two
   clauses :math:`\ell\lor d` and
   :math:`\ell\lor\neg d` with a
   private auxiliary bit :math:`d`.
   They enforce the unit on integer
   points. Their real rows
   :math:`\ell(x)+d\ge1` and
   :math:`\ell(x)+1-d\ge1` are both
   tight at the half-vector.
   With the port at one-half,
   they force :math:`d=1/2`.

   Choose :math:`M>\max_{s\in D}f(s)`,
   set :math:`w_s=M-f(s)>0`, and write
   :math:`W=\sum_{s\in D}w_s`. For
   each supported state :math:`s` add
   a private variable :math:`t_s`
   with rows

   .. math::

      t_s+\ell_{s,i}(x_i)\ge1
          \qquad (1\le i\le n),

   where :math:`\ell_{s,i}(x_i)` is
   :math:`x_i` if :math:`s_i=1`
   and :math:`1-x_i` otherwise.
   Give the child the affine cost

   .. math::

      M-W+\sum_{s\in D}w_s t_s.

   At any integral port state
   :math:`x\in D`, every nonmatching
   :math:`t_s` is forced to one and
   the matching :math:`t_x` can
   minimize at zero. The child cost
   there is exactly :math:`M-w_x=f(x)`.
   Outside :math:`D` the support
   clauses prevent an integral
   extension.

   To certify the relaxed optimum
   without changing the conditioned
   integer values, choose one index
   :math:`i(s)` for each :math:`s`
   and put :math:`A_i=\sum_{s:i(s)=i}w_s`.
   Add a parent-private variable
   :math:`q_i` with
   :math:`q_i\ge x_i` and
   :math:`q_i\ge1-x_i` for each port.
   All variables lie in the unit
   box. For :math:`\delta>0` give
   the parent the cost

   .. math::

      \sum_i (A_i+\delta)(q_i-1).

   At integral port bits this cost
   is zero, because each
   :math:`q_i=1`. At the real
   half-vector the total cost is
   :math:`M-W-n\delta/2`. For
   any real feasible point its
   excess over that value is

   .. math::

      \sum_{s\in D}w_s\bigl(t_s+q_{i(s)}-1\bigr)
      +\delta\sum_i(q_i-1/2).

   The rows give
   :math:`q_{i(s)}\ge\ell_{s,i(s)}(x_{i(s)})`,
   so the first part is nonnegative.
   The second is nonnegative since
   each :math:`q_i\ge1/2`.
   All rows are feasible at the
   half-vector. Equality forces
   each :math:`q_i=1/2` and then
   every port and selector equal
   to one-half. The unit-clause
   dummy bits are also fixed at
   one-half. Thus the optimum is
   unique.

   When :math:`n=0` and :math:`D`
   is nonempty, let :math:`c` be
   the sole finite value. Use two
   private child variables with
   :math:`q\ge x` and :math:`q\ge1-x`.
   Give :math:`q` the affine unary
   cost :math:`c+q-1`. The integer
   minimum is :math:`c` since
   integer states have :math:`q=1`.
   The real minimum occurs only at
   :math:`x=q=1/2`. If
   :math:`D` is empty, add two
   private bits and the four
   clauses excluding all four
   states of that pair. The real
   rows force the bits to be
   equal and complementary, so
   they both equal one-half.
   There is no integral extension.
   Keep the parent :math:`q_i`
   constraints with :math:`A_i=0`
   and :math:`\delta>0` to fix the
   real ports uniquely to one-half.
   This also handles empty support
   when there are no ports.

The construction uses one selector
per finite entry, at most one pin
dummy per port, and one parent
variable per port. The number of
rows is :math:`O(n|D|+n^2)` for
nonempty support with ports. These
are bounds in terms of the explicit
table. Every row has distinct
endpoints, coefficients in
:math:`\{-1,1\}`, and an integer
right-hand side. The characterization
is for signed rounding with affine
costs and a parent-child split. It
does not characterize tables from
positive pair-cover rows alone.

For example, take two ports with
support :math:`\{00,01,11\}` and
respective costs :math:`2,-1,4`.
The support row is
:math:`x_2\ge x_1`. With
:math:`M=5` the selector weights
are :math:`3,6,1`. Set
:math:`A_1=10`, :math:`A_2=0`
by assigning all three gate bounds
to the first port, and use
:math:`\delta=1`. The half-vector
uniquely minimizes the relaxed
cost at :math:`-6`. The integer
optimum is :math:`-1` at port
state :math:`01` because the
parent correction vanishes at
every integral port assignment.



.. prf:proposition:: Positive vertex-cover child costs
   :label: prop-finite-design-positive-cover-message

   Consider only edge rows
   :math:`x_u+x_v\ge1` on distinct
   vertices in the unit box, with
   strictly positive vertex prices.
   A child table conditions on the
   selected port set :math:`x` and
   counts only private vertex prices.
   Its finite support :math:`D` is
   the collection of covers of the
   edges assigned to the child whose
   two endpoints are ports. In
   particular, with no such edges
   the support is the full cube.

   Up to an additive constant, the
   finite costs on any such :math:`D`
   are exactly the coordinatewise
   nonincreasing functions. Every such
   table has a realization for which
   the full real problem has a unique
   all-half optimum. With rational
   costs one may use unit vertex
   prices, up to a positive integer
   scale and an additive constant.

.. prf:proof::

   Selecting all private vertices
   extends any port state that
   covers the assigned port-only
   edges. Enlarging the selected
   port set only relaxes child
   constraints on the private
   vertices, so the conditioned
   cost cannot increase. The parent
   accounts for any port prices.

   For sufficiency, create one
   private selector for each
   :math:`s\in D` and join it
   to exactly the ports in
   :math:`s`. Make the selectors
   a clique. If necessary repeat
   selectors with the same port
   adjacencies and prices to have
   :math:`k\ge3`. This also handles
   the single state of a separator
   with no ports. List the states
   as :math:`s_1,\ldots,s_k`,
   write :math:`f_i=f(s_i)`,
   and set selector prices
   :math:`w_i=M-f_i>0` with
   :math:`W=\sum_i w_i`.

   A private cover can omit at
   most one selector. Selector
   :math:`i` can be omitted
   exactly when :math:`s_i\subseteq x`.
   At a feasible port state
   :math:`x` a selector for
   :math:`x` is eligible. Each
   other eligible selector has
   :math:`f_i\ge f(x)` and hence
   :math:`w_i\le M-f(x)`.
   The conditioned price is
   therefore :math:`W-M+f(x)`.

   Give each selector clique edge
   a dual multiplier

   .. math::

      y_{ij}
      =\frac{w_i+w_j-W/(k-1)}{k-2}.

   For fixed :math:`i` their
   sum over :math:`j\ne i` is
   :math:`w_i`. Each numerator
   has coefficient
   :math:`(k-2)/(k-1)>0` as
   a function of :math:`M`,
   so all these multipliers
   are strictly positive for
   sufficiently large :math:`M`.

   At each port add a parent
   triangle consisting of the
   port and two parent-private
   vertices, all with unit
   prices. Either integral
   value of the port has
   optimized triangle cost two.
   On each parent triangle
   edge put multiplier one-half.
   Give the port-only edges and
   the selector–port edges
   zero multipliers. The sum
   of incident multipliers
   at each vertex equals its
   price. The half-vector is
   tight on every row and
   attains the resulting dual
   lower bound. In every real
   optimum the positive-multiplier
   rows must be tight. Each
   parent triangle fixes all
   its coordinates to one-half,
   and the selector clique
   also has a triangle, fixing
   every selector to one-half.
   Thus the whole half-vector
   optimum is unique.

   For rational :math:`f` take
   rational :math:`M` and scale
   only the selector prices
   by a positive integer
   :math:`Q` such that
   :math:`w'_i=Qw_i` is integral.
   Replace selector :math:`i`
   by :math:`w'_i` unit-price
   independent twins with its
   port adjacencies. Join every
   pair of twins from distinct
   groups. The omitted private
   vertices lie in a single
   eligible group and its
   full size can be omitted.
   The new child price is
   :math:`Q(W-M+f(x))`. Give
   each edge between groups
   :math:`i,j` multiplier
   :math:`Qy_{ij}/(w'_iw'_j)`.
   The incident sum at each
   twin is one. Three groups
   give a triangle of positive
   multipliers and the cross
   equalities fix all other
   twins to one-half. The
   parent triangle prices and
   multipliers are unchanged.

This scope uses no hard unary
constraints or fixed ports. With
distinct endpoints one can omit
one port and still cover every
port-only edge by selecting all
other ports. Empty support is
also impossible in this setting.
Unit-price costs are integral,
and the twin construction gives
a scaled realization whose
size depends on the integer
prices, not just their bit
lengths.

The additive constant qualification
matters for literal positive costs.
If the child price at the
all-selected port state is zero,
the private graph must be edgeless
because every private price is
positive. The child price at
any boundary then counts the
private vertices adjacent to
at least one omitted port,
weighted by their prices.
Thus the two-port table
:math:`(2,0,0,0)` on
:math:`(00,01,10,11)` has the
required monotonicity but
cannot have this exact absolute
baseline. Neither singleton
omission forces a positive cost,
so omitting both cannot force
one either.

For a positive unit-price cut
obstruction, take four ports
and the function
:math:`\theta_{1100}` from
:prf:ref:`cor-finite-design-signed-four-separator-cuts`
with values :math:`-1` at
:math:`0000,1111`, value one
at :math:`1100`, and zeros
elsewhere. Put
:math:`f(x)=\theta_{1100}(x)-|x|`.
The value of :math:`\theta_{1100}`
increases by at most one
when adding a port, so
:math:`f` is nonincreasing.
The affine subtraction changes
neither the second differences
nor the Sep conditions in
any polarity. Thus :math:`f`
still has no cut representation
under any polarity.

Retain selectors for the empty
set, the five pairs other than
:math:`1100`, all four triples,
and the full set. The omitted
singletons and :math:`1100` have
the same value as the empty
state, so its eligible reward
suffices for them. With
:math:`M=0` the retained
selector prices are one
price-one, five price-two,
four price-three, and one
price-five. Here :math:`k=11`
and :math:`W=28`. The prices
at two distinct selectors
sum to at least three, strictly
greater than :math:`W/(k-1)`,
so the clique dual is strictly
positive. The unit-price
realization has 28 private
vertices and 12 vertices
in the four parent triangles.
The child table is
:math:`28+f`, the full integer
optimum is :math:`31`, and
the unique relaxed optimum
is the half-vector of cost
:math:`20`.

The same graph yields a finite
skeleton-design example. Replace
each of its 40 vertices by a block
of eight vertex faces, start with
one row per face, and let every
edge define a chart with uniform
weight :math:`1/16` on each of
its sixteen faces. With risk
normalized by total noise variance,
a row lowers a chart's risk by at most
:math:`1/32`, so target :math:`29/32`
requires at least three additions
across each chart's two blocks.

In any feasible integer vector of
block additions, every neighbor
of a zero has at least three
additions. The fractional perfect
matching just constructed implies
that there are at least as many
such high blocks as zeros. Clamping
all block additions to the interval
:math:`[1,2]` preserves edge demands
and cannot raise the total. The
blocks with two additions then form
a vertex cover. Hence at least
:math:`40+31=71` additions are
necessary. This bound is attained
by a minimum cover, placing its
block additions on distinct faces
so all chart reductions are exact.
The total is :math:`320+71=391`
rows.

For the PyTorch-BSF replay, label
the four ports first, then the
twin groups in lexicographic order
of their selector states, then the
two private vertices of each parent
triangle in port order. Use one
chart per edge in lexicographic
order, with equal input weights
on every face in a chart. With
``minimum_robust_skeleton_risk_counts``
at `PyTorch-BSF revision 8f1a63a <https://github.com/opthub-org/pytorch-bsf/commit/8f1a63a160413c9c04852c52710a33f9ff44fafe>`__,
caps 71 and 72 both returned 391
rows and all 439 chart risks
passed the exact rational checks.
Cap 70 returned infeasibility.
Reversing vertex labels and chart
order gave the same cap outcomes.



.. prf:proposition:: Absolute positive vertex-cover child costs
   :label: prop-finite-design-positive-absolute-message

   Fix the port-only edges of a positive
   weighted vertex-cover child, and let
   :math:`D` be their feasible port
   states as in
   :prf:ref:`prop-finite-design-positive-cover-message`.
   Assume :math:`D` is nonempty and
   set :math:`m=|D|`. Index a private
   vertex by each nonconstant selection
   pattern :math:`p:D\to\{0,1\}`.
   Give each port its actual bit
   pattern on :math:`D` and keep
   the ports distinct. Join distinct
   private vertices, or a private
   vertex and a port, exactly when
   at least one endpoint is selected
   in every state of :math:`D`.
   Keep the prescribed port-only
   edges. For each :math:`x\in D`
   let :math:`W_x=\{p:p(x)=1\}`.

   A table :math:`f` on :math:`D`
   equals the absolute conditioned
   integer child prices of a graph
   with strictly positive vertex
   prices exactly when there are
   nonnegative pattern prices
   :math:`w_p` and a nonnegative
   constant :math:`c` satisfying

   .. math::

      c+\sum_{p\in W_x}w_p=f(x)
         \qquad (x\in D),

   and, for every private cover
   :math:`T` of the pattern graph
   conditioned on :math:`x`,

   .. math::

      c+\sum_{p\in T}w_p\ge f(x).

   This characterization uses
   integer covers with no hypothesis
   on the real relaxation's optimum.

.. prf:proof::

   Suppose a positively priced graph
   realizes :math:`f`. Choose one
   minimizing private cover for each
   state in :math:`D` and assign each
   private vertex its membership
   pattern in those covers. First
   remove all always-selected
   vertices to the constant
   :math:`c`, the sum of their
   prices. They will all be
   selected in any lift. Next
   remove the always-unselected
   vertices. Every neighbor of such
   a vertex is either a private
   vertex already accounted for in
   :math:`c` or a port that is
   selected in every boundary state,
   because the edge is covered in
   each chosen cover. Thus selecting
   the constant group and omitting
   the always-unselected vertices
   covers their removed edges.

   Merge each remaining private
   pattern group, summing its prices
   and keeping its inherited edges.
   There is no edge within such a
   group, because some original
   chosen cover omits all its
   vertices. Every conditioned
   cover of this quotient lifts by
   selecting all members of its
   chosen groups and restoring the
   always-selected group. Its
   lifted cost includes :math:`c`
   and is at least :math:`f(x)`.
   The designated cover attains
   :math:`f(x)`. Add the missing
   pattern vertices at zero price
   and all compatible edges.
   Each designated cover remains
   feasible by the compatibility
   test. Any cover of the enlarged
   graph restricts to one of the
   inherited graph at the same
   cost. Hence the two displayed
   conditions hold.

   Conversely, given a solution of
   the inequalities, remove each
   zero-price pattern vertex and
   its incident edges. A cover of
   the remaining graph lifts by
   selecting those vertices for
   free, preserving the minimum
   costs. If :math:`c>0`, add a
   disjoint private edge whose
   two vertices both cost
   :math:`c`. Its optimized cost
   is :math:`c` in every state.
   If :math:`c=0` omit it. The
   designated covers give the
   upper bounds and the
   conditioned inequalities give
   the lower bounds. Thus the
   remaining positively priced
   graph realizes the absolute
   table.

This finite linear program has at
most :math:`2^m-2` pattern prices
and :math:`m\,2^{2^m-2}` cover
inequalities. For the minimum
nonnegative shift substitute
:math:`f(x)+t` for :math:`f(x)`
and minimize :math:`t\ge0`.
If the table is nonincreasing
on selected port sets, the
realization modulo a constant in
:prf:ref:`prop-finite-design-positive-cover-message`
gives a feasible shift after
increasing the constant by a
disjoint edge if necessary.
A finite feasible linear program
bounded below attains its minimum,
so the least shift is attained.
For rational data a realizing
graph can be rationally priced.
The linear program describes
weighted costs.


.. prf:corollary:: Absolute prices with two ports
   :label: cor-finite-design-positive-absolute-two-ports

   Suppose all four states of
   two ports are feasible.
   In omitted-port notation,
   write :math:`(a,b,c,d)` for
   the costs at
   :math:`\varnothing,\{1\},\{2\},\{1,2\}`.
   These are absolute positive
   weighted child costs exactly
   when

   .. math::

      0\le a\le\min(b,c),\qquad
      \max(b,c)\le d\le b+c.

   For a monotone table in these
   coordinates, the minimum
   nonnegative shift is
   :math:`\max(0,-a,d-b-c)`.

.. prf:proof::

   Nonnegativity and monotonicity
   give the first bounds. The
   union of optimum private
   covers at the two singleton
   omissions is a cover at the
   double omission, giving
   :math:`d\le b+c`.

   For sufficiency put
   :math:`B=b-a`, :math:`C=c-a`,
   and :math:`E=d-a`.
   If :math:`E\le B+C`, use
   a constant price :math:`a`
   via a disjoint edge, and
   three independent private
   vertices. The one adjacent
   to both ports has price
   :math:`B+C-E`. The two
   adjacent respectively to
   ports one and two have
   prices :math:`E-C` and
   :math:`E-B`. Omitted ports
   force precisely their
   private neighbors, giving
   the desired costs.

   If :math:`E>B+C`, put
   :math:`e=E-B-C`. A private
   edge with equal endpoint
   prices :math:`e` and its
   endpoints attached to
   different ports has costs
   :math:`(e,e,e,2e)`. Add a
   constant :math:`a-e` and
   two single-neighbor vertices
   of prices :math:`B,C`.
   Here :math:`e\le a` follows
   from :math:`d\le b+c`.
   In both cases omit any
   zero-price terms. Substituting
   a common nonnegative shift
   into the inequalities gives
   the formula.

For more ports, let :math:`g(A)`
denote the cost at omitted
port set :math:`A`. The union
argument gives
:math:`g(A\cup B)\le g(A)+g(B)`
whenever the union is allowed.
For three allowed omissions
:math:`A,B,C`, let :math:`T`
be their coordinatewise
majority. It is always
allowed. If two endpoints
of a port-only edge each
appear among at least two of
the three omitted sets, one
set omits both. Take the
private vertices present in
a majority of optimal
conditioned covers for
:math:`A,B,C`. This covers
private edges by the same
counting argument on omitted
private endpoints. It covers
the constraints of :math:`T`
because a neighbor of a
majority-omitted port must
have been selected in at
least two covers. Each
selected vertex has appeared
at least twice, so

.. math::

   2g(T)\le g(A)+g(B)+g(C).

For a positive-baseline
obstruction, take three
unconstrained ports and set
:math:`g(A)=3/2` on proper
omitted subsets and
:math:`g(\{1,2,3\})=5/2`.
This is monotone and satisfies
all the union inequalities.
The majority of the three
pairs is the full set, and
the majority inequality
requires a common shift of
at least one-half. This is
attained by a unit-price
private triangle with each
vertex adjacent to its own
port. Its price is two
unless all three ports are
omitted, which forces all
three private vertices.



.. prf:corollary:: Absolute unit-price child costs
   :label: cor-finite-design-unit-cover-message

   In :prf:ref:`prop-finite-design-positive-absolute-message`,
   a table is realizable with unit
   private vertex prices exactly
   when the pattern program admits
   nonnegative integer values for
   all :math:`w_p` and for
   :math:`c`. This concerns the
   integer child cost and makes
   no assumption on the fractional
   relaxation.

.. prf:proof::

   Starting with a unit-price
   graph, the pattern quotient
   assigns counts to the pattern
   groups and to the always-selected
   group. These are integers.
   Conversely start with an
   integer solution and remove
   zero-price vertices as in the
   weighted proof. Replace a
   pattern vertex of price
   :math:`w_p` by :math:`w_p`
   independent unit-price twins
   with identical port adjacencies.
   Every edge between positive-price
   pattern vertices becomes all
   cross edges between their
   corresponding groups.

   A cover in the pattern graph
   lifts by selecting its chosen
   groups entirely. Conversely,
   for a cover in the twin graph,
   take the groups it selects
   entirely. For any edge between
   groups at least one must have
   been selected entirely, since
   otherwise two omitted twins
   form an uncovered edge. The
   same argument applies to a
   group incident to an omitted
   port. This gives a cover of
   the pattern graph with cost
   at most the original cover's
   count. Thus both conditioned
   optima agree. Add :math:`c`
   isolated private unit-price
   edges for the constant.

For an integer table, minimizing
a nonnegative common shift in
this program requires an integer
shift variable, since attaining
even one finite integer entry
forces the shift to be integral.
For the support and monotonicity
conditions of
:prf:ref:`prop-finite-design-positive-cover-message`,
some integer shift exists by
the selector construction with
an integer :math:`M` and the
unit twins. Therefore a minimum
integer shift is attained. For
the two-port full-support case
in :prf:ref:`cor-finite-design-positive-absolute-two-ports`,
the weighted criterion suffices
for integer unit-price data.
The prices in both constructive
cases of that proof are integers.
The minimum integer shift
therefore equals the weighted
minimum :math:`\max(0,-a,d-b-c)`
for integer input. If the two
ports have an assigned edge,
only the empty omission and two
singleton omissions are feasible.
A nonnegative integer baseline
and nonnegative integer increments
then use a constant edge
multiplicity and independent
single-neighbor private vertices.

Scaling is a separate operation.
A rational table realizable
with positive weighted costs
has a rational pattern solution.
Clearing the denominators of
that solution gives a unit-price
realization of the scaled
table. Conversely a unit-price
realization at a positive
integer scale gives a rational
weighted one by dividing
prices by the scale. Clearing
the denominators of the table
entries alone need not suffice.
The pattern program can be
very large, and the twin group
sizes depend on the magnitudes
of the resulting integers.

There is another integrality
case at absolute baseline zero.
Suppose all port subsets are
feasible, the price with no
omitted port is zero, and
the table is integer-valued and
weighted-realizable. Its
private graph is edgeless,
by the zero baseline and
positivity. Write :math:`g(A)`
for the price with omitted
set :math:`A`, let :math:`P`
be all ports, and aggregate
private prices by their
nonempty neighbor sets
:math:`N\subseteq P`. Then

.. math::

   g(P)-g(P\setminus B)
     =\sum_{\varnothing\ne N\subseteq B} w_N
        \qquad (B\subseteq P).

The left side is integral,
so Boolean Möbius inversion
makes every aggregate
:math:`w_N` integral as well.
Replace each price by that
many unit neighbors of the
same set. Full support is used
in evaluating all complements
in this inversion.


.. prf:example:: Positive gaps for unit-price scaling and shifting
   :label: ex-finite-design-unit-cover-message-gap

   Take 11 ports
   :math:`X_1,\ldots,X_4`,
   :math:`Y_{ij}` for
   :math:`1\le i<j\le4`,
   and :math:`Z`. Define the
   allowed omitted sets as
   the cliques of a graph
   on those ports: each
   :math:`Y_{ij}` is adjacent
   to :math:`X_i,X_j` and
   :math:`Z` is adjacent to
   every other port, with
   no other edges. Thus the
   assigned port-only graph
   consists of the remaining
   pairs. Without :math:`Z`,
   the allowed omitted sets
   are empty, singletons, and
   pairs :math:`\{X_i,Y_{ij}\}`
   or :math:`\{X_j,Y_{ij}\}`.
   The sets containing :math:`Z`
   are precisely the preceding
   sets with :math:`Z` adjoined.

   Give the empty omission cost
   zero, all non-:math:`Z`
   singletons cost two, each
   pair :math:`\{X_i,Y_{ij}\}`
   cost two, and each pair
   :math:`\{X_j,Y_{ij}\}` cost
   three. Give every allowed
   set containing :math:`Z`
   cost four. Call this
   integer-valued table
   :math:`g`. It is realizable
   with positive rational
   prices, its least positive
   integer scale for a
   unit-price realization is
   two, and its minimum
   nonnegative unit-price
   shift is one.

Use eight independent private vertices
indexed by :math:`v\in\mathbb F_2^3`.
Choose four distinct nonzero linear
forms :math:`\ell_i`, and make the
neighbors of :math:`X_i` those with
:math:`\ell_i(v)=1`. Use the same
neighbors for :math:`Y_{ij}` as for
:math:`X_i`. Join :math:`Z` to
all private vertices. Every form
takes value one at four vertices,
and two distinct forms jointly
take value one at two vertices,
by linear independence. With
price one-half at each private
vertex the forced-neighbor
counts give exactly :math:`g`.
Unit prices on the same
vertices give :math:`2g`.

For a unit-price realization
of :math:`g` itself, the zero
baseline would force the
private graph to be edgeless.
Let :math:`N(V)` denote the
private neighbor set of a port
:math:`V`. Since
:math:`g(\{Z\})=4`, there are
four neighbors of :math:`Z`,
and the cost four on every
:math:`\{Z,V\}` forces
:math:`N(V)\subseteq N(Z)`.
Every :math:`N(X_i)` has size
two. The two pair prices
give :math:`N(Y_{ij})=N(X_i)`
and :math:`|N(X_i)\cap N(X_j)|=1`.
Assign a :math:`+1` at
the two neighbors of each
:math:`X_i` and :math:`-1`
at the other two coordinates
of :math:`N(Z)`. The four
resulting vectors have zero
sum and are pairwise
orthogonal, which is
impossible in the
three-dimensional zero-sum
subspace. This excludes scale
one and zero shift.

To attain shift one, take five
unit-price private vertices
:math:`u,a,b,c,d` whose only
internal edge is :math:`ua`.
Give the ports the following
private neighbor sets:

.. list-table::
   :header-rows: 1

   * - Ports
     - Neighbors
   * - :math:`X_1,Y_{12},Y_{13},Y_{14}`
     - :math:`\{u,a,b\}`
   * - :math:`X_2,Y_{23},Y_{24}`
     - :math:`\{u,a,c\}`
   * - :math:`X_3`
     - :math:`\{b,c\}`
   * - :math:`X_4`
     - :math:`\{u,b,c\}`
   * - :math:`Y_{34}`
     - :math:`\{a,b,c\}`
   * - :math:`Z`
     - :math:`\{u,a,b,c,d\}`

For each omission the price is
the size of the forced neighbor
union plus one if this union
misses both :math:`u,a`.
This gives one for the empty
omission, three for singletons
other than :math:`Z`, three
or four for the two types
of incidence pairs, and five
for every allowed omission
containing :math:`Z`,
including the triples.
Thus it realizes :math:`g+1`.

The required exact integer scale
can grow with the number of
ports even while all table
entries lie in
:math:`\{0,2,3,4\}`.
For an integer :math:`r\ge3`,
take :math:`p=2^r-1` ports
:math:`X_i` and one
:math:`Y_{ij}` per pair
in the same construction.
Use the :math:`2^r` private
vertices of :math:`\mathbb F_2^r`
and all its nonzero linear
forms at price
:math:`4/2^r` per vertex.
The same incidence counts give
the stated four values.
At a unit-price scale
:math:`s`, the argument with
:math:`Z` gives :math:`p`
pairwise orthogonal zero-sum
vectors on :math:`4s`
coordinates, so
:math:`p\le4s-1`.
Consequently :math:`s\ge2^{r-2}`.
At equality the displayed
rational realization already
scales to unit prices, giving
the exact least scale.



.. prf:proposition:: Unit-price cover messages and graph homomorphisms
   :label: prop-finite-design-unit-cover-coloring

   Let :math:`H` be any finite simple
   graph with :math:`n` vertices and
   :math:`m` edges. Orient each edge
   for naming purposes, and use one
   port :math:`X_i` per vertex, one
   :math:`Y_{ij}` per oriented edge,
   and one port :math:`Z`. Make
   :math:`Y_{ij}` adjacent to
   :math:`X_i,X_j` and :math:`Z`
   adjacent to every other port
   in the graph of allowed omitted
   pairs, with no other edges.
   The prescribed positive
   port-only edges are the other
   pairs. A feasible omitted set is
   therefore a clique of the
   allowed-pair graph.

   Define the conditioned table
   :math:`g` on these feasible
   omissions by

   * :math:`g(\varnothing)=0`,
   * every singleton other than
     :math:`Z` costs two,
   * :math:`\{X_i,Y_{ij}\}` costs
     two and :math:`\{X_j,Y_{ij}\}`
     costs three for every oriented
     edge :math:`ij`,
   * every permitted set containing
     :math:`Z` costs four.

   The table admits positive rational
   prices. For a positive integer
   :math:`t` let :math:`J_t` be the
   graph on the :math:`2t`-subsets
   of a :math:`4t`-element universe,
   with adjacency when the intersection
   has size :math:`t`. Then
   :math:`t g` is unit-price
   realizable exactly when there is
   a graph homomorphism from
   :math:`H` to :math:`J_t`.

.. prf:proof::

   Choose :math:`r\ge2` minimally
   with :math:`2^r>n`. Use
   :math:`2^r` independent private
   vertices indexed by
   :math:`v\in\mathbb F_2^r`,
   each of price :math:`4/2^r`.
   Choose distinct nonzero linear
   forms :math:`\ell_i` and attach
   :math:`X_i` to each private
   vertex with :math:`\ell_i(v)=1`.
   Give :math:`Y_{ij}` the same
   neighbors as :math:`X_i`, and
   join :math:`Z` to every private
   vertex. Each nonzero form is
   balanced. Distinct nonzero
   forms are linearly independent
   over :math:`\mathbb F_2`, so
   their common one set has
   size :math:`2^{r-2}`. Since
   the private set is independent,
   the price is the weight of
   the neighbors of the omitted
   ports. This gives zero at
   the empty set, two at each
   non-:math:`Z` singleton, and
   two or three at the two
   respective incidence pairs.
   Every omitted set containing
   :math:`Z` forces the entire
   private set, giving four.
   Without :math:`Z` the
   omitted-pair graph is
   bipartite, so there are no
   other clique types.

   In any unit-price realization
   of :math:`t g`, the zero
   baseline forces the private
   graph edgeless. Write
   :math:`N(V)` for the private
   neighbors of port :math:`V`.
   The singleton :math:`\{Z\}`
   and all pairs
   :math:`\{Z,V\}` force
   :math:`|N(Z)|=4t` and
   :math:`N(V)\subseteq N(Z)`.
   Every :math:`N(X_i)` and
   :math:`N(Y_{ij})` has size
   :math:`2t`. The pair
   :math:`\{X_i,Y_{ij}\}`
   has cost :math:`2t`, forcing
   equality of these neighborhoods,
   while :math:`\{X_j,Y_{ij}\}`
   has cost :math:`3t`, forcing
   :math:`|N(X_i)\cap N(X_j)|=t`.
   Thus the vertex neighborhoods
   define the required homomorphism.

   Conversely, make one independent
   unit private vertex for each
   point in the universe of
   :math:`J_t`. Give each
   :math:`X_i` the neighborhood
   prescribed by the homomorphism,
   copy it to every
   :math:`Y_{ij}` with that
   first endpoint, and give
   :math:`Z` the entire universe.
   The two incidence cases have
   union sizes :math:`2t` and
   :math:`3t`. All states that
   contain :math:`Z` cost
   :math:`4t`, including the
   triples formed by adjoining
   :math:`Z` to an incidence
   pair. Thus every table entry
   is attained exactly.

For :math:`t=1` the six two-subsets
of four points partition into
three complementary pairs.
Two sets are adjacent precisely
when they lie in different pairs.
Thus :math:`J_1` is the
complete tripartite graph with
two vertices per part and
has homomorphisms to and
from a triangle. Unit-price
recognition is exactly graph
three-colorability, which is
NP-complete even on planar
graphs by :cite:t:`stockmeyer1973planar`.

More generally, for any fixed
positive integer :math:`t`
the target :math:`J_t` is
loopless and has a triangle.
Partition its universe into
four blocks of size :math:`t`
and take the union of the
first block with each of
the other three in turn.
The fixed-target graph
homomorphism theorem of
:cite:t:`hell1990coloring`
therefore gives NP-hardness
for recognition at each
fixed scale on this family.
The assigned :math:`2t`-sets
at the :math:`X_i` are a
polynomial-size certificate
for fixed :math:`t`, so
recognition on this family
is NP-complete.

The encoding here lists
the finite entries and the
prescribed port-only edges,
with the port labels above.
There are :math:`n+m+1` ports
and :math:`2(1+n+3m)` finite
entries, since adjoining
:math:`Z` doubles the list
without it. The list, with
each state given by a bit
vector, and the port-only
edge list have size polynomial
in :math:`n+m+1` for fixed
:math:`t`. Multiplying the
rational prices by :math:`t`
realizes :math:`t g` with
:math:`O(n+1)` private vertices.
Its listed costs belong to
:math:`\{0,2t,3t,4t\}`.
For a three-vertex triangle
as :math:`H`, the sets
:math:`\{1,2\},\{1,3\},\{1,4\}`
give a unit-price certificate
at scale one. For
:math:`H=K_4` scale one
fails, and four distinct
nonzero linear forms on
:math:`\mathbb F_2^3`
give an eight-vertex unit-price
realization at scale two.



.. prf:proposition:: Hardening penalties for uncovered sets
   :label: prop-finite-design-positive-penalty-hardening

   Let :math:`V` be a finite
   set of variables in the unit
   box, and write
   :math:`x(S)=\sum_{v\in S}x_v`.
   Take nonempty, upward-closed
   hard feasibility, both for
   the integer model and for
   its closed real feasible set.
   In particular, adding selected
   vertices preserves the
   integer hard constraints,
   and increasing coordinates
   within the box preserves
   real hard feasibility.
   Use the objective

   .. math::

      K+\sum_v w_v x_v
       +\sum_{T}\lambda_T(1-x(T))_+,

   with a finite family of
   nonempty penalized sets,
   nonnegative penalties
   :math:`\lambda_T`, and
   affine costs. At integral
   :math:`x` each penalty is
   charged exactly when
   :math:`T` is uncovered.

   A penalized set :math:`S`
   can be made a hard constraint
   :math:`x(S)\ge1` if some
   :math:`i\in S` satisfies

   .. math::

      w_i\le \sum_{\substack{T\subseteq S\\i\in T}}\lambda_T.

   All sets meeting this test
   can be made hard simultaneously,
   dropping their now-zero
   penalty terms. The exact
   integer and real hinge-objective
   minima are each preserved,
   including the constant
   :math:`K`. A strict inequality
   for a set implies every
   original optimizer satisfies
   that set. At equality a
   violating optimizer can
   still tie.

.. prf:proof::

   At a violation of :math:`S`,
   put :math:`d=1-x(S)>0`
   and add :math:`d` to
   coordinate :math:`i`.
   This fits in the box
   because :math:`x_i\le x(S)`,
   and remains hard-feasible.
   For each counted set
   :math:`T\subseteq S` with
   :math:`i\in T`, its
   original deficit is at
   least :math:`d`. Its
   hinge penalty therefore
   drops by exactly
   :math:`d\lambda_T`.
   Every other penalty is
   nonincreasing under this
   coordinate increase.
   The linear cost increases
   by :math:`d w_i`, so
   the repair does not
   increase total cost.
   For integral points
   the violation has
   :math:`d=1`, making
   this an integral repair.

   Apply these repairs to an
   original optimizer whenever
   a requested set is violated.
   Later repairs preserve all
   previously satisfied
   constraints. The resulting
   feasible point has cost
   no greater, and dropping
   the hardened penalties does
   not affect its cost.
   Conversely the original
   objective equals the
   reduced one on the
   hardened feasible set.
   This gives equality of
   the minima in both models.
   If the threshold is strict,
   a violation would have a
   strictly improving repair.
   Equality need not imply
   that all optimizers cover
   the set. For example,
   two unit-price vertices
   with one penalty of one
   allow either leaving the
   pair uncovered or selecting
   one endpoint at cost one.

   The test is sharp for a
   guarantee from the contained
   penalties alone. Take a
   vertex set :math:`S` with
   no hard constraints, and
   retain only the penalties
   contained in :math:`S`.
   If every :math:`w_i`
   strictly exceeds
   :math:`\sum_{T\ni i}\lambda_T`,
   the zero vector uniquely
   minimizes the cost.
   Moving from zero to
   :math:`x` saves at
   most :math:`\lambda_T x(T)`
   on each set, so for
   nonzero :math:`x`
   the linear cost increase
   strictly exceeds the
   total saving. Hardening
   :math:`S` then strictly
   raises the minimum. With
   just one pair this is
   the bound
   :math:`\lambda_{\{u,v\}}\ge\min(w_u,w_v)`.

The fractional assertion is for
the explicit hinge relaxation
in the proposition. With linear
hard constraints, epigraph slack
variables for the hinges make it
a linear program. At integral
points other upward-closed hard
families can be used. For
example, with some bits fixed
to zero, require the threshold
for each hardened set to hold
at a free member :math:`i`.
Use that same member for the
repair, leaving the fixed bits
unchanged.

For a two-port application,
take the child table
:math:`(4,3,3,3)` on
:math:`00,01,10,11` from the
crown example following
:prf:ref:`prop-finite-design-signed-binary-separator-cuts`.
It has a unit-price realization
using a private complete
tripartite graph with groups
of sizes two, two, and one.
Each port is adjacent to
an entire different size-two
group. If neither port is
selected, both size-two
groups are forced selected,
which costs four. If exactly
one port is selected, take
the group forced by the other
port and the singleton,
which costs three. If both
are selected, take either
size-two group and the
singleton. A cover in each
of these last cases costs
at least three, since omitted
vertices must lie in one
group of size at most two.

The child term is exactly
three plus a unit penalty
on the port pair. For unit
core prices the threshold
holds at equality, so all
such pairs can be hardened
while retaining the additive
three for each child.
If the resulting core is
bipartite, as when all added
pairs cross its existing
shores, one ordinary
minimum bipartite vertex
cover suffices. A maximum
matching yields a cover of
the same cardinality. At
this cover every hardened
child has a selected port,
and the corresponding
three-vertex witness above
recovers a global rounding
optimizer. The child interiors
are separate except for
their shared ports.

For the crown on two shores
of size :math:`m\ge3`,
hardening the missing
port pairs produces
:math:`K_{m,m}`. The
core optimum is :math:`m`
and the child constants
sum to :math:`3m`, giving
the full optimum :math:`4m`.
This uses the ordinary
bipartite cover routine
after a value-preserving
integer reduction.



.. prf:proposition:: Global hardening by bipartite edge flows
   :label: prop-finite-design-bipartite-global-hardening

   Suppose the combined support
   of hard and penalized pairs
   is bipartite. Vertex prices
   :math:`w_v` and uncovered-pair
   penalties :math:`\lambda_e`
   are nonnegative. The integer
   optimum, less any additive
   constant, equals

   .. math::

      \max_{z_e\ge0}\left\{
         \sum_e z_e:
         \sum_{e\ni v}z_e\le w_v,\quad
         z_e\le\lambda_e\ \text{on soft edges}
      \right\}.

   The real hinge relaxation
   has the same value. Hardening
   a prescribed set of soft
   edges removes their upper
   capacities in this maximum.
   The minimum is preserved
   exactly when at least one
   optimal flow after removal
   obeys the original caps of
   the hardened edges.

.. prf:proof::

   Linearize each soft hinge
   by a nonnegative variable
   :math:`y_e` and the row
   :math:`x_u+x_v+y_e\ge1`.
   A hard edge has the same
   row without :math:`y_e`.
   With nonnegative prices,
   truncating coordinates at
   one preserves feasibility
   and does not increase cost.
   The edge-by-vertex
   incidence matrix becomes
   the transpose of a
   directed node-arc incidence
   matrix upon signing one
   vertex shore, so it is
   totally unimodular. Appending
   the single-entry slack
   columns preserves total
   unimodularity. The right
   sides are integral and
   the bounded relaxation
   has an integral optimum.
   Ignoring upper bounds
   for dualization is valid
   by the truncation argument.
   The dual gives the stated
   capacity constraints.

   This dual is a maximum
   flow on a network with
   the two shores directed
   from left to right.
   The source-to-left and
   right-to-sink arc capacities
   are the vertex prices,
   and the internal arcs
   have the soft caps.
   On a hard edge one can
   use a capacity greater
   than the sum of vertex
   prices. A cut selects
   left vertices on its sink
   side and right vertices
   on its source side.
   Its crossing internal
   arcs correspond to
   uncovered edges, and an
   optimal cut crosses no
   hard arc, since all
   selected is a feasible
   comparison. This also
   verifies the integer
   optimum by max-flow/min-cut.

   The original feasible
   flow set is contained
   in the one after
   removal. If the values
   agree, an original
   maximum remains maximum
   and obeys the removed
   caps. Conversely any
   such cap-respecting
   maximum is feasible in
   the original problem.
   This is an existence
   condition on the new
   optimum, since different
   maximum flows can obey
   different caps.

For a uniform soft penalty
:math:`\lambda`, let :math:`F_*`
be the all-hard optimum
excluding constants. Consider
any cut crossing no original
hard arc. If its finite
terminal capacity is
:math:`c` and it crosses
:math:`k` soft arcs, its
capacity is :math:`c+k\lambda`.
The cuts with :math:`k=0`
already have capacity at
least :math:`F_*`. Thus the
exact uniform threshold
for hardening all soft arcs
is the maximum of zero and
:math:`(F_*-c)/k` over the
cuts with :math:`k>0` and
no original hard crossing.
One can decide preservation
for a supplied penalty
by comparing flow values.

For unit vertex prices on
a nonempty :math:`d`-regular
bipartite graph with
:math:`d\ge1` and all
edges soft with penalty
:math:`\lambda`, both
shores have the same
size :math:`n`. Giving
each edge flow
:math:`\min(\lambda,1/d)`
attains the upper bounds
from the vertex or edge
capacities, whichever is
smaller. The soft
optimum is
:math:`n\min(d\lambda,1)`.
Hence the uniform
hardening threshold is
exactly :math:`1/d`.

For a mixed case, in
:math:`K_{n,n}` with unit
prices, declare all edges
of :math:`p` left vertices
hard, with :math:`1\le p<n`.
The remaining edges are
soft with common cap
:math:`\lambda`. Send
:math:`1/n` on each hard
edge and
:math:`\min(\lambda,1/n)`
on each soft edge.
The right loads are
at most one, and the
left row bounds give
a matching upper bound
of
:math:`p+(n-p)\min(1,n\lambda)`.
The all-hard value is
:math:`n`, so the sharp
threshold is
:math:`1/n` even with
hard and soft edges
sharing the entire right
shore.


.. prf:corollary:: Maximum matching certificates at reciprocal penalties
   :label: cor-finite-design-bipartite-reciprocal-hardening

   In the bipartite model
   with unit vertex prices
   and common soft cap
   :math:`1/r`, for a
   positive integer :math:`r`,
   hardening all soft
   edges preserves the
   optimum if and only if
   the combined graph has
   a list of :math:`r`
   maximum matchings using
   each soft edge at most
   once in total. Hard
   edges can repeat.

.. prf:proof::

   Let :math:`\nu` be the
   maximum matching size,
   which is the all-hard
   optimum. Averaging the
   matchings in such a list
   gives a cap-respecting
   flow of value :math:`\nu`.

   Conversely, if the
   capped value is
   :math:`\nu`, multiply
   the network capacities
   by :math:`r` and take
   an integral maximum
   flow of value
   :math:`r\nu`. Use the
   internal flow values
   as edge multiplicities
   in a bipartite multigraph.
   It has degree at most
   :math:`r` and at most
   one copy of each soft
   edge. Its edges split
   into :math:`r` matchings:
   add dummy vertices to
   balance the shores and
   pair all remaining
   degree deficits across
   them, allowing parallel
   edges. The resulting
   regular bipartite
   multigraph has a
   perfect matching by
   Hall's condition. Repeated
   removal yields the
   decomposition. On
   restricting to the
   original edges each
   matching has size at
   most :math:`\nu`, and
   their sizes sum to
   :math:`r\nu`. Hence
   each is maximum.

The flow equality can fail
to preserve the integer optimum
outside the bipartite case.
For a triangle with unit
prices and three soft
penalties of one-half, the
edge flow one-half on
each edge respects every
original cap and attains
the upper bound :math:`3/2`
both before and after
hardening. The integer
values are :math:`3/2`
before, attained by
omitting all vertices,
and two after. The flow
comparison here certifies
the hinge relaxation only.



.. prf:proposition:: Eliminating the private vertices of a uniform-demand path
   :label: prop-finite-design-uniform-path-ports

   Let a path have two distinct ports of fixed counts
   :math:`p,q\ge0`. Its internal vertices have common row
   price :math:`w>0`, no outside incidences, and nonnegative
   counts. Every path edge requires the sum of its endpoint
   counts to be at least :math:`d>0`. For :math:`k\ge1`, the
   minimum price of the private counts is

   .. math::

      \begin{cases}
        w\bigl(kd+(d-p-q)_+\bigr), & 2k+1\text{ edges},\\
        w\bigl(kd-\min\{p,q,d\}\bigr), & 2k\text{ edges}.
      \end{cases}

   These are real optima. If :math:`p,q,d` are integers,
   the same prices are attained by integer private counts.

.. prf:proof::

   Number the path from the port with count :math:`p`, starting
   with vertex zero. For an odd path, summing the :math:`k`
   edges between consecutive private pairs gives a private
   total of at least :math:`kd`. Summing the other
   :math:`k+1` edges counts each port once and gives the
   second bound :math:`(k+1)d-p-q`.
   Put :math:`t=\min(p,d)`. Give the odd private vertices
   count :math:`d-t` and the even private vertices count
   :math:`t`. Raise the last private count to
   :math:`\max(t,d-q)`. Every edge meets its demand.
   The final raise is exactly :math:`(d-p-q)_+`, attaining
   the larger bound.

   For an even path, the first private count is at least
   :math:`(d-p)_+`. The remaining :math:`2k-2` private
   vertices can be paired by path edges, giving a lower
   bound of :math:`(k-1)d+(d-p)_+`. Reversing the path
   gives :math:`(k-1)d+(d-q)_+`. Their maximum is
   :math:`kd-s`, where :math:`s=\min(p,q,d)`.
   Assign :math:`d-s` to every odd private vertex and
   :math:`s` to every even private vertex to attain the bound.
   The formulas in both constructions use integer counts when
   the data are integral.

In a network where paths may share ports and each private vertex
belongs only to its own path, the private minima can be added at
fixed ports. Assume the other
constraints on the ports are upward-closed. An odd path can be
replaced by a hard edge of demand :math:`d` and its constant
:math:`wkd` if a free port of the path has linear price at most
:math:`w`. At a violated pair increase that port by
:math:`(d-p-q)_+`. The path's saved charge pays for the
increase, and all other private path costs are nonincreasing.
The repair remains integral for integer data. The same argument
applies to port bounds if they leave room for the full repair,
for example a free port capped at or above :math:`d`. Repairs
preserve previously met demands, so all eligible odd paths can
be replaced simultaneously. All deleted private counts can be
reconstructed from the final ports by the formulas in the proof.

.. prf:proposition:: Eliminating a path with varying edge demands
   :label: prop-finite-design-heterogeneous-path-ports

   Take a path of length :math:`m\ge3` with distinct ports of
   fixed counts :math:`p,q\ge0` and edge demands
   :math:`d_1,\ldots,d_m\ge0`. As in
   :prf:ref:`prop-finite-design-uniform-path-ports`,
   the private vertices have a common price :math:`w>0`
   and no outside incidences. Let :math:`C_{ab}` be the
   maximum weight of a path matching, using the demands as
   edge weights, that includes the first edge exactly when
   :math:`a=1` and the last exactly when :math:`b=1`.
   These four classes are nonempty. Put

   .. math::

      A=C_{00},\quad L=C_{10}-A,\quad R=C_{01}-A,\quad
      \Delta=C_{11}+C_{00}-C_{10}-C_{01}.

   Then the minimum private price is

   .. math::

      w\bigl(A+\max\{0,L-p,R-q,L+R+\Delta-p-q\}\bigr).

   The interaction :math:`\Delta` is nonnegative for an odd
   path and nonpositive for an even path. For an odd path
   the price divided by :math:`w` can also be written

   .. math::

      A+(L-p)_++(R-q)_+
      +\bigl(\Delta-(p-L)_+-(q-R)_+\bigr)_+ .

   For an even path, write :math:`\gamma=-\Delta\ge0`.
   The price divided by :math:`w` then equals

   .. math::

      A+(L-p)_++(R-q)_+
      -\min\{\gamma,(L-p)_+,(R-q)_+\}.

   All four matching weights and an optimal private witness
   take a linear number of arithmetic operations. If the
   demands and port counts are integers, the same optimal
   price is achieved by integer private counts.

.. prf:proof::

   Subtract the fixed port counts from the first and last
   edge demands. The dual of minimizing the sum of private
   nonnegative counts assigns nonnegative weights to path
   edges and caps the incident sum at one at each private
   vertex. This is the bipartite matching constraint matrix
   with the port rows omitted. It is totally unimodular, and
   every dual variable already has an upper bound of one
   from a private endpoint. Thus an integral dual vertex is
   the incidence vector of a matching. The first and last
   edge weights in its objective differ from the original
   ones by :math:`p` and :math:`q`. Taking the best of the four
   classes gives the claimed maximum by linear programming
   duality. Each class is a weighted path matching with its
   endpoint edges forced or forbidden, solved by the usual
   recurrence taking the larger value from skipping the last
   edge or including it and skipping its neighbor.

   For odd :math:`m`, take optimal matchings of classes
   :math:`10` and :math:`01`. Their symmetric difference
   consists of alternating intervals. The first and last edges
   cannot be in the same interval, because they belong to
   different matchings and an interval spanning this entire
   odd path has its outer edges in the same matching.
   Exchanging the interval of the first edge gives matchings
   of classes :math:`00` and :math:`11` with the same sum
   of weights. This proves :math:`\Delta\ge0`.
   For even :math:`m` start with classes :math:`00` and
   :math:`11`. The outer edges belong to the same matching,
   whereas a spanning alternating interval of even length has
   its outer edges in different matchings. Exchanging the first
   interval yields classes :math:`10` and :math:`01`, proving
   :math:`\Delta\le0`. The two expressions follow by
   taking the positive and negative parts of :math:`L-p`
   and :math:`R-q` in the four-term maximum.

   A primal witness can be found without a demand-sized
   graph. From left to right, set each private count to
   the nonnegative deficit on its edge to the preceding
   vertex, also meeting the edge to the fixed right port
   when setting the last private count. To see optimality,
   start with any optimizer. At each private vertex except
   the last, an excess over the greedy count can be moved
   to the next private vertex without changing the total or
   violating an edge. At the last, lower any remaining
   excess to the smaller feasible count. This yields exactly
   the greedy witness and verifies that it is optimal. Its
   counts are integral for integral demands and port counts.

.. prf:corollary:: Replacing an odd path by floors and an ordinary edge
   :label: cor-finite-design-heterogeneous-odd-path-hardening

   In a positive row-cover network with unbounded nonnegative
   counts, consider any collection of odd paths as in
   :prf:ref:`prop-finite-design-heterogeneous-path-ports`.
   Paths may share ports, with each private vertex belonging
   only to its own path. For each path, the first port's
   price is at most :math:`w`
   if :math:`L>0`, the last port's price is at most :math:`w`
   if :math:`R>0`, and some port's price is at most :math:`w`
   if :math:`C_{11}>C_{00}`. Then all these paths can be
   replaced by port floors :math:`p\ge(L)_+`, :math:`q\ge(R)_+`,
   an ordinary edge of demand :math:`(C_{11}-C_{00})_+`,
   and an additive constant :math:`wC_{00}` per path.
   Both the real optimum and, for integral demands, the
   integer optimum are preserved.

.. prf:proof::

   While :math:`p<L`, increasing :math:`p` up to :math:`L`
   reduces the path price at rate :math:`w`, independently
   of the other port. This follows from the odd-path expression,
   whose last term is constant in that interval. The same
   holds for :math:`q<R`. The decreases fund the floor
   repairs, and all other private path prices are nonincreasing
   in their ports. Positive hard demands are preserved by
   increasing port counts. Once the floors hold, the price is
   :math:`w\bigl(A+(C_{11}-A-p-q)_+\bigr)`. The same
   monotone repair funds the remaining edge demand at a port
   of price at most :math:`w`. All repairs preserve earlier
   floors and edge constraints, including at shared ports.
   With the floors and edge demand satisfied the path price is
   the stated constant, and the greedy construction recovers
   the private optimum at the resulting ports. All repaired
   counts and reconstructed counts are integers for integer
   inputs.


.. prf:corollary:: Replacing an even path by one private vertex
   :label: cor-finite-design-heterogeneous-even-path-compression

   Under the same network assumptions, let a path as in
   :prf:ref:`prop-finite-design-heterogeneous-path-ports`
   have even length and write :math:`\gamma=-\Delta`.
   Require each port to have price at most :math:`w` if
   its respective floor :math:`(L-\gamma)_+` or
   :math:`(R-\gamma)_+` is positive. The path can be
   replaced by these port floors, the constant
   :math:`w C_{00}`, and a single private vertex of count
   :math:`t\ge0` and price :math:`w` with edge demands
   :math:`p+t\ge(L)_+` and :math:`q+t\ge(R)_+`.
   The real and integer optima are preserved in the same
   respective domains. These replacements can be combined
   with each other and with the odd-path reductions.

.. prf:proof::

   If :math:`p<L-\gamma`, then :math:`(L-p)_+>\gamma`.
   In the even-path expression the minimum is therefore
   independent of :math:`p` until the floor is reached.
   Increasing the first port to its floor saves :math:`w`
   per unit, and the same holds at the second port. When
   both floors hold, each positive-part term is at most
   :math:`\gamma`. Their sum minus their minimum is
   their maximum. This maximum is exactly the smallest
   feasible :math:`t`. At any port increase, every other
   path's private optimum is nonincreasing, so the same
   simultaneous repair argument applies across both
   parities. At the final port counts the greedy witness
   reconstructs the original private optimum. Integral
   demands admit integral floors, :math:`t`, and greedy
   counts at integral ports.

The same reductions preserve the optimum with port caps
that are at least the largest original demand incident to
each port. For instance, removing the first edge from a
matching of class :math:`10` or :math:`11` shows
:math:`L\le d_1` and :math:`C_{11}-C_{01}\le d_1`.
Thus the first port floor is at most :math:`d_1` in both
parities. If an odd-path edge is violated after the second
port floor holds, the repair at the first port raises it to
at most :math:`C_{11}-C_{00}-(R)_+\le d_1`.
The symmetric bounds hold at the second port. Each actual
increase therefore stays within the original cap even when
the new edge demand exceeds either individual cap.


.. prf:proposition:: A weighted tripartite two-port cover
   :label: prop-finite-design-tripartite-two-port-cover

   Take a positive unit-demand vertex cover with binary counts.
   A private complete tripartite graph has three nonempty
   shores of total prices :math:`A,B,C>0`, respectively.
   The first port is adjacent to the entire first shore and
   the second port to the entire second shore. These are the
   only edges from private vertices to ports or other vertices.
   Put :math:`T=A+B+C`, :math:`M=\max(A,B,C)`, and let
   :math:`p,q\in\{0,1\}` be the selected port bits.
   The optimal private price is

   .. math::

      T-M
      +\bigl(M-\max(B,C)\bigr)(1-p)
      +\bigl(M-\max(A,C)\bigr)(1-q)
      +\bigl(\min(A,B)-C\bigr)_+\,\mathbf 1_{p=q=0}.

.. prf:proof::

   The omitted private vertices form an independent set, so
   their total price is maximized by omitting one whole shore.
   The third shore is always eligible. The first is eligible
   exactly when :math:`p=1`, and the second exactly when
   :math:`q=1`. The private price is therefore :math:`T`
   minus the largest eligible shore price. At states
   :math:`00,01,10,11` the largest eligible prices are
   :math:`C,\max(B,C),\max(A,C),M`. The binary interaction
   in the corresponding costs is

   .. math::

      \max(B,C)+\max(A,C)-M-C
      =\bigl(\min(A,B)-C\bigr)_+.

   Reading off the constant and unary terms gives the formula.
   Selecting the complement of an eligible largest shore
   reconstructs a private optimizer.

The unary terms can be added to the port objective before
testing the remaining penalty for hardening by
:prf:ref:`prop-finite-design-positive-penalty-hardening`.
If the combined port graph is bipartite and its adjusted prices
are nonnegative, the global criterion in
:prf:ref:`prop-finite-design-bipartite-global-hardening`
also applies. For unit prices and shore sizes
:math:`k,k,k-1` with :math:`k\ge2`, both unary shifts vanish
and the private table is :math:`2k-1+\mathbf 1_{p=q=0}`.
The earlier five-private-vertex example is the case :math:`k=2`.
For every such :math:`k`, unit-price ports allow hardening while
retaining the constant :math:`2k-1` for the private vertices.


.. prf:corollary:: Uniform demands on mixed tripartite interiors
   :label: cor-finite-design-mixed-tripartite-uniform-cover

   Let an original bipartite core with :math:`r` vertices on
   each shore have a perfect matching. Attach disjoint private
   tripartite interiors of sizes :math:`k_i,k_i,k_i-1`, where
   :math:`k_i\ge2`, as in
   :prf:ref:`prop-finite-design-tripartite-two-port-cover`.
   Each pair of ports lies on opposite core shores. Give
   every original edge the same odd demand :math:`2h+1`,
   with :math:`h\ge0` an integer and unit vertex prices.
   With :math:`N=2r+\sum_i(3k_i-1)` original vertices, the
   exact minimum integer increment is

   .. math::

      hN+r+\sum_i(2k_i-1).

.. prf:proof::

   The original graph has a fractional perfect matching.
   On the core take its perfect matching. In a private
   interior with part sizes :math:`k,k,k-1`, distribute
   total edge weight :math:`(k+1)/2` uniformly between the
   first and second parts, and weight :math:`(k-1)/2`
   uniformly between the first and third and between the
   second and third. Every vertex then has incident weight
   one. Give the attachment edges weight zero. These edge
   weights certify the constant real optimum :math:`h+1/2`
   at every vertex. By
   :prf:ref:`prop-finite-design-mixed-cover-rounding`, the
   integer optimum equals :math:`hN` plus the minimum
   cardinality of a cover of the original graph.

   Each private interior costs :math:`2k_i-1` once at
   least one port is selected. Its extra cost of one when
   both are unselected can be hardened to an ordinary port
   edge at unit port prices. All inserted edges cross the
   core shores. The augmented core still contains the
   original perfect matching and has a cover of size
   :math:`r` given by either shore, so its minimum is
   :math:`r`. Choose one shore and recover each private
   cover using its selected port, then add one unit to
   :math:`h` at each selected vertex.

For a skeleton-design example, use a balanced core with
:math:`r=a+b` ports on each shore. Join left port :math:`j`
to right ports :math:`j+t\bmod r` for shifts
:math:`1\le t\le14` and let the left and right ports with the
same index attach to one private interior. For :math:`r>14`
the shift-one edges give a core perfect matching. Choose
:math:`a` interiors with :math:`k=2` and :math:`b` with
:math:`k=3`. Replace each vertex by a block of eight vertex
faces, starting with one row per face. Each edge has a
chart of equal weights on the sixteen faces of its two
blocks and normalized target :math:`29/32`. Each extra
row decreases one chart's risk by at most :math:`1/32`,
so the two blocks require at least three rows between
them. At the integer optimum of the edge problem each
block receives one or two additional rows. Place them on
distinct faces within each block to achieve the first-row
decrease :math:`1/32` for each. This attains the edge bound
for every chart.

The minimum number of added rows is :math:`11a+16b`.
At :math:`(a,b)=(15,20)` there are 305 blocks and 1,210 charts.
The minimum is 485 added rows and 2,925 rows in total.
At :math:`(a,b)=(32,12)` the corresponding counts are
544 additions and 3,296 rows.


.. prf:proposition:: Conditioning a tight vertex cover on a small boundary
   :label: prop-finite-design-small-boundary-tight-cover

   Let :math:`H` be a finite simple undirected graph with unit vertex
   prices, let :math:`B\subseteq V(H)`, and let :math:`C_i` be the
   vertex sets of the connected components of :math:`H-B`.
   For each :math:`F\subseteq C_i`, let :math:`t_i(F)` be the
   minimum size of a cover of :math:`H[C_i]` containing :math:`F`.
   Then

   .. math::

      \operatorname{vc}(H)
      =
      \min_{\substack{U\subseteq B\\U\text{ independent in }H[B]}}
      \left\{|B|-|U|+
        \sum_i t_i\bigl(\{v\in C_i:N_H(v)\cap U\ne\varnothing\}\bigr)
      \right\}.

   If :math:`H[B]=K_{a,b}` with :math:`a,b>0`, exactly
   :math:`2^a+2^b-1` distinct excluded boundary sets occur in the enumeration.
   The minimization returns a minimum cover and hence, when
   :math:`H` is the tight rounding graph of
   :prf:ref:`prop-finite-design-mixed-cover-rounding`,
   an exact integer rounding of the supplied optimal half-integral
   witness.

.. prf:proof::

   For any cover, its excluded boundary set :math:`U` is independent
   in :math:`H[B]`. Each private vertex adjacent to :math:`U` must
   be covered. In each component the selected private set therefore
   lies among the choices defining :math:`t_i`. Conversely, take
   all of :math:`B\setminus U` and the optimizing private cover for
   every forced set. Edges between boundary vertices are covered by
   independence of :math:`U`. An edge from :math:`U` to a private
   vertex is covered at the private endpoint, and every private
   edge lies entirely in one component. This proves the formula and
   reconstructs a minimizing cover. For a complete bipartite
   boundary, an independent set is a subset of one shore, with the
   empty set present in both enumerations.

   Write :math:`k_i=|C_i|` and :math:`e_i=|E(H[C_i])|`. To construct
   the table, first set the value of a private mask equal to its
   cardinality when it is a cover, and to a sentinel larger than
   :math:`k_i` otherwise. For each private bit, replace each value
   by the smaller of its current value and the value for the mask
   with that bit set, retaining an attaining cover. After processing
   a set of bits, the table permits adding any subset of exactly
   those processed bits. At completion this is the minimum over
   all supersets of the mask. The full private set is always a
   feasible superset, including for an isolated private vertex.
   Thus private table construction takes
   :math:`O((1+k_i+e_i)2^{k_i})` time and :math:`O(2^{k_i})`
   entries. Each local vertex stores its boundary-neighbor mask.
   The forced mask for :math:`U` follows by one intersection per
   private vertex. A component with no incidence to the shore
   under enumeration contributes the constant :math:`t_i(\varnothing)`.

With a supplied boundary and machine-word masks that fit its vertices,
building the component and port data takes linear graph traversal plus
any desired vertex ordering. After local table preparation, the streamed
shore enumerations take
:math:`O(2^a(1+\sum_{i:C_i\sim B_L}(1+k_i))+
2^b(1+\sum_{i:C_i\sim B_R}(1+k_i)))` word operations, where
:math:`C_i\sim B_s` means an edge joins them. No exponential number
of boundary states need be stored. For wider masks, intersections and
representation sizes carry the corresponding word-width factor.

Identical labeled signatures can optionally be grouped. One signature
contains the ordered private adjacency and the ordered masks of
neighbors in the fixed boundary indexing. After the component incidence
scan, an explicit signature occupies
:math:`O(k_i^2+k_i\lceil |B|/w\rceil)` machine words in a direct representation,
where :math:`w` is the word size. In a canonical local vertex order
it can be constructed with an additional
:math:`O(k_i\log k_i+k_i^2+k_i\lceil |B|/w\rceil)` word operations
once local rows and incidence masks are available. In that case use
the signature multiplicity in the sum and keep the original ordered
component vertices for recovery. This grouping requires equality of
the selected representations, so graph isomorphism testing is unnecessary.
The current package route evaluates each component directly and its
work allowance takes no credit for repeated signatures.

**Exact examples.**
Fix :math:`s\in\{10,11\}`. Start with a complete bipartite boundary of
shores labeled :math:`L_0,\ldots,L_{s-1}` and
:math:`R_0,\ldots,R_{s-1}`. For each index
:math:`j=0,\ldots,s-1` attach a private triangle and a private
four-vertex clique. In a clique of size :math:`k`, its :math:`r`-th
private vertex has one boundary neighbor of index :math:`(j+r)\bmod s`,
where :math:`0\le r<k`. Use the left shore for every port when
:math:`j\equiv0\pmod3`, the right shore for every port when
:math:`j\equiv1\pmod3`, and the left shore for even :math:`r` and
right shore for odd :math:`r` when :math:`j\equiv2\pmod3`.

Each private clique requires :math:`k-1` selected vertices and pays
one more exactly when none of its ports is selected. A boundary cover
contains a whole shore, so it has at least :math:`s` selected hubs.
If the left shore is fully selected, the three right-only triangles
with indices :math:`1,4,7` have mutually disjoint port triples.
Each triple requires either an additional selected right hub or an
extra selected private vertex. If the right shore is fully selected,
the left-only triangles with indices :math:`0,3,6` give the same
lower bound. Thus the cover needs at least :math:`6s+3` vertices.
Selecting the left shore plus :math:`R_1,R_4,R_7` meets this bound.
At :math:`s=11` the extra right-only index ten wraps its ports and
contains :math:`R_1`. All left-only and alternating-port pieces meet
the chosen left shore.

Put integer demand three on every edge. Assigning :math:`3/2` at
every vertex gives an optimal real witness. A dual certificate gives each
boundary edge weight :math:`1/s`, each private triangle edge
:math:`1/2`, each private four-clique edge :math:`1/3`, and each
spoke weight zero. The incident dual weight is one at every vertex.
All vertices are fractional and all edges are tight, so the exact
integer budget is :math:`9s+(6s+3)=15s+3`.

These integer demands arise in the public sampling API by using
eight distinct degree-one vertex faces per block, creating a unit-chart
weight on the sixteen faces of each incident block pair, and taking
target :math:`1-3/32=29/32`. With :math:`t_i\le3` extra rows at a
block, its optimal distribution puts one extra row on each of
:math:`t_i` distinct faces. The chart score for edge :math:`ij`
is then :math:`1-(t_i+t_j)/32`. Unit floor counts and convexity of
reciprocal counts justify equalizing each block with fixed total.
A block with more than three additional rows can be reduced to
three distributed increments while keeping every incident chart
feasible, even if the other endpoint uses only its floors.
The additional budgets are therefore 153 and 168, with corresponding
overall row totals 873 and 960.

**Package admission and evidence.**
At production-equivalent PyTorch-BSF commit
``353fba7a2f15ce3bdfbcb0c8234cdd616ea4ebd9`` the specialized path
runs on the connected tight fractional-rounding graph. It derives the
boundary from vertices of degree greater than four, on the branch
where the remaining degrees are exactly :math:`\{3,4\}`, checks
at most 24 boundary vertices with both complete bipartite shores
nonempty, and requires each private component to have at most four
vertices. The theorem also holds for supplied boundaries without
these recognition restrictions.

The package reuses the degree partition and existing adjacency. In
the bounded discovery pass, the partition and subsequent visits
account for at most two vertex passes and both incidences of each
edge. Discovery is limited by the existing :math:`4|E(H)|` credit
associated with the avoided generic connected-component decomposition.
Private cover tables and their masks are constructed after the full
allowance is checked. In the implementation, with discovery charge
:math:`d`, the full cover quote is

.. math::

   d + 12(|V(H)|+|E(H)|)
   + \sum_i8(k_i+1)2^{k_i}
   + \sum_{S\in\{B_L,B_R\}}2^{|S|}
       \left(1+\sum_{i:C_i\sim S}(5+2k_i)\right).

The empty excluded mask is visited once per shore in this quoted
streaming implementation. Admission requires this entire quantity
in addition to the pre-existing row-reconstruction reserve.
Structural rejection and an underfunded quote leave the real solver
meter and generic fallback inputs intact. The quote is sufficient
for this specialized route. At a tighter work cap or outside the
shape restrictions, the theorem still identifies the mathematical
optimum, while the package may fall back or reach its work limit.

For the 20-hub graph discovery used 700 of 1040 credited units and
the full cover quote was 335396. For the 22-hub graph those numbers
were 792 of 1188 and 707624. The preceding package commit
``d40cfceb56495e8fa8d8ee92b697842ea4275ba6`` hit the work limit
at both positive boundaries. The new public path returned exactly
873 at cap 153 and 960 at cap 168, and rejected caps 152 and 167
as infeasible. Both pairs were checked with original labels and
``Random(3)`` relabeling, checking each chart with exact rational
arithmetic whenever a design was returned. This is a measured work
boundary. A 24-hub member of the same family passes structural
recognition but has a cover quote of 1598024, exceeding the default
work limit, so this specialization does not certify its execution.



.. prf:corollary:: Updating boundary-conditioned covers in Gray order
   :label: cor-finite-design-incremental-boundary-tight-cover

   In :prf:ref:`prop-finite-design-small-boundary-tight-cover`,
   suppose the supplied boundary induces a complete bipartite
   graph. Fix a shore :math:`S` of size :math:`s>0` and let
   :math:`d_0\le\cdots\le d_{s-1}` be the numbers of edges
   from its vertices to the private components, in sorted
   order. Once the local cover tables are available, all
   excluded boundary subsets in :math:`S` can be tested in

   .. math::

      O\!\left(2^s+\sum_{j=0}^{s-1}2^{s-j-1}d_j\right)

   word operations after preparing incidence lists, the
   empty-set objective, and the shore order. The sum is the
   exact number of
   private incidences visited in the updates. The method gives
   the same minimum as full recomputation and recovers an
   attaining cover. The local masks and the shore enumeration
   indices are assumed to fit machine words.

.. prf:proof::

   Start with the empty excluded set. At a private vertex
   keep the count of its excluded boundary neighbors.
   The vertex is forced into its private cover precisely
   when that count is positive. For each component keep its
   forced mask and the corresponding value of the precomputed
   table. Their sum plus the number of selected boundary
   vertices is the conditional objective.

   Visit the subsets of the shore in binary reflected Gray
   order. When a boundary vertex is added or removed, update
   only the counts at its private neighbors. Whenever a
   private count crosses between zero and positive, change its
   bit in the corresponding forced mask and replace the old
   table value in the sum by the updated value. Several
   private vertices of one component can be changed during
   an update. After all incidences of the toggled boundary
   vertex have been processed, the objective equals the one
   obtained by recomputing the component tables at the new
   excluded set. Keep a best excluded set and recover the
   private covers for it from their forced masks. The other
   shore is processed in the same way.

   Index the Gray words by :math:`g(k)=k\mathbin{\mathsf{xor}}
   \lfloor k/2\rfloor` for :math:`0\le k<2^s`. At positive
   :math:`k` the changed bit between :math:`g(k-1)` and
   :math:`g(k)` is the position of the lowest set bit in
   :math:`k`. Thus position :math:`j` changes exactly
   :math:`2^{s-j-1}` times. To minimize the number of visited
   private incidences, assign the smallest degrees to the
   most frequently changed positions. Swapping an inverted
   pair with degrees :math:`d>d'` and toggle counts
   :math:`f>f'` saves :math:`(d-d')(f-f')` visits. The
   sorted assignment therefore minimizes the sum over all
   assignments of shore vertices to bit positions.
   Each subset needs constant additional work for updating
   the boundary count and comparing the objective.

   For a complete bipartite boundary, a vertex's private
   degree equals its full degree minus the size of the
   opposite shore. Accordingly the incidence work sum can
   be computed before building the private incidence lists.
   It uses only the verified boundary and the original degree
   counts.



On the clique construction of
:prf:ref:`prop-finite-design-small-boundary-tight-cover`
with shore size twelve, either choice of a full shore leaves
four opposite-shore-only triangles with disjoint port triples.
Consequently a cover needs at least
:math:`12+5\cdot12+4=76` vertices. Taking every left hub and
the right hubs with indices :math:`1,4,7,10` makes every clique
contribute its minimum, attaining 76. The real demand-three
witness and its dual certificate extend to these shores,
giving :math:`108+76=184` additional rows. With the same
eight degree-one faces per block and chart target
:math:`29/32`, the total is 1,048 rows.

The incremental PyTorch-BSF candidate
``98968da48473f687563d0fb01b8972812b907d38``
computes private forced bits by intersecting each neighbor's
stored boundary mask with the newly updated excluded set.
It uses the previous streamed plan when its original work
quote fits. Otherwise it can test the incremental quote while
preserving the row-reconstruction reserve. The original
boundary indexing breaks ties between equally cheap excluded
sets in both enumeration orders.

For the 24-hub example the two streams visit 8,192 states,
including the empty set twice, and make 24,840 private-incidence
updates. The earlier quote was 1,598,024 work units; the
incremental quote is 516,576. The public path returns the
1,048-row witness with an additional-row allowance of 184
and reports infeasibility at 183, both with the original
labels and after ``Random(3)`` relabeling. These finite counts
refer to the package's work accounting.



.. prf:corollary:: Hitting sets for private clique covers
   :label: cor-finite-design-clique-boundary-hitting-cover

   In :prf:ref:`prop-finite-design-small-boundary-tight-cover`,
   suppose the boundary induces a complete bipartite graph
   with nonempty shores :math:`A,B`, each private component
   is a clique, and each private vertex has at most one
   boundary neighbor. Keep unit vertex prices.

   For a shore :math:`S`, list one hyperedge for each
   private clique whose vertices all have boundary neighbors
   in :math:`S`. The hyperedge is the set of those neighbors.
   Let :math:`\tau_S` be the minimum number of vertices of
   :math:`S` meeting every listed hyperedge, with value
   zero for an empty list. The minimum cover size is

   .. math::

      \sum_i(|C_i|-1)+
      \min\bigl\{|A|+\tau_B,\ |B|+\tau_A\bigr\}.

   A family of disjoint hyperedges yields a lower bound on
   the corresponding :math:`\tau_S`. A hitting set gives
   an upper bound. Equality certifies the conditional cover
   optimum for that shore and reconstructs a cover.

.. prf:proof::

   Every cover of the boundary contains one full shore.
   Fix that shore and write :math:`S` for its opposite.
   Choose :math:`Y\subseteq S` as the vertices selected
   from :math:`S`. A private clique of order :math:`k`
   needs at least :math:`k-1` selected vertices. That
   value is attainable whenever it has a vertex with no
   unselected boundary neighbor, by omitting that vertex.
   Otherwise the spokes force all :math:`k` vertices.

   A clique with a vertex having no port or having its port
   on the full shore always attains :math:`k-1`.
   Each remaining clique incurs a unit surcharge exactly
   when its hyperedge in :math:`S` misses :math:`Y`. Given
   any choice of :math:`Y`, add one member of each missed
   hyperedge. The resulting hitting set has cardinality
   at most :math:`|Y|` plus the surcharge. Conversely a
   minimum hitting set pays its cardinality and no surcharge.
   Minimizing over the two choices of full shore gives the
   formula. In the attaining cover, omit one private vertex
   with no unselected boundary neighbor from each clique.

   Disjoint hyperedges require distinct selected vertices,
   proving their lower bound. A hyperedge containing another
   listed hyperedge can be dropped, since every set hitting
   the smaller edge already hits the larger one. Repeated
   port labels simply give fewer members in the hyperedge.
   The lower bound and a hitting-set witness can be checked
   by scanning their incidences.


Use the cyclic clique construction of
:prf:ref:`prop-finite-design-small-boundary-tight-cover`
with equal shore size :math:`s\ge3`. Set
:math:`q=\lfloor s/3\rfloor`. The left-only triangles
starting at :math:`0,3,\ldots,3q-3` have disjoint port triples,
and the right-only triangles starting at
:math:`1,4,\ldots,3q-2` do as well. Selecting either list
of start indices hits its corresponding triangles.
If there is an extra triangle beyond one of those lists,
its triple wraps around to the first start index of that list.
The same-shore four-clique at each start includes the
triangle's ports, and all other cliques have a port on the
fully selected shore. This gives
:math:`\tau_A=\tau_B=q` for every :math:`s\ge3`.

The cover size is :math:`6s+q`. The real demand-three
certificate extends to every such :math:`s`, with equal
incident dual weight one at every vertex. Thus the exact
additional row budget is :math:`15s+q` and the total is
:math:`87s+q`. At shore size thirteen these are 199 and
1,135. The PyTorch-BSF candidate
``f52ff5fac64699badf5eda28436c9067514f443e``
obtains the witness with the incremental enumeration of
:prf:ref:`cor-finite-design-incremental-boundary-tight-cover`
and certifies infeasibility with 198 additional rows, under
both the original labels and ``Random(3)`` relabeling.


The PyTorch-BSF candidate
``371b31b7943ab6f2e9a801c0db1ed85b0a2b391d``
uses this certificate on recognized 27- and 28-vertex
boundaries. It requires equality of the disjoint-packing and
hitting-set sizes for each shore, and reserves work to
reconstruct a minimum cover before using the certificate.
For the 28-vertex boundary above, the public sampler returned
1,222 rows at an allowance of 214 and certified infeasibility
at 213 in both the original and relabeled instance.
The cover quote was 8,032 work units in the original
label order and 7,998 after ``Random(3)`` relabeling.



.. prf:corollary:: Revisiting a clique-port packing in reverse order
   :label: cor-finite-design-alternate-clique-port-packing

   In :prf:ref:`cor-finite-design-clique-boundary-hitting-cover`,
   delete duplicate hyperedges and those containing another
   listed hyperedge. Scan the remaining hyperedges in any
   order, greedily retaining edges disjoint from all retained
   edges. Let :math:`L` be the resulting packing size.
   If a hitting set of size :math:`L` is available, it is
   optimal. Otherwise a second scan in reverse order gives
   another valid lower bound :math:`L'`. If one can find a
   hitting set of size :math:`\max(L,L')`, it is optimal.
   The reverse pass is a single scan of the same minimal
   hyperedges. Its cost is linear in their incidence size.

.. prf:proof::

   Removing a duplicate or a superset preserves which sets
   meet all hyperedges. Each input order gives a disjoint
   packing regardless of any choices in the other order.
   A hitting set requires a distinct selected vertex for
   each edge in each packing, so both sizes bound the
   optimum from below. Their maximum and an equal-sized
   hitting set certify the value. The reverse pass tests each
   edge against the union of previously retained edges. For
   word-sized masks this is one intersection and an update
   when the intersection is empty. An incidence list with
   vertex marks gives the linear incidence bound in general.

Consider a complete bipartite boundary with sixteen vertices
numbered zero to fifteen on each shore. Attach private
triangles with the following same-shore port triples on each
side.

.. math::

   \{0,1,2\},\ \{0,3,4\},\ \{1,5,6\},\
   \{7,8,9\},\ \{10,11,12\},\ \{13,14,15\}.

Attach a private four-clique for each triple using the same
three ports and any fourth port on that shore. Its port set
contains the triple and leaves the minimal family above.
Each clique uses precisely one port per private vertex.
Scanning the triples in the displayed order retains the
first and last three, giving a packing of size four.
Scanning backward retains all except the first, giving
size five. One hitting set of size five is
:math:`\{0,1,7,10,13\}`. For either choice of full boundary
shore, the private-clique baseline is 60 and the optimum
requires five further selections beyond the baseline and the
full shore. Choosing all five from the opposite shore attains
a cover of :math:`16+60+5=81` vertices.

The demand-three witness puts :math:`3/2` at every vertex.
A dual solution gives weight :math:`1/16` per boundary
edge, :math:`1/2` per triangle edge, :math:`1/3` per
four-clique edge, and zero on spokes. It has incident
weight one everywhere, so the witness is optimal. There
are :math:`32+12(3+4)=116` vertices. The exact integer
budget for rounding is :math:`116+81=197` additional rows.
With eight degree-one vertex faces per block and target
:math:`29/32` as in
:prf:ref:`prop-finite-design-small-boundary-tight-cover`,
the full row count is :math:`8\cdot116+197=1125`.



In the PyTorch-BSF candidate
``52768d8dc2747142afd3e004bdca93675ffc950a``,
the ordinary packing and partial hitting sequence run first.
If they fail to give a certificate, the reverse scan uses
the original minimal hyperedges, and a larger lower bound
lets the same hitting sequence continue. The extra work is
charged inside the existing bounded discovery trial. A
successful ordinary certificate completes before the
reverse scan and retains its witness and debit.

For the public replay use ``_reverse_packing_boundary_graph()``
at ``52768d8dc2747142afd3e004bdca93675ffc950a``, with the fourth
port of each four-clique one past the final index of its trio,
taken modulo sixteen. The previous package candidate
``6bfad1ee2bf610960e70246e8127649f6082268e``
reached its work limit with the original labels.
The reverse candidate returned 1,125 rows at additional
allowance 197 and certified infeasibility at 196. The
successful cover debit was 8,406 units, with row-reconstruction
work reserved. After ``Random(3)`` relabeling the first
order already certifies the optimum, and both candidates
use the same debit of 8,349 units and the same witness.


.. prf:corollary:: Bounded exact search for clique port hitting sets
   :label: cor-finite-design-bounded-clique-port-search

   The shore hypergraphs of
   :prf:ref:`cor-finite-design-clique-boundary-hitting-cover`
   can be solved by separate cardinality searches on groups of
   mutually connected hyperedges, joining two edges when they
   share a vertex. For a group with :math:`m` nonempty edges
   of rank at most :math:`r`, a decision search at budget
   :math:`k` can be bounded in work by

   .. math::

      B_0(m)=1,\qquad B_1(m)=m+1,\qquad
      B_k(m)=1+r\bigl(m+1+B_{k-1}(m)\bigr)
      \quad(k\ge2).

   In this work model, count one unit per node, one per
   tested or intersected mask, and one per child list.
   The returned witness mask is accumulated in the recursive
   return values. Charge one additional unit per tried
   cardinality in the outer search. The bound excludes
   preparing the groups, obtaining initial lower and upper
   bounds, and reconstructing the final private cover.
   Shore masks are assumed to fit words.

.. prf:proof::

   Distinct edge groups have disjoint vertex supports. The
   intersection of a shore hitting set with each support
   must hit the edges in that group, and a union of local
   hitting sets is feasible. Hence the shore optimum is the
   sum of the group optima. One may first eliminate duplicate
   and dominated hyperedges as in
   :prf:ref:`cor-finite-design-alternate-clique-port-packing`.

   In one group, choose any currently unhit edge. At least
   one of its at most :math:`r` vertices belongs to a
   hitting set. Branch on including each such vertex,
   removing the edges it hits, and decreasing the budget by
   one. An empty edge list is immediately feasible;
   a nonempty list at budget zero is infeasible. At
   budget one, intersect all remaining edge masks and test
   whether there is a common vertex. At larger budgets each
   branch filters at most :math:`m` masks and then runs
   the next smaller-budget search. These operations give the
   displayed recurrence and reconstruct a witness on a
   successful branch. If a positive packing lower bound and
   a hitting witness upper bound are available, test budgets
   starting at the lower bound. Advance to the next budget
   only after a completed infeasibility decision. Return the
   first successful witness, or the already feasible upper
   witness if all smaller budgets have been ruled out.
   If the available work cannot complete a decision, decline
   to certify the optimum.

Here is a 28-vertex boundary where even a maximum disjoint
packing cannot certify either shore. Start with the
:math:`s=14` construction of
:prf:ref:`cor-finite-design-clique-boundary-hitting-cover`.
Replace the pure left triples at starts :math:`0,3,6` by
:math:`\{1,2,3\},\{1,4,5\},\{2,4,5\}`. Replace the
pure right triples at :math:`1,4,7` by
:math:`\{2,3,4\},\{2,5,6\},\{3,5,6\}`. In each
replacement the corresponding four-clique repeats the first
port on its fourth private vertex. The other cliques and
their ports stay as before.

On each shore the three new triples pairwise intersect but
have empty common intersection. They have packing size one
and hitting number two. The two unchanged same-shore
triples on each shore have disjoint supports from each
other and from the changed group. The whole shore therefore
has packing size three and hitting number four. The group
search certifies the pairwise-intersecting group's hitting
number by testing budget one and exhibiting a two-vertex
hit. The total tight cover remains :math:`14+70+4=88`.
The same demand-three witness and dual give an exact
additional budget of :math:`126+88=214` and total
1,222 rows.



A second case needs a decision at budget two. In the same
28-vertex construction, use the five edges of a five-cycle
as the port sets of the five pure triangles of each shore,
repeating one port in a triangle and filling the paired
four-clique with repeated ports from that same edge.
Use an independent copy of the five-cycle on each shore.
The maximum disjoint packing then has size two, while the
hitting number is three: two vertices meet at most four of
the five edges, and three suitably chosen vertices meet
them all. This gives a tight cover of size
:math:`14+70+3=87` and therefore 213 additional rows and
1,221 rows in total.



The PyTorch-BSF candidate
``2f61502caec476f4f48937b4f7c13b6ca397da3f``
uses the bounded search when the prior packing procedures
do not certify the hit count. On the triple-intersection
example it returned 1,222 rows at allowance 214 and
certified infeasibility at 213. On the five-cycle example
it returned 1,221 rows at allowance 213 and certified
infeasibility at 212. Both pairs were checked under the
original labels and ``Random(3)`` relabeling, with exact
rational chart inequalities. In those two label orders the
cover debit was 8,098 and 8,087 for the first example, and
8,010 and 7,976 for the second.



.. prf:corollary:: Reducing private clique covers to an augmented boundary
   :label: cor-finite-design-clique-port-augmented-boundary

   Let :math:`H` have unit vertex prices and a specified
   boundary :math:`B`, with arbitrary induced graph
   :math:`H[B]`. Suppose every component of :math:`H-B` is
   a clique, and each private vertex has at most one
   boundary neighbor. A clique contributes a port set when
   every private vertex has a boundary neighbor. This set
   consists of all the clique's distinct boundary neighbors.
   Let :math:`\mathcal H` be the family of these port sets
   together with the two-endpoint sets of the edges of
   :math:`H[B]`. Then

   .. math::

      \operatorname{vc}(H)
      =
      \sum_i(|C_i|-1)+\tau(\mathcal H),

   where :math:`\tau` denotes the minimum hitting
   cardinality. If each port set has at most two members,
   select every singleton port and discard every hyperedge
   already hit. The remaining problem is ordinary vertex
   cover on the augmented boundary. When this graph is
   bipartite, matching gives an exact minimum and a
   reconstructible witness in polynomial time.

.. prf:proof::

   Any cover selects a set :math:`Y\subseteq B` that hits
   the ordinary boundary edges. Every private clique needs
   at least :math:`|C_i|-1` vertices. A clique with a
   missing port attains this bound by omitting that vertex.
   A clique with a recorded port set attains the bound
   precisely when :math:`Y` meets that set: then one
   private vertex attached to a selected port can be
   omitted. Otherwise each spoke forces its private
   endpoint, adding one to the private cost.

   From any such :math:`Y` add one member of each missed
   port set. This gives a hitting set of size at most
   :math:`|Y|` plus the total private surcharge. It cannot
   uncover an ordinary boundary edge. Conversely, select
   any optimum hitting set of :math:`\mathcal H` and
   keep all but one private vertex of each clique, omitting
   one without an unselected neighbor in the boundary.
   This gives the claimed exact value and witness.

   A singleton port is present in every hitting set.
   Once all singletons and their incident hyperedges
   have been dealt with, every surviving hyperedge is a
   pair, so the optimization is a vertex cover on the
   remaining boundary vertices. The bipartite minimum can
   be recovered from a maximum matching by Kőnig's theorem.

For example, take two shores of size seventeen and let the
boundary graph be complete bipartite minus the matching
of same-index pairs. At each index :math:`i` use one private
triangle and one private four-clique with their ports on
the pair :math:`L_i,R_i`, repeating ports as needed.
Use both ports in each four-clique. Give the triangle at
index zero only port :math:`L_0` and the triangle at
index one only port :math:`R_1`, while the other triangles
use both ports. Adding the pair sets restores the missing
matching, and the two singletons force
:math:`L_0,R_1` to be selected. The remaining boundary
cover number is sixteen, so the augmented boundary
requires eighteen selected vertices. With the private
baseline 85, the tight cover size is 103.

Give all edges demand three. The all-:math:`3/2`
assignment is optimal by dual weights :math:`1/16` on
the original boundary edges, :math:`1/2` on triangle
edges and :math:`1/3` on four-clique edges, with zero on
the spokes. The 153 row blocks need :math:`153+103=256`
additional rows, and eight face floors per block give a
total of 1,480 rows.



The PyTorch-BSF candidate
``860e2d7791b39d52580c86fdf9b391ae9423d191``
checks this reduction for recognized boundaries of 33 or 34
vertices and private cliques of order three or four. It
adds the rank-two port edges, selects the singleton ports,
and verifies bipartiteness after deleting the forced
vertices. Discovery runs in the existing local work
allowance, and materializing the reduced matching instance
requires a funded setup and matching quote in addition to
the reserved row reconstruction.

In the 34-vertex example, the reduced matching graph has
32 vertices and 256 edges. Discovery used 1,680 of 2,176
units, the cover quote was 17,916, and the actual cover
debit was 13,844. The previous public path reached its
work limit with both allowances. The candidate returned
1,480 rows at allowance 256 and certified infeasibility at
255, under both original and ``Random(3)`` vertex orders.



.. prf:corollary:: Conditioning an almost bipartite augmented boundary
   :label: cor-finite-design-clique-boundary-small-transversal

   Use the rank-two port setting of
   :prf:ref:`cor-finite-design-clique-port-augmented-boundary`.
   Fix every singleton port and delete it and its incident
   edges from the augmented boundary. Let :math:`J` be the
   graph on the remaining boundary vertices. If a supplied
   subset :math:`T\subseteq V(J)` leaves a bipartite graph
   :math:`J-T`, the exact remaining cover problem can be
   solved using at most :math:`2^{|T|}` bipartite matching
   instances.

   In particular, if the forced-deleted original boundary has
   a valid bipartition and every added edge within a shore
   meets one common vertex :math:`v`, then
   :math:`T=\{v\}` is sufficient. The two decisions are
   whether to select :math:`v` or to require its remaining
   neighbors.

.. prf:proof::

   Choose a subset :math:`U\subseteq T` of the vertices
   excluded from the cover. It must be independent in
   :math:`J[T]`. Select :math:`T\setminus U` and force the
   set :math:`F=N_J(U)\setminus T`. Their selections meet
   every edge incident to :math:`T` or :math:`F`.
   The remaining cover cost for this choice is

   .. math::

      |T|-|U|+|F|+\operatorname{vc}(J-(T\cup F)).

   The last graph is an induced subgraph of the supplied
   bipartite graph. A maximum matching yields its cover
   value and a reconstructible set of selected vertices.
   Every original cover has one of these excluded subsets,
   and each recovered cover is valid in :math:`J`.
   Minimize over the allowed subsets, then restore the
   original singleton ports and the private clique covers.

   For the claimed sufficient condition, removing
   :math:`v` removes all same-shore added edges. Every
   surviving edge then crosses the original bipartition,
   so the two induced residual graphs can be solved by
   bipartite matching. In the included case remove only
   :math:`v`; in the excluded case also select and
   remove all its remaining neighbors.

Modify the 34-vertex boundary example of
:prf:ref:`cor-finite-design-clique-port-augmented-boundary`.
Give the triangle at index two ports :math:`L_2,L_3`,
using one port twice and keeping its paired four-clique
on the original two ports. Removing the two forced vertices
now leaves the complete bipartite graph on sixteen per
shore plus the edge :math:`L_2L_3`. If :math:`L_2` is
selected, the remaining matching has size fifteen and
the total boundary cover size is :math:`2+1+15=18`.
If :math:`L_2` is excluded, the sixteen right vertices
and :math:`L_3` must all be selected. With the two
previously forced vertices the cost is nineteen.
The optimum remains eighteen on the boundary and 103
including the private cliques. The demand-three dual is
insensitive to the changed spokes because its spoke
weights are zero. The exact additional budget remains
256 and the total is 1,480 rows.



The PyTorch-BSF candidate
``8734087031cf8f53688ab1991d4f4a9f3a1239e8``
uses this conditional matching on the recognized 34-hub
example. In a second example it also changes the triangle
at index four to use ports :math:`L_2,L_4`. The two
same-shore edges then share :math:`L_2`. Selecting
:math:`L_2` still has boundary cost eighteen; excluding
it also requires :math:`L_4` and gives boundary cost
twenty. Both graphs therefore have the same optimal count.

The earlier package candidate reaches the work limit on
both examples. The new candidate returns the 1,480-row
witness at allowance 256 and certifies infeasibility at
255 on each example, under both original and ``Random(3)``
labels. The bipartite example from the preceding corollary
retains the same exact witness and work debit.


.. prf:corollary:: Two-vertex conditioning for added boundary edges
   :label: cor-finite-design-clique-boundary-two-transversal

   In the setting of
   :prf:ref:`cor-finite-design-clique-boundary-small-transversal`,
   color the surviving original boundary before adding the
   port pairs. Let :math:`F` consist of the added edges
   whose endpoints have the same original color. A set
   of at most two vertices meeting every edge of :math:`F`
   can be found, or ruled out for this coloring, in time
   linear in the number of conflict edges. When it is
   found, the exact augmented cover can be computed by
   at most four conditional bipartite matching problems.

.. prf:proof::

   An empty list requires no conditioning. Otherwise take
   an edge :math:`\{u,v\}\in F`. Any cover of :math:`F`
   contains :math:`u` or :math:`v`. For each choice
   :math:`z\in\{u,v\}`, discard the edges incident to
   :math:`z`. An empty remainder gives the singleton
   :math:`\{z\}`. For a nonempty remainder, intersect
   the two-endpoint sets of all remaining edges. Each
   vertex :math:`z'` in that intersection gives a cover
   :math:`\{z,z'\}`, and a two-vertex cover containing
   :math:`z` would require a member of the intersection.
   This uses two passes over the list. Removing a found
   set leaves a bipartite graph in the original coloring.
   Apply the conditional-cover formula over its subsets,
   retaining compatible matching witnesses and the
   already forced singleton ports.

In the 34-hub example of
:prf:ref:`cor-finite-design-clique-boundary-small-transversal`,
change the triangle at index four to ports :math:`L_4,L_5`
instead of the original pair, again repeating one port.
The two same-shore edges after singleton forcing are now
disjoint: :math:`L_2L_3` and :math:`L_4L_5`. Take the
conditioning set :math:`\{L_2,L_4\}`. Including both
leaves the complete bipartite residual with 14 left and
16 right vertices, giving boundary cost
:math:`2+2+14=18`. Including only one forces all sixteen
right vertices and the other endpoint of the excluded
left vertex's same-shore edge. With the two prior
singletons this costs twenty. Excluding both requires all
sixteen right vertices and the two other left endpoints,
again giving twenty. The minimum boundary cover remains
eighteen. The dual certificate uses only the original
boundary and clique edges, so its value is unchanged,
and the row-budget optimum is again 256 additional rows and 1,480 rows
in total.



The PyTorch-BSF candidate
``1261fbb2a4609a19706483349c16eec5acd41927``
checked this instance with up to four conditional cover
problems. The cover quotes before the row-reconstruction
reserve were 17,610 work units for the original order and
17,612 after ``Random(3)`` relabeling. The actual debits
were 14,529 and 14,789. The preceding one-vertex candidate
reached its work limit at both row caps. The new candidate
returns 1,480 rows at allowance 256 and certifies
infeasibility at 255 in both label orders, with unchanged
results and debits on the preceding bipartite and
one-vertex controls.


.. prf:corollary:: Bounded conflict covers for an augmented boundary
   :label: cor-finite-design-clique-boundary-bounded-conflicts

   Use the rank-two setting of
   :prf:ref:`cor-finite-design-clique-port-augmented-boundary`.
   Delete the forced singleton ports and color the surviving
   original boundary with two colors. Let :math:`F` be the
   list of added edges with endpoints of the same color.
   For any integer :math:`k\geq0`, one can find a set
   :math:`T` of at most :math:`k` vertices meeting all edges
   of :math:`F`, or certify its absence for this coloring, by
   at most :math:`2^{k+1}-1` search nodes inspecting at most
   :math:`|F|` edges each. If such a set is found, at most
   :math:`2^k` bipartite matching problems give a minimum
   cover of the augmented boundary. In particular, three
   conditioning vertices give at most fifteen search nodes
   and eight matching problems.

.. prf:proof::

   At each node scan the conflict list for an edge
   :math:`\{u,v\}` disjoint from the set selected so far.
   If every edge has been met, the selected set is a
   certificate. If there is an unmet edge and the remaining
   allowance is zero, that branch is infeasible. Otherwise
   branch on adding :math:`u` or adding :math:`v`. Any extension
   covering the edge must contain one of its endpoints.
   Each branch uses one selection and reaches depth at most
   :math:`k`. The stated node and edge bounds follow for this
   binary tree. An edgeless conflict list terminates at the
   root with an empty certificate.

   Let :math:`J` be the surviving augmented boundary. Since
   every edge within a color is incident to :math:`T`, the
   original coloring is valid on :math:`J-T`. Apply the
   conditional-cover formula in
   :prf:ref:`cor-finite-design-clique-boundary-small-transversal`.
   For each subset :math:`U\subseteq T` omitted from an
   augmented cover, reject the choice if an edge has both
   endpoints in :math:`U`. Otherwise include the other pivots
   and every vertex in :math:`N_J(U)\setminus T`, then solve the
   induced residual graph by bipartite matching. Every
   feasible cover has one of these choices, and each
   completion is a cover. Taking the least cardinality and
   recovering the private clique covers gives an exact
   result.

The excluded-pivot states can share an incidence pass
for their matching quotes. Let :math:`R=2^{|T|}` and let
:math:`e_0` be the edge count of :math:`J-T`, which is
the entire residual from the choice :math:`U=\varnothing`.
Once pivot neighbor masks are available, each additional
state can form its forced-neighbor mask by union with a
single new pivot's mask. This takes :math:`R-1` mask unions.
A residual with vertices in only one color has no edges.
All other residual edge counts can be obtained in one
traversal of the body by checking each edge against at
most :math:`R` induced vertex sets. For masks fitting a
machine word, this adds at most :math:`Re_0` membership
tests to the body scan. After counting, reserve the output
and setup work for all viable branches and sum the matching
bounds for their nonempty graphs. Only start the branch
solves if that sum and the reconstruction reserve fit the
remaining allowance. With discovery charged to existing
preparation work, exhaustion of the discovery credit or
refusal of the branch quote leaves the original solve
allowance available.

The absence certificate depends on the supplied coloring.
For example, when the surviving original boundary is
disconnected, flipping a component's colors can change
the set of same-color added edges.

For the work replays below, label :math:`L_i,R_i` by
:math:`i,17+i`. Number the private cliques next in
increasing index order, placing the triangle before the
four-clique at each index. Assign a triangle with an ordered
port pair :math:`(u,v)` the port list :math:`(u,v,u)` in
private label order. The unchanged four-cliques use the lists
:math:`(L_i,R_i,L_i,R_i)`. List crossing edges in lexicographic
order, then for each clique list its internal edges
lexicographically and its spokes in private label order.
In the seeded replay apply the shuffled numeric label list
after constructing the graph.

In the 34-hub example of
:prf:ref:`cor-finite-design-clique-port-augmented-boundary`,
replace only the triangle port pairs at indices two, four,
six, and eight by
:math:`(L_2,L_3),(L_3,L_4),(R_2,R_3),(R_4,R_5)`.
The four-cliques still restore the missing crossing matching.
The surviving
crossing graph after singleton selection is :math:`K_{16,16}`.
On the left there is a conflict path of length two, and on
the right there are two disjoint conflict edges. Together
they require three conditioning vertices, for example
:math:`\{L_3,R_2,R_4\}`. Every cover selects a complete shore of
:math:`K_{16,16}`. Selecting the right shore and :math:`L_3`
costs seventeen, and selecting the complete left shore
requires at least two right vertices. Adding the two
singletons and the private baseline of 85 gives tight
cover size 104. The unchanged demand-three dual certifies
the optimality of assigning :math:`3/2` to all 153 blocks.
The additional budget is :math:`153+104=257` and the total row
count is 1,481.

A second variant replaces the triangle port pairs at indices
two, four, six, eight, and ten by
:math:`(L_2,L_3),(L_3,L_4),(L_4,L_5),(L_5,L_6),(L_6,L_2)`,
respectively, in the same private vertex order. Every
four-clique keeps its original ports. This cycle requires three
conditioning vertices even though its maximum matching
has size two. The crossing graph still has a perfect
matching of size sixteen, and its whole left shore also
covers the five added edges. With the two singleton ports
and the private baseline, the tight cover size is 103.
The additional budget is 256 and the total row count is
1,480.

The PyTorch-BSF candidate
``c14c5639759a3d4a3ca555a74754e2116bdb165d``
used respectively 2,145 and 2,144 discovery units for the
two-shore example, and 2,160 and 2,156 for the five-cycle
example, under the original order and ``Random(3)``
relabeling. Both used a discovery cap of 2,176.
The two-shore example returned 1,481 rows at allowance
257 and certified infeasibility at 256. The five-cycle
example returned 1,480 rows at 256 and certified
infeasibility at 255. In both label orders the preceding
two-vertex candidate reached its work limit at both
allowances. The preceding bipartite, one-vertex, and
two-vertex control runs kept their earlier witnesses
and solve debits.


.. prf:corollary:: Disjoint conflict edges as conditioning certificates
   :label: cor-finite-design-clique-boundary-disjoint-conflicts

   In the setting of
   :prf:ref:`cor-finite-design-clique-boundary-bounded-conflicts`,
   suppose there are :math:`k` pairwise vertex-disjoint conflict
   edges. A conflict cover of size :math:`k` exists exactly
   when a choice of one endpoint per edge meets every conflict.
   It can be found or ruled out by testing at most :math:`2^k`
   endpoint lists. If no endpoint list works, the conflict
   cover number exceeds :math:`k`.

   After finding the conditioning set, one need only build the
   independent subsets of its vertices as excluded sets.
   If the conditioning vertices split into two parts of sizes
   :math:`a,b` and every crossing pair is an edge, then there
   are at most :math:`2^a+2^b-1` compatible states. Equality
   holds when each part has no internal edges.

.. prf:proof::

   Disjointness forces a distinct selected vertex on each of
   the :math:`k` edges. At cardinality :math:`k` this uses
   the entire cover, with one endpoint per edge. Conversely,
   an endpoint list meeting all conflicts is a cover of the
   stated size. The direct tests can stop as soon as an unmet
   conflict proves the current list insufficient.

   Start with the empty excluded set. Process selected
   conditioning vertices one by one, retaining the previous
   states. Extend a state with a new excluded vertex exactly
   when it is absent from the neighbor set of the previously
   excluded vertices. This adds precisely the independent
   subsets containing that new vertex, each once. With the
   neighbor set stored as a mask, each attempted extension uses
   one intersection test and each successful extension uses
   one union. If all crossing edges between the two parts
   are present, every independent set lies in one part.
   The empty set is counted in both parts and is stored once.
   The remaining bipartite cover solve for each compatible
   state is the one in
   :prf:ref:`cor-finite-design-clique-boundary-small-transversal`.

A greedy packing can supply the disjoint edges in one
conflict-list pass. When fewer than four edges are found
it gives no four-edge certificate, even if the conflict
cover number is four. For instance, a five-cycle together
with a disjoint edge has cover number four and no matching
of size four. A package implementation may also require
a specific distribution of the packed edges across the
two colors and may decline when its discovery or matching
quote does not fit.

For a four-vertex example continue the 34-hub construction
of :prf:ref:`cor-finite-design-clique-port-augmented-boundary`.
Replace the triangular port pairs at indices two, four,
six, and eight by
:math:`(L_2,L_3),(L_4,L_5),(R_2,R_3),(R_4,R_5)`.
Use the same rule for ordering triangle ports and keep
the four-cliques unchanged. After deleting
the singleton ports :math:`L_0,R_1`, the bipartite crossing
part is :math:`K_{16,16}`, and the four added conflicts
are disjoint with two per shore. Every cover contains
a whole shore and at least two vertices on the other
shore. Selecting either full shore and two vertices
that meet its opposite conflicts achieves that bound.
Adding the singleton ports gives boundary cost twenty,
and the private baseline 85 gives tight cover size 105.
The unchanged fractional certificate gives an exact
additional row budget of :math:`153+105=258`, with
1,482 rows in total.

A conditioning set choosing one endpoint per packed
conflict has two vertices on each shore. Each part of
this conditioning set is independent and every crossing
pair is adjacent, giving seven compatible states. The
all-included branch has a :math:`K_{14,14}` residual.
If any conditioning vertex is omitted, all vertices
of its opposite shore are forced, so that branch has
no residual edges. Only the all-included branch requires
matching. This saves condition bookkeeping as well as
the matching quotes for empty residuals.


The PyTorch-BSF candidate
``5a765bfdea2c35819141b701c829c20f1179fb3a``
used 2,157 discovery units of the 2,176-unit cap in both
label orders. Its actual cover debits were 14,519 in the
original labeling and 14,517 after ``Random(3)`` relabeling.
It returned 1,482 rows at allowance 258 and certified
infeasibility at 257. The preceding three-vertex candidate
reached the work limit at both allowances. The previously
accepted unconditioned and one-, two-, and three-vertex
cases retained their results, witnesses and work debits.

.. prf:proposition:: A two-port penalty from matching reachability
   :label: prop-finite-design-matching-reachability-two-port-cover

   Let the private graph have bipartite shores
   :math:`A=\{a_1,\ldots,a_m\}` and :math:`B=\{b_1,\ldots,b_m\}`,
   with perfect matching :math:`\{a_i b_i:1\le i\le m\}`.
   Counts are bits, all private prices and edge demands are one,
   and two distinct ports have bits :math:`p,q`. The first port
   meets a nonempty set :math:`S\subseteq A`, the second meets a
   nonempty set :math:`T\subseteq B`, and there are no other
   edges from private vertices to the outside.

   On the matching pairs draw an arc :math:`j\to i` for every
   private edge :math:`a_i b_j`. There is a positive private penalty
   at :math:`p=q=0` exactly when some :math:`i` with :math:`a_i\in S`
   can reach some :math:`j` with :math:`b_j\in T`, including a path
   of length zero.
   The other three private values are :math:`m`. At an uncovered
   pair the penalty is at most :math:`\min(|S|,|T|)`, and hence
   exactly one if either attachment has size one and the reachability
   obstruction holds.

.. prf:proof::

   The matching gives a lower bound of :math:`m` and either
   shore attains it. In a private cover of size :math:`m`, each
   matched pair has exactly one selected member. Let :math:`x_i=1`
   select :math:`a_i` and :math:`x_i=0` select :math:`b_i`.
   A private edge :math:`a_i b_j` requires :math:`x_j\le x_i`.
   If both ports are zero, :math:`S` prescribes ones and
   :math:`T` prescribes zeros. Propagation of the ones shows
   that a conflicting path prevents a minimum cover. Conversely,
   the reachable closure of the prescribed ones satisfies every
   implication and avoids all prescribed zeros when no such path
   exists. Its bits reconstruct the minimum private cover.
   Given the matching, the reachability test and reconstruction
   take linear time in the number of private vertices and edges.

   When at least one port is selected, the appropriate whole
   shore contains the vertices forced by the other port. When
   both ports are zero, taking a whole shore and adding the forced
   vertices of the other shore proves the upper bound.

For unit-price ports in a network with upward-closed hard cover
constraints and otherwise nonincreasing private costs, a positive
penalty from this proposition can be replaced by an ordinary
edge between the two ports. If both are absent, adding one port
costs one and saves at least one private row. With independent
private interiors these repairs preserve the total optimum even
when ports are shared, by
:prf:ref:`prop-finite-design-positive-penalty-hardening`.
Reconstruct each private interior with a hardened edge by
choosing the shore that covers the attachment of an unselected port.
Either shore works when both ports are selected. If the reachability
obstruction is absent, the constant :math:`m` suffices and a single cover
containing both attachment sets works for every port state.

The reachability condition is necessary even for connected
interiors. On the path with edges :math:`a_0b_0,a_0b_1,a_1b_1`,
attachments :math:`S=\{a_0\}` and :math:`T=\{b_1\}` have
constant private cost two. Attaching an entire opposite shore to
each port of :math:`K_{2,2}` instead gives penalty two.

.. prf:example:: A nonbipartite two-port interior with two squares
   :label: ex-finite-design-two-square-two-port-cover

   All vertex prices and edge demands, including those on or
   between the ports, are one. Take two disjoint private copies
   of :math:`K_{2,2}`. The main square has shores :math:`A=\{a_0,a_1\}`
   and :math:`B=\{b_0,b_1\}`. The guard square has shores
   :math:`C=\{c_0,c_1\}` and :math:`D=\{d_0,d_1\}`.
   Join :math:`c_0` to :math:`a_0` and :math:`b_0`,
   and attach the two ports to :math:`a_0` and :math:`b_0`
   respectively. The three vertices :math:`c_0,a_0,b_0`
   form a private triangle.

   The guard square always costs at least two. Choosing its
   entire shore :math:`C` attains this bound and covers both
   coupling edges. Thus the private cost is exactly two plus the
   conditional cost of the main square. A cover of the main
   square of size two is one of its shores. Both forced main
   vertices at :math:`(p,q)=(0,0)` belong to different shores and thus
   require three selected main vertices. The four private values at
   :math:`00,01,10,11` are :math:`5,4,4,4`. A witness
   selects :math:`C\cup A` if the second port is selected,
   and :math:`C\cup B` if only the first is selected.
   At :math:`00` use :math:`C\cup A\cup\{b_0\}`.
   Both squares have disjoint perfect matchings. This gives a
   fractional optimum equal to half the vertex count whenever
   the original graph on the ports has a perfect matching.
   That matching and the private matchings yield the lower
   bound, which the all-half cover attains.

For binary covers, take a separate private graph with a known
minimum integer cover. Couple it to the main interior by edges
whose endpoint in the separate graph lies in that cover.
Selecting that cover meets all coupling edges and adds its
minimum integer price to the conditional optimum of the main
interior. Restricting any binary witness to the two original
private graphs proves the additive lower bound.


.. prf:corollary:: Two-port costs for two coupled even cycles
   :label: cor-finite-design-coupled-even-cycle-two-port-cover

   In a binary vertex cover with unit prices and demands, let
   the private interior consist of vertex-disjoint cycles
   :math:`C_{2m}` and :math:`C_{2k}`, where :math:`m,k\ge2`.
   Choose distinct vertices :math:`a,b` of the first cycle
   and a vertex :math:`g` of the second. The only edges between
   the cycles are :math:`ga,gb`. Two distinct ports with bits
   :math:`p,q` attach to :math:`a,b` respectively, with no other
   edges from private vertices to the exterior. The conditional
   private cost is

   .. math::

      m+k+\mathbf 1_{p=q=0}\,\mathbf 1_{a,b\text{ lie on opposite shores}}.

   In particular, adjacent attachments give a nonbipartite
   interior with a unit penalty. The smallest example is
   :prf:ref:`ex-finite-design-two-square-two-port-cover`.

.. prf:proof::

   Each private cycle contains a perfect matching, giving a
   lower bound of half its length for the number selected on
   that cycle. On :math:`C_{2m}`, a cover of size :math:`m`
   omits :math:`m` vertices. Each cyclic gap between consecutive
   omitted vertices is at least two, and the gaps sum to
   :math:`2m`. All gaps therefore equal two, so the only
   size-:math:`m` covers are the alternating shores.

   Choose the alternating shore of :math:`C_{2k}` that contains
   :math:`g` to achieve its lower bound and cover both coupling
   edges. In the first cycle, if exactly one port is unselected,
   take the shore containing its attachment. Starting there and
   selecting every other vertex reconstructs that shore. If both
   ports are selected, either shore works. If neither is
   selected, the cost on the first cycle is :math:`m` when
   both attachments lie on one shore. When they lie on opposite
   shores, a size-:math:`m` cover cannot contain both. Adding
   the missing attachment to either shore attains :math:`m+1`.
   If :math:`a,b` are adjacent, the edges :math:`ab,ag,bg` form
   a private triangle.

For interiors with opposite-shore attachments, replace each
private part by its constant :math:`m+k` and an ordinary unit
edge between its ports. By
:prf:ref:`prop-finite-design-positive-penalty-hardening`,
the optimum is preserved with unit-price ports and disjoint
private interiors, even when ports are shared. If the exterior
graph including these edges is bipartite, a matching gives the
minimum cardinality exterior cover. Recover each removed
interior from the selected ports as above.


.. prf:proposition:: Hardening both signs of a monotone two-port table
   :label: prop-finite-design-signed-two-port-hardening

   Consider port bits with an upward-closed hard feasible
   family and an affine port objective with coordinate
   prices :math:`w_i`. Add a finite collection of two-port
   cost tables on distinct ports, each with four finite
   entries nonincreasing in both bits. For a table
   :math:`f(p,q)`, put

   .. math::

      B=f(1,1),\quad
      a=f(0,1)-B,\quad b=f(1,0)-B,\quad
      h=f(0,0)+B-f(0,1)-f(1,0).

   The following constraints can be imposed simultaneously
   while preserving the minimum.

   * If :math:`h>0`, impose :math:`p+q\ge1` whenever
     :math:`w_p\le a+h` or :math:`w_q\le b+h`.
   * If :math:`h<0`, impose :math:`p\ge q` whenever
     :math:`w_p\le a`, and impose :math:`q\ge p` whenever
     :math:`w_q\le b`. When both hold, the ports can be
     identified.

   On the imposed constraints each corresponding table
   becomes affine. Tables with :math:`h=0` are already
   affine. The same replacements preserve the real minimum
   on the unit box if the original real hard feasible set
   is nonempty, closed, and upward-closed and each table is
   replaced by its own convex envelope. The envelopes are
   added before optimizing.

.. prf:proof::

   Write :math:`u=1-p,v=1-q`. For :math:`h\ge0` the
   envelope is :math:`B+au+bv+h(u+v-1)_+`. If
   :math:`h<0`, put :math:`s=-h`. Monotonicity at the
   two sides incident to :math:`00` gives :math:`a,b\ge s`,
   and the envelope is

   .. math::

      B+(a-s)u+(b-s)v+s\max\{u,v\}.

   Each displayed function is convex and agrees with the
   table at the corners. The first is affine on each triangle
   cut by :math:`p+q=1`; the second on each triangle cut by
   :math:`p=q`. A convex function bounded by the table at
   the corners is bounded by their affine interpolation on
   each triangle, which proves the envelope claims. All
   these functions are nonincreasing in both ports.

   If :math:`p+q<1`, repairing at :math:`p` raises
   it to :math:`1-q` and saves :math:`a+h` on that
   table per unit of increase. The repair at :math:`q`
   is symmetric. The hinge is zero when the constraint
   holds. For a negative interaction, while :math:`p<q`
   the maximum in the second envelope is :math:`u`. Raising
   :math:`p` to :math:`q` saves :math:`a` per unit,
   and likewise raising :math:`q` to :math:`p` when
   :math:`q<p` saves :math:`b` per unit. Each imposed
   inequality selects one affine piece of the envelope.
   The stated price bound pays for the coordinate increase.
   Other tables can only decrease and the original hard
   constraints remain feasible.

   Impose the cover edges first. Their repairs only
   increase coordinates, so a covered edge remains covered.
   Then repair the order constraints, which can become
   violated again after an increase at a different port.
   Every such update strictly increases a coordinate and
   copies the value of another port. Even for real ports,
   only the finite set of values present at the start of
   the order repairs can occur. Thus the repairs terminate.
   Starting from an optimizer produces a point with no
   greater cost satisfying all the replacements. On their
   feasible set the retained affine terms agree with the
   original tables or envelopes, which gives equality of
   the minima.

.. prf:corollary:: An unweighted quotient for integer tables at unit prices
   :label: cor-finite-design-signed-two-port-cover-quotient

   Suppose the initial binary port constraints are ordinary
   positive cover edges, the port prices are all one, and
   all the monotone two-port tables have integer entries.
   Positive interactions give ordinary cover edges, all
   negative interactions give port identifications, and
   zero interactions give affine costs. After the
   identifications, each class of ports with positive
   adjusted price has price one. Selecting classes with
   nonpositive price and classes with an internal cover
   edge reduces the problem to an unweighted vertex cover
   on the remaining quotient graph plus a constant.

.. prf:proof::

   If :math:`h>0`, its integer value is at least one.
   If :math:`h<0`, then :math:`a,b\ge -h\ge1`.
   Hence all indicated replacements are eligible. A class
   of :math:`k` ports comes from a connected component of
   the graph of negative interactions and has at least
   :math:`k-1` negative tables internal to the class.
   Each such table gives a decrease of
   :math:`f(0,0)-f(1,1)=a+b+h\ge1` when selecting the
   class. The other affine terms from tables have
   nonpositive slopes in each selected bit. Added to the
   original price :math:`k`, they leave an integer price
   of at most one. Cover constraints between classes are
   upward-closed, so selecting a class of nonpositive
   price cannot increase the minimum. An internal edge
   requires its class to be selected. Removing these
   classes and their incident edges leaves only unit
   prices and ordinary cover edges. Lifting the quotient
   solution sets all members of each class to its bit.

For example, a single private degree-two vertex with unit
price and two distinct neighbors has table
:math:`(1,1,1,0)`. The two ports can be identified, with
constant one and adjusted price one. For nonadjacent ports
this recovers the usual degree-two vertex-cover folding
described in :cite:t:`akiba2016vertexcover`. If a private
component had an exact table, choosing a private optimizer
at the lifted port state reconstructs its contribution.


.. prf:proposition:: Hardening a signed reward for an uncovered port set
   :label: prop-finite-design-signed-uncovered-set-hardening

   Under the upward-closed feasibility assumptions of
   :prf:ref:`prop-finite-design-signed-two-port-hardening`,
   consider a finite family of set terms of the form

   .. math::

      B_S+\sum_{i\in S}a_i(1-x_i)
       +h_S\mathbf 1_{x(S)=0},

   where :math:`S` is nonempty, its variables are bits,
   and :math:`a_i\ge\max(0,-h_S)` for each member.
   When :math:`h_S>0`, impose :math:`x(S)\ge1`
   if some member :math:`i` has :math:`w_i\le a_i+h_S`.
   When :math:`h_S<0`, each member :math:`i` with
   :math:`w_i\le a_i` can be required to satisfy
   :math:`x_i\ge x_j` for every :math:`j\in S`.
   All these replacements preserve the minimum
   simultaneously and make the affected terms affine.
   They also preserve the real minimum when every term
   is replaced by its own convex envelope on the unit box
   and the original real hard feasibility is closed and
   upward-closed.

.. prf:proof::

   The convex envelope of the indicator term times its
   coefficient is

   .. math::

      \begin{cases}
        h_S(1-x(S))_+, & h_S\ge0,\\
        h_S(1-\max_{i\in S}x_i), & h_S<0 .
      \end{cases}

   For the first formula, the region :math:`x(S)\le1`
   is the simplex generated by zero and the unit vectors.
   The region :math:`x(S)\ge1` is generated by the nonzero
   binary vectors. A point with two fractional entries
   can vary them oppositely and cannot be a vertex, and
   a point with one fractional entry has slack in the sum
   constraint and can vary that entry. For the second
   formula, choose a common uniform threshold in the unit
   interval and select exactly the coordinates above it.
   The expected bits are :math:`x_i`, and the probability
   of an empty selection is :math:`1-\max_i x_i`.
   These convex combinations give the stated upper bounds
   on any convex extension bounded by the corner costs.
   The displayed functions are themselves convex and
   agree at the corners. Adding affine terms preserves
   the envelopes. The assumptions on the coefficients
   make the resulting functions nonincreasing in all
   coordinates.

   For an uncovered positive set, increase a permitted
   member by :math:`1-x(S)`. This costs at most the
   decrease from its affine term and the removed
   penalty. For a negative set, if a funded member is
   below the current maximum, raise it to that maximum.
   The maximum is unchanged and the affine term pays
   for the increase. Other terms are nonincreasing
   under these repairs. First repair all positive sets,
   which remain covered even during order repairs.
   Then repeatedly raise any lower member required to
   reach a set maximum. Only values from the start of
   this second stage are copied, so all strict increases
   terminate in finitely many steps. On an imposed cover
   the first penalty vanishes. On an imposed order
   constraint the negative term uses the funded member
   as its maximum, giving an affine expression. The same
   repairs use only bits when started at an integer
   optimizer. Optimizing with the new constraints and
   affine expressions therefore preserves both minima.

.. prf:corollary:: Unweighted cover after identifying integer port sets
   :label: cor-finite-design-signed-set-cover-quotient

   Suppose the hard constraints are positive cover sets,
   all port prices are one, and all coefficients of the
   set terms are integers. Each strictly negative term
   can identify all of its ports. Each strictly positive
   term can add a cover set. After identifying the classes,
   selecting all nonpositive-price classes and removing the
   sets they meet leaves an unweighted cover problem on
   the remaining classes.

.. prf:proof::

   All stated replacements are funded by the integer
   coefficients. A negative term on :math:`S` decreases
   the adjusted price of its class by
   :math:`\sum_{i\in S}a_i+h_S\ge |S|-1`.
   If a class has :math:`k` ports, the negative sets
   inside it connect all :math:`k`. Replacing each such
   set by any tree on its members gives a connected
   multigraph with at least :math:`k-1` edges counted
   with multiplicity. Thus the sum of the decreases
   from negative terms is at least :math:`k-1`. The
   other affine terms can only decrease the price
   further. Each class costs at most one, and any
   positive price is exactly one. Selecting a class
   with nonpositive price cannot violate a cover
   constraint. In the remaining binary problem, a
   cover set only needs one selected class even if some
   of its ports were identified. Singleton sets simply
   force their surviving classes.

An exact private graph example has a hub of price
:math:`s>0` and one private leaf of price :math:`a_i\ge s`
for each port :math:`i`. Each leaf joins the hub to its own
port by a two-edge path of unit demands. At fixed real port
counts in the unit box, give the hub count
:math:`\max_i x_i` and the leaves counts :math:`1-x_i`.
For the lower bound, choose a port :math:`j` of maximal
count and denote the hub and leaf counts by :math:`z,y_i`.
Using :math:`y_i\ge1-x_i` and :math:`z+y_j\ge1` gives

.. math::

   sz+\sum_i a_i y_i
   =s(z+y_j)+(a_j-s)y_j+\sum_{i\ne j}a_i y_i
   \ \ge\ s x_j+\sum_i a_i(1-x_i).

The stated witness attains the bound, which is the negative
envelope :math:`s+\sum_i a_i(1-x_i)-s(1-\max_i x_i)`.
The witness is integral at binary ports.
With unit prices, all ports of this component can be
identified, leaving private constant one and total adjusted
class price one, irrespective of the number of ports.


.. prf:proposition:: Completion rules for monotone submodular child costs
   :label: prop-finite-design-symmetric-completion-rounding

   Let :math:`V` be a finite
   set of unit-price ports, and
   let :math:`f` be a finite
   integer-valued, nonincreasing
   submodular function on all
   subsets of :math:`V`.
   For :math:`i\notin A`
   put

   .. math::

      \Delta_i(A)=f(A)-f(A\cup\{i\}).

   An inclusion-minimal
   :math:`A\subseteq V\setminus\{i\}`
   with :math:`\Delta_i(A)>0`
   gives the rule that selecting
   all of :math:`A` requires
   selecting :math:`i`.
   The closed sets for these
   rules are exactly the closed
   sets for the following
   completion rules. For each
   minimal trigger :math:`A`
   of :math:`i` include the set
   :math:`T=A\cup\{i\}`, and
   require selection of the last
   vertex whenever all other
   vertices of :math:`T` are
   selected. Conversely every
   family of such completion
   rules is realized by a sum
   of positive unit-price
   private star costs.

   Write :math:`\operatorname{cl}(S)`
   for the least closed superset
   of :math:`S`, and put
   :math:`F(S)=|S|+f(S)`.
   Then :math:`F(\operatorname{cl}(S))\le F(S)`.
   In particular any additional
   upward-closed hard feasibility
   is preserved by closure,
   and minimizing over feasible
   closed sets preserves the
   optimum. On a closed set
   each absent vertex has zero
   child gain. On the lattice
   of all closed sets,
   :math:`F` is submodular
   with meet intersection and
   join closure of union.

.. prf:proof::

   A gain :math:`\Delta_i`
   is nondecreasing as its
   conditioning set grows, by
   submodularity of :math:`f`.
   Thus a set with a positive
   gain contains a minimal
   trigger. Suppose :math:`A`
   is such a trigger for
   :math:`i`, and take
   :math:`j\in A`. With
   :math:`B=A\setminus\{j\}`
   the two mixed differences
   satisfy

   .. math::

      \Delta_j(B\cup\{i\})-\Delta_j(B)
       =\Delta_i(A)-\Delta_i(B)>0.

   Here :math:`\Delta_i(B)=0`
   by minimality and
   :math:`\Delta_j(B)\ge0`
   by monotonicity. Thus
   selecting every vertex of
   :math:`T` except :math:`j`
   implies a positive gain
   from adding :math:`j`,
   and requires it by some
   minimal trigger. This gives
   all completions on :math:`T`,
   including the original one
   for :math:`i`. When
   :math:`A=\varnothing`,
   the completion on the
   singleton is the original
   rule. Adding the symmetric
   completions therefore leaves
   the closed sets unchanged.

   Conversely attach one
   private unit-price vertex
   to all ports in each
   nonempty :math:`T`.
   It must be selected if
   any neighboring port is
   omitted and can be
   omitted otherwise. Its
   child cost is
   :math:`1-\mathbf 1_{T\subseteq S}`.
   This is nonincreasing
   and submodular. Its unit
   gain is triggered by
   selecting all the other
   vertices of :math:`T`,
   so their sum gives exactly
   the stated completion
   rules on closed sets.

   Starting from :math:`S`,
   add any triggered vertex
   not yet selected. Every
   addition is required in
   every closed superset of
   the current set, so the
   resulting closed set is
   the least one containing
   :math:`S`. A positive
   integer gain is at least
   one and pays for the unit
   addition, proving the
   cost and feasibility
   claims. The same trigger
   characterization shows
   that all absent vertices
   at a closed set have
   gain zero.

   Intersections of closed sets
   are closed, and closure
   of union is their least
   closed common superset.
   For closed :math:`U,V`,
   ordinary submodularity of
   :math:`F` on the Boolean
   cube gives

   .. math::

      F(U)+F(V)
      \ge F(U\cap V)+F(U\cup V)
      \ge F(U\cap V)+F(\operatorname{cl}(U\cup V)).

   This is a statement on
   the entire closed-set
   lattice. An additional
   hard family can restrict
   the feasible closed sets
   without preserving their
   meets.

A private star on
:math:`n\ge3` ports is
an obstruction to further
simplification. Its child
cost is one except at the
full set, where it is zero.
Its closed sets are the
full set and all subsets
of size at most :math:`n-2`.
On this domain every pair
of coordinates takes all
four joint values, as
witnessed by the empty set,
the two singletons, and
the full set. Thus fixing
bits or identifying equal
or complementary bits
does not shorten the
domain. An affine cost
agreeing with the star on
the empty set and every
singleton would be constant,
so it cannot also give the
full-set cost. The zero
one-coordinate gains on
closed sets therefore do
not eliminate the gain
from selecting several
ports together.

For distinct ports
:math:`a,b,c`, take the
closed states
:math:`V\setminus\{a,b\}`,
:math:`V\setminus\{a,c\}`,
and :math:`V`. Their
coordinatewise majority
is :math:`V\setminus\{a\}`,
which is not closed.
Majority commutes with
coordinate flips. The
finite support of a hard
cut representation is
closed under meet and
join, also after projecting
auxiliary cut vertices,
as in
:prf:ref:`prop-finite-design-signed-hamming-cut-extension`.
It must therefore be
majority-closed in its
chosen polarities. No
polarity can consequently
implement this closed-set
domain by hard cut
constraints. The original
star term still has a
cut representation on
all port states, using
its one private vertex.



.. prf:corollary:: Completion in an incidence forest is linear span
   :label: cor-finite-design-acyclic-completion-span

   Consider the completion rules of
   :prf:ref:`prop-finite-design-symmetric-completion-rounding`
   with explicit nonempty sets
   :math:`T\subseteq V`. Suppose
   their bipartite incidence graph,
   with vertices for both variables
   and checks, is a forest.
   Let :math:`R` be the span
   over :math:`\mathbb F_2`
   of the check vectors
   :math:`\mathbf 1_T`, and write
   :math:`v_i` for the image
   of the coordinate vector
   :math:`e_i` in
   :math:`\mathbb F_2^V/R`.
   Then for every initial set
   :math:`S\subseteq V`,

   .. math::

      \operatorname{cl}(S)
       =\left\{i:v_i\in
          \operatorname{span}\{v_j:j\in S\}\right\}.

   In particular this is the
   closure of a binary matroid.

.. prf:proof::

   For each check the images
   satisfy
   :math:`\sum_{i\in T}v_i=0`.
   If every coordinate but
   one in :math:`T` is
   already in the span,
   that last coordinate also
   belongs to it. Induction
   on the completions gives
   containment in the span
   closure.

   For the reverse inclusion
   put :math:`C=\operatorname{cl}(S)`
   and :math:`U=V\setminus C`.
   Project the check vectors
   onto the remaining coordinates
   :math:`U` and discard the
   zero rows. Every surviving
   check has at least two
   unknown variables, since
   the completion process
   has stopped. Its incidence
   graph is still a forest.

   Take any nonempty selection
   of surviving rows and its
   incidence subgraph on the
   selected checks and all
   their neighbors in
   :math:`U`. Each component
   has an edge and is a tree.
   It has at least two leaves,
   all on the variable side
   because the selected checks
   retain degree at least two.
   Each such leaf coordinate
   appears in just one selected
   row, so it remains nonzero
   in their sum. Consequently
   no linear combination of
   the projected rows can
   be a singleton on
   :math:`U`.

   If an :math:`i\in U`
   belonged to the span
   closure of :math:`S`,
   then :math:`e_i` would lie
   in :math:`R` plus the
   span of the original
   coordinate vectors on
   :math:`S`. Projecting
   this relation onto
   :math:`U` would express
   the singleton :math:`i`
   as a combination of the
   surviving rows, which
   is impossible.

For a fixed initial set the
same argument applies if
the residual incidence graph
is a forest, even when the
original graph has cycles.
The proof also works over
any field with arbitrary
nonzero coefficients at
the check incidences. A
completion then uses the
nonzero coefficient of
the last variable, and
a leaf still contributes
one nonzero summand.
For an explicit check
family, the closure can
be evaluated by keeping
the number of unknown
neighbors per check and
queuing those whose
counts reach one. Each
known variable updates
its incidences once,
and each triggered
check can be scanned
once to retrieve its
last unknown variable.
This evaluates closure
with linear incidence
work. The identification
with span concerns the
closure operation.

Cycles can obstruct both
span completeness and
matroid exchange. Use
the checks

.. math::

   \{a,u,x_1\},\qquad
   \{b,u,x_2\},\qquad
   \{x_1,x_2,y\}.

For :math:`S=\{a,b\}`
all checks have at least
two unknowns, so
:math:`\operatorname{cl}(S)=S`.
The binary sum of the
three check vectors is
:math:`e_a+e_b+e_y`.
Thus :math:`v_y` is
already in the span
of :math:`v_a,v_b` but
:math:`y` is not inferred
by completion. Adding
:math:`u` to :math:`S`
lets completion infer
:math:`x_1,x_2` and then
:math:`y`. Adding only
:math:`y` leaves all checks
with two unknowns and
does not infer :math:`u`.
This violates the exchange
property for matroid
closure.



.. prf:corollary:: One-cycle completion by a binary row sum
   :label: cor-finite-design-unicyclic-completion-span

   In the binary setting of
   :prf:ref:`cor-finite-design-acyclic-completion-span`,
   first perform ordinary
   completion from an initial
   set :math:`S`. Delete the
   known columns from the
   incidence graph and discard
   empty check rows. Every
   surviving check has at
   least two incident unknown
   columns.

   In a residual component
   with exactly one cycle,
   a binary row sum supported
   on a single column exists
   if and only if exactly one
   off-cycle edge is incident
   to a check on that cycle.
   In that case summing the
   cycle checks infers the
   column at the other end
   of that edge. After inferring
   this column and completing
   again, descendants of this
   component need no further
   binary row-sum step.

   Consequently, if every
   residual component has
   at most one cycle, one
   batch of these cycle
   inferences followed by
   completion computes the
   binary span closure.

.. prf:proof::

   A proposed singleton row
   sum selects some checks.
   Take their incidence
   subgraph, retaining every
   edge from each selected
   check to its unknown
   columns. A column is
   nonzero in the row
   sum exactly when its
   degree in this subgraph
   is odd. If the subgraph
   has no cycle, its
   nonempty components
   each have at least two
   variable leaves by the
   forest argument of
   :prf:ref:`cor-finite-design-acyclic-completion-span`.
   Hence any singleton
   row sum in the one-cycle
   component must select
   all its cycle checks.

   Every off-cycle edge
   from a cycle check is
   now present. Such edges
   lead into distinct tree
   branches. Each branch
   reached in the selected
   subgraph has a variable
   leaf off the cycle:
   take a vertex of maximal
   distance from the cycle
   in that branch, using
   the fact that a selected
   check has degree at
   least two. The leaves
   of distinct branches
   give distinct odd
   columns. Thus there can
   be at most one off-cycle
   edge from a cycle check.

   Suppose there are no
   such edges. If at least
   two off-cycle branches
   from cycle columns are
   selected, they already
   give two variable leaves.
   If exactly one such branch
   is selected, it gives a
   leaf and its root cycle
   column has odd degree
   three in the selected
   subgraph. If no branch
   is selected, the cycle
   itself contributes zero
   over :math:`\mathbb F_2`.
   Any disjoint component
   of selected rows off
   the cycle would be a
   forest and contribute
   at least two odd
   columns. This excludes
   a singleton in all
   cases with zero check
   attachments.

   If there is exactly
   one off-cycle edge from
   a cycle check, select
   just the cycle checks.
   Each cycle column then
   occurs twice, and the
   neighbor off the cycle
   occurs once. The row
   sum infers exactly that
   neighbor. Deleting
   it removes the only
   off-cycle edge from
   any cycle check. Further
   completion only deletes
   incidence vertices and
   edges. Each surviving
   component is a forest,
   or retains the same
   cycle with zero off-cycle
   edges from its checks.
   Neither has a singleton
   row sum at the next
   completion fixed point.

   All columns inferred by
   these operations lie in
   the span closure of
   :math:`S`. For an inferred
   residual singleton, the
   corresponding original row
   sum differs from it only
   on already known columns,
   so it certifies span
   membership. Distinct
   residual components have
   disjoint column sets.
   After the batch and
   subsequent completion,
   there is no singleton
   in any component's row
   span, hence none in
   their sum. Projecting
   off the final known
   set as in the forest
   proof shows that no
   remaining column belongs
   to the span closure.

The criterion concerns the number of
extra cycle steps. A component may
already have several singleton row
sums, with ordinary completion
inferring the others after the
designated neighbor is known.
The cycles can be located by
discarding leaves in the first
residual incidence graph. Thus this
evaluates closure on the given
check family with linear incidence
work.

For example, checks
:math:`\{a,b\}` and
:math:`\{a,b,c\}` have
a four-edge incidence cycle
and one pendant column
:math:`c` at the second
check. From an empty
initial set ordinary
completion infers nothing,
while the binary row sum
infers :math:`c`.
After adding it,
ordinary completion
stops again. Neither
:math:`a` nor :math:`b`
belongs to the binary
span closure of the
empty set.



.. prf:proposition:: Binary span closure with bounded incidence cycle rank
   :label: prop-finite-design-cycle-rank-completion-span

   Let :math:`V` be a finite
   variable set, with any finite
   family of nonempty subsets
   of :math:`V` as binary checks.
   Their incidence graph may
   have cycles. From an initial
   known set :math:`S\subseteq V`,
   apply the ordinary rules of
   :prf:ref:`prop-finite-design-symmetric-completion-rounding`.
   Keep only the remaining
   unknown columns and discard
   empty rows. Let
   :math:`N` and :math:`I`
   count vertices and edges of
   this residual incidence
   graph, and let :math:`k`
   be its cycle rank, the
   number of edges outside a
   spanning forest. The
   additional binary span
   inferences can be computed in
   :math:`O((k+1)^2(N+I))`
   field operations, with
   linear graph work.

.. prf:proof::

   The columns already known
   by ordinary completion
   belong to the span closure
   from :math:`S`. Adding
   them to the initial set
   does not change that span.
   In the residual system
   :math:`A x=0`, an unknown
   column :math:`i` is in
   the desired span exactly
   when :math:`e_i` belongs to
   the row span of :math:`A`.
   Equivalently, every solution
   has :math:`x_i=0`. This
   follows from orthogonality
   of the kernel and the
   row span. Restricting the
   matrix to unknown columns
   implements the quotient
   by the already known
   coordinate vectors.

   Choose a spanning forest
   of the residual incidence
   graph. For every edge
   outside it put its column
   endpoint into a boundary
   set :math:`B`, removing
   duplicates. There are
   :math:`b=|B|\le k`
   such columns. Deleting
   them leaves a forest.
   Write their values as
   parameters :math:`z`, and
   transfer their contributions
   to the right sides of the
   remaining rows. These
   right sides are homogeneous
   linear forms in :math:`z`.

   In the forest, solve
   each row with one
   remaining column for
   that variable as a
   form in :math:`z`.
   Substitute this form in
   all its other rows and
   delete the solved column.
   A row with no remaining
   column gives an equation
   in :math:`z`. Collect
   all such equations in
   a system :math:`H z=0`.
   The transformations
   preserve the solutions
   together with the recorded
   formula for each solved
   variable.

   After these operations,
   every remaining row has
   degree at least two
   in a forest. In any
   nonempty row combination,
   the selected-check
   subgraph has at least
   two variable leaves
   in each component.
   The leaf coordinates
   cannot cancel, as in
   :prf:ref:`cor-finite-design-acyclic-completion-span`.
   Hence the remaining rows
   are linearly independent
   and their row span
   contains no singleton.
   Full row rank means
   that for every
   :math:`z` satisfying
   :math:`H z=0` the
   remaining equations
   have a solution with
   their prescribed right
   sides. Moreover, each
   remaining coordinate
   can take both binary
   values for this fixed
   :math:`z`: because its
   coordinate vector is
   outside the row span,
   some kernel vector
   toggles that coordinate
   in any solution.

   Thus no remaining
   column is forced zero.
   Each boundary or solved
   variable is a recorded
   linear form on
   :math:`z`. It vanishes
   for every allowed
   :math:`z` if and
   only if the form
   belongs to the row
   span of :math:`H`.
   These are exactly the
   remaining binary span
   inferences.

   Computing the forest
   and maintaining the
   degree-one queue
   take linear graph
   work. Each incidence
   participates in at
   most one substitution
   of a form of length
   :math:`b`. With
   Gaussian elimination
   on the boundary,
   each collected equation
   or membership query
   takes at most
   :math:`O((b+1)^2)`
   field operations.
   There are at most
   :math:`N` equations
   and queries up to
   a constant factor.
   Consequently
   :math:`O((b+1)(N+I)+(b+1)^2N)`
   field operations suffice,
   giving the stated bound.

For example, consider the
checks :math:`\{a,b\}`,
:math:`\{a,b,c\}`,
:math:`\{c,d\}`, and
:math:`\{a,d\}` from
an empty known set.
Ordinary completion
cannot start and the
incidence cycle rank
is two. In the spanning
tree omit the incidences
of :math:`a` in the
second check and
:math:`c` in the third,
giving boundary
:math:`\{a,c\}`.
The forest rows express
:math:`b=z_a` and
:math:`d=z_c`; the
remaining empty rows
give :math:`z_c=0`
and :math:`z_c+z_a=0`.
Thus all four columns
are inferred. The
algorithm computes
span closure for the
specified checks.



.. prf:corollary:: A matching certificate from a cover for uniform residual demands
   :label: cor-finite-design-saturated-uniform-cover-certificate

   In a finite graph :math:`H`, give each edge the same
   integer residual demand :math:`d\ge1` and each vertex a
   positive rational row price :math:`w_v`. For a vertex
   cover :math:`C`, consider the allocation of :math:`d`
   increments at its vertices and zero at all other vertices.
   This allocation minimizes the real price if and only if
   the crossing edges admit nonnegative weights whose incident
   sums equal :math:`w_v` on :math:`C` and are at most
   :math:`w_v` on its complement. Equivalently,

   .. math::

      w(S)\le w(N_H(S)\setminus C)
         \qquad\text{for every }S\subseteq C.

   For :math:`d\ge2` this also characterizes optimality
   among integer allocations. At unit prices the crossing
   certificate is a matching saturating every vertex of
   :math:`C`.

.. prf:proof::

   Connect a flow source to :math:`C` and its complement
   to a sink, using the vertex prices as capacities.
   Direct the crossing edges toward the complement, with
   capacities larger than :math:`w(C)`. A flow of value
   :math:`w(C)` supplies the stated weights. A cut of
   smaller capacity cannot cross a large-capacity edge.
   If :math:`S` is the part of :math:`C` on the source
   side, the cheapest such cut contains exactly its neighbors
   in the complement on that side. Its capacity is
   :math:`w(C\setminus S)+w(N_H(S)\setminus C)`.
   The max-flow min-cut theorem gives the equivalence with
   the inequalities, and integral flow at unit prices gives
   the matching.

   Multiply each crossing demand by its flow weight and sum.
   No vertex is charged more than its price, so every feasible
   allocation costs at least :math:`d\,w(C)`. The proposed
   allocation attains that bound.

   If some :math:`S` violates its inequality, lower the
   counts on :math:`S` by :math:`\delta` and raise the
   counts on :math:`N_H(S)\setminus C` by :math:`\delta`,
   with :math:`0<\delta\le d/2`. Edges inside the cover
   retain two counts of at least :math:`d/2`. Every
   crossing edge either keeps a cover count of :math:`d`
   or has its decrease at the cover endpoint compensated
   at the other endpoint. Thus the change is feasible and
   reduces the price by
   :math:`\delta\bigl(w(S)-w(N_H(S)\setminus C)\bigr)`.
   Taking :math:`\delta=1` proves the integer claim
   for :math:`d\ge2`.

For example, add the edge between the two vertices on the
short side of :math:`K_{2,3}`. With unit prices those two
vertices cover the graph and can be matched to two vertices
on the other side, so the least residual price is
:math:`2d`. The matching certificate permits an unmatched
vertex. For demand one on a triangle, every two-vertex cover
has integer price two, while the real optimum is
:math:`3/2`.


.. prf:corollary:: Exact cover certificates on maximum-demand edges
   :label: cor-finite-design-maximum-demand-cover-certificate

   On a finite graph with at least one edge, take positive
   integer edge demands :math:`d_{uv}` with maximum :math:`q`
   and positive rational vertex prices :math:`w_v`.
   For a vertex cover :math:`C`, assign increment :math:`q`
   on :math:`C` and zero elsewhere. This allocation is real
   optimal exactly when the crossing edges with demand
   :math:`q` admit nonnegative weights with incident sums
   :math:`w_v` on :math:`C` and at most :math:`w_v` on
   its complement. If :math:`q\ge2`, the same criterion
   characterizes integer optimality of this allocation.

.. prf:proof::

   The allocation is feasible because every edge meets
   :math:`C`. A crossing certificate yields lower bound
   :math:`q\,w(C)` by summing the demands on its weighted
   edges, as in
   :prf:ref:`cor-finite-design-saturated-uniform-cover-certificate`.
   This is the cost of the proposed allocation.

   If the certificate fails, the same source-sink cut
   gives a set :math:`S\subseteq C` with
   :math:`w(S)>w(N_q(S)\setminus C)`, where
   :math:`N_q(S)` uses edges of demand :math:`q`.
   Reduce the counts on :math:`S` by
   :math:`0<\delta\le\min(1,q/2)` and increase those
   on :math:`N_q(S)\setminus C` by :math:`\delta`.
   Edges within :math:`C` still have total at least
   :math:`2(q-\delta)\ge q`. The decrease on a crossing
   edge of demand :math:`q` is compensated at its outside
   endpoint. Every weaker crossing demand is at most
   :math:`q-1\le q-\delta` and still holds. The change
   reduces the cost by
   :math:`\delta\bigl(w(S)-w(N_q(S)\setminus C)\bigr)`.
   When :math:`q\ge2`, the integer move uses :math:`\delta=1`.

At unit prices, let :math:`C` be a minimum cover of the
full graph. Its certificate exists exactly when the
maximum-demand subgraph has a matching of size
:math:`|C|`. Indeed, a matching of this size meets the
cover at exactly one endpoint of each edge and uses every
cover vertex. Conversely, a crossing matching that saturates
the cover has that size. For a bipartite full graph, one
matching solve gives the minimum cover and a second finds
the matching size on the maximum-demand subgraph. When the
sizes agree, the construction certifies the exact integer
budget.

For example, take left vertices :math:`L_0,\ldots,L_4`
and right vertices :math:`R_0,\ldots,R_3`. Join
:math:`L_0,L_1,L_2` to :math:`R_0`, join :math:`L_3`
to every right vertex, and join :math:`L_4` to
:math:`R_1,R_2,R_3`. Set the demands on
:math:`L_0R_0,L_3R_1,L_4R_2` to :math:`q\ge2` and
the others to one. The three edges of demand :math:`q`
are a matching, and :math:`\{R_0,L_3,L_4\}` is a
cover. Thus the minimum cost is :math:`3q` at unit
prices. The minimum cover has three vertices, while
the two color classes have five and four.

In a ring of :math:`r\ge2` such copies, add an edge
of demand one from each :math:`L_3` to the next
copy's :math:`R_3`. The union of these covers still
meets every edge and is saturated by the union of the
maximum-demand matchings. Start with zero floors,
raise every core demand by four, and give every core
vertex a private pair with demands :math:`(a,b,p)=(3,3,2)`.
:prf:ref:`cor-finite-design-unit-price-attachment-floors`
raises the core floors to two. The core floors and
private pairs contribute :math:`36r` rows and the
residual matching contributes :math:`3qr`, giving
an exact total of :math:`(36+3q)r`.


.. prf:proposition:: Lifting regular residual matchings before the core shifts
   :label: prop-finite-design-regular-residual-matching-lift

   Start with a finite core and disjoint private pairs at
   unit prices in the incremental demand graph after
   subtracting any input floors at both edge endpoints
   and discarding nonpositive demands. Call this graph
   unshifted. Each pair has one core root and positive
   integer demands :math:`a,b,p` on its two root edges
   and internal edge in this graph. Let
   :math:`\sigma_v` be the greatest private-pair threshold
   at core vertex :math:`v` from
   :prf:ref:`cor-finite-design-unit-price-attachment-floors`,
   with zero for a vertex without pairs. Keep the positive
   residual demands after subtracting
   :math:`\sigma_u+\sigma_v` from core edge :math:`uv`.
   Let :math:`A` be the core vertices incident to these
   positive demands.

   Suppose each component :math:`C` on :math:`A` is
   bipartite and its edges of maximum residual demand
   :math:`q_C` form a spanning regular graph of positive
   degree. The minimum additional integer cost is

   .. math::

      \sum_{v\ {\rm in\ the\ core}}\sigma_v
      +\sum_{\rm pairs}p
      +\frac12\sum_C q_C|V(C)|.

   The unshifted incremental graph has a matching of weight

   .. math::

      W=\sum_{v\in A}\sigma_v+\sum_{\rm pairs}p
      +\frac12\sum_C q_C|V(C)|.

   If :math:`g` is the common divisor used to normalize
   all unshifted demands, both the normalized sum of their
   incident maxima and the normalized minimum cost on
   the bipartite double of the unshifted graph are at
   least :math:`2W/g`.

.. prf:proof::

   Within :math:`C`, the two shores of its regular
   maximum-demand graph have equal size by degree counting.
   For any subset of one shore, counting its incident
   edges and the capacity of its neighbors proves Hall's
   condition. Thus there is a perfect matching at demand
   :math:`q_C`. Assigning increments :math:`q_C` on one
   shore meets all demands and attains the lower bound from
   that matching. Adding the root floors and recovering the
   private pair costs proves the exact integer optimum.

   Take the same core matchings in the unshifted graph.
   Each vertex in :math:`A` appears once, so adding back
   both root shifts on each matched edge increases their
   total weight by :math:`\sum_{v\in A}\sigma_v`.
   All internal private edges are disjoint from these
   core edges and from one another. Adding them gives
   exactly the matching weight :math:`W`.
   For each edge of the matching, the two endpoint
   maxima are each at least that edge's demand. In the
   bipartite double, both lifted edges of every matched
   edge are disjoint and impose their own lower bounds.
   Summing and dividing by :math:`g` gives both inequalities.

An order-independent obstruction to an earlier maximum-label
certificate is available from the pairs alone. For the
assignment of half the unshifted incident maximum at every
vertex, a tight edge must have its demand equal to both
endpoint maxima. If a private pair satisfies
:math:`p<\max(a,b)`, its internal edge fails this requirement.
Each private vertex then has only its root as a possible
neighbor in the graph of such tight edges. A matching
there cannot saturate both private
vertices, and the same obstruction holds for their two
copies on one side of the bipartite double.
The test uses the existence of any such private pair. If
the unshifted common divisor is unavailable, the greatest
common divisor of the three demands of every private pair
is an order-independent upper bound for :math:`g`, since
every common divisor of the unshifted demands divides it.
Using that upper bound in :math:`2W/g` still gives a
valid lower bound.

For example, use six core vertices in a path whose successive
unshifted demands are :math:`6,4,8,4,9` and attach one private
pair with demands :math:`(3,2,2)` to each core vertex. The
root floors are all two, and the positive residual components
are three disjoint edges with demands :math:`2,4,5`. The
optimal budget is :math:`12+12+11=35`, also the weight of
the lifted matching. For the normalized doubled graph
the matching gives a lower bound of 70, and the unshifted
maxima sum to 76. Each private pair triggers the
obstruction even though its internal demand equals the
smaller root-edge demand.

To see why the input floors must be subtracted first, take
core edge :math:`rs` and private pair :math:`x,y` rooted at
:math:`r`. Let all four input demands be five and the only
nonzero input floor be two at :math:`y`. The incremental
pair has :math:`(a,b,p)=(5,3,3)`, giving root shift three.
The core edge then has residual demand two. The lifted
matching in the incremental graph has weight eight and
the two rows in the input floor give total ten. The input
edges :math:`rs,xy` before floor subtraction have weight
five each and are mutually maximal there. In the incremental
graph the private internal edge is no longer mutually maximal.


.. prf:proposition:: Lifting matchings through bipartite private attachments
   :label: prop-finite-design-bipartite-attachment-matching-lift

   Use the unshifted incremental graph
   of :prf:ref:`prop-finite-design-regular-residual-matching-lift`,
   with unit prices and positive
   integer demands after subtracting
   input floors and dropping nonpositive
   rows. Replace the private pairs by
   arbitrary bipartite private
   components, each with at most one
   neighboring core root. For each
   private component :math:`H` let
   :math:`L_H` be its internal
   minimum cost. Let
   :math:`\sigma_v` be the maximum
   private threshold at core vertex
   :math:`v`, with zero for no
   attachment, as in
   :prf:ref:`cor-finite-design-unit-price-attachment-floors`.

   Suppose again that the positive
   core residual components
   :math:`C` on active vertices
   :math:`A` are bipartite and
   their maximum-demand
   :math:`q_C` edges form a
   spanning regular graph of
   positive degree. The additional
   integer cost is

   .. math::

      \sum_{v\ {\rm in\ the\ core}}\sigma_v
      +\sum_H L_H+\frac12\sum_C q_C|V(C)|.

   The unshifted graph contains
   a matching of weight

   .. math::

      W=\sum_{v\in A}\sigma_v
        +\sum_H L_H+\frac12\sum_C q_C|V(C)|.

   Its normalized sum of incident
   maxima and normalized minimum
   cost on the bipartite double
   are both at least
   :math:`2W/g` for the common
   normalization divisor :math:`g`.

.. prf:proof::

   The internal real and integer
   optima coincide on each private
   bipartite component. Its node-edge
   incidence matrix is totally
   unimodular after signing one
   shore. In the dual, the incident
   bounds are one, so an integral
   optimum is a matching of total
   edge demand :math:`L_H`.
   This also applies to a rootless
   or edgeless component.

   Applying the threshold reduction
   incurs all root floors and
   internal private costs.
   In each residual component
   the regular maximum-demand
   subgraph has a perfect matching
   by the Hall argument of
   :prf:ref:`prop-finite-design-regular-residual-matching-lift`.
   That matching gives a lower
   bound and assigning
   :math:`q_C` on one shore
   attains it, proving the
   integer cost formula.

   Lift those same matches
   to the unshifted core
   and add each internal
   private matching. They
   are pairwise disjoint.
   The core lift restores
   the root shifts once
   at every vertex in
   :math:`A`. This gives
   the weight :math:`W`.
   Each endpoint maximum
   is at least its matched
   demand, and both directed
   lifts of every matching
   edge are disjoint in the
   double. Summing these
   lower bounds proves the
   two normalized inequalities.


.. prf:corollary:: Collapsing private attachments in the mutual-maximum double
   :label: cor-finite-design-private-equality-double-collapse

   Take an unshifted positive-demand
   graph with a designated core.
   Each private component has at
   most one neighboring core vertex.
   Discard vertices of
   zero incident maximum, and form
   the bipartite double of the
   edges whose demand equals both
   endpoint maxima. All maxima
   are computed on the original
   unshifted graph, before this
   equality graph is restricted.
   For a private component,
   test perfect matching on
   its two private shores
   alone and on those shores
   with both copies of its
   root included. In the
   latter test retain the
   internal private equality
   edges and add the actual
   root–private equality edges.
   A root diagonal is excluded
   from this local test. A rootless
   component has only the
   private test.

   A rootless component must
   pass its private test. A
   rooted component that
   fails both tests prevents
   a perfect matching of
   the full double. One
   that passes only the
   test with root copies
   requires both copies.
   At most one such
   component is allowed
   per root. If present,
   delete both copies of
   that root from the
   remaining core double.
   At each other root,
   add a diagonal edge
   between its copies if
   some attachment passes
   both tests.

   Subject to these checks,
   the full equality double
   has a perfect matching
   exactly when the remaining
   core double with the
   added diagonals does.

.. prf:proof::

   In a full perfect
   matching, fix an
   attachment with
   :math:`h` private
   vertices on each
   doubled shore. If
   :math:`j` internal
   matching edges serve
   it, each shore needs
   :math:`h-j` further
   matches at root copies.
   Each root copy can
   supply at most one
   match. Thus the
   attachment either
   uses neither copy
   or uses both within
   that attachment.
   This proves the
   rejection rules and
   removal of required
   roots. Any other
   attachment using both
   copies can be replaced
   by a diagonal between
   those copies. The
   leftover core edges
   with these diagonals
   form a perfect matching
   of the reduced core.

   Conversely, match each
   required attachment
   using both copies of
   its root, and expand
   every selected diagonal
   through one attachment
   that passed both tests.
   Use private perfect
   matchings for all
   other attachments and
   keep the remaining
   core matches. Their
   vertices are disjoint
   and every doubled
   vertex is covered.

At unit prices this is
an exact test of the
incident-maximum assignment
on the unshifted double.
Assign half of each
incident maximum at
both copies of its
vertex. Its positive
coordinates are
exactly the active
copies, and its tight
edges are exactly
the mutual-maximum
edges. If the assignment
is optimal for the real
problem, complementary
slackness and bipartite
dual integrality give
a matching of tight
edges saturating all
active copies. Conversely
such a matching certifies
its cost. Normalizing
the demands does not
alter the equality
graph.

For a connected-core
example, take the path
:math:`a,r,b` and
attach a private triangle
at :math:`a` with two
private vertices. All
demands are one. The
private edge has a
perfect double matching,
and the doubled triangle
has one using both
root copies. The core
double alone fails
because the left copies
of :math:`a,b` share
only one neighbor.
The optional diagonal
at :math:`a` makes
the reduced core
matchable, by using
both lifts of
:math:`rb`. Expanding
the diagonal through
the triangle gives
a full equality
matching. The shifts
give :math:`\sigma_a=1`
and leave only
:math:`rb` positive
in the residual core.
The integer optimum
is three and the
lifted matching has
weight two.



.. prf:corollary:: Testing attachment states on one bipartite copy
   :label: cor-finite-design-private-equality-mirror-tests

   In the local tests of
   :prf:ref:`cor-finite-design-private-equality-double-collapse`,
   suppose the active private
   equality graph :math:`J`
   is bipartite, and fix
   shores :math:`P,Q`.
   Let :math:`r` be its
   core root. Use the
   original mutual-maximum
   edges throughout. Then
   the attachment states
   are determined as
   follows.

   * If :math:`|P|=|Q|`,
     test for an internal
     perfect matching in
     :math:`J`. If it fails,
     neither local state
     is possible. Otherwise
     the private state is
     possible. The rooted
     state is also possible
     exactly when adding a
     root copy to each shore
     admits an augmenting
     path between the copies,
     using that internal
     perfect matching.
   * If one shore is larger
     by one, add the root
     to the smaller shore,
     retaining its equality
     edges to the larger
     shore. The attachment
     requires the two root
     copies exactly when
     this graph has a
     perfect matching.
     Otherwise neither
     state is possible.
   * For a shore size
     difference of at least
     two, neither state is
     possible.

.. prf:proof::

   The private double splits
   into two copies with
   shore pairs
   :math:`P_L,Q_R` and
   :math:`Q_L,P_R`.
   Each is a copy of
   :math:`J` with its
   respective orientation.
   This splitting uses
   only the fixed
   bipartition, even if
   :math:`J` is disconnected.
   It gives the private
   state exactly when
   :math:`J` has a
   perfect matching.

   In a rooted perfect
   matching, write
   :math:`\alpha=1`
   if :math:`r_R` is
   matched to
   :math:`P_L`, and
   zero otherwise.
   Write :math:`\beta=1`
   if :math:`r_L` is
   matched to
   :math:`Q_R`, and
   zero otherwise.
   Internal matching edges
   of the first copy
   balance the remaining
   vertices, so

   .. math::

      |P|-|Q|=\alpha-\beta.

   If the shore sizes
   agree, either both
   root copies are used
   in the first copy
   or both in the other
   copy. The copy without
   root edges must have
   an internal perfect
   matching. In the
   augmented copy, the
   root added to the
   :math:`P` shore has
   its neighbors in
   :math:`Q` and the
   one on the
   :math:`Q` shore has
   its neighbors in
   :math:`P`.
   There is no edge
   between the copies.
   From an internal
   perfect matching
   only those two new
   vertices are unmatched.
   An augmenting path
   between them gives
   a perfect matching
   of the augmented
   copy. Conversely
   the symmetric
   difference with
   any augmented
   perfect matching
   contains such a
   path. The augmented
   copy and the
   mirrored internal
   matching give the
   rooted state.
   Thus after the
   internal solve,
   optionality uses
   just one alternating
   path search.

   If :math:`|P|=|Q|+1`,
   the count forces
   :math:`\alpha=1`
   and :math:`\beta=0`.
   The first copy
   must match with
   :math:`r_R` on
   its smaller
   shore, and the
   second requires
   the mirrored
   condition with
   :math:`r_L`.
   An ordinary
   perfect matching
   after adding
   :math:`r` to
   :math:`Q`
   can therefore
   be used twice.
   The opposite
   imbalance is
   symmetric.
   Larger imbalances
   violate the
   displayed count.

For example, take private
vertices :math:`a,b,c,d`
with demands two on
:math:`ab,cd` and one
on :math:`bc`. Root
edges have demand two.
The internal equality
graph is two disjoint
edges, even though
the unshifted private
graph is connected.
Root neighbors
:math:`a,b` make the
attachment optional:
the single edge
:math:`ab` supplies
the interior of the
augmenting path.
Root neighbors
:math:`a,d` are on
opposite shores but
in distinct equality
components, so no
such path exists and
only the internal
state is possible.



.. prf:proposition:: Bounded diagonal transport for private attachments
   :label: prop-finite-design-weighted-attachment-transport

   Take an unshifted positive-demand
   graph with positive rational
   vertex prices :math:`w_v` and
   a designated core. Each
   private component has at
   most one neighboring core
   vertex. Delete vertices
   with zero incident maximum
   and form the bipartite
   double on the mutual-maximum
   edges, using maxima
   computed before restricting
   the edge set. A saturated
   transportation flow on
   this double has nonnegative
   edge flows and incident
   flow exactly :math:`w_v`
   at each copy of :math:`v`.

   For a private component
   rooted at :math:`r`, require
   private saturation and
   allow each root copy
   to use at most
   :math:`w_r`. The feasible
   amounts of flow supplied
   by the left root copy
   are either empty or
   a closed interval
   :math:`[\ell_H,u_H]`.
   The right root copy
   receives the same
   amount. Reject an
   empty local interval,
   and reject a rootless
   component unless its
   private double can
   be saturated.

   At every core root
   :math:`r` replace the
   private attachments by
   one diagonal arc from
   its left copy to its
   right copy with bounds

   .. math::

      \sum_{H\ {\rm at}\ r}\ell_H
      \ \le t_r\le\
      \min\!\left(w_r,\sum_{H\ {\rm at}\ r}u_H\right).

   Empty sums are zero,
   and inconsistent bounds
   are infeasible.
   A saturated transport
   exists on the full
   double exactly when
   one exists on the
   reduced core with
   those bounded
   diagonals.

.. prf:proof::

   Half the incident maximum
   at each copy is feasible
   for the weighted real
   cover on the unshifted
   double. The edge rows
   tight at this assignment
   are exactly the
   mutual-maximum edges.
   By complementary
   slackness, it is
   optimal if and only if
   the dual is supported
   on these edges and
   saturates every active
   copy. The dual bound
   at that copy is its
   vertex price. This
   gives the stated
   transportation test.

   In a rooted attachment
   write :math:`J` for
   its total internal
   transport. The total
   required private
   margin is the same
   on both shores,
   since the two private
   vertex sets are
   copies. Subtracting
   :math:`J` from
   the common total shows
   that the root supply
   and root receipt in
   this attachment agree.
   Local feasible flows
   form a bounded closed
   convex set: the private
   margins are fixed
   and the two root
   margins are bounded.
   Its projection onto
   the common root amount
   is therefore a compact
   interval, with extrema
   given by two linear
   optimizations. This
   local test keeps the
   actual private and
   root–private equality
   edges. It has no
   root diagonal.

   Restrict any full
   saturated flow to
   its attachments.
   Replace their amounts
   by a single sum on
   each core diagonal.
   This supplies exactly
   the missing margin
   at each copy of the
   root. Conversely an
   amount within the
   bounds of the
   diagonal decomposes
   into local amounts
   in the respective
   intervals. Start at
   all lower endpoints
   and distribute the
   excess up to the
   remaining capacities.
   The selected local
   flows and the
   remaining core flows
   then saturate all
   copies. Components
   without roots can
   be solved separately.

For integer prices the
local interval endpoints
are integers. The
transportation matrix
is a bipartite
incidence matrix with
exact private margins
and integer root
upper bounds. Signing
one shore makes it
a directed incidence
matrix, so total
unimodularity gives
integer optimizers
for both endpoints.
For any integer
:math:`t` between
them, fix both root
margins to
:math:`t`. The
same integrality
argument gives an
integer local flow.
The interval
decomposition can
likewise be done
integrally. On the
reduced graph,
subtract each lower
diagonal bound from
the two corresponding
root margins and its
arc capacity. The
remaining bounded
transportation test
also has integer
solutions whenever
feasible. Multiplying
all rational prices
by a common
denominator reduces
the rational case
to these tests.
For unit prices the
local integer
possibilities are
zero and one,
recovering the
private and rooted
matching states of
:prf:ref:`cor-finite-design-private-equality-double-collapse`.

For example, give
private vertices
:math:`x,y` prices
three and two,
and their root
:math:`r` price
two. Use demand
one on all edges
of the triangle
:math:`rxy`.
If the two directed
lifts of the internal
edge carry
:math:`a,b`, then
:math:`0\le a,b\le2`
and the common
root amount is
:math:`5-a-b`.
The root cap of
two gives the
local interval
:math:`[1,2]`.
Adding a core
neighbor :math:`s`
of price one
with edge demand
one uses one unit
in each direction
on the core edge.
The attachment
therefore uses
exactly one unit
of the root price.
If :math:`s` instead
has price two,
the core edge
requires both root
margins in full
and leaves zero
for the attachment.
Ignoring the lower
diagonal bound
would accept this
infeasible
saturation test.




.. prf:corollary:: One transportation network for bipartite private attachments
   :label: cor-finite-design-weighted-private-bipartite-interval

   In the rooted local test of
   :prf:ref:`prop-finite-design-weighted-attachment-transport`,
   suppose the private mutual-maximum graph has a
   bipartition :math:`P,Q`. Write :math:`p` and :math:`q`
   for the total prices on those shores. Use one
   transportation network on the original private
   equality edges, oriented from :math:`P` to :math:`Q`.
   The margin at a private vertex equals its price if
   it has no mutual-maximum edge to the root. At each
   other vertex the margin may range from zero to its
   price.

   If this network is infeasible, the rooted local
   test is infeasible. Otherwise let :math:`\alpha` and
   :math:`\beta` be the minimum and maximum feasible
   total internal flow. The feasible root amounts are
   exactly

   .. math::

      [p+q-2\beta,\ p+q-2\alpha]\ \cap\ [0,w_r].

   Thus two total-flow optimizations on one private
   copy give the interval needed in the core. For
   integer prices, integral flows on that copy suffice
   to lift every integral root amount in the interval.

.. prf:proof::

   The two private copies in the double have shores
   :math:`P_L,Q_R` and :math:`Q_L,P_R`. Reverse the
   internal flow in the second copy to view both as
   flows on the stated network. Each private copy
   with a mutual edge to the root can use that edge
   for its remaining margin. All other copies must
   fill their margins internally. If the first copy
   has total internal flow :math:`m_1`, it leaves
   :math:`p-m_1` to the right root and requires
   :math:`q-m_1` from the left root. The second
   copy has the reversed roles, leaving
   :math:`q-m_2` to the right root and requiring
   :math:`p-m_2` from the left root. The two
   copies therefore use the same root amount
   :math:`t=p+q-m_1-m_2` on each shore. Their
   internal choices are independent subject to
   that common amount respecting the root price.

   The one-copy feasible set is a compact convex
   polytope since every internal edge has finite
   endpoint margins. Its possible totals form
   :math:`[\alpha,\beta]`. Given any target
   :math:`t` in the claimed interval, choose
   :math:`m_1=m_2=(p+q-t)/2` there and fill
   the remaining private margins using the retained
   root edges. This also works for a disconnected
   private equality graph with a fixed bipartition.
   Rational prices give rational extrema, so
   interpolation at a rational target gives
   rational flows.

   For integral prices, send flow from a source
   to :math:`P` and from :math:`Q` to a sink, putting
   the specified margin bounds on those arcs.
   Add an arc from the sink to the source whose
   flow is the total internal mass. Its capacity may
   be bounded by :math:`\min(p,q)`. This bounded
   circulation uses a directed incidence matrix, so
   its extreme solutions are integral. Fixing the
   return arc to any integer mass between the two
   extremes gives an integral feasible circulation.
   For an integral target :math:`t`, put
   :math:`h=p+q-t`. Both
   :math:`\lfloor h/2\rfloor` and
   :math:`\lceil h/2\rceil` are in the mass
   interval because its endpoints are integers.
   Use these two masses for the two copies and
   fill their root edges with the remaining
   integral margins.

For unit prices, :math:`\beta\le\min(p,q)` and
the minimum root amount before clipping is at least
:math:`|p-q|`. If the shores have equal size
:math:`n`, the private state requires :math:`\beta=n`,
and the rooted state additionally requires
:math:`\alpha\le n-1`. The latter permits a
copy with mass :math:`n-1`, which leaves one
vertex on each shore to the root. If the shores
differ by one, the only possible root amount is
one, and it is feasible exactly when
:math:`\beta=\min(p,q)`. Both copies then leave
one vertex on the larger shore to the root. These
are the matching conditions of
:prf:ref:`cor-finite-design-private-equality-mirror-tests`.

For the unit-demand triangle with private prices
three and two and root price two, the single
private edge has feasible mass in :math:`[0,2]`,
giving root interval :math:`[1,2]`. At root
amount two an integral lift has internal masses
one and two on its respective copies. If the
root edge to the price-two private vertex is
removed, that vertex must use its full price
on the private edge. The mass interval becomes
:math:`[2,2]`, leaving just root amount one.



.. prf:proposition:: Maximum-flow tests for mandatory transportation margins
   :label: prop-finite-design-mandatory-transport-endpoints

   In the one-copy network of
   :prf:ref:`cor-finite-design-weighted-private-bipartite-interval`,
   call a vertex mandatory if its internal margin must
   equal its price. Let :math:`A_P,A_Q` be the total
   mandatory prices on the two shores.

   To test feasibility, compute a maximum flow with
   only the mandatory vertices on the left, retaining
   all vertices on the right. Also compute a maximum
   flow with only the mandatory vertices on the right,
   retaining all vertices on the left. Each flow has
   vertex capacities given by the original prices.
   The one-copy network is feasible exactly when
   the two values are :math:`A_P` and :math:`A_Q`,
   respectively.

   When it is feasible, let :math:`B` be the maximum
   flow on the full network with price capacities,
   and let :math:`M` be the maximum flow restricted
   to edges with both endpoints mandatory. The minimum
   and maximum feasible internal masses are

   .. math::

      \alpha=A_P+A_Q-M,\qquad \beta=B.

   In particular, the local root interval can be
   computed by ordinary maximum-flow tests.

.. prf:proof::

   Use the usual network with arcs from the source
   to the left shore and from the right shore to the
   sink, both with the vertex prices as capacities.
   Internal arcs can use the smaller of their
   endpoint prices as capacity. A feasible flow
   supplies each one-shore test after discarding
   edges incident to optional vertices on the
   tested shore.

   Conversely, each successful one-shore test
   gives a flow on the full network saturating the
   mandatory arcs of that shore. Extend each to a
   maximum flow by source-to-sink augmentations.
   The paths can be simple, so they never decrease
   flow on arcs from the source or into the sink.
   Each extended maximum therefore still saturates
   its mandatory shore. Start with the maximum
   saturating the left shore and take its signed
   edgewise difference to the maximum saturating
   the right shore, directed toward the latter.
   Forward increases and reverse decreases give
   a circulation in the residual graph of the
   starting maximum. Decompose it into directed
   cycles. No residual cycle can contain both
   source and sink, since it would include a
   source-to-sink path. Apply the difference flows
   of the cycles through the sink. Their combined
   change stays within the starting residual
   capacities because all cycle amounts come from
   the signed difference. They preserve the source
   arcs and reproduce the desired sink arcs, giving
   both mandatory margins. This also constructs a
   feasible flow of mass :math:`B`.

   For the lower endpoint, in any feasible flow
   let :math:`m` be the mass between two mandatory
   endpoints, and let :math:`z` be the mass between
   two optional endpoints. Summing the mandatory
   margins counts the first mass twice and the
   second mass zero times, so the total flow is
   :math:`A_P+A_Q-m+z`. Since :math:`m\le M`,
   this gives the lower bound.

   Start from any feasible flow and drop all
   optional-to-optional edges from its support.
   Use augmenting paths on the network restricted
   to mandatory endpoints until its internal mass
   reaches :math:`M`. For each simple augmenting
   path, the starting mandatory left vertex and
   ending mandatory right vertex have sufficient
   residual margin in the restricted network.
   These two residual margins are exactly their
   current amounts on edges to optional vertices.
   Reduce those amounts by the path increment at
   each end. Interior mandatory vertices already
   keep their margins under the augmentation,
   and optional margins only decrease. Thus every
   step preserves feasibility on the full network.
   At termination :math:`m=M` and :math:`z=0`,
   attaining the lower bound. For rational data
   all augmentations in both arguments can be
   done in finite time after scaling to integers.

For example, take left prices :math:`a=2,b=2`
and right prices :math:`c=1,d=2`, with mandatory
vertices :math:`a,c` and internal edges
:math:`ac,ad,bd`. The tests give
:math:`A_P=2,A_Q=1,M=1,B=3`, so the feasible
mass interval is :math:`[2,3]`. For root price
two this gives root interval :math:`[1,2]`.

The feasibility tests matter even when the endpoint
expressions are ordered. Make only :math:`a`
mandatory, with left prices :math:`a=2,b=3`,
right prices :math:`c=1,d=3`, and internal edges
:math:`ac,bd`. The expressions give two and
four, but the required price-two margin at
:math:`a` exceeds the price-one capacity at its
only internal neighbor.



.. prf:corollary:: Weighted Hall deficiency after attachment collapse
   :label: cor-finite-design-attachment-hall-deficiency

   Take the reduced core of
   :prf:ref:`prop-finite-design-weighted-attachment-transport`
   after all local feasibility tests pass. At each
   vertex :math:`v`, write :math:`[\ell_v,u_v]` for the
   aggregate diagonal bounds, with :math:`[0,0]`
   for vertices without attachments. Subtract
   :math:`\ell_v` from both clone margins and from
   the corresponding diagonal flow. Put
   :math:`r_v=w_v-\ell_v` and :math:`c_v=u_v-\ell_v`,
   so :math:`0\le c_v\le r_v`. For a set :math:`S`
   of left vertex labels, let :math:`N(S)` be its
   right neighbor labels via non-diagonal core
   edges, which have no capacity limits. For
   any vector :math:`a`, write
   :math:`a(S)=\sum_{v\in S}a_v`.

   The total residual margin on either shore
   minus the maximum residual transport is

   .. math::

      \max_{S\subseteq V_{\rm core}}
      \bigl\{r(S)-r(N(S))-c(S\setminus N(S))\bigr\}.

   For the symmetric non-diagonal adjacency of
   the core double, the same deficit is

   .. math::

      \max_{\substack{I\subseteq V_{\rm core}\\
                       I\ {\rm independent\ in\ the\ core}}}
      \bigl\{(w-u)(I)-(w-\ell)(N(I))\bigr\},

   where independence refers to the retained
   non-diagonal equality edges. Both maxima
   include the empty set. In particular,
   saturation holds exactly when every
   independent set has nonpositive deficiency.

.. prf:proof::

   Use source and sink arcs of capacities :math:`r_v`
   on the respective shores. Write
   :math:`R=r(V_{\rm core})`. Capacities
   :math:`R+1` on the non-diagonal arcs have
   the same effect as no limits for this test,
   since a cut of capacity :math:`R` is available.
   For fixed left labels :math:`S` on the
   source side of the cut, the smallest cut
   respecting these arcs puts every right
   label in :math:`N(S)` on the source side.
   This costs :math:`r(N(S))`. For every
   :math:`v\in S\setminus N(S)`, a right
   clone on the sink side cuts the diagonal
   at cost :math:`c_v`. Moving that clone
   to the source side would cost at least
   as much, since :math:`r_v\ge c_v`.
   All other right clones can stay on the
   sink side at no further cost. Including
   the source arcs to left labels outside
   :math:`S` gives minimum capacity
   :math:`R-r(S)+r(N(S))+c(S\setminus N(S))`.
   The maximum-flow minimum-cut theorem now
   gives the first formula, which applies
   even without symmetric adjacency.

   For symmetric adjacency, set
   :math:`I=S\setminus N(S)`. Then :math:`I`
   is independent and
   :math:`N(I)\subseteq N(S)\setminus S`.
   Indeed a neighbor in :math:`S` would
   put its adjacent vertex of :math:`I`
   in :math:`N(S)`. The deficiency of
   :math:`S` simplifies to
   :math:`(r-c)(I)-r(N(S)\setminus S)`.
   Since the residual margins :math:`r_v`
   are nonnegative, this is bounded above
   by :math:`(r-c)(I)-r(N(I))`, the
   deficiency of :math:`I` itself.
   Substituting :math:`r-c=w-u` proves
   the independent-set formula.

For example, take a core edge :math:`rs` and
one attachment at :math:`r` with private
prices :math:`3/2,1` and root price one.
Use unit demands on the private edge and
both edges to the root. The diagonal at
:math:`r` has interval :math:`[1/2,1]`.
If :math:`s` also has price one and no
attachment, the set :math:`\{s\}`
certifies a deficit of :math:`1/2`,
which is the maximum. If instead
:math:`s` has price :math:`1/4` and the
root edge to the price-one private vertex
is removed, the interval tightens to
:math:`[1/2,1/2]`. Now :math:`\{r\}`
certifies the maximum deficit :math:`1/4`.
Both cases use demand one on the core edge.



.. prf:proposition:: Minimum diagonal expansion after attachment collapse
   :label: prop-finite-design-attachment-diagonal-expansion

   In :prf:ref:`cor-finite-design-attachment-hall-deficiency`,
   let :math:`D` be the free residual transport deficit.
   Suppose additional diagonal capacity :math:`x_v`
   can be bought on each vertex at nonnegative
   unit price :math:`k_v`, with
   :math:`0\le x_v\le b_v\le r_v-c_v`.
   For symmetric non-diagonal core adjacency,
   a purchase permits saturation exactly when

   .. math::

      x(I)\ \ge\ (r-c)(I)-r(N(I))

   for every independent set :math:`I`.
   A feasible purchase exists exactly when
   buying all offered capacity :math:`b` permits
   saturation. In that case a minimum-cost
   purchase is obtained from
   a minimum-cost saturated transport with one
   free diagonal arc of capacity :math:`c_v`
   and a parallel arc of capacity :math:`b_v`
   and cost :math:`k_v` per unit of flow.
   All other arcs have zero cost.

   Moreover, every feasible purchase :math:`x`
   admits a feasible purchase :math:`y\le x`
   with :math:`y(V_{\rm core})=D`. Whenever
   saturation is possible, a minimum-cost
   purchase can be chosen
   with total capacity :math:`D`. At a common
   per-unit price :math:`k`, the minimum cost is
   :math:`kD`. For integral residual margins and
   capacities, the minimum-cost network admits
   integral solutions whenever feasible. Under
   these integrality assumptions, if :math:`x`
   is integral, the smaller purchase :math:`y`
   can also be chosen integral.

.. prf:proof::

   Substitute :math:`c+x` for the diagonal
   capacities in the Hall condition. The
   upper bounds on purchases guarantee
   :math:`c+x\le r`, as required there.
   Given a saturated transport for a purchase,
   split the diagonal flows between their
   free and paid capacities. The amount paid
   is at most the purchased capacity on each
   vertex. Conversely, a saturated transport
   with the parallel arcs gives a purchase of
   exactly the paid loads. With nonnegative
   prices these observations prove equality
   of the minimum costs.

   Dropping the paid flows from any saturation
   leaves at most :math:`r(V_{\rm core})-D`
   units of free flow. Every feasible purchase
   therefore buys at least :math:`D` in total.
   Now take a saturated transport for
   :math:`x` and drop its paid flow. At each
   vertex, the lost margin on both clones is
   the same and is at most :math:`x_v`.
   Augment the remaining free transport to
   a maximum. Simple source-to-sink paths
   never decrease any source or sink arc
   flow, so the missing margin is still at
   most :math:`x_v` on each clone of
   :math:`v`. Average this maximum with
   its transpose on the free network.
   Symmetric adjacency, equal clone margins,
   and the same diagonal capacities make the
   transpose feasible with the same total.
   The average has common missing margin
   :math:`y_v\le x_v` on both clones of
   :math:`v`. Filling those margins with
   paid diagonals gives saturation, and
   their sum on one shore is exactly
   :math:`D`. Since :math:`y\le x`,
   no nonnegative purchase cost increases.

   Finite capacity bounds on internal arcs
   may be taken as the total residual margin.
   With integral margins and capacities,
   the directed incidence matrix of the
   bounded transportation network, including
   parallel arcs, gives integrality. In
   particular, for an integral :math:`x`,
   minimize total paid flow using these bounds
   in place of :math:`b`. The argument above
   identifies the value as :math:`D`, and
   an integral optimum supplies the desired
   integer purchase. Rational capacities can
   be scaled to integral units.

For example, a symmetric three-vertex path
with unit margins and no free diagonals has
free deficit one. A purchase of one unit
at either end suffices, since the remaining
two vertices can fill both directions of
their edge. Capacity offered only at the
middle cannot help the independent set
consisting of the two ends.

Symmetry is needed for equality between
the deficit and the minimum expansion.
For three labels with unit margins and
only the directed non-diagonal arcs
:math:`0\to1` and :math:`1\to2`, the free
deficit is one when no free diagonals are
available. In any saturation, column zero
needs its own diagonal and row two needs
its own diagonal. Row and column one
must then use the remaining diagonal,
so this directed example needs three
units of paid capacity.



.. prf:corollary:: Bounds on diagonal expansion for directed cores
   :label: cor-finite-design-directed-diagonal-expansion

   Retain the residual margins, free diagonals,
   paid capacities, and nonnegative prices of
   :prf:ref:`prop-finite-design-attachment-diagonal-expansion`,
   but allow directed non-diagonal adjacency.
   Suppose the offered capacities permit
   saturation. Let :math:`D` be the free
   deficit, and write :math:`J=\{v:b_v>0\}`.
   For the minimum total paid mass :math:`L`
   and minimum purchase cost :math:`K`,

   .. math::

      D\le L\le |J|D,\qquad
      K\le D\sum_{v\in J}k_v.

   Feasibility and the two optima decompose
   over the strongly connected components
   of the directed non-diagonal graph.
   If :math:`D_C` is the free deficit within
   a component :math:`C`, computed using
   only its internal arcs, the same bounds
   apply there with :math:`D_C` and
   :math:`J\cap C`. The sum of the local
   deficits can exceed the global free
   deficit because an unsaturated free
   transport may use cross-component arcs.

.. prf:proof::

   As in the symmetric case, any feasible
   purchase can be represented by free and
   paid parallel arcs. Deleting the paid
   flow leaves a free transport, giving the
   lower bound on paid mass. For the upper
   bounds, start with a maximum free flow
   and take the signed edgewise change to
   any saturated flow in the expanded
   network. It is a residual flow of
   value :math:`D`. Decompose it into simple
   source-to-sink paths and cycles.
   Apply only the paths. Their combined
   change respects the residual capacities
   since it uses part of the signed
   difference, and their total value
   suffices for saturation. A simple
   source-to-sink
   path uses each forward paid diagonal at
   most once. An increment :math:`\delta`
   along it increases paid mass by at most
   :math:`\delta |J|` and paid cost by at
   most :math:`\delta\sum_{v\in J}k_v`.
   Reverse paid arcs only reduce those
   quantities. The increments sum to the
   missing transport :math:`D`, since the
   starting flow uses no paid arcs.

   In a saturated transport, each label
   supplies and receives its residual
   margin. The left-to-right flows therefore
   give a circulation on the original
   labels, with diagonals contributing the
   same amount to both sides of the balance.
   Contract the strongly connected
   components. The resulting directed
   acyclic graph carries no cross-component
   flow in a nonnegative circulation: its
   source components have no incoming flow
   and hence no outgoing flow, and deleting
   them gives the same argument on the
   remaining components. Thus every
   saturated transport splits into local
   saturated transports. The local choices
   can also be combined, proving the
   decomposition of feasibility and of the
   two additive objectives.

For a directed acyclic core, every component
is a single vertex, so saturation requires
buying exactly the shortfall :math:`r_v-c_v`
at each vertex in a minimum-mass purchase.
In particular, take an :math:`n`-vertex
directed chain with unit margins, no free
diagonals, and one unit of paid capacity
at every vertex. The chain arcs supply
:math:`n-1` units in a free transport,
and the first column has no incoming free
arc, so :math:`D=1`. Every vertex must
purchase one unit in a saturation.
Thus :math:`L=nD` and
:math:`K=D\sum_v k_v`, making both
upper bounds sharp.



.. rubric:: Fixed charges on symmetric cores

After attachment collapse, opening a diagonal makes additional
capacity available at a fixed cost. The graph conditions below
apply to the non-diagonal support of the collapsed core.
Left and right clone margins coincide. Each non-diagonal arc
has a reverse arc of the same capacity, including unlimited
capacity. Margins, finite capacities, and opening fees are
nonnegative rationals.
The grid algorithms require integral margins and free and
offered diagonal capacities. Each finite edge capacity is
also integral. An unlimited edge is clipped to the smaller
endpoint margin.
Each algorithm returns an opening set and a saturated transport
when it finds a feasible solution.

.. list-table::
   :header-rows: 1
   :widths: 26 37 37

   * - Core
     - Equal opening fees
     - Unequal opening fees
   * - Forest
     - :prf:ref:`Exact polynomial-time interval algorithm
       <prop-finite-design-forest-fixed-charge-expansion>`
     - :prf:ref:`Fully polynomial approximation scheme
       <cor-finite-design-forest-fixed-charge-fptas>`
   * - At most one cycle per component
     - :prf:ref:`Exact polynomial-time search over a cut edge
       <prop-finite-design-unicyclic-fixed-charge-search>`
     - :prf:ref:`Fully polynomial approximation scheme
       <cor-finite-design-pseudoforest-fixed-charge-fptas>`
   * - Cactus
     - :prf:ref:`Exact polynomial-time block-cut algorithm
       <prop-finite-design-cactus-fixed-charge-saturation>`
     - :prf:ref:`Fully polynomial approximation scheme
       <cor-finite-design-cactus-fixed-charge-fptas>`
   * - A fixed bound on the paths partitioning each block other than a
       bridge or simple cycle. Their interiors are disjoint, all endpoints
       are outside the interiors, and coincident endpoints can represent
       a subdivided loop.
     - :prf:ref:`Exact polynomial-time search over path regions
       <cor-finite-design-fixed-path-block-charges>`
     - :prf:ref:`Fully polynomial approximation scheme on the same blocks
       <cor-finite-design-fixed-path-block-charges>`
   * - A fixed bound on vertices of degree at least three within
       each block
     - :prf:ref:`Pseudopolynomial exact grid algorithm for integer transport data
       <prop-finite-design-bounded-branch-fixed-charge-grid>`
     - The same grid algorithm minimizes the original rational fees.
   * - A supplied tree decomposition of fixed width
     - :prf:ref:`Pseudopolynomial exact algorithm for integer transport data
       <prop-finite-design-treewidth-fixed-charge-grid>`
     - The same decomposition algorithm minimizes the original rational fees.

   * - A bounded separator leaving a bounded number of positive-fee
       opening sites per component
     - :prf:ref:`Additive opening-count bound and polynomial time approximation scheme
       <prop-finite-design-separator-fixed-charge-ptas>`
     - :prf:ref:`Polynomial time approximation scheme for rational fees
       <prop-finite-design-separator-fixed-charge-ptas>`

The :prf:ref:`parent-bridge interval
<prop-finite-design-parent-bridge-fixed-charge-interval>`
holds on arbitrary symmetric cores and supports block-cut
reconstruction. Finite forest edge caps clip the parent-load interval
at each edge, with the same rule for count and fee budgets. See the
:prf:ref:`finite-cap recurrence <prop-finite-design-cut-edge-fixed-charge-expansion>`.
A :prf:ref:`cut through a cycle
<prop-finite-design-cut-edge-fixed-charge-expansion>` can
give separated feasible load intervals. The cycle and path algorithms
use activation endpoints to handle these load sets.

With unrestricted path counts, the
:prf:ref:`length-four parallel paths
<prop-finite-design-parallel-band-fixed-charge-hardness>`
give weak NP-completeness of the opening-budget decision problem
for integer margins and diagonal capacities, finite integer edge
caps, and unit fees. This restricted family rules out an FPTAS unless
:math:`\mathrm P=\mathrm{NP}`.
Their explicit :prf:ref:`width-two decomposition
<prop-finite-design-treewidth-fixed-charge-grid>` gives the
same approximation obstruction at width two.
General symmetric bipartite incidence cores give
:prf:ref:`strong NP-completeness
<prop-finite-design-fixed-charge-packing-hardness>` even
with bounded capacities and uniform fees.


.. prf:proposition:: Fixed charges for diagonal expansion
   :label: prop-finite-design-fixed-charge-diagonal-expansion

   In the expansion network of
   :prf:ref:`prop-finite-design-attachment-diagonal-expansion`,
   suppose each nonnegative fee :math:`p_i`
   opens the entire paid diagonal of
   capacity :math:`b_i` at vertex :math:`i`.
   The fee is independent of the flow on
   that diagonal.

   Consider a symmetric star with center
   margin :math:`B`, leaf margins :math:`a_i>0`,
   no free diagonal, and no offered diagonal
   at the center. The offered capacity of
   every leaf is :math:`b_i=a_i`. Let
   :math:`W=\sum_i a_i` and assume
   :math:`0<B<W`. Opening the leaves
   :math:`S` permits saturation exactly when

   .. math::

      \sum_{i\in S}a_i\ \ge\ D,\qquad D=W-B.

   Thus minimum fixed cost on the star is a
   covering knapsack with target :math:`D`.
   With binary encoded positive integer
   margins and fees, deciding whether a given
   budget suffices is weakly NP-complete even
   when :math:`p_i=a_i` for every leaf. For
   integer margins, the star optimum can be
   computed in :math:`O(n(D+1))` arithmetic
   operations with :math:`O(D+1)` value
   storage, where :math:`n` is the number
   of leaves.

   In contrast, on any residual core with
   integral margins and free capacities, if
   all offered capacities are zero or one,
   ordinary minimum-cost saturation with
   cost :math:`p_i` per unit on a paid arc
   gives the minimum fixed cost whenever
   saturation is possible.

.. prf:proof::

   At a leaf, the diagonal flow is common
   to its two margins. Thus the flow in
   each direction on the free edge to the
   center is the same amount. This amount
   must be :math:`a_i` at unopened leaves
   and can be anywhere between zero and
   :math:`a_i` at opened leaves. The
   center requires the sum of these amounts
   to be :math:`B`. The feasible sums
   range from :math:`W-\sum_{i\in S}a_i`
   to :math:`W`, which proves the condition.

   For the decision reduction, take positive
   integer weights :math:`a_i` and a
   subset-sum target :math:`T` strictly
   between zero and :math:`W`. The other
   targets can be decided directly. Set
   :math:`B=W-T`, choose :math:`p_i=a_i`,
   and use budget :math:`T`. A feasible
   subset costs at most the budget exactly
   when its weight is :math:`T`. This is
   the subset-sum equality in Karp's
   problem list :cite:p:`karp1972reducibility`.
   The star description has polynomial
   binary length, and the subset itself
   certifies feasibility and cost.

   For the dynamic program, keep the
   minimum cost for each capped weight
   :math:`t\in\{0,\ldots,D\}`. Initially
   only zero has finite cost, equal to
   zero. At leaf :math:`i`, copy each
   current cost to the same state for
   skipping the leaf, or add :math:`p_i`
   and update state :math:`\min(D,t+a_i)`
   for opening it. Keep the lower value
   at each state in the new array. State
   :math:`D` after the last leaf gives
   the minimum fixed cost. The two arrays
   give the claimed bounds.

   Finally, suppose the offered paid
   capacities on a general core are zero
   or one. A feasible fixed-charge
   selection admits an integral saturated
   transport on its enabled network,
   by transportation integrality. Its
   linear paid cost is at most the sum
   of enabled fees, since only the used
   paid arcs carry one unit. Conversely,
   take an integral optimum of the linear
   minimum-cost network with all paid
   arcs available and open precisely
   the paid arcs carrying one unit.
   The fees equal the linear optimum,
   so the two objective values agree.

For example, with leaf margins two and
three and center margin four, the target
weight is one. Fees equal to the leaf
margins give a minimum fixed cost of two,
while a linear unit price requires a
purchase of only one unit.



.. prf:proposition:: Uniform fixed charges on a forest core
   :label: prop-finite-design-forest-fixed-charge-expansion

   In :prf:ref:`prop-finite-design-fixed-charge-diagonal-expansion`,
   suppose the non-diagonal core adjacency is
   symmetric and forms a forest on :math:`n` labels.
   Retain arbitrary nonnegative rational residual
   margins :math:`r_v`, free diagonal capacities
   :math:`c_v`, and offered capacities :math:`b_v`
   with :math:`c_v+b_v\le r_v`. The fee for opening
   an offered diagonal is the same at every vertex.
   One can test saturation, minimize the number of
   opened diagonals, and recover an optimal transport
   in :math:`O(n^2)` exact arithmetic operations and
   :math:`O(n^2)` storage. A minimum-cardinality
   solution also minimizes the uniform fixed cost.

.. prf:proof::

   For fixed opened diagonals, average any saturated
   transport with its transpose. The two directions of
   an undirected edge then share a load. The two clone
   margins at a vertex are equal, so its diagonal
   supplies the remaining part of its margin
   :math:`r_v`. Equivalently, the sum of undirected
   edge loads incident to :math:`v` must be between
   :math:`L_v^z=r_v-c_v-zb_v` and :math:`r_v`,
   where :math:`z=1` means open and :math:`z=0`
   means closed. Conversely, these degree intervals
   give both clone margins by restoring the diagonals.

   Root each tree. At vertex :math:`v` store, for
   each budget :math:`k` of at most :math:`k`
   openings in the subtree, the possible loads on
   its edge to its parent. At a component root treat
   that load as an external parameter and eventually
   set it to zero. Every nonempty set of possible
   loads is a closed interval, and the sets are nested
   as the budget increases.

   To establish the interval claim, first combine
   the child intervals for the possible sum of
   their loads, with budget :math:`k` across
   the children. For any one budget split this
   is a sum of intervals. All feasible splits
   contain the sum interval obtained from the
   minimum feasible budget of each child.
   This follows from the nesting at each child.
   Hence the union over feasible splits is
   still an interval. Denote it
   :math:`[A_k,B_k]` when nonempty.
   With no children this interval is
   :math:`[0,0]`. If a child cannot be made
   feasible under any budget, the subtree
   itself is infeasible.

   If :math:`v` has mode :math:`z`, its
   children have at most :math:`k-z` openings.
   The parent-edge loads in this mode are

   .. math::

      \bigl[\max(0,L_v^z-B_{k-z}),\ r_v-A_{k-z}\bigr],

   omitting the mode when its budget is negative,
   the child interval is absent, or the lower endpoint
   exceeds the upper endpoint. If both modes are
   possible, the closed lower endpoint is at most
   the open upper endpoint. Indeed
   :math:`B_k\ge A_{k-1}` by nesting and
   :math:`L_v^0\le r_v`. The open lower endpoint
   is at most its own upper endpoint, which
   is at most the closed upper endpoint since
   :math:`A_k\le A_{k-1}`. Thus the two
   intervals overlap. This gives an interval
   at the parent and completes the induction.
   Nesting follows directly from using at-most
   budgets.

   For the computation, merge child tables
   two groups at a time. For each pair of
   budgets add the two interval endpoints
   separately, when both intervals exist.
   Take the minimum lower and maximum upper
   endpoints at the sum budget, then use
   prefix minima and maxima to incorporate
   all smaller budgets. The common interval
   argument applies to a group of children
   as well, so this computes exact endpoints.
   To recover a witness, take the smallest
   budget with zero feasible at the component
   root and choose a mode containing that
   load. Choose a child-load sum in the child
   interval that meets the vertex degree
   interval. At a child-table merge, choose
   a budget split whose sum interval contains
   the prescribed sum. Split the sum between
   those two intervals and repeat. Each
   chosen interval then gives a recursively
   feasible load. Restore the diagonal at
   every vertex and combine the component
   solutions.

   A merge on disjoint child groups with
   :math:`a,b` vertices uses
   :math:`O((a+1)(b+1))` operations. The
   :math:`ab` terms count vertex pairs from
   different child groups, and each such
   pair is charged at most once, at its
   lowest common ancestor. There are at
   most :math:`n` merges, each with
   :math:`a+b\le n`. The vertex tables
   and the stored intermediate tables use
   at most :math:`O(n^2)` entries. The
   witness search can scan the same budget
   pairs, hence fits the same bound.
   All operations are comparisons, additions,
   and subtractions. After a common
   denominator scaling, values are integers
   bounded in magnitude by a sum of scaled
   margins. In particular the algorithm has
   polynomial bit complexity for rational
   input, and yields integral loads for
   integral input.

A largest-capacity rule may open extra diagonals
even on a three-vertex path. Let the leaf margins
be two and two and the center margin three, with
no free diagonal and offered capacity equal to
each vertex margin. Opening only the center cannot
saturate the four units required by the leaves.
Opening either leaf suffices: its edge carries
one, the other edge carries two, and the opened
diagonal supplies the remaining unit at that leaf.



.. prf:corollary:: Approximation scheme for fixed charges on a forest core
   :label: cor-finite-design-forest-fixed-charge-fptas

   In the symmetric forest model of
   :prf:ref:`prop-finite-design-forest-fixed-charge-expansion`,
   give each offered diagonal a nonnegative
   rational opening fee :math:`p_v`. Some vertices
   may be ineligible for opening, with their free
   diagonal capacities retained. For any rational
   :math:`0<\varepsilon\le1`, a fully polynomial
   approximation scheme either certifies
   infeasibility or returns a saturated transport
   and opening set of cost at most
   :math:`(1+\varepsilon)\operatorname{OPT}`.
   It returns a zero-cost solution if the optimum
   is zero. For a larger tolerance one may use
   :math:`\varepsilon=1`.

.. prf:proof::

   First consider nonnegative integer fees up to a
   budget :math:`H`. Use the forest interval
   computation with an at-most cost budget rather
   than an opening count. The closed mode uses
   budget zero at its vertex. The open mode uses
   its fee :math:`q_v` and is present only for
   eligible vertices with :math:`q_v\le k` at
   budget :math:`k`. The child sum intervals for
   these modes use budgets :math:`k` and
   :math:`k-q_v`, respectively. They are nested,
   so the same overlap and reconstruction
   arguments apply, also when :math:`q_v=0`.
   Ineligible vertices retain the closed mode.
   With tables of length at most
   :math:`H+1`, the child merges take
   :math:`O(n(H+1)^2)` exact operations and
   :math:`O(n(H+1))` storage. Each component
   can minimize its cost independently. The
   instance fits the budget exactly when these
   minimum costs are available and sum to at
   most :math:`H`.

   Check saturation with all eligible diagonals
   open. Failure makes the instance infeasible,
   since opening a diagonal only adds capacity.
   Also check saturation using only eligible
   zero-fee diagonals. If it succeeds, recover
   a zero-cost solution. Both tests can use the
   interval calculation with zero fees for the
   allowed openings in the test and budget zero.

   Otherwise let :math:`M` be the smallest
   positive fee for which enabling every eligible
   diagonal of fee at most :math:`M` permits
   saturation. It exists after the two checks
   and can be found by binary search among
   the distinct positive eligible fees.
   Every feasible purchase has some fee at
   least :math:`M`, and opening all eligible
   diagonals of fee at most :math:`M` costs
   at most :math:`nM`. Thus

   .. math::

      M\le \operatorname{OPT}\le nM.

   Consider guesses from :math:`M` to
   :math:`nM`, doubling at each step and
   capping the last guess at :math:`nM`.
   The sequence has :math:`O(\log(n+1))`
   terms. For each guess :math:`U`,
   temporarily disable openings with
   :math:`p_v>U` and set

   .. math::

      \Delta=\frac{\varepsilon U}{2n},\qquad
      q_v=\left\lfloor\frac{p_v}{\Delta}\right\rfloor,
      \qquad H=\left\lfloor\frac{2n}{\varepsilon}\right\rfloor.

   Run the integer budget algorithm with
   budget cap :math:`H` and recover a
   minimum scaled-cost feasible opening
   set when one exists within the cap.
   A scaled fee of zero allows an opening
   in that run even when its true fee
   is positive. This does not affect the
   initial test for true zero cost. Among
   the recovered sets, return one of
   minimum cost in the original fees.

   For the first guess at least
   :math:`\operatorname{OPT}`, we have
   :math:`\operatorname{OPT}\le U\le
   2\operatorname{OPT}`. An original
   optimal set :math:`S^\star` is
   eligible for this run because no
   individual fee exceeds its total cost.
   Its scaled cost is at most
   :math:`\lfloor U/\Delta\rfloor=H`.
   The recovered set :math:`S` therefore
   satisfies :math:`q(S)\le q(S^\star)`,
   where :math:`q(A)=\sum_{v\in A}q_v`.
   Writing :math:`p(A)=\sum_{v\in A}p_v`,
   the rounding error is bounded by

   .. math::

      p(S)
      \le \Delta q(S)+n\Delta
      \le p(S^\star)+\frac{\varepsilon U}{2}
      \le (1+\varepsilon)\operatorname{OPT}.

   This run produces a feasible witness
   and the final comparison can only
   improve its true cost.

   The budget cap is
   :math:`O(n/\varepsilon)`, independent
   of the numerical sizes of the fees.
   Tables for transport use only
   comparisons, sums and differences of
   the capacity data. After a common
   denominator scaling, their magnitudes
   are bounded by a sum of the scaled
   margins. The bit length of a common
   denominator is bounded by the sum of
   the input denominator lengths. The
   fee ratios, their exact floors, and
   the original cost comparisons also
   use polynomial bit lengths. The
   guesses add at most
   :math:`O(\log(n+1))` bits to the
   numerator of the initial fee bound,
   and a common denominator for summing
   original fees has bit length bounded
   by their total denominator length.
   The claimed running time is therefore
   polynomial in the binary input length
   and :math:`1/\varepsilon`.



.. prf:proposition:: Strong hardness of uniform fixed charges on bipartite cores
   :label: prop-finite-design-fixed-charge-packing-hardness

   Let :math:`\mathcal{F}` be a family of
   three-element subsets of a finite universe
   :math:`U`, with every element of
   :math:`U` in at least one member.
   In the fixed-charge model of
   :prf:ref:`prop-finite-design-fixed-charge-diagonal-expansion`,
   take the symmetric incidence graph with
   one vertex per set and one per element.
   The only non-diagonal edges connect a set
   to its three elements. Give set vertices
   margin three, no free diagonal, and offered
   diagonal capacity three at fee one. Give
   element vertices margin one and no diagonal
   capacity. Then the minimum number of
   openings is

   .. math::

      |\mathcal{F}|-\nu(\mathcal{F}),

   where :math:`\nu(\mathcal{F})` is the
   maximum number of pairwise disjoint
   members of :math:`\mathcal{F}`.
   Deciding whether a given opening budget
   suffices is strongly NP-complete on this
   family of symmetric bipartite cores.

.. prf:proof::

   Fix an opening set and average a saturated
   transport with its transpose. The support and
   diagonal capacities are preserved, so each
   incidence edge now has the same load in both
   directions. Each such load is at most one
   because its element vertex has margin one.
   A closed set vertex has margin three, no
   diagonal, and exactly three incidence
   edges. It must put one unit on every edge.
   Two closed sets therefore cannot share an
   element.

   Conversely, take any family of pairwise
   disjoint sets to keep closed and open the
   rest. Assign each covered element to the
   closed set containing it. Assign every
   remaining element to any set containing it.
   Such a set exists by hypothesis and must
   be open, since the element belongs to no
   closed set. Send one unit in each direction
   on every assigned incidence edge. This
   saturates each element and every closed
   set. Each open set receives at most three
   assigned elements and uses its diagonal
   for the rest of its margin. This constructs
   a saturated transport and proves the
   optimum formula.

   Reduce from three-dimensional matching
   :cite:p:`karp1972reducibility`. Tag the
   coordinate positions to give three disjoint
   copies of its ground set, each of size
   :math:`q`. Each input triple becomes a
   three-element set. A packing of
   :math:`q` such sets is exactly a
   complete three-dimensional matching.
   If every tagged label occurs and
   :math:`m=|\mathcal{F}|`, then
   :math:`m\ge q` and the opening budget
   :math:`m-q` gives the required
   equivalence.

   If a tagged label is missing, the source
   input is a no-instance. Map it to the
   fixed incidence instance from
   :math:`000,011,101,110` on three
   tagged binary coordinates with budget two.
   All six labels occur, and any two triples
   share some coordinate value, so at least
   three of its four sets must open.
   A packing of at least :math:`m-K`
   disjoint sets certifies a yes-instance
   for an opening budget :math:`K`.
   The reduction has polynomial size.
   Margins and diagonal capacities are
   at most three, the fees are one, and
   the budgets used are at most :math:`m`,
   so the hardness persists with unary
   numerical data.

Consequently a fully polynomial approximation
scheme on general symmetric bipartite cores
would give exact optima on these instances.
The opening count is an integer at most
:math:`m`, so taking
:math:`\varepsilon=1/(m+1)` makes the
permitted error less than one. Such a
scheme would imply :math:`\mathrm{P}=\mathrm{NP}`.



.. prf:proposition:: Cut-edge enumeration for uniform fixed charges
   :label: prop-finite-design-cut-edge-fixed-charge-expansion

   In the symmetric fixed-charge model, take
   nonnegative integral residual margins and
   diagonal capacities. Non-diagonal edges may
   additionally have integral capacities equal
   in both directions. Let :math:`F` be a
   set of edges whose removal leaves a forest,
   and let :math:`u_e` be the smaller of
   the two endpoint margins and any capacity
   on edge :math:`e`. Saturation and a
   minimum opening count can be found in

   .. math::

      O\!\left(n^2\prod_{e\in F}(2u_e+1)\right)

   exact operations, including recovery of
   a transport witness when one exists.
   If the original non-diagonal graph is
   bipartite, replace each factor by
   :math:`u_e+1`. For a connected
   graph with one cycle, a single edge
   from that cycle suffices.

.. prf:proof::

   For any fixed opening set admitting
   saturation, the original doubled
   transportation network has an integral
   saturated flow by network integrality.
   Averaging it with its transpose gives
   a symmetric flow with half-integer
   edge loads and the same opened
   diagonals. In a bipartite core there
   is an integral symmetric witness:
   orient the undirected edges from
   one shore to the other and impose
   the degree intervals of
   :prf:ref:`prop-finite-design-forest-fixed-charge-expansion`
   as bounds on the source and sink arcs.
   The bounded circulation with a return
   arc has integral capacities and
   integral vertices. An integral edge
   load vector restores both directions
   and the integral diagonal remainders.

   Enumerate loads :math:`t_e` on the
   cut edges from zero to :math:`u_e`
   in steps of one half or, in the
   bipartite case, one. Subtract their
   incident contributions from each
   margin, obtaining :math:`r'_v`,
   and discard tuples with a negative
   remaining margin. The free and
   opened diagonal capacities must
   be clipped separately to
   :math:`c'_v=\min(c_v,r'_v)` and
   :math:`d'_v=\min(c_v+b_v,r'_v)`.
   The forest has offered capacity
   :math:`b'_v=d'_v-c'_v` at the
   original fee. Its feasible transports
   are exactly the restrictions of
   transports with the prescribed cut
   loads. Any forest witness can restore
   those loads with the same opening set.

   Use the forest computation of
   :prf:ref:`prop-finite-design-forest-fixed-charge-expansion`
   at each tuple. For a remaining edge
   with a finite capacity, intersect
   both parent-load mode intervals
   with the same capacity interval.
   Nested intervals remain nested,
   and two overlapping intervals that
   each meet this common interval
   still overlap there. The forest
   proof and its quadratic bound
   therefore also hold with these
   limits. The grid contains a witness
   for any feasible optimum, so taking
   the smallest opening count over all
   tuples is exact.

For one cut edge, the projection at a fixed
opening set is a closed interval when
nonempty. Its endpoints are on the same grid.
In the general case, optimize the mean of
the two directed cut-edge flows over the
integral doubled network. An integral optimum
gives the symmetric endpoint after averaging.
In the bipartite case use the integral
circulation above. Thus the projection at
an at-most opening budget has at most
:math:`2u_e+1` connected components,
or :math:`u_e+1` for a bipartite core,
since each component contains a grid point.

The projection can have a gap even with
only one cycle. On a square with shores
:math:`A_1,A_2` and :math:`B_1,B_2`,
use margins :math:`(4,4)` and
:math:`(5,1)`, no free diagonals,
and offered capacity two at the
:math:`A` vertices only. The shore
totals force the opened diagonal to
carry two units at budget one. If
:math:`A_1` opens, its off-diagonal
degree is two while that of
:math:`A_2` is four. The
:math:`A_1B_1` load then ranges from
one to two. If :math:`A_2` opens, that
load ranges from three to four.
Hence the projection is
:math:`[1,2]\cup[3,4]`.
All non-diagonal edges may be unlimited.

With finite edge capacities a triangle
already suffices. Use margins
:math:`(1,2,2)`, free capacities zero,
offered capacities :math:`(0,1,1)`,
and cap every edge at one. At budget
one, opening vertex one leaves vertex
two closed, forcing the load on edge
:math:`02` to be one. Opening vertex
two leaves vertex one closed, forcing
the load on edge :math:`02` to be
zero. Both assignments saturate and
the closed triangle cannot saturate.
The projection is :math:`\{0,1\}`.
These examples use the fewest vertices
possible for a simple cycle in the
bipartite and general cases respectively.

For comparison, the pure triangle with
unlimited edges always has an interval
projection. Write :math:`L_i` for
the degree lower bound after fixing
the opening modes and use
:math:`r_i` for the upper bound.
For cut edge :math:`02` the other
loads can be chosen in
:math:`[\max(0,L_i-t),r_i-t]` for
:math:`i=0,2`, with sum between
:math:`L_1` and :math:`r_1`.
This gives the projection endpoints

.. math::

   \max\!\left(0,L_0-r_1,L_2-r_1,
               \frac{L_0+L_2-r_1}{2}\right),
   \qquad
   \min\!\left(r_0,r_2,\frac{r_0+r_2-L_1}{2}\right).

For each mode at vertex one all feasible
endpoint choices share the same upper
endpoint. If both middle modes are
feasible, the open mode's lower endpoint
is at most the closed mode's upper endpoint.
To see this, put :math:`L_1^{\rm cl}`
for the closed lower degree bound.
The sum term of the open lower endpoint
is at most
:math:`(r_0+r_2-L_1^{\rm cl})/2`
because :math:`L_i\le r_i`.
For the term :math:`L_0-r_1`,
open feasibility bounds it above
by :math:`r_2`, and it is also
at most :math:`r_0-r_1`. Their
minimum is at most their average,
which is at most
:math:`(r_0+r_2-L_1^{\rm cl})/2`.
The other single-vertex term is
symmetric. Open feasibility also
bounds the lower endpoint by
:math:`r_0,r_2`. Thus the two
mode intervals overlap since opening lowers
the middle degree bound and only increases
the upper endpoint. This proves
the claim for each budget.



.. prf:proposition:: Polynomial search for uniform fixed charges on a unicyclic core
   :label: prop-finite-design-unicyclic-fixed-charge-search

   In the symmetric uniform fixed-charge model of
   :prf:ref:`prop-finite-design-cut-edge-fixed-charge-expansion`,
   suppose a connected core has one simple cycle of
   length :math:`d`. Residual margins, diagonal
   capacities and any finite edge capacities may be
   nonnegative rationals. One can decide feasibility,
   minimize the opening count, and recover a transport
   in time polynomial in the binary input length.
   For a fixed at-most opening budget, the feasible
   cut-edge load set has :math:`O(dn^2)` connected
   components, where :math:`n` is the number of
   vertices.

.. prf:proof::

   Cut a cycle edge and number the resulting path
   :math:`v_1,\ldots,v_d`. Let :math:`q` be the
   imposed load at :math:`v_1` on the removed
   edge and reserve the same load at :math:`v_d`
   for closure. Write :math:`u` for the smaller
   of the two endpoint margins and any capacity
   of the removed edge. Restrict :math:`q` to
   :math:`[0,u]`. Each internal path edge uses
   its original bound, or the smaller endpoint
   margin if no bound was given. Denote by
   :math:`C_i` the bound on the path edge
   leaving :math:`v_i`, with
   :math:`C_d=u` for the external output
   at the last vertex.

   The trees hanging off the path are disjoint.
   At :math:`v_i` use the child-table merges
   of :prf:ref:`prop-finite-design-forest-fixed-charge-expansion`
   to compute the attainable sum of their edge
   loads at each budget :math:`b`. Write this
   interval as :math:`[A_{i,b},B_{i,b}]` when
   nonempty. For each allowed opening mode
   :math:`z\in\{0,1\}` at :math:`v_i`,
   let :math:`L_i^z` be its degree lower
   bound before accounting for the branches.
   The sum of its two path loads must then lie
   in the interval

   .. math::

      [L,U]
      =[\max(0,L_i^z-B_{i,b}),\ r_i-A_{i,b}].

   This interval is exact by addition of
   intervals. Omit this choice if it is empty.

   For fixed :math:`q`, the prefix through
   :math:`v_i`, including its hanging trees,
   has an attainable output interval at every
   at-most budget :math:`k`, or an empty set.
   Indeed, treat the first boundary load as
   fixed by subtracting :math:`q` from the
   first margin and clipping its diagonals
   as in the cut-edge proposition. Then
   root this prefix forest at :math:`v_i`
   and use its output edge as the parent load.
   The forest interval theorem applies, with
   the output also bounded by :math:`C_i`.
   For the empty prefix the output is
   just :math:`q` at every budget.

   A recurrence for the output interval at
   :math:`i,k` uses all splits
   :math:`a+b+z=k` into a preceding prefix
   budget :math:`a`, a branch budget
   :math:`b`, and the mode :math:`z`.
   The at-most budgets allow unused slack.
   If the preceding interval is
   :math:`[l(q),h(q)]` and the local
   band is :math:`[L,U]`, the candidate
   output is

   .. math::

      [\max(0,L-h(q)),\ \min(C_i,U-l(q))],

   if nonempty. Combine nonempty candidates
   by taking their minimum lower and maximum
   upper endpoints. Their union is exactly
   the prefix output interval proved above.

   For each fixed :math:`i,b,z`, find the
   activation domain of this candidate for
   every incoming budget :math:`a`. An
   activation means that some incoming load
   and some output in :math:`[0,C_i]` can
   meet the band :math:`[L,U]`. Extend the
   preceding prefix by a fixed vertex at
   :math:`v_i` with degree interval
   :math:`[\max(0,L-C_i),U]`. Its
   branches have already been accounted
   for in the band, so omit them from this
   auxiliary forest. The fixed degree
   interval is realized by upper margin
   :math:`U`, a free diagonal of
   capacity :math:`U-\max(0,L-C_i)`,
   and no offered diagonal. The incoming
   path edge retains its bound. Root
   this auxiliary forest at
   :math:`v_1`; the possible parent
   loads at budget :math:`a` are
   exactly the possible :math:`q`
   for the candidate, after intersection
   with :math:`[0,u]`. In particular,
   each activation domain is an interval,
   and one forest computation gives all
   incoming budgets. For :math:`i=1`
   the auxiliary forest is just its
   fixed vertex.

   Partition :math:`[0,u]` at the
   endpoints of all the nonempty activation
   domains, from every stage and every
   budget split, together with zero and
   :math:`u`. Within an open interval
   of the partition every active candidate
   list is fixed, including those of the
   preceding states used in later stages.
   A nonempty state has two
   :math:`1`-Lipschitz endpoints there.
   This follows by induction from the
   empty prefix, since negation, adding
   a constant, and taking the minimum
   or maximum of a fixed finite list
   preserve this Lipschitz bound.
   States with no active candidates
   throughout the interval are empty.

   For budget :math:`k` at the
   last vertex, let the output endpoints
   be :math:`l(q),h(q)` on such
   an interval. The two functions
   :math:`q-l(q)` and
   :math:`q-h(q)` are nondecreasing.
   Closure asks for
   :math:`q-l(q)\ge0` and
   :math:`q-h(q)\le0`. Each
   open interval of the partition
   therefore contributes an interval
   of feasible loads or no loads.
   The partition endpoints can
   contribute additional singletons.

   For exact decision, scale the capacities
   and margins by a common denominator.
   For any feasible opening set, the
   cut-edge proposition gives a witness
   on the half-integer grid, or on the
   integer grid for a bipartite core.
   For an open interval :math:`(a,b)`
   on the scaled grid of denominator
   :math:`s\in\{1,2\}`, the first and last
   possible grid points are
   :math:`(\lfloor sa\rfloor+1)/s` and
   :math:`(\lceil sb\rceil-1)/s`.
   Skip the interval if the first
   exceeds the last. Binary search for the first such
   point with :math:`q-l(q)\ge0`,
   then check :math:`q-h(q)\le0`
   there. If the second check fails
   there, it fails at all later grid
   points of that interval. Test
   partition endpoints separately
   when they belong to the grid.
   A successful point can be used
   in the forest witness recovery
   by prescribing equal boundary
   loads :math:`q` and restoring
   the cut edge.

   There are :math:`O(dn)`
   auxiliary forest computations,
   taking :math:`O(dn^3)`
   arithmetic operations, and
   :math:`O(dn^2)` activation
   endpoints. This proves the
   component bound. Each evaluation
   of the prefix recurrence takes
   :math:`O(dn^2)` operations.
   A decision at one budget uses
   at most :math:`O(\log(u+2))`
   evaluations per partition interval
   after scaling, as well as the
   endpoint tests. Opening budget
   feasibility is monotone, so one
   can find the minimum budget by
   another binary search. The common
   denominator has bit length bounded
   by the sum of the original
   denominator lengths. Scaled
   parameters and the interval
   calculations use numbers of bit
   length polynomial in the input
   length. The dependence on the
   grid width is logarithmic.


The same approach applies when each
connected component is a tree or has
one cycle. Saturation must hold in
each component and the minimum
opening counts add. Use the forest
algorithm for the tree components.


.. prf:corollary:: Approximation scheme for fixed charges on pseudoforest cores
   :label: cor-finite-design-pseudoforest-fixed-charge-fptas

   Suppose each connected component of the symmetric
   simple non-diagonal core has at most one cycle. With
   nonnegative rational margins, symmetric edge
   capacities and diagonal capacities, and arbitrary
   nonnegative rational opening fees, the fixed-charge
   saturation problem has a fully polynomial
   approximation scheme in the diagonal model of
   :prf:ref:`prop-finite-design-fixed-charge-diagonal-expansion`. Ineligible vertices retain
   their free diagonal capacities. For a rational
   :math:`0<\varepsilon\le1`, the scheme either
   reports infeasibility or returns a saturated
   transport and opening set with total fee at most
   :math:`(1+\varepsilon)\operatorname{OPT}`.
   It attains the exact value when
   :math:`\operatorname{OPT}=0`.

.. prf:proof::

   First assign nonnegative integer opening fees
   :math:`q_v` and a budget cap :math:`H`.
   A tree component uses the cost-budget interval
   algorithm of
   :prf:ref:`cor-finite-design-forest-fixed-charge-fptas`.
   For a one-cycle component, use the path
   and cut-edge search of
   :prf:ref:`prop-finite-design-unicyclic-fixed-charge-search`.
   Replace opening-count indices by at-most fee
   budgets from zero to :math:`H`.
   A closed vertex consumes zero budget.
   Opening vertex :math:`v_i` consumes
   :math:`q_{v_i}`, including zero when
   its integer fee vanishes. If a vertex
   is ineligible or its fee exceeds the
   current budget, omit its open mode.
   The closed mode remains available.

   At each path vertex combine the prefix
   budget :math:`a`, hanging-tree budget
   :math:`b`, and mode :math:`z`
   by

   .. math::

      a+b+w_i(z)=k,\qquad
      w_i(0)=0,\quad w_i(1)=q_{v_i}.

   These at-most budgets can absorb unused
   budget. The hanging-tree sum interval
   gives the same local degree band
   :math:`[L,U]`. For fixed
   :math:`i,b,z`, use the weighted
   forest algorithm on the auxiliary
   prefix to obtain the activation domain
   for every :math:`a`. As before, the
   last vertex in that forest has fixed
   degree band
   :math:`[\max(0,L-C_i),U]`,
   where :math:`C_i` bounds its
   external output. The vertex's
   mode fee has already been allocated
   outside this forest. For any fixed
   input load, the candidate output
   union is again an interval by the
   weighted forest result. A fee of
   zero leaves the closed and open
   child budgets equal, which preserves
   the nesting used in that result.

   For a component with cycle length
   :math:`d` there are
   :math:`O(d(H+1))` auxiliary forest
   computations, with a table of
   :math:`H+1` incoming budgets
   per computation. Thus there are
   :math:`O(d(H+1)^2)` activation
   endpoints. Use all of them to
   partition the cut-load interval.
   The two closure tests retain
   their monotonicity on each open
   partition interval, because the
   fixed candidate lists preserve
   the same Lipschitz bound. Scale
   transport data by a common
   denominator and search the
   half-integer cut-load grid, or
   the integer grid in a bipartite
   component, as in the unweighted
   search. The number of grid
   evaluations per interval is
   logarithmic in the scaled cut
   bound. Each evaluation enumerates
   :math:`O(d(H+1)^2)` budget
   splits. Each auxiliary forest run
   uses :math:`O(n(H+1)^2)` exact
   operations on at most :math:`n`
   vertices. These bounds are
   polynomial in :math:`H+1` and
   the binary length of the transport
   data.

   Find the minimum feasible
   integer budget for each component
   by binary search up to
   :math:`H`. A successful cut
   load gives a weighted forest
   witness after subtracting the
   prescribed boundary loads and
   clipping the diagonals. Restore
   the cut edge. If some component
   has no feasible budget or the
   sum of the component minima
   exceeds :math:`H`, the global
   budget fails. Otherwise the
   component opening sets and
   flows combine into a global
   minimum integer-fee witness.
   No fee is shared between
   components.

   Now use the original rational
   fees :math:`p_v`. Check all
   eligible openings for feasibility,
   and check only the true zero-fee
   openings for a zero-cost solution.
   Both tests use integer budget
   zero by giving the openings
   allowed for that test integer
   fee zero and omitting all other
   open modes. If all eligible
   openings fail, the original
   problem is infeasible. If the zero-fee
   test succeeds, return its witness.

   In the remaining positive-cost
   case, let :math:`M` be the
   smallest positive fee threshold
   at which enabling all eligible
   vertices of fee at most
   :math:`M` suffices. Use the
   same zero-budget threshold tests
   to find it by binary search among
   the distinct positive fees. As in the
   forest approximation scheme,
   :math:`M\le\operatorname{OPT}\le nM`.
   Try geometric guesses
   :math:`U` from :math:`M` up to
   :math:`nM` by doubling and
   capping the last guess. For
   each guess disable openings
   with :math:`p_v>U` and use

   .. math::

      \Delta=\frac{\varepsilon U}{2n},\qquad
      q_v=\left\lfloor\frac{p_v}{\Delta}\right\rfloor,
      \qquad H=\left\lfloor\frac{2n}{\varepsilon}\right\rfloor.

   A positive fee may round to
   zero here, without making the
   true zero-cost test pass.
   Recover a scaled optimum
   for every guess that fits the
   global budget cap. Choose the
   recovered opening set of least
   original fee, using exact
   rational cost comparisons.

   For the first guess with
   :math:`U\ge\operatorname{OPT}`,
   we have :math:`U\le2\operatorname{OPT}`.
   Every vertex of an original
   optimum remains eligible,
   and that optimum has scaled
   cost at most :math:`H`.
   The recovered scaled optimum
   has true cost at most
   :math:`\operatorname{OPT}+n\Delta
   \le(1+\varepsilon)\operatorname{OPT}`
   by the same per-vertex rounding
   bound. The final comparison
   cannot increase this cost.
   There are :math:`O(\log(n+1))`
   guesses. The common denominator
   for the transport data has
   bit length bounded by their
   total denominator lengths.
   Scaling the fee ratios and
   comparing original fee sums
   also use polynomial bit lengths,
   as in the forest case. Since
   :math:`H=O(n/\varepsilon)`,
   the scheme is fully polynomial.


.. prf:proposition:: Common load interval for a parent bridge
   :label: prop-finite-design-parent-bridge-fixed-charge-interval

   Take a symmetric fixed-charge core with arbitrary
   topology, fixed residual margins, and symmetric
   edge capacities. At a distinguished root :math:`r`,
   prescribe a load :math:`q` on an external parent
   edge, equally in both directions, with
   :math:`0\le q\le M`. For any family of allowed
   opening sets, the nonempty feasible parent-load
   intervals of its individual opening sets
   pairwise intersect. Their union is therefore a
   single closed interval, or is empty. If margins
   and finite capacities, including :math:`M`, are
   integral, the endpoints are integral.

.. prf:proof::

   Fix an opening set :math:`S`. In a symmetric
   witness write :math:`r_v` for the original
   margin and :math:`L_v^S` for the lower
   bound on the non-diagonal degree. The degree
   upper bound is :math:`r_v`. The external
   load changes both bounds at the root by
   subtracting :math:`q`, with the lower
   bound truncated at zero. We first use
   :math:`0\le q\le r_r` and clip to
   :math:`[0,M]` at the end.

   Use a doubled network with both degree
   bounds on each clone and only the
   non-diagonal edges. Feasibility of the
   left lower bounds against the right
   uppers suffices. Transposition gives
   the reverse shore test by symmetry.
   The two tests can be combined by
   the separate-shore argument of
   :prf:ref:`prop-finite-design-mandatory-transport-endpoints`,
   which permits arbitrary lower bounds
   up to the capacities. Indeed, extend
   each test flow to an unrestricted
   maximum without decreasing any
   terminal margin. This can use the
   simple source-to-sink paths in its
   signed residual difference to a
   maximum. For the two maxima, use
   the residual difference cycles
   through the sink to recover the
   right margins of the second
   without changing the left margins
   of the first. Averaging the
   resulting joint flow with its
   transpose gives a symmetric
   witness.

   In the left-only test, for a row
   set :math:`I` and right source-side
   labels :math:`Z`, the cut
   inequality bounds the sum of left
   lower bounds on :math:`I` by the
   right upper bounds on :math:`Z`
   plus edge capacities from
   :math:`I` to the complement of
   :math:`Z`. Use
   :math:`L_r^S-q` in these
   inequalities even when negative.
   In that case inequalities involving
   the root row are implied by the
   corresponding inequalities after
   that row is removed, so this is
   equivalent to truncation at zero.
   The inequalities with the root
   in both :math:`I,Z` or neither
   are independent of :math:`q`.
   Those with the root only in
   :math:`I` give lower bounds on
   :math:`q`, and those with it
   only in :math:`Z` give upper
   bounds. Thus a nonempty interval
   :math:`[a_S,b_S]` is specified
   by these two types and
   :math:`[0,r_r]`.

   Let :math:`S,T` both have
   nonempty intervals. Combine the
   nonroot left lower bounds from
   :math:`S` with the nonroot right
   lower bounds from :math:`T`,
   using the original margin uppers
   and zero root lower bounds. Each
   shore test follows from the
   corresponding feasible witness,
   and the separate-shore argument
   gives a joint flow. Let
   :math:`x` be its root left
   load and take

   .. math::

      \max(0,L_r^S-x)\le q\le r_r-x.

   This range is nonempty because
   :math:`L_r^S\le r_r`. The
   flow certifies the lower-cut
   inequalities of :math:`S`:
   it meets the altered root row
   lower bound and the root right
   upper does not enter those
   cuts. Transpose it for the
   upper-cut inequalities of
   :math:`T`: the root right
   load is now the same
   :math:`x\le r_r-q`, and
   the root row lower does not
   enter those cuts. Thus
   :math:`a_S\le b_T`.
   Exchanging the two sets gives
   :math:`a_T\le b_S`, proving
   pairwise intersection. Intersecting
   with the common parent capacity
   preserves the overlap of any two
   intervals that both remain nonempty.

   For integrality fix the opening
   set and return to the original
   doubled transport including its
   diagonals. The root clone
   margins are both variable within
   :math:`[\max(0,r_r-M),r_r]`,
   and equal automatically since
   all other margins agree between
   shores. Optimize either root
   margin in the bounded circulation
   with these bounds. Integral
   extrema follow from network
   integrality, and subtracting
   from :math:`r_r` gives
   integral parent-load endpoints.


.. prf:proposition:: Polynomial uniform fixed-charge saturation on cactus cores
   :label: prop-finite-design-cactus-fixed-charge-saturation

   Suppose the symmetric simple non-diagonal
   core is a cactus, so its blocks are
   bridges or simple cycles. With rational
   residual margins, diagonal bounds and
   symmetric finite edge limits where
   present, one can minimize the opening
   count and recover a saturated transport,
   or report infeasibility, in time
   polynomial in the binary input length.
   This minimizes any uniform nonnegative
   fixed opening fee.

.. prf:proof::

   We use a variant of the forest and
   cycle computations in which a vertex
   has a nested family of degree bands,
   one for each at-most budget. Empty
   bands are allowed. In the forest
   recurrence, split the budget between
   the local band and child sums. Before
   clipping, the parent-load interval
   is the difference of these two
   intervals, meaning all possible
   local degrees minus child loads.
   Both families are nested. Among
   feasible splits these difference
   intervals all contain the difference
   from the least nonempty budgets for
   the two families. Clipping to a
   common edge bound preserves overlap
   between any two intervals that
   remain nonempty. The endpoint
   computation and witness splitting
   therefore still apply.

   The path recurrence in
   :prf:ref:`prop-finite-design-unicyclic-fixed-charge-search`
   now uses a local band
   :math:`[L_b,U_b]` of budget
   :math:`b`, splitting the
   total budget into :math:`a+b`
   with :math:`a` for the prefix.
   At fixed input load the candidate
   interval union is an interval by
   the generalized forest computation:
   subtract the input load from the
   first vertex's bands and intersect
   with nonnegative degrees to retain
   nesting. For activation at a
   particular local band, replace
   the last vertex by the fixed
   band :math:`[\max(0,L_b-C),U_b]`
   for output cap :math:`C`.
   The reversed forest computation
   gives the activation intervals
   for all prefix budgets. Thus
   the activation partition and
   Lipschitz search of the cycle
   theorem continue to apply.
   Fixing a budget allocation gives
   fixed degree bands. With integral
   band endpoints and edge caps,
   the doubled bounded circulation
   has an integral witness whose
   transpose average is half-integral.
   This justifies the same cut-load
   grid for the generalized cycle
   computation.

   Root the block tree at a vertex
   and work upwards. A vertex
   message gives its possible
   incoming total load from its
   parent block, at each budget.
   It includes the vertex's own
   degree law and opening charge.
   A child block message instead
   gives the total load from that
   block at its root articulation.
   It includes neither the
   articulation's opening charge
   nor its degree law, apart
   from using its margin as a
   common upper bound on this
   contribution. At a vertex,
   the block intervals combine
   by budget splits and sums,
   and the local opening modes
   give its parent-load interval
   by the forest recurrence.

   For a block, every nonroot
   vertex already supplies the
   nested bands for the load
   it receives from that block.
   A bridge block simply uses
   its child vertex's band
   clipped to the edge and
   articulation bounds. For a
   cycle block, use the generalized
   cycle computation with the
   root's local band prescribed
   separately, at zero local
   budget cost.

   At a fixed block budget, the
   possible articulation loads
   form an interval, by
   :prf:ref:`prop-finite-design-parent-bridge-fixed-charge-interval`
   on the original descendant
   graph of that block. Set the
   artificial root's margin to
   its original margin, give it
   no diagonal, and let an
   external load fill the rest
   of its margin. This changes
   articulation load to
   margin minus external load
   without changing the
   descendants. The lemma
   also gives integral endpoints
   after a common denominator
   scale. Find a witness load
   by allowing the root band
   from zero to its margin.
   If there is no witness, the
   message is empty. Otherwise
   the floor of the witness
   load is still in the interval
   in scaled units. Find each
   endpoint by binary search
   on the integral grid on
   its side of this feasible
   point, testing a load by
   fixing the root band to
   that singleton. The two
   integral searches use interval
   membership, while each
   local cycle search may use
   a half-integer cut load.

   For :math:`H=n` store all
   budgets up to :math:`H`.
   After scaling let :math:`R`
   be the largest vertex margin.
   Each block builds its message
   once, using at most
   :math:`O((H+1)\log(R+2))`
   local feasibility or witness
   queries. These queries use
   the stored vertex bands and
   do not call any descendant
   block again. Each query has
   polynomial complexity in
   :math:`n,H` and the binary
   transport data by the
   generalized forest and cycle
   computations. The block
   tree has linearly many
   nodes. At the global root
   choose the least budget
   admitting incoming load
   zero.

   Recover a witness downwards
   by choosing a stored budget
   split and load in each
   interval merge, and solving
   each reached block once with
   its required articulation
   load. A reconstruction query
   may prescribe a nonintegral
   load in the scaled units.
   Forest splits use only
   sums, differences and
   endpoints. A cycle query
   can double the denominator
   once, by scaling its input
   to integers and using the
   half-integer cut grid.
   Along any descent there
   are at most :math:`n`
   such doublings, so the
   bit lengths remain
   polynomial. Components
   are independent and their
   minimum counts add.



.. prf:corollary:: Approximation scheme for fixed charges on cactus cores
   :label: cor-finite-design-cactus-fixed-charge-fptas

   In :prf:ref:`prop-finite-design-cactus-fixed-charge-saturation`,
   allow arbitrary nonnegative rational opening fees
   and ineligible openings. For every rational
   :math:`0<\varepsilon\le1` there is a fully
   polynomial approximation scheme. It reports
   infeasibility exactly, or returns a saturated
   transport and an opening set of cost at most
   :math:`(1+\varepsilon)\operatorname{OPT}`.
   When the optimum is zero, the returned cost
   is zero.

.. prf:proof::

   First fix nonnegative integer fees
   :math:`q_v` and a cap :math:`H` on the
   total fee. Replace the opening-count
   indices of the cactus computation by
   at-most cost budgets from zero to
   :math:`H`. Closing a vertex uses
   zero units of budget, and opening
   uses :math:`q_v`. Ineligible
   vertices retain the closed mode
   and its free diagonal. A local
   open band enters as soon as the
   budget reaches its fee, so every
   family of local bands is nested.
   This also applies to a zero fee.

   The bridge-interval proposition
   holds for any family of opening
   sets, hence for those within
   each cost budget. The generalized
   forest and cycle computations
   need only nested budget bands
   and splits of an at-most
   budget. On a cycle of length
   :math:`d`, the local activation
   tables have
   :math:`O(d(H+1)^2)` endpoints,
   by the same activation count as in
   :prf:ref:`prop-finite-design-unicyclic-fixed-charge-search`.
   A block uses at most
   :math:`O((H+1)\log(R+2))`
   local oracle calls, with
   :math:`R` the largest scaled
   margin, and each call uses
   only the already computed
   descendant bands. Binary
   search and witness recovery
   are unchanged, including
   the bound of one new
   denominator bit per cycle
   in a reconstruction descent.
   Thus the capped exact
   computation has time
   polynomial in the binary
   input length and
   :math:`H+1`. Use
   the least feasible budget
   at each component root.
   If one is absent or their
   sum exceeds :math:`H`,
   the global budget fails.
   Otherwise their witnesses
   combine into a global
   minimum integer-fee solution.

   Apply the scaling of
   :prf:ref:`cor-finite-design-forest-fixed-charge-fptas`
   to the original rational fees
   :math:`p_v`. First use
   budget zero tests that
   temporarily give integer
   fee zero to all eligible
   openings, and then to
   only the true zero-fee
   eligible openings. These
   detect infeasibility and
   the zero optimum,
   respectively. Return the
   zero-fee witness if present.

   Otherwise find the least
   positive threshold
   :math:`M` for which
   the eligible openings of
   original fees at most
   :math:`M` suffice.
   Then
   :math:`M\le\operatorname{OPT}\le nM`.
   Try guesses :math:`U`
   from :math:`M` to
   :math:`nM` by doubling and
   capping the last guess.
   For each guess omit openings
   with :math:`p_v>U`, put
   :math:`\Delta=\varepsilon U/(2n)`,
   and use integer fees
   :math:`q_v=\lfloor p_v/\Delta\rfloor`
   with cap
   :math:`H=\lfloor 2n/\varepsilon\rfloor`.
   A rounded fee of zero
   admits a mode only in
   the scaled run.
   Compare recovered witnesses
   by their original rational
   costs.

   For the first guess at least
   :math:`\operatorname{OPT}`,
   we have :math:`U\le2\operatorname{OPT}`.
   An original optimum is
   allowed by the restrictions
   and fits the scaled cap.
   The returned scaled
   minimum at that guess costs
   at most
   :math:`\operatorname{OPT}+n\Delta
   \le(1+\varepsilon)\operatorname{OPT}`
   in original fees, since
   each fee rounds down by
   at most one unit of
   :math:`\Delta`. The final
   original-cost comparison
   can only improve it.
   With :math:`O(\log(n+1))`
   guesses, a cap polynomial
   in :math:`n/\varepsilon`,
   and the polynomial
   bit-length bounds for
   both fee scaling and
   transport reconstruction,
   the scheme is fully
   polynomial.



.. prf:proposition:: Piecewise affine relations for two-ended paths
   :label: prop-finite-design-two-port-path-fixed-charge-relation

   Consider a path with :math:`m` internal vertices and
   finite caps on its edge loads, including its two
   external loads. Each internal vertex has nested degree
   bands with rational endpoints indexed by at-most integer
   budgets from zero to :math:`H`. Empty bands are
   allowed. For each total budget the feasible pairs of
   external loads form a union of
   :math:`O(1+m^2(H+1)^3)` pieces computable in time
   polynomial in the binary input length and
   :math:`H+1`. A piece is either an open first-load
   interval with two affine bounds on the second load,
   or a single first load with an interval for the second.

.. prf:proof::

   Denote the edge loads by :math:`x_0,\ldots,x_m` with
   external loads :math:`x_0=x` and :math:`x_m=y`.
   Scale caps and band endpoints by a common denominator.
   A path with no internal vertices uses the relation
   :math:`x=y` within the edge cap, with endpoints
   separated if necessary.

   At internal vertex :math:`i`, split its prefix budget
   into a preceding prefix budget :math:`a` and a local
   band budget :math:`b`. At-most budgets absorb any slack.
   Omit empty local bands before testing activation.
   For a nonempty band :math:`[L,U]`, write
   :math:`C_i` for the output cap. The candidate
   output interval is nonempty exactly when the incoming
   load can belong to :math:`[\max(0,L-C_i),U]`.
   This is the activation test of
   :prf:ref:`prop-finite-design-unicyclic-fixed-charge-search`,
   using the nested-band forest computation of
   :prf:ref:`prop-finite-design-cactus-fixed-charge-saturation`.
   Root the auxiliary prefix at its first vertex and use
   this fixed band at its last vertex with no local charge.
   The forest calculation gives the possible first loads
   for every :math:`a`. Each activation domain is one
   interval when nonempty, and its endpoints are integral
   in scaled units because the calculation uses sums,
   differences, minima and maxima. Intersect each domain
   with the common input cap. Partition the first-load
   range at the :math:`O(m(H+1)^2)` endpoints for all
   stages and budget splits.

   At any fixed first load the true output union for each
   prefix state is one interval by the same forest theorem,
   after subtracting the prescribed load and clipping the
   first vertex's degree bands to nonnegative degrees.
   Therefore taking extreme endpoints over its active
   candidates gives the exact interval.

   Inside one open activation cell, put
   :math:`z_i=(-1)^i x_i`. The local degree band becomes
   a difference band :math:`z_i-z_{i-1}\in[A,B]`, with
   :math:`[A,B]=[L,U]` for even :math:`i` and
   :math:`[A,B]=[-U,-L]` for odd :math:`i`. Write
   :math:`[c_i,d_i]` for the signed edge cap. With
   preceding endpoints :math:`\ell_a(x),h_a(x)`, each
   active candidate contributes

   .. math::

      [\max(c_i,\ell_a(x)+A),\
        \min(d_i,h_a(x)+B)].

   Both caps are common to all candidates. Thus the
   combined lower endpoint is the maximum of
   :math:`c_i` and the minimum uncapped lower endpoint.
   The upper endpoint is the minimum of :math:`d_i`
   and the maximum uncapped upper endpoint.

   On the open activation cell all state dependencies are
   fixed. Starting with the single load :math:`x` at the
   empty prefix, all endpoint functions and their uncapped
   extrema are continuous and nondecreasing. They consist
   of pieces that are an integral constant or :math:`x`
   plus an integral constant. This follows by induction
   under translation and minimum or maximum. Distinct
   slopes meet only at integers. Consequently the
   comparison of an uncapped extremum with its cap changes
   at most once, at an integer if the change is interior.
   Take the comparison to be whether the extremum is at
   least the cap, using a consistent choice at equality.
   Binary search on the integers strictly inside the cell
   finds the first such point when one exists. If the
   comparison already holds throughout the cell, this
   can insert a redundant split. There are at most
   :math:`2m(H+1)` comparisons per activation cell.

   Refine each activation cell at these cap switches for
   all states. Each lower state is now a constant or a
   minimum of translated lower states. Each upper state
   is a constant or a maximum of translated upper states.
   Induction gives the forms

   .. math::

      \min(c,x+d), \qquad \max(c',x+d'),

   respectively, allowing an absent term in either.
   In the lower recurrence, for example, take the minimum
   of translated constants and separately the minimum of
   translated offsets. For a chosen final budget at most
   two further splits make both endpoints affine. Reverse
   the sign of the output when needed. Evaluate the
   original recurrence separately at all activation,
   cap-switch, and final split points. This captures
   singleton slices and additional loads that may not
   occur in either adjacent open piece.

   This proves the bound on the number of pieces.
   One recurrence evaluation uses
   :math:`O(m(H+1)^2)` splits. There are polynomially
   many auxiliary forest computations, cap searches and
   symbolic recurrences. The number of evaluations in a
   cap search is logarithmic in the scaled input width.
   The common denominator has bit length bounded by the
   sum of the input denominator lengths. Scaled constants
   and offsets have polynomial bit lengths, since they
   are formed by path-length sums and differences.

A single convex piece does not suffice in general.
Give two internal vertices margin two, free diagonal
zero and offered capacity one. Set all internal and
external edge caps to one, and allow one opening.
The port pairs :math:`(0,1)` and :math:`(1,0)` are
feasible, using internal load one and opening the
vertex whose external load is zero. At their midpoint
a closed vertex needs degree two and can receive at
most :math:`1+1/2`.


.. prf:corollary:: Minimum uniform fixed charges with one theta block
   :label: cor-finite-design-theta-block-fixed-charge

   In the rational symmetric fixed-charge model, suppose
   one block is a theta graph, the union of three
   internally vertex-disjoint paths between two distinct
   hubs. All other blocks are bridges or simple cycles.
   With uniform nonnegative opening fees, feasibility,
   the minimum opening count and a transport witness can
   be found in time polynomial in the binary input length.

.. prf:proof::

   A theta block can use the nested budget-indexed degree
   bands of
   :prf:ref:`prop-finite-design-cactus-fixed-charge-saturation`
   at all its vertices. An unlimited edge can use the
   smaller endpoint margin as its cap. For a total budget,
   enumerate its
   allocations to the three paths' internal vertices and
   the two hubs. Choose one piece of the corresponding
   budget relation for each path. The six port loads
   satisfy those pieces and the two hub degree bands,
   each constraining the sum of its three incident port
   loads.

   This is a constant-dimensional linear feasibility test.
   If a piece uses an open input interval, tighten each
   strict inequality by a common slack
   :math:`0\le\delta\le1` and maximize
   :math:`\delta`. The original test succeeds exactly
   when the maximum is positive. If there are no strict
   inequalities, use ordinary feasibility. All load
   variables are bounded. Thus one can, for example,
   enumerate independent active equations and test their
   rational vertex solutions. There are polynomially
   many piece and budget tuples because the number of
   paths and hubs is fixed.

   The resulting port loads fix the boundary contributions
   at the first and last internal vertices of each path.
   Subtract them from those degree bands and clip to
   nonnegative degrees, using their sum if the path has
   one internal vertex. Then recover the internal edge
   loads and local budgets by the forest computation.
   A direct edge uses its common port load. The hub bands
   and the recovered local bands give budgets and degrees
   for reconstruction of the descendant transports.

   In the block tree this is the local oracle for the
   theta block. The root articulation may be a hub or
   an internal vertex. Use a local degree band at zero
   local charge, either the relaxed band from zero to its
   margin or a prescribed singleton. The original
   descendant network still has the parent-bridge
   interval property of
   :prf:ref:`prop-finite-design-parent-bridge-fixed-charge-interval`.
   Its articulation-load endpoints are integral after
   common scaling. A relaxed rational load witness can
   therefore be rounded down to an integral feasible
   starting point for the two endpoint searches. All
   articulation queries use the previously stored
   descendant bands.

   To recover the global witness, obtain one local
   solution at the prescribed articulation load and
   recurse with the chosen budgets and degrees.
   The rational linear test has a fixed dimension and
   bounded integer coefficients after clearing a
   common denominator from its right-hand sides.
   A vertex solution increases the denominator bit
   length by at most a constant. The subsequent
   forest recovery uses sums and differences.
   Hence the theta oracle preserves the polynomial
   bit-length and running-time bounds of the cactus
   computation, with budget cap :math:`H=n`.

The local oracle works by the same proof for a fixed
number of internally vertex-disjoint paths between
two hubs. It enumerates one piece per path and uses
two port variables per path, plus the common slack
when needed.



.. prf:corollary:: Fixed charges on blocks with bounded path decompositions
   :label: cor-finite-design-fixed-path-block-charges

   In the rational symmetric fixed-charge model, fix
   a constant :math:`p`. Suppose each nontrivial
   block is a bridge, a simple cycle, or has an
   edge partition into at most :math:`p` paths
   with pairwise disjoint interiors. The endpoints
   lie in a set of branch vertices disjoint from
   all interiors. A path with coincident endpoints
   may represent a subdivided loop, with distinct
   internal vertices. This includes subdivisions
   of fixed-size multigraphs as non-diagonal
   blocks of a simple core graph.

   For nonnegative integer fees and budget cap
   :math:`H`, one can find a minimum-fee
   saturated transport if one fits the cap, or
   certify that the cap fails, in time polynomial
   in :math:`H+1` and the binary input length.
   In particular, the minimum opening count and
   a witness for uniform fees are polynomial-time
   computable. For nonnegative rational fees and
   rational :math:`0<\varepsilon\le1`, a fully
   polynomial approximation scheme returns a
   saturated witness costing at most
   :math:`(1+\varepsilon)\operatorname{OPT}`, with
   exact infeasibility and zero-cost detection.

.. prf:proof::

   Use the degree-band formulation and the block
   tree of
   :prf:ref:`prop-finite-design-cactus-fixed-charge-saturation`.
   At integer budget cap :math:`H`, each local
   degree band is indexed by an at-most cost
   budget. The open mode first enters when the
   budget reaches its fee. A forbidden opening
   retains only its closed band, and a zero fee
   permits the open band at budget zero. The
   bands are nested, as are the vertex messages
   obtained from descendant blocks.

   For a block with a path partition, assign
   one budget to each path's internal vertices
   and one budget to each physical branch
   vertex. The decomposition has at most
   :math:`2p` branch vertices. Its budgets
   sum to at most the block budget. Each
   internal vertex occurs in exactly one
   path, and a shared endpoint has a single
   band and budget. For each path choose
   one piece from the relation of
   :prf:ref:`prop-finite-design-two-port-path-fixed-charge-relation`
   at the assigned budget. Give each path
   two port variables, even if it has
   the same endpoints as another path.
   At a branch vertex constrain the sum
   of all its incident ports by its
   chosen band. A path that starts and
   ends there contributes both of its
   port variables to that sum. A direct
   edge uses equal port loads.

   There are polynomially many piece
   and budget tuples for fixed
   :math:`p`. Each tuple gives a
   linear feasibility problem in at
   most :math:`2p` load variables.
   As in the theta test of
   :prf:ref:`cor-finite-design-theta-block-fixed-charge`,
   if any piece bounds are strict,
   maximize a common bounded slack
   and require its optimum to be
   positive. This keeps the dimension
   fixed and gives an exact rational
   test. From successful ports recover
   each path's internal loads and
   local budgets by the forest
   calculation with both port loads
   prescribed. The branch degree
   constraints couple exactly the
   resulting paths.

   The path partition can be supplied
   or found by suppressing degree-two
   vertices inside a noncycle block.
   Each vertex of degree at least
   three must already be an endpoint
   of a path in any such partition.
   Trace the chains through degree-two
   vertices from these vertices.
   Suppressing any extra degree-two
   endpoints can only decrease the
   number of paths. Bridges and pure
   cycles use their previous local
   oracles. An articulation at an
   internal path vertex needs no
   additional path endpoint.

   Use this bounded-path oracle
   at each applicable block of
   the block tree. For a message
   query the root articulation
   has a relaxed or fixed degree
   band at zero local charge,
   whether it lies at a branch
   or in a path interior. The
   charge at an articulation
   is counted in its vertex
   message only. Descendant
   constraints enter the block
   through their stored degree
   bands. Since the block
   message describes the
   original symmetric descendant
   graph, the parent-bridge
   interval theorem gives its
   interval and integral
   endpoints after common
   scaling. The same local
   endpoint searches and
   upward budget merges
   apply. After the least
   feasible root budgets
   are found, recover each
   block with its prescribed
   articulation load. The
   fixed-dimensional linear
   oracle has bounded
   integer coefficients
   after clearing the
   denominators of its
   right-hand sides, so
   it adds at most a
   :math:`p`-dependent
   constant to the common
   denominator bit length
   at each descent. Path
   and vertex splits
   use only sums,
   differences and
   comparisons.
   This preserves
   polynomial bit lengths
   across all blocks.
   To minimize the opening
   count under uniform fees,
   use artificial fee one
   at every eligible vertex.
   Then :math:`H=n` suffices.
   Evaluate the recovered
   witness in its original fees.

   For rational fees use
   the geometric threshold
   and integer rounding of
   :prf:ref:`cor-finite-design-cactus-fixed-charge-fptas`
   with the new capped
   oracle. Run the zero-budget
   tests for all eligible
   openings and for only
   the genuine zero-fee
   openings. Failure of the
   first test proves
   infeasibility. Success of
   the second returns a
   zero-cost witness. In the
   remaining positive-cost
   case a geometric guess
   :math:`U` satisfies
   :math:`\operatorname{OPT}\le U\le2\operatorname{OPT}`.
   The scaled fees are
   rounded down with step
   :math:`\varepsilon U/(2n)`
   and budget cap
   :math:`\lfloor2n/\varepsilon\rfloor`.
   This guess retains and
   fits an original
   optimum. A minimum
   scaled witness incurs
   at most
   :math:`\varepsilon U/2`
   extra original cost.
   Compare recovered
   witnesses from all
   successful guesses in
   original fees.
   Independent components
   use summed integer
   minima when testing
   the common scaled cap.
   The cap, guess count,
   and exact arithmetic
   bounds give the claimed
   approximation scheme.



.. prf:proposition:: Weak NP-completeness on parallel length-four paths
   :label: prop-finite-design-parallel-band-fixed-charge-hardness

   In the symmetric fixed-charge model, consider a
   graph formed by arbitrarily many length-four
   paths between the same two hubs, with pairwise
   disjoint path interiors. With integer margins
   and capacities and a unit fee per eligible
   opening, deciding whether an opening budget
   suffices is weakly NP-complete on this class.
   For arbitrary integer margins, capacities and
   nonnegative integer fees on this same class,
   let :math:`m` be the number of paths and
   :math:`U` the largest vertex margin.
   A saturated witness of minimum fee, or
   infeasibility, can be found in
   :math:`O(m(U+1)^4)` arithmetic operations.

.. prf:proof::

   Reduce from subset sum on positive integer
   weights. This is the zero-one equality problem
   in
   :cite:p:`karp1972reducibility`,
   whose reduction from exact cover uses
   nonnegative radix weights. Zero weights
   can be discarded. Write :math:`w_i`
   for the item weights, :math:`W=\sum_iw_i`
   for their sum, and :math:`B` for the
   target. Targets outside
   :math:`[0,W]` can be mapped to the
   fixed no-instance below with weights
   two and two and target one.

   Give the left and right hubs margins
   :math:`B` and :math:`W-B` and no
   diagonal capacity. For each item of
   weight :math:`w`, use a path
   :math:`L-a-b-c-R` capped at
   :math:`w` on every edge.
   Give the three internal vertices
   margins :math:`2w,w,2w`,
   respectively. There is no free
   diagonal. Only :math:`a,c`
   can open, each with offered
   diagonal capacity :math:`2w`.
   Set the opening budget to
   :math:`m`.

   For a fixed opening set, average a
   saturated transport with its
   transpose. This preserves
   feasibility and makes each edge
   carry the same load in both
   directions. Write
   :math:`x,p,q,y` for the four
   loads on one path, and
   :math:`d_a,d_c` for the two
   diagonal loads. The middle
   margin gives :math:`p+q=w`.
   If both endpoints of the path
   interior stay closed, their
   margins force
   :math:`p=q=w` because every
   edge is capped at :math:`w`.
   This is impossible. Thus the
   budget permits exactly one
   opening on each path.

   Adding the two outer internal
   margin equations gives

   .. math::

      x+y=3w-d_a-d_c\ge w,

   since only one diagonal may
   be used and its capacity is
   :math:`2w`. The sum of the
   hub margins is :math:`W`,
   so the inequality is tight
   on every path. The opened
   diagonal must carry :math:`2w`.
   If :math:`a` opens, then
   :math:`x=p=0`, so
   :math:`q=y=w`. If
   :math:`c` opens instead,
   then :math:`q=y=0` and
   :math:`x=p=w`. Conversely
   each such path assignment
   is feasible with its one
   opening. Therefore the paths
   with :math:`c` open give
   exactly a weight-:math:`B`
   subset and any such subset
   constructs a saturation.
   The construction uses
   polynomial binary input length.

   For the algorithm and membership
   in NP, observe that the whole
   graph is bipartite because all
   paths have even length. For
   fixed openings, the symmetric
   edge loads obey integral degree
   bands. Orient them between the
   two shores and use a bounded
   circulation with the degree
   bands on its terminal arcs,
   as in
   :prf:ref:`prop-finite-design-cut-edge-fixed-charge-expansion`.
   Circulation integrality gives
   integral edge loads whenever
   the openings are feasible. Hence an opening
   set and those bounded edge
   loads certify a yes-instance
   with polynomial bit length.

   Clip each edge cap to the
   smaller of its incident
   margins. For a path, enumerate
   its integer edge loads and
   the allowed opening modes
   of its three internal
   vertices. Store the cheapest
   internal choice for each
   feasible pair :math:`(x,y)`
   of hub loads. Its cost
   excludes both hubs.
   Each local enumeration
   costs :math:`O((U+1)^4)`
   operations.

   The global table keeps the
   minimum internal cost for
   each pair of accumulated
   hub loads. Initialize
   :math:`(0,0)` at cost zero.
   Merge a path by adding
   one of its feasible pairs
   and its cost, retaining
   the smallest cost at
   each resulting pair.
   No coordinate needs to
   exceed its hub margin.
   At the end test the
   allowed modes at the
   two hubs against the
   accumulated loads and
   add their fees once.
   Local witnesses and
   predecessor entries
   recover the transport.
   There are
   :math:`O((U+1)^2)`
   states and at most that
   many local choices per
   merge. This gives the
   claimed pseudopolynomial
   bound, with costs of polynomial
   bit length because they are
   sums of input fees. The hardness
   on this integer class
   is weak.


Consequently, even on this length-four band class a
fully polynomial approximation scheme for unit
opening fees would imply :math:`\mathrm{P}=\mathrm{NP}`.
Every constructed instance with an in-range target
is feasible on opening both eligible vertices of
every path. Choose left loads
:math:`x_i\in[0,w_i]` summing to :math:`B`
and right loads :math:`y_i=w_i-x_i`.
Use middle loads :math:`p_i=w_i` and
:math:`q_i=0` and supply the remaining
outer internal margins with the open
diagonals. This gives
:math:`\operatorname{OPT}\le2m`.
A scheme called with
:math:`\varepsilon=1/(2m+1)` would
return an integer cost less than
:math:`\operatorname{OPT}+1` and
hence solve the decision problem
exactly.



.. prf:proposition:: Grid computation for blocks with bounded branching
   :label: prop-finite-design-bounded-branch-fixed-charge-grid

   In the symmetric fixed-charge model, suppose
   residual margins and diagonal capacities are
   nonnegative integers. Finite edge capacities
   are symmetric and integral. Opening fees are
   arbitrary nonnegative rationals, and some
   openings may be forbidden. Fix :math:`h`
   and suppose each block has at most :math:`h`
   vertices of degree at least three within that
   block. Put :math:`U=2\max_v r_v`, where
   :math:`r_v` is the residual margin.
   A minimum-fee saturated transport can be
   recovered, or infeasibility certified, using

   .. math::

      O\!\left((|V|+|E|)(U+1)^{h+3}\right)

   arithmetic operations in the pseudopolynomial
   grid computation below. The number and lengths
   of paths between branch vertices are unrestricted.

.. prf:proof::

   For any fixed feasible opening set, network
   integrality gives an integral saturated flow
   on the doubled graph with the corresponding
   diagonal capacities. Averaging with its
   transpose gives half-integer symmetric
   loads using the same openings. Thus an
   optimal opening set has a witness on this
   grid. Work in doubled units for margins,
   capacities and loads, so the grid is
   integral. Leave fees in their original units.
   Every edge load and every incident load
   sum of a feasible vertex is at most
   :math:`U`. Before enumerating any loads,
   clip each edge cap, finite or unlimited,
   to the smaller incident margin.

   Use the block tree of
   :prf:ref:`prop-finite-design-cactus-fixed-charge-saturation`.
   At a vertex :math:`v`, its table at
   :math:`x` stores the minimum fee of
   its descendant grid completion when the
   parent block contributes total load
   :math:`x` there. It pays the fee
   of :math:`v` itself. A child block's
   table gives the minimum fee for each
   total load it contributes to its root
   articulation, excluding that vertex's
   degree law and fee. Missing entries
   have cost :math:`+\infty`.

   At a vertex combine child block tables
   by minimum-cost convolution of their
   load sums, keeping sums at most its
   margin. For each possible
   :math:`x`, try each such sum.
   The diagonal supplies the remaining
   margin after adding the two
   contributions. If that remainder
   lies between zero and the free
   capacity, the local charge is zero.
   If it exceeds the free capacity
   but fits the opened capacity at an
   eligible vertex, the charge is
   the opening fee. Otherwise the
   entry is infeasible.

   In a child block with root
   articulation :math:`r`, mark
   every vertex of block degree at
   least three and also mark
   :math:`r`. A bridge passes its
   child vertex's table clipped to
   the edge cap and the root margin.
   In each other block trace the
   paths between marked vertices,
   through unmarked vertices of
   block degree two. A pure cycle
   gives a single path returning
   to the marked root. Marking a
   degree-two root in any other
   block splits a path if needed.
   The paths partition the block
   edges, their interiors are
   disjoint, and there are at
   most :math:`h+1` marked
   vertices. Internal path
   vertices may themselves
   have descendant blocks,
   already included in their
   vertex tables.

   For a path of length
   :math:`\ell`, compute its
   minimum internal fee for
   every pair of port loads.
   Enumerate the first
   load from zero up to
   its edge cap, then
   move along the path.
   A state records the
   previous edge load,
   and a transition tries
   the next edge load up
   to its cap. At the
   internal vertex use
   its table entry at
   the sum of these
   two loads. The last
   load determines the
   other port. This costs
   :math:`O(\ell(U+1)^3)`
   operations over all
   first loads. A direct
   edge uses equal port
   loads at most its
   cap and has no
   internal fee.

   Process the paths of the
   block in sequence. A state
   records the accumulated
   degree sums at all
   marked vertices, with
   each sum bounded by its
   vertex margin. Combine
   a state with a path
   entry by adding each
   port to its endpoint
   sum and adding the
   path's fee. For a
   path returning to the
   same vertex, add both
   ports to that one sum.
   Parallel paths are
   processed separately.
   Keep the minimum fee
   at each new state.
   Once all paths are
   processed, add the
   vertex-table costs
   for every marked
   vertex except the
   block root. Minimize
   by the root sum to
   obtain the outgoing
   block table. Thus each
   nonroot vertex's fee
   enters once, either
   in its path interior
   or at its marked
   sum. The block root
   is charged at its
   vertex table instead.

   At a component root
   read the vertex table
   at incoming load zero.
   Independent components
   add their minima.
   Predecessor choices
   in the convolutions
   and the paths recover
   the edge loads and
   openings. Restoring
   diagonal loads and
   undoing the factor
   of two gives a
   saturated witness.
   The tables require
   grid completions at
   every intermediate
   load. This is exact
   at the global root
   by the existence of
   a global half-integer
   optimum, without
   assuming such a
   completion for every
   prescribed boundary
   load that is
   feasible over the
   reals.

   A path merge tries
   at most
   :math:`(U+1)^2`
   port pairs for each
   of at most
   :math:`(U+1)^{h+1}`
   marked-sum states.
   Across all blocks
   there are at most
   :math:`|E|` paths,
   with total length
   at most :math:`|E|`.
   Vertex merges and
   the final per-vertex
   tests take
   :math:`O((|V|+|E|)(U+1)^2)`
   operations.
   These bounds give
   the claimed running
   time, including
   witness traceback.
   Finite costs are sums
   of input fees.
   A common denominator
   for the fees has
   bit length at most
   the sum of their
   input denominator
   lengths, so the
   arithmetic uses
   polynomial bit
   lengths without
   scaling the load
   grid by those
   denominators.



.. prf:proposition:: Grid computation from a supplied tree decomposition
   :label: prop-finite-design-treewidth-fixed-charge-grid

   In the symmetric fixed-charge model, let a
   tree decomposition of width at most
   :math:`w\ge0` be
   supplied for the simple non-diagonal core.
   Residual margins and diagonal capacities
   are nonnegative integers, finite edge
   capacities are symmetric and integral,
   and opening fees are nonnegative
   rationals. Openings may be forbidden.
   Put :math:`U=2\max(\{0\}\cup\{r_v:v\in V\})`,
   where :math:`r_v` is the residual margin.
   On a nice decomposition with :math:`N`
   nodes, an exact minimum-fee saturated
   transport can be recovered, or infeasibility
   certified, using

   .. math::

      O\!\left(N(w+1)(U+1)^{2w+2}\right)

   arithmetic operations. A supplied decomposition
   with :math:`B` bags can be made nice with
   :math:`O((w+1)(B+1)+|E|)` nodes in
   polynomial preprocessing time.

.. prf:proof::

   For any fixed feasible opening set, an integral
   saturated transport exists on the doubled
   graph. Averaging with its transpose gives
   a half-integer symmetric witness with the
   same openings, as in
   :prf:ref:`prop-finite-design-bounded-branch-fixed-charge-grid`.
   Double the units of all loads, margins,
   and capacities. Keep the fees in their
   original units and clip all edge caps to
   the smaller incident margin before
   enumerating loads.

   Root the supplied bag tree. Replace
   multiple children by binary joins using
   copies of the same bag. Between distinct
   bags remove unwanted vertices before
   adding new ones, changing one vertex
   per node. The intermediate bags retain
   the width bound. Extend the root and
   leaves to empty bags using the same
   operations, and contract redundant
   copies. Give each edge one owner
   among bags containing both endpoints.
   A unary copy of that bag introduces
   the edge, with no change to its bag.
   These operations preserve the connected
   occurrence subtree of every vertex.
   The binary joins use
   :math:`O(B)` copies, the chains use
   :math:`O((w+1)(B+1))` nodes, and
   each edge needs one introduction.

   At a bag record, for each of its
   vertices, the sum of loads on
   incident edges introduced in the
   subtree below it, including the
   current node. Discard sums greater
   than the doubled margin. The
   entry is the least fee on
   vertices already forgotten below
   the bag, given these sums. Every
   edge incident to a forgotten
   vertex has its owner in that
   subtree by connectedness of the
   vertex's occurrence bags.

   An empty leaf has one entry of
   cost zero. At an introduce-vertex
   node, append a zero coordinate:
   that vertex cannot occur in the
   child subtree. At an introduce-edge
   node, enumerate loads from zero
   to the edge's clipped cap, add
   a load to both endpoint
   coordinates, and take the least
   cost for each resulting state.

   At a forget node, the removed
   vertex's incident load is complete.
   Subtract it from the margin to
   obtain the diagonal remainder.
   Charge zero if the remainder
   fits the free capacity. Charge
   the opening fee if the remainder
   needs the offered capacity,
   the vertex can open, and the
   remainder fits the opened
   capacity. Discard the state
   otherwise. Remove the coordinate
   and keep the least resulting
   cost. Each vertex has exactly
   one forget boundary, namely
   the parent of its highest
   occurrence.

   At a join, the two edge sets
   are disjoint because each edge
   has one owner. A vertex outside
   the common bag cannot occur in
   both child subtrees, so the
   vertices already charged in
   the two tables are disjoint.
   Add the two degree vectors
   coordinatewise, discarding sums
   above margins. The entry for
   each resulting vector is
   the least sum of child costs
   reaching it. Thus any fees
   for shared bag vertices are
   deferred to their forget
   nodes.

   The invariant follows by
   induction over these operations.
   At the empty root the entry
   includes all vertices and edges.
   Stored predecessor choices
   restore each edge load and the
   openings, and the remainders
   supply the diagonal flows.
   Undo the factor of two to
   obtain a symmetric transport.
   The global half-integer witness
   property guarantees that the
   grid attains the original
   optimum.

   A table contains at most
   :math:`(U+1)^{w+1}` states.
   A join tries at most
   :math:`(U+1)^{2w+2}` pairs,
   with :math:`O(w+1)` work
   per pair. The introduce-edge
   factor is at most
   :math:`U+1`, so all other
   nodes fit the same bound.
   Traceback fits it as well.
   Finite costs are sums of
   input fees, and a common
   fee denominator has bit
   length at most the sum of
   their input denominator
   lengths. Thus the arithmetic
   uses polynomial bit lengths,
   with the load grid determined
   by the integer margins.

The parallel length-four paths of
:prf:ref:`prop-finite-design-parallel-band-fixed-charge-hardness`
have a supplied width-two
decomposition. Start with
central bag :math:`\{L,R\}`
and attach one chain of bags
per path :math:`L-a_i-b_i-c_i-R`:

.. math::

   \{L,R,a_i\},\qquad \{R,a_i,b_i\},\qquad \{R,b_i,c_i\}.

Every edge is covered,
and the bags of each
vertex form a connected
subtree. Therefore an
FPTAS for the unit-fee
problem even with a
supplied width-two
decomposition would
imply :math:`\mathrm{P}=\mathrm{NP}`
by that proposition.



.. prf:proposition:: Approximation for uniform fixed charges on short parallel paths
   :label: prop-finite-design-short-path-band-ptas

   Fix constants :math:`h,L`. Suppose the
   symmetric core consists of paths with
   at most :math:`L` internal vertices
   each. Their endpoints lie among
   :math:`h` hubs, and their interiors
   are pairwise disjoint and disjoint
   from the hubs. The paths partition
   the edges. Both endpoints of a
   closed path may be the same hub.
   The margins and capacities may be
   rational. With uniform nonnegative
   fixed fees there is a polynomial
   time approximation scheme. In
   opening-count units a polynomial
   time algorithm already returns a
   saturated witness with at most
   :math:`hL` additional openings,
   or reports infeasibility.

.. prf:proof::

   Use the symmetric edge loads and
   degree bands of
   :prf:ref:`prop-finite-design-cactus-fixed-charge-saturation`.
   Caps can be clipped to incident
   margins. Enumerate the allowed
   opening modes of the hubs. For
   each path and every allowed
   internal opening mode, the
   feasible path loads form a
   bounded rational polytope.
   Its coordinates are the loads
   on at most :math:`L+1`
   edges, subject to their
   bounds and the internal
   vertex degree bands. Enumerate
   its vertices by choosing
   independent active equations.
   The dimension, number of
   inequalities and number of
   modes per path are fixed.
   The resulting rational
   vertices have polynomial
   bit length. Each supplies a
   column with its two port
   loads, its internal opening
   set, and its internal fee.
   For uniform fees use the
   opening count as the fee.

   For fixed hub modes, put
   one nonnegative variable
   on each column and require
   the variables of each path
   to sum to one. The sum
   of all incident weighted
   ports at a hub must lie
   in its degree band. A
   path returning to a hub
   contributes both of its
   ports. Minimize the
   weighted column fees,
   adding the fixed hub
   fees. This rational
   linear program is a
   relaxation because every
   feasible path load is
   a convex combination
   of vertices in its
   actual opening mode.
   If no hub choice has
   a feasible relaxation,
   the original instance
   is infeasible.

   Take an optimal extreme
   point for each feasible
   hub choice. A polynomial
   time rational linear
   programming algorithm
   suffices. To select an
   extreme solution, one
   can successively minimize
   the coordinates on the
   optimal face, fixing
   each resulting value.
   These optimizations
   remain on faces of the
   original bounded
   polytope. The final
   point is a vertex.
   The bit lengths of
   the fixed values are
   bounded by those of
   the original vertices.

   If there are
   :math:`m` paths, an
   extreme point has at
   most :math:`m+h`
   positive variables.
   Otherwise a nonzero
   perturbation on the
   support could preserve
   all :math:`m` path
   sums and all
   :math:`h` hub loads.
   A sufficiently small
   perturbation in either
   direction would stay
   feasible, contradicting
   extremality. Each path
   has at least one
   positive variable.
   Therefore at most
   :math:`h` paths
   use several columns.

   On each path open the
   union of its supported
   columns' opening sets
   and use the weighted
   average of their
   edge loads. The union
   only relaxes internal
   degree bands, so all
   supported edge
   assignments and their
   average are feasible
   in the union mode.
   Hub loads stay exactly
   as in the relaxation.
   A single-column path
   uses its original
   opening count. Every
   mixed path incurs at
   most :math:`L`
   additional openings.
   Rounding the relaxation
   of the true optimal hub
   modes and taking the
   cheapest rounded
   witness gives the
   additive bound.

   For rational
   :math:`0<\varepsilon\le1`,
   also enumerate all opening
   sets of size at most
   :math:`\lfloor hL/\varepsilon\rfloor`,
   testing saturation by
   rational flow with
   those openings fixed.
   Return an exact
   minimum if one exists
   in that range.
   Otherwise any feasible
   optimum has more than
   :math:`hL/\varepsilon`
   openings, and the
   additive bound gives
   the required
   :math:`1+\varepsilon`
   approximation. For
   fixed :math:`h,L`
   and :math:`\varepsilon`,
   the enumeration and
   linear programs use
   polynomial time. A
   positive common fee
   rescales the count
   without changing
   the guarantee, and
   a feasible witness
   has cost zero when
   the common fee is
   zero.


.. prf:corollary:: Approximation for nonuniform fixed charges on short parallel paths
   :label: cor-finite-design-short-path-band-weighted-ptas

   On the same class, arbitrary nonnegative rational
   opening fees also admit a polynomial time approximation
   scheme. It reports infeasibility exactly and attains
   the exact cost when the optimum is zero.

.. prf:proof::

   Give each column its actual mode fee. The relaxation,
   extreme-point bound and union construction of
   :prf:ref:`prop-finite-design-short-path-band-ptas`
   still apply. If :math:`hL=0`, the union incurs no
   extra cost, so feasible
   relaxations give exact
   optima in that case.
   Otherwise put :math:`A=hL` and fix
   rational :math:`0<\varepsilon\le1`.

   Enumerate thresholds :math:`\tau` from zero
   and the fees of all local path modes. For each
   threshold, enumerate at most
   :math:`\lfloor A/\varepsilon\rfloor`
   exceptional paths and fix one allowed opening
   mode on each of them. Keep only that mode's
   columns on each fixed path. On all remaining
   paths keep only modes of fee at most
   :math:`\tau`. As before, enumerate the hub
   modes. Solve every feasible relaxation at
   an optimal extreme point, round by unions,
   and compare the rounded witnesses in
   original fees.

   In an original optimum, the number of paths
   whose mode fee exceeds
   :math:`\varepsilon\operatorname{OPT}/A`
   is at most :math:`\lfloor A/\varepsilon\rfloor`.
   For a positive optimum this follows by
   summing their fees, which are nonnegative
   and together cost at most the optimum.
   For a zero optimum there are no such
   paths. Take the largest listed threshold
   at most :math:`\varepsilon\operatorname{OPT}/A`,
   and fix precisely the exceptional paths
   to their original optimal modes. All other
   optimal modes have fees at most the listed
   threshold, since their fees themselves
   are candidates. The optimum is thus
   feasible in this relaxation.

   A fixed path can mix several vertices of
   its mode polytope, and all columns have
   the same opening set, so its fee does not
   increase. For any remaining mixed path,
   each opened interior vertex belongs to
   some supported mode of fee at most
   :math:`\tau`. By nonnegativity each
   such vertex costs at most
   :math:`\tau`, and there are at most
   :math:`L` interiors. The fee increase
   is at most :math:`L\tau` per mixed
   path and at most
   :math:`A\tau\le\varepsilon\operatorname{OPT}`
   in total. The cheapest rounded result
   therefore meets the approximation
   guarantee, including the case
   :math:`\tau=0` for a zero optimum.

   Each path has a constant number of
   modes. Since the number of exceptional
   paths is bounded for fixed
   :math:`h,L,\varepsilon`, all guesses
   and rational linear programs take
   polynomial time. Every rounded feasible
   relaxation yields an original witness,
   and the guess based on an original
   optimum succeeds whenever one exists.
   This proves exact infeasibility detection.

The parallel length-four paths of
:prf:ref:`prop-finite-design-parallel-band-fixed-charge-hardness`
have two hubs and three internal
vertices per path. That family
is covered by the approximation
scheme, and its no-FPTAS
consequence continues to apply.



.. prf:proposition:: Fixed-charge approximation with a small separator
   :label: prop-finite-design-separator-fixed-charge-ptas

   Consider saturated transport with equal rational row and column
   margins :math:`r_v` at each core vertex :math:`v`. Non-diagonal
   arcs may be directed and have individual nonnegative rational
   capacities or no finite capacity. A diagonal has a free capacity
   and can increase to an offered capacity by paying a nonnegative
   rational opening fee. The underlying undirected graph joins two
   vertices when either non-diagonal arc is present.

   Suppose deletion of a set :math:`H` of :math:`h` vertices leaves
   components with at most :math:`p` positive-fee eligible diagonal
   sites each. For fixed :math:`h,p` there is a polynomial time
   approximation scheme, with exact feasibility detection and a
   saturated transport for the reported opening set. The scheme
   attains optimum cost zero whenever possible. For uniform
   positive fees there is also an additive approximation of at most
   :math:`qp` extra openings, where :math:`q=0` if :math:`h=0` and
   :math:`q=2h-1` otherwise. In the symmetric model with matched
   reciprocal capacities, one may take :math:`q=h`.

.. prf:proof::

   Open all zero-fee sites, and enumerate the opening choices in
   :math:`H`. Every arc incident at an endpoint can be clipped to
   its endpoint margin, because all flows in a saturation are
   nonnegative. Assign arcs touching a private component to that
   component, including its diagonals. Keep the arcs entirely in
   :math:`H` as a separate part; its diagonals already have fixed
   bounds. For each component enumerate the subsets of its at most
   :math:`p` positive-fee sites. A subset is a mode and its fee is
   the sum of its opening fees.

   For part :math:`i` and mode :math:`j`, let :math:`\lambda_{ij}`
   be a nonnegative weight, and let :math:`f_{ij}` be a vector of
   local flows multiplied by that weight. Impose the local finite
   flow bounds multiplied by :math:`\lambda_{ij}` and impose the
   exact private row and column margins multiplied by the same
   weight. Require :math:`\sum_j\lambda_{ij}=1` for every part.
   The weighted flows at each hub, summed over all parts and modes,
   must satisfy its original row and column equalities. The hub-only
   part has a single mode of fee zero; the enumerated hub fees
   enter the objective as a constant. This is a block-angular
   relaxation in the sense of :cite:p:`dantzig1960decomposition`.
   Minimize the weighted fees.
   A true saturation is feasible in this linear program by taking
   one mode per part. Finite bounds force :math:`f_{ij}=0` when the
   weight is zero; when the weight is positive,
   :math:`f_{ij}/\lambda_{ij}` is a feasible local flow for the
   specified mode. The number of modes per component is bounded
   by :math:`2^p` even if the component contains arbitrarily many
   vertices. Thus the bounded rational linear program has
   polynomial size in the binary input length.

   Take an optimal extreme point. Let :math:`s_i` be the number
   of positive weights in part :math:`i`. In a perturbation keep
   each normalized flow :math:`f_{ij}/\lambda_{ij}` fixed,
   changing only its weight and scaling its flow accordingly.
   Preserving each part's total weight leaves
   :math:`\sum_i(s_i-1)` degrees of freedom. The difference between
   total outgoing and incoming hub flows of a normalized local
   witness is zero, since the private row and column margins
   coincide and both sums count all arcs within that part.
   Consequently the perturbations of the :math:`2h` hub
   equalities take values in a subspace of dimension at most
   :math:`2h-1` when :math:`h>0`. When :math:`h=0` there are no
   hub equalities. If :math:`\sum_i(s_i-1)>q`, a nonzero
   perturbation preserves all hub equalities and is feasible
   in both directions for a sufficiently small step. That
   contradicts extremality. In the symmetric model a true
   saturation can first be averaged with its transpose for its
   chosen opening set. Impose reciprocal equality on the local
   flows, which leaves one independent hub equation per vertex
   and proves the bound with :math:`q=h`.

   At each part open the union of the positively weighted modes
   and use their averaged flow. Each supported mode obeys the
   union bounds, and the average meets the private and hub
   margins. A single mode costs exactly its relaxation fee;
   a part with multiple supported modes uses at most
   :math:`p` extra openings. Therefore for uniform positive fees
   the cheapest rounded witness across the enumerated hub choices
   has at most :math:`qp` additional openings. If :math:`q=0` or
   :math:`p=0` rounding is already exact. If none of the
   relaxations is feasible, neither is the original transport.

   For general fees and rational :math:`0<\varepsilon\le1`,
   assume :math:`q>0` and :math:`p>0`. Enumerate thresholds
   :math:`\tau` among zero and all private mode fees. For each
   threshold, guess at most :math:`\lfloor q/\varepsilon\rfloor`
   exceptional components and fix one mode in each of them.
   Elsewhere retain only modes of fee at most :math:`\tau`.
   Solve and round the restricted relaxations as above. In an
   optimum there are at most :math:`\lfloor q/\varepsilon\rfloor`
   private modes of fee strictly above
   :math:`\varepsilon\operatorname{OPT}/q`. Guess those modes and
   take the largest listed threshold at most
   :math:`\varepsilon\operatorname{OPT}/q`. Every other optimal
   private mode is present because its fee is among the candidates.
   The guessed relaxation therefore has cost at most
   :math:`\operatorname{OPT}`.

   A fixed mode incurs no rounding increase. On another part,
   subadditivity of the opening fee on unions bounds the increase
   by the sum of the supported fees minus their weighted sum.
   Writing :math:`c_{ij}` for a supported mode's fee, this gives

   .. math::

      \sum_{j:\lambda_{ij}>0}(1-\lambda_{ij})c_{ij}
      \ \le\ (s_i-1)\tau.

   Summing over parts gives a total increase at most
   :math:`q\tau\le\varepsilon\operatorname{OPT}`. For
   :math:`\operatorname{OPT}=0` the successful threshold is zero,
   and the rounding has fee zero. Every reported witness is
   feasible in the original problem. The number of enumerated
   cases is polynomial for fixed :math:`h,p,\varepsilon`. Rational
   linear programming finds the needed extreme points in
   polynomial time, for instance by minimizing successive
   coordinates on the optimal face as in
   :prf:ref:`prop-finite-design-short-path-band-ptas`.


The additive bound for the symmetric relaxation can approach
:math:`h` even with one charged site per component. For an integer
:math:`M\ge2`, give each hub margin :math:`M` and attach two
private leaves with margins :math:`M` and one. Neither the hub
nor the unit-margin leaf has a diagonal. The other leaf can open
diagonal capacity :math:`M` at unit fee and has no free
diagonal. The unit-margin leaf fixes one unit of hub load,
leaving required load :math:`M-1` on the eligible leaf's edge,
so every eligible leaf must open. In the relaxation it suffices to mix the closed
mode with link load :math:`M` and the open mode with link
load zero, using open weight :math:`1/M`. Conversely, a local
weight :math:`\lambda` on the open mode requires link load at
least :math:`(1-\lambda)M`. The relaxation therefore costs
:math:`h/M`, while the optimum costs :math:`h`.



The directed support bound is attained already for two hubs.
Give both hubs and three private vertices :math:`a,b,c` margin
two. Use arcs forming the paths :math:`H_0\to a\to H_1`,
:math:`H_1\to b\to H_0` and :math:`H_0\to c\to H_0`.
A fourth private vertex of margin one has both arcs to
:math:`H_1` and no diagonal. The three eligible private vertices
have zero free diagonal capacity and can open capacity two for
unit fee; the hubs have no diagonal. The arcs can be unlimited.
The fourth vertex uses one unit in each direction. The
:math:`H_1` margins then force both paths between the hubs
to carry one unit, and the :math:`H_0` margins force the same
load on the third path. Each eligible vertex needs its diagonal.
In the relaxation its closed mode carries two units on the path
and its open mode can carry zero. Thus every optimal relaxation
uses open weight one half for each of the three vertices, so
:math:`\sum_i(s_i-1)=3=2h-1`.


For unequal prescribed row and column margins the directed result
still holds. A normalized local witness's outgoing hub load minus
its incoming hub load is the fixed sum of the private column
margins minus the private row margins. Weight perturbations with
zero sum in each part cancel these constants, giving the same
rank bound. Arc capacities are clipped using the row margin of the
tail and the column margin of the head. For integral transport
data, a saturated witness for any returned opening set can also be
found by integral bipartite flow using the returned diagonal bounds.

For bounded vertex integrity :cite:p:`gima2024structural` there is a set :math:`H` for which
:math:`|H|` plus the largest component order of the remaining
underlying graph is bounded. The proposition applies with
:math:`p` at most that component order. A suitable separator can be
found by enumerating sets of bounded size if it is absent from the
input. The separator condition also allows large components with
few positive-fee sites. The length-four path family of
:prf:ref:`prop-finite-design-parallel-band-fixed-charge-hardness`
has vertex integrity at most five, so a fully polynomial
approximation scheme for the whole class would imply
:math:`\mathrm P=\mathrm{NP}`.



.. prf:proposition:: Fixed charges with one shared vertex in a symmetric core
   :label: prop-finite-design-one-hub-fixed-charge-interval

   In the symmetric saturation model, suppose that deleting one
   vertex :math:`r` leaves components with at most a fixed number
   :math:`p` of positive-fee eligible diagonal sites each. The
   private components may have arbitrary size and topology.
   A polynomial time algorithm minimizes a uniform opening fee.
   For arbitrary nonnegative rational fees there is a fully
   polynomial time approximation scheme. Both algorithms report
   infeasibility exactly and recover an opening set and saturated
   transport when feasible.

.. prf:proof::

   Open every zero-fee site. For each private component, add
   a copy of :math:`r` with its original margin and no diagonal,
   and put its original edges to that component at the copy.
   Fix a local opening subset and let :math:`z` be the total
   load from that component into the copy. Limit :math:`z` to
   the interval from zero to the margin of :math:`r`.
   Filling the remaining margin of the copy with a common
   external load in both directions puts its feasible external
   loads in the setting of
   :prf:ref:`prop-finite-design-parent-bridge-fixed-charge-interval`.
   Subtracting each external load from the root margin gives
   the possible :math:`z`. This interval can also be computed
   directly by minimizing and maximizing the common clone
   load in a bounded transportation problem. Symmetry makes it
   possible to average with the transpose to recover the witness.

   Enumerate the at most :math:`2^p` local positive-fee subsets
   of each component. By the parent-bridge interval proposition,
   at any upper cost budget the union of their feasible load
   intervals is an interval or empty. It is obtained by taking
   the smallest lower and largest upper endpoints of the
   feasible subsets within budget. The intervals of a component
   are nested as its budget increases.

   With nonnegative integer fees, fix a budget cap :math:`K`
   and combine components one by one. The interval for the
   first :math:`i` components at budget :math:`k` is the union
   over :math:`0\le b\le k` of the sums of the prefix interval
   at budget :math:`k-b` and component :math:`i`'s interval
   at budget :math:`b`. All nonempty sums contain the sum
   at the respective least feasible prefix and component budgets,
   by nesting. Thus each update is again an interval or empty,
   and its two endpoints suffice for the computation. Record
   the intermediate tables. At the root, try each allowed
   mode and subtract its fee from the budget. The remaining
   interval must meet the degree band at :math:`r` for that
   mode. Split an intersecting root load among the components
   by backtracking through budget splits and interval sums.
   At each component find a listed mode whose interval contains
   its assigned load and whose fee fits its assigned budget.
   Use the scaled fee during a scaled run. Recover the
   corresponding transport by bounded flow.
   Components with no edges to the root contribute only load
   zero when feasible.

   Given the local mode intervals, the combination uses
   :math:`O(m(K+1)^2)` exact operations for :math:`m` private
   components. Endpoint arithmetic and reconstruction have
   polynomial bit length. With a uniform positive fee, count
   openings and take :math:`K` to be the number of eligible
   vertices. A common zero fee reduces to testing saturation
   with every eligible opening.

   For the fully polynomial scheme, check feasibility with all
   openings and check for zero cost with only zero-fee openings.
   Otherwise use the fee scaling and budget cap
   :math:`K=\lfloor 2n/\varepsilon\rfloor` from
   :prf:ref:`cor-finite-design-forest-fixed-charge-fptas`,
   with :math:`n` the number of vertices. The guesses of the
   optimum and the rounding-error proof use only monotonicity of
   feasibility and the bound of :math:`n` on the number of
   openings. In each scaled run keep the original local mode
   lists restricted to allowed sites, even if some formerly
   positive fees round to zero. Their sizes remain at most
   :math:`2^p`. This gives the same approximation guarantee
   in time polynomial in the input length and
   :math:`1/\varepsilon`.

.. prf:proposition:: Directed one-hub obstruction to a fully polynomial scheme
   :label: prop-finite-design-directed-one-hub-fixed-charge-hardness

   In the directed saturation model with equal integer clone
   margins, deciding whether a given opening budget suffices
   is weakly NP-complete on a family of bipartite underlying
   cores with a shared hub and components of order four after
   hub deletion. Each component has two eligible sites with
   unit fees. A fully polynomial approximation scheme on this
   family would imply :math:`\mathrm P=\mathrm{NP}`.

.. prf:proof::

   For a subset-sum instance with positive weights :math:`w_i`
   and target :math:`B` between zero and their sum, use one
   hub :math:`r` of margin :math:`B` with no diagonal. For
   item :math:`i`, use private vertices :math:`a_i,b_i,c_i,d_i`
   each of margin :math:`w_i`. Include the directed cycle
   :math:`r\to a_i\to c_i\to d_i\to r` and the two arcs
   :math:`b_i\leftrightarrow c_i`. These non-diagonal arcs
   may all be capped at :math:`w_i`. The private vertices
   :math:`c_i,d_i` have free diagonal capacity :math:`w_i`.
   The other two have zero free capacity and can each open
   capacity :math:`w_i` at unit fee.

   Flow balance equates all four cycle arc loads to a common
   :math:`q_i` and both arcs at :math:`b_i` to a common
   :math:`s_i`. At :math:`c_i` the condition is
   :math:`q_i+s_i\le w_i`. A closed :math:`a_i` requires
   :math:`q_i=w_i`, and a closed :math:`b_i` requires
   :math:`s_i=w_i`. At least one opening is necessary.
   Opening only :math:`a_i` forces :math:`q_i=0`, and
   opening only :math:`b_i` forces :math:`q_i=w_i`.
   Both openings allow any :math:`q_i\in[0,w_i]` by choosing
   :math:`s_i=0` and filling the remaining private margins
   on the diagonals. The hub requires :math:`\sum_iq_i=B`.
   Consequently a budget of one opening per item in total is
   feasible exactly for a subset-sum yes-instance.

   A feasible opening set can be checked by bounded
   bipartite flow in polynomial time. The optimum on
   :math:`m` items is either :math:`m` or :math:`m+1`:
   accumulate whole weights in any order until the next
   weight would exceed the target. If the current weight sum
   is below target, open both sites on that next item and
   use precisely the remaining load there. Use zero load on
   the unused items. A subset-sum table up to :math:`B`
   distinguishes the two optima in :math:`O(m(B+1))`
   operations, establishing weak NP-completeness of the
   budget decision on this family. At tolerance
   :math:`1/(m+2)` even the larger feasible optimum,
   multiplied by :math:`1+\varepsilon`, increases by
   less than one. Thus an FPTAS would return the exact
   integral optimum in polynomial time.



Even reciprocal support with asymmetric capacities can leave a
gap in the possible loads of one private component at its hub.
Take the local graph of the one-item example with :math:`w_1=1`,
let the hub load vary, and add reverse arcs to its four-cycle
with a common positive capacity :math:`\eta<1/3`. If only one opening
is allowed and :math:`a_1` is closed, its incoming load from
:math:`r` is at least :math:`1-\eta`, since its only other
incoming arc is a reverse arc. If instead :math:`b_1` is
closed, the arcs between :math:`b_1` and :math:`c_1` exhaust
the margin at :math:`c_1` in both directions. Balance at
:math:`a_1` then bounds the load from :math:`r` to
:math:`a_1` by the reverse capacity :math:`\eta`. The other
outgoing arc from :math:`r` has capacity :math:`\eta`, so the
hub load is at most :math:`2\eta`. The original loads zero
and one remain possible, leaving an open gap between
:math:`2\eta` and :math:`1-\eta`.

.. prf:corollary:: Integer load grid for one directed hub
   :label: cor-finite-design-directed-one-hub-fixed-charge-grid

   With one shared hub and a fixed bound on the positive-fee
   sites per private component, the directed equal-clone
   problem admits a pseudopolynomial exact algorithm with
   integer margins and capacities and arbitrary nonnegative
   rational opening fees. If :math:`U` is the hub margin
   and :math:`m` the number of private components, the
   global table takes :math:`O(m2^p(U+1))` arithmetic operations
   after polynomial time preparation of the local mode
   intervals, where :math:`p` bounds the charged sites per
   component.

.. prf:proof::

   Open all zero-fee sites, including at the hub. For each
   fixed private opening mode, make the hub copy with
   no diagonal as before. The sum of outgoing flow at that
   copy equals the sum of incoming flow because the private
   margins on the two shores agree. The feasible common
   load is a projected interval with integral endpoints.
   Indeed, in the bipartite transportation network require all
   private terminal margins and use a variable terminal arc
   for each hub clone with bounds from zero to :math:`U`.
   Close the network with a return arc from sink to source.
   The circulating flows form a bounded integral network
   polytope after clipping capacities to the total margin.
   Minimizing and maximizing the load on the hub source arc
   gives integral endpoints. Fixing an integer load inside the
   interval preserves integral bounds and therefore admits an
   integral local witness. Keep each mode interval and its
   original fee separately.

   At each grid load, store the minimum fee over all modes
   and compatible previous grid loads. A mode with interval
   :math:`[a,b]` contributes its fee plus the minimum of the
   preceding table on :math:`[t-b,t-a]\cap[0,U]` at new
   total load :math:`t`. A sliding window minimum computes
   these minima in :math:`O(U+1)` operations for the entire
   interval, by keeping undominated values in increasing
   index order and removing expired indices. Compare the
   final costs at loads compatible with each opening mode
   of the hub, adding that mode's fee before comparing.
   Predecessor indices give the mode and load in
   each component for witness recovery. Integral bounded
   transportation with the optimal opening set fixed ensures
   that the grid includes a globally optimal witness.



.. prf:corollary:: Robust directed one-hub fixed-charge hardness
   :label: cor-finite-design-directed-one-hub-reciprocal-hardness

   The weak NP-completeness and no-FPTAS consequence of
   :prf:ref:`prop-finite-design-directed-one-hub-fixed-charge-hardness`
   hold with positive integral non-diagonal capacities on
   reciprocal bipartite support and equal clone margins. They also
   hold with symmetric capacities if clone margins may
   differ. In the latter family the private margins
   still have equal totals on the two shores within
   each component.

.. prf:proof::

   In the equal-clone construction, add a reverse arc
   of capacity :math:`\eta=1/(4m+1)` to every
   four-cycle arc for the :math:`m` items.
   Write :math:`t_i` for the total load from
   the hub to the component for item
   :math:`i`. It equals the return load,
   since all private clone margins agree.
   If :math:`b_i` stays closed, the arcs
   to and from :math:`b_i` exhaust both
   margins of :math:`c_i`. The only
   remaining non-diagonal flow at
   :math:`a_i` is to and from the hub.
   Balance there bounds both such loads
   by the reverse cap :math:`\eta`.
   The hub's outgoing arc to
   :math:`d_i` also has capacity
   :math:`\eta`. Thus
   :math:`0\le t_i\le2\eta`.
   In this case :math:`a_i` cannot
   also stay closed, since its
   margin is :math:`w_i>\eta`.

   If :math:`a_i` stays closed,
   its incoming margin is
   :math:`w_i` and its only
   incoming arc apart from the
   one from the hub has capacity
   :math:`\eta`. The two
   outgoing hub arcs have total
   cap :math:`w_i+\eta`, so

   .. math::

      w_i-\eta\le t_i\le w_i+\eta.

   Budget :math:`m` still forces
   exactly one opening per item.
   Let :math:`S` be the set of
   items with :math:`a_i` closed.
   The integral target
   :math:`B=\sum_i t_i` differs
   from :math:`\sum_{i\in S}w_i`
   by at most :math:`2m\eta<1`,
   so the two integers agree.
   Conversely all original
   witnesses remain feasible by
   leaving reverse arcs unused.
   Multiplying the margins and
   capacities by
   :math:`4m+1` makes all
   data integral without
   adding more than
   :math:`O(\log(m+1))` bits
   to each number. The graph
   retains its original
   bipartite support.

   To obtain symmetric capacities,
   start from the original
   directed construction. Replace
   a directed arc
   :math:`u\to v` of cap
   :math:`w` by the three
   symmetric cap-:math:`w`
   edges :math:`u-P-Q-v`,
   with fresh private vertices
   :math:`P,Q`. Give
   :math:`P` left and right
   margins :math:`(0,w)` and
   :math:`Q` margins
   :math:`(w,0)`, both with
   no diagonals. The only
   usable arc directions in
   this chain are
   :math:`u\to P`,
   :math:`Q\to P` and
   :math:`Q\to v`.
   Saturation forces the two
   end loads equal; the
   middle load is their
   remainder up to
   :math:`w`. Thus the
   chain represents the
   original directed arc
   exactly, with no change
   to the loads at
   its original endpoints.
   Already symmetric pairs
   may be kept.

   Each inserted pair has
   equal combined left and
   right margins and adds
   no paid site. It lies
   in its arc's private
   component after hub
   deletion. The
   odd-length replacement
   preserves bipartiteness.
   Hence this exact
   simulation preserves
   the optimum and the
   constant bound on
   private component size.

   In both families, a
   proposed opening set
   can be checked by
   bounded flow.
   The :math:`m` versus
   :math:`m+1` optimum
   bound of the original
   reduction still holds,
   since the reverse caps
   preserve the
   :math:`m+1`
   witness and the chain
   replacement is exact.
   The integer grid
   algorithm below gives
   a pseudopolynomial
   bound for both
   families. The
   original tolerance
   :math:`1/(m+2)`
   still forces an
   exact optimum.


.. prf:corollary:: Affine port grid for unequal clone margins
   :label: cor-finite-design-directed-one-hub-affine-grid

   The grid of
   :prf:ref:`cor-finite-design-directed-one-hub-fixed-charge-grid`
   also applies when the clone margins differ.
   With integer margins and capacities, left
   hub margin :math:`U`, :math:`m`
   private components and at most
   :math:`p` eligible paid sites per
   component, the global table takes
   :math:`O((m2^p+1)(U+1))`
   arithmetic operations after preparing
   the mode intervals. Fees may be
   nonnegative rationals.

.. prf:proof::

   For a fixed private mode, write
   :math:`L_j,R_j` for the sums of
   the private left and right margins
   in component :math:`j`.
   If :math:`x,y` are the outgoing
   and incoming loads at its local
   hub copy, summing the margins
   gives

   .. math::

      x-y=R_j-L_j.

   Allow the two hub terminal
   arcs to vary up to the
   corresponding original
   hub margins, with no local
   hub diagonal. All private
   margins are exact.
   Optimizing :math:`x` in
   this bounded integral
   circulation gives
   integral interval
   endpoints, and
   :math:`y` is forced
   by the displayed
   difference. Fixing an
   integer :math:`x`
   in the interval fixes
   an integer :math:`y`
   and admits an integral
   local witness.

   Combine these mode
   intervals using the
   outgoing load only.
   The sliding interval
   minima are unchanged.
   At the end, the total
   outgoing load and
   the sum of the
   differences
   :math:`R_j-L_j`
   determine the total
   incoming load.
   Test both hub margins
   with one common
   diagonal remainder
   and pay the hub
   fee if needed.
   The predecessor
   choices restore
   both terminal
   loads and all
   local witnesses.
   This uses the
   same global
   integrality
   guarantee and
   the stated
   operation bound.



.. prf:proposition:: One-hub approximation from connected fee prefixes
   :label: prop-finite-design-one-hub-connected-fee-prefixes

   Consider the one-hub directed model with rational row and
   column margins, capacities and nonnegative opening fees.
   Open the zero-fee sites and suppose each private component
   has at most :math:`p` remaining eligible sites. For each
   component and each opening mode, the set of possible
   outgoing loads at a copy of the hub is a closed interval
   or empty, with incoming load determined by the private
   margin difference. A fee prefix is the collection of all
   local modes of fee at most a given value.

   Suppose that, except on at most :math:`t` private components,
   the union of the feasible load intervals in every fee prefix
   is empty or a single interval. For fixed :math:`p,t`,
   uniform fees admit exact polynomial time minimization and
   general fees admit a fully polynomial approximation scheme.
   Both algorithms detect infeasibility exactly, and return a
   saturated transport and its opening set when feasible.

.. prf:proof::

   Assume the total row and column margins coincide, since
   otherwise saturation is impossible. Denote the hub margins
   by :math:`A_r,B_r` and each private component's totals
   by :math:`A_i,B_i`. In the setting of
   :prf:ref:`cor-finite-design-directed-one-hub-affine-grid`,
   each local outgoing hub load :math:`z_i` has
   incoming load :math:`z_i+A_i-B_i`. The local rational mode
   intervals follow by minimizing and maximizing :math:`z_i`
   in the bounded transportation network with the hub diagonal
   absent. Clip the two hub clone loads at their respective
   margins. A fixed hub mode with diagonal cap :math:`c`
   requires the sum of the outgoing loads to lie in
   :math:`[\max(0,A_r-c),A_r]`. Aggregate margin balance then
   gives the correct incoming margin after putting the common
   remainder on the hub diagonal. The same criterion holds
   for components with no incident hub edge, using load zero
   for any feasible local mode.

   Enumerate the :math:`2^p` possible paid subsets in each
   component, compute their mode intervals, and test the stated
   property at all distinct local mode fees. Enumerate one
   fixed mode per exceptional component. For fixed :math:`p,t`
   this produces only a constant number of choices. Each fixed
   component then has an interval or an empty set at any
   budget. Each remaining component also has an interval or
   an empty set at every budget, by hypothesis.

   With nonnegative integer mode fees and a budget cap, use
   the nested interval table from
   :prf:ref:`prop-finite-design-one-hub-fixed-charge-interval`.
   The interval of a prefix of components is the union of
   the sums over all compatible budget splits, and all
   nonempty summands contain the sum at the two least
   feasible budgets. Check each hub mode including its fee.
   When reconstructing a load and budget for a component,
   choose a local mode of fee within that budget containing
   the recovered load. A bounded flow then produces the
   transport for that mode. Choosing the cheapest original
   witness across the guesses gives an exact answer for unit
   fees, where the number of eligible sites suffices as a
   budget cap. A common positive fee amounts to rescaling.
   A zero optimum or infeasibility can be tested directly
   by saturating with only zero-fee openings or with all
   openings, respectively.

   For rational fees, proceed as in the fee-bracketing proof
   of :prf:ref:`cor-finite-design-forest-fixed-charge-fptas`.
   If the optimum is positive, find the least positive
   site fee :math:`M` such that opening all sites of fee at
   most :math:`M` permits saturation. With :math:`n` original
   vertices, :math:`M\le\operatorname{OPT}\le nM`. Starting
   from :math:`M`, double guesses :math:`U` up to :math:`nM`,
   including the endpoint. In a scaled run use
   :math:`\Delta=\varepsilon U/(2n)` and budget cap
   :math:`\lfloor 2n/\varepsilon\rfloor`. Discard whole local
   and hub modes of actual fee greater than :math:`U`.
   Give every other mode with actual total fee :math:`f`
   the integer fee :math:`\lfloor f/\Delta\rfloor`.
   A scaled budget retains a prefix of the original
   full-mode fee order, since the truncation and the
   rounding threshold both bound that same fee. Thus the
   interval hypothesis still holds for every nonexceptional
   component. Use the interval algorithm at the scaled
   fees, and compare the recovered candidates by the
   original fees.

   For the first guess with :math:`U\ge\operatorname{OPT}`,
   all the original optimum's modes survive and their
   scaled total fits the cap. The guessed exceptional
   modes can be chosen as in that optimum. There is one
   mode per private component and one at the hub, at most
   :math:`n` altogether. Undoing the round-down adds less
   than :math:`n\Delta\le\varepsilon\operatorname{OPT}`
   to the unscaled value of the minimum scaled cost.
   All rational calculations have polynomial bit length.
   The budget table is polynomial in :math:`n` and
   :math:`1/\varepsilon`, with a constant factor from
   mode enumeration for fixed :math:`p,t`.

A sufficient condition for a component's fee prefixes to be
intervals is local feasibility with only its zero-fee sites
open. Every local mode then contains the nonempty free-mode
interval, by monotonicity in the diagonal capacities. The
fee-prefix test also allows components for which positive-fee
openings are locally mandatory. In the directed hardness
construction of
:prf:ref:`prop-finite-design-directed-one-hub-fixed-charge-hardness`,
each component fails the test at fee one.

The order of full-mode fees can differ from the order obtained
by summing separately rounded site fees. For a directed example,
give the hub :math:`r` and private vertices :math:`a,b,c,u`
margin two, and give private vertices :math:`f,g` margin one.
Use the arcs on :math:`r\to a\to u\to c\to r`, the bypass
:math:`r\to c`, and both directions of each of
:math:`bc,fu,gu`. Give :math:`c,u` free diagonal capacity
two. The only other private diagonal capacities are paid,
at :math:`a,b,f,g`, with capacities equal to their margins
and fees :math:`8,8,18/5,23/5`. The hub has no diagonal.

If :math:`a` is closed, the load on its path is two,
forcing :math:`b,f,g` open and giving outgoing hub load two.
If :math:`a` is open but :math:`b` closed, the two arcs
between :math:`b` and :math:`c` exhaust the margin of
:math:`c`, so the hub load is zero. With :math:`a,b` open,
the bypass permits any hub load in :math:`[0,2]`, even
with :math:`f,g` closed. The true fee prefixes are empty
below eight, have load zero from eight up to sixteen, and
give the whole interval at sixteen or more.

With unit scaling, rounding the site fees separately gives
:math:`8,8,3,4`. At rounded budget fifteen, opening
:math:`\{b,f,g\}` gives load two and opening :math:`a` alone
gives load zero, but the bridging mode :math:`\{a,b\}` is
absent. Add a separate rigid private vertex with unit margin
and reciprocal arcs to the hub to require the gap component
to carry load one. The false interval hull at budget fifteen
would then certify a load that the rounded modes cannot
supply. The unit scaling occurs in the displayed scheme with
eight vertices, tolerance one half and guess thirty-two.
Rounding the whole fees instead gives scaled fee sixteen
to both :math:`\{a,b\}` and :math:`\{b,f,g\}`, preserving
the true prefix order.



.. prf:corollary:: Strictly positive clone margins still permit one-hub hardness
   :label: cor-finite-design-positive-clone-margin-hardness

   The symmetric-capacity hardness in
   :prf:ref:`cor-finite-design-directed-one-hub-reciprocal-hardness`
   persists when both clone margins of every vertex are
   strictly positive integers. One shared hub suffices,
   and every private component has twelve vertices and two
   eligible unit-fee sites. The underlying non-diagonal
   graph is bipartite. Thus on this family the opening-budget
   decision is weakly NP-complete, and an FPTAS would
   imply :math:`\mathrm P=\mathrm{NP}`.

.. prf:proof::

   Use the subset-sum construction of
   :prf:ref:`prop-finite-design-directed-one-hub-fixed-charge-hardness`
   with positive integer weights :math:`w_i` and
   :math:`0<B<\sum_i w_i`. The endpoint targets are
   trivial. Write :math:`m` for the number of items
   and set :math:`\epsilon=1/(2m+1)`. Replace each of
   the four arcs :math:`u\to v` on an item's hub cycle
   by a private path :math:`u-P-Q-v`, putting capacity
   :math:`w_i` in both directions on each edge. At
   :math:`P` use row and column margins
   :math:`(\epsilon,w_i+\epsilon)` and at :math:`Q`
   use :math:`(w_i+\epsilon,\epsilon)`. Give both
   auxiliaries a free diagonal of capacity :math:`\epsilon`
   and no offered opening. Keep the existing symmetric edge
   between :math:`b_i,c_i`, the original margins, and
   the original opening choices.

   A directed witness of load :math:`x` on a replaced
   arc extends with loads :math:`x,w_i-x,x` on
   :math:`u\to P,Q\to P,Q\to v`, respectively, and with
   auxiliary diagonal loads :math:`\epsilon`.
   Conversely write :math:`f_{ab}` for entries in a
   saturated expanded transport. The effective load across
   a replacement path is

   .. math::

      x=f_{uP}-f_{Pu}=f_{Qv}-f_{vQ}.

   The equality follows by summing the auxiliary
   row-minus-column imbalances. At :math:`P` the imbalance
   is :math:`-w_i`, so the signed middle load is
   :math:`f_{PQ}-f_{QP}=x-w_i`. The middle and end
   edge caps imply :math:`0\le x\le w_i`.
   The two reverse end loads :math:`f_{Pu},f_{vQ}`
   are each at most :math:`\epsilon`.

   The original private vertices have equal row and
   column margins. Their balance therefore equates the
   effective loads around the hub cycle to a common
   :math:`q_i` and the two directed loads on
   :math:`b_ic_i` to a common :math:`s_i`.
   The row at :math:`c_i` gives
   :math:`q_i+s_i\le w_i`. At a closed :math:`a_i`,
   at most :math:`\epsilon` of its row escapes into
   the path toward its predecessor in the reverse
   direction. Its other exit has load at least
   :math:`w_i-\epsilon` and therefore
   :math:`q_i\ge w_i-2\epsilon>0`. At a closed
   :math:`b_i`, the entire row uses the unchanged
   edge, so :math:`s_i=w_i` and :math:`q_i=0`.
   Both sites cannot be closed.

   A budget of :math:`m` thus opens exactly one site
   per item. Let :math:`y_i=w_i` when :math:`a_i`
   stays closed and :math:`y_i=0` otherwise. Then
   :math:`0\le y_i-q_i\le2\epsilon`. The hub has
   no diagonal. Its outgoing load is :math:`q_i`
   plus the two reverse end corrections for each
   item, each at most :math:`\epsilon`. It follows that
   both :math:`B-\sum_iq_i` and
   :math:`\sum_i y_i-\sum_iq_i` lie in
   :math:`[0,2m\epsilon]`. In particular

   .. math::

      \left|B-\sum_i y_i\right|\le2m\epsilon<1.

   Integrality of the target and the weights gives
   :math:`\sum_i y_i=B`, proving the reverse implication.

   Multiply all transport quantities by :math:`2m+1`
   for strictly positive integer margins without changing
   the opening decisions or fees. This uses polynomial
   binary length. Each item has the four original private
   vertices and eight auxiliary vertices. Replacing cycle
   edges by paths of odd length preserves the original
   bipartition. The pseudopolynomial grid in
   :prf:ref:`cor-finite-design-directed-one-hub-affine-grid`
   applies, and fixed-opening saturation is verifiable by
   bounded flow. The original directed witnesses with at most
   :math:`m+1` openings extend, so the optimum still lies
   between :math:`m` and :math:`m+1`. An FPTAS with
   :math:`\varepsilon=1/(m+2)` would return the exact
   optimum and decide subset sum.


.. prf:corollary:: Hardness when all clone margins are nearly equal
   :label: cor-finite-design-near-equal-clone-margin-hardness

   Fix any rational :math:`\delta>0`. The hardness of
   :prf:ref:`cor-finite-design-positive-clone-margin-hardness`
   persists when all row and column margins, across all
   vertices, lie in a common interval
   :math:`[M,(1+\delta)M]` for some positive integer
   :math:`M`. The non-diagonal capacities can be symmetric
   and integral, there can be one shared hub, and every
   private component can have at most 24 vertices.
   The underlying graph can be bipartite.

.. prf:proof::

   Start with the positive-integer instance of
   :prf:ref:`cor-finite-design-positive-clone-margin-hardness`.
   Let :math:`R` be its largest clone margin and choose
   a positive integer :math:`M` with :math:`M\ge R/\delta`.
   Increase both original clone margins at every vertex
   by :math:`M`. At each vertex :math:`v` attach one new
   leaf with both clone margins equal to :math:`M`.
   Give its edge to :math:`v` capacity :math:`M` in both
   directions. The leaf has no diagonal and no other
   incident arcs. The original diagonal capacities and
   fixed fees remain as before.

   In every saturation the leaf must send exactly
   :math:`M` units to :math:`v` and receive exactly
   :math:`M` units from it. Removing the leaves and these
   forced loads restores precisely the original margins
   at both clones of every original vertex. Conversely,
   adding those fixed loads extends every original witness
   without changing its opening set. The optima agree,
   including for every specified opening budget.

   All margins are at least :math:`M` and at most
   :math:`M+R\le(1+\delta)M`. The integer
   :math:`M=\lceil R/\delta\rceil` has polynomial binary
   length for a fixed rational tolerance. Pendant leaves
   preserve bipartiteness. After deleting the original
   shared hub, each old private component has doubled its
   number of vertices at most, and the hub's leaf becomes
   an isolated component. The number of paid sites in a
   component and the maximum cost of the exhibited
   witnesses stay as before. The decision and no-FPTAS
   conclusions therefore carry over to the padded
   instances.



.. prf:corollary:: Two-hub fixed-charge hardness with singleton components
   :label: cor-finite-design-two-hub-singleton-hardness

   Symmetric fixed-charge saturation with equal clone margins
   is weakly NP-complete on a family of complete bipartite
   cores with one shore of size two. Every leaf has the
   same margin, the same offered diagonal capacity and a unit
   opening fee. The two edge capacities incident to each
   leaf are strictly positive integers. No FPTAS exists
   on this class unless :math:`\mathrm P=\mathrm{NP}`.
   The class admits the PTAS of
   :prf:ref:`prop-finite-design-separator-fixed-charge-ptas`
   with two shared vertices and one positive-fee site per
   private component.

.. prf:proof::

   Let a leaf have margin :math:`M` and reciprocal edge
   caps :math:`a_i,M-a_i` to the two hubs, with
   :math:`0<a_i<M`. Its free diagonal is zero, and its
   offered cap is :math:`M`. Both hubs have no diagonal.
   By averaging with the transpose at fixed opening set
   one may use symmetric edge loads. A closed leaf has
   both incident edges at capacity. An open leaf may
   reduce each incident load independently by any amount
   between zero and that edge's capacity, filling the
   missing leaf margin on its diagonal. Write the hub
   margins as their incident-capacity sums minus deficits
   :math:`D_1,D_2`. A negative deficit is infeasible
   because the incident caps already fall short of that
   hub's margin. For nonnegative deficits, an opening set
   :math:`S` allows saturation exactly when

   .. math::

      \sum_{i\in S}a_i\ge D_1,\qquad
      \sum_{i\in S}(M-a_i)\ge D_2.

   If these inequalities hold, split each required deficit
   into the allowed reductions in its own shore. The two
   splits are independent and can use integral reductions
   for integral data.

   Reduce from subset sum with :math:`n` positive
   integer weights :math:`w_i` and integer target
   :math:`0\le B\le\sum_i w_i`. Use :math:`2n` leaves:
   one with :math:`a_i=w_i+1` for every weight and
   :math:`n` further leaves with :math:`a_i=1`.
   Set :math:`M=2+\max_i w_i` and

   .. math::

      D_1=B+n,\qquad D_2=nM-D_1.

   Both deficits are nonnegative. The hub margins are
   positive, since they are respectively
   :math:`\sum_iw_i-B+n` and
   :math:`n(M-1)-\sum_iw_i+B`.
   The two deficit inequalities add to
   :math:`|S|M\ge nM`, so a budget of :math:`n` forces
   exactly :math:`n` openings and equality in both
   inequalities. Their first capacity sum is then
   :math:`B+n` exactly when their selected original
   weights sum to :math:`B`. The extra leaves can fill
   the opening budget for any such subset of the weights.
   This proves the equivalence.

   For general integer data of the stated leaf form, a
   dynamic program stores the minimum number of openings
   at the pair of accumulated capacities, clipping each
   coordinate at its target deficit. It uses
   :math:`O(n(D_1+1)(D_2+1))` operations with
   :math:`n` now the number of leaves. The state at
   the two deficits gives the exact count or detects
   infeasibility. This proves the pseudopolynomial upper
   bound. Each constructed instance is feasible with all
   :math:`2n` leaves open, so an FPTAS at tolerance
   :math:`1/(2n+1)` would recover the exact integral
   minimum in polynomial time. Removing the two hubs
   leaves singleton components, giving the stated PTAS
   boundary.




.. prf:corollary:: Exact uniform fees with common edge capacities at each hub
   :label: cor-finite-design-two-hub-common-cap-exact

   On a symmetric core :math:`K_{2,n}` with no hub
   diagonals, suppose all edges incident to hub
   :math:`j` have the same finite capacity :math:`C_j`
   for :math:`j=1,2`. Leaf margins and free diagonal
   bounds may be arbitrary nonnegative rationals.
   Each eligible opening raises the leaf's diagonal bound
   to its full margin at a common fee. An exact minimum
   and a saturated witness, or a proof of infeasibility,
   can be found by sorting the leaf lower bounds and
   testing the resulting opening prefixes.

.. prf:proof::

   By symmetry take common loads in each direction on an
   edge. Write :math:`r_i` for the leaf margin and
   :math:`c_i` for its free diagonal bound, clipped to
   :math:`r_i`. Its total along the two hub edges has
   upper bound :math:`u_i=\min(r_i,C_1+C_2)`.
   The lower bound if closed is :math:`l_i=r_i-c_i`,
   and zero if opened. A leaf with :math:`l_i>u_i`
   must open; if it is ineligible, saturation is
   impossible. After the forced openings, use lower
   bound zero on the corresponding leaves.

   Fix an opening set, let :math:`b_i` be each active
   lower bound, and write :math:`x,y` for the two
   hub margins and :math:`T=x+y`. Define

   .. math::

      L=\sum_i b_i,\quad U=\sum_i u_i,\qquad
      A_j=\sum_i(b_i-C_j)_+,\quad
      V_j=\sum_i\min(C_j,u_i)\quad(j=1,2).

   Then the mode is feasible exactly when

   .. math::

      L\le T\le U,\qquad A_2\le x\le V_1,\qquad
      A_1\le y\le V_2.

   For a choice of leaf totals :math:`t_i\in[b_i,u_i]`
   summing to :math:`T`, let
   :math:`Q_j=\sum_i(t_i-C_j)_+`. The first-hub load
   at a leaf ranges from :math:`(t_i-C_2)_+` through
   :math:`\min(t_i,C_1)`. Hence its aggregate ranges
   over :math:`[Q_2,T-Q_1]`. For each threshold
   :math:`C_j` the minimum possible :math:`Q_j` is
   :math:`\max(A_j,T-V_j)`. Indeed, starting at the
   lower bounds, the available increments below that
   threshold sum to
   :math:`V_j-\sum_i\min(b_i,C_j)=V_j-L+A_j`.
   Every increment beyond that room adds to
   :math:`Q_j` one-for-one. Both minima can be met
   simultaneously by filling lower-capacity portions
   first: use available increments below the smaller
   threshold, then those between the thresholds, then
   those above the larger one. For each threshold this
   order uses all available increments below it before
   taking any above it. Thus the required first-hub
   aggregate belongs to the attainable interval
   exactly when

   .. math::

      x\ge\max(A_2,T-V_2),\qquad y\ge\max(A_1,T-V_1),

   which gives the displayed criterion. Recover the loads
   by splitting :math:`x` among the leaf intervals and
   assigning the complementary loads to the second hub.
   The leaf diagonal fills :math:`r_i-t_i`.

   The three upper bounds :math:`U,V_1,V_2` are
   independent of the openings. An opening among the
   remaining eligible leaves removes :math:`l_i`
   from :math:`L` and :math:`(l_i-C_j)_+` from
   :math:`A_j` for each :math:`j`. The latter
   scores are both nondecreasing in the first. Taking
   the largest :math:`l_i` at any fixed opening count
   therefore minimizes all three lower bounds. Test
   the prefixes in that order and return the first
   feasible witness after the forced choices. The
   procedure uses polynomial time rational arithmetic
   and minimizes the common opening fee.



.. prf:corollary:: Hardness with common edge capacities and partial openings
   :label: cor-finite-design-two-hub-partial-diagonal-hardness

   In the two-hub unit-fee model of
   :prf:ref:`cor-finite-design-two-hub-common-cap-exact`,
   allowing an opening to raise the diagonal cap only
   partway to the leaf margin gives weak NP-completeness
   for integer transport data, even with the same strictly
   positive capacity on every non-diagonal edge. This holds
   with zero free diagonals, or with an identical margin
   at every leaf and nonuniform free diagonals. For rational
   transport data the decision problem remains NP-complete.
   In either encoding an FPTAS would imply
   :math:`\mathrm P=\mathrm{NP}`.

.. prf:proof::

   Use positive integer weights :math:`w_i` and target
   :math:`0\le B\le\sum_iw_i`. Pad the source to
   :math:`2n` leaves with shifted numbers
   :math:`a_i=w_i+1` and :math:`n` copies of
   :math:`a_i=1`. Put :math:`A=\sum_i a_i`,
   :math:`D=B+n` and :math:`C=2(\max_iw_i+2)`.
   Both hub edges at every leaf are capped at :math:`C`.
   Set the closed and open lower bounds on a leaf's
   total hub load to

   .. math::

      l_i=C+a_i,\qquad l_i'=2a_i.

   This is realized with margin :math:`C+a_i` and free
   cap zero, or with a common margin :math:`2C` and
   free cap :math:`C-a_i`. In either realization an
   opening adds diagonal capacity :math:`C-a_i>0`
   and leaves a strictly positive lower bound.
   Set the hub margins and their sum to

   .. math::

      x=nC+2D,\qquad y=A-D,\qquad T=nC+A+D.

   The feasibility criterion in the proof of
   :prf:ref:`cor-finite-design-two-hub-common-cap-exact`
   applies to the active lower bounds
   :math:`l_i` or :math:`l_i'`. It only uses the
   upper bounds on the feasible total and the two
   equal edge caps. Every leaf upper bound is at least
   :math:`C`, so both hub load upper bounds are
   :math:`2nC`. The bounds :math:`x,y\le2nC` and
   :math:`x+y\le\sum_i u_i` hold since
   :math:`D<nC/2`, :math:`A\le nC/2`, and
   :math:`\sum_i u_i\ge2nC+A`. Also :math:`y<x`.
   The closed sum lower bound is :math:`2nC+A`,
   and each closed coordinate lower bound is
   :math:`A`. An opening decreases the total bound
   by :math:`C-a_i` and each coordinate lower
   bound by :math:`a_i`, since :math:`2a_i<C`.
   Saturation for an opening set :math:`S` therefore
   requires exactly the two covering inequalities

   .. math::

      \sum_{i\in S}(C-a_i)\ge nC-D,\qquad
      \sum_{i\in S}a_i\ge D.

   Their sum forces at least :math:`n` leaves open.
   A budget of :math:`n` forces equality in both,
   and the extra leaves of shifted number one complete
   any source subset to cardinality :math:`n`.
   This gives the subset-sum equivalence.

   Fixed-opening feasibility is verifiable by bounded
   transportation flow, giving membership in NP even
   for rational data. For an integral instance, first
   check the local upper bound at every leaf. A leaf
   whose closed lower bound exceeds its upper bound
   must open; reject if its opening is unavailable or
   its open lower bound also exceeds the upper bound.
   Check the global upper conditions, then subtract the
   forced fees and use the remaining deficits for the
   total load and the two hub loads. For each optional
   leaf, the closed and open lower bounds in the preceding
   fixed-mode criterion give three nonnegative integer
   reductions. A table records the minimum opening count
   for each triple of accumulated reductions, clipping
   each coordinate at its deficit. Processing a leaf
   either leaves the triple unchanged or adds its triple
   of reductions at a unit fee. The table is pseudopolynomial
   and recovers a fixed opening mode meeting all three
   lower bounds. When the edge caps are equal, the two
   hub lower bounds coincide and only the deficit for the
   smaller hub margin needs to be tracked. The constructed
   instances are feasible with all :math:`2n` openings.
   At tolerance :math:`1/(2n+1)` an FPTAS would return
   the exact integer optimum, deciding subset sum.



.. prf:corollary:: Fully polynomial approximation for full diagonal openings
   :label: cor-finite-design-two-hub-full-diagonal-fptas

   Keep the common capacities at each hub and the full
   diagonal openings of
   :prf:ref:`cor-finite-design-two-hub-common-cap-exact`.
   With arbitrary nonnegative rational opening fees, the
   problem admits an FPTAS. It detects infeasibility
   exactly and attains cost zero whenever possible.

.. prf:proof::

   First take nonnegative integer opening fees and cap
   the total budget at :math:`K`. From the fixed-mode
   criterion in
   :prf:ref:`cor-finite-design-two-hub-common-cap-exact`,
   infeasibility is immediate if the upper conditions
   fail, or if an ineligible leaf needs a forced opening.
   Open every forced eligible leaf and charge its fee.
   For the remaining eligible leaves the three relevant
   reliefs from opening :math:`i` are

   .. math::

      l_i,\qquad (l_i-C_1)_+,\qquad (l_i-C_2)_+,

   where :math:`l_i` is its closed lower bound.
   The all-closed sums after the forced openings
   determine three required relief thresholds. The
   three upper conditions remain independent of the
   remaining opening choices.

   Partition the remaining eligible leaves by their
   :math:`l_i` using the two thresholds :math:`C_1,C_2`,
   into at most three groups. Within a group, each of the
   latter two reliefs is either zero for every member
   or equals :math:`l_i-C_j`. At a fixed opening count
   in that group, all three sums are therefore
   nondecreasing functions of the sum of the opened
   :math:`l_i` values. In particular, maximizing this
   one sum maximizes all relevant reliefs for that count.

   For each group, a zero-one table stores, by opening
   cardinality and integer budget, the maximum sum of
   :math:`l_i` over the allowed selections, together
   with an attaining selection. Infeasible entries are
   empty. Enumerate the at most three group cardinalities
   and budgets whose total cost, including the forced
   charge, fits :math:`K`. Use the selected sums and
   cardinalities to compute the three aggregate reliefs
   exactly. A feasible choice exists precisely when a
   choice made from these table entries meets all three
   thresholds. The feasible opening set gives a saturated
   witness by the interval construction of the cited corollary.
   The lowest group contributes only its sum of
   :math:`l_i` values, so its cardinality index can be
   omitted. Using at-most-budget entries, the last group
   can take all budget left by the other two, giving at
   most :math:`O((n+1)^2(K+1)^2)` combinations after
   the tables are built. All operations are polynomial
   in the input length and :math:`K`.

   For rational fees, test saturation with every eligible
   site open and with only the free openings. If the
   former fails, the original instance is infeasible.
   If the latter succeeds, it gives optimum zero.
   Otherwise use the fee bracket and doubling guesses of
   :prf:ref:`cor-finite-design-forest-fixed-charge-fptas`.
   The least positive fee :math:`M` whose available
   sites permit saturation gives
   :math:`M\le\operatorname{OPT}\le nM`.
   For each guess :math:`U`, disable sites of fee greater
   than :math:`U` and round the other fees down in
   units of :math:`\varepsilon U/(2n)`. If a forced
   site is disabled, that guess has no admissible witness.
   Run the integer algorithm with cap
   :math:`\lfloor 2n/\varepsilon\rfloor`, including
   the scaled forced fees, to find a minimum scaled
   solution. Compare candidates in original fees.

   The first guess at least :math:`\operatorname{OPT}`
   is at most :math:`2\operatorname{OPT}`, so an
   original optimum is available in that run and fits
   the scaled cap. Restoring the original fees changes
   the scaled fee of any opening set by at most
   :math:`n` rounding units, because no more than
   :math:`n` leaves can open. The chosen result thus
   costs at most :math:`(1+\varepsilon)\operatorname{OPT}`.
   The number of price guesses and bit lengths are
   polynomial, and the scaled cap is polynomial in
   :math:`n` and :math:`1/\varepsilon`.



.. prf:corollary:: Full diagonal openings with common capacities at several hubs
   :label: cor-finite-design-multi-hub-common-capacity-full-open

   Let the symmetric non-diagonal graph be
   :math:`K_{h,n}`, with hubs :math:`J` on one shore
   and leaves on the other. The capacity from hub
   :math:`j` to each leaf is :math:`C_j` in both
   directions. The hub clones have equal margins
   :math:`H_j` and no diagonals. Each eligible leaf
   opening gives a diagonal cap equal to its full
   margin. With a uniform opening fee, an exact optimum
   is computable in polynomial time even for variable
   :math:`h`. With arbitrary nonnegative rational fees
   and fixed :math:`h`, the problem admits an FPTAS.
   Both return saturated transports and determine
   feasibility exactly.

.. prf:proof::

   Average a fixed-mode transport with its transpose.
   It then amounts to assigning each hub's margin
   across the leaves, with edge cap :math:`C_j`
   and each leaf total in an interval
   :math:`[b_i,u_i]`. Here
   :math:`u_i=\min(r_i,\sum_j C_j)`, the closed
   lower bound is :math:`l_i=(r_i-c_i)_+`, and the
   open lower bound is zero. A leaf with
   :math:`l_i>u_i` must open; an ineligible such
   leaf makes saturation impossible. Charge the forced
   openings and set their active lower bounds to zero.

   Use :math:`H(S)=\sum_{j\in S}H_j` and
   :math:`C(S)=\sum_{j\in S}C_j` for
   :math:`S\subseteq J`. The exact fixed-mode criteria
   are the upper and lower cut inequalities

   .. math::

      \sum_i(b_i-C(J\setminus S))_+
      \ \le\ H(S)\ \le\
      \sum_i\min(u_i,C(S))
      \qquad(S\subseteq J).

   The upper inequalities characterize a flow saturating
   the hub supplies and obeying the leaf uppers. In the
   source-to-hub-to-leaf-to-sink network, for fixed
   source-side hub set :math:`S` each leaf can be
   placed on either side of the cut. Its cheapest cut
   contribution is :math:`\min(u_i,C(S))`. Comparing
   the cut capacity against the total supply gives the
   upper condition.

   The lower inequalities characterize a flow meeting the
   leaf lowers exactly and using at most the hub supplies.
   To see this, use the same network with sink caps
   :math:`b_i` and require a flow of total
   :math:`\sum_i b_i`. For source-side hub set
   :math:`J\setminus S` the minimum cut capacity is
   :math:`H(S)+\sum_i\min(b_i,C(J\setminus S))`.
   Comparing this against :math:`\sum_i b_i` gives
   the lower condition.

   Starting from this second flow, raise the sink caps to
   :math:`u_i` and augment to a maximum. The upper
   condition ensures that the maximum saturates the hub
   supplies. Augmenting along simple source-to-sink paths
   preserves the previous flow on each leaf-to-sink
   arc, so the lowers remain satisfied. This proves
   sufficiency and gives a polynomial-time rational
   witness construction without enumerating the cuts.

   With a uniform fee, opening an eligible leaf removes
   :math:`(l_i-C(J\setminus S))_+` from the left side
   of every lower inequality. Each of these reliefs
   is nondecreasing in :math:`l_i`. Thus at a fixed
   count the eligible leaves with the largest
   :math:`l_i` give the weakest lower requirements
   simultaneously. Test these prefixes by the
   polynomial-time flows. The first feasible prefix
   is optimal, even when :math:`h` is part of the input.

   With fixed :math:`h`, the threshold values
   :math:`C(J\setminus S)` partition the
   :math:`l_i` into a fixed number of groups.
   Within each group, fixing the opening count makes
   each relief sum either zero or the sum of the
   opened :math:`l_i` minus a constant. Thus the
   maximum-sum cardinality and fee table from
   :prf:ref:`cor-finite-design-two-hub-full-diagonal-fptas`
   again retains a dominating representative for
   each group and each budget and count. Enumerate
   the group allocations and test the lower conditions.
   This is polynomial in an integer budget for fixed
   :math:`h`. True zero, feasibility with all
   openings, and forcing costs are handled by the
   same fee bracketing and scaling, giving the FPTAS
   with recovery of an original feasible transport.



.. prf:corollary:: Nonuniform fees with one capacity profile and any number of hubs
   :label: cor-finite-design-variable-hub-common-profile-fptas

   Assume the symmetric full-opening model of
   :prf:ref:`cor-finite-design-multi-hub-common-capacity-full-open`
   with rational transport data and nonnegative rational
   opening fees. A common capacity vector for all leaves
   gives an FPTAS even when the number of hubs is part of
   the input. If each edge capacity is one and the closed
   lower bounds are integers, there is an exact
   polynomial-time algorithm for arbitrary rational fees.
   In the restriction to integer opening fees, rational
   lower bounds make the unit-capacity decision problem
   weakly NP-complete already with one hub.

.. prf:proof::

   Keep ineligible leaves at their fixed lower bounds.
   Reject any ineligible leaf that must open. Pay for
   the mandatory eligible openings and remove them from
   the optional list. An upper-flow test is independent of
   the openings, and a lower-flow test with every eligible
   leaf open detects any remaining infeasibility.
   Sort the optional leaves by nonincreasing closed lower
   bound :math:`l_i`. A prefix mode is provisionally
   feasible if the lower-flow test passes with the future
   optional leaves temporarily at lower bound zero.
   This does not select or charge any future opening.

   Compare two provisionally feasible modes of the same
   prefix with :math:`k` closed optional leaves each.
   Suppose the first has the smaller sum :math:`L` of
   closed optional lowers. Every suffix that completes
   the second mode to feasibility also completes the
   first. Indeed, at a lower cut with threshold
   :math:`t=C(J\setminus S)` at least the next optional
   lower bound, no future leaf contributes. The first
   mode already satisfies this cut. At a smaller
   threshold all processed optional lowers exceed
   :math:`t`, so their cut contribution is :math:`L-kt`.
   This is no larger for the first mode. The ineligible
   leaves and the chosen suffix have the same contributions
   in both modes. The argument includes threshold ties
   and an empty suffix.

   For an integer fee budget :math:`B`, index each
   prefix table by exact spent optional fee and exact
   number closed. Store a provisionally feasible mode
   with smallest closed sum at each key. Opening the next
   leaf adds only its fee, and closing it increases the
   closed count and sum and requires a lower-flow check.
   Discard budgets above :math:`B`. If an optimum uses
   a discarded feasible prefix, the dominance argument
   replaces it by the stored mode with the same cost.
   Repeating this at each layer preserves an optimum.
   For :math:`m` optional leaves the table has at most
   :math:`O((m+1)^2(B+1))` entries and flow tests across
   all layers. Predecessors recover the openings. The two
   flows then recover a saturated transport with the
   original margins and capacities.

   Apply the fee bracketing and rounding of
   :prf:ref:`cor-finite-design-two-hub-full-diagonal-fptas`
   to this exact integer-budget procedure. For each guess,
   keep disabled leaves at their required closed lower
   bounds and reject a guess disabling a mandatory
   opening. Subtract the scaled mandatory charge from
   the integer budget. This gives exact infeasibility
   and zero-cost tests, and a feasible witness within
   a factor :math:`1+\varepsilon` of the original price.
   Each flow takes polynomial time in its rational input,
   so the time is polynomial also in the number of hubs.

   For integral optional lowers, index the table instead
   by the closed count and closed sum and store a
   provisionally feasible mode of minimum true fee. The
   same dominance proof applies because equal closed sums
   permit substitution in either direction. With unit
   capacities the sum is at most :math:`mh`, since each
   remaining optional lower is at most the number
   :math:`h` of hubs. This table has polynomial size.

   For hardness, take positive integer Subset Sum weights
   :math:`w_i` of total :math:`W` and target
   :math:`0<T<W`. This restriction preserves
   NP-completeness because the boundary targets are
   decidable directly :cite:p:`karp1972reducibility`.
   Use one hub with margin :math:`(W-T)/W`, each leaf
   of margin :math:`w_i/W`, unit edge capacities, and
   zero free diagonals. A full leaf opening costs
   :math:`w_i`. Leaf upper totals sum to one and are
   individually at most one, so saturation is possible
   exactly when the closed lower sum is at most the hub
   margin. Equivalently the open weights sum to at least
   :math:`T`. A budget of :math:`T` enforces equality.
   All margins are strictly positive and have polynomial
   binary length. The fixed-mode flow check gives NP
   membership, and the integer fee table proves the
   weak form of NP-completeness.


.. prf:corollary:: Full diagonal openings for a bounded set of capacity profiles
   :label: cor-finite-design-bounded-capacity-profiles-full-open

   In
   :prf:ref:`cor-finite-design-multi-hub-common-capacity-full-open`,
   allow the capacity vector
   :math:`(C_{ji})_{j\in J}` to depend on the leaf
   :math:`i`. Suppose it takes at most :math:`G`
   distinct values. Keep symmetric capacities, equal clone
   margins, no hub diagonals, and full diagonal openings at
   eligible leaves. For fixed :math:`G`, uniform fees
   admit an exact polynomial-time algorithm even when the
   number of hubs varies. For fixed :math:`h,G`,
   arbitrary nonnegative rational fees admit an FPTAS.

.. prf:proof::

   With :math:`C_i(S)=\sum_{j\in S} C_{ji}`,
   the leaf placement argument in the two flow cuts gives

   .. math::

      \sum_i(b_i-C_i(J\setminus S))_+
      \ \le\ H(S)\ \le\
      \sum_i\min(u_i,C_i(S))
      \qquad(S\subseteq J),

   with :math:`u_i=\min(r_i,C_i(J))`.
   Each left side is determined by the fixed opening
   modes, while the upper expressions are independent
   of the openings. The two ordinary flow tests and
   augmentation proof carry over with the given edge
   capacities. If a closed lower bound exceeds
   :math:`u_i`, force the corresponding eligible
   opening, or reject an ineligible such site.

   Among leaves of one capacity profile and for a fixed
   number of allowed openings, taking the largest closed
   lower bounds :math:`l_i` maximizes every lower-cut
   relief simultaneously. This follows because the relief
   :math:`(l_i-C_i(J\setminus S))_+` is nondecreasing in
   :math:`l_i` and the threshold is common within a
   profile. Therefore it suffices to enumerate the
   opening count separately for each profile and test the
   corresponding union of prefixes by bounded flow.
   There are at most :math:`(n+1)^G` such tuples, and
   taking a cheapest feasible one gives the exact
   uniform-fee result without enumerating hub subsets.

   For arbitrary fees and fixed :math:`h,G`,
   partition leaves within each profile by the
   thresholds :math:`C_i(J\setminus S)` for
   :math:`S\subseteq J`. There are at most
   :math:`2^h+1` groups per profile. Within any group
   and at fixed opening count, the relief for a given
   cut is either zero or the sum of the opened
   :math:`l_i` minus that count times the cut's
   threshold. Thus a single maximum-sum entry per
   group cardinality and integer budget suffices for
   all cuts, as in
   :prf:ref:`cor-finite-design-two-hub-full-diagonal-fptas`.
   Combining the bounded number of group tables gives
   an exact budget solver. The same fee rounding and
   bracketing give the stated approximation guarantee,
   with saturation witnesses recovered by flow and
   zero cost and infeasibility detected exactly.



Pooling leaves of different profiles can lose the optimum.
Take two leaves with margins three and two, free diagonal
bounds zero, and respective edge-capacity vectors
:math:`(1,3)` and :math:`(3,1)`. The hub margins are
:math:`(1/2,3)`. Without openings the two leaf margins
would require five units, exceeding total hub load.
If only the first leaf opens, the second leaf has to
send at least one unit to the first hub, beyond its
margin. If only the second leaf opens, the first leaf
can send its three units to the second hub and the
opened leaf can supply the first hub's half unit.
Thus opening the smaller closed lower bound alone is
optimal in this two-profile example.


.. prf:corollary:: Ordered capacity profiles with nonuniform fees
   :label: cor-finite-design-ordered-capacity-profiles-fptas

   Assume the rational full-opening model of
   :prf:ref:`cor-finite-design-bounded-capacity-profiles-full-open`.
   After accounting for mandatory and ineligible leaves,
   suppose there is a supplied order of the optional
   leaves in which, for every hub subset :math:`A`,
   the leaves with :math:`l_i>C_i(A)` form an initial
   segment. For a fixed number :math:`G` of original
   capacity profiles, arbitrary nonnegative rational fees
   then admit an FPTAS even when the number of hubs varies.
   It suffices for each consecutive pair :math:`i,j` that

   .. math::

      l_i-l_j\ge\sum_{s\in J}(C_{si}-C_{sj})_+.

.. prf:proof::

   For any :math:`A`, the right side bounds
   :math:`C_i(A)-C_j(A)` from above. The consecutive
   inequalities therefore make :math:`l_i-C_i(A)`
   nonincreasing for every :math:`A` and imply the
   required initial segments. These sufficient inequalities
   take polynomial time to check.

   Follow the prefix algorithm of
   :prf:ref:`cor-finite-design-variable-hub-common-profile-fptas`,
   indexing the table by exact spent fee and the vector
   of closed counts by profile. To compare two
   provisionally feasible modes at the same key, consider
   a lower cut having :math:`A` as the complementary
   hub set. If no future optional leaf can contribute
   positively, both modes already pass this cut. If some
   future leaf could contribute positively, every processed
   optional leaf has positive coefficient by the initial
   segment property. The cut contribution from processed
   closed optional leaves is then

   .. math::

      L-\sum_{g=1}^G k_g C_g(A),

   where :math:`L` is the sum of their closed lower
   bounds, :math:`k_g` the closed count in profile
   :math:`g`, and :math:`C_g(A)` its capacity sum.
   Thus the mode with smaller :math:`L` can replace the
   other in any feasible completion. Feasibility still
   uses just the ordinary flow tests. The table with
   :math:`m` optional leaves and integer budget :math:`B`
   has at most :math:`(m+1)^{G+1}(B+1)` states and a
   constant number of transitions per state. Fee scaling
   with original-fee comparison therefore gives the
   FPTAS. Deleting disabled sites preserves the relative
   order of optional sites and their initial segments,
   with their lower bounds counted among the fixed leaves.

   Coordinatewise comparability of capacity profiles alone
   gives no such dominance rule. For example, take hub
   margins :math:`(3/5,5)`, profiles
   :math:`A=(3,5/2)`, :math:`B=(1,1/2)`, and four
   successive :math:`A` leaves with lower bounds and fees
   :math:`(3,1),(11/5,2),(11/5,3),(1,4)`. A final
   :math:`B` leaf has lower bound :math:`9/10` and
   fee :math:`6`. Set the margins to these lower
   bounds with zero free diagonals. The two ways to spend
   :math:`5` on the first four leaves and close two
   of them have closed lowers :math:`\{3,1\}` and
   :math:`\{11/5,11/5\}`. Both are provisionally feasible.
   The former has smaller sum, but after closing the
   final leaf its lower cut at the first hub requires
   :math:`1/2+2/5=9/10>3/5`. The other requires only
   :math:`2/5` there and satisfies all lower cuts.
   The mode with smaller sum thus loses a feasible
   completion at the same counts and fee.


.. prf:corollary:: Proportional capacity vectors with bounded integer multipliers
   :label: cor-finite-design-proportional-capacity-profiles

   In the rational full-opening model, suppose each leaf
   capacity vector has the form :math:`a_i C`, with a
   nonnegative rational vector :math:`C` and supplied
   positive integer multipliers :math:`a_i`. Write
   :math:`W=\sum_i a_i`. For nonnegative integer fees
   and an integer budget :math:`B`, feasibility with a
   saturated witness can be decided in time polynomial
   in the binary input
   length, :math:`W`, and :math:`B`. In particular,
   arbitrary nonnegative rational fees admit an FPTAS
   when the multipliers are supplied in unary. The
   number of distinct multipliers and the number of hubs
   may both vary. If :math:`C_j=1` for each hub and the
   closed lower bounds are integral, there is an exact
   algorithm polynomial in the binary input length and
   :math:`W`, even for arbitrary rational fees.

.. prf:proof::

   Apply the same mandatory-opening and fixed-leaf
   treatment as in
   :prf:ref:`cor-finite-design-variable-hub-common-profile-fptas`.
   Order the remaining optional leaves by decreasing
   :math:`l_i/a_i`. At a cut with complementary capacity
   sum :math:`t=C(J\setminus S)`, a closed leaf
   contributes :math:`a_i(l_i/a_i-t)_+`. If any future
   optional leaf can contribute positively, every
   processed optional leaf has :math:`l_i/a_i>t`.
   Their closed contribution is therefore
   :math:`L-tA`, where :math:`L` sums the closed lower
   bounds and :math:`A` sums their multipliers. If
   no future leaf could contribute, every provisionally
   feasible mode already passes the cut.

   At each prefix and exact fee, for each exact
   :math:`A` keep a provisionally feasible mode of
   smallest :math:`L`. The cut comparison shows that
   the retained mode can replace every discarded mode
   at that key in any feasible completion. Closing a
   leaf increases :math:`A` and :math:`L`, and its
   new prefix must pass the ordinary lower-flow test.
   Opening increases just the fee. With :math:`m`
   optional leaves this gives
   :math:`O((m+1)(W+1)(B+1))` states and flow tests,
   with a final transport obtained from the recorded
   openings and the upper and lower flow tests.
   Fee bracketing and rounding keep :math:`B`
   polynomial in :math:`m` and :math:`1/\varepsilon`.
   The bound is fully polynomial for unary multipliers.

   Finally, for integral closed lowers and unit base
   components :math:`C_j`, every optional lower obeys
   :math:`l_i\le h a_i`, where :math:`h` is the hub
   count. Index by :math:`A,L` and keep the smallest
   true fee at each provisionally feasible key. Equal
   :math:`A,L` give identical cut contributions whenever
   a suffix leaf could contribute. This exact table
   has at most :math:`O((m+1)(W+1)(hW+1))` entries
   and flow tests. The binary-size restriction on time
   depends on :math:`W`: the two-hub reduction in
   :prf:ref:`cor-finite-design-two-hub-leaf-dependent-equal-capacity`
   has proportional vectors with positive integer
   multipliers given in binary.


.. prf:corollary:: A mixed-integer formulation using only profile counts
   :label: cor-finite-design-profile-count-mixed-integer-full-open

   In
   :prf:ref:`cor-finite-design-bounded-capacity-profiles-full-open`,
   assume all transport data are rational, including clone margins,
   edge capacities, and the free leaf-diagonal bounds.
   Suppose all eligible leaves of a capacity profile have
   the same nonnegative rational opening fee. The optimal
   saturation cost is computable by mixed-integer linear
   programming with only :math:`G` integer variables,
   even when the numbers of hubs and leaves both vary.
   The integer variables are the opening counts by profile.
   In particular the problem is fixed-parameter tractable
   in the number of distinct capacity profiles.

.. prf:proof::

   Select mandatory eligible openings, or reject a
   mandatory ineligible leaf. Account for these fees as
   a constant. Treat all remaining ineligible leaves as
   unopenable. Check the upper cut conditions of
   :prf:ref:`cor-finite-design-bounded-capacity-profiles-full-open`
   with one ordinary flow. They depend only on the upper
   leaf bounds and are independent of opening choices.

   Let :math:`p_i\in[0,1]` be a continuous opening
   indicator. Use :math:`p_i=1` for a forced opening
   and :math:`p_i=0` for a leaf that cannot open.
   For each profile :math:`g`, let :math:`E_g` be the set
   of eligible leaves whose openings are optional. Use the
   integer count :math:`k_g=\sum_{i\in E_g}p_i`.
   Nonnegative auxiliary flows :math:`f_{ji}` implement the lower
   flow test with both demand and edge caps scaled
   by the same factor:

   .. math::

      0\le f_{ji}\le(1-p_i)C_{ji},\qquad
      \sum_j f_{ji}=(1-p_i)l_i,\qquad
      \sum_i f_{ji}\le H_j.

   Use the profile fees times :math:`k_g` as the
   variable part of the objective. Any feasible
   original opening set gives a feasible zero-one
   assignment of the indicators, since the unopened
   leaves' lower loads can be met under the hub supplies.

   Conversely, at any mixed-integer feasible point
   the scaled lower flow implies that every lower
   cut demand fits the corresponding hub supply.
   For each hub subset :math:`S`, the demand in the
   scaled lower cut is

   .. math::

      \sum_i(1-p_i)(l_i-C_i(J\setminus S))_+.

   Within a profile the thresholds :math:`C_i(J\setminus S)`
   coincide, so the relief scores are nondecreasing
   functions of :math:`l_i`. A fractional choice of
   indicators on :math:`E_g` with sum :math:`k_g` removes
   at most as much demand from any such cut as selecting
   the :math:`k_g` largest lower bounds on :math:`E_g`.
   This follows by moving weight to the largest scores
   until their indicators are one. Replace the optional
   indicators in every profile by this prefix, leaving
   the fixed indicators at zero or one. All
   the lower cuts remain satisfied, the upper tests
   still hold, and the objective is unchanged.
   The exact flow reconstruction of the preceding
   corollaries then gives a saturated original
   witness.

   The system has polynomial binary size, with only the
   :math:`G` counts integral. Use the fixed-integer-dimension
   mixed linear programming theorem of
   :cite:t:`lenstra1983integer` on the decision version.
   Exact cost minimization follows by an objective-bound
   search after clearing the rational fee denominators.
   The resulting integer cost has polynomial binary
   length, so the search preserves the parameter bound.


.. prf:corollary:: Two hubs with equal leaf-dependent edge capacities
   :label: cor-finite-design-two-hub-leaf-dependent-equal-capacity

   Consider the fixed-charge saturation decision problem on
   :math:`K_{2,n}`. Assume integer data and equal positive
   row and column clone margins at each vertex. At each leaf
   the two edges have one common positive capacity in both
   directions. Hubs have no diagonals. Leaves have no free
   diagonals and may open a diagonal of capacity equal to
   their margin at unit cost. The decision problem is weakly
   NP-complete. Minimizing the number of openings has no FPTAS
   unless :math:`\mathrm{P}=\mathrm{NP}`.

.. prf:proof::

   Let :math:`a_i` be the common edge capacity at leaf
   :math:`i`, :math:`r_i` its margin, and :math:`H_1,H_2`
   the hub margins. The upper-flow check of
   :prf:ref:`cor-finite-design-bounded-capacity-profiles-full-open`
   is independent of the opening choices. Force every
   leaf with :math:`r_i>2a_i` to open and charge these
   openings against the budget. Then the lower cuts say
   that the set :math:`F` of leaves kept closed must satisfy
   both

   .. math::

      \sum_{i\in F}r_i\le H_1+H_2,\qquad
      \sum_{i\in F}(r_i-a_i)_+\le\min(H_1,H_2).

   The empty hub subset requires :math:`r_i\le 2a_i`
   for every closed leaf, already imposed. This gives
   a two-coordinate integer table of the maximum
   number of closed leaves attainable at each pair of
   sums. For each eligible leaf, retain the old entry
   for an opening or add both scores and one closed
   leaf. Discard entries exceeding either bound. The
   table gives an exact pseudo-polynomial algorithm,
   including reconstruction by the flow criterion.
   A list of openings checked by those flows is also
   a polynomial-size NP certificate.

   Reduce from Subset Sum :cite:p:`karp1972reducibility`.
   For :math:`m\ge1` positive integer weights with
   positive target :math:`T`, append :math:`m` zero
   weights. The original target is attained exactly
   when a set of :math:`m` out of the resulting
   :math:`2m` weights has sum :math:`T`. Take
   :math:`M=1+T+\sum_i w_i` and set

   .. math::

      r_i=4M+w_i,\qquad a_i=3M+2w_i,\qquad
      H_1=mM-T,\qquad H_2=3mM+2T.

   All margins and edge capacities are strictly
   positive, with :math:`a_i<r_i<2a_i` and
   :math:`r_i-a_i=M-w_i`. The upper cuts hold since
   each hub margin is at most :math:`5mM`, whereas
   :math:`\sum_i a_i\ge 6mM`, and total hub margin
   :math:`4mM+T` is at most :math:`\sum_i r_i`.
   An opening budget of :math:`m` requires at least
   :math:`m` closed leaves. The first lower cut permits
   at most :math:`m`, since :math:`T<M`. At exactly
   :math:`m` closed leaves, the first cut requires
   :math:`\sum_{i\in F}w_i\le T`, and the second, using
   :math:`H_1<H_2`, requires :math:`\sum_{i\in F}w_i\ge T`.
   The construction has polynomial binary size and
   always admits saturation with all leaves open.
   An FPTAS with accuracy :math:`1/(2n)` would determine
   the integer optimum exactly since it is at most
   :math:`n`, proving the last claim.


.. prf:corollary:: Set Cover with unrestricted capacity profiles
   :label: cor-finite-design-full-opening-set-cover

   With the number of hubs part of the input, fixed-charge
   saturation on a complete bipartite hub--leaf graph with
   unrestricted capacity profiles is strongly NP-complete.
   This holds with symmetric positive integer edge
   capacities, equal positive row and column margins at each
   vertex, a common margin for all leaves, no free diagonals,
   and full leaf diagonals available at unit cost. For every
   fixed :math:`0<\varepsilon<1`, no polynomial-time
   :math:`(1-\varepsilon)\log h` approximation exists
   unless :math:`\mathrm P=\mathrm{NP}`, where
   :math:`h` is the number of hubs.
   The construction also identifies the best closed-demand
   deficit at a fixed opening count with maximum coverage.

.. prf:proof::

   Reduce from Set Cover :cite:p:`karp1972reducibility`
   on a nonempty universe and :math:`n` sets whose union
   is the universe. Restricting to these feasible inputs
   preserves hardness because a missing element can be
   detected by scanning the sets. Pad by one empty set if
   needed to ensure :math:`n\ge2`. Write :math:`m` for
   the universe size. Represent an element :math:`j` by a
   hub and a set :math:`S_i` by a leaf. With :math:`B=n+1`,
   put

   .. math::

      C_{ji}=\begin{cases}B,&j\in S_i,\\1,&j\notin S_i,\end{cases}
      \qquad
      r_i=\sum_{j=1}^m C_{ji},\qquad
      H_j=\sum_{i=1}^n C_{ji}-B.

   The capacity :math:`C_{ji}` applies in either direction,
   and the leaf and hub clone margins are :math:`r_i`
   and :math:`H_j`. If element :math:`j` occurs in
   :math:`d_j\ge1` sets, its margin is
   :math:`(d_j-1)B+n-d_j>0`. All numeric data are
   polynomially bounded in the incidence input.

   For any opening set, averaging a feasible allocation
   with its transpose preserves the margins and capacities.
   In the resulting symmetric allocation, a closed leaf
   uses every incident capacity since these sum to its
   margin and its diagonal is zero. The total decrease
   from incident capacities required at hub :math:`j` is
   :math:`B`. If no opened set contains :math:`j`, the
   capacities toward the opened leaves sum to at most
   :math:`n<B`, so this decrease is impossible.

   Conversely, if the opened sets cover the universe, for
   each hub choose one opened leaf whose set contains the
   element. Decrease that edge by :math:`B` in each
   direction. Keep all other edges at capacity and place
   each opened leaf's total decrease on its diagonal.
   Every such diagonal is at most the leaf margin, and
   both clone margins of each vertex are attained.

   To equalize leaf margins, choose
   :math:`R=1+\max_i r_i` and add a hub with edge
   capacities :math:`R-r_i` and margin
   :math:`\sum_i(R-r_i)`. Increase every leaf margin to
   :math:`R`. The new hub has no diagonal, so all its
   edges must be saturated. The original allocation is
   recovered by deleting these edges, and conversely it
   extends by filling them. The new hub brings the total
   to :math:`h=m+1`. Scaling the margins and capacities
   by :math:`1/R` gives unit leaf margins with rational data.

   A proposed opening set can be checked by polynomial-time
   clone max flow, proving membership in NP. The bounded
   integer reduction preserves the optimum exactly. It
   also transfers the Set Cover approximation lower bound
   of Dinur and Steurer :cite:p:`dinur2014parallel`, since
   :math:`h=m+1` and
   :math:`(1-\varepsilon)\log(m+1)\le
   (1-\varepsilon/2)\log m` for sufficiently large
   :math:`m`. The finitely many smaller universe sizes
   can be solved exactly by a subset table.

   For opening set :math:`A`, let :math:`D(A)` be the total
   closed leaf margin less the maximum flow from the hubs
   to closed leaves. In this flow the hub supplies are
   upper bounds and every closed leaf has a sink capacity
   equal to its margin. The latter equals its total incident
   capacity, so each hub can send
   :math:`\min(H_j,\sum_{i\notin A}C_{ji})` independently.
   The balancing hub contributes zero deficit because its
   supply equals its total capacity. Thus, for
   :math:`|A|=k`,

   .. math::

      D(A)=\sum_{j=1}^m\left(B-\sum_{i\in A}C_{ji}\right)_+
          =(B-k)\left(m-\left|\bigcup_{i\in A}S_i\right|\right).

   Here :math:`B-k>0`. At each fixed :math:`k` the
   minimum deficit gives the maximum number of covered
   elements. The at-most-:math:`k` optimum is the same
   because opening more leaves cannot increase the deficit.


.. prf:corollary:: Weighted greedy for full leaf openings
   :label: cor-finite-design-full-opening-submodular-greedy

   In the symmetric hub--leaf model with equal row and
   column margins at each vertex, suppose hub diagonals
   are absent. Each leaf has a nonnegative free diagonal
   capacity, and each eligible leaf can open its full
   diagonal at a nonnegative price. Hub--leaf capacities
   are arbitrary. The reduction in closed leaf deficit
   as a function of openings is monotone submodular.

   If all finite margins, capacities and prices are
   rational, feasibility is decidable in polynomial time. In a
   feasible instance, open all zero-price eligible leaves
   first. If the remaining deficit is positive, greedily
   minimizing the price per unit decrease gives a
   polynomial-time :math:`H_Q\le 1+\log Q` approximation
   for the total fee, with :math:`H_Q=\sum_{s=1}^Q1/s`
   and :math:`Q` the initial deficit after clearing
   denominators. If the remaining deficit is zero, the
   initial openings give an exact zero-fee solution.

.. prf:proof::

   Let :math:`l_i=(r_i-c_i)_+`, where :math:`r_i` is
   the margin of leaf :math:`i` and :math:`c_i` its free
   diagonal cap. An unlimited edge capacity may first be
   clipped to the smaller endpoint margin, and an unlimited
   free diagonal cap to the leaf margin. After averaging
   with the transpose, the hub margins must be saturated
   by a transportation whose leaf column sums are bounded
   above by their margins and below by :math:`l_i` for
   closed leaves. Open leaves have lower bound zero. As
   in :prf:ref:`cor-finite-design-bounded-capacity-profiles-full-open`,
   this is feasible exactly when the upper-only flow can
   saturate the hubs and the lower-only flow can saturate
   the lower bounds. For sufficiency, start with a flow
   saturating the lower bounds, raise the leaf sink caps
   to the upper bounds, and augment to full hub supply.
   Simple augmenting paths do not reduce any leaf sink arc
   flow, so the lower bounds are preserved.

   For a closed set :math:`C`, let :math:`F(C)` be the
   maximum flow in the lower-only network and define its
   deficit as :math:`D(C)=\sum_{i\in C}l_i-F(C)`.
   For a source-side cut set :math:`X`, let :math:`g(X)`
   denote its capacity omitting the leaf sink arcs. Then

   .. math::

      F(C)=\min_X\left(g(X)+\sum_{i\in C\cap X}l_i\right).

   The fixed cut function :math:`g` is submodular since
   each directed arc contributes a nonnegative submodular
   cut indicator. For closed sets :math:`C,T` and minimizing
   cuts :math:`X,Y` respectively, use :math:`X\cap Y`
   for :math:`C\cup T` and :math:`X\cup Y` for
   :math:`C\cap T`. In addition to the submodular
   inequality for :math:`g`, each leaf satisfies

   .. math::

      \mathbf{1}_{i\in C\cap X}+\mathbf{1}_{i\in T\cap Y}
      \ge
      \mathbf{1}_{i\in(C\cup T)\cap(X\cap Y)}
      +\mathbf{1}_{i\in(C\cap T)\cap(X\cup Y)}.

   This yields :math:`F(C)+F(T)\ge F(C\cup T)+F(C\cap T)`.
   Thus :math:`D` is supermodular. It is also monotone
   because adding a closed leaf can increase the flow by
   at most the new sink arc capacity. Consequently, with
   :math:`C_0` the initial closed set, the relief
   :math:`D(C_0)-D(C_0\setminus A)` is monotone submodular
   on sets :math:`A` of additional eligible openings.

   First check the fixed upper-only test and the lower-only
   test after opening every eligible site. If both pass,
   zero deficit is attainable. Include all free openings
   and clear the denominators of the margins and capacities
   for the remaining algorithm. Integral max flow then makes
   every deficit and every gain integral. Greedy uses the
   least ratio of price to positive deficit drop until the
   deficit reaches zero.

   Let :math:`P` be the optimum fee. At an integer deficit
   :math:`q>0`, adding the optimal openings would eliminate
   the deficit. Submodularity implies that the sum of their
   current individual gains is at least :math:`q`, while
   their remaining prices sum to at most :math:`P`. Thus
   greedy pays at most :math:`P(q-q')/q` to decrease the
   deficit from :math:`q` to :math:`q'`. This is at most
   :math:`P\sum_{s=q'+1}^q1/s`. Summing proves the claim
   from initial deficit :math:`Q`. The bound is in the
   numeric scaled deficit. It is the harmonic argument for
   greedy submodular cover :cite:p:`wolsey1982greedy`.
   The denominators have a common multiple of polynomial
   bit length, and greedy uses at most a quadratic number
   of exact max-flow calls in the number of leaves.


.. prf:corollary:: Certifying heterogeneous cover labels on tight crossing edges
   :label: cor-finite-design-tight-crossing-cover-labels

   Let :math:`C` be a vertex cover of a finite graph with
   positive integer demands :math:`d_{uv}` and positive
   rational prices :math:`w_v`. At every cover vertex
   :math:`u`, choose a positive integer label
   :math:`m_u\ge d_{uv}` for each incident edge. Assign
   these labels on :math:`C` and zero elsewhere.

   This allocation is real optimal exactly when the crossing
   edges with :math:`d_{uv}=m_u` for :math:`u\in C` admit
   nonnegative weights with incident sums :math:`w_v`
   on :math:`C` and at most :math:`w_v` outside it. The same criterion
   characterizes integer optimality if every edge inside
   :math:`C` has :math:`m_u+m_v\ge d_{uv}+2`. In particular,
   this holds when the selected vertices are one color class
   of a bipartite graph.

.. prf:proof::

   The labels meet every edge demand. If the crossing
   weights exist, summing the demands they certify gives
   lower bound :math:`\sum_{u\in C}w_u m_u`. Each positive
   weight counts the label of its cover endpoint, and the
   weights saturate every cover price. This is exactly the
   allocation's cost.

   Otherwise the source-sink cut used in
   :prf:ref:`cor-finite-design-saturated-uniform-cover-certificate`
   gives a deficient set :math:`S\subseteq C` whose price
   exceeds that of its outside neighbors on tight crossing
   edges. Lower the labels on :math:`S` by :math:`1/2`
   and raise those neighbors by the same amount. Tight
   crossing constraints are preserved. The remaining
   crossing edges have at least one unit of slack before
   the change, and an edge inside the cover has at least
   :math:`d_{uv}\ge1` units of slack because each endpoint
   alone meets its demand. Thus the move is feasible.
   Its cost decreases by half the deficiency. With two
   units of slack on each internal edge, perform the same
   move with one unit to obtain a cheaper integer allocation.

At unit prices on a bipartite component with positive
edge demands, let each side's label at a vertex be its
maximum incident demand. To test the two side allocations,
choose the side with smaller sum of labels. Indeed, a
matching saturating a side through its tight crossing edges
has weight equal to that side's label sum. The opposite
side's labels dominate the matching demands at its matched
vertices, so their total is at least this large. If the
sums tie, equality forces the matching to cover the
opposite side too, with every matched edge attaining its
label. Thus either orientation gives the same admission
decision at a tie. Apply the choice to each connected
component containing an edge.

For example, on a bipartite core with :math:`r\ge3`
vertices per side, give each edge :math:`L_iR_i` demand
:math:`4+q_i`, where :math:`q_i\ge1` is integral.
Join :math:`L_i` also to :math:`R_{(i+1)\bmod r}` and
:math:`R_{(i+2)\bmod r}` with demand five. Attach the
private pairs with demands :math:`(a,b,p)=(3,3,2)`
from :prf:ref:`cor-finite-design-unit-price-attachment-floors`
at zero floors. The shifted core has tight matched
demands :math:`q_i` and weak demands one. The core floors
and private pairs contribute :math:`8r`, and the matching
certifies the exact total :math:`8r+\sum_i q_i`.


.. prf:corollary:: A work bound for the direct bipartite row-demand cut
   :label: cor-finite-design-direct-bipartite-demand-cut-quote

   Consider a bipartite residual graph with positive integer
   edge demands :math:`d_{uv}`, zero floors and unit prices.
   Let :math:`m_v` be the largest incident demand at vertex
   :math:`v`, or zero at an isolated vertex. For any
   orientation of its bipartition, put

   .. math::

      T=\sum_v m_v,\qquad
      B=\sum_{v\text{ on the right}}m_v,\qquad
      A=2T+\sum_{uv}d_{uv}.

   Charge one unit per inserted arc and per residual entry
   scanned. For integral augmenting paths found by
   breadth-first search, the direct threshold cut fits these
   charges within :math:`A+2A(B+1)` units. Graph preparation,
   cap computation, network initialization, and allocation
   reconstruction have separate work allowances.

.. prf:proof::

   Reducing a count above :math:`m_v` to :math:`m_v`
   preserves every adjacent demand. Use one chain with
   :math:`m_v` threshold nodes for each vertex, as in
   :prf:ref:`cor-finite-design-conditioned-bipartite-core`.
   At most :math:`T` arcs charge the counts and at most
   :math:`T` enforce the chains. On an edge oriented from
   left :math:`u` to right :math:`v`, for each
   :math:`0\le k<d_{uv}` require that
   :math:`x_v<d_{uv}-k` implies :math:`x_u\ge k+1`.
   Both thresholds exist because both caps are at least
   :math:`d_{uv}`. These implications connect chain
   nodes, so the only arcs leaving the source are the
   :math:`B` unit cost arcs for the right vertices.
   The total number of constructed arcs is at most
   :math:`A`.

   The capacities are integral and every augmentation adds
   at least one to a flow of value at most :math:`B`.
   Each search visits at most two residual entries per
   constructed arc, counting the reverse entries. There
   are at most :math:`B` successful searches and one final
   search, giving the stated quote. Choosing the right side
   of each component to have the smaller cap sum can lower
   :math:`B`.

If :math:`g\ge1` divides all the residual demands, solve
for demands divided by :math:`g` and multiply the resulting
increments by :math:`g`. The two real optima scale by
:math:`g` under the same change of variables. Both relaxations
have integer optima by bipartite incidence integrality, as used in
:prf:ref:`cor-finite-design-unit-price-attachment-floors`.
The normalized cut uses parameters :math:`A/g,B/g`.

For example, form a bipartite core from :math:`r\ge2`
copies of a four-vertex path with successive demands
:math:`2,3,2` on
:math:`L_0R_0,L_1R_0,L_1R_1`. Join each :math:`L_0`
and :math:`L_1` to the next copy's :math:`R_1` by
edges of demand one. The outer path edges form a matching
of weight :math:`4r`. The increments
:math:`(1,1,2,0)` in the order
:math:`(L_0,R_0,L_1,R_1)` satisfy all demands and attain
that bound. Each color class has incident-maxima cost
:math:`5r`. Here :math:`T=10r`, :math:`B=5r`, and
:math:`A=29r`. Starting at zero floors, raise these core
demands by four and attach a private pair with demands
:math:`(a,b,p)=(3,3,2)` at every core vertex. The floor
reduction adds :math:`16r` rows before solving the stated
residual core, giving the full minimum :math:`20r`.
Scaling those residual demands by :math:`g` before
adding four to each gives total minimum
:math:`(16+4g)r`. Dividing the residual demands by
:math:`g` recovers the same cut quote as at :math:`g=1`.


.. prf:corollary:: Separately normalized demand cuts on residual components
   :label: cor-finite-design-componentwise-normalized-demand-cuts

   In the setting of
   :prf:ref:`cor-finite-design-direct-bipartite-demand-cut-quote`,
   let :math:`C_i` range over the connected components of
   the positive-demand graph that contain an edge. Use
   :math:`A_i,B_i` for their arc and right-cap bounds, choosing
   the cheaper orientation separately in each component.
   Let :math:`g_i` be the greatest common divisor of the
   demands in :math:`C_i`. Normalize the demands by
   :math:`g_i`, solve each cut on its own, and restore the
   original units by multiplying its counts by :math:`g_i`.
   The resulting counts give a minimum integer allocation.
   The total work allowance for inserted arcs and residual
   entry scans is

   .. math::

      \sum_i \frac{A_i}{g_i}\left(2\frac{B_i}{g_i}+3\right).

   Work to identify components, prepare and initialize
   each network, and reconstruct the counts has a separate
   allowance.

.. prf:proof::

   The constraints and the sum of increments decompose
   across the demand components. An isolated vertex needs
   zero increments. Each normalized optimum can be
   restored exactly by bipartite incidence integrality,
   and the separate minima sum to the original minimum.
   The normalized incident maxima and arc bounds are
   :math:`B_i/g_i` and :math:`A_i/g_i`, so summing the
   per-component scan bounds yields the claim.

   For comparison, let :math:`g` be the greatest common
   divisor over the whole graph with at least one edge.
   Since :math:`g\mid g_i` for each component, the sum
   above is at most

   .. math::

      \sum_i \frac{A_i}{g}\left(2\frac{B_i}{g}+3\right)
      \le
      \frac{\sum_i A_i}{g}
      \left(2\frac{\sum_i B_i}{g}+3\right).

   The second inequality drops positive cross-component
   terms from the whole-network work bound. It is strict
   when at least two components contain an edge.

For example, take two of the weak-link rings from
:prf:ref:`cor-finite-design-direct-bipartite-demand-cut-quote`,
each of length :math:`r\ge2`, with residual scales two and
three. Add the same private pairs as before, and join the
two rings by a core edge of demand four. The core floors
rise to two on both ends, so that edge disappears from the
positive-demand graph. The two residual components have
greatest common divisors two and three. The combined
residual demands have greatest common divisor one.
The full minimum is :math:`(24+28)r=52r`. The two
normalized networks each have :math:`A=29r` and
:math:`B=5r`. At :math:`r=12`, their combined arc and scan
bound is :math:`85\,608`, while the whole-network bound
is :math:`1\,049\,220`.


.. prf:corollary:: A rectangular assignment for bipartite row demands
   :label: cor-finite-design-rectangular-demand-assignment

   Take a bipartite residual graph with positive integer
   demands, zero floors and unit row prices. Isolated
   vertices need zero increments. If an edge remains,
   put the smaller color class on the left,
   with :math:`k` left and :math:`m\ge k` right vertices.
   Assign weight :math:`d_{ij}` to each physical edge and
   zero to each missing pair. A maximum-weight assignment
   of every left vertex to a distinct right vertex gives
   the minimum row count. Its integral dual potentials
   can be converted to a minimizing nonnegative integer
   allocation. A rectangular augmenting assignment uses
   :math:`O(k^2m)` arithmetic operations for nonempty
   classes, independently of the demand magnitudes.

.. prf:proof::

   In the completed rectangle, delete zero-weight pairs
   from an assignment to obtain an equally valuable
   matching on physical edges. Conversely, the left
   vertices left unmatched by a maximum-weight matching
   can be matched arbitrarily to distinct unused right
   vertices. There are enough such vertices since
   :math:`k\le m`. Every pair between unused vertices has
   weight zero, or adding it would improve the matching.
   Hence the completion preserves the optimum value.

   The assignment linear program imposes equality for
   each left row and an upper bound of one on each right
   column. Its constraint matrix is bipartite incidence.
   With the integer weights, there are integral optimal
   dual potentials :math:`a_i,b_j` with :math:`b_j\ge0`,
   :math:`a_i+b_j\ge d_{ij}`, and cost equal to the
   assignment weight. If :math:`m>k`, an unmatched right
   vertex has potential zero by complementary slackness.
   The constraints on all pairs to that vertex force
   :math:`a_i\ge0`. If :math:`m=k`, put
   :math:`s=\min_j b_j` and replace
   :math:`a_i,b_j` by :math:`a_i+s,b_j-s`. The cost and
   pair sums stay unchanged. The zero minimum on the
   right and nonnegative weights then force the same
   nonnegativity on the left. These counts meet every
   demand. Summing inequalities on the positive matching
   edges shows their total is minimum.

   Use the augmenting assignment from
   :prf:ref:`cor-finite-design-chart-demand-assignment`
   with :math:`k` rows and :math:`m` columns. Before
   inserting row :math:`i`, at most :math:`i-1` columns
   are matched. Each search iteration either visits a
   new matched column or finds an unmatched one. It
   scans the :math:`m` column slacks and updates them
   in time linear in :math:`m`. At most :math:`i`
   iterations and :math:`i` predecessor steps suffice
   for the insertion. Charge one unit per inspected
   slot in the scan of the :math:`m` columns, per slot
   in the update of :math:`m+1` entries including the
   dummy column, and per predecessor step. Summing
   over :math:`i` bounds these charges by
   :math:`(m+1)k(k+1)`. Allocate and initialize the
   arrays separately. With missing weights read as zero
   at lookup, the assignment needs only :math:`O(k+m)`
   working storage beyond the edge data.

In particular the optimization can choose a separate
orientation and a separate assignment for each connected
component, paying :math:`O(\sum_i k_i^2m_i)` arithmetic
operations after preparing the components.

For example, use the weak-link ring from
:prf:ref:`cor-finite-design-direct-bipartite-demand-cut-quote`.
Scale all its residual demands by :math:`g\ge2` and then
raise one of the weak links from :math:`L_1` to the next
:math:`R_1` from :math:`g` to :math:`g+1`. The residual
demands have greatest common divisor one. The scaled
witness :math:`(g,g,2g,0)` on each copy is still feasible
because :math:`2g\ge g+1`. The outer path edges certify
the same optimum :math:`4gr`. With private pairs attached
as before, the full minimum is :math:`(16+4g)r`. The
direct cut parameters are :math:`A=29gr+1` and
:math:`B=5gr`, while the assignment has
:math:`k=m=2r`. At :math:`r=20` and :math:`g=3`, the
cut bound is :math:`1\,049\,823` and the assignment
scan and predecessor bound is :math:`67\,240`.

For an unequal bipartition, add one right vertex and
join it to the first :math:`L_0` and :math:`L_1` with
residual demands :math:`g` and :math:`g+1`, respectively.
It can use zero residual increments in the same witness.
Its private pair and floor add four rows to the full
minimum. At :math:`r=20` and :math:`g=3`, the direct cut
uses the displayed left class as its right shore for
:math:`A=1756` and :math:`B=300`. The assignment keeps
the displayed class order. Its :math:`40\times41`
rectangle has scan and predecessor bound
:math:`68\,880`.

For a larger imbalance, use a complete bipartite graph
with :math:`k\le m`, demand 19 on the edges incident to
one right vertex, and demand 18 on all other edges.
A matching meets the exceptional vertex once and has
weight :math:`18k+1`. Giving each left vertex 18 rows
and the exceptional right vertex one attains the bound.
At :math:`k=5,m=100`, the rectangular scan and
predecessor bound is :math:`3030`. A square assignment
on all 105 vertex copies per shore in the bipartite
double has the corresponding bound :math:`1\,179\,780`.


.. prf:corollary:: A doubled cut for even-scale residual components
   :label: cor-finite-design-even-scale-conditioned-core-cut

   Apply the unit-price floor reduction of
   :prf:ref:`cor-finite-design-unit-price-attachment-floors`
   and subtract the resulting floors. Consider a connected
   component of the remaining positive-demand graph that
   contains an edge. Let its demands :math:`d_{ij}` be
   divisible by a positive even integer :math:`g`. Put :math:`T=\sum_v \max_{u\sim v} d_{uv}`
   and :math:`D=\sum_{ij}d_{ij}` on that component. The
   component can be solved exactly by a direct threshold
   cut on its bipartite double with demands :math:`d_{ij}/g`.
   In the charging model of
   :prf:ref:`cor-finite-design-direct-bipartite-demand-cut-quote`,
   the arc and scan allowance is

   .. math::

      \frac{4T+2D}{g}\left(2\frac{T}{g}+3\right).

   Components that are bipartite can instead use the
   original graph and their own normalization from
   :prf:ref:`cor-finite-design-componentwise-normalized-demand-cuts`.

.. prf:proof::

   Make a left and a right copy of each original vertex.
   For each edge :math:`ij`, impose the scaled demand
   on both edges :math:`i_Lj_R` and :math:`j_Li_R`.
   There is an integer minimizing allocation on this
   bipartite graph. Let :math:`\ell_v,r_v` be the counts on
   the two copies of vertex :math:`v`. The original
   component's real optimum is the doubled minimum
   times :math:`g/2`: averaging the two copies and
   restoring the scale gives a feasible original
   allocation, and duplicating any original real optimum
   divided by :math:`g` is feasible on the double.
   Therefore the counts :math:`(g/2)(\ell_v+r_v)` are
   optimal on the original component. They are integers
   because :math:`g` is even.

   The doubled capped widths sum to :math:`2T/g`, its
   right widths sum to :math:`T/g`, and its edge demands
   sum to :math:`2D/g`. Substitution into the direct cut
   bound gives the stated allowance. Residual components
   have independent constraints, so their minima and
   allowances add. Isolated vertices need zero increments
   and no cut. The floor and private costs are
   restored as in the floor reduction. Component
   preparation and reconstruction are charged separately.

For example, take an odd cycle of length :math:`n\ge5`
with residual demand four on each cycle edge and demand two
on a chord between vertices at distance two. The cycle
constraints sum to the lower bound :math:`2n`, attained
by giving two increments to every vertex. To obtain this
residual instance after private-pair floor reduction, add
four to each core edge demand and attach a private pair
with :math:`(a,b,p)=(3,3,2)` at each core vertex. The
full minimum is :math:`6n`. The residual component has
:math:`g=2`, :math:`T=4n`, and :math:`D=4n+2`. At
:math:`n=61`, the cut allowance counts :math:`181{,}298`
arc insertions and residual entry scans.


.. prf:corollary:: Testing whether an odd uniform demand attains a dual bound
   :label: cor-finite-design-odd-demand-dual-attainment

   Give every edge of a finite graph the same odd positive
   integer residual demand :math:`d` and every vertex a
   positive rational price :math:`w_v`. Suppose nonnegative
   rational edge weights :math:`\gamma_e` have incident sums
   :math:`a_v\le w_v` at every vertex. An integer allocation
   attains the lower bound :math:`d\sum_e\gamma_e` if and
   only if the following clauses in Boolean variables
   :math:`s_v` are satisfiable.

   - Every edge :math:`uv` requires :math:`s_u\lor s_v`.
   - An edge with :math:`\gamma_{uv}>0` also requires
     :math:`\neg s_u\lor\neg s_v`.
   - A vertex with :math:`a_v<w_v` requires :math:`\neg s_v`.

   With the edge weights supplied, the decision and, when
   possible, recovery of an optimal allocation use a linear
   number of graph operations and rational additions or
   comparisons.

.. prf:proof::

   For a feasible increment vector :math:`x`, write its
   price difference from the bound as

   .. math::

      \sum_v(w_v-a_v)x_v+
         \sum_{uv}\gamma_{uv}(x_u+x_v-d).

   Every term is nonnegative. If equality holds, positive-weight
   edges have sum :math:`d`, and vertices whose incident
   weight is below their price have zero increment.
   For integer counts set :math:`s_v=1` when
   :math:`x_v\ge(d+1)/2`. On every edge at least one
   endpoint reaches that threshold, since two smaller counts
   sum to at most :math:`d-1`. A positive-weight edge has
   exactly one such endpoint because its sum is :math:`d`.
   Every vertex with unused price has :math:`s_v=0`.
   This satisfies all the clauses.

   Conversely, given a satisfying assignment, set
   :math:`x_v=d s_v`. The first clauses enforce feasibility.
   The other clauses make every term in the price difference
   zero, giving the desired optimum. The clauses have one or
   two literals and take linear work to build. The implication
   graph and its strongly connected components give the
   decision and a satisfying assignment in linear graph work.

At unit prices, any ordinary matching supplies edge weights
one on its edges and zero elsewhere. The clauses then test
whether the integer optimum equals :math:`d` times the matching
size. They require one selected endpoint of each matching edge
and fix unmatched vertices at zero. For instance, the three
unit-demand constraints on a triangle with edge weights
:math:`1/2` give an unsatisfiable system. Its real bound is
:math:`3/2`, and its integer minimum is two.


.. prf:corollary:: A maximum-degree vertex excluded by a matching certificate
   :label: cor-finite-design-matching-endpoint-degree-decoy

   For every :math:`m\ge7` there is a connected graph on
   :math:`2m` vertices with minimum degree two and a unique
   maximum-degree vertex. Its unique minimum vertex cover
   has size :math:`m` and excludes that vertex. A greedy
   matching in the stated vertex order gives the lower bound
   and a satisfiable endpoint system as in
   :prf:ref:`cor-finite-design-odd-demand-dual-attainment`.

   With unit prices and uniform integer residual demand
   :math:`d\ge1`, the minimum real and integer costs both
   equal :math:`dm`. At every real optimum the cover
   vertices all have one common increment
   :math:`a\in[d/2,d]`, and all complementary vertices have
   increment :math:`d-a`. The integer optima correspond to
   integer values of :math:`a` in that interval.

.. prf:proof::

   Take pairs :math:`c_i,s_i` for :math:`0\le i<m`, and
   join each pair. Join :math:`s_0` to every :math:`c_i`,
   and join :math:`c_0` to :math:`s_1,s_2`. For
   :math:`1\le i<m`, join :math:`s_i` to
   :math:`c_{(i+1)\bmod m}`. Finally, join
   :math:`c_0,c_1,c_2` in a triangle. The graph is
   connected and each vertex belongs to at least two edges.
   Vertex :math:`s_0` has degree :math:`m`, and all other
   degrees are at most six.

   In the order :math:`c_0,s_0,c_1,s_1,\ldots,c_{m-1},s_{m-1}`,
   each :math:`c_i` can be matched to its first available
   neighbor :math:`s_i`. Summing the demands on the matching
   edges requires at least :math:`dm` increments. The set of all
   :math:`c_i` is a cover, so assigning them :math:`d`
   increments and the :math:`s_i` zero attains that bound.
   This selects exactly one endpoint per matching edge.

   At any real optimum, matching edges must have sum
   :math:`d`. Write :math:`a_i=x_{c_i}`, so that
   :math:`x_{s_i}=d-a_i`. The edges at :math:`s_0`
   give :math:`a_i\ge a_0` for every :math:`i`.
   The edges from :math:`c_0` to :math:`s_1,s_2`
   give :math:`a_1,a_2\le a_0`. The cyclic succession
   of edges from :math:`s_i` to :math:`c_{(i+1)\bmod m}`
   gives :math:`a_1\le a_2\le\cdots\le a_{m-1}\le a_0`.
   Hence all the :math:`a_i` agree. Triangle edges enforce
   :math:`2a\ge d` and nonnegativity enforces :math:`a\le d`.
   Every choice in the resulting interval is feasible.
   For :math:`d=1` only :math:`a=1` is integral, proving
   the unique minimum-cover statement.


.. prf:corollary:: An odd-cycle certificate for skipping deletion search
   :label: cor-finite-design-disjoint-odd-cycle-work-skip

   Let :math:`H` be an odd-order tight rounding component of an
   optimal half-integral solution at unit prices. Suppose the first
   proposed one-vertex and two-vertex deletions leave graphs with
   odd cycles. Suppose a proposed three-vertex deletion leaves a
   bipartite graph and its coloring constructs a cover meeting
   the fractional lower bound rounded up to an integer.

   Let :math:`Q` bound each of the three coloring trials. Consider
   a schedule that tries a complete single-deletion search after
   the first failed coloring if the residual solve allowance
   initially available is at least :math:`2Q+S`, where :math:`S`
   is the charge for that search. The extra :math:`Q` reserves a
   coloring of the candidate found by the search. If an independent
   certificate rules out a single deletion at cost at most
   :math:`T+Q`, and :math:`T+2Q\le S`, the three-vertex rounding
   can be admitted whenever at least :math:`3Q` units are available.
   Here the residual solve allowance excludes the fixed reserve
   for reconstruction.

.. prf:proof::

   An odd cycle must meet every vertex deletion set that leaves a
   bipartite graph. Find a triangle, for example one containing
   the first proposed deletion vertex. Delete its three vertices
   and try a coloring. A failed coloring certifies an odd cycle
   disjoint from the triangle. The triangle and that odd cycle
   rule out every single deletion. This gives the stated kind of
   certificate when the search for the triangle costs at most
   :math:`T` and the residual coloring costs at most :math:`Q`.

   The first failed coloring can also supply an odd cycle. In
   a breadth-first coloring, a same-color edge joins vertices
   at the same depth, since adjacent depths differ by at most
   one. Following their parent paths to the first common
   ancestor gives two disjoint branches. Their lengths are equal
   and the conflict edge closes the branches into an odd cycle.
   Delete its vertices and try a coloring in the full graph.
   A second failure certifies a disjoint odd cycle. Keeping the
   parents and extracting the cycle need a linear number of
   vertex operations and can be included in the first coloring's
   quote. When using that cycle directly, :math:`T` can be zero.

   Below the threshold :math:`2Q+S`, the schedule can try its
   three colorings directly. At or above the threshold, verifying
   the independent certificate and trying the three colorings
   costs at most :math:`4Q+T\le2Q+S`. It can therefore skip the
   complete single-deletion search and still afford the third
   coloring. The coloring bound in
   :prf:ref:`cor-finite-design-tight-deletion-set-balance`
   certifies the integer solution when its cover reaches the
   rounded lower bound. Both schedules leave the reserve for
   reconstruction available.

For example, charge one unit per vertex or adjacency entry
visited in a scan. With :math:`v` vertices and :math:`e` edges,
a coloring can use :math:`Q=8v+6e`. This allows vertex scans
for choosing the candidate, preparing deletion and color flags,
starting components, visiting queued vertices, recording the
classes, and selecting and returning the cover. Each adjacency
list is scanned at most once during coloring, costing at most
:math:`2e`. Two further adjacency scans can be included in the
quote for building the lists and verifying the cover.
When a coloring requests a cycle, record each parent when its
child is colored. After a failure, walking at most :math:`v`
vertices along the two parent paths uses a scan in place of
returning the cover.

To find a triangle through the first candidate, mark its
neighbors and scan their adjacency lists for an edge between two
marked vertices. Initialization, marking, and choosing the lists
cost at most three vertex scans, and the lists contain at most
:math:`2e` entries in total. Thus :math:`T=8v+4e` suffices.
With a complete search charged :math:`S=32v+16e`, these quotes
satisfy the required inequality. On the three-center examples of
:prf:ref:`cor-finite-design-tree-linked-tight-deletions`, the
triangle at one center and a seven-cycle at another center
are disjoint. For that family, every allowance of at least
:math:`3Q` admits the three-vertex plan when the proposed
deletions are its centers. For other inputs,
the certificate applies when the chosen triangle and residual
coloring prove the same disjointness condition.


.. prf:corollary:: Reserving a third coloring after a failed complete search
   :label: cor-finite-design-negative-single-deletion-quote

   Use the three coloring trials and the reconstruction reserve
   in :prf:ref:`cor-finite-design-disjoint-odd-cycle-work-skip`.
   Assume no single deletion works and the proposed pair also
   fails. Let :math:`Q` bound a coloring. Run the complete
   single-deletion search at residual allowance :math:`2Q+S`
   or above. If a completed search returning no vertex costs
   at most :math:`A\le S-Q`, then the schedule can admit
   the third coloring at every allowance of at least :math:`3Q`.

.. prf:proof::

   Below :math:`2Q+S`, the schedule spends at most :math:`3Q`
   on the three colorings. At or above that threshold, it can
   first use the original quote :math:`S`. If the complete
   search and the pair both fail and a third coloring would
   exceed the allowance, charge the completed search at its
   negative-result bound. The new total including the third
   coloring is at most :math:`3Q+A\le2Q+S`. This leaves
   the fixed reconstruction reserve intact. The cover is
   accepted when it attains the rounded fractional lower
   bound as in the preceding corollary.

For a connected component with cached simple adjacency lists,
the single-deletion recognition in
:prf:ref:`cor-finite-design-chart-demand-common-odd-cycle-vertices`
fits :math:`A=10v+2e` in the scan model, where :math:`v`
and :math:`e` count vertices and edges. Allow three vertex
scans to initialize the parity counters. The depth-first
traversal scans at most :math:`2e` adjacency entries and
pops each vertex once. Creating and scanning the reverse
discovery order costs at most two further vertex scans.
Sum the odd-cycle counts and inspect the candidates in one
vertex scan each. The quote includes two more vertex scans
for root setup and traversal state. Each visit makes a
bounded number of changes to that state or the counters.
With :math:`Q=8v+6e` and :math:`S=32v+16e`, one can use
:math:`S-Q=24v+10e` as the negative-result quote and keep
the original quotes for successful recognition and coloring.


.. prf:corollary:: Ruling out one deletion by intersecting odd cycles
   :label: cor-finite-design-intersecting-odd-cycle-work-skip

   In the setting of
   :prf:ref:`cor-finite-design-disjoint-odd-cycle-work-skip`,
   retain an odd cycle :math:`C` from the first failed
   coloring after deleting the first candidate :math:`a`.
   If :math:`C` is a triangle, at most three additional
   searches for an odd cycle suffice to decide whether any
   single deletion works. If a triangle through :math:`a`
   can be found at cost :math:`T`, at most two searches
   are needed after finding it.

   For the cached adjacency of a graph with :math:`v` vertices
   and :math:`e` edges, each search can be charged at most
   :math:`A=6v+2e` scan units. If no single deletion works,
   either certificate allows the three-vertex rounding
   throughout the same budget range
   with :math:`Q=8v+6e`, :math:`S=32v+16e` and
   :math:`T\le8v+4e` in the second case.

.. prf:proof::

   Every valid single deletion lies in the vertex intersection
   of all odd cycles so far found. Start with the vertices
   of :math:`C` as the candidate set. If a triangle through
   :math:`a` is supplied, intersect with that triangle first.
   Since :math:`a\notin C`, at most two candidates remain.
   If :math:`C` is itself a triangle, use its three vertices
   directly. For any surviving candidate :math:`u`, attempt a
   breadth-first coloring with :math:`u` removed. Success gives
   a valid single deletion. On failure, intersect the candidate
   set with the odd cycle from the conflict edge. This removes
   at least :math:`u`. The empty intersection proves that
   no single deletion works.

   The searches need only colors and parent paths. Each scans
   at most :math:`2e` adjacency entries, with deletion tested
   by vertex membership. The :math:`6v` allowance covers
   setting up the deletion and other scratch flags, initializing
   color and parent state together, starting components,
   visiting queued vertices, extracting and marking the
   returned cycle, and intersecting it with the candidate set.
   A parent's value is stored when its child is discovered.
   Each search stops at a conflict cycle or a complete coloring.

   If the first cycle is a triangle, the certificate costs at
   most :math:`3A`, and :math:`3A+Q\le S`. With a triangle
   through :math:`a`, it costs at most :math:`T+2A`, and
   :math:`T+2A+Q\le S`. Thus the three original colorings
   and the certificate together cost at most :math:`2Q+S`.
   The schedule below :math:`2Q+S` needs only the three
   original colorings, so the same reconstruction reserve
   is preserved for all allowances of at least :math:`3Q`.

With cached neighbor sets, finding a triangle through
:math:`a` needs only the adjacency list of :math:`a` and
those of its neighbors. Test whether each scanned edge leads
to another neighbor of :math:`a`. These distinct lists
contain at most :math:`2e` entries. The schedule may first
search for cycles disjoint from either available witness.
With a triangle through :math:`a`, there are at most two such
searches and two singleton searches. If that triangle is
absent and :math:`C` is a triangle, there is at most one
disjointness search followed by three singleton searches.
In both cases the certificate spends at most :math:`2e+4A`,
and :math:`Q+2e+4A\le S`, so even these preliminary searches
fit in the same allowance.

For an example with no two vertex-disjoint odd cycles, take
a five-cycle with hub :math:`h` adjacent to every rim vertex.
Attach a leaf to :math:`h` and connect :math:`h` by a bridge
to :math:`a`. Give :math:`a` one leaf and six attached
two-edge paths. All odd cycles lie in the wheel. Two disjoint
odd cycles would have to be triangles, but every triangle
contains the hub. Give the rim edges dual weight :math:`1/2`
and give weight one to the two leaf edges and the six edges
away from :math:`a` on its paths. These weights saturate all
21 vertices. The greatest-degree candidates are :math:`a`,
then :math:`h`, then a rim vertex. The first two deletions
leave the rim odd cycle. The third gives a cover of size 11,
equal to the rounded fractional lower bound.

A coloring after deleting :math:`a` can start at the hub
and return the triangle with two neighboring rim vertices
:math:`0,1`. Deleting the hub exposes the rim, reducing the
candidate intersection to :math:`\{0,1\}`. A triangle
using the hub and rim vertices :math:`2,3` then makes the
intersection empty. That last triangle can be found by
deleting :math:`\{0,1\}` in one search. If this joint
deletion gives a bipartite graph on another input, the
singleton searches still give the decision above.


.. prf:corollary:: Local bipartite deletion in tight rounding blocks
   :label: cor-finite-design-block-local-bipartite-deletion

   For each block :math:`B` of a tight rounding graph, suppose a
   vertex set :math:`T_B` is supplied such that removing :math:`T_B`
   leaves a bipartite graph. Use the block-tree recurrence with
   positive rational row prices. In a block with parent :math:`p`,
   the two conditioned states together require at most

   .. math::

      C_B(p)=2^{|T_B\setminus\{p\}|}
       +2^{|T_B\setminus(\{p\}\cup N_B(p))|}

   weighted bipartite cover solves. In each connected component,
   a root minimizing the sum of these bounds can be found with
   a linear number of graph and arithmetic operations, given the
   decomposition and the sets :math:`T_B`.

.. prf:proof::

   Pay for the forced vertices and delete them and the parent as in
   :prf:ref:`cor-finite-design-weighted-block-tight-rounding`.
   Let :math:`R_s` be the surviving vertices when the parent has
   state :math:`s`. Removing :math:`R_s\cap T_B` makes this residual
   bipartite, since what remains is induced in :math:`B-T_B`.
   Apply :prf:ref:`cor-finite-design-chart-demand-small-odd-cycle-transversal`
   to the residual cover with its positive induced prices. This
   takes at most :math:`2^{|R_s\cap T_B|}` solves. Both states remove
   the parent. The state in which the parent is omitted also removes
   all its neighbors because they are included. These two mandatory
   deletions give the bound :math:`C_B(p)`. Further vertices forced by
   the prices can only reduce the bound. The recurrence reconstructs
   the cover using the minimizing choices in each block.

   Mark :math:`T_B` and scan each block edge once to count the marked
   neighbors of every vertex. This gives :math:`C_B(p)` for every
   possible parent using the membership of :math:`p` and its marked
   neighbor count. Powers of two up to the maximum set size can be
   tabulated in a linear number of arithmetic operations.

   Fix an initial root at an original vertex and add the bounds
   for all rooted blocks. For two vertices :math:`p,q` of one block
   :math:`B`, moving the root from :math:`p` to :math:`q` in the
   incidence tree changes the parent of :math:`B` from :math:`p`
   to :math:`q`. For any other block, the path between the roots
   avoids that block, so its parent stays the same. Hence the new
   total is the old total plus :math:`C_B(q)-C_B(p)`. A traversal
   computing all root totals visits each block membership once.
   The minimum gives the claimed root, and summing the work over
   connected components gives the forest bound.

For example, add an edge within the side of size three of the
complete bipartite graph :math:`K_{2,3}`. This block has an odd
cycle and an induced four-cycle. Deleting one endpoint of the added
edge leaves a bipartite graph. Connect :math:`m` disjoint copies by
bridges whose endpoints lie on the sides of size three. Each copy
still contains an odd cycle, so a set meeting every odd cycle of
the whole graph needs at least :math:`m` vertices. Every block needs
at most one deletion, and each of the :math:`m` nonbipartite blocks
uses at most four bipartite covers. For unit prices and demand three
on every edge, assign :math:`3/2` to every vertex. A five-cycle in
each copy certifies this witness by assigning dual weight :math:`1/2`
along its edges. The side of size three covers its copy and all bridge edges.
Each copy needs three selected vertices because a cover must meet
the five-cycle. Thus the integer minimum is :math:`8m`.


.. prf:corollary:: Minimum-price choices of shared deletion vertices
   :label: cor-finite-design-cheapest-local-bipartite-deletion

   Let :math:`H` be the tight graph of an optimal half-integral
   chart allocation with positive rational row prices :math:`w`.
   For each nonbipartite block :math:`B`, suppose a nonempty set
   :math:`A_B` of admissible vertices is given, each of which alone
   can be deleted to make :math:`B` bipartite. A minimum-price set
   :math:`S` meeting each :math:`A_B` can be found in linear graph
   and rational arithmetic operations. If the real optimum is
   :math:`L`, this yields a feasible integer allocation of cost at
   most :math:`L+w(S)/2`, where :math:`w(S)=\sum_{v\in S}w_v`.

.. prf:proof::

   Use the vertex-block incidence forest with edges only for
   admissible memberships :math:`v\in A_B`. Each nonbipartite
   block node requires one or more of its adjacent vertices to be
   selected. Root each nontrivial component at a vertex node.
   For a vertex :math:`v` with state :math:`s\in\{0,1\}`, the
   cost of its subtree is :math:`w_v s` plus the costs of its
   child blocks conditioned on :math:`s`.

   For a child block :math:`B`, let :math:`F_v(0),F_v(1)` be the
   two costs at each child vertex. With its parent selected, the
   block constraint is satisfied and its cost is
   :math:`\sum_v\min(F_v(0),F_v(1))`. With its parent omitted,
   add the smallest of the differences
   :math:`F_v(1)-\min(F_v(0),F_v(1))` over child vertices. If
   there is no child, the omitted state is infeasible. The extra
   cost forces at least one selected child and counts its cost
   only once. It is finite whenever there is a child because the
   state selecting all vertices satisfies every descendant block.
   Each block requires a scan of its child memberships. Taking
   the cheaper state at each root and following the recorded
   choices recovers :math:`S`, with a shared vertex paid for only
   at its own node.

   Every odd cycle lies in a single block, so :math:`H-S` is
   bipartite. Make a cover by selecting :math:`S` and the cheaper
   side of a bipartition of each component of :math:`H-S`. Its
   price is at most :math:`w(S)+w(V(H)\setminus S)/2`. Add the
   full cost of the floors as in
   :prf:ref:`prop-finite-design-mixed-cover-rounding`. Since
   :math:`L` is that floor cost plus :math:`w(V(H))/2`, the
   resulting allocation has cost at most :math:`L+w(S)/2`.

If all prices are multiples of :math:`h>0`, the integer cost is
at least :math:`h\lceil L/h\rceil`. A constructed allocation of
that cost certifies the integer optimum. For example, join two
triangles at a common vertex of price one, and give each other
vertex price two. Give every edge demand three. Assigning
:math:`3/2` everywhere has cost :math:`27/2`. Dual edge weights
:math:`1/4` on the four edges incident to the shared vertex
and :math:`7/4` on the two other edges certify that cost.
The cheapest set meeting the two admissible sets is the shared
vertex alone. Select it and one endpoint of each remaining edge
to obtain a cover costing five. The floors cost nine, so the
integer allocation costs fourteen and attains the integer lower
bound.


.. prf:corollary:: Minimum-price choices from families of local deletions
   :label: cor-finite-design-weighted-local-deletion-families

   For each nonbipartite block :math:`B` of the tight graph :math:`H`,
   suppose an explicit nonempty family :math:`\mathcal T_B` of valid
   deletion sets is supplied. Each set in the family leaves a
   bipartite graph when deleted from :math:`B`. With positive
   rational row prices :math:`w`, the least-price set :math:`S`
   containing at least one member of each family can be found with
   a linear number of graph and rational arithmetic operations in
   the graph and the explicitly listed sets. This gives a feasible
   integer allocation of cost at most :math:`L+w(S)/2`, where
   :math:`L` is the real optimum.

.. prf:proof::

   Keep the vertex-block incidence edges for vertices appearing
   in at least one member of :math:`\mathcal T_B` at its block.
   This is a subforest of the incidence forest. Root its components
   at vertex nodes and use the same two states as in
   :prf:ref:`cor-finite-design-cheapest-local-bipartite-deletion`.
   At each child vertex :math:`v` of a block, let :math:`F_v(0)`
   and :math:`F_v(1)` be the prices of the two subtree states.
   Put :math:`a_v=\min(F_v(0),F_v(1))` and
   :math:`\delta_v=F_v(1)-a_v`. Selecting all descendant vertices
   satisfies their constraints, so :math:`F_v(1)` is finite.

   Fix a state :math:`s` of the parent vertex :math:`p` of the
   current block. A listed set containing :math:`p` is admissible
   in this state only if :math:`s=1`. For each admissible listed set
   :math:`T`, its extra price over :math:`\sum_v a_v` is
   :math:`\sum_{v\in T\setminus\{p\}}\delta_v`. The chosen set
   forces its child vertices into state one. The other children
   keep their cheaper state. Taking the minimum extra price over
   the admissible listed sets gives the block cost. If no listed
   set is admissible, that state is infeasible.

   Evaluate the two states by scanning each listed set twice.
   At each vertex add its own price in the selected state and
   the conditioned costs of child blocks. Following the minimizing
   decisions at the roots reconstructs :math:`S` and pays for a
   shared vertex once. Isolated unused vertices can be omitted.
   Each remaining odd cycle would lie in a nonbipartite block
   and avoid its chosen deletion set, contradicting admissibility.
   Thus :math:`H-S` is bipartite. Choose :math:`S` and the cheaper
   color class of each remaining component, then round up these
   vertices to obtain the claimed upper bound.

For example, join two four-vertex cliques at a common vertex.
Give every edge demand three, the shared vertex price one, and
each other vertex price two. A deletion set for either clique
can be any pair of its vertices. Selecting the common vertex
and one other vertex in each clique costs five and minimizes
the deletion price. The real optimum :math:`39/2` assigns
:math:`3/2` to every vertex. Dual edge weights :math:`1/6` on
edges incident to the common vertex and :math:`11/12` on the
other edges give the same value. The bound :math:`39/2+5/2=22`
is attained by selecting the common vertex and two other
vertices per clique in the tight-graph cover. The floor cost is
thirteen and the cover costs nine. Any cover omitting the shared
vertex must select all six others, and any cover including it
must select two others in each clique. Hence twenty-two is
the integer optimum.


Positive rational row prices also admit matching certificates.
Multiply the prices by a common denominator so the resulting
prices :math:`w_i` are positive integers. Give each copy of
block :math:`i` a capacity of :math:`w_i` in the matching.
An edge may be selected with an integer multiplicity. Its
weight remains the original demand :math:`b_{ij}`. The
maximum total matching weight equals twice the minimum
real cost in the scaled prices.

This follows from the same doubled linear programs. The dual
now bounds the sum of a vertex's incident variables by its
price. Along a cycle of fractional edge variables the alternating
perturbations still preserve the constraints. At a leaf of a
fractional-edge tree, the incident sum is nonintegral and its
capacity is integral. The bound must therefore be slack.
Alternating perturbations on a path between leaves rule out a
fractional optimum at an extreme point. An integer matching
with multiplicities attains the doubled bound.

To check a proposed certificate, verify that every copy respects
its capacity and compare the matching weight with
:math:`\sum_i w_i(2z_i)` for the proposed feasible
half-integral allocation. Equality proves optimality.
The weighted rounding rule then applies with the original
row prices.


The all-half vector minimizes the continuous vertex-cover cost
on the tight fractional graph with the inherited row prices.
If a real cover on that
graph has coordinates :math:`v_i`, move the original optimum
a small positive distance in the direction
:math:`v_i-\tfrac12` on fractional vertices and zero on the
other vertices. Tight edge constraints are preserved and all
other constraints stay feasible by slack. Optimality implies
:math:`\sum_i w_i v_i\geq\tfrac12\sum_i w_i` on the fractional
vertices. For unit prices, the bipartite double of the tight
fractional graph therefore has a perfect matching by the
matching certificate with demand one on every edge.


.. prf:corollary:: Exact rounding within one interpolation cell
   :label: cor-finite-design-proportional-chart-cell-rounding

   Use disjoint proportional fitting blocks with unrestricted
   chart weights. Each chart uses one block or a pair. Let
   :math:`s` be a feasible real subtotal vector for the
   problem with linearly interpolated block risks. Restrict each
   integer subtotal to the floor or ceiling of its coordinate in
   :math:`s`. The least feasible total in these intervals is
   the sum of the floors, one row for each forced increase, and
   the minimum vertex-cover size of a graph on the remaining
   blocks.

.. prf:proof::

   Increasing a subtotal weakly decreases its block risk.
   Rounding all coordinates up is therefore feasible. For a unary
   chart that fails at the lower value, its sole block must
   increase. For a pair chart, evaluate the four combinations of
   lower and upper subtotals. If both lower values suffice, the
   chart imposes no rounding constraint. Otherwise, if exactly one of the
   single-block increases suffices, force that block. If neither block
   suffices alone, force both. If each block suffices alone,
   add an edge requiring at least one increase. The all-upper
   combination is feasible in every case. If a coordinate is
   already an integer, its two endpoint values coincide, so it
   cannot require an increase.

   Take the union of the forced blocks and remove the edges they
   cover. A cover of the remaining edges gives all other
   necessary increases. Conversely, any feasible rounding
   increases every forced block and covers those edges.
   Every increase costs one row, so minimum cover gives the
   optimal total in the intervals.

If :math:`s` minimizes the interpolated relaxation and the
rounded total equals :math:`\lceil\sum_i s_i\rceil`, the rounded
allocation is globally optimal. More generally, the rounded
total is a feasible upper bound. For an exact example where
the smallest total in the interpolation cell is larger, take
one singleton center and three singleton leaves with unit floors.
Each chart uses center coefficient one and leaf coefficient ten,
and the target is :math:`43/4`. For a center increment
:math:`x` and leaf increment :math:`y_j`, the largest
per-row risk decreases give
:math:`1/4\leq x/2+5y_j`. Summing over the leaves gives a
lower bound of :math:`3/20` on the total increment, attained
at :math:`x=0` and :math:`y_j=1/20`. Rounding in that cell
forces all three leaves to increase. One additional center row
with the leaves at their floors meets every target and attains
the global lower bound of five rows.

The excess number of added rows can grow with the number of
leaves. With :math:`m` leaves, set their coefficients to
:math:`2m` and keep the deficit at the floors equal to
:math:`1/4`. The relaxation needs :math:`1/4` extra row in
total, assigning :math:`1/(4m)` to each leaf. Rounding in
that cell adds :math:`m` rows, while one center row still
meets all the targets. The total-budget ratio approaches two.

For a general instance whose block floors are at least
:math:`k\geq1`, rounding all coordinates up gives at most
:math:`(1+1/k)\sum_i s_i` rows since
:math:`\lceil s_i\rceil\leq s_i+1\leq(1+1/k)s_i`.
The exact rounding within the cell is at least as good.
When :math:`s` is optimal for the relaxation, this also
bounds the ratio to the global integer optimum.


The reference function
``tools.risk_research.robust_bounded_cover.minimum_chart_cell_rounding``
uses the block risks at the two integral endpoints of each
interpolation interval.


.. prf:corollary:: Exact hitting sets for charts with larger support
   :label: cor-finite-design-chart-cell-eligible-increases

   Within the same interpolation cell, a chart may use more
   than two proportional blocks. If it fails at all lower
   endpoints, let :math:`\delta_j>0` be its excess risk
   there and let :math:`d_{ji}\geq0` be the chart's risk
   decrease from raising only block :math:`i` to its upper
   endpoint. For the eligible set
   :math:`E_j=\{i:d_{ji}\geq\delta_j\}`, the constraint
   reduces exactly to requiring an increase in at least one
   block of :math:`E_j` if and only if

   .. math::

      \sum_{i\notin E_j}d_{ji}<\delta_j.

.. prf:proof::

   For any set of increases, the chart's total risk decrease
   is the sum of its respective decreases because the fitting
   blocks are disjoint. Any increase in :math:`E_j` alone
   meets the target. Among choices disjoint from :math:`E_j`,
   the largest decrease uses every ineligible block. The
   displayed strict inequality says this largest decrease still
   fails. If the inequality fails, increasing all the ineligible
   blocks meets the target while avoiding :math:`E_j`, proving
   necessity.

When every binding chart satisfies this condition, minimum
rounding is the minimum hitting set of the eligible sets.
If the eligible sets are intervals in a common block order,
the earliest-ending interval rule in
:prf:ref:`prop-finite-design-robust-interval-cover` applies.
For a laminar family, its inclusion-minimal eligible sets are
disjoint, and each other set contains a minimal one. Choosing
one block per minimal set attains the least number of
increases. With positive row prices, choose the cheapest
block in each minimal set.


.. prf:corollary:: Hitting cuts from exact chart-box evaluations
   :label: cor-finite-design-chart-box-rounding-hitting-cuts

   Within a fixed rounding cell, let :math:`F(S)` say that
   increasing precisely the blocks of :math:`S` meets a
   worst-case risk target over a feasible chart probability box.
   Assume the all-lower allocation fails and the all-upper
   allocation is feasible. Write :math:`I` for the blocks
   allowed to increase. Define
   :math:`E=\{i\in I:F(\{i\})\}`. The feasible subsets are
   exactly those meeting :math:`E` if and only if
   :math:`F(I\setminus E)` is false. This check uses the greedy
   chart-box evaluation on the singleton increases and their
   ineligible complement.

.. prf:proof::

   Adding any allowed increase weakly lowers each chart risk.
   Since all admissible probabilities are nonnegative, it
   also weakly lowers the worst risk. Feasibility is therefore
   preserved by adding blocks to a feasible subset. Any subset
   meeting :math:`E` is feasible. Every subset disjoint from
   :math:`E` lies in the complement, so all of them fail
   exactly when the complement itself fails.

If the complement is feasible, deleting increases that can
be dropped while retaining feasibility gives an inclusion-minimal
feasible witness that avoids every eligible singleton. One pass
suffices since a deletion that fails earlier also fails after
any further deletions.

A general exact representation uses more hitting constraints.
Starting with any infeasible set :math:`S`, test additional
blocks one by one and keep additions that remain infeasible.
The resulting set is inclusion-maximal infeasible. Every
feasible allocation must contain a block outside it. The
complements of all maximal infeasible sets give an exact
hitting-set description. Indeed, every infeasible set is
contained in a maximal one. Each cut is necessary since its
own maximal infeasible set meets the complement of every
other maximal infeasible set.

This also gives a finite separation procedure. Minimize the
number of increases subject to the current hitting constraints
and evaluate the resulting allocation against the probability
box. If it passes, its objective reaches the lower bound
from the current constraints. If it fails, add a hit on the
complement of a maximal infeasible set containing that
allocation. The new constraint excludes the failed allocation.
The same procedure can check several boxes at each step.
No enumeration of the extreme probability vectors is needed
for an individual feasibility check.

The research helpers
``rounding_single_hit_set`` and ``maximal_infeasible_rounding_cut``
in ``tools.risk_research.robust_bounded_cover``
take a monotone feasibility evaluator and return the appropriate
constraint or an explicit counterexample to the singleton rule.


.. prf:corollary:: A bounded exact search for chart-box rounding
   :label: cor-finite-design-chart-box-rounding-search

   Given the chart risks at the lower endpoints and the risk
   additive reductions from individually increasing every block
   allowed to increase in the fixed cell, the least number of
   increases within an allowance can be
   found by the finite separation procedure in
   :prf:ref:`cor-finite-design-chart-box-rounding-hitting-cuts`.
   The reference function
   ``tools.risk_research.robust_box_charts.minimum_box_rounding_increases``
   uses exact greedy box evaluation and a bounded search for the
   smallest set meeting the collected cuts.

Each search branches on the elements of an unhit cut. Every
feasible extension contains at least one of those elements,
so the branches cover the remaining possibilities. Once no
cut is unhit, retain the candidate and search only smaller
sets. If the search exhausts all branches, its best candidate
is the least set meeting the cuts. The exact box evaluation
then certifies that candidate or produces another cut. If no
candidate meets the cuts within the allowance, no valid
rounding fits the allowance. An exhausted computational work
limit leaves the outcome unresolved.


.. prf:corollary:: Reusable target intervals from rounding cuts
   :label: cor-finite-design-chart-box-rounding-target-interval

   In a fixed rounding cell and chart probability box, let
   :math:`W(S)` be the exact worst risk after increasing the
   blocks in :math:`S`. A recorded failed set :math:`B`
   gives the hit on :math:`I\setminus B` at every target
   strictly below :math:`W(B)`.

   Suppose :math:`S_\star` meets a collection of such cuts
   and has the least number of increases among all sets meeting
   them. Let :math:`\theta` be the smallest worst risk among
   their failed sets. Then :math:`S_\star` is optimal for
   every target in

   .. math::

      [W(S_\star),\theta).

   With an empty collection, there is no upper endpoint.

.. prf:proof::

   For a target below :math:`W(B)`, monotonicity excludes
   every subset of :math:`B`. Any feasible set therefore
   meets its complement. Thus every feasible allocation at a
   target below :math:`\theta` meets all recorded cuts and
   costs at least :math:`|S_\star|` increases. Any target at
   or above :math:`W(S_\star)` makes that allocation feasible.
   The lower bound and the feasible witness coincide on the
   stated interval.

The same cuts can be carried to a tighter target or another
row allowance in the same cell and probability box. For a
looser target, retain cuts whose failed-set risks are still
strictly above the target. In the capped two-chart example
with risks :math:`(2,2)` at the floors and one private
unit decrease per block, each chart has a probability between
:math:`1/3` and :math:`2/3`. The two singleton failure
sets have worst risk :math:`5/3`, and raising both blocks
has risk one. Two increases are optimal throughout
:math:`[1,5/3)`. At :math:`5/3` one increase meets the
target.


.. prf:corollary:: Cardinality bounds from a separating probability vector
   :label: cor-finite-design-chart-box-rounding-cardinality

   Write the risk of chart :math:`j` as
   :math:`r_j(S)=b_j-\sum_{i\in S} g_{ji}` with
   :math:`g_{ji}\ge 0`. If a subset :math:`B` fails, choose
   a probability vector :math:`q` in the box with
   :math:`d=\sum_j q_j r_j(B)-\tau>0`.
   Put :math:`g_i(q)=\sum_j q_j g_{ji}`. Every feasible
   subset :math:`S` must satisfy

   .. math::

      \sum_{i\in S\setminus B}g_i(q)\ge d.

   Hence at least :math:`k` blocks outside :math:`B` must
   be increased, where :math:`k` is the shortest descending
   prefix of the outside gains whose sum reaches :math:`d`.
   If no such prefix exists, the cell is infeasible.

.. prf:proof::

   The risk at :math:`q` for :math:`S` is the risk at
   :math:`q` for :math:`B`, plus the gains of removed
   increases :math:`B\setminus S`, minus the gains of new
   increases :math:`S\setminus B`. The lost gains are
   nonnegative. To meet the target, the new gains must
   therefore total at least :math:`d`. The largest
   :math:`k-1` available gains sum to less than :math:`d`,
   so any feasible subset needs at least :math:`k` new
   increases. The same argument with the entire outside set
   proves infeasibility if its gains sum to less than
   :math:`d`.

When :math:`B=\varnothing`, a shortest prefix that passes
the full box check attains the resulting budget bound.
The research solver tries this certificate at the floors
with a separating probability vector that maximizes the
floor risk.

The bound can capture several rows at once. For a single
chart with :math:`m` unit gains and a deficit of
an integer :math:`1\le k\le m` at the floors, the prefix certifies the budget
:math:`k` in one step. The maximal failed subsets are
exactly the :math:`(k-1)`-subsets. The hit associated to
one such subset excludes that subset and its proper subsets.
Thus all :math:`\binom{m}{k-1}` maximal-failure hits are
needed to certify the same lower bound using only those
hits: omitting one leaves its failed set feasible for the
remaining hits.


.. prf:corollary:: Optimizing the probability witness for a fixed row allowance
   :label: cor-finite-design-chart-box-rounding-minimax

   In a fixed rounding cell, use baseline risks :math:`b_j`
   and nonnegative gains :math:`g_{ji}` from increasing
   block :math:`i`. Let :math:`Q` be a nonempty probability
   box with the unit-sum constraint and let :math:`k` be an integer
   row allowance between zero and the number of blocks.
   For :math:`q\in Q` write :math:`g_{(1)}(q)\geq
   g_{(2)}(q)\geq\cdots` for the sorted values of
   :math:`g_i(q)=\sum_jq_jg_{ji}`. The minimum worst risk
   with fractional increments between zero and one and total
   at most :math:`k` is

   .. math::

      \max_{q\in Q}
      \left\{\sum_jq_jb_j-\sum_{r=1}^k g_{(r)}(q)\right\}.

   This is a lower bound for the minimum risk with integer
   increments. If a size-:math:`k` subset that takes the
   largest gains at a maximizing probability attains this
   bound in the full box, the subset is optimal among integer
   allocations within the allowance.

.. prf:proof::

   The loss :math:`\sum_jq_j(b_j-\sum_i g_{ji}x_i)` is
   bilinear on the probability polytope and the fractional
   allocation polytope. Finite-dimensional linear programming
   duality exchanges the minimum over allocations with the
   maximum over probabilities. For fixed probabilities, the
   largest gain under the allowance is attained by taking
   the :math:`k` largest gains in full. Moving mass from a
   smaller gain to a larger gain proves that claim, and
   nonnegative gains allow filling unused allowance.
   Restricting the minimum to integer allocations can only
   raise it. A feasible subset attaining the lower bound
   proves equality.

The bound can also be written as a linear program in
:math:`q,\lambda,z`. Maximize
:math:`\sum_j q_j b_j-k\lambda-\sum_i z_i` over
:math:`q\in Q`, :math:`\lambda\geq0`, and
:math:`z_i\geq\max(0,g_i(q)-\lambda)`. At fixed
:math:`q`, a threshold between the :math:`k`-th and
:math:`(k+1)`-st gains gives the sum of the :math:`k`
largest gains. At allowance zero use a threshold at least
as large as every gain. At full allowance use threshold zero.

In the two-chart case, :math:`q=(t,1-t)` ranges over an
interval. Each gain is affine in :math:`t`. Between
crossings of distinct gain lines, the top :math:`k` set
is constant and the objective is affine. Endpoints and
in-range pairwise crossings suffice to compute the bound.

With :math:`m\geq2` charts, unrestricted probabilities,
baseline risks two, and one private unit gain per chart,
giving each block a fractional increase of :math:`1/m`
uses total one and has worst risk :math:`2-1/m`.
Uniform probabilities certify that bound.
Every integer allocation leaving a chart uncovered has
worst risk two. Thus the target :math:`2-1/m` needs
all :math:`m` increases in the integer problem. Each
chart can realize these values by the reciprocal term
:math:`2/n` on its one private block with counts one or two.


.. prf:corollary:: Exact rounding can encode subset sum with two charts
   :label: cor-finite-design-two-chart-rounding-subset-sum

   Deciding whether a fixed rounding cell has a feasible
   subset of increases within a row allowance is NP-complete
   even with two charts and unrestricted chart probabilities.
   The gains, baseline risks, risk target, and row allowance
   are nonnegative integers encoded in binary. The reduction also admits
   a representation as reciprocal block terms at counts one
   and two, with chart-specific constant terms.

.. prf:proof::

   Take a subset-sum instance with :math:`n\geq 1` positive
   integers and target :math:`T` between zero and their
   sum. Append :math:`n` zeros to the input list
   :math:`(a_i)`. A subset of the original numbers with
   sum :math:`T` exists exactly when :math:`n` entries
   of the padded list have that sum.

   Fix an integer :math:`M>\max_i a_i`. On block
   :math:`i` give the two charts gains
   :math:`a_i` and :math:`M-a_i` respectively.
   Let the allowance be :math:`n`, the common risk target
   be :math:`\tau=4nM`, and the baseline risks be
   :math:`\tau+T` and :math:`\tau+nM-T`.
   Unrestricted probabilities require both individual
   charts to meet the target. A feasible selection must
   therefore produce gains of at least :math:`T` and
   :math:`nM-T` respectively. Each selected block
   contributes exactly :math:`M` to the two gains
   combined. The allowance forces exactly :math:`n`
   selected blocks and equality in both gain inequalities.
   Conversely such a selection meets the common target.

   For reciprocal block terms, use coefficient twice the
   corresponding gain and let each count increase from
   one to two. The difference in those terms equals the
   prescribed gain. In either chart the sum of these
   coefficients is at most :math:`4nM`. The baseline
   can therefore be completed by a nonnegative constant.
   The reduction uses polynomially many bits. To verify a proposed subset,
   check its size and compare the two integer gain sums with
   the respective baseline deficits.



.. prf:corollary:: Certifying an integer witness at a two-chart probability
   :label: cor-finite-design-two-chart-rounding-integral-witness

   In :prf:ref:`cor-finite-design-chart-box-rounding-minimax`,
   assume there are two charts with first-chart probability
   in an interval :math:`[a,b]`. Take a probability
   :math:`t_\star` that maximizes the relaxed lower bound
   for integer allowance :math:`k`. An integer allocation
   of size :math:`k` attains that bound if and only if it
   selects the :math:`k` largest gains at :math:`t_\star`,
   resolving ties so that the resulting chart risk difference
   :math:`D=r_0-r_1` satisfies the following condition.

   - At an interior probability, :math:`D=0`.
   - At :math:`t_\star=a<b`, :math:`D\leq0`.
   - At :math:`t_\star=b>a`, :math:`D\geq0`.
   - If the interval is a point, there is no condition on
     :math:`D`.

.. prf:proof::

   The risk of any allocation at :math:`t_\star` is at
   least the relaxed bound by optimality of the sorted gains
   for the fixed probability. If its worst risk attains that
   bound, both inequalities are equalities. The fixed
   probability equality requires a top-:math:`k` selection.
   For such a selection, the risk at probability :math:`t`
   is its value at :math:`t_\star` plus
   :math:`(t-t_\star)D`. This remains at most the bound
   throughout the interval exactly under the stated sign
   conditions. Nonnegative gains allow a selection of size
   at most :math:`k` to be filled to size :math:`k`
   without raising any chart's risk.

All gains strictly above the last selected gain are forced.
If the last gain is tied, the remaining slots can be filled
from that tie set. A row from block :math:`i` changes
:math:`D` by :math:`-(g_{0i}-g_{1i})`. At the left
probability endpoint, take the largest available differences
to minimize :math:`D`. At the right endpoint, take the
smallest to maximize it. At an interior probability, the
ties give a cardinality-constrained subset-sum problem in
the gain differences. If fewer rows are omitted than selected,
subtract the desired sum from the total tied difference and
search for the omitted rows. The integer witness finder checks
these sums with a bounded exact search and verifies the returned
set at both probability endpoints.


.. prf:proposition:: Exact two-chart rounding by nondominated endpoint gains
   :label: prop-finite-design-two-chart-endpoint-gains

   In a fixed rounding cell with two charts and a nonempty
   probability interval, replace each optional increase by its
   pair of weighted gains at the two probability endpoints.
   Process the increases in any order, storing for each number
   of selected rows only the nondominated gain pairs. Here a
   pair dominates another when both of its gains are at least
   as large. After all blocks are processed, the minimum
   worst risk at a fixed allowance is obtained by subtracting
   a retained gain pair from the two baseline endpoint risks
   and minimizing the larger residual.

.. prf:proof::

   For a fixed rounded allocation, the risk is affine in the
   probability, so its maximum is at one of the two endpoints.
   The gain pair of a subset is the sum of the individual
   pairs. When processing one block, a feasible gain pair
   either retains a previous pair of the same size or adds
   that block's pair to a previous pair of size one less.
   If a pair is dominated at some size, every extension of
   it is dominated by the corresponding extension of its
   dominator, since the two extensions add the same later
   gains. Dominance pruning therefore preserves an optimum.
   Nonnegative gains permit filling the whole allowance.
   Keeping one predecessor per retained pair recovers an
   allocation attaining the minimum.

A retained list may be ordered by decreasing first gain,
in which case its second gain is strictly increasing.
To add a block, merge the old list and the translated list
of the previous size, preferring the larger second gain
at a tie in the first. Keep a pair only if its second gain
exceeds the best already seen. This scans each pair of
lists once. If the allowance selects more than half the
blocks, start from the all-increased risks and enumerate the
smaller set of omissions. In that form, an omission adds
risk at both endpoints, so retain the smallest pairs under
the same componentwise comparison. The number of retained
pairs can still grow with the instance, so the reference
search has an explicit work allowance.


Equal endpoint-gain pairs can be processed as a group.
Only the number selected from such a group changes its
total pair. Consider at most as many members of a group
as rows sought. Divide those members into disjoint bundles
of sizes one, two, four, and successive powers of two,
with the last bundle truncated to the remainder. Each
integer from zero to the considered group size is a sum
of bundle sizes, since each new bundle is at most one
more than the sum of its predecessors. Processing a bundle adds its total pair
at its full row count. The same argument applies when
the search enumerates omissions.


.. prf:corollary:: Reading a whole two-chart budget curve in one search
   :label: cor-finite-design-two-chart-endpoint-budget-curve

   After the selected-row version of
   :prf:ref:`prop-finite-design-two-chart-endpoint-gains`
   finishes, read the minimum worst risk from every count
   up to the largest row allowance. This gives the exact
   nonincreasing risk curve. Its first entry that meets a
   given target gives the minimum row allowance within
   this range.

.. prf:proof::

   The recurrence stores a nondominated list at each count.
   Updating a count only uses that count and smaller counts
   from before the update. Running up to a larger allowance
   therefore preserves the same optimum at each smaller count.
   Additional rows weakly decrease every chart risk, so the
   resulting curve is nonincreasing. Its first target crossing
   is therefore exact.

The function
``tools.risk_research.robust_box_charts.two_chart_rounding_risk_curve``
returns the curve from one bounded search. The omission
shortcut for one large allowance complements a different
number of rows at each count, so the curve uses selected-row
states throughout.


.. prf:proposition:: Vertex gains in a three-chart rounding cell
   :label: prop-finite-design-three-chart-vertex-gains

   Let :math:`\Lambda=\{\lambda\in\mathbb{R}^3: \ell\le\lambda\le u,\ \sum_{c=1}^3\lambda_c=1\}`
   be a nonempty probability box. In a fixed cell let :math:`F` be
   the three floor risks and :math:`g_j\ge0` the risk reduction
   vector for selecting optional row :math:`j`. The set :math:`V` of
   vertices of :math:`\Lambda` has at most six elements. It is
   obtained by fixing two coordinates at bounds, using the
   unit-sum condition for the third, and discarding infeasible
   or duplicate results. For a selected set :math:`S`, the worst
   risk is

   .. math::

      \max_{v\in V}\left(v^\mathsf{T}F
         -\sum_{j\in S}v^\mathsf{T}g_j\right).

   For any fixed cardinality, retaining just the componentwise
   nondominated sums of the vertex-gain vectors after each
   processed row preserves the exact optimum. When enumerating
   omitted rows, start with the risks after all increases and
   negate each vertex-gain vector.

.. prf:proof::

   If two coordinates are strictly within their intervals, equal
   and opposite perturbations in those coordinates express the
   point as the midpoint of two distinct feasible vectors.
   Conversely, if two coordinates are at bounds, every feasible
   convex decomposition fixes both at those same values and the
   sum condition forces the third. This also enumerates the
   vertices of a segment or a singleton. In the two-dimensional
   case the six coordinate bounds give at most six polygon
   edges, hence at most six vertices. A linear functional
   attains its maximum at a vertex.

   At every processed prefix and selected count, two
   attainable gain vectors have the same available
   continuations. A componentwise larger vector weakly
   improves all vertex scores under each continuation.
   Keeping the undominated sums therefore suffices by
   induction, including when some omitted-row reductions
   have negative signs. Nonnegative chart reductions in the
   original selection ensure that an optimum under an upper
   row allowance can always use the full allowance.

The function
``tools.risk_research.robust_box_charts.minimum_three_chart_rounding_risk``
implements the fixed-budget search with exact coefficients.
Its work limit covers the dominance comparisons because the
number of retained vectors can grow with the cell width.


.. prf:corollary:: Linear dominance scan for two active vertices
   :label: cor-finite-design-two-vertex-rounding-skyline

   When the rounding search has two active probability vertices,
   each prefix and cardinality update filters its merged gain
   vectors with at most one dominance comparison per candidate
   after the first. The retained vectors and their row witnesses
   agree with a scan that compares every previously retained
   vector until it finds a dominating vector.

.. prf:proof::

   The unchanged and row-increased lists each have descending
   lexicographic order because adding a common vector preserves
   that order. Merge them in that order. Every previously
   retained first gain is at least the next candidate's first
   gain. Therefore a retained pair dominates the candidate
   exactly when its second gain is at least the candidate's.
   The second gains of retained pairs strictly increase, so
   the last retained pair has their maximum. Comparing with it
   gives the same retention decision, including equal vectors.
   The same traversal keeps the same first row witness at each
   equality, and induction preserves this agreement at every
   prefix and count. The order argument also holds for signed
   omission gains and for risk-only states.


.. prf:corollary:: Indexed dominance scan for three active vertices
   :label: cor-finite-design-three-vertex-rounding-skyline

   With exactly three active probability vertices, a merged
   update with :math:`m` gain vectors admits an exact dominance
   scan in :math:`O(m\log(m+1))` comparisons and :math:`O(m)`
   storage. The scan preserves the retained vectors and row
   witnesses of the direct dominance scan.

.. prf:proof::

   In descending lexicographic order every earlier candidate's first
   gain is at least the current first gain. Rank the distinct second
   gains in decreasing order. For a candidate of rank :math:`r`, an
   earlier retained candidate dominates it exactly when the maximum
   third gain over the rank prefix :math:`1,\ldots,r` is at least
   its third gain. An empty prefix of retained candidates gives no
   dominator.

   A Fenwick tree stores the maximum of the retained third gains over
   each of its rank intervals. A query partitions the prefix into
   at most :math:`O(\log(m+1))` intervals. A retained candidate updates
   only the intervals containing its rank, also at most
   :math:`O(\log(m+1))` intervals. The initial comparison sort of second
   gains has the same total comparison order as the queries and
   updates combined.

   Equal second gains share a rank and the maximum test is inclusive.
   The stable merge and identical retention decisions therefore
   preserve the first row witness at equality. The argument uses
   only order and applies also to signed omission gains and to
   risk-only states.

   The implementation first checks earlier groups of strictly
   larger first gain using at most two coordinates per pair. Within
   a tied group the second gains are already in descending order,
   so the retained third gains are strictly increasing. One
   comparison with their maximum decides whether that group
   contains a dominator. When this comparison finds none, the
   original scan would have checked the entire tied group. When it
   finds one, the original scan would have checked at least one
   pair there. These lower bounds and the original three-unit pair
   charge give a running lower bound :math:`s` on the savings,
   after paying for detecting changes in the first gain.

   For :math:`r` unprocessed candidates the original scan would
   charge at least another :math:`3r` units because a survivor
   already exists. Writing :math:`n` for the number of survivors
   plus :math:`r` and :math:`b` for the bit length of :math:`n`,
   the indexed remainder costs at most :math:`n(2+2b)+rb` units.
   This includes ranking and updating every indexed item and
   querying only the unprocessed candidates. The solver seeds the
   index with the stable survivors only when this bound fits
   :math:`s+3r`. Consequently each merge charges at most the work
   of the original direct scan. The decision depends on the candidates.

   Each pair check in an earlier group earns one unit toward
   :math:`s`, and the first-gain and tied-group checks together use
   at most two comparisons per candidate. While at least 32
   candidates remain, the index is admitted before the direct
   prefix performs more than :math:`O(m\log(m+1))` earlier-group
   checks. The candidate that first reaches this threshold uses at
   most :math:`m` checks, and a suffix shorter than 32 contributes
   at most :math:`31m` more. The hybrid therefore has the same
   asymptotic comparison bound as the index.



.. prf:corollary:: Removing probability vertices at a fixed row allowance
   :label: cor-finite-design-fixed-count-vertex-dominance

   At a fixed selected count :math:`k`, let :math:`B_v` be
   the floor risk at probability vertex :math:`v` and
   :math:`g_{vj}` the gain from row :math:`j`. Vertex
   :math:`v` has risk at most vertex :math:`u` under every
   size-:math:`k` selection if and only if

   .. math::

      B_v-B_u\ \le\
      \sum_{j=1}^k \delta_{(j)},\qquad
      \delta_j=g_{vj}-g_{uj},\qquad
      \delta_{(1)}\le\cdots\le\delta_{(n)}.

   Such a vertex can be omitted from the risk maximum.
   The criterion also applies to the fixed number of omitted
   rows using the signed gains and full-selection baseline
   of :prf:ref:`prop-finite-design-three-chart-vertex-gains`.

.. prf:proof::

   The largest possible risk difference between the two
   vertices is the baseline difference minus the smallest
   sum of :math:`k` distinct differences. This sum takes the
   :math:`k` smallest terms. Weak domination is transitive.
   Strict domination somewhere forces a strict inequality
   between mean risks under the uniform distribution of
   size-:math:`k` subsets. Vertices can therefore be tested
   in descending order of that mean, retaining one
   representative per undominated class.

If fixed-count pruning is enabled and the search finds that a single vertex
dominates the others, the integer optimum takes the largest
gains at that vertex. This uses just a small precheck before
the general search.


.. prf:corollary:: Reading the complete three-chart budget curve
   :label: cor-finite-design-three-chart-budget-curve

   Keeping the selected-row frontier at each count from
   zero to an allowance :math:`A` gives the exact
   three-chart worst-risk curve at all those counts.
   A vertex :math:`v` may be omitted for the whole curve if
   :math:`B_v-B_u` is at most the sum of up to :math:`A`
   smallest negative differences :math:`g_{vj}-g_{uj}`
   for another vertex :math:`u`.

.. prf:proof::

   Updates at each count use only that count and smaller
   counts from the preceding prefix, so tracking all counts
   through :math:`A` preserves their separate optima. To
   remove a vertex for the whole curve, maximize the risk
   difference over subsets of size at most :math:`A`.
   The smallest possible sum of differences takes all
   negative terms if fewer than :math:`A` are available
   and the :math:`A` smallest terms otherwise. Once that
   maximum difference is at most zero, every exact count
   in the curve can omit the vertex. The mean-order
   comparison can use the distribution that first chooses
   a count uniformly and then a uniform subset of that count.

The function
`tools.risk_research.robust_box_charts.three_chart_rounding_risk_curve`
returns this curve from a single bounded search.
The curve is nonincreasing because every row gain is
nonnegative. The first value at most a prescribed target
gives the least row allowance within the curve.


.. prf:proposition:: The fractional bound for three charts
   :label: prop-finite-design-three-chart-fractional-arrangement

   In a fixed three-chart rounding cell, the fractional
   row bound of :prf:ref:`cor-finite-design-chart-box-rounding-minimax`
   is attained at a vertex of the subdivision of the
   probability box by pairwise weighted-gain equalities.
   After eliminating the third chart probability, a sufficient
   candidate set is the feasible intersections of independent
   pairs of lines drawn from the coordinate bounds and the
   weighted-gain equalities.

.. prf:proof::

   In the two independent probability coordinates, every
   weighted gain is affine. A gain equality either holds
   everywhere, never holds, or defines a line. On each cell
   cut out by the nontrivial lines, the gain order is fixed
   up to ties. The sum of the largest gains for the chosen
   row allowance is therefore affine on the cell and its
   closure. The floor risk is also affine, so their difference
   has a maximum at a vertex of that cell.

   Each vertex is determined by two independent line
   constraints, including constraints from the probability
   bounds. The same conclusion holds in a box reduced to a
   segment, because the segment lies on a bound line and
   its subdivision endpoints lie on independent lines.
   For a point the coordinate bounds already fix its
   vertex. Gain ties give equal sums for every allowed
   choice of the tied gains.

.. prf:corollary:: Cubic candidate enumeration for the three-chart bound
   :label: cor-finite-design-three-chart-cutoff-arrangement

   It suffices to test the probability-box vertices, feasible
   intersections of a gain-tie line with a probability bound,
   and feasible points where three gains agree on two independent
   gain-tie lines. After grouping identical affine gain functions,
   the candidate count is at most cubic in their number.

.. prf:proof::

   For each set of :math:`k` rows, consider the closed region
   on which every selected gain is at least every unselected
   gain. On each such region the fractional objective is
   affine. These regions cover the probability box, so a
   maximum occurs at a vertex of one of them. Two independent
   active constraints determine that vertex. If at least one
   is a probability bound, it is among the first two sets of
   candidates. Otherwise there are active gain-tie constraints
   between selected and unselected rows. Each active tie has
   the same value at the point, because the lowest selected
   gain equals the highest unselected gain.

   Within the set of gains having that common value, fix the
   earliest row in the enumeration. The differences from this row span all pairwise
   differences of gain slopes in that set, so two of them
   are linearly independent. The corresponding two equalities
   involve only three rows and determine the same point.
   A box of lower dimension is covered by its bound lines
   and vertices. Identical gain functions add no independent
   constraints. The enumeration tests at most six line
   intersections per pair and one point per triple.

``tools.risk_research.robust_box_charts.three_chart_rounding_relaxation``
returns the exact value and one maximizing probability. It
charges for the pair and triple enumeration, deduplicates
the feasible intersection points and charges for the
remaining objective evaluations.


.. prf:corollary:: Three-chart integer witnesses use only the cutoff tie
   :label: cor-finite-design-three-chart-cutoff-tie

   Fix any maximizing probability in
   :prf:ref:`prop-finite-design-three-chart-fractional-arrangement`
   and an allowance strictly between zero and the number of
   optional rows. Every integer selection attaining the
   fractional bound can be extended to the full allowance.
   A full-size witness selects all rows whose weighted gains
   strictly exceed the cutoff gain and completes its selection
   using only rows tied at the cutoff. Minimizing the worst
   risk in this reduced cell decides whether such a witness exists.

.. prf:proof::

   At the maximizing probability, the weighted risk of any
   full-size selection is at least the fractional bound. Its
   worst risk over the box is at least its risk at that
   probability. For a witness the two inequalities must be
   equalities. The first equality requires a maximum-gain
   selection at that probability, which gives the stated
   cutoff rule. Among selections satisfying this rule, a
   witness exists exactly when the minimum worst-case risk
   of the reduced cell equals the fractional bound. Row gains
   are nonnegative, so adding rows up to the full allowance
   preserves any witness.

``tools.risk_research.robust_box_charts.three_chart_rounding_integral_witness``
uses the maximizing probability to fix the rows above the
cutoff, then calls the exact vertex search on the remaining tied
rows. If the reduced optimum exceeds the lower bound, no
integer allocation in the cell attains the fractional bound.


.. prf:proposition:: Cutoff equalities for an arbitrary chart probability box
   :label: prop-finite-design-multichart-fractional-cutoff

   Fix a rounding cell with :math:`n` optional rows, nonnegative
   gains, and a nonempty probability box for :math:`m` charts.
   After fixing coordinates whose probabilities are constant
   on the box, let :math:`v` coordinates remain variable.
   For a row allowance strictly between zero and :math:`n`,
   a maximizing probability for the fractional bound in
   :prf:ref:`cor-finite-design-chart-box-rounding-minimax`
   can be chosen by imposing the unit-sum condition together
   with probability bounds and equalities among weighted gains.

   When :math:`v\ge2`, it suffices, for each
   :math:`0\le t\le v-1`, to fix :math:`v-1-t` distinct
   variable probabilities at one of their bounds. For
   :math:`t>0`, choose :math:`t+1` distinct gain functions and
   require that their values agree. Solve these constraints
   with the sum condition for the remaining probabilities.
   Keep a solution if it is unique for its system and feasible
   in the box. For :math:`t=0`, the probability bounds and
   the sum condition suffice.

.. prf:proof::

   Each selection of the allowed number of rows defines a
   closed region of the box where each selected gain is at
   least each unselected gain. The regions cover the box.
   On each region the fractional objective is affine, so
   a maximum is attained at a vertex of one of the regions.

   In the affine sum plane, this vertex has :math:`v-1`
   independent active constraints. First choose independent
   constraints from all active probability bounds. Their
   coordinate indices are distinct. Put :math:`t` equal to
   the number of additional independent constraints needed.
   If :math:`t>0`, these can be chosen among active equalities
   between selected and unselected gains. All such equalities
   occur at the same cutoff value.

   Choose an anchor gain with that value. The differences
   between every other tied gain and the anchor span the
   differences in all the active equalities. Modulo the
   chosen probability bounds, this span supplies
   :math:`t` independent constraints. These involve the
   anchor and :math:`t` other gains. The resulting square
   system, including the sum condition and fixed
   probabilities, has the vertex as its unique solution.
   If every probability is fixed, evaluating the bound
   at that point suffices. The unit-sum condition precludes
   exactly one variable probability.

A singleton box has one candidate. For :math:`v\ge2`, if
:math:`h` affine gain functions remain after deduplicating
on the feasible probability box, the candidate count is at most

.. math::

   v\,2^{v-1}
   + \sum_{t=1}^{v-1}\binom{v}{v-1-t}
                   2^{v-1-t}\binom{h}{t+1}.

This is a polynomial of degree at most :math:`v` in
:math:`h` for a fixed number of varying probabilities.
The function
``tools.risk_research.robust_box_charts.box_rounding_relaxation``
implements the bounded enumeration with rational coefficients.
At zero or full row allowance it uses a single affine
maximization over the box.


The number of tied gains can reach :math:`v`. For example,
take unrestricted probabilities on :math:`v` charts, with
one private unit gain per chart and equal baseline risks.
For :math:`0<k<v`, the sum of the :math:`k` largest
probabilities is at least :math:`k/v`, with equality only
at uniform probabilities. Thus the unique maximizing point
is interior and all :math:`v` gains agree there.


Identifying an optional common block from chart supports
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

When a common block can have zero scale in some charts, chart
widths alone may vary with both the common block and the private
block. Compare the fitted faces by their chart incidence instead.
All faces within a block with positive coefficients have identical
chart memberships. Refining the face classes once for each chart
partitions the active fitting faces by these memberships while
storing one class label per face.

Each chart containing common and private faces joins their two
classes. The private classes have disjoint chart memberships, so
every such pair contains the class of the common faces. If two
distinct pairs appear, they identify its class uniquely. If only
one pair appears, the common class can be identified when all
charts in that class belong to the pair and the other class also
appears alone. The recovered supports still require a check of
coefficient proportionality within each block.

With unrestricted probabilities, each chart imposes its own target.
A chart meeting the target at the fitting floors stays feasible as
rows are added. Such charts can be omitted when recovering a
heterogeneous common layout. If the remaining supports are disjoint,
their exact local budget inverses give the full optimum.


Certifying capped block budgets
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. prf:proposition:: Rational lower certificates from the capped relaxation
   :label: prop-finite-design-chart-lp-weak-dual-certificate

   Fix the common subtotal and row cap as in
   :prf:ref:`cor-finite-design-heterogeneous-block-box-lp`.
   Write the private relaxation as minimizing :math:`c^\top x`
   subject to :math:`Ax\leq b` and
   :math:`\ell_i\leq x_i\leq u_i`, with finite bounds
   that retain an optimum whenever the relaxation is feasible.
   For any nonnegative rational multiplier
   :math:`\lambda`, define :math:`v=c+A^\top\lambda`.
   A certified lower bound is

   .. math::

      L(\lambda)=-b^\top\lambda+
          \sum_i\min\{\ell_i v_i,\ u_i v_i\}.

   With the cost vector set to zero, any positive
   :math:`L(\lambda)` certifies infeasibility. With the private
   row cost vector, the ceiling of the bound plus the common
   subtotal bounds the integer row budget at that subtotal.

.. prf:proof::

   At a feasible point :math:`x`, the multiplier term
   :math:`\lambda^\top(Ax-b)` is nonpositive. Thus
   :math:`c^\top x\geq v^\top x-b^\top\lambda`.
   The minimum of this affine expression over the variable bounds
   is :math:`L(\lambda)`. For rational coefficients, probability
   bounds, and target, all comparisons can be exact even if the
   multiplier was obtained numerically.

   The row cap gives finite upper bounds for each private subtotal.
   Choose every local score variable as its interpolated risk.
   This choice lies between zero and its risk at the private
   floor. Let :math:`R` be the maximum chart score at all
   private floors with the chosen common subtotal. All feasible
   plans can use a threshold at a chart score and
   :math:`y_j=(r_j-\theta)_+`. They can therefore use
   :math:`\theta,y_j\in[0,R]`. These choices retain every feasible
   vector of private subtotals and bound all coordinates
   needed in the certificate.


.. prf:corollary:: A single multiplier bounds every common subtotal
   :label: cor-finite-design-chart-lp-common-envelope

   Use one finite integer row cap :math:`B` after deducting unused
   fitting floors. Assume the cap can fund the block floors.
   In the linear program of
   :prf:ref:`cor-finite-design-heterogeneous-block-box-lp`, give each
   private subtotal the upper bound
   :math:`B-f_0-\sum_{h\ne i}f_h`, which is independent of the
   common subtotal. Use the secants over this entire fixed
   private range for every common subtotal. Use a direct score
   constraint only when the fixed range is a singleton.
   Bound the local scores by their floor values
   and the threshold and slacks by the maximum chart score at
   all floors. Keep the constraint :math:`\sum_i n_i\leq B-s`.

   For any fixed nonnegative multiplier :math:`\lambda` in
   :prf:ref:`prop-finite-design-chart-lp-weak-dual-certificate`,
   the certificate for the total in the named blocks has the form

   .. math::

      s+L_s(\lambda)=\alpha_\lambda+
          \beta_\lambda U(s)+(1+\gamma_\lambda)s,
      \qquad \beta_\lambda,\gamma_\lambda\geq0.

   This function is convex in the common subtotal. The pointwise
   maximum of any finite set of these certificates is also convex,
   so its minimum over admissible integer common subtotals gives
   a lower certificate for budgets within :math:`B` in the named
   blocks. For an uncapped integer budget, take the smaller of
   the ceiling of this lower certificate and :math:`B+1`.
   Add back the unused fitting floors to obtain the full-design bound.

.. prf:proof::

   With fixed variable bounds, the constraint matrix is independent
   of :math:`s`. The right sides involving a chart's common score
   contain :math:`-a_jU(s)` or
   :math:`-\sum_j L_j a_jU(s)`. The row cap has right side
   :math:`B-s`. All other right sides are constant. In
   :math:`-b(s)^\top\lambda`, this gives nonnegative coefficients
   of :math:`U(s)` and :math:`s`. The box part of the certificate
   is constant since the bounds and the constraint matrix are fixed.
   Adding the common subtotal gives the stated form. Taking a
   maximum preserves convexity and preserves validity at every
   subtotal feasible within the cap. If the uncapped integer
   optimum exceeds :math:`B`, it is at least :math:`B+1`.


With a zero cost vector, the same argument gives the feasibility
certificate :math:`L_s(\lambda)=\alpha_\lambda+\beta_\lambda U(s)
+\gamma_\lambda s`. Any feasible common subtotal lies in its zero
sublevel set. This set is an interval by convexity, so intersecting
the intervals from several multipliers can remove entire ranges of
common subtotals. To propose a multiplier numerically, allow one
nonnegative slack on the right side of every linear constraint and
minimize the slack under the same variable bounds. The rational
certificate then decides whether a proposed exclusion is valid.


For rational chart coefficients, probability bounds, and target,
fix a finite integer row cap. The same certificates can verify
integer feasibility by subdivision. Restrict a private subtotal to
either :math:`n_i\leq m` or :math:`n_i\geq m+1` for an integer
:math:`m` satisfying :math:`\ell_i\leq m<u_i`, where :math:`\ell_i`
and :math:`u_i` are the current bounds. The branches cover all
integer subtotals. If the coordinatewise upper limits fail the
target, the branch is infeasible by monotonicity, even when their
sum exceeds the row cap. A positive zero-objective certificate can
also discard a branch. Check a singleton using the exact block risks
and the greedy worst chart weights. A proposed feasible
integer design is checked against the same target and row cap.

Every split shrinks the integer ranges. The finite procedure
therefore decides feasibility for each allowed common subtotal
even if some numerical multipliers fail to certify a branch.
Numerical LP solutions can suggest a split or a candidate design.
Each rejection or acceptance is verified with rational arithmetic.


.. prf:proposition:: A row cap strengthens the upper-corner risk test
   :label: prop-finite-design-chart-box-deficit-certificate

   Fix the common subtotal and a private integer box
   :math:`\ell_i\leq n_i\leq u_i` with integer private row cap
   :math:`C\geq\sum_i\ell_i`. Write the chart scores as
   :math:`r_j(n)=d_j+\sum_i b_{ji}g_i(n_i)`, where :math:`d_j`
   includes its fixed common contribution, :math:`b_{ji}\geq0`,
   and each local risk :math:`g_i` is nonincreasing and discretely
   convex. Let :math:`p` be a worst feasible weight vector at
   the upper corner :math:`u` and set

   .. math::

      D=\max\{0,\textstyle\sum_i u_i-C\},\qquad
      \eta_i=\bigl(\textstyle\sum_j p_j b_{ji}\bigr)
           \bigl(g_i(u_i-1)-g_i(u_i)\bigr)
           \quad\text{for }u_i>\ell_i.

   Every feasible count vector has worst risk at least

   .. math::

      \sum_j p_j r_j(u)+
      \min_{\substack{0\leq z_i\leq u_i-\ell_i\\
                       \sum_i z_i=D}}\sum_i \eta_i z_i,

   where the minimum assigns deficits only to the coordinates
   with :math:`u_i>\ell_i`. Assign the deficit in increasing order
   of :math:`\eta_i`, using the available capacity at each
   coordinate. The bound retains the upper-corner test when
   :math:`D=0` and can exclude additional branches when :math:`D>0`.

.. prf:proof::

   Evaluate the risk at the same admissible weight vector :math:`p`
   throughout the box. Discrete convexity implies every earlier
   backward step in :math:`g_i` costs at least as much as the step
   from :math:`u_i` to :math:`u_i-1`. Thus the increase of the
   weighted risk is at least :math:`\sum_i\eta_i(u_i-n_i)`.
   The row cap requires total deficit at least :math:`D`, and
   every penalty is nonnegative. The minimum of this linear cost
   over all deficit vectors can therefore use exactly :math:`D`.
   Transferring deficit from a more expensive coordinate to a
   cheaper coordinate with spare capacity cannot increase the cost,
   which gives the stated order. Both capacities and :math:`D`
   are integer, so this argument also gives an integer minimizer.

   For example, take unit floors, upper corner :math:`(2,2)`,
   private row cap three, and unrestricted chart weights on the
   scores :math:`1/n_1+1/n_2` and :math:`2/n_1+1/n_2`.
   The upper-corner risk is :math:`3/2`. The cheapest missing row
   adds :math:`1/2`, so the strengthened bound rules out target
   :math:`7/4`.

.. prf:corollary:: Refining the marginal risk certificate
   :label: cor-finite-design-chart-box-segmented-certificate

   In :prf:ref:`prop-finite-design-chart-box-deficit-certificate`,
   keep the weight vector :math:`p` fixed. For each variable block
   define its increase on the :math:`v`-th missing row by

   .. math::

      \delta_i(v)=\bigl(\textstyle\sum_j p_jb_{ji}\bigr)
          \bigl(g_i(u_i-v)-g_i(u_i-v+1)\bigr),
      \qquad 1\leq v\leq u_i-\ell_i.

   Partition this integer range into contiguous segments. For each
   segment :math:`[a,b]`, reserve capacity :math:`b-a+1` and charge
   the rate :math:`\delta_i(a)` per missing row assigned there.
   Assign the total deficit :math:`D` to segments in order of
   increasing rate, subject to their capacities. The upper-corner
   risk plus this penalty is a lower bound and reduces to the
   previous certificate with one segment per variable block.
   Refinement can only raise the bound. With singleton segments
   the bound is the exact minimum risk at the fixed weights
   :math:`p` within the box and row cap.

.. prf:proof::

   Each block's backward differences are nonnegative and
   nondecreasing. Replacing the differences in a segment by its
   first difference gives a lower marginal cost at each position.
   Every feasible design removes a prefix of rows from each
   block and removes at least :math:`D` rows in total. The
   smallest :math:`D` replacement costs therefore give a lower
   penalty. This sum is computed by the stated assignment.
   Each refinement increases or preserves the replacement cost
   at every position. Taking the smallest :math:`D` costs
   preserves this ordering of the penalties.

   For singleton segments the costs are exact. Break ties so
   that earlier positions of the same block appear first. The
   first :math:`D` positions of the resulting sorted list then
   remove a prefix from every block. The corresponding design
   attains the bound and respects all private subtotals and
   the total cap.

.. prf:corollary:: Optimizing the certificate for two charts
   :label: cor-finite-design-chart-box-two-weight-certificate

   In :prf:ref:`cor-finite-design-chart-box-segmented-certificate`,
   the weight vector may be any admissible vector. For two charts
   write their weights as :math:`(q,1-q)` and let :math:`[L,H]`
   be the resulting feasible interval for :math:`q`. Use the
   weighted corner risk :math:`q r_1(u)+(1-q)r_2(u)` as the base,
   with these same weights in the segment penalty. The resulting
   certificate is concave and piecewise affine in :math:`q`.
   A maximum can be found by evaluating the certificate at
   :math:`L`, :math:`H`, and at the intersections in :math:`(L,H)`
   of pairs of distinct affine segment rates.

.. prf:proof::

   The base risk :math:`q r_1(u)+(1-q)r_2(u)` is affine in
   :math:`q`. The penalty minimizes an affine function of
   :math:`q` over feasible assignments of the fixed deficit, so
   the combined certificate is concave. On any interval between
   intersections, the order of the segment rates is constant.
   The greedy allocation then uses the same segment capacities in
   the same order, making the bound affine throughout that
   interval. Identical rate functions can keep the same tie order
   everywhere. The certificate is continuous, so some interval
   endpoint attains the maximum.

   For example, take two charts with scores :math:`2/n_1` and
   :math:`2/n_2`, bounds :math:`1\leq n_i\leq2`, private cap
   three, and unrestricted weights. Both charts score one at
   the upper corner. A pure chart weight gives certificate one
   because one row can be removed from the other block. At
   :math:`q=1/2`, one missing row costs :math:`1/2` in either
   block and the certificate is :math:`3/2`.

.. prf:corollary:: Optimizing segmented certificates by linear programming
   :label: cor-finite-design-chart-box-segmented-lp

   Use the segments in
   :prf:ref:`cor-finite-design-chart-box-segmented-certificate`.
   Index them by :math:`\nu`, let :math:`m_\nu` be their
   capacities, and let :math:`\mu_{\nu j}` be the segment's
   marginal risk for chart :math:`j`. At weights :math:`p` its
   rate is :math:`\eta_\nu(p)=\sum_j p_j\mu_{\nu j}`.
   The strongest certificate over the probability box is the
   maximum of

   .. math::

      \sum_j p_j r_j(u)+D\theta-\sum_\nu m_\nu y_\nu

   subject to the original constraints on :math:`p` and
   :math:`y_\nu\geq 0`,
   :math:`y_\nu\geq\theta-\sum_j p_j\mu_{\nu j}`.
   There is an optimum with :math:`0\leq\theta\leq
   \max_{\nu,j}\mu_{\nu j}`, using upper bound zero when
   there are no segments.

.. prf:proof::

   Fix :math:`p`. For an assignment
   :math:`0\leq z_\nu\leq m_\nu` with :math:`\sum_\nu z_\nu=D`,
   subtract :math:`\theta` from each rate. The contribution
   of segment :math:`\nu` is bounded below by

   .. math::

      (\eta_\nu(p)-\theta) z_\nu
         \geq -m_\nu(\theta-\eta_\nu(p))_+.

   Summing and adding :math:`D\theta` gives a lower bound on
   the minimum assignment cost. In the greedy assignment,
   every segment cheaper than the last used rate is filled
   and every more expensive segment is empty. Taking
   :math:`\theta` equal to that last rate gives equality,
   including ties and complete use of all segments. When
   :math:`D=0`, choose :math:`\theta=0`.
   Since all rates average nonnegative chart marginals,
   these choices satisfy the stated bounds.

   For the optimum over :math:`p`, each :math:`y_\nu` may
   equal :math:`(\theta-\eta_\nu(p))_+`, yielding the
   linear program. With rational probability bounds, corner
   scores, and segment marginals, a numerical solve can propose
   weights for exact replay. Take rational weights in the box
   that sum to one and evaluate their certificate with rational
   arithmetic. Any such feasible vector gives a lower bound
   regardless of whether it maximizes the linear objective.

.. prf:corollary:: Full refinement recovers the interpolated risk
   :label: cor-finite-design-chart-box-interpolated-risk

   In :prf:ref:`cor-finite-design-chart-box-segmented-lp`, use
   singleton segments and maximize over all feasible chart weights.
   The result equals the minimum, over real private subtotals,
   of the maximum weighted risk over the admissible probability
   box. Keep the common subtotal fixed and linearly interpolate
   each private block risk between successive counts. The private
   box and row cap remain in force.

.. prf:proof::

   Let :math:`Z` contain the real segment allocations with the
   stated capacities and total deficit :math:`D`.
   Let :math:`P` be the weight polytope. The weighted corner
   risk plus the weighted cost of an assignment is affine in
   each of :math:`z` and :math:`p` with the other fixed.
   Linear-programming duality gives

   .. math::

      \max_{p\in P}\min_{z\in Z} F(z,p)
       =\min_{z\in Z}\max_{p\in P} F(z,p),
      \qquad
      F(z,p)=\sum_j p_j r_j(u)+\sum_\nu \eta_\nu(p)z_\nu.

   In the right-hand optimization one may introduce a worst-risk
   variable with one constraint per vertex of :math:`P`.
   The dual multipliers for those constraints sum to one, and
   their weighted average of the vertices is a vector in
   :math:`P`, giving the left-hand optimization.

   For any assignment, move its removals within each block
   toward the upper count, filling the first steps before the
   later steps. Discrete convexity and nonnegative chart
   coefficients make every chart's loss weakly decrease,
   while the resulting private subtotal is preserved. Thus
   a minimizer can remove a prefix and a fraction of at most
   one additional row per block. With singleton segments these
   are exactly the interpolated block risks at those subtotals.
   Monotone risk allows the relaxed design to use the available
   rows up to the upper corner, so total deficit :math:`D`
   suffices for the full capped relaxation.

   For the preceding two-chart example with target risk between
   :math:`3/2` and :math:`2`, the interpolated design at
   :math:`(3/2,3/2)` meets the target, while the minimum
   worst-chart risk with integer counts is two.

Interior interpolation and replication
--------------------------------------

The minimum proper-control count is attainable on every active
simplex or product face with a deterministic interior design.

.. prf:proposition:: Interior lattice for the proper controls
   :label: prop-finite-design-interior-lattice

   Suppose a simplex face has :math:`k` vertices and degree :math:`D\geq k`.
   Set :math:`r=D-k`. Take the
   :math:`\binom{D-1}{k-1}` points
   :math:`t=(\beta+\mathbf 1)/D`, with :math:`\beta` ranging over the
   nonnegative integer :math:`k`-tuples of sum :math:`r`. The square
   evaluation matrix of the proper Bernstein basis on these points is
   nonsingular. On a product face, take all products of these factor
   points to obtain a nonsingular design of size :math:`p_s`.

.. prf:proof::

   Each proper basis element has all exponents at least one. Dividing
   by :math:`\prod_i t_i`, which is positive at these points, leaves the
   degree-:math:`r` Bernstein basis up to nonzero column scalars.
   For :math:`r=0` this is a constant and the design is one point.
   Otherwise the map :math:`v\mapsto(rv+\mathbf 1)/D` is an invertible
   affine map on the barycentric hyperplane, preserving the polynomial
   space of degree at most :math:`r`. On the ordinary lattice
   :math:`v=\gamma/r`, the polynomials
   :math:`\prod_i\binom{r v_i}{\beta_i}` are cardinal functions. At
   :math:`\gamma=\beta` the value is one, and for distinct tuples of the
   same sum at least one :math:`\gamma_i<\beta_i`, giving zero. The number
   of functions is the polynomial-space dimension, so interpolation is
   unique. On product faces the matrix is a Kronecker product of the
   nonsingular factor matrices.

.. prf:corollary:: Proper lattice conditioning after replication
   :label: cor-finite-design-repeated-lattice-rank

   For a simplex factor as in
   :prf:ref:`prop-finite-design-interior-lattice`, let
   :math:`u_\beta=\prod_i(\beta_i+1)` and let :math:`E` evaluate
   degree-:math:`r` Bernstein functions at the interior
   lattice points :math:`(\gamma+\mathbf 1)/D`.
   The proper design matrix is

   .. math::

      A=\frac{D!}{r!D^k}
        \operatorname{diag}(u)E\operatorname{diag}(u)^{-1}.

   On a product face let :math:`Q` be the Kronecker product
   of the factor designs. Let node :math:`j` be repeated
   :math:`n_j\geq1` times. Write :math:`m=\min_j n_j`,
   :math:`M=\max_j n_j` and :math:`q_j` for row :math:`j` of
   :math:`Q`. The replicated design has the same singular
   values as the square matrix
   :math:`B=\operatorname{diag}(\sqrt{n_j})Q`. Its relative
   smallest singular value satisfies both bounds

   .. math::

      \frac{\sigma_{\min}(B)}{\sigma_{\max}(B)}
      \geq \frac{\sigma_{\min}(Q)}{\sigma_{\max}(Q)}
             \sqrt{\frac{m}{M}},
      \qquad
      \frac{\sigma_{\min}(B)}{\sigma_{\max}(B)}
      \geq \frac{\sigma_{\min}(Q)}{\sigma_{\max}(Q)}
       \left(1+\frac{\sum_j(n_j-m)\|q_j\|_2^2}
                        {m\sigma_{\max}(Q)^2}\right)^{-1/2}.

.. prf:proof::

   The degree-:math:`D` Bernstein function with index
   :math:`\beta+\mathbf1` is its degree-:math:`r`
   counterpart times
   :math:`(D!/r!)\prod_i t_i/u_\beta`. Evaluating
   :math:`\prod_i t_i=u_\gamma/D^k` gives the factor design.
   Its Kronecker product has extreme singular values equal to
   the corresponding products of factor singular values.

   The Gram of the replicated design is
   :math:`Q^\top\operatorname{diag}(n_j)Q=B^\top B`.
   It lies between :math:`mQ^\top Q` and :math:`MQ^\top Q`
   in positive-semidefinite order, giving the first bound.
   The Gram also equals :math:`mQ^\top Q` plus the
   positive-semidefinite matrix
   :math:`\sum_j(n_j-m)q_j^\top q_j`. Its largest
   eigenvalue is at most its trace. Adding that trace
   to :math:`m\sigma_{\max}(Q)^2` bounds
   :math:`\sigma_{\max}(B)^2` from above and yields the
   second bound. Each :math:`\|q_j\|_2^2` is a product of
   factor row norms squared, so the second bound can be
   evaluated using the factor matrices and the repeat counts.

.. prf:corollary:: Exact risk for repeated lattice nodes
   :label: cor-finite-design-lattice-replication

   Give every node of each active face's interior lattice at least one
   independent observation under the noise assumptions of
   :prf:ref:`thm-finite-design-skeleton-risk`. Let :math:`A` be the global
   evaluation matrix with one row per distinct lattice node, ordered
   by active face and using the assembled basis. Write :math:`r_j` for
   the repeat count of node :math:`j`. Then the normalized risk is

   .. math::
      R/\operatorname{tr}(\Sigma)
      =\sum_j \frac{(A^{-\top} G_\mu A^{-1})_{jj}}{r_j},

   when :math:`\operatorname{tr}(\Sigma)>0`.

.. prf:proof::

   The matrix :math:`A` is block lower triangular in fitting order
   with the nonsingular proper lattices on its diagonal. At each
   face, the least-squares fit can match the mean response at every
   distinct node, because the proper block is square and invertible.
   Repetition changes the variance of these independent means to
   :math:`\Sigma/r_j`. The final control error is :math:`A^{-1}` applied
   to their errors. Integrating gives the displayed formula.

For these fixed node locations, :prf:ref:`thm-finite-design-integer-allocation`
also minimizes the exact conditional risk, with minimum one per node and
coefficient :math:`(A^{-\top}G_\mu A^{-1})_{jj}`. This allocates the repeats
over nodes. To illustrate the formula, take the degree-three simplex on
five vertices. Use one observation at every vertex and both nodes of
each edge, and observe nine triangle barycenters four times and the
remaining one three times. The budget is 64 and the uniform-evaluation
risk coefficient is :math:`2557/8400`, verified by rational inversion
of its 35-node evaluation matrix.

Cardinal weights on a simplex lattice
-------------------------------------

For the full degree-:math:`D` barycentric lattice of a simplex, nodes
are indexed by nonnegative integer tuples :math:`\alpha` of sum
:math:`D`, and the node is :math:`\alpha/D`. This full lattice is
the union of the interior lattices of the active faces. Write
:math:`(M)_j=M(M+1)\cdots(M+j-1)`, with :math:`(M)_0=1`.

.. prf:proposition:: Lattice replication weights from Dirichlet moments
   :label: prop-finite-design-cardinal-weights

   On a simplex with :math:`M` vertices and uniform evaluation, the
   replication weight of node :math:`\alpha/D` in
   :prf:ref:`cor-finite-design-lattice-replication` is
   :math:`\gamma_\alpha=\int L_\alpha(t)^2\,dU(t)`, where

   .. math::

      L_\alpha(t)=\prod_i\binom{Dt_i}{\alpha_i}.

   For :math:`u_{a,j}` the coefficient of :math:`z^j` in the finite
   polynomial :math:`\binom{Dz}{a}^2`, this gives

   .. math::

      \gamma_\alpha
      =\sum_{0\leq j_i\leq 2\alpha_i}
          \frac{\prod_i u_{\alpha_i,j_i}\,j_i!}{(M)_{\sum_i j_i}}.

   On a single product of simplices under product uniform evaluation,
   each replication weight is the product of the factor weights.

.. prf:proof::

   At another node :math:`\beta/D`, the product defining
   :math:`L_\alpha` vanishes unless :math:`\beta_i\geq\alpha_i` for all
   :math:`i`. The equal sums force equality, where the value is one.
   The product has degree at most :math:`D` and hence gives the
   cardinal interpolation polynomial. The diagonal weight in
   :prf:ref:`cor-finite-design-lattice-replication` is its squared
   norm. Expanding the square and using the Dirichlet moments gives
   the finite sum. Products of the cardinal polynomials are cardinal
   on the product grid, and integration under the product measure
   factors their squared norms.

For degree three there are three possible support patterns. For each
pattern present, the numerators of :math:`\gamma_\alpha` over the
common denominator :math:`(M)_6` are

.. math::

   \begin{array}{c|l}
      \text{pattern}&(M)_6\gamma_\alpha\\ \hline
      (3) & 2M^4-26M^3+196M^2-772M+1320\\
      (2,1) & 81(M^2-9M+38)\\
      (1,1,1) & 5832 .
   \end{array}

The vertex, edge and triangle polynomials before squaring are
:math:`t-\tfrac92t^2+\tfrac92t^3`,
:math:`\tfrac92tu(3t-1)`, and :math:`27tuv`, respectively.
Applying the moment formula to the squares gives the table.

For :math:`M=5`, the three weights are :math:`1/420,27/2800,27/700`,
with multiplicities :math:`5,20,10`. At budget 64, start with one
observation at each of the 35 nodes. The first and second increases
at a triangle node both exceed the first increase at an edge node.
The first increase at an edge node exceeds the third increase at a
triangle node and the first increase at a vertex. Thus, of the 29
extra rows, twenty bring each triangle node to three observations,
and nine give a second observation to nine edge nodes. The exact
optimal risk coefficient on this fixed lattice is
:math:`4871/16800`, compared with :math:`2557/8400` for the face-based
allocation above.


Integer weights and symmetry
----------------------------

.. prf:corollary:: Common integer scale for lattice replication
   :label: cor-finite-design-integer-cardinal-weights

   Fix the vertex count :math:`M` and degree :math:`D` of a simplex under
   uniform evaluation. Define the integer polynomial
   :math:`P_a(z)=\prod_{\ell=0}^{a-1}(Dz-\ell)^2`, with :math:`P_0=1`, and
   write :math:`v_{a,j}=[z^j]P_a(z)`. For each lattice node
   :math:`\alpha/D`, the weight
   :math:`W_\alpha=(D!)^2(M)_{2D}\gamma_\alpha` is the positive integer

   .. math::

      W_\alpha=\binom{D}{\alpha}^{\!2}
      \sum_{\boldsymbol j}
         (M+|\boldsymbol j|)_{2D-|\boldsymbol j|}
         \prod_i v_{\alpha_i,j_i}\, j_i!.

   Here each :math:`j_i` ranges from 0 to :math:`2\alpha_i`. The
   weight depends only on the unordered list of positive entries of
   :math:`\alpha`. On a product of simplices under product uniform
   evaluation, multiply the weights and the scales of the factors.
   These integer weights give the same optimal repeat allocations as
   the integrated squared cardinal polynomials.

.. prf:proof::

   In :prf:ref:`prop-finite-design-cardinal-weights`,
   :math:`u_{a,j}=v_{a,j}/(a!)^2`. Multiplication by the common scale
   replaces the factor factorials by the squared multinomial
   coefficient. It also replaces each Dirichlet denominator by
   :math:`(M+|\boldsymbol j|)_{2D-|\boldsymbol j|}`, since
   :math:`|\boldsymbol j|\leq 2D`. Thus the sum is integral.
   The cardinal polynomial is nonzero and its squared integral
   under uniform evaluation is positive. Symmetry and the product
   formula give the dependence on the pattern and the factor scaling.
   The scale is common to every node and positive, so all comparisons
   of marginal reductions are preserved.

To evaluate the sum for a pattern, convolve the polynomials with
coefficients :math:`v_{a,j}\,j!` for the nonzero parts :math:`a`.
The coefficient of
:math:`z^q` collects the summands with total :math:`q`, and the final
contraction uses :math:`(M+q)_{2D-q}`. Thus one evaluation per
partition of :math:`D` into at most :math:`M` parts suffices for
the factor's node weights.

For instance, the tenfold product of degree-one segments has
:math:`2^{10}` nodes, each with replication weight :math:`3^{-10}`.
With 1031 rows the optimal design doubles seven nodes and assigns one
row to each remaining node. Its normalized conditional risk is
:math:`2041/118098`.

Lattice risk on regular glued spaces
------------------------------------

.. prf:theorem:: Cardinal weights by chart incidence
   :label: thm-finite-design-regular-lattice-risk

   Let an assembled space have ordinary simplex-product face inclusions
   with compatible degrees, and no identified pair of local control
   positions within a chart. Use the full barycentric lattice on each
   chart, with shared face nodes identified by the inclusions. Sample
   each global node :math:`j` on the relative interior of its owning
   face with :math:`r_j\geq1` repeated observations. Assume the
   reference polynomial belongs to the assembled space. Use independent
   centered noise with common positive total variance and a mixture
   of normalized uniform chart measures with masses :math:`w_s`.
   The normalized conditional risk of the inductive fit is

   .. math::
      R=\sum_j \frac{1}{r_j}\left(\sum_{s\ni j}w_s\gamma_{s,j}\right),

   where :math:`\gamma_{s,j}` is the integrated square of the local
   lattice cardinal function for node :math:`j` in chart :math:`s`.

.. prf:proof::

   The barycentric lattice is preserved by face inclusions, which
   insert zero coordinates and singleton factors. Compatible
   degrees give the same restricted nodes on each shared face.
   In a chart use its cardinal interpolant for the global node
   values. The two restrictions meeting at a shared face have the
   same degree and agree at every node of its unisolvent lattice.
   They therefore agree on the whole face, so the local interpolants
   define an assembled polynomial. The fixed lattice fit with repeats
   is this interpolant with the node means, by the same proper-control
   argument as for a single chart.

   On chart :math:`s` the global cardinal function for :math:`j`
   restricts to its local cardinal function if the chart contains
   the node and to zero otherwise. There is at most one occurrence
   in each chart by the no-identification hypothesis. The independent
   node means have variances proportional to :math:`1/r_j`.
   Integrating their contributions over each chart and summing with
   masses :math:`w_s` gives the formula.

The local weights can use the common integer scales from
:prf:ref:`cor-finite-design-integer-cardinal-weights`. When several
charts contribute to a node, divide by each chart's scale before
adding its weighted energy. For two quadratic intervals meeting
at a vertex with evaluation masses :math:`1/4,3/4`, the weights in
the order left end, common vertex, right end, left midpoint,
right midpoint are
:math:`(1/30,2/15,1/10,2/15,2/5)`. With seven observations the
optimal fixed-lattice risk is :math:`8/15`.

Cardinal weights when chart nodes coincide
------------------------------------------

.. prf:theorem:: Cardinal energies from identified chart nodes
   :label: thm-finite-design-identified-cardinal-weights

   Suppose the charts are glued by ordinary simplex-product face
   inclusions with compatible degrees, and allow distinct
   boundary nodes within a chart to represent the same global
   node. Every point of a chart lattice corresponds to a global
   lattice node under these inclusions, and the distinct global
   nodes are sampled on their owning faces as in
   :prf:ref:`cor-finite-design-lattice-replication`.

   For each chart :math:`s`, let :math:`F_s(j)` be the set of
   local lattice indices whose global node is :math:`j`, and let
   :math:`\ell_{s,\alpha}` be the ordinary local cardinal
   polynomial. With normalized uniform chart measures
   :math:`\mu_s` and chart masses :math:`w_s`, the energy
   of node :math:`j` is

   .. math::

      e_j=\sum_s w_s
         \sum_{\alpha,\beta\in F_s(j)}
         \int\ell_{s,\alpha}\ell_{s,\beta}\,d\mu_s.

.. prf:proof::

   Assign one value to each global node. On each chart use the
   local cardinal interpolant with every local node set to the
   value of its global node. Two restrictions that are glued
   therefore agree on their shared lattice. Ordinary face maps
   preserve that lattice, and its unisolvence gives agreement
   on the whole face. This argument also applies when the two
   restrictions belong to the same chart. The local interpolants
   then form the assembled lattice interpolant. Its cardinal
   function for node :math:`j` on chart :math:`s` is the sum
   of the local cardinals over :math:`F_s(j)`. Squaring and
   integrating this sum gives the formula.

Each double-sum term factors over the simplex factors of a
chart. For a simplex use the product of the falling-factorial
polynomials in :prf:ref:`prop-finite-design-cardinal-weights`
and the uniform simplex monomial moments. The same common
integer scale as for squared cardinals also clears denominators
for these cross moments.

For the two ends of a degree-:math:`D` interval, the cross
moment is nonzero with sign :math:`(-1)^{D-1}`. In coordinates
:math:`t,1-t`, the pointwise product of their cardinal
polynomials is

.. math::

   \frac{(-1)^{D-1}D^2 t(1-t)}{(D!)^2}
   \prod_{k=1}^{D-1}(Dt-k)^2.

A loop contributes both separate endpoint energies and twice
this cross moment to its one vertex weight. At degree two,
each individual endpoint energy is :math:`2/15` and the
cross moment is :math:`-1/30`, giving the vertex energy
:math:`1/5` found by rational assembly. At degree three,
each individual endpoint energy is :math:`8/105`, and the
cross moment is :math:`19/1680`, giving a vertex energy
of :math:`7/40`.

Lattice risk with identified controls
---------------------------------------------

.. prf:corollary:: Rational conditional risk on an assembled lattice
   :label: cor-finite-design-rational-assembled-lattice

   Under the hypotheses of
   :prf:ref:`cor-finite-design-lattice-replication`, suppose the
   evaluation law is a mixture of normalized uniform chart
   measures with nonnegative rational masses. The node energies
   :math:`(A^{-\top}G_\mu A^{-1})_{jj}` are nonnegative rational
   numbers. The least budget meeting a positive rational target
   for the conditional risk normalized by :math:`\operatorname{tr}(\Sigma)`
   can therefore be found using exact rational comparisons.

.. prf:proof::

   Each lattice coordinate is an integer divided by its factor
   degree. Evaluating the local Bernstein basis at such coordinates
   gives rational entries. Global basis columns add all local
   Bernstein columns representing the same control, so assembling
   the node matrix preserves rationality. Its nonsingular proper
   blocks give a rational inverse.

   For two degree-:math:`D` Bernstein functions with indices
   :math:`\alpha,\beta` on a :math:`k`-simplex, the uniform Gram
   entry is

   .. math::

      \frac{\prod_i\binom{\alpha_i+\beta_i}{\alpha_i}}
           {\binom{2D}{D}\binom{2D+k}{k}}.

   Multiply these factors for a product chart and sum over all
   pairs of local positions sharing the given global columns.
   Then sum over the rational chart masses. This yields the
   rational matrix :math:`G_\mu`. Thus the displayed energies
   are rational, and nonnegativity follows from their integral of
   squared cardinal functions. Apply
   :prf:ref:`prop-finite-design-target-risk-budget` to the energies
   with unit floors.

On a quadratic interval with its endpoints identified, let
:math:`v,m` denote the vertex and midpoint means. The interpolant
is :math:`(1-2t)^2v+4t(1-t)m`. Its uniform cardinal energies are
:math:`1/5,8/15`. The least budget meeting a normalized target
of :math:`5/18` is five, with two vertex observations and three
midpoint observations. With four observations the smallest
normalized risk is :math:`11/30`. At degree one the same
identification gives a constant curve with normalized risk
:math:`1/N` exactly.

The reference routine
``tools.risk_research.rational_lattice.squared_cardinal_energies``
computes the energies from rational assembled evaluation and Gram
matrices. It combines repeated control positions through the
assembled matrices, so cross terms between such positions enter
the risk.

Local shape risk from point clouds
----------------------------------

Fix the face memberships and strictly interior reference coordinates
:math:`u_{si}`. The observed vectors are
:math:`F_s(u_{si})+\tau\varepsilon_{si}`, with bounded, mutually independent
errors of mean zero and covariance :math:`I_L`. Write
:math:`J_{si}=D F_s(u_{si})` in local affine coordinates. Let
:math:`Q_{si}` have orthonormal columns spanning the orthogonal complement
of the range of :math:`J_{si}`. At a vertex the tangent space is the zero
space. Vectorize controls with output coordinates adjacent within each
control. The projected proper and boundary designs
:math:`\mathcal A_s,\mathcal B_s` have row blocks
:math:`Q_{si}^{\top}(b_{si,T}^{\top}\otimes I_L)` and
:math:`Q_{si}^{\top}(b_{si,B}^{\top}\otimes I_L)`, where :math:`b`
denotes the corresponding basis values.

.. prf:theorem:: Local small-noise risk of inductive point-cloud fits
   :label: thm-finite-design-point-cloud-risk

   Suppose the reference map is immersive at all reference and evaluation
   points. Assume each :math:`\mathcal A_s` has full column rank. Follow
   the local least-squares solution branch through the reference fit
   on each face, holding already estimated boundary controls fixed during
   that face's optimization. Define :math:`\mathcal P=(I+\mathcal C)^{-1}`,
   where :math:`\mathcal C[T_s,B_s]=\mathcal A_s^+\mathcal B_s` in control
   blocks and all other entries are zero. Let :math:`\mathcal E_s` select the
   proper-control columns of :math:`\mathcal P`. For :math:`m` fixed,
   strictly interior evaluation points on the full domain, let
   :math:`V` stack their normal-projected basis blocks. The expected mean
   squared distance of the reference images to the nearby fitted branches
   is

   .. math::
      :label: finite-design-point-cloud-risk

      \frac{\tau^2}{m}\sum_s
         \operatorname{tr}\!\left[
          (\mathcal A_s^\top\mathcal A_s)^{-1}
          \mathcal E_s^\top V^\top V\mathcal E_s\right]
      +o(\tau^2).

.. prf:proof::

   The joint residual Jacobian on a face maps a proper-control increment
   and the coordinate increments to their sum in the observation rows.
   Projecting row by row into the normal spaces eliminates the coordinate
   increments and leaves :math:`\mathcal A_s`. Its full column rank, followed
   by the full column rank of each :math:`J_{si}`, shows that the joint
   residual Jacobian is injective. At the correctly specified reference
   fit, the residual is zero. The least-squares Hessian in the fitted
   variables is therefore positive definite, giving a smooth local
   minimizer branch by the implicit function theorem. Induction composes
   these branches with the smooth fitted boundary controls.

   The first derivative of each stage solves the linear least-squares
   problem from the residual Jacobian. If
   :math:`z_s=(Q_{si}^{\top}\varepsilon_{si})_i`, eliminating the local
   coordinates gives
   :math:`\delta c_s=\mathcal A_s^+z_s-
   \mathcal A_s^+\mathcal B_s\delta c_{\partial s}`. Thus the full
   control derivative is :math:`\sum_s\mathcal E_s\mathcal A_s^+z_s`.
   The :math:`z_s` have identity covariance and are independent across
   faces. At an evaluation point, differentiating the local nearest-point
   equation removes the tangential displacement, so its squared first
   derivative is the squared norm of the corresponding block of
   :math:`V\delta c`. The immersion assumption gives a positive definite
   Hessian for this nearest-point equation at the reference image.
   Bounded errors and the finite collection of smooth branches make
   the Taylor remainder uniform as :math:`\tau\to0`. Taking expectations
   gives :eq:`finite-design-point-cloud-risk`.

In the linearized all-at-once problem, write :math:`\mathcal A` for the
normal design and :math:`V` for the evaluation design. The evaluated
displacement is identified by the linearized observations precisely when
:math:`\ker\mathcal A\subseteq\ker V`. Its variance coefficient is then
:math:`\lVert V\mathcal A^+\rVert_F^2/m`, including the case of directions
of reparameterization that vanish under both designs. This statement
concerns the linearized problem; identifying a nonlinear local branch in
such a case requires a regular quotient or additional constraints.

The tangent spaces lie in the affine directions of the reference controls.
If a subspace of dimension :math:`r` contains those directions, then the
projected system splits into that subspace and :math:`L-r` copies of the
same scalar variance calculation in its orthogonal complement. Those
output directions use the ordinary, unprojected scalar designs. The
formulas above concern fixed assignments and independent observations.
Shared observations across faces and data-dependent membership introduce
additional covariance and selection terms.

.. prf:theorem:: Generic proper-control identifiability for a curve
   :label: thm-finite-design-curve-point-cloud-rank

   Fix a degree :math:`D\geq2` Bézier curve with its two endpoint
   controls held fixed in the local fit. Put :math:`p=D-1`. Assume
   that its affine control span has dimension :math:`r` and that it
   is immersive at :math:`n` distinct interior reference coordinates.
   For full column rank of the projected proper-control design
   :math:`\mathcal A` it is necessary that

   .. math::
      :label: finite-design-curve-point-cloud-rank

      n(r-1)\geq rp.

   For any fixed affine :math:`r`-plane with :math:`2\leq r\leq D`
   and any fixed distinct interior coordinates, the inequality
   is sufficient for generic curves in that plane. Here generic
   means outside a proper algebraic subset of the coefficient space
   in the plane. If :math:`r=1`, the projected design never has full
   column rank. These conclusions apply in any ambient dimension
   containing the plane.

.. prf:proof::

   The derivative lies in the direction space of the affine plane.
   The normal rows within the plane therefore number :math:`n(r-1)`
   for :math:`rp` proper-control components. Control displacements
   orthogonal to the plane use the ordinary scalar design and cannot
   resolve a deficit within the plane. This gives necessity.

   Within the plane, divide a proper-control displacement by
   :math:`t(1-t)` to write it as a vector polynomial :math:`h`
   with component degrees at most :math:`p-1`. Its normal projection
   is zero at all observations exactly when :math:`h(t_i)` is
   collinear with the reference derivative at each :math:`t_i`.

   When the inequality holds, put :math:`b=n-p`.
   Since :math:`(r-1)b\geq p` and :math:`r-1\leq p`, choose
   :math:`0=a_0<a_1<\cdots<a_{r-1}=p` with consecutive
   differences at most :math:`b`. Use the curve whose derivative
   in coordinates of the plane is :math:`(1,t^{a_1},\ldots,t^{a_{r-1}})`.
   It is immersive and has degree :math:`D` and affine span
   dimension :math:`r`. Collinearity gives
   :math:`h_j(t_i)=t_i^{a_j}h_0(t_i)`. For :math:`j=1` the
   difference polynomial has degree at most
   :math:`p-1+b=n-1`, hence it vanishes identically.
   This implies :math:`\deg h_0\leq p-1-a_1` unless :math:`h_0=0`.
   At each subsequent step the previous degree bound and
   :math:`a_j-a_{j-1}\leq b` again give degree at most
   :math:`n-1` for the difference. The last step forces
   :math:`h_0=0` since :math:`a_{r-1}=p`. Therefore all
   :math:`h_j` vanish. Exterior displacements also vanish since
   each scalar component has :math:`n\geq p` distinct zeros.

   For general coefficients, the joint Jacobian from proper-control
   increments and coordinate increments to the observation residuals
   has entries polynomial in the curve coefficients at the fixed
   coordinates. By the argument of
   :prf:ref:`thm-finite-design-point-cloud-risk`, full column rank
   of this joint Jacobian gives immersion and full projected proper
   rank. Conversely, these two properties imply full joint rank.
   The constructed curve has full joint rank, so at least one
   maximal minor is a nonzero polynomial. Failure is contained in
   its zero set, which proves the generic statement.

For example, cubic curves in an affine plane need four distinct interior
rows for generically identifiable proper controls. With affine span
dimension three, they need three. In the planar case, the exact rank
condition holds for every choice of at least :math:`2p` distinct
interior coordinates if the two derivative components are coprime
polynomials and at least one has degree :math:`p`. Indeed the degree
of the cross product of the derivative and :math:`h` is at most
:math:`2p-1`, so vanishing at the observations implies the polynomial
identity. Coprimality then makes :math:`h` a polynomial multiple
of the derivative, and its lower degree forces zero.


.. prf:theorem:: Anisotropic small-noise risk of inductive point-cloud fits
   :label: thm-finite-design-anisotropic-point-cloud-risk

   Keep the reference, design-rank and local-branch assumptions of
   :prf:ref:`thm-finite-design-point-cloud-risk`. Suppose the bounded errors
   are independent with mean zero and observation-specific covariance
   :math:`H_{si}H_{si}^{\top}`, where :math:`H_{si}` has :math:`L` rows and
   may be rectangular or rank deficient. For the same Euclidean
   least-squares fits the coefficient of :math:`\tau^2` is

   .. math::

      \frac{1}{m}\sum_s
         \left\| V\mathcal E_s\mathcal A_s^+
            \operatorname{diag}_i(Q_{si}^{\top}H_{si})\right\|_F^2.

   For a common factor :math:`H`, take an orthonormal basis matrix
   :math:`U` of a subspace containing the centered control values. The
   contribution from this subspace uses the reduced reference and factor
   :math:`U^\top H`. The complementary contribution equals the scalar
   known-coordinate skeleton risk coefficient for the same observations
   and evaluation points, multiplied by
   :math:`\|H-U(U^\top H)\|_F^2`.

.. prf:proof::

   The differentiability and uniform remainder argument carries over
   because it uses bounded errors and the same least-squares Hessians.
   In the derivative of the control estimates, the covariance of
   :math:`z_s` is block diagonal with blocks
   :math:`Q_{si}^{\top}H_{si}H_{si}^{\top}Q_{si}`. The trace of the
   evaluation covariance is therefore the sum of the displayed squared
   Frobenius norms.

   Every tangent direction lies in the range of :math:`U`, and the
   observation and evaluation normal projections preserve both this range
   and its orthogonal complement. In an orthonormal output basis
   respecting the two subspaces, the complement uses a copy of the same
   unprojected scalar response operator on each output coordinate. The
   squared norm of each evaluated normal error is the sum of the
   squared norms of its two orthogonal components, even if those
   components have nonzero cross covariance. The scalar response applied
   to independent observation errors with a common complement covariance
   contributes the squared Frobenius norm of that response times the
   trace of the complement covariance, divided by :math:`m`.

For example, take the planar quadratic with controls
:math:`(-1,0),(0,3),(1,0)`, one observation at each endpoint, and two
edge observations at :math:`1/4,3/4`. Evaluate at the midpoint. The
edge innovations contribute :math:`26/9` and the two endpoint
innovations together contribute :math:`5/9`, giving coefficient
:math:`31/9`. In the exact check, each coordinate of each observation
is perturbed in the linearized system, and the eight squared responses
are summed. The rational verification also checks the quadratic
midpoint allocation and several shifted lattices.

Embed the same curve in :math:`\mathbb R^3` at third coordinate zero and
take :math:`H=(1,2,3)^\top`. At the midpoint the in-plane contribution
is :math:`113/18`. The scalar response weights from the two endpoints
and two interior observations are
:math:`(-1/6,-1/6,2/3,2/3)`. The complement adds :math:`9\cdot17/18`,
giving coefficient :math:`133/9`.

.. prf:theorem:: Shared observation noise in a fixed point-cloud skeleton
   :label: thm-finite-design-point-cloud-shared-noise

   Keep the fixed face assignments, reference coordinates, and regular
   local fits of :prf:ref:`thm-finite-design-point-cloud-risk`. Assign
   each observation occurrence :math:`(s,i)` a fixed group
   :math:`g(s,i)`. Let its error be :math:`H\xi_{g(s,i)}` for a common
   real factor :math:`H`. The group variables :math:`\xi_g` are
   independent, bounded, mean zero, and have identity covariance.
   For group :math:`g` let :math:`B_{sg}` be the matrix with row
   blocks :math:`Q_{si}^{\top} H\,\mathbf 1_{\{g(s,i)=g\}}`.
   The coefficient of :math:`\tau^2` in the mean squared normal
   displacement is

   .. math::
      :label: finite-design-shared-point-cloud-risk

      \frac{1}{m}\sum_g\left\|
        V\sum_s\mathcal E_s\mathcal A_s^+ B_{sg}
      \right\|_F^2.

.. prf:proof::

   The local derivative is deterministic in the vector of errors.
   Its derivation and uniform remainder in
   :prf:ref:`thm-finite-design-point-cloud-risk` hold with bounded
   dependent errors. Since
   :math:`z_s=\sum_g B_{sg}\xi_g`, collect the evaluation derivative
   by independent group. The derivative for each group uses the
   sum of its response matrices, whose squared Frobenius norm is
   its contribution by identity covariance. Independence eliminates
   the cross terms between distinct groups.

If the same measured row occurs on multiple faces, the common-error
model for its occurrences applies when their noiseless reference
values agree and the fixed assignments meet the theorem's regularity
conditions. The formula also covers distinct rows sharing a common
measurement error. When a group is shared by every observation,
its error translates the whole local fit. The coefficient is then the
average squared norm of the covariance factor projected into the
evaluation normal spaces. In the rank-one quadratic example above
this gives :math:`13`. Sharing only the left endpoint's error with
the first interior observation gives :math:`116/9`.

The corresponding library changes are
`conditional risk <https://github.com/opthub-org/pytorch-bsf/pull/747>`__,
`all-at-once point-cloud risk <https://github.com/opthub-org/pytorch-bsf/pull/748>`__,
`inductive point-cloud risk <https://github.com/opthub-org/pytorch-bsf/pull/751>`__,
and `integer budgets <https://github.com/opthub-org/pytorch-bsf/pull/752>`__.
