Certifying a realized design with added readings
================================================

A random design can have excessive conditional risk after all
sites are known. If additional readings may be placed at chosen
coordinates, a fixed full-rank reference design can supply only
the directions that need reinforcement. The decision uses
the sites, so independent mean-zero observation errors retain
their conditional moments under this rule.

.. prf:theorem:: Coordinate-only augmentation with a spectral guarantee
   :label: thm-certified-random-design-repair

   Let :math:`A=Z^\top Z` be a realized proper information
   matrix with :math:`p` columns, and let :math:`F` be an
   invertible reference design with :math:`p` rows. Put

   .. math::
      a=\frac{\lambda_{\min}(F^\top F)}
              {1+\lfloor p^2/4\rfloor},
      \qquad b=1+\frac{\|F\|_{\mathrm{op}}^2}{a}.

   For every :math:`\tau>0`, let :math:`k` count the
   eigenvalues of :math:`A` strictly below :math:`\tau`.
   There are :math:`k` rows of :math:`F` forming a matrix
   :math:`B` such that

   .. math::
      A+B^\top B\succeq \left(\frac1a+\frac b\tau\right)^{-1}I.

   The rows can be chosen by maximizing the absolute determinant
   after restricting to the :math:`k` low-eigenvalue directions.

.. prf:proof::

   If :math:`k=0`, the conclusion follows from
   :math:`A\succeq\tau I` and :math:`b\ge1`.
   Otherwise write the coordinates as :math:`u,v` in the
   low and high eigenspaces. Restrict :math:`F` to the
   low eigenspace, using an orthonormal basis. The restricted
   matrix has smallest singular value at least
   :math:`\lambda_{\min}(F^\top F)^{1/2}`.
   Choose :math:`k` rows with maximal absolute determinant
   in that matrix. Expressing each remaining restricted
   row in this basis uses coefficients of magnitude at most
   one, by determinant replacement. The coefficient matrix
   contains an identity block for the selected rows. Its
   squared operator norm is at most :math:`1+k(p-k)`,
   by the Frobenius norm of the remaining block. Hence the
   selected restriction :math:`B_E` has smallest squared
   singular value at least :math:`a`.

   Write :math:`B_H` for the restriction of the chosen rows
   to the high eigenspace. Its operator norm is at most
   :math:`\|F\|_{\mathrm{op}}`, and for :math:`w=(u,v)`
   one has

   .. math::
      w^\top(A+B^\top B)w\ \ge\
      \|B_Eu+B_Hv\|^2+\tau\|v\|^2.

   By the triangle and Cauchy--Schwarz inequalities,

   .. math::
      a\|u\|^2
      &\le \big(\|B_Eu+B_Hv\|+\|F\|_{\mathrm{op}}\|v\|\big)^2\\
      &\le \left(1+\|F\|_{\mathrm{op}}^2/\tau\right)
           \left(\|B_Eu+B_Hv\|^2+\tau\|v\|^2\right).

   Adding the bound on :math:`\|v\|^2` proves the claim.

If exactly :math:`k` eigenvalues of :math:`A` are below
a target :math:`\gamma` and all remaining eigenvalues are
at least :math:`\tau\ge\gamma`, a rank argument requires
at least :math:`k` additional rows to guarantee
:math:`A+B^\top B\succeq\gamma I`.
With fewer rows their nullspace intersects the span of the
:math:`k` eigenvectors. If the displayed guarantee reaches
:math:`\gamma`, the determinant-based choice is therefore
minimal in row count for that design and target.

A lower bound on the number of supplemental readings
-----------------------------------------------------

Whiten the coordinates by the evaluation Gram, so that risk
is :math:`\operatorname{tr}(A^{-1})` in these coordinates.
If the squared whitened norm of every allowed new row is
at most :math:`M^2`, then :math:`k` rows add an information
matrix of rank at most :math:`k` and trace at most :math:`kM^2`.
Dropping the constraints on the directions of admissible rows
gives a closed-form lower bound on the achievable risk.

.. prf:proposition:: Best risk for a trace- and rank-constrained update
   :label: prop-certified-random-design-update-lower-bound

   Let :math:`0\le\lambda_1\le\cdots\le\lambda_p` be the
   eigenvalues of :math:`A\succeq0`. To minimize
   :math:`\operatorname{tr}((A+C)^{-1})` under
   :math:`C\succeq0`, :math:`\operatorname{rank}C\le k`
   and :math:`\operatorname{tr}C\le B` with
   :math:`1\le k\le p` and :math:`B>0`, increase the
   lowest :math:`k` eigenvalues to :math:`\max(\lambda_i,h)`,
   leaving the others alone, where

   .. math::
      \sum_{i=1}^k (h-\lambda_i)_+=B.

   The minimum is the sum of reciprocals of the resulting
   eigenvalues, with infinite value if a zero remains.

.. prf:proof::

   First suppose :math:`A` is positive definite. For fixed
   eigenvalues of :math:`C`, minimize over orthogonal
   conjugations of :math:`C`. At an optimum, differentiating
   along every skew-symmetric generator shows that
   :math:`C` commutes with :math:`(A+C)^{-2}`.
   Indeed, the derivative along :math:`H^\top=-H` is
   :math:`-\operatorname{tr}((A+C)^{-2}[H,C])`,
   which vanishes for every skew matrix :math:`H`.
   Since inverse squaring is one-to-one on the positive
   spectrum, :math:`C` commutes with :math:`A+C` and hence
   with :math:`A`. The two matrices are simultaneously
   diagonalizable. The sum of reciprocals is minimized
   by putting the larger increments at the smaller
   eigenvalues. To see this, for :math:`c<d` the
   function :math:`(x+c)^{-1}-(x+d)^{-1}` decreases
   in :math:`x`, so exchanging two increments in the
   opposite order can only decrease the objective.

   Thus it suffices to spend the trace budget on the
   first :math:`k` eigenvalues. The decreasing objective
   uses the full budget. Its derivatives on the active
   coordinates agree at the optimum, giving a common
   final level :math:`h`. An eigenvalue already at or
   above that level receives no increment. If :math:`A`
   is singular, apply the result after adding
   :math:`\varepsilon I`. The same update remains optimal
   since the initial and final levels all shift by
   :math:`\varepsilon`. Let :math:`\varepsilon\downarrow0`.

If this bound exceeds the risk ceiling with :math:`B=kM^2`,
then :math:`k` supplemental readings cannot suffice. For a finite
reference set the maximum row norm is known, so the lower bound
can skip cardinalities before enumeration.

Expected number of supplemental readings
----------------------------------------

Let :math:`G` be the fixed positive definite evaluation Gram and
:math:`R=\operatorname{tr}(GA^{-1})` be conditional risk per
unit noise variance. Use the exact-boundary quintic model of
:prf:ref:`thm-fifth-degree-uniform-exact-all-counts` with
:math:`n\ge6` uniform random interior readings. For a target
risk ceiling :math:`L`, measure the cost of augmentation by its
number of supplemental readings. The smallest possible expected
cost among policies choosing supplemental coordinates from the
realized design and guaranteeing least-squares risk at most
:math:`L` has logarithmic rate

.. math::
   \lim_{L\to\infty}
      \frac{\log \inf_{\pi}\mathbb E[K_\pi(L)]}{\log L}=-s_n .

Indeed, the lower configurations used to prove the quintic cutoffs
give :math:`\Pr(R>L)\ge c L^{-s_n}` for large :math:`L`.
Every policy guaranteeing the ceiling must add at least one
reading on this event. For the upper bound, when
:math:`L>\operatorname{tr}(G)/a`, set

.. math::
   \tau=\frac{b\,\operatorname{tr}G}{L-\operatorname{tr}(G)/a}.

The augmentation theorem then guarantees risk at most :math:`L`.
It adds at most :math:`p` readings and adds none on
:math:`\{\lambda_{\min}(A)\ge\tau\}`.
For every :math:`0<s<s_n`,
positive definiteness of :math:`G` and the finite :math:`s`-th
risk moment give

.. math::
   \mathbb E[K]\le p\,\Pr\{\lambda_{\min}(A)<\tau\}
   \le p\,\mathbb E[R^s]
          \left(\frac{\tau}{\lambda_{\min}(G)}\right)^s
   = O(L^{-s}).

The two inequalities give the stated logarithmic rate.
The policy can skip augmentation whenever the realized risk
already meets the ceiling, since no new observations are needed
on such a design.
For a small reference design, one can also try subsets of
increasing cardinality and check the exact conditional risk
after each candidate augmentation. The determinant-based
certificate provides a stopping bound of :math:`k`; choosing
the first feasible cardinality minimizes the number added
among subsets of the reference design. The expected cost
has the same logarithmic rate, since this modification can
only reduce the upper bound.

The seeded replay uses a six-site quintic reference design and
checks the risk guarantee on uniform eight-site draws and a
deliberately ill-conditioned side-strip design.

.. code-block:: console

   python -m tools.risk_research.certified_random_design_repair_demo
