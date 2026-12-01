Exponential risk rates at proportional degree and vertex count
==============================================================

Use the normalized, optimally allocated risks of
:doc:`skeleton_risk_joint_comparison`. Let
:math:`f(x)=x\log x` for :math:`x>0`, with :math:`f(0)=0`, and write

.. math::

   E(x,y)=f(x)-f(y)-f(x-y),\qquad 0\leq y\leq x.

For the kernel :math:`g(z)=1-\sum_{n\geq1}z^n/(n(n+1))`, put
:math:`\Psi(r)=2g(-r)-g(r^2)` for :math:`0<r<1`. Define

.. math::

   I(B,j)=\inf_{0<r<1}\{B\log\Psi(r)-2j\log r\},\qquad B,j\geq0.

In particular :math:`I(0,j)=I(B,0)=0`.

.. prf:theorem:: Variational rate for proportional growth
   :label: thm-risk-proportional-growth

   If :math:`D\to\infty` and :math:`M/D\to A\in(0,\infty)`, then

   .. math::
      :label: risk-proportional-growth-rate

      \frac{1}{D}\log\frac{R_{\rm ind}(M,D)}{R_{\rm all}(M,D)}
      \longrightarrow
      \max_{\substack{0\leq u\leq\min(A,1)\\0\leq j\leq l\leq1-u}}
      \left\{
      \begin{aligned}
       &2E(A,u)+f(A)-f(u)+f(2+u)-f(2+A)\\
       &+E(1-l,u)+E(l,j)+E(2+u-l,j)-E(2+u,l)\\
       &+I(A-u,j)-E(A+1,1)
      \end{aligned}\right\}.

   Here :math:`u` is the limiting face size divided by degree,
   and :math:`l,j` are the corresponding scaled angular deficit
   and diagonal index. In particular, at :math:`A=1` the
   rate is positive, so inductive fitting loses exponentially
   in degree along every sequence with :math:`M/D\to1`. For
   every fixed :math:`A\geq64` the rate is negative, so
   inductive fitting wins exponentially along the corresponding
   proportional sequence.

   Let :math:`\mathcal R(A)` denote the maximum on the right.
   It is continuous and strictly decreasing for :math:`A\geq11`,
   and has a unique zero :math:`A_*\in(11,64)` there.
   Let :math:`M_{\rm loss}(D)` be the largest vertex count
   :math:`M\geq2` at which :math:`R_{\rm ind}>R_{\rm all}`, or zero
   if there is no loss. Then :math:`M_{\rm loss}(D)/D\to A_*`.

.. prf:proof::

   **A radial generating function.** Use the diagonals
   :math:`\delta_q(j)` of :prf:ref:`thm-risk-nonvertex-positive-diagonals`,
   including :math:`\delta_0(j)=1`. For fixed :math:`0<r<1`,
   absolute convergence allows extraction of the diagonal by
   integrating over the circle:

   .. math::

      Z_q(r):=\sum_{j\geq0}\delta_q(j)\,r^{2j}
      =\frac1{2\pi}\int_{-\pi}^{\pi}
        \frac{(2\operatorname{Re}g(re^{it})-g(r^2))^q}
             {|1-re^{it}|^2}\,dt.

   The base is positive, since it equals
   :math:`\sum_{n\geq1}|1-r^n e^{int}|^2/(n(n+1))`.
   To find its maximum, use
   :math:`g(z)=\int_0^1(1-z)/(1-vz)\,dv`, which follows by
   expanding the integrand. For :math:`c=\cos t`, differentiation
   of the real part of the integrand gives

   .. math::

      \frac{\partial}{\partial c}
         \operatorname{Re}\frac{1-re^{it}}{1-vre^{it}}
       =-\frac{r(1-v)(1-v^2r^2)}
                    {(1-2vrc+v^2r^2)^2}.

   Thus the maximum is at :math:`t=\pi` and equals
   :math:`\Psi(r)`. The reciprocal of the denominator is bounded
   above and below for fixed :math:`r`. These bounds and a
   fixed arc about the maximum, on which the base is at least
   :math:`\Psi(r)-\varepsilon`, give

   .. math::

      Z_q(r)\leq (1-r)^{-2}\Psi(r)^q,\qquad
      \lim_{q\to\infty}\frac1q\log Z_q(r)=\log\Psi(r).

   **The rate of diagonal masses.** The series of :math:`\Psi`
   has constant term one, coefficient :math:`2/(n(n+1))` at
   odd :math:`n\geq1`, and coefficient :math:`2/((n+1)(n+2))`
   at even :math:`n\geq2`. Hence :math:`\log\Psi(r)` is
   strictly convex as a function of :math:`\log r`, since the
   second derivative is the variance of the indices under the
   normalized series weights. Also
   :math:`r\Psi'(r)/(2\Psi(r))` increases continuously from zero
   to infinity. At :math:`r\uparrow1` this follows from the
   divergent first moment of the odd-index coefficients, while
   :math:`\Psi(1)=4\log2` is finite. For :math:`B,j>0` the
   infimum in :math:`I(B,j)` is therefore attained at the
   unique radius satisfying :math:`r\Psi'(r)/(2\Psi(r))=j/B`.
   The function :math:`I` is continuous there. It extends
   continuously to :math:`B=0` by
   :math:`0\leq I(B,j)\leq B\log(4\log2)` and to :math:`j=0`
   by taking arbitrarily small fixed radii in its definition.

   For each fixed :math:`r`, the bound on :math:`Z_q` gives the
   coefficient upper bound
   :math:`\delta_q(m)\leq(1-r)^{-2}\Psi(r)^q r^{-2m}`.
   For the reverse rate on index intervals, fix :math:`B,j>0`
   and take the minimizing radius. Under the law with masses
   :math:`\delta_q(m)r^{2m}/Z_q(r)`, exponential moments with
   parameter :math:`h` are :math:`Z_q(re^{h/2})/Z_q(r)`.
   Their normalized logarithm converges to
   :math:`\log\Psi(re^{h/2})-\log\Psi(r)` for sufficiently small
   :math:`|h|`, whose derivative at zero is :math:`j/B`.
   Markov's inequality with a small positive or negative
   :math:`h` therefore shows that the index divided by :math:`q`
   lies in any fixed neighborhood of :math:`j/B` with probability
   tending to one. If :math:`q/D\to B`, undoing the tilt gives

   .. math::
      :label: risk-proportional-diagonal-lower

      \lim_{\varepsilon\downarrow0}\liminf_{D\to\infty}
          \frac1D\log\sum_{|m/D-j|<\varepsilon}\delta_q(m)
       \ \geq\ B\log\Psi(r)-2j\log r=I(B,j).

   Indeed the interval mass under the tilted law tends to one,
   and each untilting factor on that interval is at least
   :math:`r^{-2D(j-\varepsilon)}`.

   **Apply the rate to the risk coefficients.** Let :math:`s`
   be the source face size, :math:`q=M-s`, and let :math:`L,J,T`
   be as in :doc:`skeleton_risk_joint_comparison`. For
   :math:`s\geq2`, the contribution indexed by :math:`L,J` to
   :math:`a_{s-1}` is

   .. math::

      \binom Ms^2\frac{(s)_q}{(2D+s)_q}
          \binom{D-L-2}{s-2}
          \frac{\binom LJ\binom{T-L}J}{\binom TL}\delta_q(J).

   For :math:`s=1` use the same product with angular factor one
   and the sole index :math:`L=D-1`, by the vertex formula.
   Consider sequences with :math:`s/D\to u`, :math:`L/D\to l`,
   and :math:`J/D\to j`. Stirling's formula for the binomials
   gives the :math:`E` terms in
   :eq:`risk-proportional-growth-rate`, including the angular
   factor :math:`E(1-l,u)`. At the vertex this factor has rate
   zero, as the same expression with :math:`u=0,l=1` gives.
   The rising factorials give
   :math:`f(A)-f(u)+f(2+u)-f(2+A)` after the powers of
   :math:`D` cancel. These limits also hold at the boundaries
   by continuity of :math:`f`. Finally
   :math:`D^{-1}\log R_{\rm all}\to E(A+1,1)`.

   For the upper bound, the number of terms over all
   :math:`s,L,J` is polynomial in :math:`D` because :math:`M/D`
   is bounded. Also :math:`\max_s a_{s-1}\leq R_{\rm ind}
   \leq M^2\max_s a_{s-1}`. On a subsequence where the scaled
   indices of the largest term converge, the coefficient upper
   bound at each fixed radius gives the displayed exponent after
   taking the infimum over radii. The feasible normalized indices
   lie in a compact set and all limits are bounded by the stated
   maximum.

   For the lower bound, fix strict interior parameters
   :math:`0<u<\min(A,1)` and :math:`0<j<l<1-u`.
   Choose integer face sizes and deficits with the stated scaled
   limits, and retain all :math:`J` with
   :math:`|J/D-j|<\varepsilon`. The Stirling estimates of the
   other factors hold uniformly there, with rates approaching
   their values at :math:`j` as :math:`\varepsilon\downarrow0`.
   This uniformity follows from the :math:`O(\log D)` error
   for factorials of integers bounded by a constant times
   :math:`D`. Apply :eq:`risk-proportional-diagonal-lower`
   to the sum of diagonal factors. Continuity and density of
   the strict interior parameters extend the lower bound to the
   maximum on the closed domain.

   At :math:`A=1` choose :math:`u=1/2`, :math:`l=j=0`.
   Substitution gives the positive lower bound
   :math:`\tfrac12\log(3125/2916)`, which proves the assertion at
   proportionality one.

   For :math:`A\geq64`, take :math:`r=1/A` in the infimum.
   The alternating series gives :math:`g(-r)\leq1+r/2`,
   and the nonnegative weights summing to one give
   :math:`g(r^2)\geq1-r^2`. Hence :math:`\log\Psi(r)\leq r+r^2`
   and :math:`I(A-u,j)\leq1+1/A+2j\log A`.
   Vandermonde's identity implies
   :math:`E(l,j)+E(2+u-l,j)-E(2+u,l)\leq0`
   by taking logarithms of the conditional masses at the scaled
   indices. Also :math:`E(1-l,u)\leq\log 2`.

   The inequalities
   :math:`f(A)-f(A-u)\leq u(1+\log A)`,
   :math:`f(A+2)-f(A)\geq2(1+\log A)` and
   :math:`E(A+1,1)\geq1+\log A` follow from the
   monotonicity of :math:`f'`. Since :math:`2u-3+2j\leq-1`,
   the objective in :eq:`risk-proportional-growth-rate`
   is bounded above by

   .. math::

      -\log A +2u-3-3f(u)+f(2+u)+\log2+1+1/A.

   The part :math:`2u-3-3f(u)+f(2+u)` is increasing on
   :math:`0<u\leq1`, with derivative
   :math:`\log((2+u)/u^3)>0`. Evaluating at one gives the
   upper bound :math:`\log(54/A)+1/A` for the rate.
   At :math:`A\geq64` this is at most
   :math:`\log(27/32)+1/64<0`.

   **Locate the last loss on the large-vertex side.** First,
   :math:`\mathcal R(11)>0`. Take :math:`u=4/5,\ l=j=1/5`
   in the objective. Since :math:`\Psi(r)\geq1+r`, taking
   the infimum with this smaller base gives
   :math:`I(11-u,j)\geq E(11-u,2j)`: the minimizing radius
   for the smaller base is :math:`2j/(11-u-2j)\in(0,1)`.
   Substitution into the objective gives a lower bound
   equal to one fifth of the logarithm of the rational number

   .. math::

      \frac{5^{100}11^{220}}{2^{170}3^{123}7^{98}13^{39}17^{51}}>1.

   The integer comparison can be reproduced directly.

   .. code-block:: python

      assert 5**100 * 11**220 > 2**170 * 3**123 * 7**98 * 13**39 * 17**51

   For :math:`A\geq11`, the feasible set for :math:`(u,l,j)`
   is fixed. Fix a point in it and differentiate the objective
   in :math:`A`. For :math:`j>0`, the derivative of
   :math:`I(A-u,j)` is :math:`\log\Psi(r)` at its unique
   minimizing radius, since the derivative with respect to the
   radius vanishes there. For :math:`j=0`, that derivative is
   zero. The series coefficients imply :math:`\Psi'(r)\geq1`
   and :math:`\Psi(r)\leq1+r+r^2/(6(1-r))`. At
   :math:`r=1/4`, the logarithmic derivative
   :math:`r\Psi'(r)/(2\Psi(r))` is at least :math:`9/91>1/11`.
   Since :math:`j/(A-u)\leq1/A`, the minimizing radius is
   below :math:`1/4`. On this interval the same series bound
   gives :math:`\Psi(r)\leq91/72` and :math:`\Psi(r)\leq e^r`.
   The minimizing equation now gives
   :math:`\log\Psi(r)\leq r\leq (91/36)j/(A-u)`.

   Combining this with the derivative of the entropy terms,
   the derivative of the objective is at most

   .. math::

      \frac{2u+(91/36)j}{A-u}-\frac{2}{A+2}-\frac1{A+1}
         \leq \frac{91}{36A}-\frac{2}{A+2}-\frac1{A+1}<0.

   For the first inequality in the display use
   :math:`j\leq1-u` and :math:`19A\geq91`. The last one
   follows at :math:`A=11` by rational comparison and holds
   thereafter since :math:`2A/(A+2)+A/(A+1)` is increasing.
   Thus each objective is strictly decreasing. Choosing a
   maximizer at the larger :math:`A` proves that the maximum
   is strictly decreasing as well. It is continuous by
   continuity of the objective on the fixed compact feasible
   set. Together with the signs at :math:`11` and :math:`64`,
   this gives the unique zero on the stated range.

   By :prf:ref:`thm-risk-uniform-dimension-tail` every loss has
   :math:`M<9720D`. If any sequence of losses had scaled vertex
   count at least :math:`A_*+\varepsilon` for fixed
   :math:`\varepsilon>0`, a subsequence would have
   :math:`M/D\to A\in[A_*+\varepsilon,9720]`. Its strictly
   negative rate contradicts loss. Conversely, every fixed
   :math:`A\in(11,A_*)` gives a positive rate, and hence a
   loss at :math:`M=\lfloor AD\rfloor` for sufficiently
   large degrees. Letting :math:`A\uparrow A_*` gives the
   matching lower limit.

:prf:ref:`thm-risk-proportional-crossover-enclosure` encloses
:math:`A_*` between 12 and 12.125 using certified rate signs.
:prf:ref:`thm-risk-proportional-sign` gives the sign for every
positive ratio and connects the rate to the high-degree regime.
:prf:ref:`thm-risk-large-proportional-ratio` expands the rate
for large ratios, and :prf:ref:`thm-risk-joint-large-ratio`
gives the simultaneous expansion when :math:`M/D\to\infty`.
:prf:ref:`thm-risk-proportional-crossover-correction` gives
the logarithmic correction to the last losing vertex count
and the local risk profile.
