Risk comparison when degree and vertex count grow together
==========================================================

Use the uniform-simplex design, evaluation and noise assumptions of
:doc:`skeleton_risk_theory`. Take the sample-size limit at each fixed
:math:`(M,D)` first. For inductive fitting, allocate the sample
optimally over the active skeletons using limiting fractions
:math:`\rho_m=\sqrt{a_m}/\sum_k\sqrt{a_k}` from
:prf:ref:`thm-skeleton-ratio`. The resulting normalized risks are

.. math::

   R_{\rm ind}=\left(\sum_{s=1}^{\min(M,D)}\sqrt{a_{s-1}}\right)^2,
   \qquad R_{\rm all}=\binom{D+M-1}{M-1}.

Let :math:`D_{\rm loss}(M)` be the greatest positive degree at which
:math:`R_{\rm ind}>R_{\rm all}`, or zero if there is no such degree.
It is finite for :math:`M\geq4` by :prf:ref:`thm-risk-quadratic-degree-region`.
All logarithms below are natural.

.. prf:theorem:: Joint risk limits and the last losing degree
   :label: thm-risk-joint-comparison

   As :math:`M\to\infty`, if :math:`D/M^2\to\lambda\in(0,\infty)`, then

   .. math::

      \frac{R_{\rm ind}(M,D)}{R_{\rm all}(M,D)}\longrightarrow e^{-1/\lambda}.

   If :math:`D\log M/M^2\to C\in(0,\infty)`, then

   .. math::

      \frac{\log(R_{\rm ind}/R_{\rm all})}{\log M}
       \longrightarrow
       \max\!\left(0,\frac{\sqrt{8\log 2}}{C}-1\right)-\frac{1}{C}.

   Put :math:`C_*=\sqrt{8\log 2}-1`. For every :math:`C>C_*`,
   inductive fitting wins strictly at all integer degrees
   :math:`D\geq CM^2/\log M` for sufficiently large :math:`M`.
   For every :math:`0<C<C_*`, it loses at
   :math:`D=\lfloor CM^2/\log M\rfloor` for sufficiently large :math:`M`.
   In particular,

   .. math::

      D_{\rm loss}(M)\sim(\sqrt{8\log 2}-1)\frac{M^2}{\log M}.

.. prf:proof::

   **Normalize by the interior modes.** All the limits considered
   have :math:`D\geq M` eventually. Set

   .. math::

      b=a_{M-1}=\binom{D-1}{M-1},\quad p=\frac{M(M-1)}D,\quad
      S=\sum_{q=1}^{M-1}\sqrt{a_{M-q-1}/b}.

   Then :math:`R_{\rm ind}/b=(1+S)^2`. The binomial products give

   .. math::

      \log(R_{\rm all}/b)=\sum_{i=1}^{M-1}\log\frac{1+i/D}{1-i/D}
         \geq p.

   If :math:`M/D\to0`, the same sum is :math:`p+O(M^4/D^3)` by
   the power series of the logarithm.

   For :math:`s=M-q\geq2`, choose the angular degree :math:`k` with
   mass :math:`\binom{k+s-2}{s-2}/\binom{D-1}{s-1}` and put
   :math:`L=D-s-k`, :math:`T=2D+s-1`. Given :math:`L`, the mass
   of :math:`J=j` is proportional to :math:`\binom Lj\binom{T-L}j`.
   The mixed law of :math:`J` will depend on :math:`s,D`.
   Combining :prf:ref:`thm-risk-nonvertex-positive-diagonals` and
   :prf:ref:`thm-risk-general-vertex-construction` gives

   .. math::

      \sqrt{a_{s-1}/b}=B_q\sqrt{\mathbb E[\delta_q(J)]},\qquad
      B_q=\binom Mq\sqrt{\frac{(s)_q}{(2D+s)_q}
                              \prod_{i=0}^{q-1}\frac{M-1-i}{D-M+1+i}}.

   This holds for the vertex :math:`s=1` with deterministic
   :math:`L=D-1` and :math:`T=2D`. Here :math:`(s)_q` is the
   rising factorial, and the product equals
   :math:`\binom{D-1}{s-1}/b`. Define
   :math:`z=p/\sqrt{2(1-(M-1)/D)}`. Bounding the factors in
   :math:`B_q` gives :math:`B_q\leq z^q/q!`. Also, whenever
   :math:`q=O(\log M)` and :math:`D\asymp M^2/\log M`,

   .. math::

      B_q=(1+o(1))\frac{(p/\sqrt2)^q}{q!}.

   Indeed replacing the factors in the two numerator products under
   the square root by :math:`M-1`, their denominator factors by
   :math:`2D` and :math:`D`, and the binomial's numerator factors
   by :math:`M` incurs a total logarithmic error
   :math:`O(q^2/M+qM/D)=o(1)`.

   **A bound for all codimensions.** Write
   :math:`G(x,y)=g(x)+g(y)-g(xy)`, where
   :math:`g(t)=1-\sum_{n\geq1}t^n/(n(n+1))`.
   By :eq:`risk-general-transformed-diagonal` and its proof,
   :math:`\delta_q(j)` is the rectangular partial sum of the
   coefficients of :math:`G^q` up to exponent :math:`j` in both variables.
   The absolute coefficient sum of :math:`G` is four, and the sum
   over monomials with either exponent at least :math:`r\geq1`
   is :math:`3/r`. Since :math:`G(1,1)=0`, the partial sum is the
   negative of the sum outside the rectangle. A product of
   :math:`q` monomials outside the rectangle has some factor with
   exponent at least :math:`r=\lceil(j+1)/q\rceil`. Thus

   .. math::

      0<\delta_q(j)\leq
        \min\!\left(4^q,\frac{3q^2 4^{q-1}}{j+1}\right).

   Replacing :math:`\binom{T-L}{j}/(j+1)` by
   :math:`\binom{T-L+1}{j+1}/(T-L+1)` and applying Vandermonde's
   identity gives
   :math:`\mathbb E[(J+1)^{-1}\mid L]
   =(T+1)/((L+1)(T-L+1))\leq2/(L+1)`. The largest mass of
   :math:`L` for :math:`s\geq2` is :math:`(s-1)/(D-1)` at zero.
   Averaging the inverse moment, or using :math:`L=D-1` for
   :math:`s=1`, bounds it by :math:`2(M-1)H_D/(D-1)`, where
   :math:`H_D=\sum_{i=1}^Di^{-1}`. Consequently

   .. math::

      S\leq 2Az e^{2z},\qquad A^2=\frac{3(M-1)H_D}{2(D-1)}.

   For :math:`D/M^2\to\lambda`, this gives :math:`S\to0` and
   :math:`\log(R_{\rm all}/b)\to1/\lambda`, proving the first limit.
   It also gives strict victory uniformly when :math:`0<p\leq1`
   and :math:`M` is large, since :math:`A=o(1)` and
   :math:`2Az e^{2z}=o(p)<e^{p/2}-1`.

   **The exponential base for the diagonal sum.** Put
   :math:`h(t)=2\operatorname{Re}g(e^{it})` and :math:`H=4\log2`.
   The integral in :eq:`risk-general-vertex-constant` and the
   diagonal sum in :prf:ref:`thm-risk-nonvertex-fixed-codimension-asymptotic`
   give, for :math:`q\geq2`,

   .. math::

      \sum_{j\geq0}\delta_q(j)=\frac{1}{2\pi}\int_{-\pi}^\pi
        \frac{h(t)^q}{|1-e^{it}|^2}\,dt=O(H^q).

   The implied constant is absolute, by bounding
   :math:`h^{q-2}\leq H^{q-2}` and using the finite :math:`q=2`
   integral. The maximum :math:`h(\pi)=H` is proved in
   :prf:ref:`thm-risk-large-vertex-constant`.

   **An upper bound on the mixed angular mass.** Realize the
   conditional law at :math:`L=l` by taking two independent
   uniformly random :math:`l`-subsets :math:`U_l,V_l` from a set
   of size :math:`T`, so that :math:`J_l=|U_l\setminus V_l|`.
   Couple them by taking initial segments of two independent uniform
   permutations. Their difference count changes by at most one at
   each step. It increases by one when both additions are distinct
   and outside the current union. Conditional on the history, the
   probability of failing this condition is at most
   :math:`(2l+1)/(T-l)\leq1/3` for :math:`l<D/4` and
   :math:`D\geq8,\ s\geq2`. Therefore :math:`2^{-J_l}` is a
   supermartingale up to :math:`\lfloor D/4\rfloor`: its next-step
   multiplier in conditional expectation is at most
   :math:`(2/3)/2+(1/3)2=1`.

   Starting just above level :math:`j`, stopping at its next hit or
   the time cutoff bounds the probability of hitting :math:`j` by
   :math:`1/2`. After each visit to :math:`j`, the conditional chance
   of no further visit is at least :math:`(2/3)(1/2)=1/3`, and it
   is one at the cutoff. The expected number of visits is at most
   three, by summing the resulting geometric tail. This proves
   :math:`\sum_{l\leq\lfloor D/4\rfloor}\mathbb P(J_l=j)\leq3`
   for each :math:`j`. On the other hand, the angular formula gives
   :math:`\mathbb P(L\geq r)=\binom{D-1-r}{s-1}/\binom{D-1}{s-1}`
   for :math:`r\leq D-s` and zero beyond. At
   :math:`r=\lfloor D/4\rfloor+1` this is at most
   :math:`(3/4)^{s-1}`. Thus for :math:`2\leq q\leq M/2`,

   .. math::

      \mathbb E[\delta_q(J)]\leq
         O\!\left(\frac{M}{D}H^q\right)+4^q(3/4)^{s-1}.

   **Sum in the logarithmic degree range.** For any fixed
   :math:`C>0`, work uniformly with :math:`D\geq CM^2/\log M`
   and :math:`p\geq1`. The :math:`q=1` term is
   :math:`O(Az)=o(1)`. For :math:`q>M/2` use the elementary
   bound :math:`(2z)^q/q!`. Its sum tends to zero faster than
   any inverse power of :math:`M`, by :math:`z=O(\log M)`
   and the factorial bound :math:`q!\geq(q/e)^q`.
   For :math:`2\leq q\leq M/2` use the mixed-mass estimate above.
   The geometric remainder contributes at most
   :math:`(3/4)^{(M/2-1)/2}e^{2z}=o(1)`. We obtain

   .. math::

      S\leq o(1)+O\!\left(\sqrt{M/D}\,\exp(\sqrt H\,z)\right).

   Here :math:`\sqrt H\,z=\sqrt{H/2}\,p+o(1)` uniformly, and
   :math:`M/D=O(\log M/M)`. If :math:`C>\sqrt{2H}-1`, the last
   bound divided by :math:`e^{p/2}-1` tends to zero uniformly,
   since :math:`p\leq (\log M)/C` and
   :math:`(\sqrt{H/2}-1/2)/C<1/2`. This proves the uniform
   winning region, together with the case :math:`p\leq1`.

   **A lower bound from one codimension.** Suppose
   :math:`D\log M/M^2\to C>0` and fix :math:`0<H'<H`. The identity

   .. math::

      G(x,y)=\sum_{n\geq1}\frac{(1-x^n)(1-y^n)}{n(n+1)}

   expresses each :math:`\delta_q(j)` as a sum of squares with
   nonnegative weights by expansion into products of :math:`q`
   factors and division by :math:`(1-x)(1-y)`. Restrict all the
   indices :math:`n` to :math:`n\leq R` and call the resulting
   diagonal :math:`\delta_{q,R}(j)`. It is supported on
   :math:`0\leq j<qR` and bounded above by :math:`\delta_q(j)`.
   Finite Parseval applied to the squared polynomials gives

   .. math::

      \sum_j\delta_{q,R}(j)
      =\frac{1}{2\pi}\int_{-\pi}^{\pi}
         \frac{h_R(t)^q}{|1-e^{it}|^2}\,dt,\qquad
      h_R(t)=\sum_{n=1}^R\frac{|1-e^{int}|^2}{n(n+1)} .

   Since :math:`h_R(\pi)\uparrow h(\pi)=H`, one can fix
   :math:`R` and an interval of positive length on which
   :math:`h_R\geq H'`. The integral is at least a positive
   constant times :math:`(H')^q`.

   Take :math:`q=\lfloor \sqrt{H'/2}\,p\rfloor` and :math:`s=M-q`,
   so :math:`q=O(\log M)`. At every :math:`j<qR`, the angular
   mass satisfies

   .. math::

      \mathbb P(L=j)=\frac{s-1}{D-1}
         \prod_{i=0}^{j-1}\frac{D-s-i}{D-2-i}
         =(1+o(1))\frac{s-1}{D-1}

   uniformly. The product has logarithmic error
   :math:`O(j M/D)`. Also :math:`\mathbb P(J=j\mid L=j)\geq1-j^2/T`
   by bounding the probability that the two :math:`j`-subsets
   intersect by their expected intersection size. Keeping these
   masses in the expectation gives a positive constant times
   :math:`(M/D)(H')^q` as a lower bound. The asymptotic expression
   for :math:`B_q` and Stirling's formula, with
   :math:`y=\sqrt{H'/2}\,p` and
   :math:`\log(y^q/q!)=y+O(\log y)`, now give

   .. math::

      \log S\geq\sqrt{H'/2}\,p-\tfrac12\log M-O(\log\log M).

   As :math:`H'\uparrow H`, this and the upper bound yield
   :math:`2\log(1+S)/\log M\to\max(0,\sqrt{2H}/C-1)`.
   Subtracting :math:`\log(R_{\rm all}/b)/\log M\to1/C`
   proves the second limit. Its sign for :math:`C<C_*` is
   positive, so the stated losing sequence follows. The uniform
   winning region and the losing sequence squeeze the last loss.

These limits concern the high-degree side of the comparison. The
fixed-degree classifications through degree thirty are collected in
:doc:`skeleton_risk_comparisons`. The complementary simultaneous
winning region on the large-vertex side is given in
:doc:`skeleton_risk_uniform_dimension_tail`, and its asymptotic
crossover is located in :doc:`skeleton_risk_proportional_growth`.
The finer scale of the transition near :math:`C_*` is given in
:doc:`skeleton_risk_logarithmic_transition`. The full winning set
remains open.
