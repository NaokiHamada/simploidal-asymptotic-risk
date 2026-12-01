The sign across proportional growth regimes
===========================================

Use the optimal skeleton allocation and uniform-simplex assumptions
of :doc:`skeleton_risk_joint_comparison`. Let :math:`\mathcal R(A)`
be the proportional-growth rate in
:prf:ref:`thm-risk-proportional-growth`, and let :math:`A_*`
be its large-vertex zero.

.. prf:theorem:: Sign of the rate and loss below the high-degree transition
   :label: thm-risk-proportional-sign

   For every :math:`0<A<A_*`, the rate :math:`\mathcal R(A)`
   is positive. At :math:`A=A_*` it is zero, and for
   :math:`A>A_*` it is negative. The sign proof below eleven
   includes finite interval checks.

   Also suppose :math:`M,D\to\infty`, :math:`M/D\to0`, and
   :math:`p/\log M\to\infty` with :math:`p=M(M-1)/D`. Then

   .. math::

      \lim\frac{1}{p}\log\frac{R_{\rm ind}}{R_{\rm all}}
          =\sqrt{8\log 2}-1>0.

   Consequently :math:`\mathcal R(A)/A^2\to\sqrt{8\log 2}-1`
   as :math:`A\downarrow0`.

.. prf:proof::

   **Small positive proportional ratios.** For
   :math:`0<A\leq1` choose :math:`u=A-A^2/2` and
   :math:`l=j=0`. Put :math:`q_0=A^2/2` and
   :math:`t=q_0/A=A/2`. Relative to the objective at :math:`u=A`,
   the witness gains :math:`2E(A,u)`, plus two integral terms:

   .. math::

      \int_u^A\log\frac{x}{2+x}\,dx
         +\int_u^A\log\frac{x}{1-x}\,dx
         \geq q_0\log\frac{u^2}{(2+u)(1-u)}.

   These integrals come from the rising-factorial term and the
   angular entropy in the variational objective. At :math:`u=A`
   the objective equals :math:`-G(A)`, with
   :math:`G(A)=f(1+A)+f(1-A)` and
   :math:`G''(A)=2/(1-A^2)`. Thus
   :math:`G(A)\leq A^2/(1-A^2)` for :math:`A<1`.
   Also :math:`E(A,u)\geq q_0(\log(1/t)+1-t)`, using
   :math:`-\log(1-t)\geq t`. For :math:`A\leq1/10`
   use :math:`u/t=2(1-t)\geq19/10` and
   :math:`(2+u)(1-u)\leq2`. The resulting bound for the
   objective is

   .. math::

      A^2\left(-\frac{100}{99}
        +\frac12\left(2\log\frac{19}{10}+\frac{19}{10}-\log 2\right)
      \right)>0.

   For strict positivity use
   :math:`\log(19/10)\geq9/19` and :math:`\log 2<7/10`.

   For :math:`1/10\leq A\leq1`, the same witness is

   .. math::

      4f(A)-4f(u)-2f(q_0)+f(2+u)-f(2+A)-f(1+A)-f(1-u).

   The verifier covers this entire interval by rational bisection.
   The functions :math:`u=A-A^2/2` and :math:`q_0=A^2/2`
   increase on :math:`[1/10,1]`, which gives ranges for all
   arguments of :math:`f` on a subinterval. Use interval
   minima on positive terms and interval maxima on negative
   terms, with the outward logarithm enclosures of
   :doc:`skeleton_risk_proportional_crossover_enclosure`.
   The verifier accepts each interval only after its lower
   bound exceeds :math:`10^{-5}`.

   **Ratios from one to eleven.** On :math:`[1,7/5]` choose
   :math:`u=3/5,\ l=j=0`. The derivative of this witness
   has the sign of
   :math:`A^4-(A-3/5)^2(A+2)(A+1)`. The polynomial expands to

   .. math::

      -\frac95A^3+\frac{31}{25}A^2+\frac{33}{25}A-\frac{18}{25}.

   Its derivative is negative at one and decreases thereafter.
   The witness therefore has its minimum on the interval
   at an endpoint.

   On :math:`[7/5,11]` choose :math:`u=4/5,\ l=j=1/5`.
   From :math:`\Psi(r)\geq1+r` and the infimum over
   :math:`0<r<\infty` for the smaller base, we have
   :math:`I(A-u,j)\geq E(A-u,2j)` here.
   With this substitution, the derivative of the lower witness
   has the sign of

   .. math::

      A^4-(A-4/5)(A-6/5)(A+2)(A+1)
        =-A^3+\frac{76}{25}A^2+\frac{28}{25}A-\frac{48}{25}.

   Dividing the polynomial by :math:`A^2` gives a strictly
   decreasing function on this interval, since
   :math:`A^3+(28/25)A-96/25>0` for :math:`A\geq7/5`.
   Again the minimum of the witness is at an endpoint.
   The four endpoint signs and the earlier interval subdivision
   are verified by

   .. code-block:: console

      python -m tools.risk_research.proportional_crossover

   The resulting sign below eleven combines with the strict
   decrease and unique zero for :math:`A\geq11` in
   :prf:ref:`thm-risk-proportional-growth`.

   **Degrees above the proportional scale.** Under the
   assumptions of the second claim, :math:`p\to\infty`,
   :math:`p=o(M)` and :math:`D\leq M^2` eventually. Use the
   notation :math:`b,B_q,z,S,H` from the proof of
   :prf:ref:`thm-risk-joint-comparison`. The bounds for the
   mixed angular law there imply that the terms
   :math:`2\leq q\leq M/2` sum to at most

   .. math::

      O\!\left(\sqrt{M/D}\,e^{\sqrt H z}\right)
         +(3/4)^{(M/2-1)/2}e^{2z}.

   The second term tends to zero since :math:`z=o(M)`.
   The term at :math:`q=1` is :math:`O(p\sqrt{\log M})`
   by its inverse moment bound and :math:`D\leq M^2`.
   The terms with :math:`q>M/2` are bounded by the tail of
   :math:`(2z)^q/q!`, which tends to zero by
   :math:`q!\geq(q/e)^q` and :math:`z=o(M)`. Thus
   :math:`\log(1+S)\leq \sqrt{H/2}\,p+o(p)`.

   For the lower bound fix :math:`0<H'<H` and use the
   truncated diagonal :math:`\delta_{q,R}` from the same
   proof, with a fixed :math:`R` giving diagonal sum at least
   a positive constant times :math:`(H')^q`. Take
   :math:`q=\lfloor\sqrt{H'/2}\,p\rfloor` and
   :math:`s=M-q`, so :math:`q=o(M)`. At every
   :math:`j<qR`, the angular mass satisfies

   .. math::

      \mathbb P(L=j)=\frac{s-1}{D-1}
            \prod_{i=0}^{j-1}\frac{D-s-i}{D-2-i}
          =\exp(-o(p)).

   Indeed the logarithm of the product is
   :math:`O(jM/D)=o(p)` uniformly, and the prefactor has
   logarithm :math:`O(\log M)=o(p)` because :math:`s\sim M`
   and :math:`D\leq M^2`. Given this :math:`L=j`, the event
   :math:`J=j` is disjointness of two random :math:`j`-subsets
   of a set of size :math:`T=2D+s-1`. Its probability is

   .. math::

      \frac{\binom{T-j}{j}}{\binom Tj}
        =\prod_{i=0}^{j-1}\left(1-\frac{j}{T-i}\right)
        =\exp(-O(j^2/D))=\exp(-o(p)).

   Here both error estimates hold uniformly on the truncated
   support because :math:`j=O(p)` and :math:`p=o(M)`.
   Keeping these terms gives
   :math:`\mathbb E[\delta_q(J)]\geq \exp(-o(p))(H')^q`.
   Replacing the factors in :math:`B_q` by their leading
   powers incurs logarithmic error
   :math:`O(q^2/M+qM/D)=o(p)`. Stirling's formula at the
   chosen :math:`q` then yields
   :math:`\log S\geq \sqrt{H'/2}\,p-o(p)`.
   Letting :math:`H'\uparrow H` proves
   :math:`\log(1+S)/p\to\sqrt{H/2}`. Finally,
   :math:`R_{\rm ind}/b=(1+S)^2` and the binomial product
   gives :math:`\log(R_{\rm all}/b)=p+o(p)`.

   To obtain the last assertion, take an arbitrary sequence
   :math:`A_n\to0^+`. For each fixed :math:`A_n` choose
   a sufficiently large degree :math:`D_n` and
   :math:`M_n=\lfloor A_nD_n\rfloor`. The proportional-growth
   theorem permits the error between :math:`D_n^{-1}\log(R_{\rm ind}/R_{\rm all})`
   and :math:`\mathcal R(A_n)` to be less than :math:`A_n^2/n`.
   Enlarge :math:`D_n` so that :math:`p_n/\log M_n\geq n`,
   :math:`M_n\geq n` and
   :math:`p_n/(A_n^2D_n)=1+O(1/n)`. Then the limit just
   proved for :math:`M_n/D_n\to0` gives the stated limit of
   :math:`\mathcal R(A_n)/A_n^2`.
