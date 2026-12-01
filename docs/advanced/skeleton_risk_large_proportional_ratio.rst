The proportional rate at large vertex-to-degree ratios
======================================================

Use the variational rate :math:`\mathcal R(A)` from
:prf:ref:`thm-risk-proportional-growth`, with the same functions
:math:`f,E,I,\Psi`. Define for :math:`0\leq u\leq1`

.. math::

   C_0(u)=2f(1+2u)-3f(u)-f(3u)-f(2-2u)-1.

Let :math:`u_\infty` be the unique root in :math:`(0,1)` of

.. math::

   2(1+2u)^2(1-u)=3\sqrt3\,u^3.

.. prf:theorem:: Large-ratio expansion of the proportional rate
   :label: thm-risk-large-proportional-ratio

   As :math:`A\to\infty`,

   .. math::

      \mathcal R(A)=-\log A+C_0(u_\infty)
          -\frac{\tfrac72+\tfrac13(1-u_\infty)^2}{A}
          +O(A^{-2}).

   Every choice of maximizers :math:`u,l,j` in the variational
   formula satisfies :math:`u\to u_\infty` and
   :math:`l,j\to1-u_\infty`. More precisely, with
   :math:`w_\infty=1-u_\infty`,

   .. math::

      A^2(1-u-l)\longrightarrow
         \frac{4w_\infty^2(1+2u_\infty)^2}{9u_\infty},
      \qquad
      A^2(l-j)\longrightarrow\frac{4w_\infty^4}{3u_\infty}.

   The expansion concerns the rate obtained after taking
   proportional growth at fixed :math:`A`.

.. prf:proof::

   **Expand the radial infimum.** Let :math:`B=A-u` and
   :math:`x=2j/B`. The series of :math:`\Psi` gives
   :math:`\log\Psi(r)=r-r^2/3+O(r^3)` as :math:`r\to0`.
   For :math:`j>0`, the minimizing equation is
   :math:`r(\log\Psi)'(r)=x`, so
   :math:`r=x+(2/3)x^2+O(x^3)` by analytic inversion at zero.
   Substitution gives, uniformly for :math:`0\leq j\leq1`,

   .. math::

      I(B,j)=2j\log B+2j-f(2j)-\frac{4j^2}{3B}+O(B^{-2}).

   The expansion holds at :math:`j=0` by continuity. Away
   from that endpoint, the remainder is analytic in
   :math:`u,j,1/A` and its derivatives in :math:`u,j`
   are :math:`O(A^{-2})` on compact sets. Indeed
   :math:`r(x)/x` extends analytically with value one at
   zero, so the singular part of :math:`\log r` is
   exactly :math:`\log x`.

   **Expand the objective.** Denote the expression maximized
   in :eq:`risk-proportional-growth-rate` by
   :math:`F(A,u,l,j)`. Taylor expansion of the :math:`f`
   terms with argument near :math:`A` gives uniformly

   .. math::

      F(A,u,l,j)+\log A
         =-2(1-u-j)\log A + C(u,l,j)
                + \frac{C_1(u,j)}{A}+O(A^{-2}),

   where :math:`T=2+u` and

   .. math::

      \begin{aligned}
      C(u,l,j)={}&2u-3+f(T)-3f(u)+E(1-l,u)\\
        &+E(l,j)+E(T-l,j)-E(T,l)+2j-f(2j),\\
      C_1(u,j)={}&-u^2-\frac52-2uj-\frac43j^2.
      \end{aligned}

   For example, the large-argument differences
   :math:`2[f(A)-f(A-u)]`,
   :math:`f(A)-f(A+2)` and :math:`f(A)-f(A+1)`
   contribute the respective inverse-ratio terms
   :math:`-u^2/A,-2/A,-1/(2A)`. The rest of
   :math:`C_1` follows from the expansion of :math:`I`.

   At :math:`j=l=1-u`, the function :math:`C` reduces to
   :math:`C_0(u)` and :math:`C_1` reduces to
   :math:`-7/2-(1-u)^2/3`. Direct differentiation shows

   .. math::

      C_0'(u)=\log\frac{4(1+2u)^4(1-u)^2}{27u^6},
      \qquad
      C_0''(u)=\frac8{1+2u}-\frac6u-\frac2{1-u}<0.

   The first derivative tends to opposite infinities at the
   endpoints. Its unique zero is :math:`u_\infty`, so
   :math:`C_0` has a unique maximum there.

   **Locate the maximizing indices.** The feasible set is
   compact. Evaluation at :math:`u_\infty,l=j=1-u_\infty`
   gives a lower bound :math:`C_0(u_\infty)+O(A^{-1})`
   for :math:`\mathcal R(A)+\log A`. Since :math:`C` and
   :math:`C_1` are bounded on the compact domain, the
   term :math:`-2(1-u-j)\log A` forces
   :math:`1-u-j\to0` at maximizers. Every limit point then
   has :math:`l=j=1-u` and must maximize :math:`C_0`.
   This gives convergence to the unique boundary point.

   Write :math:`w=1-u`, :math:`k=1-u-l` and
   :math:`m=l-j`. In a neighborhood of that point the
   only nonsmooth terms in :math:`C` are
   :math:`-f(k)` and :math:`-f(m)`. For all sufficiently
   large :math:`A`, a maximizer has both :math:`k,m>0`,
   since each of these terms has derivative tending to
   positive infinity at zero and all other terms have
   finite one-sided derivatives there. At a maximizer,
   differentiate at fixed :math:`u` in the two variables
   :math:`k,m`. Writing :math:`C_{\rm sm}=C+f(k)+f(m)`,
   the equations are

   .. math::

      \begin{aligned}
      \log(A^2 k)
        &=\partial_k C_{\rm sm}(u,0,0)-1+o(1),\\
      \log(A^2 m)
        &=\partial_m C_{\rm sm}(u,0,0)-1+o(1).
      \end{aligned}

   The smooth terms have uniform derivative expansions in
   this neighborhood because :math:`u,j` are bounded away
   from their singular endpoints. From the entropy formulas,

   .. math::

      \begin{aligned}
      \partial_k C_{\rm sm}(u,0,0)-1
         &=\log\frac{4w^2(1+2u)^2}{9u},\\
      \partial_m C_{\rm sm}(u,0,0)-1
         &=\log\frac{4w^4}{3u}.
      \end{aligned}

   For the first equation, the angular term contributes
   :math:`f'(u)`, the conditional term contributes
   :math:`2f'(1+2u)-2f'(3u)`, and the radial term
   contributes :math:`2\log(2w)`. For the second equation
   the angular contribution vanishes and the conditional
   one is :math:`2f'(w)-f'(3u)`. Taking
   :math:`u\to u_\infty` gives both limits.

   **Evaluate the maximum.** The preceding equations give
   :math:`k,m=O(A^{-2})` with positive limits for their
   scaled values. Consequently the net contribution
   :math:`-2(k+m)\log A-f(k)-f(m)
   =-k\log(A^2k)-m\log(A^2m)` is :math:`O(A^{-2})`.
   The change in all smooth terms from their values at
   :math:`k=m=0` is also :math:`O(A^{-2})`. Thus the
   maximum agrees, up to :math:`O(A^{-2})`, with the
   maximum of

   .. math::

      C_0(u)+\frac{C_1(u,1-u)}{A}.

   Near :math:`u_\infty`, strict negative curvature bounds
   the loss in :math:`C_0` below by a positive constant
   times :math:`(u-u_\infty)^2`. The correction can
   change by at most a constant times
   :math:`|u-u_\infty|/A`. Maximizing this upper bound
   shows that evaluation at :math:`u_\infty` gives the
   value up to :math:`O(A^{-2})`. Substituting
   :math:`C_1(u_\infty,1-u_\infty)` finishes the expansion.

The simultaneous version with :math:`M/D\to\infty` is proved in
:doc:`skeleton_risk_joint_large_ratio`.
