Joint asymptotics when vertex count exceeds degree
==================================================

Keep the uniform-simplex assumptions and optimal allocation of
:doc:`skeleton_risk_joint_comparison`. In this chapter
:math:`A=M/D` varies with the integer parameters. Use
:math:`u_\infty` and :math:`C_0` from
:prf:ref:`thm-risk-large-proportional-ratio`.

.. prf:theorem:: Joint large-ratio risk expansion
   :label: thm-risk-joint-large-ratio

   Along every sequence with :math:`D\to\infty` and
   :math:`A=M/D\to\infty`,

   .. math::

      \frac1D\log\frac{R_{\rm ind}(M,D)}{R_{\rm all}(M,D)}
       =-\log A+C_0(u_\infty)
          -\frac{\tfrac72+\tfrac13(1-u_\infty)^2}{A}
          +O\!\left(A^{-2}+\frac{\log D}{D}\right).

   In particular, the sum of the normalized log-risk ratio
   and :math:`\log A` tends to :math:`C_0(u_\infty)`.

.. prf:proof::

   **A single diagonal at small radius.** Write
   :math:`G(x,y)=g(x)+g(y)-g(xy)` as in the proportional-growth
   proof. We first show that if :math:`J\to\infty` and
   :math:`J/q\to0`, then at the radius satisfying
   :math:`r(\log\Psi)'(r)=2J/q`,

   .. math::
      :label: risk-small-radius-diagonal

      \delta_q(J)
       =\frac{\Psi(r)^q r^{-2J}}{2\pi J}\,(1+o(1)).

   Let :math:`h(x,y)=\log G(-x,-y)`, using the analytic branch
   near the origin with value zero there. Its linear part is
   :math:`(x+y)/2`, and :math:`h(r,r)=\log\Psi(r)`.
   Symmetry gives
   :math:`r\partial_x h(r,r)=r\partial_y h(r,r)=J/q`,
   and the radius equation gives :math:`qr/(2J)\to1`.
   Extract the two coefficients at radius :math:`r` after
   replacing both variables in the diagonal generating
   function by their negatives:

   .. math::

      \frac{\delta_q(J)}{\Psi(r)^q r^{-2J}}
      =\frac1{(2\pi)^2}\int_{-\pi}^\pi\int_{-\pi}^\pi
        \frac{\exp\{q[h(re^{it},re^{iv})-h(r,r)]
                        -\mathrm i J(t+v)\}}
             {(1+r e^{it})(1+r e^{iv})}\,dt\,dv.

   The signs from the two coefficient indices multiply to
   one. For small enough :math:`r`, the real part of
   :math:`h(re^{it},re^{iv})-h(r,r)` is at most
   :math:`-\tfrac14r[(1-\cos t)+(1-\cos v)]`.
   Indeed its two linear terms contribute
   :math:`-\tfrac12r[(1-\cos t)+(1-\cos v)]`.
   Each higher Taylor term of bidegree :math:`(m,n)` has real
   difference bounded in magnitude by its absolute
   coefficient times

   .. math::

      r^{m+n}(m+n)^2[(1-\cos t)+(1-\cos v)].

   The angular inequality follows by expanding
   :math:`e^{\mathrm i(mt+nv)}-1` into sums of differences of
   :math:`e^{it}` and :math:`e^{iv}` from one and squaring.
   Analyticity makes the resulting sum over the higher terms
   :math:`O(r^2)` times the two cosine differences.

   The angular Taylor expansion at zero has linear part
   :math:`\mathrm i J(t+v)/q` and Hessian
   :math:`-(r/2)\mathrm{Id}+O(r^2)`. Its third derivatives
   are :math:`O(r)` by the convergent Taylor series.
   Rescale the angles by :math:`J^{-1/2}`. The linear
   phase cancels and the exponent tends pointwise to
   :math:`-(t^2+v^2)/2` in the rescaled variables. The
   real-part bound gives an integrable Gaussian upper
   bound there, using :math:`1-\cos t\geq2t^2/\pi^2` for
   :math:`|t|\leq\pi` and :math:`qr\asymp J`.
   The denominator tends to one and is bounded away from
   zero. Dominated convergence therefore gives a rescaled
   integral of :math:`2\pi+o(1)`, which proves
   :eq:`risk-small-radius-diagonal`.

   **Uniform approximation of the other factors.** Use
   :math:`s,L,J` as in the proof of
   :prf:ref:`thm-risk-proportional-growth` and set
   :math:`u=s/D,l=L/D,j=J/D`. The rising factorial ratio
   is exactly

   .. math::

      \frac{(s)_{M-s}}{(2D+s)_{M-s}}
          =\frac{(s)_{2D}}{(M)_{2D}}.

   For :math:`A\geq4` and integer :math:`0\leq k\leq 2D`,
   the left rectangle sum of :math:`\log(1\pm v/A)` on
   :math:`0\leq v\leq k/D` differs from its integral
   times :math:`D` by :math:`O(1/A)`, by monotonicity.
   Taking the factors :math:`M` out of the products and
   using this estimate together with Stirling's formula
   gives, uniformly in :math:`s`,

   .. math::

      \begin{aligned}
      \log\binom Ms
          &=D E(A,u)+O(\log D),\\
      \log R_{\rm all}
          &=D E(A+1,1)+O(\log D),\\
      \log\frac{(s)_{2D}}{(M)_{2D}}
          &=D[f(A)-f(u)+f(2+u)-f(2+A)]+O(\log D).
      \end{aligned}

   In the third formula the numerator is
   :math:`(s+2D)!s/(s!(s+2D))`, so its endpoint
   correction is also :math:`O(\log D)`. The angular
   binomial and conditional probability factors use only
   arguments of order at most :math:`D`. Their scaled
   entropy formulas have logarithmic error
   :math:`O(\log D)` by Stirling and by the same
   bound on unit shifts of factorial arguments.
   The vertex contribution uses angular factor one and
   has :math:`L=D-1`. Its continuous angular term is
   :math:`D E(1-l,u)=0` for :math:`u=1/D` and
   :math:`l=1-1/D`. These estimates thus retain uniform
   errors even when :math:`\log A` is large.

   **Compare to the variational maximum.** For each
   :math:`j>0` the radial upper bound from the proportional
   proof at the minimizing radius gives

   .. math::

      \log\delta_q(J)\leq D I(A-u,j)-2\log(1-r).

   The radii tend to zero uniformly over all such indices
   since :math:`J/q\leq 1/(A-1)`. The bound for
   :math:`j=0` is exact because :math:`\delta_q(0)=1`.
   The logarithm of each term, divided by :math:`D` and
   after dividing the term by :math:`R_{\rm all}`, is
   therefore at most the corresponding variational
   objective plus :math:`O(\log D/D)`. The number of
   terms is polynomial in :math:`D`, and
   :math:`R_{\rm ind}\leq D^2\max_s a_{s-1}` because
   there are only :math:`D` active skeletons. This gives
   the upper bound :math:`\mathcal R(A)+O(\log D/D)`.

   For the lower bound choose
   :math:`s=\lfloor u_\infty D\rfloor` and
   :math:`L=J=D-s`. Then :math:`J\to\infty` and
   :math:`J/q\to0`, so
   :eq:`risk-small-radius-diagonal` gives
   :math:`\log\delta_q(J)=D I(A-u,j)+O(\log D)`.
   The chosen term alone thus gives its variational
   objective minus :math:`O(\log D/D)` as a lower
   bound. Here :math:`l=j=1-u` exactly, so the
   expansion in :prf:ref:`thm-risk-large-proportional-ratio`
   has zero angular penalty. Its boundary objective agrees
   with the stated expansion at :math:`u_\infty` up to
   :math:`O(A^{-2}+D^{-1})`, since
   :math:`|u-u_\infty|\leq D^{-1}` and the boundary terms
   are smooth there. The two bounds prove the joint result.
