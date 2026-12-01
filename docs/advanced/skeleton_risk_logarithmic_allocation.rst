Optimal allocation in the logarithmic degree regime
===================================================

Use the uniform-simplex assumptions and the optimal skeleton allocation
of :doc:`skeleton_risk_joint_comparison`. As there, let
:math:`p=M(M-1)/D`, :math:`b=a_{M-1}` and
:math:`S=\sum_{q\geq1}\sqrt{a_{M-q-1}/b}`, with the latter sum
ending at :math:`q=M-1`. Put :math:`\ell=\log M`,
:math:`a=\sqrt{2\log 2}`, and :math:`t=ap`. The limiting share
assigned to the interior is :math:`\rho_{\rm int}=1/(1+S)`.
The conditional distribution of codimension under the remaining
shares has mass

.. math::

   \pi_q=\frac{\sqrt{a_{M-q-1}/b}}{S},\qquad 1\leq q\leq M-1,

and zero mass at other nonnegative integers. These probabilities
describe the shares of the asymptotic design.

.. prf:theorem:: Interior allocation transition and boundary codimensions
   :label: thm-risk-logarithmic-allocation

   Fix :math:`0<u<v<\infty`. Uniformly for integer degrees with
   :math:`u\ell\leq p\leq v\ell`, if :math:`Q` has mass
   :math:`\pi_q`, then

   .. math::

      d_{\rm TV}(\mathcal L(Q),\operatorname{Poisson}(t))
         =\frac{1}{4\sqrt{2\pi t}}+O(t^{-1}),\qquad
      \mathbb E Q=t-\frac14+O(t^{-1}),\qquad
      \operatorname{Var}(Q)=t+O(t^{-1/2}).

   Here total variation is one half of the sum of the absolute
   differences of the masses. In particular
   :math:`(Q-t)/\sqrt t` converges in distribution to the standard
   normal along every sequence in this regime.

   If :math:`p/\ell\to c\in(0,\infty)`, then
   :math:`\rho_{\rm int}\to1` for :math:`c<1/(2a)` and
   :math:`\rho_{\rm int}\to0` for :math:`c>1/(2a)`.
   On the scale :math:`2ap-\ell+\tfrac12\log\ell\to w\in\mathbb R`,

   .. math::

      \rho_{\rm int}\longrightarrow
         \left(1+\sqrt{K/\sqrt{2a}}\,e^{w/2}\right)^{-1},

   where :math:`K` is defined in :doc:`skeleton_risk_logarithmic_transition`.

.. prf:proof::

   By :prf:ref:`thm-risk-logarithmic-transition`,

   .. math::

      S^2=\frac{K\sqrt p}{M-1}\,e^{2ap}(1+O(\ell^{-1})).

   If :math:`p/\ell\to c`, the logarithmic rate of :math:`S^2`
   is :math:`\log(S^2)/\ell\to2ac-1`. If
   :math:`2ap-\ell+\tfrac12\log\ell\to w`, then
   :math:`p/\ell\to1/(2a)` and :math:`S^2\to K e^w/\sqrt{2a}`.
   Both allocation limits follow.

   For the conditional distribution, use the estimate of the
   coefficient roots in the proof of
   :prf:ref:`thm-risk-logarithmic-transition`. Let
   :math:`P_t(q)=e^{-t}t^q/q!` and write
   :math:`d=q-t`, :math:`r=1/4` and :math:`g=r(r+1)/2`.
   The estimate and its sum imply, on :math:`|d|\leq t/2`,

   .. math::

      \frac{\pi_q}{P_t(q)}
       =\left(1+\frac{d}{t}\right)^{-r}
           \frac{1+(\beta-1/2)/(2q)+O(t^{-2})}
                {1+\left((\beta-1/2)/2+g\right)/t+O(t^{-2})}.

   On the complement, the tails of both distributions, weighted
   by any fixed power of :math:`1+|d|`, are smaller than any
   inverse power of :math:`t`. For :math:`2\leq q\leq M/2`,
   the global mixed-mass bound gives a Poisson upper bound with
   mean :math:`t+o(1)`, times a factor of order :math:`t^{1/4}`,
   plus an exponentially small angular remainder. Poisson
   exponential moments bound the weighted tail. Multiplication
   by any fixed power of :math:`M` preserves the negligibility
   of the angular remainder and of the factorial tail for
   :math:`q>M/2`. For :math:`q=1`, the bound
   :math:`O(\ell^2/\sqrt M)` divided by :math:`S` is at most
   a polynomial in :math:`\ell` times :math:`e^{-t}`.

   Expanding the central ratio yields

   .. math::

      \frac{\pi_q}{P_t(q)}
        =1-\frac{rd}{t}+\frac{g(d^2-t)}{t^2}
         +O\!\left(\frac{|d|^3}{t^3}+\frac{|d|+1}{t^2}\right).

   Take expectations under :math:`P_t`, using
   :math:`\mathbb E d=0`, :math:`\mathbb E d^2=\mathbb E d^3=t`,
   :math:`\mathbb E d^4=3t^2+t` and
   :math:`\mathbb E|d|^5=O(t^{5/2})`. The last bound follows
   from the sixth centered Poisson moment, which is
   :math:`15t^3+25t^2+t`. Weighting the expansion by
   :math:`d` gives :math:`\mathbb E_\pi d=-r+O(t^{-1})`.
   Weighting it by :math:`d^2` gives
   :math:`\mathbb E_\pi d^2=t-r+2g+O(t^{-1/2})`.
   The constant in the variance cancels because
   :math:`-r+2g-r^2=0`.

   For total variation, the linear term contributes
   :math:`r\,\mathbb E_{P_t}|d|/(2t)` and the remaining
   terms affect the result by at most :math:`O(t^{-1})`.
   For a Poisson law,
   :math:`\mathbb E_{P_t}|d|=2t P_t(\lfloor t\rfloor)`,
   obtained by summing its mass recurrence below :math:`t`.
   Stirling's formula gives
   :math:`P_t(\lfloor t\rfloor)=(2\pi t)^{-1/2}(1+O(t^{-1}))`.
   This proves the total variation expansion and transfers the
   Poisson central limit theorem to :math:`\pi_q`.
