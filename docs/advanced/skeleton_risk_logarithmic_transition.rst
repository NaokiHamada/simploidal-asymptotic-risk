The logarithmic transition for the last losing degree
=====================================================

Keep the uniform-simplex assumptions and the optimal skeleton allocation
of :doc:`skeleton_risk_joint_comparison`. Use its notation :math:`R_{\rm ind},
R_{\rm all},b,p,S` and set

.. math::

   \ell=\log M,\qquad a=\sqrt{2\log 2},\qquad C_*=2a-1,\qquad
   \alpha=\frac{\log 2-1/2}{4\log 2},\qquad
   K=\frac{1}{8\sqrt{\pi\alpha a}}.

Let :math:`\beta` be the coefficient of
:prf:ref:`thm-risk-large-vertex-second-order`. Put
:math:`A=\log(\sqrt{C_*}/K)` and :math:`B=C_*(\beta-3/16)/a`.

.. prf:theorem:: Risk profile and a correction to the last losing degree
   :label: thm-risk-logarithmic-transition

   For any fixed :math:`0<u<v<\infty`, uniformly over integer degrees
   with :math:`u\ell\leq p\leq v\ell`, the boundary contribution to
   :math:`\sqrt{R_{\rm ind}/b}=1+S` satisfies

   .. math::
      :label: risk-logarithmic-boundary-sum

      S=\frac{\sqrt K\,p^{1/4}}{\sqrt{M-1}}e^{ap}
         \left(1+\frac{\beta/2-3/32}{ap}+O(\ell^{-2})\right).

   If :math:`C_*p-\ell+\tfrac12\log\ell\to w` for finite :math:`w`,
   then :math:`R_{\rm ind}/R_{\rm all}\to e^{w-A}`. Moreover, the
   last strictly losing degree satisfies

   .. math::

      \frac{C_* M(M-1)}{D_{\rm loss}(M)}
       =\ell-\frac12\log\ell+A+
         \frac{\frac14\log\ell-\frac12 A-B}{\ell}
         +O\!\left(\frac{(\log\ell)^2}{\ell^2}\right).

.. prf:proof::

   **Approximating the mixed angular mass.** Write
   :math:`H=4\log2` and
   :math:`U_q=\sum_{j\geq0}\delta_q(j)` for :math:`q\geq2`. The
   normalization of the integral in
   :doc:`skeleton_risk_vertex_large_dimension_second_order` gives

   .. math::

      U_q=\frac{H^q}{8\sqrt{\pi\alpha q}}
         \left(1+\frac{\beta-1/2}{q}+O(q^{-2})\right).

   In fact, with :math:`I_q` and :math:`G_q` as defined there,
   :math:`U_q=H^q I_q/(4\pi)` and
   :math:`I_q/G_q=(1+1/q)^{-1/2}(1+\beta/q+O(q^{-2}))`.
   In particular :math:`U_{q-1}/U_q` is bounded for large
   :math:`q`.

   Fix a compact interval of positive values of :math:`q/\ell`.
   We will show, uniformly for these :math:`q` and the stated range
   of :math:`p`,

   .. math::
      :label: risk-logarithmic-mixed-average

      \mathbb E[\delta_q(J)]=\frac{M}{D}\,U_q(1+O(\ell^{-3})).

   Use the positive square expansion and the truncated diagonal
   :math:`\delta_{q,R}` from the proof of
   :prf:ref:`thm-risk-joint-comparison`. Take
   :math:`R=\lceil\ell^4\rceil`, and choose an integer
   :math:`m=O(\ell^5)` with :math:`m\geq qR` for all :math:`q`
   under consideration and :math:`m\geq R`. In the integral,
   :math:`0\leq h-h_R\leq4/(R+1)`. Thus
   :math:`h^q-h_R^q\leq q(4/(R+1))h^{q-1}`, and integrating yields

   .. math::

      \sum_{j>m}\delta_q(j)
        \leq U_q-\sum_j\delta_{q,R}(j)
        \leq \frac{4q}{R+1}U_{q-1}=O(\ell^{-3}U_q).

   Let :math:`s=M-q` and :math:`\eta=(s-1)/(D-1)`. For
   :math:`j\leq m`, the term :math:`L=j` in the mixed mass of
   :math:`J=j` equals
   :math:`\eta(1+O(m M/D+m^2/T))`, by the angular product and the
   no-collision estimate of :prf:ref:`thm-risk-joint-comparison`.
   The terms with :math:`L<j` vanish. For
   :math:`j<L\leq2m`, the conditional event :math:`J=j` requires a
   collision. These terms total at most
   :math:`2m\eta(2m)^2/T`. For :math:`2m<L\leq D/4`, it
   requires an intersection of at least :math:`\lceil L/2\rceil`
   points between the two subsets in the coupling. Conditional on
   one subset, the probability that the other contains a fixed
   :math:`r`-subset is at most :math:`(L/T)^r`. Summing over
   the choices of :math:`r=\lceil L/2\rceil` gives an upper bound
   :math:`2^L(L/T)^{L/2}\leq 2^{-L/2}`. The corresponding
   mixed masses sum to :math:`O(\eta\,2^{-m})`. For
   :math:`L>D/4`, the angular tail bound gives an exponentially
   small contribution in :math:`M`.

   Consequently the mixed mass at each :math:`j\leq m` is
   :math:`\eta(1+O(\ell^{-3}))`. For :math:`j>m` and
   :math:`L\leq D/4`, the occupation bound in the proof of
   :prf:ref:`thm-risk-joint-comparison` bounds the mass by
   :math:`3\eta`. The contribution from :math:`j>m,L>D/4`
   to the diagonal average is at most :math:`4^q(3/4)^{s-1}`.
   Combining with the diagonal tail estimate, and using
   :math:`\eta=(M/D)(1+O(\ell/M))`, proves
   :eq:`risk-logarithmic-mixed-average`.

   **Poisson summation of the coefficient roots.** Set :math:`t=ap`.
   The bound on the product defining :math:`B_q` in the previous
   proof has logarithmic error :math:`O(\ell^2/M)` for
   :math:`q=O(\ell)`. Thus uniformly for :math:`t/2\leq q\leq3t/2`,
   :eq:`risk-logarithmic-mixed-average` gives

   .. math::

      \sqrt{a_{M-q-1}/b}
        = \sqrt{\frac{M}{D}\frac1{8\sqrt{\pi\alpha}}}\,
            \frac{t^q}{q!}\,q^{-1/4}
            \left(1+\frac{\beta-1/2}{2q}+O(\ell^{-2})\right).

   Here :math:`q/\ell` belongs to a compact interval bounded away
   from zero. To bound the rest of the sum, use the global
   mixed-mass bound for :math:`2\leq q\leq M/2` from the previous
   proof. Its leading contribution outside the interval is
   bounded by a constant times :math:`\sqrt{M/D}\,e^{\sqrt H z}`
   times a Poisson outside probability with mean
   :math:`\sqrt H z=t+O(\ell^2/M)`. That probability is
   :math:`O(e^{-c t})` for some :math:`c>0`, by applying Markov's
   inequality to positive and negative exponential moments.
   The angular remainder and terms :math:`q>M/2` are smaller than
   any inverse power of :math:`M` by the same bounds as in the
   previous proof. Finally, the :math:`q=1` term is
   :math:`O(\ell^2/\sqrt M)`. All of these terms are
   :math:`o(\ell^{-2})` relative to
   :math:`\sqrt{M/D}\,e^t t^{-1/4}`, since :math:`p\geq u\ell`.

   For :math:`Q` Poisson of mean :math:`t` and fixed :math:`r>0`,

   .. math::

      \mathbb E[Q^{-r}\mathbf 1_{\{Q\geq1\}}]
       =t^{-r}\left(1+\frac{r(r+1)}{2t}+O(t^{-2})\right).

   To see this, expand :math:`Q^{-r}` to third order about
   :math:`t` on :math:`|Q-t|\leq t/2`. The first three
   centered moments are :math:`0,t,t` and the fourth is
   :math:`3t^2+t`. The fourth-derivative remainder therefore
   contributes :math:`O(t^{-r-2})`. The complement has
   exponentially small probability and contributes exponentially
   small errors to the truncated moments, by the Poisson
   exponential moments. Taking :math:`r=1/4` gives the relative
   correction :math:`5/(32t)`. Taking :math:`r=5/4` in the
   term with coefficient :math:`(\beta-1/2)/2`, and combining
   the two corrections, gives :math:`(\beta/2-3/32)/t`.
   Substituting :math:`M/D=p/(M-1)` now proves
   :eq:`risk-logarithmic-boundary-sum`.

   **Locate the transition.** For fixed
   :math:`1/(2a)<u<1/C_*<v`, use the preceding estimates
   for :math:`u\ell\leq p\leq v\ell`. Here :math:`S` grows
   at least as a positive power of :math:`M`. The binomial
   expansion gives :math:`\log(R_{\rm all}/b)=p+O(\ell^3/M^2)`.
   Thus with :math:`x=C_*p`,

   .. math::

      \log\frac{R_{\rm ind}}{R_{\rm all}}
         = x-\ell+\frac12\log x-A+\frac{B}{x}
           +O(\ell^{-2}).

   The risk profile follows by taking
   :math:`x-\ell+\tfrac12\log\ell\to w`. To locate the last
   loss, write :math:`x_0` for the claimed expansion without
   the remainder. Substitution into the displayed expression
   gives :math:`O((\log\ell)^2/\ell^2)`. Its explicit part
   has derivative :math:`1+1/(2x)-B/x^2\geq1/2` throughout
   the stated range for sufficiently large :math:`M`. It follows
   that all degrees with :math:`x\leq x_0-c_0(\log\ell)^2/\ell^2`
   in that range win strictly for sufficiently large fixed
   :math:`c_0`. Degrees with :math:`p<u\ell` also win by the
   uniform winning region of :prf:ref:`thm-risk-joint-comparison`,
   since :math:`1/u>C_*`. On the losing side there is an
   integer degree giving :math:`x` just above
   :math:`x_0+c_0(\log\ell)^2/\ell^2`. The spacing between
   consecutive :math:`x` values is :math:`O(\ell^2/M^2)` here,
   so rounding contributes an error smaller than the stated
   remainder. Since :math:`x` decreases with degree, these
   comparisons bracket the last strict loss and prove the expansion.

The same coefficient estimates determine how an optimal design distributes
samples over the skeletons. See :doc:`skeleton_risk_logarithmic_allocation`
for the boundary codimension law and the interior allocation transition.
