Allocating acceptance thresholds with logarithmic factors
=========================================================

A rank-deficient cardinal row can produce an acceptance probability
with a logarithmic factor, as in
:doc:`quadratic_jitter_degeneracy`. When two sites have the same
power of the threshold, that factor affects which sites consume the
displacement allowance and dominate the proposal cost.

.. prf:theorem:: Leading cost with power and logarithmic factors
   :label: thm-logarithmic-jitter-allocation

   Suppose there are finitely many moving sites, at least one, with
   acceptance probabilities satisfying

   .. math::

      P_i(r)\sim a_i^{-1}r^{\alpha_i}
            \bigl(\log(1/r)\bigr)^{\beta_i}
      \qquad(r\downarrow0),

   where :math:`a_i,\alpha_i>0` and :math:`\beta_i\in\mathbb R`.
   With independent proposals until acceptance at each site, the
   expected total number is :math:`\sum_i P_i(r_i)^{-1}`. Minimize
   it over positive radii with :math:`\sum_i r_i^2\le\epsilon^2`.

   Let :math:`\alpha_*=\max_i\alpha_i` and let :math:`\beta_*`
   be the smallest :math:`\beta_i` among sites with
   :math:`\alpha_i=\alpha_*`. Define
   :math:`D=\{i:\alpha_i=\alpha_*,\ \beta_i=\beta_*\}` and
   :math:`S=\sum_{i\in D}a_i^{2/(\alpha_*+2)}`. The infimum
   of the expected proposal count is asymptotic to

   .. math::

      S^{1+\alpha_*/2}\,
      \epsilon^{-\alpha_*}\bigl(\log(1/\epsilon)\bigr)^{-\beta_*}.

   In every asymptotically optimal family,
   :math:`r_i^2/\epsilon^2\to a_i^{2/(\alpha_*+2)}/S`
   for :math:`i\in D`. The corresponding limits are zero for
   the other sites.

.. prf:proof::

   Put :math:`T=\epsilon^2`, :math:`t_i=r_i^2`,
   :math:`p_i=\alpha_i/2`, and :math:`L=\log(1/T)`.
   The cost terms are asymptotic to
   :math:`2^{\beta_i}a_i t_i^{-p_i}
   (\log(1/t_i))^{-\beta_i}`, uniformly over :math:`0<t_i\le T`.
   For :math:`i\in D`, divide by :math:`2^{\beta_*}T^{-p_*}L^{-\beta_*}`.
   With :math:`w_i=t_i/T`, the scaled cost is asymptotic to

   .. math::

      a_i w_i^{-p_*}
      \left(1+\frac{\log(1/w_i)}{L}\right)^{-\beta_*}.

   If this expression stays bounded, :math:`w_i` stays bounded
   away from zero. In fact for :math:`L\ge1`, the expression
   divided by :math:`a_i` is bounded below by
   :math:`e^{p_*u}(1+u)^{-\max(0,\beta_*)}` for
   :math:`u=\log(1/w_i)`. This tends to infinity with :math:`u`.
   Along a bounded-cost sequence, pass to a convergent subsequence
   of the shares on :math:`D`. Their scaled cost tends to
   :math:`\sum_{i\in D}a_iw_i^{-p_*}`, which is at least
   :math:`S^{1+p_*}`. Strict convexity gives that minimum
   uniquely over positive shares summing to at most one, at
   :math:`w_i=a_i^{1/(p_*+1)}/S`.

   To attain the lower bound, give each site with
   :math:`p_i<p_*` a share :math:`T^{\gamma_i}` where
   :math:`0<\gamma_i<p_*/p_i-1`. Its cost is lower order
   by a positive power of :math:`T`. For each site with
   :math:`p_i=p_*` and :math:`\beta_i>\beta_*`, use a share
   :math:`L^{-\gamma_i}` for
   :math:`0<\gamma_i<(\beta_i-\beta_*)/p_*`. Its scaled cost
   is of order :math:`L^{p_*\gamma_i-(\beta_i-\beta_*)}`,
   which tends to zero. Split the remaining share across
   :math:`D` using the unique minimizing proportions. This
   gives the stated limit. The same compactness argument and
   uniqueness force the stated shares in any family attaining it.
   Finally :math:`2^{\beta_*}T^{-p_*}L^{-\beta_*}`
   equals
   :math:`\epsilon^{-\alpha_*}(\log(1/\epsilon))^{-\beta_*}`.

Two equal powers with different logarithms
------------------------------------------

Use two independent proposal sites. The first has
:math:`g(x,y)=(x,y)` under uniform proposals on
:math:`[-1,1]^2`. The second has :math:`g(s,u,v)=(s,uv)`
under uniform proposals on :math:`[-1,1]^3`. Their acceptance
probabilities are :math:`\pi r^2/4` and
:math:`\pi r^2(\log(2/r)+1/2)/4` respectively for
:math:`0<r\le1`. Both have the same power, and the first site
uses asymptotically all of the squared-radius allowance.

Let :math:`w=r_2^2/\epsilon^2` and
:math:`H(w)=\log(2/\epsilon)+1/2-(\log w)/2`.
After scaling by :math:`(\pi/4)\epsilon^2`, the exact cost is
:math:`(1-w)^{-1}+[wH(w)]^{-1}`. The first term is strictly
convex, and so is the reciprocal of the positive concave function
:math:`wH(w)`. Both ends of the interval have infinite cost.
The unique minimum solves

.. math::

   \frac{1}{(1-w)^2}
       =\frac{H(w)-1/2}{w^2 H(w)^2}.

The optimal :math:`w` tends to zero. The equation then gives
:math:`w^2H(w)\to1`, and since
:math:`w^2\log(1/w)\to0`, also
:math:`w^2\log(1/\epsilon)\to1`.
The replay solves this equation and compares the normalized cost
with equal thresholds.

.. code-block:: console

   python -m tools.risk_research.logarithmic_jitter_allocation_demo
