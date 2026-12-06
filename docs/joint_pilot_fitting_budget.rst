A joint budget for Gaussian calibration and fitting
===================================================

The pilot depth in :doc:`calibrate_batch_correlation` controls the
width of the variance interval for a given calibration budget.
Here calibration and fitting draw on the same budget. The
benchmark is the finite-budget oracle that knows the shared
variance multiplier and can spend the full budget on fitting.

Keep a fixed invertible interpolation design and the Gaussian
model of :doc:`replicate_batch_budget`. Assume the shared
multiplier :math:`t` lies in a specified interval
:math:`[a,b]` with :math:` 0<a\le b`. Let
:math:` d_m=h+cm` be the cost of a batch and
:math:`w_m(t)=d_m(t+1/m)` the risk per unit of inverse
budget for a design at depth :math:`m`. Let
:math:`m_*(s)` be the smallest minimizer of :math:`w_m(s)`
over positive integer depths. This depth is nonincreasing in
:math:`s` by the threshold in :doc:`replicate_batch_budget`.
Use the finite set :math:`\mathcal M=\{m_*(b),\ldots,m_*(a)\}`
for fitting.

Take :math:`g\ge2` pilot batches at depth :math:`m_0\ge2`,
with :math:`\nu_w=g(m_0-1)>4` and :math:`\nu_b=g-1`.
The statistic :math:`T` of :doc:`calibrate_batch_correlation`
obeys :math:`T/(t+1/m_0)\sim F_{\nu_b,\nu_w}`.
Estimate :math:`t` by

.. math::

   \widehat t=\operatorname{proj}_{[a,b]}
       \left(\frac{\nu_w-2}{\nu_w}T-\frac1{m_0}\right).

The unprojected estimate is unbiased. Its mean-square error
is at most :math:`\tau_g^2`, where

.. math::

   \tau_g^2=(b+1/m_0)^2
       \left[
         \left(1+\frac2{\nu_b}\right)
         \frac{\nu_w-2}{\nu_w-4}-1
       \right].

Indeed :math:`(\nu_w-2)F_{\nu_b,\nu_w}/\nu_w` has
mean one. Its second moment is the product of
:math:` 1+2/\nu_b` and
:math:`(\nu_w-2)/(\nu_w-4)`, from the independent
chi-squared factors and the inverse first and second moments
of the denominator. Projection onto :math:`[a,b]` also
gives this mean-square bound for :math:`\widehat t`.

Expected risk with a shared budget
----------------------------------

With total budget :math:`B`, take as many fresh batches of
depth :math:`\widehat m=m_*(\widehat t)` as can be bought
with :math:`B-gd_{m_0}`. Write
:math:`d_{\max}=\max_{m\in\mathcal M}d_m`,
:math:`d_{\min}=\min_{m\in\mathcal M}d_m`,
:math:`w_0=\min_{m\in\mathcal M}w_m(a)>0` and
:math:`D=(d_{\max}-d_{\min})/w_0`. Assume
:math:`B>gd_{m_0}+d_{\max}`.
Conditioned on the pilot contrasts, let :math:`R_{\mathrm{fresh}}`
be the prediction risk of averaging the fresh batch means.
Relative to the known-variance oracle :math:`Q_B(t)`,

.. math::

   \mathbb E_t\!\left[\frac{R_{\mathrm{fresh}}}{Q_B(t)}\right]
   \le \frac{B}{B-gd_{m_0}-d_{\max}}(1+D\tau_g).

In fact the number of fresh batches is
:math:`k=\lfloor(B-gd_{m_0})/d_{\widehat m}\rfloor`.
Their risk, after dividing out the common prediction trace
factor, is :math:`w_{\widehat m}(t)/(kd_{\widehat m})`.
The oracle risk is at least :math:`w_{m_*(t)}(t)/B`
in the same units, by the per-unit precision bound.
The affine functions :math:`w_m` satisfy

.. math::

   w_{\widehat m}(t)-w_{m_*(t)}(t)
       \le (d_{\max}-d_{\min})|\widehat t-t|.

This follows by subtracting the values at :math:`\widehat t`,
where :math:`\widehat m` minimizes the functions. Combining
the inequalities, the budget rounding, and
:math:`\mathbb E_t|\widehat t-t|\le\tau_g` proves the bound.

Reusing the pilot mean in the final fit
---------------------------------------

The vector pilot grand mean and the fresh mean can also
be combined with weights computed at :math:`\widehat t`.
Conditional on the pilot contrasts these two means are
independent and unbiased. Their covariance multipliers are
:math:`v_0(s)=(s+1/m_0)/g` and
:math:`v_1(s)=(s+1/\widehat m)/k` at multiplier
:math:`s`. The optimal pilot weight for those multipliers
is :math:`w(s)=v_1(s)/(v_0(s)+v_1(s))`.

At the true value :math:`t`, using :math:`w(\widehat t)`
instead of :math:`w(t)` increases the pooled risk by
:math:`(v_0(t)+v_1(t))(w(\widehat t)-w(t))^2` in
common trace units. Dividing this excess by the optimal
pooled risk gives

.. math::

   \frac{(1/m_0-1/\widehat m)^2(\widehat t-t)^2}
        {gk \,[v_0(\widehat t)+v_1(\widehat t)]^2
           (t+1/m_0)(t+1/\widehat m)}.

Let :math:`\beta=a+\min(1/m_0,\min_{m\in\mathcal M}1/m)`
and :math:`C=\max_{m\in\mathcal M}(1/m_0-1/m)^2/(4\beta^4)`.
The displayed ratio is at most :math:`C(\widehat t-t)^2`
because :math:`(g^{-1}+k^{-1})^2\ge4/(gk)`.
The pilot contribution can be credited to the fitting budget.
Write :math:`B'=gd_{m_0}+kd_{\widehat m}>B-d_{\max}`
for the actual spend. Relative to
:math:`w_{m_*(t)}(t)/B'`, the optimal pooled risk is
the weighted harmonic mean of
:math:`w_{m_0}(t)/w_{m_*(t)}(t)` and
:math:`w_{\widehat m}(t)/w_{m_*(t)}(t)`, with weights
equal to their spending shares. The weighted arithmetic mean
is an upper bound. Put

.. math::

   \Delta_0=\max_{s\in\{a,b\}}\frac{w_{m_0}(s)}{w_{m_*(s)}(s)}-1,
   \qquad \rho=\frac{gd_{m_0}}{B-d_{\max}}.

The maximum defining :math:`\Delta_0` bounds the pilot loss
at every :math:`t`. Indeed the ratio is the maximum over
:math:`m\in\mathcal M` of the fractional linear functions
:math:`w_{m_0}(t)/w_m(t)`, each of which is monotone or
constant. Thus the arithmetic mean is at most
:math:` 1+\rho\Delta_0+D|\widehat t-t|`. Combining it
with the quadratic weight penalty and
:math:`|\widehat t-t|\le b-a` gives

.. math::

   \mathbb E_t\!\left[\frac{R_{\mathrm{reuse}}}{Q_B(t)}\right]
   \le \frac{B}{B-d_{\max}}\left[
      (1+\rho\Delta_0)(1+C\tau_g^2)
         +D\tau_g+CD(b-a)\tau_g^2
   \right].

For fixed pilot depth and costs, taking the pilot count
of order :math:`B^{2/3}` makes both guarantees
:math:` 1+O(B^{-1/3})` uniformly over :math:`[a,b]`.
The pilot cost contributes :math:`O(g/B)` and choosing
the fitting depth contributes :math:`O(g^{-1/2})`.
The error from the estimated pooling weight is quadratic
in the calibration error.

The replay uses the exact finite-budget oracle and compares
the two fitting rules at three budgets and three shared
variance multipliers.

.. code-block:: console

   python -m tools.risk_research.joint_pilot_fitting_budget_demo
