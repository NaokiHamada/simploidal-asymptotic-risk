Held-out validation of screened repeat designs
==============================================

The tail bounds in :doc:`projected_tail_screening` yield minimax
rates. At a finite budget, selection can still lose to common
depth. This chapter gives an impossibility result for certifying
the whole tail and a direct test of the two fitted directions.

Limits of finite observations
-----------------------------

.. prf:proposition:: A bounded latent law can imitate Gaussian tails
   :label: prop-gaussian-tail-finite-validation

   At any hard reading budget :math:`N` and fixed axis, for
   every :math:`\varepsilon>0` there is a symmetric bounded
   latent law of variance one whose adaptive transcript is
   within total variation :math:`\varepsilon` of the
   standard-normal latent transcript, uniformly over the
   acquisition policy and repeat cap.

.. prf:proof::

   Draw each prospective standard normal latent value
   :math:`Z` and keep its value when :math:`|Z|\le t`.
   Otherwise replace it by :math:`a_t\operatorname{sgn}(Z)`
   where :math:`a_t^2=\mathbb E[Z^2\mid |Z|>t]`.
   The new law is symmetric, bounded and still has
   variance one. Use identical reading errors and
   acquisition random seeds for the two experiments.
   If the first :math:`N` preassigned latents are all in
   :math:`[-t,t]`, every observed response and therefore
   every decision agrees. The probability of a mismatch
   is at most :math:`N\Pr(|Z|>t)`, which can be made
   smaller than :math:`\varepsilon`.

For example, a rule that falsely certifies Gaussian-style
unbounded tails with probability at most :math:`\delta`
uniformly over bounded latent laws can certify them under
the standard Gaussian with probability at most
:math:`\delta` at that finite budget. The same coupling
argument applies to any test based on a held-out batch
of a fixed finite size.

Testing the fitted directions
-----------------------------

Let :math:`P_s` and :math:`P_f` be rank-one projectors from
screened and fixed designs, respectively, conditional on their
training data. Use independent, representative held-out sites
with latent response :math:`Zu`, mean zero, variance
:math:`\lambda>0` and
:math:`\operatorname{Var}(Z^2)\le\kappa\lambda^2`.
At each held-out site use two independent batches of
:math:`a` and :math:`b` readings, with centered errors independent
of :math:`Z` and covariance bounded by :math:`\sigma^2 I`
per reading. Let :math:`X,Y` be their sample means and put
:math:`D=P_f-P_s`. The squared projector-loss difference
between the fitted directions is
:math:`2u^\top D u`. Conditional on the training data,

.. math::

   W=X^\top D Y,\qquad
   \mu=\mathbb E[W]=\lambda u^\top D u.

A negative value favors the screened direction. The sign of
the difference of the two fitted projector losses can thus
be learned without observing the true axis or supplying
the precise latent variance.

.. prf:theorem:: Sign validation from split repeat batches
   :label: thm-held-out-screening-validation

   Suppose a deterministic upper bound
   :math:`\lambda_{\max}\ge\lambda` is available. Let
   :math:`n=b_0 q` independent held-out sites be divided
   into :math:`q` blocks of size :math:`b_0`. Let
   :math:`\widehat\mu` be the median of the block means
   of :math:`W`. Put

   .. math::

      V_0=\lambda_{\max}\sigma^2(1/a+1/b)\|D\|_{\mathrm{op}}^2
           +\frac{\sigma^4}{ab}\|D\|_F^2,\qquad
      A=2\sqrt{V_0/b_0},\qquad
      \zeta=2\sqrt{\kappa/b_0}.

   With :math:`q\gtrsim\log(1/\delta)`,
   the inequality
   :math:`|\widehat\mu-\mu|\le A+\zeta|\mu|`
   holds with probability at least :math:`1-\delta`.
   If :math:`b_0\ge16\kappa`, reporting a sign only
   when :math:`|\widehat\mu|>A` gives a wrong sign
   with probability at most :math:`\delta`. If
   :math:`|\mu|>4A` the rule reports the correct sign
   with probability at least :math:`1-\delta`.

.. prf:proof::

   Write the batch means as :math:`X=Zu+\xi` and
   :math:`Y=Zu+\eta`. Expanding the product gives
   the centered terms
   :math:`(Z^2-\lambda)u^\top D u`,
   :math:`Z u^\top D\eta`, :math:`Z \xi^\top D u` and
   :math:`\xi^\top D\eta`. The terms are pairwise
   uncorrelated by independence and centering, even
   when the error components within a vector are
   correlated. The first variance is at most
   :math:`\kappa\mu^2`. The next two together are
   bounded by
   :math:`\lambda\sigma^2(1/a+1/b)\|D u\|^2`.
   The last is the covariance trace
   :math:`\operatorname{tr}(D\operatorname{Cov}(\eta) D\operatorname{Cov}(\xi))`,
   at most :math:`\sigma^4\|D\|_F^2/(ab)`.
   Thus :math:`\operatorname{Var}(W)\le V_0+\kappa\mu^2`.

   A block mean errs by at most
   :math:`2\sqrt{(V_0+\kappa\mu^2)/b_0}`
   with probability at least three quarters by
   Chebyshev's inequality. Independent blocks and
   a binomial tail bound make that bound hold for
   the median with the stated probability. Splitting
   the two terms under the square root gives
   :math:`A+\zeta|\mu|`. If
   :math:`\mu\le0`, this event implies
   :math:`\widehat\mu\le A`, since
   :math:`\mu+\zeta|\mu|\le0`; the reverse
   applies if :math:`\mu\ge0`. When
   :math:`|\mu|>4A` and :math:`\zeta\le1/2`,
   it implies a correct sign and magnitude
   greater than :math:`A`.

For isotropic reading errors attaining the variance bound,
the last three variance terms are equal to their formulas
with :math:`\lambda` and :math:`\|D u\|`. In particular
their additive noise part goes to zero as the repeat depth
increases. The latent fourth-moment term is proportional to
the squared contrast itself, so it does not impose an additive
noise floor for comparing two axes. As :math:`D` has rank at
most two, the test can be evaluated from scalar projections of
the held-out readings onto the two fitted directions.

A balanced split of a given total validation depth
:math:`m=a+b` minimizes both additive variance factors.
For a fixed validation reading budget, the square of the
additive threshold is then of order

.. math::

   \frac{\log(1/\delta)}{\text{validation budget}}
      \left(\lambda_{\max}\sigma^2\|D\|_{\mathrm{op}}^2
      +\frac{\sigma^4}{m}\|D\|_F^2\right)

when the validation design uses the budget within a constant
factor and has enough sites per block to keep
:math:`\zeta\le1/2`. After reserving those sites, increasing
the depth lowers the pure reading-noise term. With a cap
:math:`m\ge2` and integer budgets, round the total validation
depth down to the minimum of the cap and the budget per
required site and divide it into nearly equal halves.
