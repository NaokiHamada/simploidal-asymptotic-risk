Persistent offset moments and small reset caps
==============================================

In the separate-reset reference setup, the persistent
site offset is shared by both target and reference
modes. Their noise laws may depend on the site, mode
and reset slot, subject to conditional centering and
uniform conditional variance bounds. Suppose the
persistent offset :math:`C_i` has a uniformly bounded
absolute moment of order :math:`r`. The bound is
on the offset after subtracting any known reference
baseline. It does not require independence between
the site's latent value and its persistent offset.
Fresh site draws and the potential reset errors obey
the independence and mode-randomization conditions of
:doc:`projected_reset_pilot`.

Here :math:`r` is a moment of the persistent offset.
Write :math:`s` for the order of a uniformly bounded
conditional moment of the reset-specific errors, with :math:`s=2` allowing
only bounded conditional variances. This differs from
:prf:ref:`prop-small-reset-moment-interpolation`,
where the moment constraint is on reset errors and
the persistent offset is arbitrary.

Two reset slots
---------------

.. prf:theorem:: Exact persistent-moment interpolation
   :label: thm-two-reset-persistent-moment-width

   Let :math:`R=2`. For fixed positive moment bounds
   with :math:`2\le s\le r\le4`, the minimax hard
   cost is of order

   .. math::

      (c_0+d+c)\Delta^{-[4+(4-r)/(s-1)]}\log(1/\delta)

   for sufficiently small :math:`\Delta` and
   :math:`0<\delta\le1/4`. The lower bound permits
   variable modes and any cap on readings per reset.
   The upper procedure uses one reading in each reset.

.. prf:proof::

   Open two fresh sites per block. In each of the
   two reset slots assign both sites the same mode,
   target or reference, with probability one half.
   The assignments in the two slots are independent.
   Subtract known reference responses and then
   difference the two sites within each slot. The
   resulting value is :math:`P+H+E_T` under target
   mode and :math:`P+E_R` under reference, where
   :math:`P=C_1-C_2`, :math:`H=h(Z_1-Z_2)`, and
   the mode-specific errors are conditionally centered
   with bounded variances. The common target center
   cancels because the two sites use the same mode.

   Write :math:`\psi_L(x)=L\psi(x/L)` where
   :math:`\psi` is smooth, bounded, has bounded first
   and second derivatives, and equals the identity
   on :math:`[-1/2,1/2]`. Multiply each clipped
   difference by twice its
   mode sign (:math:`+1` for target, :math:`-1` for
   reference), then take the product across slots.
   Conditional on the two site states, the signed
   means in the slots are

   .. math::

      a_j=\mathbb E[\psi_L(P+H+E_{j,T})
                          -\psi_L(P+E_{j,R})\mid\text{site states}].

   The block mean is :math:`\mathbb E[a_1a_2]` by
   conditional independence. If :math:`|P|\le L/4`
   and :math:`L` exceeds four times the largest
   possible magnitude of :math:`H`, then
   :math:`a_j=H+O(L^{-(s-1)})` because the tail first
   moment beyond a fixed fraction of :math:`L` has
   that bound. For arbitrary :math:`P`, Taylor's
   formula for the smooth cutoff and conditional
   centering give :math:`|a_j|\le C(|H|+L^{-1})`,
   since :math:`\|\psi_L''\|_\infty=O(1/L)`.
   The event :math:`|P|>L/4` has probability
   :math:`O(L^{-r})`. The block mean therefore differs
   from :math:`\mathbb EH^2` by at most order

   .. math::

      h L^{-(s-1)}+L^{-2(s-1)}+(h^2+L^{-2})L^{-r}.

   This bound also holds conditionally on past blocks.
   Take :math:`L=A\Delta^{-1/(s-1)}` for large fixed
   :math:`A`. The inequality :math:`r+2\ge2(s-1)`
   follows from :math:`s\le r\le4` and controls
   the final tail term. The null mean is then below a
   fixed threshold of order :math:`\Delta^2` in
   absolute value. The alternative remains separated
   by order :math:`h^2` because
   :math:`\mathbb EH^2\ge2\eta h^2`.

   The conditional second moment in each slot is
   at most a constant times
   :math:`\min(P^2,L^2)+h^2+1`. This follows by the
   Lipschitz bound after subtracting
   :math:`\psi_L(P)`. Independence across slots
   bounds the block second moment by a constant
   times the expectation of the square of this
   quantity. Since
   :math:`\min(P^4,L^4)\le L^{4-r}|P|^r`, the
   variance order is at most :math:`L^{4-r}`.
   The grouped median test needs order
   :math:`\Delta^{-4}L^{4-r}\log(1/\delta)`
   blocks. This gives the upper exponent.

   For the lower bound use the rare reset-tail
   construction of
   :prf:ref:`thm-small-reset-second-moment-width`:
   :math:`h=\Delta`,
   :math:`\ell=(b/h)^{1/(s-1)}`, :math:`p=h/\ell`,
   base reset law :math:`P_0`
   with masses :math:`p` at :math:`-\ell,\ell`,
   and signed perturbation
   :math:`q=p(\delta_\ell-\delta_0)`.
   Here :math:`b>0` is a sufficiently small fixed
   constant. The conditional centered reset moments
   obey the stated bound since :math:`p\ell^s=b`.
   At an alternative target site the
   reset law given sign :math:`S` is
   :math:`P_0+S q`, with latent mean
   :math:`hS`. Use independent resets given the sign,
   and independent reading errors equal to zero.
   Take the persistent offset to be independent
   of the sign, with masses
   :math:`p_C=b_C\ell^{-r}` at each of
   :math:`-\ell,\ell` and the rest at zero, common
   across hypotheses. Choosing small fixed
   :math:`b_C>0` meets the persistent moment bound.

   When both slots are targets, their absolute
   joint distribution differs from the null by
   the diagonal translation mixture of
   :math:`q\otimes q` over the persistent offset.
   For the central-offset contribution the
   perturbation masses are order :math:`p^2`
   at :math:`(0,0),(0,\ell),(\ell,0),(\ell,\ell)`.
   The first three points have null masses at
   least order :math:`1,p,p`, respectively.
   The last is also generated by persistent
   offset :math:`\ell` and two central reset
   errors, so its null mass is at least order
   :math:`p_C`. The noncentral-offset
   contributions perturb masses by
   :math:`O(p_Cp^2)` where the null support
   probabilities are at least order
   :math:`p_Cp^2`. There are a bounded number
   of possible atoms. The joint chi-squared
   divergence is therefore

   .. math::

      O(p^3+p^4/p_C+p_Cp^2)
      =O\!\left(h^{4+(4-r)/(s-1)}\right).

   Here :math:`p_C=O(p)` and :math:`p^4/p_C`
   dominates :math:`p^3` because :math:`r\ge s`.

   With one or zero target slots the joint laws
   agree because the sign mixture removes the
   linear perturbation. All first readings have
   the same marginal law, and repeats within
   a reset are identical. Conditional on the
   first observed reading at a site, the
   divergence of the second reading can depend
   on which mode is chosen. Drop the indicator
   of each mode choice and sum the expected
   nonnegative conditional divergences for the
   two possible modes. Each is bounded by
   the corresponding fixed two-slot joint
   divergence by the entropy chain rule.
   Independence across sites permits the
   same argument with interleaved choices.
   Thus the transcript divergence is at most
   order :math:`h^{4+(4-r)/(s-1)}` times the hard site
   cap. The binary testing lower bound and
   each used site's minimum charge give the
   stated cost.

When only reset variances are bounded, the exponent
is :math:`8-r`. At equal moment caps :math:`r=s`
it is :math:`3s/(s-1)`.

With normalized tail masses :math:`p=h^2` and
:math:`p_C=h^r`, the exact leading chi-squared
coefficients for :math:`s=2` and
:math:`r=2,3,4` are respectively :math:`4,1,1/2`.
Run :code:`python -m tools.risk_research.projected_reset_tail_alias`
to reproduce the absolute two-slot calculation.

A third reset with a persistent variance bound
-----------------------------------------------

.. prf:proposition:: A reference filter recovers the fourth-power order
   :label: prop-three-reset-persistent-filter

   If :math:`R\ge3` and a uniform bound on
   :math:`\mathbb E(C_1-C_2)^2` is available, then at
   fixed :math:`R=3` the minimax cost is of
   order :math:`(c_0+d+c)\Delta^{-4}\log(1/\delta)`.
   A three-reset fixed design with one reading
   per reset attains this order even if the
   reset errors themselves have only bounded
   conditional variances.

.. prf:proof::

   In the first reset acquire a reference reading
   at each of two sites and subtract their known
   reference responses. Difference these two readings
   to obtain :math:`P+E`, where :math:`P=C_1-C_2`
   and :math:`E` is centered given the site states
   with variance at most :math:`2u`.
   Retain the pair only when :math:`|P+E|\le B`.
   Choose :math:`B` from the bound on
   :math:`\mathbb E P^2` and on the reference errors
   so that the rejection probability is at most
   :math:`\eta/4`. Give a rejected pair score zero.
   For a retained pair use the two remaining slots
   for the same balanced target/reference assignments
   as in the preceding proof, without clipping.

   If :math:`|P|>2B`, retention requires
   :math:`|E|>|P|/2`, which has conditional
   probability at most :math:`8u/P^2`.
   Thus :math:`\mathbb E[P^4\mathbf 1_{\rm retained}]`
   is at most :math:`(2B)^4+8u\mathbb E P^2`.
   Future reset errors are independent of the
   first reference errors conditional on the site states.
   Consequently the retained pair product has
   uniformly bounded second moment, including
   the zero scores of rejected pairs.

   Retention may depend on the latent shape.
   Nevertheless, with :math:`H=h(Z_1-Z_2)`,
   the unconditional latent contribution after
   filtering satisfies

   .. math::

      \mathbb E[H^2\mathbf 1_{\rm retained}]
          \ge 2\eta h^2-4h^2\Pr(\text{reject})\ge\eta h^2.

   The two later balanced slots make this quantity
   the unconditional mean of the score. The
   point null gives zero expectation. The
   grouped median test gives the fourth-power
   upper bound.

   For the lower bound set the persistent and
   raw reading errors to zero and use independent
   Gaussian reset errors. Reference readings
   are uninformative and readings repeated in
   one reset are identical. The repeat-budget
   lower bound with a fixed cap of three
   informative resets gives the fourth-power
   order. The site cost lower bound charges
   at least one reset and reading per opened site.

Matched conditional moments across modes
----------------------------------------

A separate condition on reset errors can help even when the
persistent offset has no moment bound. Suppose the target
and reference errors in each potential reset slot have
equal conditional second moments at that site. If absolute
moments of order :math:`s>3` are bounded, also require
equal conditional third moments. These moment equalities
can hold without equality of the conditional noise laws.
Slots may have different common moments and these values
may depend on the latent site state.

.. prf:theorem:: Sharp two-reset rate under matched conditional moments
   :label: thm-two-reset-matched-noise-moments

   Let :math:`R=2` and let conditional centered errors
   have a uniformly bounded absolute moment of order
   :math:`2\le s\le4`. Under the mode-moment equalities
   just stated, allowing arbitrary persistent offsets,
   the minimax cost is of order

   .. math::

      (c_0+d+c)\Delta^{-3s/(s-1)}\log(1/\delta).

   The lower comparison admits adaptive mode selection
   and any reading cap per reset. The upper design
   uses one reading per reset.

.. prf:proof::

   First use independent pilot sites with one mixed
   target-reference difference at each site. These
   cancel the persistent effect and have mean
   :math:`\mu+h\mathbb EZ` after baseline adjustment.
   Their variances are uniformly bounded. A grouped
   median estimates this center to error at most
   :math:`b_1\Delta` with failure probability at most
   :math:`\delta/2`, using order
   :math:`\Delta^{-2}\log(1/\delta)` sites for a fixed
   small :math:`b_1>0`. The fresh test sites are
   independent of this pilot, conditional on its outcome.

   At each fresh site assign the modes independently
   in its two slots, both with probability one half.
   Write :math:`S_j=+1` for target and :math:`-1`
   for reference mode, and :math:`M_j=(1+S_j)/2`.
   Let :math:`Y_j` be the adjusted reading, subtracting
   the known baseline under reference. For the
   pilot center estimate :math:`\widehat\mu`, use

   .. math::

      4 S_1 S_2\left[
        \cos\!\left(t(Y_1-Y_2-(M_1-M_2)\widehat\mu)\right)-1
                          \right].

   The persistent offset cancels. Conditional on the
   site state and pilot, let :math:`X=\mu+hZ-\widehat\mu`
   and write :math:`f_j^T,f_j^R` for the conditional
   error characteristic functions at :math:`t`.
   Independence of slot errors and random modes gives
   the conditional score mean as the real part of

   .. math::

      (e^{itX} f_1^T-f_1^R)
        \overline{(e^{itX} f_2^T-f_2^R)}.

   By conditional centering and equal second moments,
   :math:`f_j^T-f_j^R=O(|t|^s)` when
   :math:`2\le s\le3`. The same bound uses matching
   third moments for :math:`3<s\le4`. Further,
   :math:`f_j^T=1+O(t^2)` uniformly.
   Expanding the product gives a leading nonnegative
   term of order :math:`|e^{itX}-1|^2` with coefficient
   bounded away from zero. The remainder is
   :math:`O(|t|^{s+1}|X|+|t|^{2s})`.
   On the good pilot event, :math:`|X|\le b_1\Delta`
   at the null, while under the alternative its second
   moment is at least :math:`\eta h^2` and
   :math:`|X|\le2h+b_1\Delta`. Choose
   :math:`t=b_2\Delta^{1/(s-1)}` for small fixed
   :math:`b_2>0`. Then :math:`|t|^s` is a small
   multiple of :math:`|t|\Delta`.
   Choosing :math:`b_1,b_2` small enough gives
   uniform mean separation of order :math:`t^2h^2`
   against a null threshold of order
   :math:`t^2\Delta^2`. Since
   :math:`(1-\cos y)^2\le C|y|^s`, the block
   variance is :math:`O(|t|^s)` by bounded
   conditional moments and bounded width.
   The grouped median bound therefore needs order
   :math:`\Delta^{-4}|t|^{s-4}\log(1/\delta)`
   sites, giving the claimed exponent including
   charged resources. The pilot cost is smaller.

   For a lower submodel put :math:`h=\Delta`,
   :math:`\ell=(b/h)^{1/(s-1)}` and :math:`p=h/\ell`
   with small fixed :math:`b>0`.
   Give a symmetric base law :math:`P` masses
   :math:`p` at :math:`\pm j\ell`,
   :math:`j=1,2,3,4`, and its remaining mass at
   zero. Write its second moment as :math:`v`.
   Choose a signed odd measure :math:`q` on
   :math:`\{\pm\ell,\pm2\ell\}` with first moment
   :math:`h` and third moment
   :math:`3hv-2h^3`. The two masses on the
   positive side solve a two-by-two linear system.
   As :math:`h\downarrow0` they are
   :math:`(2/3+o(1))p` and :math:`(-1/12+o(1))p`,
   so :math:`P\pm q` are probability laws for
   small :math:`h`. They have means
   :math:`\pm h`, common variance :math:`v-h^2`,
   and zero centered third moments. Define a symmetric
   law :math:`Q` by removing :math:`p^2/2` from
   each of the masses at :math:`\pm\ell`
   in :math:`P` and putting their sum at zero.
   It too has variance :math:`v-h^2` and zero
   third moment. All centered moments of order
   :math:`s` meet the cap by taking :math:`b`
   small, since :math:`p\ell^s=b`.

   At the point null both modes have reset law
   :math:`Q`. Under the alternative the target
   has law :math:`P+S q` given a symmetric latent
   sign :math:`S`, and the reference has law
   :math:`Q`. The target latent value is :math:`hS`,
   giving the specified matched error moments.
   All repeats within one reset are identical.
   Of the two-slot relative laws, the reference
   pair is unchanged. Each target-mode marginal
   differs from :math:`Q` by a perturbation of
   order :math:`p^2` supported at :math:`0,\pm\ell`.
   Its contribution to a difference law when
   the other slot is central is order
   :math:`p^2` at points with null mass at least
   order :math:`p`. When the other slot is a
   tail, the contribution is order :math:`p^3`
   at points with null mass at least order
   :math:`p^2`. With two target slots the sign
   also adds a translated difference of
   :math:`q\otimes q`, with masses
   :math:`O(p^2)` supported between
   :math:`-4\ell` and :math:`4\ell` on the lattice.
   The base law has null difference mass at
   least order :math:`p` at every such nonzero
   point, using one central and one tail
   draw. Its zero difference mass stays
   bounded away from zero. Thus each fixed
   relative experiment has chi-squared
   divergence :math:`O(p^3)`.

   Finally add an independent broad uniform
   persistent offset at every site. The
   coupling and adaptive entropy argument in
   :prf:ref:`thm-small-reset-second-moment-width`
   apply to these two-reset experiments. Here
   the largest reset support magnitude is
   :math:`4\ell`, which only changes the width
   of the required uniform offset by a constant
   factor. The divergence per opened site is
   :math:`O(p^3)`, so the same testing lower
   bound requires site order
   :math:`h^{-3s/(s-1)}\log(1/\delta)`.

Exact enumeration of this last difference law gives cubic
chi-squared coefficients :math:`1/4` with one target slot
and :math:`20737/20736` with two. Run
:code:`python -m tools.risk_research.projected_reset_tail_alias`
to reproduce both coefficients.
