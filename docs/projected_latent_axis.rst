Estimating an unknown latent axis from repeat readings
======================================================

Consider a value-only point cloud whose latent variation
is one-dimensional:

.. math::

   Y_{ir}=\mu+h Z_i u+\epsilon_{ir},\qquad
   \|u\|_2=1,\quad u\in\mathbb R^d.

The shape :math:`Z_i` is bounded with positive variance
floor as before, and the width :math:`h` is bounded.
Reading errors are independent, centered and independent
of the latent draws, with covariance operators bounded
above by a known multiple of the identity. The model
contains independent isotropic Gaussian errors at a fixed
positive variance. A site label identifies repetitions,
but the latent coordinate and axis are unknown. Set

.. math::

   \theta=h^2\operatorname{Var}(Z),\qquad
   S=\theta uu^\top,\qquad
   A=\sqrt\theta\,uu^\top.

The target :math:`A` combines width and axis. It is
unchanged by reversing the axis and is zero for a
point component. Use squared Frobenius loss and a
hard cap of :math:`N` readings with at most
:math:`M\ge2` readings per site.
Related principal-subspace estimation results for spiked
covariance observations are given by `Cai, Ma, and Wu`_.
Here the acquisition choices determine how much repeated
information is available at each site.

.. _Cai, Ma, and Wu: https://arxiv.org/abs/1211.1309

.. prf:theorem:: Adaptive minimax root-covariance risk for an unknown axis
   :label: thm-adaptive-latent-axis

   In this model the minimax expected loss has order

   .. math::

      \min\left\{1,\max\left(\frac dN,
                           \sqrt{\frac d{MN}}\right)\right\}.

   The upper bound uses only the covariance bound on
   reading errors. The lower bound permits arbitrary
   adaptive repeat selection in the Gaussian submodel.

.. prf:proof::

   For the lower bound use latent signs at each
   independently opened site, with vector location
   :math:`\pm h u`. For every fixed direction :math:`u`,
   the adaptive transcript relative entropy to the
   point model is bounded by
   :math:`C N\min(h^2,Mh^4)`, by the proof of
   :prf:ref:`thm-adaptive-repeat-budget-width`.
   In the Gaussian model the posterior sign depends
   only on the site's projections onto :math:`u`.
   Orthogonal coordinates contribute centered
   independent noise. Selection may depend on all
   coordinates, but the same sign martingale and
   conditional one-reading entropy bounds apply.

   For sufficiently large :math:`d`, choose at least
   :math:`\exp(c d)` unit vectors with pairwise
   absolute inner product at most one half. A greedy
   selection from the normalized sign vectors
   gives such a packing: the fraction with absolute
   inner product above one half with any fixed sign
   vector is at most :math:`2e^{-d/8}`. The target
   matrices at these directions have squared
   Frobenius separations at least :math:`3h^2/2`.
   Choose :math:`h^2` a sufficiently small multiple
   of the claimed rate. The entropy to the common
   point model is then at most a small fraction of
   the logarithm of the packing size. The multiple
   testing bound gives squared risk at least order
   :math:`h^2`. For bounded dimensions the scalar
   two-point lower bound suffices.

   For the upper bound normalize the known reading
   covariance bound to one. Fix a one-quarter net
   :math:`\mathcal N` of the unit sphere with size
   at most :math:`9^d`. At depth :math:`m\ge2` an
   independent two-site block gives a pair of vector
   batch differences :math:`D_1,D_2` from disjoint
   readings. For each :math:`v\in\mathcal N` form
   :math:`(v^\top D_1)(v^\top D_2)/2`.
   Its mean is :math:`v^\top S v` and its variance
   is at most :math:`C(\theta+1/m)^2`, uniformly
   over net directions. This is the same conditional
   product calculation as in the scalar model;
   the two batch errors are independent conditional
   on the shared latent difference. Only their
   projected second moments are needed.

   In a final sample of :math:`n` independent
   blocks with :math:`n\ge C_1 d`, estimate the
   net quadratic forms by grouped medians using
   :math:`g` groups, with :math:`g` a sufficiently
   large constant times :math:`d` and at least
   four. A group mean deviates by more than
   :math:`z(\theta+1/m)\sqrt{g/n}` with probability
   at most order :math:`z^{-2}` by Chebyshev's
   inequality. A median error requires at least
   half the groups to fail. A union bound over the
   net and integration of the resulting power
   tail give

   .. math::

      \mathbb E\max_{v\in\mathcal N}
      |\widehat q_v-v^\top S v|^2
            \lesssim (\theta+1/m)^2 d/n.

   Select a positive semidefinite rank-at-most-one
   matrix within the known variance cap that
   minimizes maximum discrepancy from
   :math:`\widehat q_v` over the net. A minimizer
   exists on this compact set, and one can take
   a measurable selection. Because :math:`S` is
   feasible, the estimator's net discrepancies
   from :math:`S` are bounded by twice the net
   errors. For symmetric matrices a one-quarter
   net bounds operator norm by twice the
   maximum absolute net quadratic form. Thus the
   rank-one estimate :math:`\widehat S` obeys the
   same expected squared operator bound.

   Write :math:`\widehat S=\widehat\theta
   \widehat u\widehat u^\top` and use
   :math:`\sqrt{\widehat\theta}\widehat u
   \widehat u^\top`, using zero at rank zero.
   If the operator error :math:`E` is at most
   :math:`\theta/2`, then the eigenvalue error
   is at most :math:`E` and projecting the
   estimated eigen-equation perpendicular to
   :math:`u` gives
   :math:`\sqrt{1-(u^\top\widehat u)^2}
   \le 2 E/\theta`. It follows that squared
   root-covariance error is at most
   :math:`C E^2/\theta`. When :math:`E`
   exceeds :math:`\theta/2`, the trace bounds
   give squared error at most :math:`C E`,
   which is also at most :math:`C' E^2/\theta`
   for positive :math:`\theta` in that case.
   These bounds also give order :math:`E`
   uniformly, including :math:`\theta=0`.
   At a fixed depth used for the final blocks,
   the conditional risk is consequently bounded
   by either of

   .. math::

      C(\theta+1/m)\sqrt{dm/N},
                \qquad C(\theta+1/m)^2dm/(N\theta).

   To select the depth, use the geometric pilot
   of :prf:ref:`thm-adaptive-latent-scale-estimation`
   with terminal depth
   :math:`\min(M,\lfloor\gamma N/d\rfloor)`.
   At depth :math:`m_j` take
   :math:`O(d+\log(N/(d m_j)))` independent
   pilot blocks, and threshold the largest
   grouped-median net form at a sufficiently
   small constant times :math:`1/m_j`.
   The net has a direction with squared
   projection onto :math:`u` bounded below.
   Uniform pilot errors on the net therefore
   test small versus large latent variance
   separated by fixed factors of :math:`1/m_j`,
   with error at most :math:`(d m_j/N)^2`.
   Geometric summation bounds their total reading
   cost by half the budget for small fixed
   :math:`\gamma`. The terminal depth ensures
   enough fresh blocks for the final net estimate.
   The scalar pilot proof now applies to the
   two conditional risk bounds with effective
   budget :math:`N/d`. A wrong early detection
   is charged against its squared small error
   probability, a late estimate against a
   missed first sufficient pilot, and the
   terminal small-width risk is
   :math:`O(\sqrt{d/(N m_J)})`.
   When :math:`N/d` is too small to support the
   grid, use the zero estimate. This yields the
   claimed upper bound.

A computationally simpler Gaussian estimator
--------------------------------------------

The net estimator establishes the rate under bounded
covariance. In the Gaussian reading model it can
be replaced by the leading nonnegative eigenpair
of the symmetric cross-covariance average

.. math::

   \frac1{4n}\sum_{i=1}^n
             (D_{i1}D_{i2}^\top+D_{i2}D_{i1}^\top).

For each unit vector its quadratic form is the
average of the same scalar cross-products.
Each centered product has sub-exponential scale
of order :math:`\theta+1/m`: conditional means
are bounded by order :math:`\sqrt\theta`
and each projected batch error is Gaussian with
variance of order :math:`1/m`. The product
moment bound follows from Cauchy--Schwarz on
moments of the two sub-Gaussian factors.
Bernstein's inequality and a union bound over
a one-quarter net give operator error of order

.. math::

   (\theta+1/m)\left[
      \sqrt{(d+x)/n}+(d+x)/n
     \right]

with failure probability at most :math:`2e^{-x}`.
With :math:`n\gtrsim d` the expected squared
operator bound is the same as for the robust
net estimator. The leading nonnegative eigenpair
has rank at most one and changes the operator
error by at most a constant factor by Weyl's
inequality. During the pilot one can threshold
the largest eigenvalue instead of computing net
medians. The rate then requires only forming a
:math:`d\times d` cross-covariance and finding
its largest eigenpair at each stage.

A trace pilot reduces acquisition at high dimension
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The Gaussian estimator admits a more selective pilot
than testing the largest eigenvalue at every depth.
Take the same batch differences and estimate the trace
of their cross-covariance. Its mean is :math:`\theta`.
The variance of a single trace block is bounded by

.. math::

   C\big(\theta^2+\theta/m+d/m^2\big).

Indeed, write each difference as the shared latent
vector :math:`H u` plus its independent batch noise.
The latent square contributes order :math:`\theta^2`,
the two mixed terms order :math:`\theta/m`, and the
noise inner product variance is the trace of the
product of the two noise covariance matrices.
This calculation itself uses only covariance bounds.

.. prf:proposition:: Minimax Gaussian axis risk with a trace pilot
   :label: prop-latent-axis-trace-pilot

   In the Gaussian submodel the risk order of
   :prf:ref:`thm-adaptive-latent-axis` is attained
   by a trace-only pilot and the leading nonnegative
   eigenpair estimator. For :math:`N` sufficiently
   large relative to :math:`d`, the pilot pays at
   most order :math:`N/d` raw readings, within the
   original hard budget.

.. prf:proof::

   Use depths :math:`m_j` doubling to terminal
   :math:`m_J=\min(M,\lfloor\gamma N/d\rfloor)`.
   At each nonterminal depth test latent variances
   separated by fixed factors of
   :math:`\sqrt d/m_j`. The trace variance bound
   gives the requisite constant-error tests with
   a constant number of independent blocks, and
   grouped medians give error
   :math:`(dm_j/N)^2` with
   :math:`O(1+\log(N/(dm_j)))` blocks.
   Geometric summation bounds the maximum pilot
   readings by order :math:`N/d` and leaves over
   half the full budget for small :math:`\gamma`.

   For the final covariance average, separate the
   scalar latent variance fluctuation, the two terms
   linear in the batch noises, and the pure noise
   cross-covariance. Their squared operator bounds
   are respectively of order
   :math:`\theta^2/n`, :math:`d\theta/(mn)` and
   :math:`d/(m^2n)`. The middle bound follows by
   expanding the squared norm of a sum of independent
   mean-zero noise vectors weighted by the latent
   differences. The last is the pure Gaussian
   spectral bound with :math:`n\gtrsim d`.
   At selected depth :math:`m`, the root-covariance
   risk is therefore at most either of

   .. math::

      C\left(\theta\sqrt{m/N}+
            \sqrt{d\theta/N}+\sqrt{d/(Nm)}\right),
      \quad
      C\left(\theta m/N+d/N+d/(Nm\theta)\right),

   with the second bound for positive
   :math:`\theta`. At a matched pilot depth with
   :math:`\theta\asymp\sqrt d/m`, the second
   bound is order :math:`d/N`.

   Whenever :math:`\theta\le C'\sqrt d/m`,
   these two bounds imply risk at most order
   :math:`r_m=\max(d/N,\sqrt{d/(Nm)})`.
   Use the first when :math:`\theta\le r_m`,
   and the second otherwise. Hence early pilot
   errors at such depths sum to risk of order
   :math:`d/N`: their probabilities are bounded
   by :math:`(dm/N)^2` and :math:`m\le\gamma N/d`.
   A late selection requires a missed first
   sufficient pilot. At any later depth, the
   second risk bound is at most
   :math:`C(\theta/d+d/N)` by the depth cap.
   The first sufficient depth :math:`m_*`
   satisfies :math:`\theta\le C'\sqrt d/m_*`,
   including the first depth by bounded width.
   Multiplication by its miss probability
   yields order at most :math:`d/N`.
   At small widths below the terminal threshold
   the bound is :math:`r_{m_J}`, which gives the
   stated minimax rate.

Predetermined depths for the Gaussian axis model
------------------------------------------------

A predetermined schedule can estimate the axis on one
set of sites and the scale on another. The acquisition
depths in both sets are fixed, even though the projection
used to analyze the second set is learned from the first.

.. prf:theorem:: Gaussian axis risk for predetermined acquisition
   :label: thm-nonadaptive-latent-axis

   In the isotropic Gaussian reading model with fixed
   positive variance bound, and shape variance floor
   :math:`\eta<1`, the minimax squared Frobenius risk
   of the root-covariance target under predetermined
   schedules is of order

   .. math::

      \min\left\{1,\max\left(
          \frac dN,\sqrt{\frac d{MN}},
                  \frac{\log(1+\min(M,N))}{N}
                           \right)\right\}.

   The lower comparison also permits an independent
   randomized schedule. The last term comes from
   estimating the unknown latent variance across
   scales, including when the axis is fixed.

.. prf:proof::

   The adaptive lower bound already gives the first
   two terms. In a known-axis Gaussian submodel the
   orthogonal coordinates do not contain information
   about the scalar scale. The predetermined scalar
   lower bound of
   :prf:ref:`thm-nonadaptive-latent-scale-estimation`
   supplies the logarithmic term.

   For the upper bound, use a fixed fraction of the
   budget to estimate direction with common depth of
   order
   :math:`\min(M,N/(d+\log(2+N)))`, rounded
   to an allowed integer with sufficiently small
   proportionality constant. Take depth at least
   two. In the regime where this cannot support
   order :math:`d+\log(2+N)` independent blocks,
   the stated risk is bounded below by a positive
   constant and the zero estimate suffices.
   Denote the actual depth by :math:`m`
   and number of blocks by :math:`n\asymp N/m`.

   The covariance average equals its random
   empirical latent spike plus the mixed and
   pure noise terms. The empirical spike is
   :math:`\overline{H^2}uu^\top/2`, where
   :math:`H` is the latent difference between
   two sites. Since :math:`H^2\le C\theta`,
   concentration of its bounded mean gives
   empirical spike at least :math:`\theta/2`
   except with probability :math:`e^{-c n}`.
   The leading eigenvector :math:`\widehat u`
   has scaled angular risk bounded by

   .. math::

      \theta\,\mathbb E[1-(u^\top\widehat u)^2]
      \ \lesssim\
        \min\left\{\theta,\,
                \frac dN+\frac{d}{Nm\theta}
                  +\theta e^{-c n}\right\}.

   Indeed the mixed terms have squared operator
   bound of order :math:`d\theta/N` and the
   pure Gaussian noise term of order
   :math:`d/(Nm)`. On the empirical-spike event,
   projecting the leading eigen-equation
   bounds the angular loss by squared operator
   perturbation divided by :math:`\theta^2`,
   with the trivial bound used for larger
   deviations. The complementary event costs
   at most :math:`\theta`. The displayed
   bound is at most order
   :math:`\max(d/N,\sqrt{d/(Nm)},N^{-1})`
   uniformly in :math:`\theta`, by separating
   :math:`\theta\le\sqrt{d/(Nm)}` from larger
   values and choosing enough blocks to bound
   the exponential term. If :math:`m` is
   capped by :math:`M` this gives the claimed
   directional rate. Otherwise the middle term
   is of order
   :math:`\sqrt{d(d+\log(2+N))}/N`.
   It is bounded by the desired rate: for
   :math:`d\ge\log(2+N)` use :math:`d/N`,
   and when :math:`d<\log(2+N)` a nonbinding
   :math:`M` here is at least order
   :math:`N/\log(2+N)`, so its logarithmic
   term is of order :math:`(\log N)/N`.

   Use the rest of the budget for the scalar
   predetermined pilot and final samples of
   :prf:ref:`thm-nonadaptive-latent-scale-estimation`,
   acquired as full vectors at predetermined depths.
   Project these independent readings onto
   :math:`\widehat u`. Conditional on the direction
   estimate, the projected model has root-variance
   scale :math:`\sqrt\theta |u^\top\widehat u|`,
   bounded width and the same normalized shape
   variance floor. Its scalar estimate
   :math:`\widehat s` has the stated scalar
   predetermined risk. The difference between
   the original and projected scales squared
   is bounded by
   :math:`\theta(1-(u^\top\widehat u)^2)`.
   Also
   :math:`\|uu^\top-\widehat u\widehat u^\top\|_F^2
   =2(1-(u^\top\widehat u)^2)`.
   The matrix estimate
   :math:`\widehat s\widehat u\widehat u^\top`
   therefore has risk bounded by a constant times
   the sum of the scalar and directional risks.

A finite-budget Gaussian comparison
-----------------------------------

The following example compares the trace pilot with a
common fixed depth of order :math:`(N/d)^{1/3}`.
The shape has mass one half at the outer points
:math:`\{-1,1\}` and the rest at zero. Gaussian
reading noise has unit covariance. Each method
uses at most 16,384 readings and 128 readings per
site, including all pilot charges. The direction
is unknown to the estimators. The trace threshold
was selected in an exploratory pass and then
evaluated with an independent seed.

.. list-table:: Mean squared root-covariance error over 96 trials
   :header-rows: 1

   * - Dimension
     - Width
     - Trace pilot
     - Common depth
   * - 8
     - 0
     - 0.01524
     - 0.01943
   * - 8
     - 0.16
     - 0.01534
     - 0.02092
   * - 8
     - 0.64
     - 0.00397
     - 0.00360
   * - 24
     - 0
     - 0.03591
     - 0.04782
   * - 24
     - 0.16
     - 0.04307
     - 0.05461
   * - 24
     - 0.64
     - 0.01557
     - 0.01221

The pilot selected median depth 32 except for the
largest width in dimension eight, where it selected
16. It reduced error at the point and narrow
component in this comparison. At the widest
component the common design's shallower depth and
larger number of distinct sites gave lower error.
Run :code:`python -m tools.risk_research.projected_latent_axis_demo`
with NumPy installed to reproduce the table at
evaluation seed 628131.

Several directions of comparable width
--------------------------------------

Let the centered latent covariance :math:`S` have rank
at most :math:`r` with :math:`1\le r\le d/2`.
If its largest eigenvalue is :math:`\theta>0`,
assume every positive eigenvalue is at least
:math:`\theta/\kappa` for fixed known :math:`\kappa`.
The largest eigenvalue is bounded. Each directional
latent fourth central moment is bounded by a constant
times its squared projected variance. The target is
:math:`S^{1/2}` under squared Frobenius loss.
The class contains independent symmetric signs along
any :math:`r`-subspace. Reading noise assumptions
are as in the axis model.

.. prf:theorem:: Adaptive root-covariance risk for comparable widths
   :label: thm-adaptive-comparable-subspace

   With hard reading budget :math:`N` and repeat
   cap :math:`M\ge2` the minimax risk has order

   .. math::

      r\min\left\{1,\max\left(\frac dN,
                             \sqrt{\frac d{MN}}\right)\right\}.

   The upper result uses bounded reading covariance
   only, and the Gaussian lower result permits
   adaptive allocation.

.. prf:proof::

   For the lower bound take latent site values
   :math:`hUZ` with :math:`U` an orthonormal basis
   for an :math:`r`-subspace and :math:`Z` a vector
   of independent symmetric signs. In the Gaussian
   submodel, conditional predictions along the
   columns of a fixed :math:`U` factor across sign
   coordinates given the full acquisition history.
   Orthogonal observations carry independent noise.
   Applying the adaptive repeat entropy argument
   to the :math:`r` sign martingales bounds transcript
   divergence to the point model by
   :math:`C r N\min(h^2,Mh^4)`.

   Pack graph subspaces using sign matrices of size
   :math:`(d-r)\times r` normalized by
   :math:`\sqrt{d-r}`. A fixed positive fraction
   have bounded operator norm by Hoeffding's
   inequality and nets in the two spheres.
   A greedy Hamming packing of those matrices gives
   :math:`\exp(c r(d-r))` elements with squared
   Frobenius separation of order :math:`r`.
   For graph matrices :math:`B_1,B_2` the map
   :math:`[-B_2,I]` has bounded operator norm and
   annihilates the second graph. Its product with
   the orthonormal basis
   :math:`\binom{I}{B_1}(I+B_1^\top B_1)^{-1/2}`
   has Frobenius norm at least a constant times
   :math:`\|B_1-B_2\|_F`. Thus the orthogonal
   projectors also have squared separation of order
   :math:`r`. Choose :math:`h^2` a sufficiently small
   multiple of :math:`\min(1,\max(d/N,\sqrt{d/(MN)}))`.
   As :math:`d-r\ge d/2`, the entropy bound is at
   most a small fraction of the packing logarithm.
   The multiple testing lower bound gives
   squared root-covariance risk of order :math:`r h^2`.
   For bounded dimensions a scalar two-point bound
   suffices.

   The directional block variance bound
   :math:`C(\theta+1/m)^2` follows from the
   assumed directional fourth moments of the
   latent vector. Use the same spectral-scale
   pilot, and at the selected depth fit a
   positive semidefinite rank-at-most-:math:`r`
   matrix :math:`\widetilde S` by the final net
   discrepancy minimization. If its leading
   eigenvalue is :math:`\widetilde\theta`, discard
   all eigenvalues less than
   :math:`\widetilde\theta/(2\kappa)` and take
   the positive square root of the result.

   When its pre-threshold operator error
   :math:`E` is sufficiently small relative to
   :math:`\theta/\kappa`, Weyl's inequality
   shows that the threshold keeps the correct
   rank and changes the operator error by at
   most a factor two. The two positive spectra
   are then bounded below by a multiple of
   :math:`\theta`. With spectra
   :math:`\lambda_i,\widehat\lambda_j` and
   orthonormal eigenvectors
   :math:`u_i,\widehat u_j`, the squared
   Frobenius difference of the roots equals

   .. math::

      \sum_{i,j}
       (\sqrt{\lambda_i}-\sqrt{\widehat\lambda_j})^2
                             |u_i^\top\widehat u_j|^2.

   Unless both eigenvalues are zero, the scalar
   squared difference is bounded by order
   :math:`(\lambda_i-\widehat\lambda_j)^2/\theta`.
   The resulting matrix bound is order
   :math:`rE^2/\theta` since the covariance
   difference has rank at most :math:`2r`.
   This is also order at most :math:`rE` in
   the small-error case. In the large-error
   case the trace bound is order :math:`rE`,
   also at most order :math:`rE^2/\theta`
   when :math:`\theta>0`. At rank zero the
   trace bound suffices. Thus the conditional
   risk bounds and the geometric pilot analysis
   of the axis theorem apply with an additional
   factor :math:`r`.

The comparable-width condition is used in the rank
threshold and the square-root perturbation estimate.
Separated positive widths can require distinct
repeat depths and are a separate design problem.

Retaining signal at separated widths
------------------------------------

A subspace used to project a point cloud can be
evaluated by the latent variance that the projection
discards. Let :math:`S` have arbitrary positive
eigenvalues with rank at most :math:`r\le d/2` and
bounded operator norm. For an orthogonal projector
:math:`\widehat P` of rank at most :math:`r` use loss
:math:`\operatorname{tr}(S(I-\widehat P))`.
Assume the latent centered projections are sub-Gaussian
with norms bounded by constants times their standard
deviations. Also assume the independent reading errors
are uniformly sub-Gaussian in all unit directions.
There is no comparability constraint on the nonzero
latent widths.

.. prf:proposition:: Fixed-depth signal-retention guarantee
   :label: prop-separated-width-projection-risk

   With hard reading budget :math:`N` and repeat
   cap :math:`M`, a fixed depth with the cross-covariance
   estimator has risk at most order

   .. math::

      r\min\left\{1,\max\left(
             \frac{d+\log(2+N)}{N},
             \sqrt{\frac{d+\log(2+N)}{MN}}\right)\right\}.

   If the class includes the isotropic sign subspace
   and Gaussian reading submodel of
   :prf:ref:`thm-adaptive-comparable-subspace`,
   the minimax risk even under adaptive acquisition
   is at least order

   .. math::

      r\min\left\{1,\max\left(
                       \frac dN,\sqrt{\frac d{MN}}\right)\right\}.

   In particular the fixed-depth order is sharp when
   :math:`d\ge\log(2+N)`.

.. prf:proof::

   For the upper bound take depth of order
   :math:`\min(M,N/(d+\log(2+N)))` with
   a small fixed proportionality constant, at
   least two when the budget is large enough.
   If the budget is too small use a fixed
   projector and the trivial loss bound
   :math:`\operatorname{tr}(S)\le Cr`.
   Let :math:`m` be the selected depth and
   :math:`n\asymp N/m` the number of independent
   split-batch blocks. Normalize the sub-Gaussian
   reading bound so the batch variance scale is
   :math:`b=1/m`. Set :math:`D=S+bI`.

   For a unit vector :math:`v`, the batch
   differences projected on :math:`D^{-1/2}v`
   are uniformly sub-Gaussian. The latent
   projected variance is bounded by one
   from the :math:`S` contribution to :math:`D`,
   and the independent batch error variance
   scale is bounded by one from the
   :math:`bI` contribution. Their product
   therefore has a uniformly bounded
   sub-exponential scale. The expected
   symmetrized block covariance is :math:`S`.
   Bernstein's inequality and a unit-sphere
   net give, with failure probability at
   most order :math:`N^{-2}`,

   .. math::

      \|D^{-1/2}(\widehat S-S)D^{-1/2}\|_{\rm op}
      \le C\sqrt{(d+\log(2+N))/n}
      =:\varepsilon\le1/2.

   The net in this concentration proof is used
   only for analysis. The implementation
   forms the ordinary symmetrized
   cross-covariance matrix :math:`\widehat S`.
   The concentration event gives the
   matrix inequalities

   .. math::

      (1-\varepsilon)S-\varepsilon b I
      \preceq\widehat S
      \preceq(1+\varepsilon)S+\varepsilon b I .

   Because :math:`S` has rank at most :math:`r`,
   the :math:`(r+1)`-st largest eigenvalue
   of :math:`\widehat S` is at most
   :math:`\varepsilon b`. Take
   :math:`\widehat P` to project onto its
   first :math:`r` eigenvectors.
   Compressing the lower inequality to the
   orthogonal complement bounds the
   compression of :math:`S` by
   :math:`2\varepsilon b/(1-\varepsilon)`
   in operator norm. That compression has
   rank at most :math:`r`, and its trace
   is the signal-retention loss. Bounding
   this by order :math:`r\varepsilon b`
   and charging the complement's probability
   at the trivial loss bound proves the rate.

   For the lower bound take the equal-eigenvalue
   alternatives :math:`S=h^2P` on an
   :math:`r`-subspace from the comparable-width
   proof. One may require an estimated rank
   exactly :math:`r` by completing any
   smaller output subspace. Then

   .. math::

      \operatorname{tr}(S(I-\widehat P))
           =\frac{h^2}{2}\|P-\widehat P\|_F^2.

   The same subspace packing and adaptive
   transcript entropy give the lower rate.
