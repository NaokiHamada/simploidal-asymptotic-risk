Repeated labels with unobserved site reliability
================================================

Even at the same observed coordinate, some sites can be much
harder to label than others. Suppose each site has an unobserved
proxy reliability :math:`A\in[a,1]`, with known :math:`0<a<1`.
The distribution of :math:`A` may depend on whether the site
is omitted. Conditional on that site and its observed branch,
independent signed matches between proxy labels and the branch
have mean :math:`T=A` if the site is retained and :math:`T=-A`
if it is omitted. This replaces the common reliability at a
coordinate in :doc:`calibrating_position_dependent_labels`.

A site with :math:`H` labels identifies moments of :math:`T`
through degree :math:`H` at the population level. Indeed,
for :math:`k\le H` the product of :math:`k` distinct signed
matches has conditional expectation :math:`T^k`. Conversely,
given :math:`T=t`, any ordered sequence of :math:`H` signed
labels with :math:`j` positive entries has probability
:math:`2^{-H}(1+t)^j(1-t)^{H-j}`, a polynomial of degree
at most :math:`H`. Thus equality of all those moments is
exactly equality of the H-label laws. The model permits
uniform observed branch labels independent of :math:`T`;
the true branch can be obtained by flipping the observed
branch when :math:`T<0`. This realizes the moment aliases
below as full observation aliases for the chart model.

Exact testing obstruction at finite label depth
-----------------------------------------------

.. prf:proposition:: Largest omitted mass hidden by a retained proxy law
   :label: prop-heterogeneous-label-null-alias

   For :math:`H\ge1`, put :math:`c=(1+3a)/(1-a)`. Among all
   laws of :math:`T` on :math:`[-1,-a]\cup[a,1]` with the
   same first :math:`H` moments as a law on :math:`[a,1]`,
   the largest possible omitted mass, allowing the null law
   to vary, is

   .. math::

      \rho_H(a)=\frac{2}{1+T_H(c)},

   where :math:`T_H` is the Chebyshev polynomial of degree
   :math:`H`. This is also the largest possible exact alias
   at depth :math:`H` in the signed label model.

.. prf:proof::

   Map :math:`[a,1]` to :math:`[-1,1]` by the increasing
   affine function :math:`z(t)=(2t-1-a)/(1-a)`. Then
   :math:`z(-a)=-c`. The polynomial

   .. math::

      P(t)=\frac{1+(-1)^H T_H(z(t))}{1+T_H(c)}

   lies between zero and :math:`\rho_H(a)` on the retained
   interval and is at least one on the omitted interval,
   by monotone Chebyshev growth outside :math:`[-1,1]`.
   Equality of the expectations of :math:`P` bounds the
   omitted fraction by :math:`\rho_H(a)`.

   For attainment, use the Chebyshev interpolation construction
   of :prf:ref:`thm-chebyshev-omitted-mass` on the affinely
   rescaled retained interval. The :math:`H+1` extremal
   nodes represent evaluation at :math:`t=-a` by a signed
   discrete measure :math:`\sigma` on :math:`[a,1]` with
   total mass one and total variation :math:`T_H(c)`. The
   coefficient signs alternate along the nodes and match
   the signs of :math:`(-1)^HT_H(z(t))` there. Interpolation
   gives both identities. Let :math:`C=\sigma^+([a,1])`.
   The distributions :math:`\sigma^+/C` and
   :math:`(\delta_{-a}+\sigma^-)/C` are probabilities with
   identical moments through degree :math:`H`, by the
   evaluation identity. The latter has omitted mass
   :math:`1/C=2/(1+T_H(c))`.

Since full arrays of :math:`H` labels can be preassigned to
independent sites, an exact alias precludes validation at the
stated fraction even if the number of sites is unbounded or
the procedure chooses new sites and repeats adaptively under
that per-site cap. For small :math:`a` and small target omission
:math:`\varepsilon`, the smallest depth avoiding this exact-law
obstruction is of order
:math:`a^{-1/2}\log(1/\varepsilon)`. This follows from
:math:`T_H(c)=\cosh(H\operatorname{arcosh}c)` and
:math:`\operatorname{arcosh}c\asymp\sqrt a`.

For a finite-sample certificate above that alias, write the
witness :math:`P(t)=\sum_{k=0}^H b_k t^k` and estimate it
at each site by replacing :math:`t^k` with the product of
its first :math:`k` signed labels. The expectation is unchanged,
and its absolute value is at most :math:`B=\sum_k|b_k|`.
Thus a threshold between :math:`\rho_H(a)` and
:math:`\varepsilon` at :math:`N` independent sites has both
errors small when :math:`N` is at least a constant times
:math:`B^2/(\varepsilon-\rho_H(a))^2`. This bound addresses
sampling error separately from the exact alias and can be
expensive when the polynomial has large coefficients.

Finite-sample testing from the count distribution
-------------------------------------------------

The number of positive labels within a site is sufficient
for the exchangeable H-label law. Its distribution lies in a
compact convex set of binomial mixtures. Let :math:`\mathcal P_0`
be the set under a retained law, and :math:`\mathcal P_1` the
set under a law with omission at least :math:`\varepsilon`.
Write :math:`v(t)` for the vector of the binomial count law
with depth :math:`H` and success probability :math:`(1+t)/2`.
For a vector :math:`p` in :math:`\mathcal P_0` all its mass
is mixed from :math:`v(t)` on the positive interval. For a
vector :math:`q` in :math:`\mathcal P_1` at least fraction
:math:`\varepsilon` of its mixing law lies on the negative
interval. Define the maximum Hellinger affinity

.. math::

   A_* = \max_{p\in\mathcal P_0,\ q\in\mathcal P_1}
                                \sum_{j=0}^H\sqrt{p_jq_j}.

The two sets intersect exactly for
:math:`\varepsilon\le\rho_H(a)`. Otherwise :math:`A_*<1`.
The finite-alphabet convex test of `Goldenshluger, Juditsky and Nemirovski`_
applied here gives a test for :math:`N` independent sites with
each error at most :math:`A_*^N`. Conversely, every such test
has its larger error at least

.. math::

   \frac{1-\sqrt{1-A_*^{2N}}}{2}.

To see the upper bound, take a maximizing pair :math:`p_*,q_*`.
Its coordinates are positive. In fact, a null count distribution
with a zero coordinate would have to be concentrated on
:math:`H`. Every alternative gives positive mass to at least
one other count. Mixing the null with an interior binomial law
then increases the affinity at order the square root of the
mixing weight, dominating any decrease of order the weight.
With a positive null vector, the same argument gives positivity
of the maximizing alternative vector. Let
:math:`r_j=\sqrt{q_{*,j}/p_{*,j}}`. The first-order optimality
conditions for the concave affinity give

.. math::

   \sup_{p\in\mathcal P_0}\sum_j p_j r_j\le A_*,\qquad
   \sup_{q\in\mathcal P_1}\sum_j q_j/r_j\le A_*.

Reject if the product of the :math:`r_j` factors for the
observed counts exceeds one. Independence and Markov's
inequality give the claimed errors. The lower bound follows
by testing the maximizing pair and using the bound on total
variation by its product affinity. The affinity maximum can
be taken at an alternative with exactly mass :math:`\varepsilon`
on the negative interval. Given a maximizing pair, mixing
the alternative with the maximizing null to reach that mass
cannot decrease affinity by concavity.

A feasible positive detector :math:`r` can also be certified
without knowing the exact maximizing pair. Let
:math:`L_0=\sup_{a\le t\le1} v(t)^\top r`, and define
:math:`M_+` and :math:`M_-` by maximizing
:math:`v(t)^\top(1/r)` on the positive and the negative
interval, respectively. Set
:math:`L_1=\max(M_-,(1-\varepsilon)M_++\varepsilon M_-)`.
Scaling the detector by :math:`\sqrt{L_1/L_0}` gives each
error at most :math:`(L_0L_1)^{N/2}`. The continuous
maxima are univariate polynomial maxima. They can be
bounded by rational Bernstein subdivision even when the
detector comes from a discretized affinity optimization.

Estimating a fraction without a null support restriction
--------------------------------------------------------

Let :math:`E_H(a)` be the best sup-norm error of a polynomial
of degree at most :math:`H` approximating the sign function
on :math:`K=[-1,-a]\cup[a,1]`. The largest difference in
omitted masses between any two laws on :math:`K` with equal
H-label distributions is exactly :math:`E_H(a)`. Since
omission is :math:`(1-\operatorname{sgn}T)/2`, the bound
follows by removing any matched polynomial. To attain it,
apply Hahn--Banach and the representation of continuous
linear functionals on :math:`C(K)` by signed measures to
the distance from the sign function to the polynomials.
There is an annihilating signed measure with variation one
integrating the sign to :math:`E_H(a)`. Its positive and
negative masses are one half because it annihilates the
constant polynomial. Twice the two parts are the desired
probability laws.

The sign approximation literature gives its detailed asymptotic
behavior. See `Eremenko and Yuditskii`_. At small gap size
:math:`a\le1/2`, the repeat depth to make this diameter at
most a small :math:`\varepsilon` is of order
:math:`a^{-1}\log(1/\varepsilon)`. The upper bound is the
polynomial approximation result in `Gilyen's thesis`_,
Lemma 3.2.2. For a matching order lower bound, symmetrize an
approximant to be odd, write it as :math:`tq(t^2)`, and use
:math:`Q(x)=1-xq(x)^2`. It has degree at most :math:`H`,
:math:`Q(0)=1`, and sup norm on :math:`[a^2,1]` at most
:math:`3E_H(a)`. Chebyshev extremality for this exterior point
gives a lower bound for that norm of
:math:`1/T_H((1+a^2)/(1-a^2))`. Here the inverse hyperbolic
cosine of the argument is of order :math:`a`, giving the
claimed depth. The sharp null-specific cap is smaller than
the cap for this unrestricted identification diameter.

Replaying the finite-depth alias
--------------------------------

.. code-block:: console

   python -m tools.risk_research.heterogeneous_proxy_reliability_demo

At reliability gap :math:`a=1/5` and repeat depth three, the
interpolation alias has omission :math:`2/27`. For ordered
label patterns with zero, one, two and three positive labels,
the per-pattern probabilities are respectively
:math:`9/250,43/750,29/250,111/250` under both distributions.
The script verifies these identities in rational arithmetic.

The replay also compares the exact null-specific alias with
a grid approximation to the unrestricted diameter. At
:math:`a=0.2` and depth seven, the null alias is about
0.000397 and the unrestricted approximation about 0.132.
The approximation uses a discrete minimax problem, while the
null alias is evaluated from the exact formula.

The finite-sample count detector has a separate replay.

.. code-block:: console

   python -m tools.risk_research.heterogeneous_label_count_test_demo

It optimizes the affinity on a grid of site means, then converts
the proposed detector to rational numbers. Exact Bernstein
subdivision bounds the detector over both continuous intervals.
For example, at :math:`a=0.2` and omission 0.1, the certificate
needs 175,450 sites with depth three and 14,802 sites with depth
five to obtain each error at most 0.05. Omissions of 0.2 reduce
these certified counts to 10,500 and 2,202, respectively. These
are sufficient counts for the computed detectors. The rational
certificate is valid across the full intervals.

.. _Eremenko and Yuditskii: https://arxiv.org/abs/math/0604324
.. _Gilyen's thesis: https://ir.cwi.nl/pub/28678/Thesis_A_Gilyen.pdf#page=81
.. _Goldenshluger, Juditsky and Nemirovski: https://arxiv.org/abs/1311.6765
