Optimality bounds for fractional batch designs
==============================================

The fractional relaxation in :doc:`fractional_batch_designs`
gives an integer lower bound if it can be solved. The
following bound uses just a proposed fractional design and
a covariance mixture, and does not require an exact
fractional optimizer.

Use the notation of that section, including the positive
oracle risks used to normalize the vertex covariances. Let
:math:`x` be any full-rank design, :math:`\lambda` any vertex
mixture, and define

.. math::

   P=P_x(\lambda),\qquad
   j=\operatorname{tr}(GP^{-1}),\qquad M=P^{-1}GP^{-1},\qquad
   s=B\max_a\operatorname{tr}(M D_a(\lambda)).

The lower bound for the fractional and integer optima is

.. math::

   R_{\mathrm{frac}}\ge \frac{j^2}{s}.

For any full-rank competing fractional design, put
:math:`Q=P_y(\lambda)`. Frobenius Cauchy--Schwarz applied
to :math:`Q^{-1/2}G^{1/2}` and
:math:`Q^{1/2}P^{-1}G^{1/2}` gives

.. math::

   j^2\le \operatorname{tr}(GQ^{-1})
          \operatorname{tr}(P^{-1}GP^{-1}Q)
       \le \operatorname{tr}(GQ^{-1})\,s .

The second inequality follows because
:math:`Q/B` is a convex combination of the
:math:`D_a(\lambda)`. A singular design has infinite risk,
so it satisfies the lower bound as well. The value of
:math:`s` is at least :math:`j` because averaging the
same sensitivities with the weights :math:`x_a` gives
:math:`j`.

An upper bound comes from the fixed weights obtained by
generalized least squares at the chosen mixture. Evaluate
their relative risk at every vertex and let :math:`U` be
the largest. These weights are feasible for :math:`x`,
so :math:`R_{\mathrm{frac}}\le R(x)\le U`.
If :math:`s=j=U`, the two bounds certify that
:math:`x` is an exact fractional optimizer.

Rounding and continuous-site certificates
-----------------------------------------

If the support of :math:`x` has total batch cost
:math:`D<B`, the rounding rule in
:doc:`fractional_batch_designs` gives counts
:math:`\widehat n_a\ge\alpha n_a` with
:math:`\alpha=1-D/B`. Using the same weights on the
action means is still unbiased. Their covariance at each
vertex is at most :math:` 1/\alpha` times its fractional value
in positive semidefinite order. Thus the integer optimum lies
between :math:`j^2/s` and :math:`U/\alpha` without a second
optimization over weights. Evaluating those weights at the
actual integer counts can sharpen the upper bound.

If site choices are continuous, the maximum in
:math:`s` can be replaced by a safe upper bound. Under the
grid assumptions of :doc:`fractional_batch_designs`, let
:math:`s_{\mathrm{grid}}` be the maximum computed on the grid
and :math:`\eta` the bound on the accumulated information
error. For a continuous action and its nearest grid action,
the change of :math:`B\operatorname{tr}(M D_a)` in
absolute value is at most
:math:`\eta\operatorname{tr}(M)`, since :math:`M\succeq0`.
Then :math:`j^2/(s_{\mathrm{grid}}+\eta\operatorname{tr}(M))`
is a valid lower bound for the problem with continuous site choices.

The replay gives an exact fractional certificate for a
linear design and brackets the integer optimum. An exhaustive
integer search in the example verifies the bracket. Swapping
the two endpoints takes one covariance vertex to the other and
preserves the oracle risk. The replay uses prediction risk units,
which differ from the oracle ratios by that common scale.

.. code-block:: console

   python -m tools.risk_research.fractional_batch_certificates_demo
