Calibrating covariance intervals with Gaussian pilot pairs
==========================================================

A covariance interval can be estimated from pilot readings before
choosing the interpolation coordinates. The guarantee below uses
fresh errors for the final fit and allows the design to depend on
the pilots.

.. prf:proposition:: Finite Gaussian covariance interval
   :label: prop-gaussian-covariance-pilot-interval

   Let :math:`\Sigma\succ0` be a common covariance for vectors
   of :math:`n` readings. For each of :math:`m` independent
   pairs, collect two independent Gaussian vectors with this
   covariance and the same mean within the pair. The means
   may differ between pairs. Set :math:`X_j` to the
   difference divided by :math:`\sqrt2` and
   :math:`S=m^{-1}\sum_{j=1}^m X_jX_j^\top`.
   For :math:`0<\eta,\alpha<1`, suppose

   .. math::

      m\ge \frac{32}{\eta^2}
      \left(n\log 9+\log\frac{2}{\alpha}\right).

   Then with probability at least :math:`1-\alpha` the
   covariance lies in the interval

   .. math::

      (1-\eta)D\preccurlyeq\Sigma\preccurlyeq(1+\eta)D,
      \qquad D=\frac{S}{1-\eta^2}.

   In particular :math:`D` is positive definite on this event.

.. prf:proof::

   The pair differences are independent :math:`N(0,\Sigma)`
   vectors. For a fixed unit vector :math:`v`,
   :math:`m v^\top\Sigma^{-1/2}S\Sigma^{-1/2}v`
   has the chi-square law with :math:`m` degrees of freedom.
   The moment-generating function and Chernoff's bound give

   .. math::

      \Pr(|\chi_m^2/m-1|>t)\le 2e^{-mt^2/8},
      \qquad 0<t<1.

   For example, the upper-tail rate
   :math:`t-\log(1+t)` is at least :math:`t^2/4`
   and the lower-tail rate :math:`-t-\log(1-t)`
   is at least :math:`t^2/2`.
   Take a :math:`1/4`-net of the unit sphere with at most
   :math:`9^n` points. Such a net is obtained from a maximal
   separated set, by comparing the volumes of the disjoint
   radius-:math:`1/8` balls with the ball of radius :math:`9/8`.
   For a symmetric matrix :math:`C`, its operator norm is at
   most twice the largest absolute quadratic form on the net.
   Indeed, for a unit vector :math:`x` and a net point
   :math:`v` within :math:`1/4`, the difference of their
   quadratic forms has absolute value at most
   :math:`2\|x-v\|\|C\|_{\mathrm{op}}`.

   Apply the net bound to
   :math:`C=\Sigma^{-1/2}S\Sigma^{-1/2}-I` and the tail
   bound with :math:`t=\eta/2`. The failure probability is
   at most :math:`2\cdot9^n e^{-m\eta^2/32}`.
   On the complementary event
   :math:`(1-\eta)\Sigma\preccurlyeq S\preccurlyeq
   (1+\eta)\Sigma`. Dividing the two inequalities by their
   respective factors gives the stated interval.

A smaller sufficient budget follows from the Gaussian singular value
bound in Theorem II.13 of
`Davidson and Szarek <https://www.math.uwaterloo.ca/~krdavids/Preprints/DavSzHB.pdf#page=42>`_
with the `published correction <https://case.edu/artsci/math/szarek/TeX/AddendumDavSza.pdf>`_.
For
:math:`b=(\sqrt n+\sqrt{2\log(2/\alpha)})/\sqrt m<1`,
the two tails give, with probability at least :math:`1-\alpha`,

.. math::

   (1-b)^2\Sigma\preccurlyeq S\preccurlyeq(1+b)^2\Sigma.

The resulting interval for :math:`\Sigma` has nominal matrix
:math:`D=S(1+b^2)/(1-b^2)^2` and relative half-width
:math:`2b/(1+b^2)`. Therefore a prescribed half-width :math:`\eta`
is available if
:math:`b\le\eta/(1+\sqrt{1-\eta^2})`. This bound uses the
midpoint of the two covariance endpoints after inversion.

A selection rule can evaluate the upper-risk test in
:prf:ref:`thm-covariance-interval-risk` using this :math:`D`
and accept any square design that passes. The interval event
depends only on the pilots and implies the risk ceiling for every
accepted design simultaneously for a correctly specified mean.
The final response errors must be centered conditional on the pilots
and the chosen coordinates and have covariance :math:`\Sigma`.
Independent final readings with that covariance suffice.

The pilot calculation uses :math:`2m` reading vectors of width
:math:`n`, or :math:`2mn` scalar readings if values are priced
individually. A calibration can serve several fits with the same
covariance. The covariance-uniform certificate from
:doc:`covariance_uniform_jitter` has no pilot cost.

The replay compares the number of accepted midpoint displacements
in a quadratic interval using the covariance-uniform test and the
pilot intervals at the two sufficient budgets. It generates the
normalized pair differences directly from their Gaussian law, reports
the total pilot cost, and checks the true risk of every accepted
design on the interval event.

.. code-block:: console

   python -m tools.risk_research.gaussian_covariance_pilots_demo
