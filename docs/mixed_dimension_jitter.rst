Randomized interpolation on faces of different dimensions
=========================================================

On a simplicial complex an observation site may belong to a vertex,
an edge, or a higher-dimensional face. The proposal regions in
:doc:`certified_jittered_interpolation_sites` then have different
dimensions. Heterogeneous observation variances can also be included
in the same uniform risk certificate.

.. prf:proposition:: Variance-weighted displacement certificate
   :label: prop-variance-weighted-displacement

   Let :math:`F` be an invertible reference design and
   :math:`M=ZF^{-1}` the cardinal matrix of a displaced design.
   Suppose the observation errors are independent with positive
   variances :math:`v_i`, and put :math:`D=\operatorname{diag}(v_i)`.
   If the :math:`i`-th row of
   :math:`D^{-1/2}(M-I)D^{1/2}` has Euclidean norm at most
   :math:`r_i`, with :math:`\sum_i r_i^2\le\epsilon^2<1`,
   the risk bounds :math:`R_0/(1+\epsilon)^2\le R\le
   R_0/(1-\epsilon)^2` hold with the corresponding
   heterogeneous-variance reference risk.

.. prf:proof::

   The weighted matrix :math:`N=D^{-1/2}M D^{1/2}`
   satisfies :math:`\|N-I\|_{\mathrm{op}}\le\epsilon`.
   For evaluation Gram :math:`G` the risk equals

   .. math::
      \|G^{1/2}F^{-1}M^{-1}D^{1/2}\|_F^2
      =\|G^{1/2}F^{-1}D^{1/2}N^{-1}\|_F^2.

   The singular values of :math:`N^{-1}` give the ratio
   bounds, since the reference case has :math:`N=I`.

.. prf:theorem:: Proposal cost with different face dimensions
   :label: thm-mixed-dimension-jitter

   At site :math:`i`, let :math:`d_i\ge1` be the dimension
   of its proposal chart, and suppose the variance-weighted
   cardinal row is differentiable at the reference point with
   derivative of full column rank. Use a proposal density continuous
   and positive there. Restrict acceptance to a sufficiently small
   fixed neighborhood of the reference point in each chart. Write
   :math:`P_i(r)\sim r^{d_i}/a_i` for the acceptance probability,
   with :math:`a_i>0` given by the local ellipsoid formula in
   :prf:ref:`prop-certified-jittered-interpolation-radii`
   for the weighted derivative. Vertex sites posed exactly do
   not need a displacement allowance.

   Assume at least one site can move. Let :math:`d_*=\max_i d_i`
   over sites with positive dimension, :math:`p_i=d_i/2`, and
   :math:`A_*=\sum_{d_i=d_*} a_i^{1/(p_i+1)}`.
   Subject to :math:`\sum_i r_i^2\le\epsilon^2`, the optimal
   expected proposal count is asymptotic to

   .. math::
      A_*^{1+d_*/2}\epsilon^{-d_*}.

   An allocation attaining this limit sets
   :math:`r_i^2=(p_i a_i/\lambda)^{1/(p_i+1)}`, with
   :math:`\lambda` determined by the constraint.
   The radii in lower-dimensional charts then scale as
   :math:`\epsilon^{(d_*+2)/(d_i+2)}`.

.. prf:proof::

   The local linearization and full rank at each site give
   the acceptance asymptotic. It holds with uniform relative
   error over the finite list of sites and radii at most
   :math:`\epsilon`. Hence the leading expected proposal cost
   is obtained by minimizing :math:`\sum_i a_i t_i^{-p_i}`
   subject to :math:`t_i=r_i^2` and
   :math:`\sum_i t_i=\epsilon^2`.
   The strictly convex objective determines the
   stated allocation by its multiplier equations.

   As :math:`\epsilon` decreases, :math:`\lambda` tends to
   infinity. For :math:`d_i<d_*`,
   :math:`\lambda^{-1/(p_i+1)}` decays faster than
   :math:`\lambda^{-1/(1+d_*/2)}`. Thus the largest
   dimension terms determine the constraint's leading value,
   and with :math:`p_*=d_*/2` one has
   :math:`\lambda\sim p_*(A_*/\epsilon^2)^{p_*+1}`.
   In the objective, terms with :math:`d_i<d_*` have
   order :math:`\lambda^{p_i/(p_i+1)}` and are smaller
   than the terms of dimension :math:`d_*`.
   Substitution gives the stated cost and radius scales.

The replay uses cubic Bernstein polynomials on two triangles
sharing an edge. The degree-three reference lattice has four
vertices, ten edge sites, and two triangle-interior sites.
Each shared-edge site occurs once. The uniform evaluation Gram
is assembled from exact simplex moments. The experiment checks
the risk certificate for unequal variances and compares sampled
proposal counts with the predicted scale.

.. code-block:: console

   python -m tools.risk_research.mixed_dimension_jitter_demo
