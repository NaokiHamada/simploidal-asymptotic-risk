Minimal integer summaries for exact shape allocation
====================================================

For a fixed block with finitely many active shapes, suppose each
per-face trace :math:`\tau_{\mathbf r}` is a positive rational
number. Use the normalized risk and grouping convention of
:doc:`skeleton_risk_vector_pooling`. Here the block is fixed as the
number :math:`k` of repetitions grows.

Fix a reference shape :math:`\mathbf r_0`. Let :math:`E(\mathbf r)`
be the vector of prime exponents of
:math:`\tau_{\mathbf r}/\tau_{\mathbf r_0}`, taking the union of
all primes occurring in these ratios. Let :math:`\Lambda` be the
integer span of these vectors, and let :math:`d` be its rank.

.. prf:theorem:: Minimal exact integer face summary
   :label: thm-risk-minimal-exact-integer-summary

   For every :math:`k`, the coarsest partition attaining the
   shape-optimal risk groups faces by the sum of their block prime
   exponent vectors. A basis of :math:`\Lambda` gives this grouping
   with :math:`d` integer coordinates.

   Any fixed integer-valued block label whose sums attain the shape
   optimum for every :math:`k` has affine rank at least :math:`d`.
   A label of smaller rank incurs a strictly larger exponential
   risk base. For :math:`d>0`, the number of groups in the coarsest
   exact partition is

   .. math::

      k^d\operatorname{vol}_{\Lambda}(P)+O(k^{d-1}),\qquad
      P=\operatorname{conv}\{E(\mathbf r)\}.

   Here volume is measured in a basis of :math:`\Lambda`, so a
   fundamental lattice parallelepiped has volume one. For
   :math:`d=0` there is one group for every :math:`k`.

.. prf:proof::

   Within a group, Cauchy--Schwarz gives
   :math:`\sum_{s\in g}\sqrt{\tau_s}\leq
   \sqrt{|g|\sum_{s\in g}\tau_s}` for the group :math:`g`.
   Here :math:`\tau_s` is the trace of a face on the full product. Equality holds exactly when all its
   traces are equal. The full face trace equals
   :math:`\tau_{\mathbf r_0}^k` times a product of prime powers whose
   exponent vector is the sum of the block vectors. Unique prime
   factorization identifies equality of traces with equality of
   these sums. This proves the claim about the coarsest partition.

   For a fixed integer label :math:`T`, subtract
   :math:`T(\mathbf r_0)` from each label. Let :math:`A` be the
   matrix with those differences as columns for shapes other than
   :math:`\mathbf r_0`. Let :math:`E` be the matrix with their
   prime exponent vectors as columns. If :math:`Ax=0` for a
   rational vector :math:`x`, clear denominators. The positive
   and negative parts of the resulting integer vector give two
   multisets of active shapes. Pad the shorter multiset with the
   reference shape to obtain the same number of blocks. The sums
   of their labels agree. Exact allocation for every block count
   then forces equal traces, so :math:`Ex=0`. Conversely,
   :math:`\ker_{\mathbb Q}A\subseteq\ker_{\mathbb Q}E` ensures
   equal traces on every group by taking the difference of the
   two vectors of multiplicities. The inclusion implies
   :math:`\mathrm{rank}(A)\geq d`.

   If the rank is smaller, the character condition of
   :prf:ref:`thm-risk-vector-pooling` would imply that the trace
   of a face depends only on its label sum for each block count.
   The rank bound rules this out, so the exponential base is
   strictly above the shape-optimal one.

   For the count, let :math:`S` be the additive semigroup generated
   by the vectors :math:`(1,E(\mathbf r))`, and let :math:`C` be
   their nonnegative real cone. The group of integer differences of
   :math:`S` is :math:`\mathbb Z\times\Lambda` because the
   reference vector is zero and the exponent vectors generate
   :math:`\Lambda`. A lattice point of :math:`C` has a
   nonnegative real representation in the generators. Subtracting
   the integer parts of those coefficients writes the point as an
   element of :math:`S` plus a remainder from a fixed finite set of
   lattice points. Indeed, each remainder is a sum of the fixed
   generators with all coefficients in :math:`[0,1)`.

   Write each possible remainder :math:`b` as :math:`u_b-v_b`
   with :math:`u_b,v_b\in S`, and put :math:`v=\sum_b v_b`.
   Then :math:`v+b=u_b+(v-v_b)\in S`. Consequently translation
   by :math:`v` sends all lattice points of :math:`C` into
   :math:`S`. With :math:`h` the first coordinate of :math:`v`,
   the number of sums at degree :math:`k\geq h` lies between
   the number of lattice points of :math:`(k-h)P` and the number
   in :math:`kP`.

   In a lattice basis, unit cubes centered at the points of
   :math:`tP\cap\mathbb Z^d` differ from :math:`tP` only
   within a fixed distance of its boundary. Each facet of
   :math:`tP` has a neighborhood of that thickness with volume
   :math:`O(t^{d-1})`, by bounding its tangent directions in a
   box of side :math:`O(t)`. There are finitely many facets, so
   both lattice counts have the asserted leading term and error.

For example, the per-face traces of a cubic triangle at dimensions
zero, one and two are :math:`41/2520,11/28,1`, from
:prf:ref:`ex-risk-repeated-product-reversal`. With a top-dimensional
reference, the primes 41 and 11 give independent directions, so
the minimal rank is two. The same rank holds when the block contains
two such triangles. The trace vectors for a two-factor block are
sums of the single-factor vectors, and every single-factor vector
occurs paired with the top-dimensional reference in the other
factor. The two coordinates can be taken to count the zero- and
one-dimensional triangle faces across all factors. They give exactly
:math:`\binom{2k+2}{2}` groups, whereas retaining a histogram of
the nine ordered block shapes gives :math:`\binom{k+8}{8}`.
