Quantized labels for nearly optimal risk
========================================

Use the same face counts and trace sums as in
:doc:`skeleton_risk_vector_pooling`. The factors may have different
types. Factor :math:`i` has active face shapes :math:`r` with
counts :math:`f_{i,r}>0` and trace sums :math:`g_{i,r}>0`.
Write :math:`\tau_{i,r}=g_{i,r}/f_{i,r}` and
:math:`S_i=\sum_r\sqrt{f_{i,r}g_{i,r}}`.
The shape-optimal risk on the product of :math:`k` factors is
:math:`R_{\rm shape}=\prod_i S_i^2`.

A single integer label per factor can approximate the shape
optimum by quantizing its half-log trace. For an integer scale
:math:`B\geq1` put

.. math::

   L_i(r)=\operatorname{round}\left(\frac{B}{2}\log\tau_{i,r}\right).

Group faces by the sum of these labels and optimize the group
shares, with equal shares within each group. Either nearest
integer can be used at a rounding tie.

.. prf:theorem:: A finite-product bound for quantized grouping
   :label: thm-risk-quantized-grouping

   The optimal grouped risk :math:`R_B` satisfies

   .. math::

      1\leq\frac{R_B}{R_{\rm shape}}
         \leq \exp\left(\frac{k}{4B^2}\right).

   The number of groups is at most
   :math:`1+\sum_i(\max_r L_i(r)-\min_r L_i(r))`.
   If the factors come from a fixed finite collection, this
   number is :math:`O(kB)`. In particular, a fixed relative
   excess risk :math:`\epsilon>0` can be guaranteed using
   :math:`B=\lceil\sqrt{k/(4\log(1+\epsilon))}\rceil` and
   :math:`O(k^{3/2})` groups.

.. prf:proof::

   The lower bound follows by dropping the grouping constraint.
   For the upper bound, use opposite scalar tilts of the count
   and trace polynomials at tilt :math:`1/B`. Their product
   of normalizing constants bounds :math:`R_B` above, since
   the overlap of two probability laws is at most one.
   For factor :math:`i`, dividing its normalizing-constant
   product by :math:`S_i^2` gives
   :math:`\mathbb E_i e^{\delta_i}\,\mathbb E_i e^{-\delta_i}`.
   Here the expectation is under probabilities
   :math:`\sqrt{f_{i,r}g_{i,r}}/S_i`, and
   :math:`\delta_i=L_i(r)/B-\tfrac12\log\tau_{i,r}`.

   For a bounded real variable :math:`X` in an interval of
   width :math:`w`, the log moment generating function
   :math:`K(t)=\log\mathbb E e^{tX}` has second derivative
   equal to the variance under the tilt. That variance is at
   most :math:`w^2/4`, by bounding the squared deviations
   from the midpoint of the interval. Taylor's formula at
   zero gives :math:`K(1)+K(-1)\leq w^2/4` as the linear
   terms cancel. Each :math:`\delta_i` lies in an interval
   of width :math:`1/B`, so multiplying the factor bounds
   gives the stated result. The possible integer sums lie
   between the sums of the individual minima and maxima,
   giving the group count and the choice of :math:`B`.

The same proof allows an error in the half-log traces. If their
absolute errors are at most :math:`\eta_i` in factor :math:`i`,
use the computed half-logs when forming the integer labels. Then
:math:`\delta_i` has width at most :math:`1/B+2\eta_i`, and
the log excess risk is bounded by

.. math::

   \frac14\sum_i(1/B+2\eta_i)^2.

With a fixed factor collection, taking
:math:`B/\sqrt k\to\infty` makes the excess risk vanish for
the exact half-logs. For repeated cubic triangles, the exact
partition from :doc:`skeleton_risk_minimal_integer_pooling` has
quadratically many groups. Choosing, for example,
:math:`B=\lceil\sqrt k\log(k+1)\rceil` instead gives a
vanishing excess with :math:`O(k^{3/2}\log k)` groups.

For thirty-two cubic triangles, take :math:`B=13`. Their
per-face traces are :math:`41/2520,11/28,1` and the rounded
labels are :math:`-27,-6,0`. There are 261 distinct label
sums :math:`-27i-6j` with :math:`i,j\geq0` and
:math:`i+j\leq32`. The exact shape partition has 561 groups.
Using the rational grouped coefficients and outward square root
bounds gives

.. math::

   \frac{56}{100000}
     < \frac{R_B}{R_{\rm shape}}-1
     < \frac{57}{100000}.

To reproduce the enclosure, use the count and trace sum

.. math::

   F_{ij}=\binom{32}{i}\binom{32-i}{j}3^{i+j},\qquad
   G_{ij}=F_{ij}(41/2520)^i(11/28)^j.

For the quantized partition, sum :math:`F_{ij}` and
:math:`G_{ij}` separately for each value of :math:`-27i-6j`.
For the shape partition, keep one pair per histogram.
For each resulting count and trace sum :math:`F,G`, use
the integer square root of :math:`\lfloor 2^{64}FG\rfloor`
as an integer lower bound for :math:`2^{32}\sqrt{FG}`.
The upper numerator is the same if the squared lower
numerator equals :math:`2^{64}FG`, and one larger otherwise.
Adding the lower and upper numerators separately gives the
following pairs.

.. list-table::
   :header-rows: 1

   * - Partition
     - Lower numerator
     - Upper numerator
   * - Quantized
     - 117183939020718527820177299
     - 117183939020718527820177559
   * - Shape
     - 117151041358768864766619254
     - 117151041358768864766619814

The excess interval is obtained by dividing the squared lower
quantized numerator by the squared upper shape numerator, and
the squared upper quantized numerator by the squared lower
shape numerator, then subtracting one from both endpoints.
