Exact risk-moment cutoffs for uniform quintic triangles
=======================================================

.. prf:theorem:: Exact uniform risk-moment cutoff at every sample count
   :label: thm-fifth-degree-uniform-exact-all-counts

   Consider a degree-five triangular Bézier fit with exact boundary
   controls, independent uniform interior design sites, uniform
   prediction measure, and positive homogeneous noise variance.
   Let :math:`n\ge6` and :math:`R` be the conditional prediction risk.
   Then :math:`\mathbb E[R^s]<\infty` for positive :math:`s`
   exactly when :math:`s<s_n`, with

   .. math::
      s_6=\tfrac12,\qquad
      s_7=\tfrac56,\qquad
      s_8=\tfrac76,\qquad
      s_9=\tfrac{23}{16},\qquad
      s_n=\tfrac n6\quad(n\ge10).

   The sufficient range also holds for independent interior sites
   whose densities are bounded relative to uniform.

For eleven or more readings the result follows from
:prf:ref:`cor-fifth-degree-eleven-uniform-sites` and
:prf:ref:`thm-fifth-degree-sharp-uniform-higher-moments`.
For smaller sample counts we retain the probability cost of forcing
the anchor conic near a corner, first for directions with nonzero
gradient and then near repeated lines.

Lower bounds from corner configurations
---------------------------------------

Use Cartesian coordinates :math:`x,y\ge0`, :math:`x+y\le1` and
write :math:`P=xy(1-x-y)`. For any conic :math:`h`, its
weighted evaluations :math:`Ph` are evaluations in the six-dimensional
proper Bernstein block. If a conic with normalized coefficients
has :math:`|Ph|\le C\varepsilon` at all design sites, then
:math:`R\ge c\varepsilon^{-2}` by the smallest eigenvalue bound.
The constants are uniform on the compact coefficient charts used below.

Put :math:`m=n-5`. First let the anchor conic be near
:math:`h_0=x-y+y^2`. Use five separated intervals of ordinates
in a fixed subinterval of :math:`(0,1/4)`, and take the anchor
abscissae on the branch close to :math:`x=y-y^2`.
In the chart with coefficient of :math:`x` equal to one, the
five monomials for the free coefficients are
:math:`1,y,y^2,xy,x^2`. On the reference conic their restrictions
span the polynomials of degree at most four in :math:`y`,
so the corresponding evaluation determinant at the five
ordinates is nonzero. Also the normal derivative is nonzero.
Solving for the abscissae in terms of the coefficients thus
gives a change of variables with Jacobian bounded below.
The solution is one-to-one after restriction to the given
neighborhood since the five evaluations determine the
normalized conic. Requiring the constant coefficient to be
of order at most :math:`t` costs a probability of order at least
:math:`t` while the other coefficients stay in fixed intervals.
Independently place the remaining :math:`m` sites in the square
:math:`[t/2,t]^2`. Each costs probability of order :math:`t^2`,
and satisfies :math:`|Ph|\le C t^3`. This yields a risk-tail
lower bound with exponent :math:`(1+2m)/6`.

Next use :math:`h=(x+uy+v)^2+g_2y^2+g_1y+g_0` with
:math:`u` in a fixed small interval about :math:`-1`. Choose
:math:`|v|\le c t`, :math:`|g_0|\le c t^2`,
:math:`|g_2|\le c t`, and :math:`|g_1+t|\le c t` for
sufficiently small fixed :math:`c>0`. Choose five separated
intervals of ordinates in :math:`(1/8,1/4)` and take
the positive square-root branch at all five anchors.
At :math:`(g_2,g_1,g_0)=(0,-t,0)` the roots are
:math:`\sqrt{t}\sqrt{y_i}`. The Jacobian numerator of
:prf:ref:`thm-fifth-degree-conic-anchor-density`, after
dividing its first two columns by :math:`\sqrt t`,
is an evaluation determinant of
:math:`y^{3/2},y^{1/2},y^2,y,1` up to nonzero factors.
It is a Vandermonde determinant in :math:`\sqrt y` after
permuting columns. By continuity the resulting determinant
is bounded below uniformly over small boxes in the normalized
coefficients and ordinates. The denominator has order
:math:`t^{5/2}` and the two scaled columns contribute
:math:`t`, so the absolute Jacobian is at least
:math:`c' t^{-3/2}`. The coefficient volume has order
:math:`t^5`, giving anchor probability at least
:math:`c''t^{7/2}`. Here again the change of variables is
one-to-one on the chosen branch because the five evaluations
determine the normalized conic.
For each of the remaining sites in :math:`[t/2,t]^2`,
one has :math:`|h|\le C t^2` and :math:`|Ph|\le C t^4`.
The risk-tail lower exponent is therefore
:math:`(7/2+2m)/8=(4m+7)/16`.

The event that all sites lie within distance :math:`t` of
one side has probability of order :math:`t^n`. The squared
side equation gives :math:`|Ph|\le C t^3` on that event,
so it supplies the lower exponent :math:`n/6`.
These events are available for every sufficiently small :math:`t`.
Tail integration gives divergence at each lower exponent,
including equality.

Sufficient projection moments
-----------------------------

Take :math:`1\le m\le5` and an exponent :math:`\eta>1/2`
strictly below

.. math::
   \min\left\{
      1,\frac{2m+1}{3m},\frac{4m+7}{8m},\frac{m+5}{3m}
   \right\}.

Put :math:`b=\eta-1/2`. In this range :math:`mb<1`,
:math:`4+m(2-4\eta)>0`,
:math:`1+m(2-3\eta)>0`, and
:math:`7/2+m(2-4\eta)>0`. We show that the five-anchor
expectation of :math:`I_\eta^m`, where
:math:`I_\eta(h)=\int |Ph|^{-\eta}`, is finite.
The maximal-volume anchor bound then gives a risk-tail upper
exponent :math:`m\eta/2`. This approaches the smallest of
the three lower exponents above, since the cutoff :math:`1`
ties the corner cutoff at :math:`m=1` and exceeds the
relevant cutoff for :math:`m\ge2`.

**Interior and one-side boxes.**
Fix :math:`Q>m` sufficiently close to :math:`m` that all
the strict inequalities involving :math:`m` above also hold
with :math:`Q`. Within a square chart, interior boxes
contribute at most :math:`C\delta^{-b}` for
:math:`\delta=\max_j|g_j|`. Since the density radial
factor is :math:`\delta^{2-3/2}\,d\delta`, the moment
sums for :math:`mb<3/2`. For one-side boxes with nonzero
tangent quadratic coefficient the normalized integral has a
bounded coefficient moment of order :math:`Q` because
:math:`Qb<1`, as in
:prf:ref:`thm-fifth-degree-eight-sites-without-corners`.
Hölder absorbs the angular logarithmic factor. Where a
tangent derivative is nonzero the strip integrals are uniformly
bounded.

Near a simple side factor with nonzero normal derivative,
the one-side integral is bounded by the one-variable
integral of :math:`|q(y)|^{-(2\eta-1)}`, where :math:`q`
is the restriction to the side. Take dyadic restriction
shells of radius :math:`r` and write :math:`q=r\bar q`.
The normalized coefficient average of the resulting integral
to power :math:`Q` is uniform. Near a simple zero use
the derivative in :math:`y` and :math:`2\eta-1<1`.
Near a double zero the normalized leading coefficient is
bounded below. Complete the square and integrate in the
tangent variable first. For :math:`2\eta-1>1/2` this is
bounded by a constant times the inverse power of the
completed-square constant, with exponent :math:`2\eta-3/2`.
The latter has finite :math:`Q` moment because
:math:`Q(2\eta-3/2)<1`, by integration in the free
restriction constant. At equality :math:`2\eta-1=1/2`
one may slightly increase the exponent and use the same bound.
Below that equality the uniform quadratic estimate suffices.
The coefficient shell has volume of order at most
:math:`r^d`, where :math:`d=3` if all restriction coefficients
are free and :math:`d=2` if the quadratic coefficient is
held fixed. The integrability condition
:math:`d+Q(1-2\eta)>0` holds in either case.

Near a crossing on the side use the scaling :math:`x=rz`
and the indefinite normalized conic from the side-strip proof.
For :math:`z` bounded away from zero, the uniformly invertible
indefinite Hessian gives unweighted inverse moments for
:math:`\eta<1`. At :math:`z=0` the normalized restriction has
norm bounded below. At a double root it has tangent quadratic
coefficient bounded away from zero. Complete the square in
the tangent and integrate there first. Locally the result is
bounded by :math:`C\int z^{-\eta}|g(z)|^{-b}\,dz`.
The constant term of the restriction enters :math:`g(z)`
additively, also when its quadratic coefficient is held fixed.
Minkowski and :math:`Qb<1` give a bounded :math:`Q` moment
in that constant term, since :math:`z^{-\eta}` is integrable.
At a simple root use the tangent derivative and away from a
root use the lower bound on the absolute conic value.
These local bounds cover the compact normalized family.
The outer part of the original strip still costs
:math:`O(r^{1-2\eta})`, so the coefficient shells sum by
the same condition :math:`d+Q(1-2\eta)>0`.
These estimates apply against the anchor density by Hölder
since the simple side-factor and crossing references are
nonrepeated unless the reference is a square of the side,
which is treated separately.

**Nonrepeated corner references.**
Use the scaled corner strips from
:prf:ref:`thm-fifth-degree-eight-uniform-sites`.
The preceding strip estimates give the necessary bounded
:math:`Q` coefficient moment with the Hessian held fixed.
On a corner of radius :math:`t`, the weak-gradient region
contributes at most :math:`C t^{4+Q(2-4\eta)}` and a
strong-gradient shell of linear size :math:`a>t` contributes
at most :math:`C t^{1+Q(2-3\eta)}a^{3-Q\eta}`.
For the constant-dominated part use
:math:`I_t\le Ct^{2-2\eta}|c|^{-\eta}` and integrate
the constant above :math:`t^2` or :math:`ta` respectively.
If :math:`Q\eta\le1`, constant integration gives an extra
bound with the positive power :math:`Q(2-2\eta)` in
:math:`t`, up to logarithms. The strict inequalities
above give decay after summation in :math:`a`; Hölder against
the finite density power and Minkowski in :math:`t` give
integrability.

**Repeated lines at a corner.**
Use the square chart in
:prf:ref:`thm-fifth-degree-eight-uniform-sites` for a repeated
line through the corner distinct from both sides. Recall
:math:`a=\max(|v|,|g_1|)` and :math:`c=v^2+g_0`.
An interval :math:`J` in :math:`c` on
:math:`|v|,|g_1|\le a` has probability at most
:math:`C |J|a^{3/2}(1+|\log a|)^L` for a fixed finite
:math:`L`. To see this, fix :math:`v,c` and scale
:math:`g_1=aB`. The logarithm of the normalized discriminant
:math:`B^2-4g_2g_0/a^2` has uniformly bounded positive powers
of its negative part when integrated in :math:`B`.
For :math:`|g_2|\le a`, also scale :math:`g_2=aA`.
Hölder integrates :math:`\max(|A|,|B|)^{-3/2}`
times the logarithmic factor since :math:`3/2<2`.
The volume and density scales give :math:`a^{1/2}`.
For :math:`|g_2|>a`, integrate the logarithm in :math:`B`
and :math:`|g_2|^{-3/2}` in :math:`g_2` to get the
same bound up to logarithms. The intervals in :math:`v,c`
give the remaining factor :math:`a|J|`.

In the weak-gradient region where the constant is below its
physical cutoff, scale :math:`v=tV`, :math:`g_1=tB`
and :math:`g_0=t^2 C`. On each site strip, the tangent
quadratic coefficient of :math:`h(tX,tY)/t^2` is bounded
away from zero. Conditional on the other coefficients, its
strip integral has a bounded :math:`Q` moment in :math:`C`.
Indeed integrating tangent coordinates first leaves an
inverse power of order :math:`b` in a polynomial into
which :math:`C` enters additively. Minkowski and
:math:`Qb<1` give the bound.
To integrate against the anchor law let
:math:`D=\max(|g_2|,t|B|)`. The polynomial part of the
density is bounded by :math:`C'D^{-3/2}`, independent
of the scaled constant. The normalized discriminant
:math:`B^2-4g_2 C` is affine in :math:`C`. For
:math:`g_2\ne0` its negative logarithm has every finite
moment in :math:`C` with growth at most a corresponding
power of :math:`1+|\log |g_2||`. The other logarithmic
factor from the scaling is bounded by a power of
:math:`1+|\log t|` because the original coefficient
norm is bounded. Hölder in :math:`C` therefore gives
an integral in :math:`B,g_2` of :math:`D^{-3/2}`
times those logarithms. By splitting at :math:`|g_2|=t`
and rescaling below it, that integral is at most
:math:`C't^{-1/2}(1+|\log t|)^L`.
Combining the coefficient volume :math:`t^4` and the
physical strip factor :math:`t^{m(2-4\eta)}` gives the
summable power :math:`7/2+m(2-4\eta)` in :math:`t`.

When the constant dominates and :math:`|c|\gtrsim a^2`,
sum over :math:`\sqrt{|c|}\gtrsim t` using the improved
interval probability bound. This yields the same power,
or the positive power :math:`m(2-2\eta)` if the largest
constant shell dominates. Other strong-gradient regions
away from the scaled side factor contribute, up to
logarithms, :math:`t^{1+m(2-3\eta)}a^{5/2-m\eta}`.
This uses the interval probability bound at cutoff
:math:`ta` and the physical strip scale
:math:`t^{2-3\eta}a^{-\eta}`. The scaled side-factor
region uses the same expression: the discriminant estimate
and density integration in :math:`g_2` of the eight-site
proof cost :math:`O(a^{-1/2})`, while the two free
restriction coefficients and the remaining linear
coordinate give volume :math:`ta^3`. The simple
side-factor estimate in two free coefficients above applies
to the :math:`m` moment because :math:`m(2\eta-1)<2`.
Summing :math:`a\gtrsim t` leaves a positive power
since both :math:`1+m(2-3\eta)` and
:math:`7/2+m(2-4\eta)` are positive.

**Squares of side equations.**
The rescaled angular families in the eight-site proof stay
away from the three weighted side squares. Their density
envelope has the same radial-discriminant form in a
transverse square chart, so the preceding interior, side
and corner bounds apply uniformly. The original coefficient
shell of radius :math:`r` contributes at most a constant
times :math:`r^{5+m(1-3\eta)}`, by the volume
:math:`r^8`, density factor :math:`r^{-3}`, and
site integral factor :math:`r^{1-3\eta}`. The power is
positive by the projection exponent constraint.
This completes the anchor moment estimate. The sufficient
range transfers to bounded densities by comparison of the
joint measures.

Sample counts for fitted boundaries
-----------------------------------

On a triangular complex whose edges and triangles all have degree
five, suppose all vertices are fitted, proper designs are independent
across cells and uniform within each edge or triangle, and the
evaluation Gram is positive definite. The least number of readings
that gives a finite moment of order :math:`s>0` is

.. math::
   |V|+|E|\max\{4,\lfloor8s\rfloor+1\}+|F|N_T(s),

where :math:`V,E,F` are the sets of vertices, edges and triangles
and :math:`N_T(s)=\min\{n\ge6:s<s_n\}`.
The edge term counts the four proper controls and the strict
edge moment condition from
:prf:ref:`thm-finite-design-interval-moments`.
The facewise criterion in
:prf:ref:`thm-finite-design-facewise-moments`
makes these constraints both necessary and sufficient, even when
several triangles share fitted boundary controls. For a single
triangle the formula gives 38 readings for the mean and 67 for
the second moment. At :math:`s=7/6`, strict inequality at
the triangle cutoff raises the interior count to nine.

The replay checks the two anchor determinants in exact arithmetic,
compares the tail powers, and evaluates the weighted conic on
shrinking corner squares and side strips.

.. code-block:: console

   python -m tools.risk_research.fifth_degree_sharp_uniform_all_counts_demo
