Refining support envelopes along fitted arcs
============================================

An enclosing rectangle can include points well away from a curved
chart. Subdividing a fitted chart and aligning each rectangle with
its chord improves the spatial resolution of the union test in
:doc:`unlabeled_union_support_validation`. The construction needs
an error bound on the fitted support and a curvature bound in the
chart's graph coordinate.

Let :math:`\widehat S` be the union of finitely many fitted planar
arcs. In each arc's orthonormal frame write
:math:`\widehat x(t)=o+e t+n f(t)` with
:math:`|f''(t)|\le K`. Let the retained set :math:`S` have
Hausdorff distance at most :math:`\delta` from :math:`\widehat S`.
Subdivide each graph coordinate interval into pieces of length at
most :math:`h`, and define :math:`E=Kh^2/8`. For each piece take
its chord segment, extend that segment by :math:`E+\delta` at
both ends and use the same value as the transverse halfwidth.
Write :math:`P` for the union of the resulting chord rectangles.

.. prf:proposition:: Spatial resolution of a subdivided chart envelope
   :label: prop-refined-arc-envelope-resolution

   The envelope contains :math:`S`, and every point in :math:`P`
   is within distance :math:`(1+\sqrt2)(E+\delta)` of :math:`S`.
   A point satisfying

   .. math::

      \operatorname{dist}(x,S)>
      (1+\sqrt2)(E+\delta)+\sqrt2\,\Delta

   is separated from every chord rectangle by a facet gap
   at least :math:`\Delta`.

.. prf:proof::

   At parameter :math:`t` in any piece, the graph point
   differs from the corresponding chord interpolation by a
   transverse residual of magnitude at most
   :math:`K(t-u)(v-t)/2\le E` for piece endpoints
   :math:`u,v`. This is the linear interpolation remainder
   bound. Consequently both the arc-to-chord and
   chord-to-arc distances are at most :math:`E`. Every true
   point has a fitted point within :math:`\delta`, and hence
   has some chord point within :math:`E+\delta`. The
   :math:`E+\delta` neighborhood of that chord is contained
   in its rectangle. Conversely the rectangle is within
   :math:`\sqrt2(E+\delta)` of its chord, giving the distance
   from the envelope to the true set by two additional
   distances :math:`E` and :math:`\delta`.

   The distance from a point to a rectangle equals the norm
   of its nonnegative longitudinal and transverse violations
   in the orthonormal chord frame. If the distance exceeds
   :math:`\sqrt2\,\Delta`, at least one facet has violation
   greater than :math:`\Delta`. A point satisfying the
   displayed inequality is that far from every rectangle
   by the bound on distances from the envelope to :math:`S`.

If the Hausdorff bound is established on an independent fitting
or calibration event, the sequential union test can condition
on that event and target mass at the displayed distance from
:math:`S`. The geometric error due to curvature decays like
:math:`h^2` under subdivision. The fit allowance :math:`\delta`
and the measurement gap :math:`\Delta` remain. Increasing the
number of pieces also raises the logarithmic terms for the
sequential testing thresholds. The experiment below supplies the fit allowance as an input and
uses synthetic truth to check coverage and separation.

Computing chord allowances from B?zier controls
-----------------------------------------------

For a parameterized B?zier arc of degree :math:`p\ge2`,
let :math:`b_0,\ldots,b_p` be the control points of one
subdivided piece. An allowance observable from the fitted
model is

.. math::

   E_b=\max_{0\le i\le p}
       \left\|b_i-[(1-i/p)b_0+(i/p)b_p]\right\|.

The endpoint chord has exactly the control sequence in brackets
in the same degree, because the Bernstein basis reproduces
affine functions. Convexity and the nonnegative weights give
distance at most :math:`E_b` between corresponding parameters
on the arc and its chord. A rectangle padded by this value
plus the fit allowance therefore has the same coverage and
separation guarantees as in the proposition, using :math:`E_b`
in place of the analytic curvature term.

The square decay can also be bounded directly in terms of the
parent coefficients. Let :math:`M` be the maximum norm of a
Bernstein control of the parent second derivative, with the
parent parameter normalized to :math:`[0,1]`. For a piece of
parameter length :math:`h`,

.. math::

   E_b\le\frac{h^2 M}{2p(p-1)}
                   \max_{0\le i\le p} i(p-i).

To prove this, differentiate the piece twice in its local
parameter. Its second-derivative controls are
:math:`p(p-1)\Delta^2 b_i`, where
:math:`\Delta^2 b_i=b_{i+2}-2b_{i+1}+b_i`. By the chain
rule they are :math:`h^2` times the controls of the restricted
parent second derivative. Exact Bernstein subdivision expresses
those restricted controls by convex combinations of the parent
ones, so :math:`\|\Delta^2 b_i\|\le h^2M/[p(p-1)]`.
For the control deviations from the chord, fix a unit direction
and project the deviations to a scalar sequence with zero
endpoints and second differences bounded in magnitude by
:math:`D=h^2M/[p(p-1)]`. Its values are bounded on both sides
by :math:`D i(p-i)/2` in magnitude, using the discrete convexity
of the difference against the quadratic sequence. Taking the
supremum over unit directions proves the norm bound.

In practice, choose a split while a piece has :math:`E_b`
above the target geometric allowance and keep pieces whose
control hulls already meet it. The rule works with arbitrary
degree and can be evaluated from the fitted B?zier coefficients
before collecting validation data. For degree one the piece is
its chord and :math:`E_b=0`.

The coefficient estimate has an independent rational replay.

.. code-block:: console

   python -m tools.risk_research.bernstein_chord_envelopes_demo

The script checks the bound on quadratic, cubic and quintic pieces
using exact subdivision and squared norms. For the quadratic
fixture the bound is attained at every depth, with allowance
falling from 2 to 0.03125 after three bisections.

Replaying the envelope refinement
---------------------------------

.. code-block:: console

   python -m tools.risk_research.refined_chart_validation_envelopes_demo

The replay reuses the unlabeled quadratic-chart procedure and its
budget of 12,288. It shares fitted charts and validation readings
across envelope choices. Each row has five fits and 12 validation
replicates per fit and hypothesis. The chord rectangles use
:math:`\delta=0.09`. The alternatives move 0.008 of sites either
past an endpoint by 0.24 in parameter or 0.33 units transverse to
a true chart at its center. The latter can lie inside a coarse
rectangle even when the corresponding curved chart is far away.

.. list-table:: Sequential rejections out of 60 per alternative
   :header-rows: 1

   * - Crossing angle
     - First curvature
     - Envelope
     - Endpoint extension
     - Transverse displacement
   * - 0.48
     - 0.36
     - Coarse
     - 27
     - 0
   * - 0.48
     - 0.36
     - One chord per arc
     - 0
     - 0
   * - 0.48
     - 0.36
     - Two chords per arc
     - 21
     - 46
   * - 0.48
     - 0.36
     - Four chords per arc
     - 31
     - 59
   * - 0.86
     - 0.55
     - Coarse
     - 44
     - 0
   * - 0.86
     - 0.55
     - One chord per arc
     - 0
     - 0
   * - 0.86
     - 0.55
     - Two chords per arc
     - 0
     - 27
   * - 0.86
     - 0.55
     - Four chords per arc
     - 39
     - 59

All fitted envelopes covered the retained synthetic curves. There
were no null rejections or budget overruns. The four-chord median
total under the null was 3,700.5 and 3,687.5 for the two
configurations. The coarse median was 3,668 in both. Refinement
improved detection of transverse omissions here, while the coarse
envelope detected more endpoint extensions at the steeper crossing.
