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
sequential testing thresholds. The experiment below uses
synthetic truth to check coverage and separation. Its fitted
Hausdorff allowance is supplied to the procedure and is not
estimated as a confidence bound.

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
