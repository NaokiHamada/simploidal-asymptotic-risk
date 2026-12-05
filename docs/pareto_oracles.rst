Which Pareto components can an oracle reveal?
==============================================

The distinction between decision-space and objective-space topology
in :doc:`research_program` already matters for a continuous
piecewise affine map on one interval. This chapter compares two
different actions. A value call at a given decision returns both
objective values. A weighted-sum solve at a given weight returns
all exact minimizers and their objective values. Each result below
uses one action type and counts its calls separately.

A component invisible to weighted sums
---------------------------------------

For minimization, one objective vector dominates another when it
is no larger in both coordinates and strictly smaller in at least
one. The Pareto set consists of decisions with nondominated objective
vectors. The Pareto front is their image, so repeated occurrences
of a vector contribute only one point to the front.

.. prf:theorem:: An explicit Pareto topology test with two oracles
   :label: thm-pareto-gap-oracle

   For every :math:`M\geq1` there is a finite family
   :math:`F_0,F_1,\ldots,F_M:[0,1]\to\mathbb R^2` of
   continuous piecewise affine maps, coordinatewise
   :math:`12(M+2)`-Lipschitz, with the following properties.

   * The Pareto set and front of :math:`F_0` each have two
     connected components, and those of each :math:`F_i`,
     :math:`i>0`, each have three.
   * For every :math:`\lambda\in[0,1]`, the complete solution
     sets and objective values of the exact weighted-sum solve
     agree across the family. The binary decision whether there
     are three components has minimax error one half even with
     arbitrarily many such solves.
   * With exact value calls at arbitrary decisions, the minimax
     binary error under a hard budget of :math:`k` calls is
     :math:`(1-q)/(2-q)`, with :math:`q=\min(k/M,1)`.

.. prf:proof::

   Divide the decision interval into :math:`M+2` equal slots
   of length :math:`\ell=1/(M+2)` with disjoint interiors.
   In each slot let a scalar tent with flat top be zero at
   the endpoints, grow linearly to one over the first quarter,
   stay at one over the middle half, and decrease linearly to
   zero over the last quarter. Extend it by zero outside
   the slot. Use baseline objective vector :math:`(3,3)`.
   In the first two slots, interpolate from :math:`(3,3)`
   toward :math:`(0,2)` and :math:`(2,0)`, respectively,
   with the local tent value as interpolation fraction.
   This defines :math:`F_0`, with baseline values in the
   other slots. For :math:`F_i`, interpolate in candidate
   slot :math:`i` toward :math:`(5/4,5/4)` in the same way.
   The slopes in each coordinate are bounded by
   :math:`3(4/\ell)`, giving the Lipschitz bound.

   Each ramp is strictly dominated by its flat top. The
   three flat-top vectors are pairwise incomparable when
   all are present, and the baseline is dominated. The
   nondominated decisions are exactly the corresponding
   plateau intervals, and their image consists of their
   two or three distinct objective vectors.

   The lower of the two anchor scalarizations is
   :math:`\min(2\lambda,2(1-\lambda))\leq1`.
   Every point in the modified candidate slot has both
   coordinates at least :math:`5/4`, so the set of
   weighted-sum minimizers comprises only the same anchor
   plateaus, including both of them at a weight tie. Their
   objectives are unchanged, so even adaptive solves return
   identical transcripts. A fair binary guess then attains
   the indistinguishability lower bound.

   For raw value calls, an alternative differs from the
   null only within its own slot interior. A probe at its
   center detects the difference exactly. On any null transcript
   choosing the null label, at least :math:`M-\min(k,M)`
   alternatives therefore share the complete transcript.
   As in :prf:ref:`thm-gap-query-minimax`, the average miss
   probability is at least :math:`(1-q)(1-\alpha)` when
   the false-positive probability is :math:`\alpha`. The
   bound is attained by probing a uniformly sampled subset and
   randomizing on a no-hit transcript.

The invisibility of unsupported front points under weighted sums
is a familiar limitation of `weighted-sum scalarization`_.
This family includes full minimizer sets in the solve oracle and
gives a matching call budget under the value oracle for the same
structural decision. The result is scoped to the two declared
interfaces; a solver exposing its internal value queries would
give additional information.

If both declared actions are allowed, weighted-sum solves leave the
worst-case lower bound on the number of value calls unchanged. Their
replies can be produced from the known family without looking at
its unknown member.

An extra decision-space component with the same front
------------------------------------------------------

In the same construction, change the target of the modified
candidate slot from :math:`(5/4,5/4)` to :math:`(0,2)`.
Every alternative then has the two original front points but
one additional Pareto decision component. The value-call lower
and upper bounds are identical, since the new plateau still
changes the raw responses exactly on that slot interior. The
oracle that returns all weighted-sum minimizers can expose this
additional plateau at weights favoring :math:`(0,2)`.
Consequently a check of the front alone can succeed while missing
a decision-space component, and the particular outputs included
in a solve oracle matter even when both oracles return exact values.

A resolution consequence
------------------------

In :prf:ref:`thm-pareto-gap-oracle`, the objective-space Hausdorff
distance between the null front and the enlarged front is
:math:`\sqrt{34}/4`. If a front estimator has error at most
:math:`\varepsilon<\sqrt{34}/8`, its output determines the
binary label: report the null exactly when its estimated front
is within :math:`\varepsilon` of the known null front.
The two success regions are disjoint by the triangle inequality.
Thus the binary minimax bounds are also lower bounds on the
probability of failing this Hausdorff accuracy.

The next example checks the two exact oracles for eight candidate
slots. All function breakpoints belong to the tested grid. For
weighted sums on a piecewise affine continuous objective, their
minimizing breakpoints determine the minimizing points and
constant minimizing segments.

.. testcode::

   from fractions import Fraction as F

   def objectives(x, candidates, hidden=None):
       slots = candidates + 2
       i = min(int(x * slots), slots - 1)
       local = x * slots - i
       height = max(F(0), min(F(1), 4 * local, 4 * (1 - local)))
       if i == 0:
           end = (F(0), F(2))
       elif i == 1:
           end = (F(2), F(0))
       elif i == hidden:
           end = (F(5, 4), F(5, 4))
       else:
           end = (F(3), F(3))
       return tuple(3 + height * (value - 3) for value in end)

   def minimizing_breakpoints(weight, hidden=None):
       knots = [F(i, 40) for i in range(41)]
       values = []
       for x in knots:
           a, b = objectives(x, 8, hidden)
           values.append(weight * a + (1 - weight) * b)
       return [x for x, value in zip(knots, values) if value == min(values)]

   for w in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1)):
       for i in range(2, 10):
           assert minimizing_breakpoints(w, i) == minimizing_breakpoints(w)
           witness = F(2 * i + 1, 20)
           assert objectives(witness, 8, i) == (F(5, 4), F(5, 4))
           assert objectives(witness, 8) == (F(3), F(3))

.. _weighted-sum scalarization: https://doi.org/10.1007/BF01197559
