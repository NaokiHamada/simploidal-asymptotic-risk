.. prf:proposition:: Conditioning a tight vertex cover on a small boundary
   :label: prop-finite-design-small-boundary-tight-cover

   Let :math:`H` be a finite simple undirected graph with unit vertex
   prices, let :math:`B\subseteq V(H)`, and let :math:`C_i` be the
   vertex sets of the connected components of :math:`H-B`.
   For each :math:`F\subseteq C_i`, let :math:`t_i(F)` be the
   minimum size of a cover of :math:`H[C_i]` containing :math:`F`.
   Then

   .. math::

      \operatorname{vc}(H)
      =
      \min_{\substack{U\subseteq B\\U\text{ independent in }H[B]}}
      \left\{|B|-|U|+
        \sum_i t_i\bigl(\{v\in C_i:N_H(v)\cap U\ne\varnothing\}\bigr)
      \right\}.

   If :math:`H[B]=K_{a,b}` with :math:`a,b>0`, exactly
   :math:`2^a+2^b-1` distinct excluded boundary sets need checking.
   The minimization returns a minimum cover and hence, when
   :math:`H` is the tight rounding graph of
   :prf:ref:`prop-finite-design-mixed-cover-rounding`,
   an exact integer rounding of the supplied optimal half-integral
   witness.

.. prf:proof::

   For any cover, its excluded boundary set :math:`U` is independent
   in :math:`H[B]`. Each private vertex adjacent to :math:`U` must
   be covered. In each component the selected private set therefore
   lies among the choices defining :math:`t_i`. Conversely, take
   all of :math:`B\setminus U` and the optimizing private cover for
   every forced set. Edges between boundary vertices are covered by
   independence of :math:`U`. An edge from :math:`U` to a private
   vertex is covered at the private endpoint, and every private
   edge lies entirely in one component. This proves the formula and
   reconstructs a minimizing cover. For a complete bipartite
   boundary, an independent set is a subset of one shore, with the
   empty set present in both enumerations.

   Write :math:`k_i=|C_i|` and :math:`e_i=|E(H[C_i])|`. To construct
   the table, first set the value of a private mask equal to its
   cardinality when it is a cover, and to a sentinel larger than
   :math:`k_i` otherwise. For each private bit, replace each value
   by the smaller of its current value and the value for the mask
   with that bit set, retaining an attaining cover. After processing
   a set of bits, the table permits adding any subset of exactly
   those processed bits. At completion this is the minimum over
   all supersets of the mask. The full private set is always a
   feasible superset, including for an isolated private vertex.
   Thus private table construction takes
   :math:`O((1+k_i+e_i)2^{k_i})` time and :math:`O(2^{k_i})`
   entries. Each local vertex stores its boundary-neighbor mask.
   The forced mask for :math:`U` follows by one intersection per
   private vertex. A component with no incidence to the shore
   under enumeration contributes the constant :math:`t_i(\varnothing)`.

With a supplied boundary and machine-word masks that fit its vertices,
building the component and port data takes linear graph traversal plus
any desired vertex ordering. After local table preparation, the streamed
shore enumerations take
:math:`O(2^a(1+\sum_{i:C_i\sim B_L}(1+k_i))+
2^b(1+\sum_{i:C_i\sim B_R}(1+k_i)))` word operations, where
:math:`C_i\sim B_s` means an edge joins them. No exponential number
of boundary states need be stored. For wider masks, intersections and
representation sizes carry the corresponding word-width factor.

Identical labeled signatures can optionally be grouped. One signature
contains the ordered private adjacency and the ordered masks of
neighbors in the fixed boundary indexing. After the component incidence
scan, an explicit signature occupies
:math:`O(k_i^2+k_i\lceil |B|/w\rceil)` machine words in a direct representation,
where :math:`w` is the word size. In a canonical local vertex order
it can be constructed with an additional
:math:`O(k_i\log k_i+k_i^2+k_i\lceil |B|/w\rceil)` word operations
once local rows and incidence masks are available. In that case use
the signature multiplicity in the sum and keep the original ordered
component vertices for recovery. This grouping requires equality of
the selected representations, so graph isomorphism testing is unnecessary.
The current package route evaluates each component directly and its
work allowance takes no credit for repeated signatures.

**Exact examples.**
Fix :math:`s\in\{10,11\}`. Start with a complete bipartite boundary of
shores labeled :math:`L_0,\ldots,L_{s-1}` and
:math:`R_0,\ldots,R_{s-1}`. For each index
:math:`j=0,\ldots,s-1` attach a private triangle and a private
four-vertex clique. In a clique of size :math:`k`, its :math:`r`-th
private vertex has one boundary neighbor of index :math:`j+r\bmod s`,
where :math:`0\le r<k`. Use the left shore for every port when
:math:`j\equiv0\pmod3`, the right shore for every port when
:math:`j\equiv1\pmod3`, and the left shore for even :math:`r` and
right shore for odd :math:`r` when :math:`j\equiv2\pmod3`.

Each private clique requires :math:`k-1` selected vertices and pays
one more exactly when none of its ports is selected. A boundary cover
contains a whole shore, so it has at least :math:`s` selected hubs.
If the left shore is fully selected, the three right-only triangles
with indices :math:`1,4,7` have mutually disjoint port triples.
Each triple requires either an additional selected right hub or an
extra selected private vertex. If the right shore is fully selected,
the left-only triangles with indices :math:`0,3,6` give the same
lower bound. Thus the cover needs at least :math:`6s+3` vertices.
Selecting the left shore plus :math:`R_1,R_4,R_7` meets this bound.
At :math:`s=11` the extra right-only index ten wraps its ports and
contains :math:`R_1`. All left-only and alternating-port pieces meet
the chosen left shore.

Put integer demand three on every edge. Assigning :math:`3/2` at
every vertex gives an optimal real witness. A dual certificate gives each
boundary edge weight :math:`1/s`, each private triangle edge
:math:`1/2`, each private four-clique edge :math:`1/3`, and each
spoke weight zero. The incident dual weight is one at every vertex.
All vertices are fractional and all edges are tight, so the exact
integer budget is :math:`9s+(6s+3)=15s+3`.

These integer demands arise in the public sampling API by using
eight distinct degree-one vertex faces per block, creating a unit-chart
weight on the sixteen faces of each incident block pair, and taking
target :math:`1-3/32=29/32`. With :math:`t_i\le3` extra rows at a
block, its optimal distribution puts one extra row on each of
:math:`t_i` distinct faces. The chart score for edge :math:`ij`
is then :math:`1-(t_i+t_j)/32`. Unit floor counts and convexity of
reciprocal counts justify equalizing each block with fixed total.
A block with more than three additional rows can be reduced to
three distributed increments while keeping every incident chart
feasible, even if the other endpoint uses only its floors.
The additional budgets are therefore 153 and 168, with corresponding
overall row totals 873 and 960.

**Package admission and evidence.**
At production-equivalent PyTorch-BSF commit
``353fba7a2f15ce3bdfbcb0c8234cdd616ea4ebd9`` the specialized path
runs on the connected tight fractional-rounding graph. It derives the
boundary from vertices of degree greater than four, on the branch
where the remaining degrees are exactly :math:`\{3,4\}`, checks
at most 24 boundary vertices with both complete bipartite shores
nonempty, and requires each private component to have at most four
vertices. The theorem also holds for supplied boundaries without
these recognition restrictions.

The package reuses the degree partition and existing adjacency. In
the bounded discovery pass, the partition and subsequent visits
account for at most two vertex passes and both incidences of each
edge. Discovery is limited by the existing :math:`4|E(H)|` credit
associated with the avoided generic connected-component decomposition.
Private cover tables and their masks are constructed after the full
allowance is checked. In the implementation, with discovery charge
:math:`d`, the full cover quote is

.. math::

   d + 12(|V(H)|+|E(H)|)
   + \sum_i8(k_i+1)2^{k_i}
   + \sum_{S\in\{B_L,B_R\}}2^{|S|}
       \left(1+\sum_{i:C_i\sim S}(5+2k_i)\right).

The empty excluded mask is visited once per shore in this quoted
streaming implementation. Admission requires this entire quantity
in addition to the pre-existing row-reconstruction reserve.
Structural rejection and an underfunded quote leave the real solver
meter and generic fallback inputs intact. The quote is sufficient
for this specialized route. At a tighter work cap or outside the
shape restrictions, the theorem still identifies the mathematical
optimum, while the package may fall back or reach its work limit.

For the 20-hub graph discovery used 700 of 1040 credited units and
the full cover quote was 335396. For the 22-hub graph those numbers
were 792 of 1188 and 707624. The preceding package commit
``d40cfceb56495e8fa8d8ee92b697842ea4275ba6`` hit the work limit
at both positive boundaries. The new public path returned exactly
873 at cap 153 and 960 at cap 168, and rejected caps 152 and 167
as infeasible. Both pairs were checked with original labels and
``Random(3)`` relabeling, checking each chart with exact rational
arithmetic whenever a design was returned. This is a measured work
boundary. A 24-hub member of the same family passes structural
recognition but has a cover quote of 1598024, exceeding the default
work limit, so this specialization does not certify its execution.


