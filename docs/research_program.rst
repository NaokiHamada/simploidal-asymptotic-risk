PyTorch-BSF research program
============================

Long-term objective
-------------------

Given previously unseen data or an unfamiliar black-box optimization
problem, PyTorch-BSF should use active learning to select observations
optimally for a stated objective and evaluation budget. It should
automatically subdivide and merge simplices, revise how cells are joined,
and recover a Bézier space whose domain matches the underlying topology
whenever that topology is identifiable from the available observations.
The result should make the supported resolution and unresolved structural
ambiguities explicit.

For each task, identify the target (data support, intrinsic domain, embedded
image, Pareto set, or Pareto front), available observations, evaluation cost,
and criterion for recovery. The chart domain and its image can have different
topologies when the map has self-intersections. A Pareto set in decision
space and a Pareto front in objective space are also distinct targets.
For exact recovery, specify the intended equivalence, such as homeomorphism
of the support or graph incidence after suppressing degree-two subdivision
vertices. For recovery at finite resolution, state the feature scale and
which structures the claim covers. Matching Betti numbers is one diagnostic.

Operational definition of optimality
------------------------------------

An active policy uses the observations and charged evaluations so far to
choose another evaluation, update the space, or stop. Specify which queries
are allowed, how their costs are charged, which space updates are admissible,
and the action when evidence is insufficient. A recovery guarantee is
relative to a problem class with stated noise, coverage, and feature scales.

For the first budgeted comparison, minimize expected integrated prediction
error subject to a fixed evaluation budget and a stated bound on topology
error. If the bound is infeasible, report the cost–error tradeoff. Define
the evaluation measure, how uncovered regions contribute, and whether the
probability guarantee is worst-case or based on a declared distribution.
For a geometry-only task or an incumbent known topology, the existing
optimal allocation can supply a benchmark. For unknown topology, measure
the value of observations that discriminate between plausible spaces and the
opportunity cost of spending the same budget on fitting. Use the same
allowed observations and cost accounting for all policies in a comparison.
State whether a claimed optimum is an exact optimum, a bound, or an
empirical result for the selected baselines.

Research ownership
------------------

The session pursuing research uses this program to choose and carry out the
next question. Theory, proofs, and reproducibility evidence belong in this
repository. Reusable library implementations belong in `PyTorch-BSF`_.
Treat the ongoing finite-sample risk and optimal-design research as an input
that evolves over time. At the start of a research stage, read the latest
relevant chapters, branch or PR status, and handoff. Coordinate overlapping
questions through the handoff and existing work records. Cite the exact
revision and theorem or experiment used in a claim.

Choosing the next question
--------------------------

1. Identify the current bottleneck under a specific observation model.
   Possibilities include distinguishing two plausible topologies, deciding
   whether to spend an evaluation on exploration or on a known chart,
   choosing a valid split or merge, and estimating the geometry after the
   structure is known.
2. Check which part the latest results already solve. Start by reproducing a
   representative case of the strongest applicable result. If two tasks have
   similar impact, prefer the one that reuses a verified result and has a
   clear proof obligation or benchmark. Additional closed forms are valuable
   here when they improve a design choice, change a budget requirement, or
   supply a controlled reference case.
3. State a bounded deliverable and a decision rule before starting. Examples
   are a lower bound and a matching algorithm for a specified oracle, an
   implementable criterion with a baseline comparison, or a counterexample
   that changes the necessary assumptions.
4. Continue, narrow, or redirect based on the outcome. Record useful partial
   results and counterexamples, and explain what they imply for the next
   decision. A failed candidate or unresolved dependency can make a different
   question the highest-priority one.

Use existing finite-sample results
----------------------------------

* **Known coordinates and candidate topology.** Use conditional risk
  :prf:ref:`thm-finite-design-skeleton-risk` to evaluate feasible allocations
  and individual designs. Use the exact finite-design comparisons and inverse
  moment thresholds in :doc:`advanced/finite_design_risk` to choose tests and
  to distinguish identifiability from finite expected risk.
  The quartic triangle has sharp risk-moment thresholds that distinguish
  nearly collinear interior rows, lines passing close to a vertex, and
  concentration at an edge.
  An interior sampling density bounded by the barycentric product
  suppresses the boundary contributions while retaining uniform evaluation.
  Excessive concentration near the barycenter increases typical risk
  at fixed sample counts.
  For this proper block, a set of fixed interior sites attains
  the global risk optimum when the observations divide evenly.
  Strongly barycenter-weighted evaluation can add the barycenter
  to the optimal support.
  Small uncertainty in the independent boundary fit preserves
  the number of optimal interior sites and can change their positions.
  When boundary noise dominates, a cubature condition controls
  the necessary support size and a seven-site construction matches
  the uniform quartic boundary transfer. The ten-site design in
  :prf:ref:`thm-finite-design-quartic-transfer-optimal-cubature`
  minimizes interior variance among designs with that transfer.
  For the fifth-degree triangle with exact boundary controls and
  uniform random sampling, the mean risk is infinite at six or
  seven readings and finite from eight by
  :prf:ref:`thm-fifth-degree-eight-uniform-sites`. Its upper
  moment bound extends to bounded interior sampling densities.
  When sampling excludes neighborhoods of the triangle vertices,
  :prf:ref:`thm-fifth-degree-trimmed-exact-cutoffs` gives exact
  cutoffs of :math:`1/2` at six, :math:`1` at seven, and
  :math:`n/6` at eight or more uniform readings on the
  remaining region.
  At a total of eight readings, :doc:`fifth_degree_hybrid_triangle`
  proves finite mean risk from four fixed interior sites and four
  uniform sites on the whole triangle, with sharp moment threshold
  :math:`7/6` set by samples near a corner. Using five fixed sites
  on an interior circle and three uniform sites raises the
  threshold to :math:`3/2`.
  For the all-uniform problem, :doc:`fifth_degree_conic_anchor_density`
  gives the density of the five-anchor conic in coefficient space
  and quantifies its singularity near a repeated line.
  The exact positive risk-moment threshold is known for every
  uniform sample count by
  :prf:ref:`thm-fifth-degree-uniform-exact-all-counts`.
  Singular configurations at a corner govern the threshold from six
  through nine readings, with a repeated line at nine. Concentration
  along a side governs the threshold from ten readings, and the
  second moment starts at thirteen.
  For Dirichlet parameters between one and :math:`21/20`,
  :prf:ref:`thm-fifth-degree-weak-dirichlet-exact-cutoffs`
  gives exact cutoffs at every count, governed by the least-penalized
  corner or side. The same result gives sharp side-dominated cutoffs
  for larger counts when the smallest parameter is below
  :math:`3/2`.
  When supplemental coordinates can be chosen,
  :doc:`certified_random_design_repair` uses a fixed reference design
  to enforce a conditional-risk ceiling and gives the asymptotic
  exponent for the expected number of additional readings.
  For fixed sites, use the six-, seven-,
  and twenty-reading benchmarks in
  :prf:ref:`prop-finite-design-fifth-degree-certified-sites`.
  If sites can be randomized around prescribed references,
  :doc:`certified_jittered_interpolation_sites` gives a uniform
  risk bound and a rule for allocating the displacement allowance
  across sites. On glued complexes,
  :doc:`mixed_dimension_jitter` extends this to unequal variances
  and sites on faces of different dimensions.
  With two readings per moving site, :doc:`paired_site_jitter`
  uses reflected offsets to make the risk bound quadratic in the
  displacement and gives a same-budget cubic replay.
  When the derivative can vanish in some chart directions,
  :doc:`quadratic_jitter_degeneracy` gives a smaller acceptance
  exponent under a quadratic condition and verifies it on a loop.
  :doc:`logarithmic_jitter_allocation` determines which sites dominate
  the proposal cost when some acceptance probabilities have logarithmic
  factors.
  With one proper control, :doc:`single_control_boundary_transfer`
  gives exact transfer-matching designs on an interval and a triangle
  and certified bounds in a tetrahedron.
  For the quintic triangle, eight rows also suffice for finite mean
  risk under Dirichlet sampling with all shape parameters at least one.
  The exact moment thresholds for densities bounded by the barycentric
  product are given in
  :prf:ref:`thm-finite-design-quadratic-proper-sharp-moments`.
* **Covariance calibration and repeated readings.** State which noise
  components are shared across readings, which observations calibrate
  them, and whether those observations also contribute to the fit.
  :doc:`covariance_uniform_jitter` gives a sitewise guarantee
  without calibrating the observation covariance, assuming the
  same covariance for the reference and displaced designs.
  :doc:`covariance_interval_risk` gives the exact risk range
  when the covariance lies in a matrix interval around a nominal value.
  :doc:`gaussian_covariance_pilots` obtains that interval from
  paired pilot vectors and charges those readings to the design.
  :doc:`calibrate_batch_correlation` uses Gaussian contrasts to
  calibrate shared replicate noise and reuse the pilot mean.
  :doc:`joint_pilot_fitting_budget` charges calibration and fitting
  to one budget and gives a uniform expected risk guarantee relative
  to the oracle with known covariance.
  :doc:`sequential_pilot_depth` improves that bound when calibration
  can stop in stages near a single change in the optimal batch depth.
  :doc:`pilot_depth_lower_bound` gives an information lower bound
  for adaptive depth selection at that change.
  :doc:`optimal_pilot_transition_rate` matches the lower-bound
  order by choosing the stopping radii for expected prediction risk.
  :doc:`covariance_calibration_break_even` compares the pilot
  expense with proposal savings across repeated fits.
  :doc:`reuse_gaussian_covariance_pilots` gives the conditional
  risk when designs with planned Gaussian replicas are selected
  using their covariance contrasts.
  :doc:`correlated_gaussian_replicates` handles known replicate
  dependence and gives sharp relative-risk bounds with unknown
  common compound symmetry.
  :doc:`replicate_batch_budget` allocates a fixed reading budget
  between independent batches and correlated repeats. It also
  gives the minimax relative-risk allocation and fixed batch
  weights when the shared variance is specified by an interval.
  :doc:`matrix_replicate_batches` extends this allocation to
  nonproportional shared and independent covariance matrices
  given by a convex hull of covariance pairs.
  :doc:`candidate_batch_designs` also allocates readings across
  different candidate geometries, including complementary
  rank-deficient designs.
  :doc:`fractional_batch_designs` bounds the resulting integer
  optimum using sparse fractional allocations and budget-feasible
  rounding and controls the effect of replacing continuous site
  choices by a grid.
  :doc:`fractional_batch_certificates` bounds the optimality
  gap of a proposed budget allocation without an exact solve
  of the fractional relaxation.
* **Allocation under a fixed budget or target risk.** Start with the current
  results for the applicable design family and its constraints. For example,
  :prf:ref:`thm-finite-design-integer-allocation` gives the exact count
  allocation for the separable population objective. State whether an
  allocation is optimal for that objective, for the realized finite design,
  or for an approximation. Record how shared controls transfer errors across
  incident charts and how observation costs enter the budget.
  For prescribed unisolvent sites,
  :doc:`heterogeneous_fixed_site_counts` reduces the exact integer
  allocation under unequal prices to a search of width independent
  of the total budget. The same bound applies when readings have
  already been taken or sites have capped counts, as in
  :doc:`capped_heterogeneous_site_counts`.
  On interval graphs, :doc:`interval_graph_heteroscedastic_design`
  gives conditions on cost and variance under which an optimal design
  still uses exactly as many sites as there are graph controls.
  With independent noisy endpoint estimates, the interval designs in
  :doc:`interval_noisy_boundary_design` characterize how the optimal
  number of interior sites changes with the noise, at every degree.
* **Approximate charts.** Combine the fixed-design bias result
  :prf:ref:`thm-finite-design-skeleton-bias` with the variance calculation
  when their assumptions apply. This gives a common comparison for low
  degree, high degree, and geometric refinement. Changing topology
  introduces additional errors such as missing support or incorrect joins.
  For a quadratic interval, the joint placement and count benchmark in
  :prf:ref:`thm-finite-design-quadratic-degree-budget` gives the exact
  degree-one versus degree-two threshold at every integer budget.
  The pilot in :doc:`interval_degree_pilot` gives the exact Gaussian
  decision error, including a lower bound on pilot size near that
  threshold.
  On a known tree of interval charts, :doc:`tree_mixed_degree_budget`
  optimizes mixed degrees and counts together for the midpoint design
  family, with an example where single-edge degree changes miss the optimum.
  With degree fixed on each edge, the same chapter gives a globally
  optimal probability design for interval graphs.
  For regular graphs with equal edge weights and degrees,
  :doc:`regular_interval_graph_design` reduces the optimum to one interval
  and quantifies how cubic sites change with vertex valence.
  For graphs with several degrees or evaluation weights,
  :doc:`interval_graph_design_types` gives a reduction whenever
  counts by edge type and endpoint orientation are constant within
  each vertex class.
  :doc:`fixed_design_interval_loops` extends optimal placement
  to self-identified edges, including the contribution from both
  endpoint cardinals to the shared vertex.
* **Latent coordinates.** Use :prf:ref:`thm-finite-design-point-cloud-risk`
  for conditional local shape uncertainty under a fixed incidence structure.
  Use :prf:ref:`thm-finite-design-point-cloud-shared-noise` when the same
  observations are reused across faces under that theorem's assumptions.
  Verify local rank and chart assignment before using either result.
* **Response-dependent structural selection.** Check the conditional noise
  assumptions before applying a fixed-design formula after selection. As a
  benchmark, use pilot observations to select structure and design, then
  independently collected observations to fit them. A policy reusing the
  pilot observations for fitting needs its own analysis. Account separately
  for selection failures, approximation bias, and fitting error.

Research sequence
-----------------

The sequence below gives dependencies and candidate milestones. Reorder it
when new results remove a prerequisite or reveal a more consequential gap.

**1. Connect optimal allocation to structural decisions.** Start with
a declared family of one-dimensional candidate domains and one explicit
query model. Include a connected curve with difficult curvature, a curve
with a genuine gap, and cases close to the stated resolution. Use the latest
finite-sample risk or allocation result to choose where to measure within
each candidate. Compare the next query that best improves a fixed fit with
one that best distinguishes the candidate structures. Count discovery,
boundary localization, and estimation against the same budget. A useful
milestone is a condition under which the structural query is preferable,
supported by a bound or a controlled equal-cost comparison. The unresolved
dependency is the reliability and cost of the evidence used to distinguish
a true gap from a smooth but poorly sampled region.

**2. Make refine, coarsen, cut, and join decisions reversible and comparable.**
Define the candidate operations and the measurements that support or
invalidate each one. Exact subdivision and compatible coarsening can
preserve the geometry or domain, depending on their conditions. A cut,
join, or other incidence change can alter topology. Carry transfer or
refitting costs, geometric error, and uncertainty through each choice.
Include evidence that can reverse a premature split or join. Use as
baselines a fixed space, predetermined sampling followed by the same update
rule, and active sampling with fixed topology. These comparisons isolate
the contribution of acquisition and of changing the model structure.

**3. Handle unknown coordinates and richer complexes.** Progress from
curves with known query coordinates to embedded graphs with unknown
coordinates, then to higher-dimensional simplicial or simploidal complexes
when the simpler cases isolate the relevant mechanisms. Check close
nonincident branches, self-intersections, small components, holes, and
shared faces. Compare graph reconstruction with established methods under
the same observation model, such as the procedure analyzed by
`Lecci, Rinaldo and Wasserman`_ for sampled metric graphs. Use existing
graph and embedding experiments as baselines after checking their
source revisions, protocols, and failure cases.

**4. Validate with a black-box optimization problem.**
:doc:`zdt3_dominance_certificates` compares equal-cost adaptive
and uniform queries on the ZDT3 efficient slice.
:doc:`zdt3_joint_structure_fit` charges both structural and
fitting queries and compares degree and allocated prediction risk.
:doc:`paired_degree_validation` allocates independent validation
readings to distinguish the risks of two fitted degrees and gives the exact
minimax error at a hard validation budget under Gaussian reading noise.
:doc:`variance_adaptive_degree_validation` reuses the variance pilots
when known-variance allocation is unavailable.
:doc:`zdt3_hidden_slice` hides the efficient slice in the input box,
charges balanced contrast probes to estimate it, and propagates slice
error to the structural certificates. The next benchmark can relax
the separability of the nuisance-coordinate model while retaining a
reference Pareto set. The two-radius calibration in
:prf:ref:`prop-zdt3-hidden-quartic-slice-calibration` handles unknown
coordinate-specific quartic terms. Vertex probes alone can leave two
different slices observationally equivalent in that model.
Specify whether an evaluation is
an objective or constraint call, a scalarized solve, or another operation,
and charge the corresponding costs to every method. Verify what the chosen
oracle can expose about the target. Compare against an equal-cost
nonadaptive design and an appropriate optimization baseline. Evaluate
decision-space and objective-space recovery separately when both matter.
Proceed to an application with unknown ground truth once benchmarks give a
way to assess the claims and report unresolved regions.

For nonseparable quadratic nuisance coordinates,
:doc:`zdt3_coupled_slice` supplies shifted-center probes with a
finite-budget slice bound. A comparison that varies the spectral
condition and the total budget can now test when the cost of extra
calibration leaves insufficient budget for structural certification.
For strongly convex polynomial nuisance functions,
:doc:`zdt3_polynomial_slice` uses feasible paired paths to measure
the gradient of the nuisance objective, including at the box boundary.
The next comparison can test the tradeoff between using a higher
polynomial degree for calibration and reserving evaluations for the
dominance certificate.

Validation and handoff
----------------------

Define the comparison set, costs, seeds, and success criteria before
inspecting confirmation results. Include failed fits and regions where the
learner abstains. Report topology errors (missed and false components,
cycles or joins as applicable), boundary and geometry errors, predictive
error on a common evaluation measure, and actual cost. For noise and
resolution, check both cases within the claimed regime and the first
plausible failures outside it. Keep tuning instances and confirmation
instances distinct. A finite replay verifies the reported cases. A theorem
needs a proof covering its full stated domain.

At each handoff, record the following in the relevant chapter, experiment
record, or existing issue and link to it from the research work in progress.

* The question, observation model, target, loss and budget, and the current
  blocking decision.
* Reused results, source revisions or PRs, exact applicable assumptions,
  and any mismatch between the result and the new setting.
* The evidence, proof status, commands or artifacts needed for reproduction,
  and the failure cases that still constrain the claim.
* The next bounded experiment or proof obligation, what outcome would change
  the plan, and any overlap with work in progress elsewhere.

Include the runnable replay and the inputs needed for reported results
in the pull request. Before removing a merged worktree or branch,
verify that the replay and inputs are available on the target branch.
Carry forward any distinct replay needed to reproduce an earlier result
when a newer proof or experiment replaces it.

The first checkpoint in step 1 uses noiseless membership queries on an
interval. In :doc:`gap_query_design`, the binary structural decision is
whether a gap exists among disjoint candidates. The chapter gives the
exact worst-case error at a fixed search budget and compares a fixed
budget split with using the remaining observations to fit the geometry
as soon as a gap is detected. Keep the binary decision, gap localization
and geometric prediction as separate outputs.

For noisy membership on the same candidate list, the chapter also
gives a hard-budget policy and a lower bound for nonadaptive queries.
At fixed error and in the stated noise regime, adaptivity saves a
logarithmic factor in the number of candidates. The same chapter
now covers unknown gap locations through a minimum gap width, gives
the localization cost after a noiseless hit, and gives a prediction
bound for fitting on the estimated support after noisy localization.
All phases share one hard budget. Multiple independent candidate
gaps give a separate benchmark. In the noisy model, even recovering
the component count requires the same budget order as recovering all
cuts. A grid under minimum feature lengths gives known-coordinate
localization for several gaps. An explicit split or join that
changes the geometry is analyzed in :doc:`seam_design`. The seam
comparison gives a risk threshold for a shared control and bounds
the cost of deciding which side of it applies. Ordered candidate
joins now have an exact finite-risk partition baseline and an
example where greedy edits fail. For independent seams, a pilot
with adaptive allocation has a simultaneous certification budget
and a matching per-seam information lower bound up to confidence
and scheduling factors. Competing partitions now have a confidence
bound whose second-stage pilot allocation is exactly optimizable.
A directional Gaussian comparison gives a different exact pilot
allocation for two fixed competitors and accounts explicitly for
the quadratic remainder. The reproducible three-chart comparison
records certification, wrong decisions, and excess risk under a
declared fallback. :doc:`pareto_oracles` gives an explicit
oracle separation for Pareto component recovery and a case with
the same front and different decision-space topology.
:doc:`passive_topology` then gives weak-component detection
benchmarks with latent chart labels, unknown normal translation,
unknown direction, and unknown measurement covariance. The chapter
also prices reference observations and compares passive sampling
with a controlled-window oracle. A moment-matched construction
gives a finite-resolution lower bound for detecting extra support
components under Gaussian measurement noise. Deconvolved Hankel
matrices give a component-count certificate in the known-width
family, and signed moments give endpoint guarantees with unknown
widths for a piecewise uniform density. A confluent moment
certificate extends endpoint recovery to piecewise polynomial
densities with explicit boundary-derivative margins.
:doc:`projected_chart_geometry` shows how to recover curved graph
charts after finding separated intervals in a known projection.
It also identifies polynomial sheets from population mixed moments
when they share a projected interval. A local Hankel pencil bound
certifies sheet values where ordinate gaps and densities satisfy
stated margins. Incidence at a crossing can remain ambiguous.
A covariance pilot and rotation bounds quantify the extra moment
error from an estimated projection under a graph and eigengap
condition. The covariance-weighted mixed-moment fit gives an exact
oracle baseline, a finite-risk bound under an independent
covariance pilot, and an explicit quadratic benchmark. A fixed-budget comparison tests
learning the moment weights from the same cloud with two folds,
including slight density misspecification. A low-order moment Jacobian identifies the chart pipeline locally,
and five marginal moments identify two uniform support intervals
globally. A covariance calculation compares estimating the support
and fitting the geometry on common rows with the best independent
split. The finite comparison uses
coarse support initialization and shows endpoint bias from a density
tilt even when the solver converges. Extra marginal
moments quantify the local power to diagnose the tilt. A
first-order correction removes its local geometry bias, with
different moment weights for detection and geometry. A finite
comparison with known noise and oracle weights measures the power
gain. With a locally unknown noise variance, an additional
tangent gives the information cost of eliminating the nuisance.
The allocation theorem accounts for the raw-row cost of repeat
measurements. Reuse of the group means gives a different
information comparison and a finite search for the best common
repeat size. Mixing singleton and paired observations gives
a certified improvement over every common size in two examples.
A Gaussian offset shared within each repeat group supplies an
additional nuisance direction. A single residual can then lose
all local tilt information regardless of the repeat design.
Repeating at the same latent coordinate after independent resets
restores tilt information in the low-order case. The cost
calculation compares the number of resets with readings per reset.
Independent reset contrasts supply variance intervals for
pilot-based selection. The information guarantee and benchmark
charge the pilot against the full budget.

Unknown symmetric noise
cumulants can remove the tilt signal of a variance-only contrast.
Independent repeat pairs identify the error law at the level of
the needed moments and restore local information. A joint paired
covariance gives a plug-in test and a separate finite moment
radius. The simulation shows the false-rejection cost of a
variance-only correction.

A kurtosis condition permits learned variance envelopes, with a
matching generic sample order for one feature. Propagating
featurewise radii instead of a common bound reduces the
two-interval radius by more than a factor of three. A bounded
Gaussian scale mixture admits a pilot for one variance that
bounds every needed power variance. A scalar paired contrast
has an exact product remainder in the pilot errors and a
quadratic allowance for coarse support. Its reference variance
is much smaller than the featurewise bound. Separate moment and
variance pilots give explicit budget orders and an exact scalar
allocation search. At the benchmark signal, these conservative
radii still need far more pairs than the asymptotic test. The
clipped empirical Bernstein rule uses only the moment pilot
and prices its fourth-moment envelope explicitly.

A coarse uniform null family can bound the fourth moment much
more tightly than a supremum over individual latent positions.
The simulation shows the resulting gain in finite rejection
rates. A confidence interval for a two-scale mixture weight
gives exact fourth-moment and pilot-product envelopes.
Expanding the joint null mean retains sign cancellations when
the noise weight and support are uncertain.

The first three moments of the normalized pair scale recover both
raw component variances and their mixture weight. Upper and
lower bounds separate the cost of detecting scale variation
from the harder cost of recovering its mixture weight. A Bernstein
certificate bounds the test fourth moment from a few calibrated
scale moment intervals, without fixing the number of scales.
Charging the calibration sample favors learning just the mean
scale in the conservative benchmark. The paired simulation validates the learned-envelope test using
actual pilot intervals and observed main variance for two-scale
and three-scale noise.

:doc:`projected_singleton_identifiability` identifies a compact
signal law and a noise law with an isolated largest scale from the
singleton population distribution. Finite moment prefixes can
agree with different noise laws when the signal degree is
unrestricted. A Wronskian gives a sufficient finite moment count
under endpoint, degree and scale-count caps. For resolving a short
uniform interval, matching upper and lower bounds separate
singleton and paired sample orders. Independent pairs recover the order available with known
variance. Gaussian quadrature and a monic polynomial norm
give matching rate orders for uniform width with a finite
alternative noise scale count, even when the point null
has an arbitrary bounded scale law. A finite reciprocal moment matrix distinguishes shapes that retain
the full width exponent from shapes with an earlier obstruction.
Triangular and symmetric beta shapes retain the former case.
A delayed-cumulant argument resolves one singular family,
including continuous compact shapes with arbitrarily late
first non-Gaussian cumulant. For unknown symmetric shapes
and single Gaussian noise, the exact worst singleton exponent
follows from the largest Hermite quadrature node allowed by a
positive variance floor. Independent pairs retain the fourth-power
order. Allowing bounded Gaussian scale mixtures under the
point null changes the sharp singleton exponents. The largest
ten variance-floor thresholds were certified exactly by
univariate polynomials at odd Hermite quadrature orders.
Between consecutive thresholds the exponent is constant,
and at a threshold it exceeds the exponent immediately above
it by four. With a per-site repeat cap, a pair of split-batch
means gives the optimal raw and site budget orders for width
detection. A posterior-martingale lower bound covers adaptive
site selection. Under a shared offset, independent resets
reduce the experiment to a repeat test on reset means with
variance equal to the offset variance plus the averaged
reading variance. A second-moment bound on the precision
spent at each site yields the minimax cost with arbitrary
adaptive resets and raw readings, including a binding reset
cap. A fixed batch and repeat group attain the order.

For a bounded
persistent site effect, a known variance ceiling gives an exact
identifiability boundary and a squared penalty as latent variance
approaches that ceiling. The repeat and reset allocation remains
order-optimal up to that common factor. Independent reference
sites that share the offset law identify the latent variance
contrast. Their sharp cost is a finite search over readings per
reset and resets per site, with a lower bound covering adaptive
allocation. A reference that shares both the target site's
persistent offset and its current reset offset cancels both by
subtraction. The resulting second-power regime has matching
reading, reset, and opening costs. If the same-site reference
requires a separate reset, the independent-reset cost order
returns. At the smallest reset caps, within-mode differences
calibrate target and reference noise separately before a
bounded characteristic-function contrast.

In :doc:`projected_mode_switch`, a bound on negative
correlation with the latent shape gives an exact variance
threshold for identifiability and a matching squared margin
penalty below it. A third same-reset mode that probes the
residual restores identifiability, with sharp costs governed by
its sensitivity when the residual could fully cancel the signal.
Below the cancellation boundary, a cross-covariance with a
weak calibration yields sharp adaptive costs at shallow and
deep repeat caps. When the target becomes well observed
before the calibration does, partial correction attains the
linear precision budget. The integer design and matched-budget
simulation are reproducible. In :doc:`projected_reset_pilot`, one
probe per cost tier learns an oracle-competitive reset schedule
without separate variance-component estimates. The next checkpoint
is measurement drift across pilot and test sites. A randomized
two-reset comparison allows predictable variance drift by slot
and mode under conditional centering. With fourth-moment control
it retains the fourth-power order. With only conditional second
moments the sharp order for two or three resets is sixth power,
whereas four resets suffice for the fourth-power order. The
intermediate moment bounds give explicit upper and lower exponents.
In :doc:`projected_offset_moments`, a moment bound on the
persistent effect gives a sharp interpolation at two resets
when its moment cap has at least the order of the reset-error
moment cap. Three resets recover the fourth-power order with just
a persistent second-moment bound. The next checkpoint is to
close the gap for intermediate reset-error moments when the
persistent effect remains unbounded. Matching conditional
noise moments across modes closes that gap at two resets,
without requiring the noise laws to agree. The general
unmatched-moment comparison remains open.

In :doc:`projected_scale_estimation`, an adaptive pilot learns
the repeat depth for estimating an unknown root-variance scale.
The expected squared risk is minimax with a hard raw-reading
budget and no logarithmic loss. Any predetermined schedule
pays a logarithmic penalty when repetitions are plentiful,
and a common depth loses more. A priced-site extension keeps the adaptive minimax rate and
starts its pilot at a depth that accounts for the opening price.
The priced nonadaptive cost adds a logarithmic term; it matters
when opening and cap costs do not dominate. The next checkpoint
is a finite-budget comparison. The hierarchical-reset estimation
rates also account for reset and site charges. Reoptimizing the integer reset schedule at each pilot scale
gives a sharp adaptive risk bound uniform over large
reading-to-reset variance ratios. A predetermined design has
a logarithmic cost tied to its range of useful site precisions.
The next checkpoint is to estimate latent scale when reference
calibration is needed for a persistent offset. An oracle envelope in
:doc:`projected_reference_scale` resolves the adaptive risk with
independent references, including a persistent variance that
changes with the budget. The predetermined risk is characterized
by a fractional allocation problem and a hard-budget rounding
rule. A reproducible linear-program comparison shows how the
persistent variance can narrow the adaptive advantage. The next
checkpoint is to compare allocation and fitted-scale error in a
finite calibrated acquisition experiment.

In :doc:`projected_latent_axis`, adaptive repetitions estimate
both the width and orientation of a rank-one latent component.
The minimax root-covariance risk accounts for ambient dimension
and a repeat cap. Under Gaussian noise a cheaper trace pilot
retains that rate and a finite-budget benchmark records where
a common depth is competitive. The next checkpoint is the
extension to several directions. In the Gaussian axis model the
predetermined-depth penalty is limited to the scalar scale
term even though the direction must also be learned.
Several comparable latent widths extend the adaptive rate by
a rank factor. For separated eigenvalues a fixed-depth Gaussian
projection retains latent variance at the minimax order when
ambient dimension dominates the log confidence term. The next
checkpoint is root-covariance estimation at separated widths.
With known axes and scale bands, a convex allocation in
:doc:`projected_separated_allocation` gives sharp summed scale
risk and quantifies the repeat-depth penalty for widely
separated components. A finite-budget simulation compares
its integer schedule to the best common depth. The next
checkpoint is the effect of uncertainty in the supplied axes
and scale bands. A conditional transfer bound separates the
allocation risk from leakage and rotation errors of an axis
pilot. A separate bandwise estimator recovers the full root
covariance at bounded rank. Weighting spectral-band pilot errors
by their energy removes the confidence logarithm, including at
low dimension. The next checkpoint is growing rank and the
depth costs of estimating many unknown spectral bands. With known
rotation planes and supplied eigenvalues, :doc:`projected_spectral_rotation`
determines the optimal angular risk over predetermined schedules up to
universal factors. It gives a geometric-mean repeat-depth rule for
a single pair of nonzero variances. The next checkpoint is to estimate
the rotation planes as well as their angles. A complementary Gaussian
model in :doc:`projected_gaussian_screening` shows that screening
sites by their initial response and targeting fresh repeats yields
a logarithmic angular gain at fixed known width. Its adaptive lower
bound uses a cap on the contribution of every latent site. The next
checkpoint is to quantify how much of the gain survives when the
latent distribution or the width is unknown. At supplied Gaussian
variance, :doc:`projected_weak_gaussian_screening` identifies the
variance-normalized cap that controls this gain, including the
regime in which predetermined acquisition is order-optimal.
The next checkpoint is adaptation to unknown variance and the
dimension needed for the initial line estimate. With unknown Gaussian
variance, :doc:`projected_unknown_gaussian_screening` gives a trace
pilot that preserves the angular bounds in the resolved regimes,
and states the finite-budget limitation on pointwise covariance-root
risk near the zero-width model. The next checkpoint is to understand
whether directional screening helps when the initial PCA pilot
cannot resolve the axis. :doc:`projected_weak_direction_pilot` shows
that the weaker pilot overlap available in high dimension is enough
when the screening measurements are averaged at a deeper scale.
This gives the sharp Gaussian angular rate at every dimension and
for unknown positive width. The next checkpoint is whether the
adaptive gain can be certified from the observed latent tails
without assuming a Gaussian law. At unit latent variance,
:doc:`projected_tail_screening` gives the sharp angular gain as a
power of the logarithm of the repeat cap for two-sided Weibull tail
bounds, and shows that bounded latent amplitudes give no growing
gain. The screening procedure does not require the tail exponent.
The next checkpoint is finite-data validation of the tail condition
and the choice between fixed and screened designs.
:doc:`projected_held_out_screening` gives a finite-budget obstruction
to certifying the global tail and a split-repeat validation test for
the loss ordering of two fitted directions. For the absolute angular
tolerance used by the chart certificate,
:doc:`projected_angular_validation` gives sharp predetermined
validation cost under independent rank-one Gaussian calibration.
At fixed axial variance the same chapter proves that adaptive
selection lowers validation cost by a logarithmic factor and gives
an exact conditional null test with unknown noise variance.
:doc:`axial_adaptive_validation` matches the upper bound at vanishing
variance when the repeat decisions use only longitudinal measurements.
At bounded transverse dimension the same order holds for unrestricted
acquisition. The remaining lower-bound question uses growing dimension
with a small normalized repeat cap.
For affine charts, :doc:`implicit_affine_support`
provides a projection-free route from noisy point-cloud moments to
the occupied intervals, even when supporting lines cross. The same
moment matrix gives a boundary estimate of isotropic reading noise.
:doc:`implicit_polynomial_graph_support` extends this recovery to
curved polynomial graphs with independently unknown directions, and
gives fixed-margin support stability. With nonzero endpoint density
and nonzero separating weights at the endpoints, :doc:`parametric_implicit_endpoints`
reaches parametric endpoint accuracy. For two uniform quadratic arcs
the endpoint fit needs no higher moment degree than the curve fit.
On a finite crossing example, the factor-constrained moment residual
with a local initializer approaches the true-factor endpoint accuracy.
Projecting the smallest Gram eigenvector is much less accurate. A
random-subset initializer on independent data also supports refinement
on the crossing fixture. The next checkpoint is to validate the recovered
image support over a range of curvature and intersection margins, and
quantify when the moment fit should report an unresolved structure.
:doc:`unlabeled_union_support_validation` validates the
geometric union of fitted occupied chart regions and compares
sequential and fixed-depth readings at crossing quadratic arcs.
:doc:`refined_chart_validation_envelopes` links support
resolution to chart subdivision, fit error and reading noise.
:doc:`noisy_hausdorff_calibration` supplies an independent
noisy-reference allowance under a lower bound on local
sampling mass, and balances reference openings with repeats.
:doc:`reverse_support_validation` checks whether the true
support reaches all parts of the fitted candidate.
:doc:`anisotropic_union_validation` uses fresh paired readings
to calibrate directional noise and gives a facet-specific lower bound.
:doc:`wishart_repeat_deconvolution` supplies unbiased multivariate
moments at predetermined repeat sites with unknown anisotropic
Gaussian noise, using the site means and their independent pooled
residuals. The common-depth second-moment cost and the optimal
weights at mixed depths are explicit. When the repeat cap can
accommodate the moment degree, :doc:`independent_repeat_moments`
provides calibration-free deconvolution for independent
non-Gaussian reading errors with only covariance bounds. Its
cost formulas identify the optimal common depth for each moment. A
mixed-cumulant construction gives a lower-repeat route when higher
error moments are available. :doc:`held_out_implicit_support`
validates the omitted mass outside occupied arcs at a stated
spatial resolution, including points beyond the endpoints on a
correct full graph. It separates a low-degree full-curve check
from the higher-moment certificate for occupied support. Along one
interval it gives the sharp exact-moment omitted-mass bound and a
matching exponent scale for single readings with fixed Gaussian noise.
:doc:`adaptive_omitted_mass_testing` gives the sharp omitted-mass
threshold when the repeat cap permits logarithmic depth. Adaptive
stopping then reduces the detectable mass from order
:math:`\log(N)/N` to order :math:`1/N`. Below logarithmic depth,
common-depth testing and an adaptive lower bound agree on the exponent
scale of the separation threshold. :doc:`priced_omitted_mass_testing`
includes the cost of opening sites and identifies when that cost
absorbs the high-cap advantage of adaptive repeats. When validation
queries can name a chart, the same analysis yields an explicit optimal
allocation for a weighted omitted-mass target across charts. For
passive chart labels the limit depends on the least omitted
mass visible under the sampling mixture.
:doc:`adaptive_repeat_calibration` shows how fresh contrasts preserve
unbiased Gaussian deconvolution after response-dependent batch selection,
and exhibits the bias from reusing a selected screening reading.
For omitted-mass testing it gives thresholds uniform in both
the opening price and reading variance, with an adaptive
test calibrated by fresh repeat pairs. :doc:`shared_validation_geometry_budget`
then combines support validation with a verified first-reading
geometry risk bound, giving an explicit allocation when the target
omission tolerance translates to per-chart count floors.
:doc:`general_omission_budget` gives the exact feasibility budget
for arbitrary omission tolerances and a linear-size convex
formulation of the geometry allocation.
:doc:`exponential_omission_allocation` optimizes the exact
product bound for high-confidence validation and proves its
adaptive lower bound when an opened site reports a hit.

A seeded single-chart experiment charges projection and interval
training before comparing adaptive and fixed-depth validation. A
three-chart known-coordinate experiment additionally charges fresh
noise calibration and reuses the validation first reads to estimate
the chart translations. With a bound on chart contamination, a
median pilot removes the requirement for clean pilot point labels.

:doc:`noisy_chart_labels` describes what an independent,
misclassified chart label can identify and gives a sharp
two-chart support-testing budget, including the separate
reference cost of learning the label error rate.
:doc:`repeated_chart_labels` shows when independently
refreshed labels restore the linear inverse-omission budget
and identifies the corresponding fixed-depth penalty.
:doc:`position_dependent_chart_labels` allows the proxy
channel to vary along a chart and computes the sharp
validation cost near a coordinate where its accuracy vanishes,
both for passive sites and for chosen positions.
:doc:`position_dependent_repeat_labels` gives the joint budget
with position-dependent accuracy and adaptive repeat labels.
:doc:`calibrating_position_dependent_labels` quantifies the
reference budget for learning an unknown label accuracy scale,
and shows how independent label repeats remove the need for
trusted chart references in this model.
:doc:`nonparametric_label_calibration` allows the unknown
accuracy to vary within a power-law envelope and computes
the optimal reference budget for single proxy labels.
:doc:`heterogeneous_proxy_reliability` allows reliability to
vary across latent sites and gives exact repeat-cap
identifiability bounds for omitted mass. It also computes a
finite-sample certificate for the repeated-label count distribution.
The remaining budget question is when a small repeat cap is enough
for identification but still makes validation expensive.

The next integrated experiment fits occupied arcs without supplied
chart coordinates or trusted point labels. Compare independent proxy
labels with chart assignments from the fitted geometry, including
cases where the latter share errors with the coordinate estimates.
:doc:`geometry_assignment_coordinate_reuse` isolates this dependence
in a two-chart Gaussian model. It quantifies the bias from reusing a
reading and gives the correction, risk and calibration budget when
fresh repeat pairs identify the error covariance.
At one fixed total budget, compare common-depth and sequential
validation as curvature, intersection margin, omitted mass, and
distance past the fitted endpoint vary. Account for endpoint and
angular padding. Report false structural decisions, inconclusive
outcomes, and charges for training, calibration and validation.
Use the known-coordinate fitting risk as a geometry reference
when it is available.


Publication
-----------

Choose a venue when there is a coherent, defensible contribution. Establish
the closest prior work from primary sources, state which result, algorithm,
or reproducible finding is new, and check that every main claim has support
commensurate with its scope. A restricted theorem with a clear practical
implication can justify a focused paper. Broader empirical claims require
comparisons and independent confirmation that cover the claimed settings.

Use one dedicated Git repository per paper. Keep the manuscript, supplement,
and submission and reproduction materials together in that paper's repository.
Keep reusable theory and exploratory results in this research repository and
cite the exact revisions used by the paper. Use the same paper repository for
revisions and resubmissions.

Compare venues using their current scope, readership, review criteria,
deadlines, length, and artifact policies. Record the choice and rationale,
then prepare the formatted manuscript source and PDF, bibliography, figures,
supplementary proofs and experiments, reproducibility package, and required
declarations or cover letter. Give the authors the exact remaining decisions,
including author order, acknowledgments, conflicts, disclosure and submission
details where applicable. The human authors perform the final review and
submit.

.. _PyTorch-BSF: https://github.com/opthub-org/pytorch-bsf
.. _Lecci, Rinaldo and Wasserman: https://www.jmlr.org/papers/v15/lecci14a.html
