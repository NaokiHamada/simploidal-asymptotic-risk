# Recovered experiment evidence

This collection preserves 98 saved experiment records and 122 Python scripts,
including imported helpers. The records cover exact finite comparisons, seed-based
holdouts, counterexamples, and simulation results. The worktree names group the
records with their inputs and checkers. The [manifest](manifest.json) records the
original paths, SHA-256 digests, and the Git heads where the files were recovered.
A recorded worktree head gives the recovery location. Use the revision recorded
inside a report as the run revision when the report provides one.

The [worktree archive](worktree-archive/README.md) preserves the original review
transcripts, validation scripts, and provenance from the two retired ZIPs.

The scripts retain their experiment inputs and seeds. Paths have been adapted to
the archived layout, including cross-worktree imports. The text is stored in UTF-8
with LF line endings. Workstation path prefixes have been removed. When identical
records were recovered from several worktrees, the manifest lists their locations
beside the retained copy. A helper recovered from an external scratch directory
has a content digest and no worktree head.

## Exact coefficient and seam-pilot replays

From the repository root with the [test requirements](../../../requirements-test.txt)
installed, run the existing [research tools](../../../tools/risk_research/README.md).

```sh
evidence=research/evidence/2026-12-05
python -m tools.risk_research.proof_checks replay "$evidence/simploidal-asymptotic-risk/scratch/harness-validation/graph-replay-input.json"
python -m tools.risk_research.proof_checks replay "$evidence/simploidal-asymptotic-risk/scratch/harness-validation/simplex.json"
python -m tools.risk_research.seam_pilot_benchmark --seed 104729 --replicates 1000
```

| Record | Exact scope |
| --- | --- |
| Graph replay | The six recorded coefficients on the embedded three-vertex graph with four edges, including two parallel edges and two loops. See [assembled skeleton risk](../../../docs/advanced/simploidal_risk.rst) (`thm-skeleton-assembled-risk`). |
| Simplex replay | Twelve comparisons with three vertices, degrees 1 through 4, and skeleton dimensions 0 through 2. |
| [Seam-pilot output](risk-adaptive-seam-pilots/scratch/seam-pilot-benchmark.json) | The documented Gaussian seam experiment with seed 104729 and 1,000 replicates per shape-scale combination. There are 21,000 runs at each budget, 156 and 492. See [seam design](../../../docs/seam_design.rst) (`thm-seam-adaptive-pilot`, `prop-seam-directional-pilot`). |

The [Sage smoke record](simploidal-asymptotic-risk/outputs/ci-pr-1-sage/sage-smoke.json)
is accompanied by its Ore algebra revision and Conda package list. The
[environment guide](../../../tools/risk_research/README.md#install-the-symbolic-environment)
describes the Sage/Ore setup and verification commands.

## Projected-moment validation scripts

Run these scripts from the repository root in a Python 3.11 environment with
NumPy 2.1.1, SciPy 1.14.1, and SymPy 1.14.0. They preserve the original
quadrature and simulation checks for the experiments in
[projected chart geometry](../../../docs/projected_chart_geometry.rst).

```sh
evidence=research/evidence/2026-12-05
python "$evidence/risk-moment-matched-components/scratch/projected-risk-oracle.py"
python "$evidence/risk-projected-moment-pilots/scratch/pilot-experiment.py"
python "$evidence/risk-local-chart-pipeline/scratch/local-inverse-pilot.py"
python "$evidence/risk-projected-density-diagnostics/scratch/finite-diagnostic.py"
```

The quadrature oracle compares three weighting rules at projected noise standard
deviations 0, 0.05, and 0.12. The other scripts fix their Monte Carlo seeds and
print summaries for cross-fitted moment weights, local inverse recovery, and
density misspecification, respectively. The manifest gives the recorded
worktree head and the original file digest for each script.

## Historical allocation and transport checks

Run stand-alone checkers with Python 3.11 from their experiment group directory.
The file name often matches the result file stem. For example, run this from the
repository root.

```sh
cd research/evidence/2026-12-05/risk-blockwise-concentrated-clone-imbalance
python scratch/blockwise-clone-check.py
```

The three checkers below load their recovered helpers directly from the
[graph replay package](../2026-12-06/legacy-graph-replays/README.md).
Run the commands from the repository root.

```sh
python -B research/evidence/2026-12-05/risk-hub-nets-directed-forest-release-preview/scratch/forest-parent-cap-control.py
python -B research/evidence/2026-12-05/risk-r257-integral-leaf-caps-preview/scratch/check-fractional-diagonal-net.py
python -B research/evidence/2026-12-05/risk-r271-fixed-rank-diagonal-pricing-preview/scratch/r271-cap-sensitive-review.py
```

The manifest preserves the original SHA-256 and records a separate
`replay_sha256_lf` digest for the path-only revisions. Scripts that import
project code require the repository
root on `PYTHONPATH`. Where the checker uses PyTorch-BSF, NumPy, or SciPy, install
the corresponding library in the experiment environment. Check any revision in
the report against that checkout before comparing results.

The [R254 trace checker](risk-r254-crossing-density-replay/scratch/r254-assert-claims.py)
can validate its five saved tables without PyTorch-BSF. Run it from
`risk-r254-crossing-density-replay`. Its separate public-path probes require the
historical PyTorch-BSF implementation.

The original command or exact checker revision is unavailable for some historical
outputs. The archive keeps those observations together with any recovered source
or input. A finite replay checks the recorded cases. Mathematical claims and
their domains remain in the monograph.
