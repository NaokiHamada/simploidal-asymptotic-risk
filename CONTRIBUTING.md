# Contributing to the risk research

## Record a research question

Use the [research issue template](.github/ISSUE_TEMPLATE/research.md) for a
conjecture, a gap in a proof, a counterexample, or a reproducibility problem.
Give the theorem label or draft location, the precise domain and quantity,
and the observation that motivates the work. For a failed check, include the
smallest known input, exact expected and observed values, command, and revision.
Define a result that would resolve the issue, such as a proof within a stated
range or a reproducible counterexample. Keep exploratory and holdout degrees
explicit for a recurrence search.

Search for an existing issue before opening one. The GitHub issue chooser
offers the template. With GitHub CLI, use `gh issue create --web` or supply a
prepared title and body with `--title` and `--body-file`.

## Isolate the work with Git worktree

For example, start work for issue 42 from the repository root.

```sh
git fetch origin main
git worktree add -b research/42-risk-bound ../risk-42 origin/main
cd ../risk-42
git status --short --branch
```

Git shares repository history and refs with the main checkout. Each worktree
has its own working files and index. Install dependencies in a venv inside the
worktree or use an existing interpreter by its absolute path. Run repository
commands from the intended worktree so imports use its sources. This also keeps
`build/` and the default `.research/` cache local to the worktree.

For a clean certificate replay on a particular commit, add a detached worktree
with `git worktree add --detach ../risk-replay <commit-sha>`. Follow the
[clean-checkout instructions](tools/risk_research/README.md#replay-saved-enclosures-and-isolate-validation-checkouts)
for outputs, bytecode, and caches. Before removing a finished worktree,
preserve any evidence you still need and check `git status --short --ignored`
inside it. From the original checkout, run `git worktree list` and
`git worktree remove ../risk-42` once the work is saved. If removal refuses,
inspect the reported files before retrying. See the [Git worktree manual](https://git-scm.com/docs/git-worktree).

## Set up a development environment

Use Python 3.11 or later. From the worktree root on Linux or macOS, run

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-docs.txt -r requirements-arb.txt -r requirements-typecheck.txt
python -m pip check
```

On Windows PowerShell, use the interpreter in the environment directly.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements-docs.txt -r requirements-arb.txt -r requirements-typecheck.txt
.\.venv\Scripts\python.exe -m pip check
```

The combined install supplies pytest, mypy, Sphinx and python-flint.
The Windows CI job exercises this setup on Python 3.11. For a smaller
environment, install only the lock file for the task at hand.
[Set up Sage and Ore algebra separately](tools/risk_research/README.md#install-the-symbolic-environment)
when verifying symbolic recurrences. Use a fresh environment when changing
between incompatible sets of pinned dependencies.

## Validate the change

Use the [proof-review skill](.agents/skills/review-risk-proof/SKILL.md) for
changes to mathematical claims. Run the exact checks and certificate verifiers
that cover the changed statement. The [research-tool guide](tools/risk_research/README.md)
describes the supported verifiers and optional Sage and Arb environments.

Install `requirements-test.txt`, `requirements-docs.txt`, or
`requirements-arb.txt` to use the same pinned Python packages as CI. When
changing dependencies, edit the corresponding `.in` file and rerun the
`uv pip compile` command recorded in the generated file. Regenerate the
Arb and type-check files after updating the test requirements they share.

For a quick local check of the simplex and graph oracles, recurrence discovery,
and symbolic certificate verification, run the same subset as Windows CI
after installing the test requirements.

```sh
python -m pytest -q tests/tools/risk_research/test_proof_checks.py tests/tools/risk_research/test_runner.py tests/tools/risk_research/test_certificates.py
```

Check the research tools and their tests with the same mypy settings as CI.
The configuration targets Linux and Python 3.11, the minimum supported
version. It also works from a Windows development checkout.

```sh
python -m pip install -r requirements-typecheck.txt
python -m mypy
```

For Python and documentation changes, use the same entry points as CI.
From the repository root, pytest discovers the research suite by default.

```sh
python -m pip install -r requirements-test.txt -r requirements-docs.txt
python -m pytest -q
python -m sphinx -E -W --keep-going -b latex docs build/latex
chktex -q -I0 -l .chktexrc build/latex/asymptotic-risk.tex
```

Install [ChkTeX](https://ctan.org/pkg/chktex) through your TeX distribution,
or install the `chktex` package on Ubuntu. The repository configuration
checks stray or unclosed environments, missing command arguments, and
unclosed math mode in the generated LaTeX. Fix a reported
problem in the corresponding source in `docs/`. For changes that affect
typesetting, also [compile and inspect the PDF](README.md#build-the-monograph).

The CI monograph job builds a downloadable PDF and log with Tectonic
0.17.0 and the `tlextras-2022.0r0` bundle, which also supplies the monograph
fonts. The Arb job uses `requirements-arb.txt` to replay saved enclosures
and compare them with exact coefficients. The Sage job uses the existing
Sage/Ore installer, verifies the triangular-face recurrence, and uploads the
resolved Conda packages, Ore revision, and smoke-test result.

## Open a pull request

Review `git diff origin/main...HEAD` and push the research branch when it is
ready to share. Use the [pull request template](.github/pull_request_template.md)
in the GitHub form or prepare the same sections in a file for GitHub CLI.

```sh
git push -u origin research/42-risk-bound
gh pr create --base main --draft --title "Bound the risk in the stated regime" --body-file path/to/pr-body.md
```

Use `Fixes #42` when the PR resolves the issue, or `Refs #42` for partial
progress. Include the theorem labels, the exact scope of the result, the
commands and outcomes, and the remaining gaps. Link saved inputs or records
needed for reproduction. For a review finding, reply with the correction and
its evidence. Before merging, check CI and proof review for the current head
commit and resolve open review threads. Revalidate after a push or rebase.
