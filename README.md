# Asymptotic risk of Bézier skeleton fitting

This research repository collects the asymptotic risk formulas for
inductive Bézier least squares on simplices, products of simplices and
assembled simploidal sets. The monograph covers optimal sample allocation,
closed forms and recurrences for individual coefficients, bounds as degree
or dimension grows, and comparisons with joint least squares.

[Read the PDF](https://github.com/NaokiHamada/simploidal-asymptotic-risk/releases/latest/download/asymptotic-risk.pdf)
· [Download the TeX source and style files](https://github.com/NaokiHamada/simploidal-asymptotic-risk/releases/latest/download/asymptotic-risk-tex.zip)
· [Research tools and certificates](tools/risk_research/README.md)
· [Japanese slides](slides/README.md)

## Build the monograph

The editable chapters and bibliography are in [docs](docs/index.rst).
Build the LaTeX source with Python 3.11 or later, then compile it with
Tectonic. The resulting PDF is `build/latex/asymptotic-risk.pdf`.

```sh
python -m pip install -r requirements-docs.txt
python -m sphinx -E -W --keep-going -b latex docs build/latex
cd build/latex
tectonic -X compile asymptotic-risk.tex
```

With a full TeX Live installation, use
`latexmk -xelatex asymptotic-risk.tex` in the same directory.
The TeX download includes the generated chapter text and its Sphinx style
files, so it can be compiled directly with either command.

## Reproduce and test the calculations

Run from the repository root using Python 3.11 or later. See the
[development setup](CONTRIBUTING.md#set-up-a-development-environment)
for a virtual environment with tests, mypy, documentation and Arb support.

```sh
python -m pip install -r requirements-test.txt
python -m pytest
```

For Arb checks install `requirements-arb.txt`. For symbolic recurrence certificates
follow the [SageMath setup](tools/risk_research/README.md#install-the-symbolic-environment).
Repository-relative paths in saved certificates continue to point to the
research tools and proof chapters.

## Review a proof

Use the repository's Codex skill [$review-risk-proof](.agents/skills/review-risk-proof/SKILL.md)
with a theorem label or a draft proof. The [finite-check commands](tools/risk_research/README.md#cross-check-a-proof-claim)
compare independent rational calculations for simplex and multigraph claims.
The symbolic and interval certificate checkers cover the steps and domains
specified in their respective chapters.

See the [contribution guide](CONTRIBUTING.md) for issues, worktrees, pull
requests, and TeX linting.

## Provenance

The chapters, tools and tests were moved from [PyTorch-BSF at
`fbaf9ea222`](https://github.com/opthub-org/pytorch-bsf/tree/fbaf9ea2223169dfb6678a6f8b33c2867af8dafc).
The original copyright notice is retained in [LICENSE](LICENSE). The
[PyTorch-BSF sampling guide](https://opthub-org.github.io/pytorch-bsf/master/advanced/skeleton_sampling.html)
covers the library API and worked examples.
