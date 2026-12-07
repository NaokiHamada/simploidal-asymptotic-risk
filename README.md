# Asymptotic risk of Bézier skeleton fitting

This research repository collects the asymptotic risk formulas for
inductive Bézier least squares on simplices, products of simplices and
assembled simploidal sets. The monograph covers optimal sample allocation,
closed forms and recurrences for individual coefficients, bounds as degree
or dimension grows, and comparisons with joint least squares.

## 研究目的と引き継ぎ

- **研究質問**　測定回数を増やすと、貼り合わせた形状の予測はどれだけ改善するか。
- **検証方法**　境界の推定誤差が隣のセルに伝わる量から、固定したセル構造での観測配分を考える。
- **応用と研究構想での役割**　数値観測から概念の形を作る際の、セルの接続と観測点の座標が既知の場合の比較基準。少ない測定で形状を再建する設計に使える。
- **解釈の範囲**　漸近リスクの評価にはモデルと設計の仮定がある。未知の接続構造の復元や有限標本での保証を読み替えない。本文と再現方法は docs/research_program.rst を起点にたどる。
- **確認先**　[原稿・研究計画](docs/research_program.rst)と[日本語スライド](slides/ja.typ)。再現手順や評価条件は下記と原稿を参照する。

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
