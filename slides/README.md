# 日本語スライド

[スライドのソース](ja.typ)はモノグラフの導入資料です。リスクと配分、貼り合わせを介した誤差の伝播、有限標本での注意点を7枚にまとめています。GitHub Actions の `Japanese slides` ワークフローから PDF をダウンロードできます。

## ビルド

Typst 0.15.1 と Noto Sans CJK JP を用意し、リポジトリのルートで実行します。

~~~console
typst compile slides/ja.typ build/slides-ja.pdf
~~~

Noto Sans JP を使用する場合は、`--input "jp-font=Noto Sans JP"` を付けます。

## 本文

- [Risk and allocation](../docs/foundations.rst)
- [Risk on an assembled simploidal set](../docs/advanced/simploidal_risk.rst)
- [Risk at a finite design](../docs/advanced/finite_design_risk.rst)
- [Comparisons and verification](../docs/comparison.rst)
- [PyTorch-BSF research program](../docs/research_program.rst)
