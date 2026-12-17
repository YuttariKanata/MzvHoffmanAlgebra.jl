# MzvHoffmanAlgebra.jl

多重ゼータ値（Multiple Zeta Values; MZV）の**形式代数計算**を行う Julia パッケージです。

本パッケージでは、Hoffman 語とインデックスを有限線形結合として表し、shuffle 積・stuffle 積・正規化・双対性・導分などを厳密な有理数係数で計算します。数値近似を返すパッケージではありません。

## はじめに

最初は[利用ガイド](guide.md)を読むのがおすすめです。インストール、基本型、積、正規化、関係式の生成例をまとめています。

```julia
using MzvHoffmanAlgebra

a = Index(2)
b = Index(3)

stuffle_product(a, b)
Hoffman(Index(2, 1); orientation=:right)
```

## ドキュメント構成

- [利用ガイド](guide.md) — インストールから主要機能まで。
- [基本概念と規約](concepts.md) — 表現、左右の orientation、厳密係数、関係式の意味。
- [API リファレンス](api.md) — ソースコードの docstring から生成する公開 API 一覧。
- [講義録の実装対応表](implementation/lecture_notes.md) — 荒川・金子『多重ゼータ値入門』の章節ごとの実装範囲。
- [MZV 基底・関係式の研究ノート](research/mzv_basis.md) — 関係式商、Zagier 次元公式、関連研究。
- [開発者ガイド](development/developer_guide.md) — ソース構成、テスト、変更時の注意点。
- [設計仕様](development/design.md) — 今後の MLV 型設計を含むアーキテクチャ上の決定事項。

## 数学的な注意

関係式生成器が返す式は、記載された数学的な前提のもとで扱う形式関係式です。`solve_mzv_basis` は選択された関係式族で割った**形式商**を計算する実験的 API であり、次元が一致したことだけで入力関係式の正当性を証明するものではありません。詳細は研究ノートを参照してください。
