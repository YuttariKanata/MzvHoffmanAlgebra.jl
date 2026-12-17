# MzvHoffmanAlgebra.jl

多重ゼータ値（Multiple Zeta Values; MZV）に関する**厳密な形式代数計算**を行う Julia パッケージです。Hoffman 語・インデックスの線形結合、shuffle / stuffle 積、正規化、双対性・導分などの関係式を、有理数係数のまま扱います。

多重ゼータ値の数値評価器ではありません。浮動小数点近似ではなく、形式的な式変形と関係式の生成・検証を主な対象としています。

## Documentation

[![Documentation](https://img.shields.io/badge/docs-dev-blue.svg)](https://yuttarikanata.github.io/MzvHoffmanAlgebra.jl/dev)

利用ガイド、基本概念、API リファレンス、研究ノート、開発者向け資料を掲載しています。

## インストール

Julia REPL で `]` を押してパッケージモードに入り、次を実行します。

```julia
add https://github.com/YuttariKanata/MzvHoffmanAlgebra.jl
```

通常の REPL に戻り、パッケージを読み込みます。

```julia
using MzvHoffmanAlgebra
```

## 使い始める

```julia
z = Index(2, 1)
stuffle_product(Index(2), Index(3))
Hoffman(z; orientation=:right)
```

`Index` と `Hoffman` は形式的な線形結合を表します。係数は `Rational{BigInt}` で保持されます。



## 開発・テスト

リポジトリを clone した後、プロジェクト環境で次を実行します。

```julia
using Pkg
Pkg.instantiate()
Pkg.test()
```

ドキュメントのビルド方法はドキュメントサイトの開発者ガイドを参照してください。

## 現在の範囲

主な対象は MZV の形式代数と関係式です。多重 L 値の colored algebra、MZV の数値評価、解析接続、数値積分は現時点で実装対象に含めていません。実装済み・一部実装・未実装の区別はドキュメントの実装対応表に記載しています。
