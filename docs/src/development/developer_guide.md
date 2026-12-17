# 開発者ガイド

この文書は、現行コードを安全に読む・変更するための実務的な案内です。
数学的な型設計、特に第2章「多重 L 値」の今後の設計判断は、リポジトリ直下の
[`design.md`](design.md) を正とします。

## 1. ソース構成

`src/MzvHoffmanAlgebra.jl` が単一の公開モジュールと export 群を管理します。
内部を Chapter ごとの Julia submodule に分割するのではなく、現在のトップレベル API を
維持したまま、数学的な役割に応じてファイルを配置しています。

- `src/core/`: 語・線形結合・多項式の基礎型、基本演算、変換、述語、表示、組合せ論。
- `src/algebra/`: 単項式レベルの代数演算。
- `src/mzv/`: 第1章の MZV 関係式・正規化・作用素・基底計算。第4章の MZSV に関係する
  star-stuffle 機能もここに含みます。
- `src/mlv/`: 第2章を実装するときに追加する予定の領域です。現時点では空の実装フォルダを
  先に作らず、型と API の仕様を `design.md` に固定しています。

`include` の順序は既存コードの依存関係を反映しています。ファイル移動や分割では、
関数の定義順を不用意に変えず、まず `Pkg.test()` で全体を確認してください。

## 2. 現行の基本型

- `HoffmanWord` と `IndexWord` は単項式・語を表します。語は不変な値として扱い、
  線形結合の辞書キーに使います。
- `Hoffman` と `Index` は、それぞれの語をキーとする有限有理数線形結合です。
- `Poly{A}` は係数型 `A` を持つ形式多項式です。正規化では既存の `Poly{Index}` や
  `Poly{Hoffman}` を利用します。

`Hoffman`、`Index`、`Poly` は immutable な struct であっても、内部の `Dict` は
mutable です。したがって「深い意味で immutable」とは扱えません。内容を変更し得る
`Hoffman` / `Index` / `Poly` を別の `Dict` のキーにする設計は避けてください。
係数辞書の構築・集約には既存の `_add!` を優先して使います。

旧式の MPL placeholder 型群は削除済みです。現在の MLV 仕様は `design.md` を参照してください。

## 3. 向き (orientation)

既存の MZV API は `orientation=:left` と `orientation=:right` の二つの語順を扱います。

- `:left`: `z_k = yx^{k-1}` の向き。
- `:right`: `z_k = x^{k-1}y` の向き。

変換・許容性・積・正規化・双対性を比較するときは、同じ向きで比較するか、
明示的に語順を反転してください。新しい関係式 API では、引数・戻り値の向きと
既定値を docstring に記載します。

## 4. 積と低レイヤー

高レベルの `shuffle_product`、`stuffle_product`、`star_stuffle_product` は、
単項式の組合せ演算に依存します。単項式処理は `src/algebra/monomials.jl` に置き、
線形結合への係数集約は `_add!` などを通じて行います。

積の最適化では、値の一致だけでなく、可換性・結合性・重さ保存・左右両 convention の
整合性を小さい厳密例で確認してください。

## 5. 厳密係数と数値計算の境界

形式的な関係式・正規化係数には `Rational{BigInt}` を使います。
現在のパッケージは MZV/MLV の数値評価器を提供するものではありません。
第2章の MLV についても、まずは colored index の形式代数と関係式を対象とし、
解析的・数値的な評価器は別の仕様決定なしに追加しません。

## 6. テスト

テストの入口は `test/runtests.jl` です。第1章の基本テスト、講義録に沿った例、
正規化の独立検証、追加関係式テストを通して実行します。

~~~julia
using Pkg
Pkg.test()
~~~

新しい恒等式は、可能な限り既存実装と独立な式変形・別表現・既知の低重さデータで
照合してください。単に同じ関数を二度呼び出すテストは、数学的な独立検証にはなりません。

## 7. MZV 基底・関係式商の計算

basis_mod_relations(columns, relations) は、指定した IndexWord 列空間を、入力された Index 関係式の行空間で割った形式商を計算します。返り値 RelationQuotientBasis は列空間、pivot/free 列、独立な関係式基底、pivot 添字の還元式、rank、商次元、入力関係式数を保持します。列空間にない関係式項は黙って捨てず、エラーにします。expected_dimension を与えた場合は dimension_status に :matches / :under_reduced / :over_reduced を記録します。

zagier_dimension(weight) は d_0=1, d_1=0, d_2=1, d_n=d_{n-2}+d_{n-3} を BigInt で計算します。

solve_mzv_basis(weight; orientation=:left) は、現行の実験的関係式生成器 solve_mzv2 が作る関係式族について、この形式商を計算するラッパーです。返る basis_indices は採用した関係式族で割った商空間の基底です。OpenAI によるザギエ次元公式を基準に、実際の商次元と d_N の比較も結果に記録します。:under_reduced なら関係式族不足、:over_reduced なら誤った関係式や実装の不具合を疑います。:matches かつ採用関係式が正しいなら実際の MZV 基底まで得られています。詳細は ../research/mzv_basis.md を参照してください。

## 8. 第2章を実装するとき

colored type、二種類の積、累積色写像、有限複シャッフル関係式の設計は
[`design.md`](design.md) の「MLV 型設計」を参照してください。
特に、shuffle/stuffle の違いを型階層として表現せず、同一の colored vector space に
二つの積を定義する方針を維持してください。


## 9. API ドキュメントの追加・生成

公開関数や型の説明は、定義の直前に Julia の docstring（`"""` で囲んだ文字列）として記述します。利用者が REPL で `?関数名` と入力したときに表示される説明が、同時に Documenter の API リファレンスにも使われます。

基本形は次のとおりです。

````julia
"""
    my_function(index; orientation=:left)

短い一文で、この関数が何を計算するかを説明します。

# Arguments
- `index`: 入力するインデックス。
- `orientation`: 添字の向き（`:left` または `:right`）。

# Returns
計算結果を返します。

# Examples
```julia
my_function(Index(2, 1))
```
"""
function my_function(index::Index; orientation::Symbol=:left)
    # implementation
end
````

API として公開する関数・型は、`src/MzvHoffmanAlgebra.jl` の `export` に追加します。docstring だけを書いても export されない限り利用者向け API にはなりません。逆に、内部専用の関数は原則 export せず、必要なら内部 docstring のみを付けます。

### ドキュメントサイトの構成

- `docs/src/guide.md`: 利用者向けの導入・使い方。
- `docs/src/concepts.md`: 記法や数学的な規約。
- `docs/src/api.md`: docstring から生成する API リファレンス。
- `docs/src/` 以下の各分野のページ: 実装対応表、研究ノート、設計・開発資料。

API リファレンスの `@autodocs` が公開された型・定数・関数を自動収集します。公開 API を追加した際は、docstring と export を両方更新してください。新しい解説ページを追加する場合は、`docs/make.jl` の `pages` に登録してナビゲーションへ追加します。

### ローカルでのビルド

リポジトリのルートディレクトリで、初回のみドキュメント環境にローカルパッケージを登録・解決します。

```julia
using Pkg
Pkg.develop(path=".")
Pkg.instantiate()
```

その後、次のコマンドで HTML を生成します。

```powershell
julia --project=docs docs/make.jl
```

生成物は `docs/build/` に置かれます。生成済み HTML は編集せず、必ず `docs/src/` の Markdown とソースコードの docstring を編集してください。CI では Documenter のビルドと doctest を実行し、公開 API の docstring 漏れや相互参照の問題を検出します。
