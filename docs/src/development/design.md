# 設計仕様とアーキテクチャ

- 状態: 設計方針を固定する文書。実装済み機能の一覧ではない。
- 対象: `MzvHoffmanAlgebra.jl`
- 最終更新: 2026-12-17
- 講義録: 荒川恒男・金子昌信, *Multiple Zeta Values*,
  [MZV_LectureNotes.pdf](https://www2.math.kyushu-u.ac.jp/~mkaneko/papers/MZV_LectureNotes.pdf)

この文書は、既存の第1章 MZV 実装を保ちながら、第2章 MLV を追加するための
型・代数・ソース構成の決定事項を記録する。ここに「予定」と書かれた型や関数は、
実装が入るまでは利用できない。

## 1. 設計上の基本原則

1. 現在の公開 API と第1章の数式実装を、構造整理と同時に不用意に変更しない。
2. 語・線形結合・形式多項式を分離する。語は単項式、線形結合は有限台の有理数係数、
   `Poly{A}` は係数型 `A` の形式多項式として扱う。
3. MZV と MLV の数学的な定義域を区別する一方、共通の基礎演算は再利用する。
4. shuffle と stuffle の違いは「対象の型」ではなく「同じ対象に入る二つの積」として表す。
5. 厳密な形式計算を基本とし、数値評価器・解析接続・数値積分器を暗黙に追加しない。
6. 数学的な独立検証を重視し、実装の自己比較だけで正しさを主張しない。

## 2. 既存コア型の扱い

次の5型は設計の中心に残し、現段階では大幅に作り替えない。

- `HoffmanWord`: `x,y` の語を表す。
- `IndexWord`: 正整数列による index の単項式表現。
- `Hoffman`: Hoffman 語を基底とする有限有理数線形結合。
- `Index`: index 語を基底とする有限有理数線形結合。
- `Poly{A}`: 係数型 `A` の形式多項式。

### 2.1 既知の改善候補

- 公開コンストラクタの成分制約を監査する。`IndexWord` の正値性、`HoffmanWord` の
  アルファベット制約などは、既存の使い方・テストを確認した後で必要な検証を追加する。
- `Hoffman`、`Index`、`Poly` は immutable struct でも内部 `Dict` は mutable である。
  深い不変性を仮定しない。
- 内容が変わり得る線形結合・多項式を辞書キーに使わない。
- 上記の改善は既存 API の互換性と性能を確認し、構造移動とは別の変更として行う。

### 2.2 抽象基底 `ZetaExpr`

`ZetaExpr` は現行実装において `Hoffman`、`Index`、`AbstractWord` が共有する
抽象基底として残す。これとは別に存在した未完成の MPL / shuffle / harmonic
placeholder 階層は削除し、MLV の表現にも再利用しない。

## 3. MLV 型設計（第2章）

### 3.1 Colored index word

新しい単項式型は次を基本形とする。

~~~julia
abstract type AbstractColoredWord end

struct ColoredIndexWord{M} <: AbstractColoredWord
    indices::Tuple{Vararg{Int}}
    colors::Tuple{Vararg{Int}}
end
~~~

`M` は色の法（level）であり、型パラメータとして固定する。
たとえば `ColoredIndexWord{5}((2, 1), (1, 3))` は
`(2,1; 1,3)` を表す。対応する文字列の積は
`x y_1 y_3`（`z_{k,a}=x^{k-1}y_a` の規約）である。

内側コンストラクタまたは同等の検証付きコンストラクタで、次を保証する。

- `M >= 2`。level 1 は既存の `IndexWord` / `Index` を使い、同じ概念の型を重複させない。
- `indices` の各成分は正整数。
- `length(indices) == length(colors)`。
- 色は `0:M-1` に正規化する（入力は法 `M` で剰余を取る）。
- 空の index word は単位元として許す。

色がすべて 0 の語も `ColoredIndexWord{M}` の正当な元であり、level M の
colored vector space 内の MZV 部分に対応する。level 1 専用の別型を増やさない。

### 3.2 Colored linear combinations

~~~julia
struct ColoredIndex{M}
    terms::Dict{ColoredIndexWord{M}, Rational{BigInt}}
end
~~~

これは colored index words の有限有理数線形結合を表す。
同じ語の係数を集約し、係数 0 の項は辞書から除く。零元・単位元・加法・有理数倍を
提供する。係数領域は当面 `Rational{BigInt}` とする。

`Poly{ColoredIndex{M}}` を利用して正規化パラメータを持つ式を表現できるため、
MLV 専用の多項式型は作らない。

### 3.3 Admissibility

講義録の標準的な index 規約では、非空語 `(k_1,...,k_r; a_1,...,a_r)` の
許容条件を

\[
k_1 \ge 2 \quad\text{または}\quad (k_1=1 \text{ かつ } a_1\ne 0 \pmod M)
\]

とする。空語は単位元として許す。
通常 MZV の `is_admissible` と MLV の条件を混同せず、実装時には講義録の語順と
既存 API の `orientation` の対応を docstring とテストに明記する。

### 3.4 同じ空間に二つの積を定義する

`ColoredIndex{M}` に対して、次の両方を実装する。

- `shuffle_product(a, b)`: colored alphabet `x,y_a` 上の shuffle 積。
- `stuffle_product(a, b)`: colored index の quasi-shuffle 積。二つの成分を merge するときは
  `(k,a) \circ (l,b) = (k+l, a+b \bmod M)` とする。

したがって、shuffle 用・stuffle 用に別々の数学的表現型を作らない。
二つの積は同じ線形空間上の別操作である。
`star_stuffle_product` は、通常の stuffle とは別の既存 API と整合する定義を
colored の文脈でも必要に応じて追加するが、基礎の二積と意味を曖昧にしない。

### 3.5 累積色写像と有限複シャッフル

色の累積和写像 `I` を単項式に定義する。

\[
I(k_1,\ldots,k_r; a_1,\ldots,a_r)
=
(k_1,\ldots,k_r;
 a_1, a_1+a_2,\ldots,a_1+\cdots+a_r) \pmod M.
\]

逆写像には差分色
`(b_1,b_2-b_1,...,b_r-b_{r-1}) mod M` を用いる。
API 名は `cumulative_colors`（または `I_map`）と
`difference_colors` を候補とし、内部実装前に命名を統一する。

二つの入力から得る有限複シャッフル関係式は、colored vector space の元として

\[
I(a) \shuffle I(b) - I(a * b)
\]

を返す。ここで `*` は colored stuffle 積である。
この関係式は形式的な `ColoredIndex{M}` の線形結合であり、数値的な L 値を
評価した結果ではない。

### 3.6 $A_0$ と $A_1$

許容部分空間 $A_0$ は colored word 空間 $A_1$ の部分空間として扱う。
別のストレージ型を増やさず、`is_admissible` などの述語で判定する。
colored index word は $A_1$ の語を一意に記録できるため、
`ColoredHoffmanWord` のような第二の語型は導入しない。

### 3.7 正規化・導分・極

第2章 2.3 以降の機能は、まず 3.1–3.5 の語・積・写像・関係式が独立に検証されてから
追加する。

- 正規化多項式: 既存の `Poly{A}` を再利用する。
- 導分: colored index 上の作用として定義し、MZV の `dell` をそのまま流用できると
  仮定しない。
- 極の主要部: 解析的定義と形式係数の規約を整理してから追加する。
- Gauss/Jacobi sums: colored index の係数を早まって cyclotomic field に拡張せず、
  独立した cyclotomic number / Gauss–Jacobi algebra として設計する。

## 4. ソース構成

### 4.1 現在の構成

~~~text
src/
├── MzvHoffmanAlgebra.jl
├── core/
│   ├── types.jl
│   ├── basefunctions.jl
│   ├── arithmetic.jl
│   ├── converting.jl
│   ├── accessors.jl
│   └── mathcore.jl
├── algebra/
│   └── monomials.jl
└── mzv/
    ├── products.jl
    ├── regularization.jl
    ├── duality.jl
    ├── derivations.jl
    ├── operators.jl
    ├── interpolation.jl
    ├── basis.jl
    ├── relations.jl
    └── poles.jl
~~~

今回の移動では、既存ファイルの関数本文と定義順を原則として変えず、ファイル単位の配置変更を
行う。`calc.jl` は現状では MZV の index 列挙・関係式行列・基底計算が同居しているため、
いったん `mzv/basis.jl` に置く。一般的な厳密線形代数カーネルを抽出する場合は、
依存関係と独立テストを確認した別変更で `core/linear_algebra.jl` に分ける。

同様に、`regularization.jl` 内の shuffle/stuffle 正規化と `rho` 系の分割は、
関数依存関係を監査した後に別変更で行う。最初の移動で過剰なファイル分割はしない。

### 4.2 MLV 実装時の追加予定

~~~text
src/mlv/
├── types.jl
├── products.jl
├── maps.jl
├── double_shuffle.jl
├── regularization.jl
├── derivations.jl
├── poles.jl
└── gauss_jacobi.jl
~~~

実際に対応する実装ができるまでは、このディレクトリを空で追加しない。
MLV 用の nested Julia module も、公開 API と型境界が固まるまでは作らず、
既存と同じトップレベル API から利用できる構成にする。

## 5. MZV 基底・関係式商

### 5.1 出力契約

basis_mod_relations(columns, relations) と solve_mzv_basis(weight; orientation) は、指定した有限次元ベクトル空間を、指定された関係式の張る部分空間で割った形式商を扱う。返り値は RelationQuotientBasis とし、次を保持する。

- columns: 入力ベクトル空間の順序付き基底。
- pivot_columns / free_columns: 関係式行列の pivot / free 列番号。
- pivot_indices / basis_indices: 対応する添字。後者が形式商の基底。
- relation_basis: 関係式行空間の厳密な RREF 基底。
- reductions: 各 pivot 添字を free 添字の Index 線形結合で表す辞書。
- rank: 関係式行空間の QQ 上の次元。
- quotient_dimension: 自由列数、すなわち形式商の次元。
- expected_dimension: 比較対象の期待次元。一般の basis_mod_relations では nothing、MZV 用 solve_mzv_basis では Zagier 数列 d_N。
- dimension_status: :matches（一致）、:under_reduced（商次元が大きく関係式不足）、:over_reduced（商次元が小さく過剰還元の疑い）、または :not_checked。
- relation_count: 入力された関係式の個数（零・従属行も含む）。

係数は Rational{BigInt} で厳密に扱う。分母を行ごとに払って整数行列にし、検証済みの Bareiss 消去を用いる。列空間外の項は射影せず、入力ミス・空間の不一致としてエラーにする。

### 5.2 数学的な意味

solve_mzv_basis は現行の solve_mzv2 が生成する選択関係式族で割った商を返す。選択関係式がすべて真の MZV 関係式なら、形式商から実際の MZV 空間への全射があるため、その商次元は Zagier 次元 d_N 以上でなければならない。

zagier_dimension は d_0=1, d_1=0, d_2=1, d_N=d_{N-2}+d_{N-3} を BigInt で独立に計算し、solve_mzv_basis は各重さで quotient_dimension と比較する。

- :matches: quotient_dimension = d_N。すべての入力関係式が正しいなら、選択関係式はこの重さの全 MZV 関係式を張り、basis_indices は実際の MZV 空間の基底になる。
- :under_reduced: quotient_dimension > d_N。選択関係式族が不足している。
- :over_reduced: quotient_dimension < d_N。関係式生成・係数・行列実装の誤り、または真でない関係式を含む可能性がある。
- :not_checked: 一般の basis_mod_relations で期待次元を与えていない。

一致は次元に関する整合性検査であり、各関係式そのものの正当性検証を置き換えるものではない。OpenAI の Zagier 定理の形式化と検証状況、既知の還元アルゴリズム、数学的な注意点は ../research/mzv_basis.md に記録する。

## 6. 実装順序・品質ゲート

### Stage A — 仕様と配置の固定

- 本文書を設計判断の基準として追加する。
- 現行ソースを `core/`、`algebra/`、`mzv/` に移す。
- 既存の定義順・export・公開 API を維持する。
- 数学的ロジックの変更を混ぜず、全テストと CI で確認する。

### Stage B — 第1章コアの信頼性改善

- `calc.jl` 由来の index 列挙、基底計算、行列消去の前提条件・返り値を明確にする。
- 小さい厳密例と独立した期待値を用いてテストする。
- `HoffmanWord` / `IndexWord` のコンストラクタ不変条件を監査する。
- shuffle/stuffle/star-stuffle、左右両 convention、正規化、双対性の整合性を重点的に検証する。
- パフォーマンス改善は正当性テストを追加した後に行う。

### Stage C — MLV 基礎型・二積

- `ColoredIndexWord{M}` と `ColoredIndex{M}` を追加する。
- canonicalization、空語、level ごとの型安全性、零元・単位元・加法をテストする。
- shuffle/stuffle の色 merge 規則を独立な低重さ列挙と比較する。
- `I` と逆写像が相互に逆であることを全ての小さい色列で検証する。

### Stage D — 有限複シャッフルと第2章後半

- 有限複シャッフル関係式を実装し、講義録の具体例と照合する。
- 正規化・導分・極の主要部を順次追加する。
- Gauss/Jacobi sum は独立の cyclotomic algebra として後段で扱う。

## 7. 互換性方針

- 今回のソース移動では既存の export 名・引数・返り値・型定義を変更しない。
- `HoffmanWord`、`IndexWord`、`Hoffman`、`Index`、`Poly{A}` は互換性を優先する。
- 削除した旧 MPL placeholder 群を復活させず、MLV は本仕様の colored type 設計に従って追加する。
- MLV の API 名・色の規約・level の型制約を実装時に変更する場合は、この文書と対応テストを
  同じ変更で更新する。
