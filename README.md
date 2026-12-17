# MzvHoffmanAlgebra.jl

**MzvHoffmanAlgebra.jl** は、多重ゼータ値（Multiple Zeta Values; MZV）に関する代数計算を行う Julia パッケージです。

多重ゼータ値そのものを小数で近似するのではなく、Hoffman 代数やインデックスを使った**形式的な式を、有理数係数のまま厳密に計算する**ことを目的としています。シャッフル積・スタッフル積、正規化、双対性や導分などの関係式を扱えます。

---

## 0. インストール

現在、公式レジストリには登録されていないため、GitHub の URL を指定してインストールします。

### 方法1：Julia の REPL からインストール（推奨）

1. Julia を起動します。
2. `]` キーを押してパッケージモードに入ります。
3. 次のコマンドを実行します。

```julia
add https://github.com/YuttariKanata/MzvHoffmanAlgebra.jl
```

4. インストール後、Backspace キーで通常の `julia>` プロンプトに戻ります。

### 方法2：Julia コードからインストール

スクリプトや Jupyter、VS Code などからインストールする場合は、次のように実行します。

```julia
using Pkg
Pkg.add(url="https://github.com/YuttariKanata/MzvHoffmanAlgebra.jl")
```

### インストールの確認

```julia
using MzvHoffmanAlgebra
```

エラーが出ずに読み込めれば、インストールは完了です。

### アップデート

GitHub 上の最新版を取り込むには、パッケージモードで次を実行します。

```julia
update MzvHoffmanAlgebra
```

---

## まず使ってみる

`Index` はインデックスに対応する形式的な多重ゼータ値を表します。たとえば `Index(2, 1)` は、数値として評価された値ではなく、インデックス $(2,1)$ に対応する形式元です。

```julia
using MzvHoffmanAlgebra

z21 = Index(2, 1)
# 級数表示に対応するスタッフル積
stuffle_product(Index(2), Index(3))

# インデックス表記と Hoffman 表記の相互変換
h = Hoffman(z21; orientation=:right)
Index(h; orientation=:right)
```

積の結果や変換結果は、浮動小数点数ではなく有理数係数の形式的な線形結合として得られます。

---

## Drop1 による添字還元

[Drop1.jl](https://github.com/YuttariKanata/Drop1.jl) (SHA-1-compatible distribution) を利用して、許容添字を全成分が2以上の添字の整数係数線形結合へ還元できます。

```julia
drop1_reduce(Index(1, 3))
# Index(4) - Index(2, 2)

drop1_reduce(Index(3, 1); orientation=:right)
# 同じ MZV を :right convention で表した入力
```

`drop1_reduce` は `IndexWord` と `Index` の両方を受け取り、`Index` の線形結合にも係数を保ったまま作用します。係数は `Rational{BigInt}` で厳密に保持されます。数値評価は行いません。

`orientation=:left` は末尾が2以上、`orientation=:right` は先頭が2以上の添字を受け付けます。Drop1 本体の計算オプションとして `coefficient_backend`、`solver_backend`、`determinize_backend`、`minimize_trie` を指定できます。

## 1. 基本的な表現

本パッケージでは、多重ゼータ値を主に **Hoffman 表記** と **インデックス表記** の2通りで扱います。

| 数学的な対象 | Julia 型 | 例 |
| :--- | :--- | :--- |
| Hoffman 語（$x,y$ の語） | `HoffmanWord` | `HoffmanWord(1, 0)` |
| インデックス（正整数の組） | `IndexWord` | `IndexWord(2, 1)` |
| Hoffman 語の線形結合 | `Hoffman` | `Hoffman(x*y + y*x)` |
| インデックスの線形結合 | `Index` | `Index(2, 1) - Index(3)` |

- `HoffmanWord` では $x=0,\ y=1$ として語を表します。
- `IndexWord` は $(k_1,\ldots,k_r)$ のような正整数列を表します。
- `Hoffman` と `Index` は、それぞれの表記による有限線形結合です。
- 係数には `Rational{BigInt}` を用いるため、有理数の計算で丸め誤差は発生しません。

たとえば、

```julia
a = Index(2, 1)
b = 2 * Index(3) - (3//2) * Index(4)
```

のように、インデックスを足し引きして形式的な式を構成できます。

---

## 2. 表記の相互変換と「向き」

Hoffman 代数表記とインデックス表記の対応には、生成元 $z_k$ の定義が関係します。本パッケージでは、変換や積の関数に `orientation` を指定して向きを選択します。

| 向き | 定義 | $z_2$ の Hoffman 表現 | 収束条件 |
| :--- | :--- | :--- | :--- |
| `:left`（デフォルト） | $z_k = yx^{k-1}$ | `10`（$yx$） | 最後の成分 $k_r>1$ |
| `:right` | $z_k = x^{k-1}y$ | `01`（$xy$） | 最初の成分 $k_1>1$ |

講義録や多くの文献で使われる $z_k=x^{k-1}y$ の convention に合わせる場合は、`orientation=:right` を指定してください。

### 変換例

```julia
# インデックス (2, 1) を Hoffman 表記へ変換
h = Hoffman(Index(2, 1); orientation=:right)

# Hoffman 表記からインデックス表記へ戻す
idx = Index(h; orientation=:right)
```

---

## 3. 代数演算と積の構造

通常の連結と、MZV の積を表すシャッフル積・スタッフル積は別の演算です。

### 連結積

`HoffmanWord` 同士の `*` は、語をそのまま連結します。

```julia
x * y       # xy
x * y * x   # xyx
```

### 多重ゼータ値に現れる積

| 関数 | 数学的な意味 | 対応する構造 |
| :--- | :--- | :--- |
| `shuffle_product` | シャッフル積 | 反復積分表示 |
| `stuffle_product` | スタッフル積（調和積） | 多重級数表示 |
| `star_stuffle_product` | 等号付きスタッフル積 | 等号付き多重ゼータ値 |

いずれも線形結合に対して計算できます。`Index` にシャッフル積を適用する場合は、必要に応じて `orientation` を指定します。

```julia
a = Index(2)
b = Index(3)

shuffle_product(a, b; orientation=:right)
stuffle_product(a, b)
star_stuffle_product(a, b)
```

それぞれの記号による記法として、シャッフル積には `ш`・`⨝`、スタッフル積には `∗`、等号付きスタッフル積には `⋆` も用意されています。

---

## 4. 正規化（Regularization）

インデックスの端に $1$ が現れるなど、通常の級数や反復積分が収束しない場合にも、積の構造と整合する形で正規化を行えます。

- `shuffle_regularization_polynomial`: シャッフル積に基づく正規化多項式を計算します。
- `stuffle_regularization_polynomial`: スタッフル積に基づく正規化多項式を計算します。
- `shuffle_regularization` / `stuffle_regularization`: 正規化多項式の定数項を取り出します。

正規化多項式に現れる $T$ は、発散する $\zeta(1)$ に対応する形式変数です。数値としての値を代入するものではありません。

### $\rho$ 写像

`rho` は、スタッフル正規化とシャッフル正規化を結びつける写像です。母関数による定義

\[
\rho(e^{Tu})=A(u)e^{Tu},\qquad
A(u)=\exp\left(\sum_{n\ge 2}\frac{(-1)^n}{n}\zeta(n)u^n\right)
\]

に従って、多項式を形式的に変換します。

### 多重ゼータ関数の極の主要部

`mzv_pole_expansion` は、正規化多項式を用いて、一変数多重ゼータ関数の極の主要部に現れる係数を厳密に計算します。

---

## 5. 関係式・双対性・導分

多重ゼータ値の間に成り立つ関係式を、形式的な `Index` の線形結合として生成できます。

主な関数は次のとおりです。

- `duality_relation` / `duality_relations`: 双対性関係式
- `hoffman_relation` / `hoffman_relations`: Hoffman の関係式
- `ohno_relation` / `ohno_relations`: 大野の関係式
- `derivation_relation` / `derivation_relations`: 導分関係式
- `regularized_double_shuffle_relation` / `regularized_double_shuffle_relations`: 正規化複シャッフル関係式
- `sum_formula_relation` / `sum_formula_relations`: 和公式
- `le_murakami_relation` / `le_murakami_relations`: Le–Murakami の関係式

関係式を生成した後、係数や各項を調べたり、他の関係式と組み合わせたりできます。関係式の生成は、関係空間の完全な基底化や線形独立性の証明を自動で行うものではありません。

### 双対写像

- `dual`: 標準的な双対写像
- `Hoffman_dual`: Hoffman 双対
- `Landen_dual`: Landen 双対

### 導分

`dell(h, n)` は Hoffman 表記の元 $h$ に導分 $\partial_n$ を作用させます。

---

## 6. 演算子

インデックスに対する基本操作を演算子として組み合わせられます。

| 関数 | 作用 |
| :--- | :--- |
| `up(n)` | 先頭成分を $n$ 増やす |
| `down(n)` | 先頭成分を $n$ 減らす |
| `left(n)` | 左端に $1$ を $n$ 個追加する |
| `right(n)` | 右端に $1$ を $n$ 個追加する |
| `minus(n)` | 端の成分を取り除く |
| `τ` | 双対写像 |
| `∂(n)` | 導分 |

演算子同士は `*` で合成し、インデックスにも `*` で作用させます。

```julia
op = up(1) * left(1)

op * IndexWord(2, 1)
```

---

## 7. 表示・確認に便利な機能

- **`sortedprint(obj)`**: 線形結合の各項を重さや語の順序で並べて表示します。
- **`.sortshow`**: `sortedprint(obj)` と同じ整形表示を呼び出せます。
- **`T`**: 正規化多項式で使う形式変数です。`3*T^2 + 2*T + 1` のような多項式を記述できます。

```julia
w = Index(1, 2) + Index(3)
w.sortshow
```

---

## 8. 現在の対応範囲

現在の中心的な対象は、多重ゼータ値の形式代数と関係式です。

**実装されている主な機能**
- Hoffman 表記とインデックス表記の変換
- シャッフル積・スタッフル積・等号付きスタッフル積
- 正規化多項式と `rho` 写像
- 双対性、導分、複シャッフルなどの関係式生成
- 多重ゼータ関数の極の主要部の係数計算

**現時点で対象外の機能**
- 多重ゼータ値の数値評価や数値積分
- 多重ゼータ関数の解析接続そのもの
- 第2章の多重 L 値（色付き Hoffman 語、指標付き積、正規化など）
- Gauss 和・Jacobi 和の一般的な記号計算

特に第2章の多重 L 値は、MZV に色を付けるだけでは済まない追加の代数構造を持つため、現在の MZV 実装とは区別して設計・実装する予定です。

---

## 参考文献

- 荒川恒男・金子昌信『多重ゼータ値入門』
- M. Hoffman, *The algebra of multiple harmonic series*, Journal of Algebra.
- K. Ihara, M. Kaneko, and D. Zagier, *Derivation and double shuffle relations for multiple zeta values*, Compositio Mathematica.
