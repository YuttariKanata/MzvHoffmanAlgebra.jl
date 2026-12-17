# 利用ガイド

`MzvHoffmanAlgebra.jl` は、多重ゼータ値（Multiple Zeta Values; MZV）に関する**厳密な形式代数計算**を行う Julia パッケージです。数値を近似するのではなく、Hoffman 語・インデックス・それらの有限線形結合を、有理数係数のまま操作します。

このページでは、導入から代表的な計算までを順に説明します。関数・型の引数や返り値の詳細は [API リファレンス](api.md)を参照してください。

## 1. インストールと読み込み

Julia REPL で `]` を押してパッケージモードに入り、次を実行します。

```julia
add https://github.com/YuttariKanata/MzvHoffmanAlgebra.jl
```

通常の REPL に戻って読み込みます。

```julia
using MzvHoffmanAlgebra
```

Julia コードからインストールする場合は次のようにします。

```julia
using Pkg
Pkg.add(url="https://github.com/YuttariKanata/MzvHoffmanAlgebra.jl")
```

## 2. まず使ってみる

`Index(2, 1)` は、インデックス `(2,1)` に対応する**形式元**です。数値としての多重ゼータ値を計算するものではありません。

```julia
z = Index(2, 1)

# Hoffman 表記へ変換して、同じ規約で戻す
h = Hoffman(z; orientation=:right)
z_again = Index(h; orientation=:right)

@assert z_again == z
```

`Index` と `Hoffman` は有限線形結合を表し、係数は `Rational{BigInt}` で保持されます。

```julia
a = Index(2, 1)
b = 2 * Index(3) - (3//2) * Index(4)

c = a + b
```

### 語と線形結合

| 型 | 意味 | 例 |
|---|---|---|
| `HoffmanWord` | 0 と 1 からなる単語 | `HoffmanWord(1, 0)` |
| `IndexWord` | 正整数列による1つのインデックス | `IndexWord(2, 1)` |
| `Hoffman` | Hoffman 語の有限線形結合 | `Hoffman(x)` |
| `Index` | IndexWord の有限線形結合 | `Index(2, 1) - Index(3)` |
| `Poly{A}` | 係数型 A の形式多項式 | `Poly{Index}` |

`HoffmanWord` は内部的に `x=0`、`y=1` として語を表します。`IndexWord` はインデックス1つ、`Index` はインデックスの線形結合です。空語 `HoffmanWord()` / `IndexWord()` は代数の単位元に対応します。

`index(2, 1)` は `Index` ではなく、単一の語 `IndexWord` を作る簡便関数です。

## 3. 表記の向き（orientation）

Hoffman 語とインデックスの対応には2つの規約があります。変換・許容性・一部の積や関係式生成関数で指定します。

| 値 | 生成元 | admissible 条件 |
|---|---|---|
| `:left`（既定値） | \(z_k=yx^{k-1}\) | 最後の成分が 2 以上 |
| `:right` | \(z_k=x^{k-1}y\) | 最初の成分が 2 以上 |

講義録で一般的な `z_k=x^{k-1}y` の規約を使う場合は `orientation=:right` を指定します。左右の規約はインデックス列の反転で対応するため、異なる規約の式を比較するときは同じ向きに揃えてください。

```julia
# 右向きの変換
h = Hoffman(Index(2, 1); orientation=:right)
idx = Index(h; orientation=:right)

# admissibility の確認
is_admissible(Index(2, 1); orientation=:right)  # true
is_admissible(Index(2, 1); orientation=:left)   # false
```

`is_admissible` は線形結合の全ての非零項が指定規約で admissible かを判定します。空語は単位元として許容されます。

## 4. 積

通常の語の連結と、多重ゼータ値の積である shuffle / stuffle は異なる演算です。

### Shuffle 積

shuffle 積は Hoffman 語の shuffle algebra 上で定義されます。Index 入力の場合は Hoffman 表記を経由するか、専用の Index ルーチンで計算します。

```julia
a = Index(2)
b = Index(3)

shuffle_product(a, b; orientation=:right)
shuffle_product(Hoffman(x), Hoffman(y))
```

### Stuffle 積

stuffle 積（調和積）は多重級数表示に対応する積です。

```julia
stuffle_product(Index(2), Index(3))
stuffle_product(Hoffman(Index(2); orientation=:right),
                Hoffman(Index(3); orientation=:right);
                orientation=:right)
```

### Star-stuffle 積

star-stuffle 積は等号付き多重ゼータ値（MZSV）に対応します。

```julia
star_stuffle_product(Index(2), Index(3))
```

積の別名として、shuffle に `ш`・`⨝`、stuffle に `∗`、star-stuffle に `⋆` を使えます。どの積も係数を `Rational{BigInt}` で厳密に保持します。

### 積のべき

`shuffle_pow`、`stuffle_pow`、`star_stuffle_pow` は、それぞれの積について非負整数回のべきを計算します。0乗は単位元です。

```julia
shuffle_pow(Hoffman(x + y), 3)
stuffle_pow(Index(2), 4)
star_stuffle_pow(Index(2), 3)
```

## 5. 正規化

端に 1 が現れるインデックスは通常の級数表示で発散することがあります。パッケージは、積構造と整合する正規化多項式を形式的に計算します。

- `stuffle_regularization_polynomial`: stuffle 積による正規化。
- `shuffle_regularization_polynomial`: shuffle 積による正規化。
- `stuffle_regularization` / `shuffle_regularization`: 正規化多項式の定数項を返す。

正規化に現れる `T` は発散する `ζ(1)` に対応する形式変数です。数値を代入する操作ではありません。

```julia
idx = Index(1, 2)

stuffle_poly = stuffle_regularization_polynomial(idx)
shuffle_poly = shuffle_regularization_polynomial(idx)

# T^0 の係数（定数項）
stuffle_value = stuffle_regularization(idx)
shuffle_value = shuffle_regularization(idx)
```

### rho 写像

`rho` は stuffle 正規化と shuffle 正規化を結びつける写像です。母関数
\[
\rho(e^{Tu})=A(u)e^{Tu},\qquad
A(u)=\exp\left(\sum_{n\ge2}\frac{(-1)^n}{n}\zeta(n)u^n\right)
\]
に従って、`Poly{Index}` を `Poly{Hoffman}` に変換します。

```julia
stuffle_poly = stuffle_regularization_polynomial(Index(1, 2))
shuffle_side = rho(stuffle_poly)
```

### 多重ゼータ関数の極の主要部

`mzv_pole_expansion` は、一変数多重ゼータ関数の \(s=0\) 近傍の Laurent 係数を形式的に計算します。既定値は `orientation=:right` で、講義録のインデックス順に対応します。これは数値評価や解析接続を実行する関数ではありません。

```julia
expansion = mzv_pole_expansion(IndexWord(2, 1); orientation=:right)
expansion.gamma_weighted
expansion.zeta_laurent
```

## 6. 関係式の生成

関係式生成関数は、多重ゼータ値の間の恒等式を `Index` の線形結合として返します。代表例は次のとおりです。

| 関数 | 生成する関係式 |
|---|---|
| `duality_relation` / `duality_relations` | 双対性 |
| `hoffman_relation` / `hoffman_relations` | Hoffman 関係式 |
| `ohno_relation` / `ohno_relations` | Ohno 関係式 |
| `derivation_relation` / `derivation_relations` | 導分関係式 |
| `le_murakami_relation` / `le_murakami_relations` | Le–Murakami 関係式 |
| `sum_formula_relation` / `sum_formula_relations` | 和公式 |
| `regularized_double_shuffle_relation` / `regularized_double_shuffle_relations` | 正規化複シャッフル |

例：

```julia
# 右向きの双対関係式
duality_relation(IndexWord(2, 1); orientation=:right)

# 重さ4、深さ1の和公式
sum_formula_relation(4, 1; orientation=:right)

# 重さ4の全ての双対関係式
duality_relations(4; orientation=:right)
```

生成された関係式のベクトルは**生成族**です。一般に重複や線形従属が含まれ、生成関数自体は線形独立な基底を返すものではありません。

### 正規化複シャッフル

`regularized_double_shuffle_relation(w1,w0)` は、1つの入力対から得られる shuffle / stuffle 正規化多項式の組を返します。複数の入力対について生成する場合は `regularized_double_shuffle_relations(weight)` を使います。

```julia
relation = regularized_double_shuffle_relation(
    IndexWord(1), IndexWord(2); orientation=:right
)
relation.shuffle
relation.stuffle
```

## 7. Drop1 による添字還元

依存パッケージ [Drop1.jl](https://github.com/YuttariKanata/Drop1.jl) を利用し、admissible index を全成分が 2 以上の添字の整数係数線形結合へ還元できます。

```julia
drop1_reduce(Index(1, 3))
# 例: Index(4) - Index(2, 2)

drop1_reduce(Index(3, 1); orientation=:right)
```

`drop1_reduce` は `IndexWord` と `Index` を受け取り、`Rational{BigInt}` の係数を保持した `Index` を返します。:left では末尾、:right では先頭が 2 以上であることが入力条件です。計算バックエンドは `coefficient_backend`、`solver_backend`、`determinize_backend`、`minimize_trie` で指定できます。

この関数は添字の還元を行うものであり、MZV の小数近似や数値評価を行うものではありません。

## 8. 導分・双対・シフト

### 双対写像

- `dual`: Hoffman 語を反転し、x と y を交換する標準双対。
- `Hoffman_dual`: Hoffman 双対。
- `Landen_dual`: Landen 双対。
- `starword_to_word`: star-word を通常の語の線形結合に展開。

Index 入力の双対写像では、必要に応じて `orientation` を指定します。

### 導分

`dell(expr,n; orientation)` は導分 ∂ₙ を作用させます。Hoffman 入力は Hoffman、Index 入力は Index を返します。次数 n は正整数です。

```julia
dell(Hoffman(Index(2, 1); orientation=:right), 1; orientation=:right)
derivation_relation(IndexWord(2, 1), 1; orientation=:right)
```

### シフト

`shift(expr; t)` は \(S^t\) を作用させます。t は整数または有理数を指定でき、厳密な有理数演算を使います。`sharp_shift` は実装上、深さ d に対して \(2^d S^{1/2}\) を適用します。重さではなく深さでスケーリングされる点に注意してください。

```julia
shift(HoffmanWord(1, 0, 1); t=1//2)
sharp_shift(IndexWord(2, 1))
```

## 9. 演算子

`up(n)`、`down(n)`、`left(n)`、`right(n)`、`minus(n)` などの演算子を `*` で合成できます。演算子を Index に左から作用させるには `left_act`、右から作用させるには `right_act` を使います。全ての演算子が左右両方の作用に対応しているわけではありません。

`WordtoOperator` は IndexWord を生成する演算子列を作ります。

```julia
op = WordtoOperator(IndexWord(2, 1))
@assert IndexWord() * op == IndexWord(2, 1)
```

演算子の表示を上付き数字にするには `upper_represent(true)` を呼び出します。

## 10. 関係式商・Zagier 次元との比較

`basis_mod_relations(columns, relations)` は、指定された有限次元空間を入力関係式の張る部分空間で割り、厳密な形式商を計算します。`solve_mzv_basis(weight)` は現在の実験的関係式生成器を使うラッパーです。

```julia
result = solve_mzv_basis(4)

result.basis_indices
result.relation_basis
result.reductions
result.quotient_dimension
result.expected_dimension
result.dimension_status
```

`dimension_status` の意味は次のとおりです。

- `:matches`: 形式商次元と Zagier 次元が一致。
- `:under_reduced`: 形式商が大きく、採用した関係式が不足。
- `:over_reduced`: 形式商が小さく、誤った関係式または実装の不具合の可能性。
- `:not_checked`: 期待次元を与えていない。

重要なのは、`:matches` だけで全ての関係式が正しいと証明されるわけではないことです。各関係式の妥当性を別途確認しなければ、数値 MZV 空間の基底だとは結論できません。詳しくは [MZV 基底・関係式の研究ノート](research/mzv_basis.md)を参照してください。

## 11. 表示と確認

`sortedprint(expr)` は線形結合の各項を重さや語長で整列して標準出力へ表示します。`expr.sortshow` でも同じ整形表示を呼び出せます。`T` は正規化多項式の形式変数です。

```julia
using MzvHoffmanAlgebra

w = Index(1, 2) + Index(3)
sortedprint(w)
w.sortshow

3*T^2 + 2*T + 1
```

## 12. 実装範囲

現在の中心的な対象は MZV の形式代数と関係式生成です。多重ゼータ値の数値評価器、数値積分器、解析接続そのもの、多重 L 値の colored algebra、Gauss 和・Jacobi 和の一般記号計算は未実装です。

荒川・金子『多重ゼータ値入門』に沿った詳細な棚卸しは[講義録の実装対応表](implementation/lecture_notes.md)を参照してください。
