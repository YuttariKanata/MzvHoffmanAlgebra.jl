# 基本概念と規約

## 形式代数と係数

このパッケージは、多重ゼータ値を浮動小数点数で評価するのではなく、Hoffman 語やインデックスを基底とする形式的な線形結合として扱います。線形結合の係数は `Rational{BigInt}` で保持されるため、有理数の演算に丸め誤差はありません。

| 数学的対象 | Julia の型 | 内容 |
|---|---|---|
| Hoffman 語 | `HoffmanWord` | 0 と 1 からなる単語 |
| インデックス語 | `IndexWord` | 正整数列による1つのインデックス |
| Hoffman 式 | `Hoffman` | Hoffman 語の有限線形結合 |
| Index 式 | `Index` | インデックス語の有限線形結合 |
| 形式多項式 | `Poly{A}` | 係数型 A の有限多項式 |

`HoffmanWord` の内部アルファベットは `x=0`、`y=1` です。`IndexWord` は単項式、`Index` はその有限線形結合です。空語は代数単位元として扱われます。

## Orientation

`orientation` は、生成元 `z_k` を Hoffman 語のどの向きで読むかを選びます。

| 値 | 定義 | Index の許容条件 | Hoffman 語の許容条件 |
|---|---|---|---|
| `:left`（既定値） | \(z_k=yx^{k-1}\) | 最後の成分 ≥ 2 | 先頭 1、末尾 0 |
| `:right` | \(z_k=x^{k-1}y\) | 最初の成分 ≥ 2 | 先頭 0、末尾 1 |

これは単なる表示方向ではなく、Index と Hoffman の相互変換や admissibility の解釈に関係します。講義録の標準的な語順には `:right` が対応します。異なる規約の式を直接比較せず、添字列を反転するなどして向きを揃えてください。

## 重さと深さ

インデックス `(k_1,\ldots,k_r)` の重さは \(k_1+\cdots+k_r\)、深さは成分数 r です。Hoffman 語では、対応するインデックスの深さは文字 y（内部表現 1）の個数に対応します。

`sharp_shift` は実装上 \(2^{\mathrm{depth}}S^{1/2}\) です。重さを使った \(2^{\mathrm{weight}}\) ではありません。

## 三つの積

- **連結**: HoffmanWord の `*` は語そのものの連結です。
- **Shuffle 積**: 反復積分表示に由来する Hoffman algebra の積です。
- **Stuffle 積**: 多重級数表示に由来する Index algebra の quasi-shuffle（調和）積です。
- **Star-stuffle 積**: 等号付き多重ゼータ値に対応する積です。

これらは別の演算です。Hoffman 語の連結を MZV の積と混同しないでください。

## 正規化

発散する端の 1 を形式変数 `T` として扱い、shuffle / stuffle の各積構造と整合する正規化多項式を作ります。`shuffle_regularization_polynomial` と `stuffle_regularization_polynomial` はそれぞれ `Poly{Hoffman}` または `Poly{Index}` を返し、定数項が正規化値です。

`rho` は母関数
\[
\rho(e^{Tu})=A(u)e^{Tu},\qquad
A(u)=\exp\left(\sum_{n\ge2}\frac{(-1)^n}{n}\zeta(n)u^n\right)
\]
で定義される写像です。

## 関係式生成と基底化は別

双対性、Hoffman、Ohno、導分、Le–Murakami、和公式、正規化複シャッフルなどの関係式生成関数は、関係式の生成族を返します。生成族に含まれる関係式は従属・重複することがあり、生成関数自体は関係空間の基底を返すものではありません。

`basis_mod_relations` は、ユーザーが与えた有限次元空間と関係式行列の形式商を厳密に計算します。`solve_mzv_basis` は現行の選択関係式族を用いて同様の計算をする実験的 API です。Zagier 次元との一致は次元の整合性を示しますが、入力関係式の真偽を単独で証明するものではありません。

## 実装範囲外

このパッケージは MZV の数値評価、数値積分、解析接続そのものを行いません。多重 L 値の colored index や指標付き積、Gauss 和・Jacobi 和も現時点では未実装です。詳細は[講義録の実装対応表](implementation/lecture_notes.md)を参照してください。
