# 基本概念と規約

## 形式的な式を厳密に扱う

このパッケージは、多重ゼータ値を浮動小数点数で近似するのではなく、添字や Hoffman 語を基底とする有限線形結合として扱います。係数には `Rational{BigInt}` を用いるため、有理数演算で丸め誤差は発生しません。

| 数学的対象 | Julia の型 | 役割 |
|---|---|---|
| Hoffman 語 | `HoffmanWord` | $x,y$ の語 |
| インデックス | `IndexWord` | 正整数列による単項式 |
| Hoffman 式 | `Hoffman` | Hoffman 語の有限線形結合 |
| Index 式 | `Index` | インデックスの有限線形結合 |
| 形式多項式 | `Poly{A}` | 係数型 $A$ の形式多項式 |

## Orientation

生成元 $z_k$ と Hoffman 語の対応には二つの規約があります。変換関数や一部の積・関係式 API では `orientation` を指定できます。

| 値 | 生成元の定義 | 許容条件 |
|---|---|---|
| `:left`（既定値） | $z_k=yx^{k-1}$ | 最後の成分が 2 以上 |
| `:right` | $z_k=x^{k-1}y$ | 最初の成分が 2 以上 |

講義録で標準的に使われる $z_k=x^{k-1}y$ に合わせる場合は `orientation=:right` を指定します。左右の規約は添字列の反転で対応するため、同じ対象を比較するときは規約を揃える必要があります。

## 積は別々の代数構造

- `shuffle_product`: 反復積分表示に対応する shuffle 積。
- `stuffle_product`: 多重級数表示に対応する stuffle（調和）積。
- `star_stuffle_product`: 等号付き多重ゼータ値に対応する star-stuffle 積。

Hoffman 語の連結 `*` と、MZV の積である shuffle / stuffle は異なる演算です。

## 正規化

端に 1 が現れるなど通常の級数表示が収束しない場合、shuffle / stuffle の積構造を保つ形式的正規化を行います。正規化多項式に現れる `T` は形式変数であり、数値を代入して評価するものではありません。`rho` は stuffle 正規化と shuffle 正規化を結びつけます。

## 関係式と形式商

双対性、Hoffman、Ohno、導分、Le–Murakami、正規化複シャッフル、和公式などの関係式を `Index` の線形結合として生成できます。生成した関係式の集合が関係空間全体を張るかどうかは別の問題です。

`basis_mod_relations` は指定された有限次元空間と入力関係式から、厳密な有理数係数の形式商を計算します。`solve_mzv_basis` は現在選択されている関係式生成器を用いた実験的なラッパーです。返り値の `dimension_status` は Zagier 次元との比較結果であり、各関係式の正しさそのものを検証するものではありません。

## 実装範囲外

多重ゼータ値・多重ゼータ関数の数値評価、数値積分、解析接続を行う機能はありません。また、多重 L 値の colored index、指標付き積、Gauss 和・Jacobi 和も未実装です。詳細は[講義録の実装対応表](implementation/lecture_notes.md)を参照してください。
