# 『多重ゼータ値入門』実装対応表

- 対象資料：荒川恒男・金子昌信『多重ゼータ値入門』九州大学グローバル COE レクチャーノート
- 参照 PDF：[MZV_LectureNotes.pdf](https://www2.math.kyushu-u.ac.jp/~mkaneko/papers/MZV_LectureNotes.pdf)
- 目次の確認日：2026-12-15
- この表はリポジトリの実装を読んで作成した機能棚卸しであり、各定理の数学的正当性を全て証明したという意味ではない。

## 判定基準

- **実装済み**：該当する代数的対象・写像・アルゴリズムをコードが実際に計算できる。
- **一部実装**：基礎部品や一部の関係式はあるが、節で扱う主題全体の自動化・数値評価・一般化はない。
- **未実装**：対応する計算機能が見当たらない。型名や README の説明だけでは実装済みと判定しない。

「実装状況」と「テスト状況」は別に評価する。テストがあることは実装が数学的に完全であることを意味せず、また未テストの関数は動作保証の範囲外である。

## 記法・向きについて

講義録の Hoffman 語は (z_k=x^{k-1}y) の向きで読むのがこのパッケージの `orientation=:right` に対応する。パッケージには `orientation=:left`（(z_k=yx^{k-1})）もある。異なる向きの間ではインデックス列の順序を反転して比較すること。

## 目次に沿った対応表

### 第1章 多重ゼータ値（p.1）

| 節 | 講義録の内容 | 状況 | 現在の実装・不足 |
|---|---|---|---|
| 1.1（p.1） | 級数による定義と具体的な値 | 一部実装 | `IndexWord`/`Index`、許容性判定、Hoffman 語への変換はある。多重級数を収束計算して数値 MZV を返す評価器や、一般の数値定数表はない。 |
| 1.2（p.9） | 多重積分による表示 | 一部実装 | (x,y) の Hoffman 語、反復積分に対応する shuffle 代数と積はある。積分領域・微分形式を受け取る積分器や数値積分はない。 |
| 1.3（p.17） | いろいろな関係式 | 実装済み（形式関係式） | `duality_relation(s)`、`hoffman_relation(s)`、`ohno_relation(s)`、`le_murakami_relation(s)` と和公式を形式的 `Index` 関係式として生成する。線形独立化・基底化と数値評価は対象外。 |
| 1.4（p.23） | 正規化 | 一部実装 | shuffle/stuffle 正規化多項式と `rho` 写像がある。以下の各小節を参照。 |
| 1.4.1（p.23） | 例と一つの方法 | 一部実装 | 正規化アルゴリズムと小さい例のテストはある。本文の全例・全導出を再現するテストではない。 |
| 1.4.2（p.25） | 代数的定式化 | 実装済み（形式代数） | `HoffmanWord`、`IndexWord`、`Hoffman`、`Index`、連結積、shuffle 積、stuffle 積を実装。数値評価写像 (Z) 自体はない。 |
| 1.4.3（p.29） | 級数表示を用いた正規化 | 実装済み（代数的正規化） | `stuffle_regularization_polynomial`、`stuffle_regularization`。データ駆動テストは主に `:left`。 |
| 1.4.4（p.31） | 積分表示を用いた正規化 | 実装済み（代数的正規化） | `shuffle_regularization_polynomial`、`shuffle_regularization`。実際の積分を評価する機能ではない。データ駆動テストは主に `:left`。 |
| 1.4.5（p.35） | ガンマ関数概説 | 一部実装 | ガンマ関数そのものの解析的実装はない。`rho_t`/`rho` がガンマ関数の母関数から得られる正規化変換を形式的に計算する。 |
| 1.4.6（p.45） | 正規化の基本定理 | 実装済み（形式変換・関係空間照合） | `rho` と両正規化多項式を実装。重さ5以下の全正整数インデックスについて、差の各係数が一般正規化複シャッフル関係式の有理数線形包に属することを左右両 convention で厳密検証する。数値評価は行わない。 |
| 1.4.7（p.49） | 正規化された複シャッフル関係式 | 実装済み（生成器） | `regularized_double_shuffle_relation` が任意の `w1 ∈ H¹` と許容的な `w0 ∈ H⁰` から shuffle/stuffle 両方の正規化多項式を生成する。`regularized_double_shuffle_relations` は重さを指定した生成族を返す。係数は形式的 `Index` 関係式であり、線形独立化や数値評価はしない。 |
| 1.4.8（p.52） | 和公式の導出 | 実装済み（形式関係式） | `sum_formula_relation(weight, depth)` が固定重さ・深さの和公式を `Index` 関係式として返し、`sum_formula_relations(weight)` が全深さを生成する。`sum_formula_derivation(weight, depth)` は命題 1.4.25 の ( (-1)^m\operatorname{reg}_{\shuffle}(y^m*x^{k-m-1}y)=S(k,m+1)-S(k,m) ) を形式計算し、両辺の差を検査する。 |
| 1.4.9（p.53） | 多重ゼータ関数の極 | 実装済み（主要部係数） | `mzv_pole_expansion` が shuffle/stuffle 正規化多項式から、`Γ(1+s)ζ(k;s)` の主要部係数と `ζ(k;s)` の Laurent 係数を厳密計算する。Euler 定数は形式変数として保持する。複素解析接続そのものや数値評価は行わない。 |
| 1.5（p.54） | 導分関係式と一般複シャッフル関係式 | 実装済み（形式関係式） | `derivation_relation(s)` と一般複シャッフル生成器を用いて、導分関係式・Ohno 関係式の生成族を扱う。重さ6以下で両生成族の有理数上の関係空間が一致することを厳密テストする。全重さでの基底化は対象外。 |
| 1.5.1（p.54） | 導分関係式 | 実装済み（生成器） | `derivation_relation(index,n)` と `derivation_relations(weight,n)` が `dell` による形式的関係式を生成する。定理の具体例、Hoffman 関係式との一致を厳密テストする。 |
| 1.5.2（p.55） | 定理 1.5.3 の証明 | 対象外（証明） | 証明本文は計算機能ではない。必要な導分・積の計算部品は一部存在する。 |
| 1.5.3（p.63） | 導分関係式と大野の関係式 | 実装済み（有限重さで照合） | `derivation_relations` と `ohno_relations` が対応する生成族を返す。重さ3〜6について生成された関係空間の一致を有理数上の厳密な行基本変形で比較する。 |

### 第2章 多重 L 値（p.65）

| 節 | 講義録の内容 | 状況 | 現在の実装・不足 |
|---|---|---|---|
| 2.1（p.65） | 多重 L 値の定義 | 未実装 | 剰余類・指標・根付き単位などを持つ多重 L 値のデータ構造・級数評価はない。 |
| 2.2（p.67） | 代数的定式化と複シャッフル関係式 | 未実装 | colored/cyclotomic Hoffman 語、指標付き shuffle/stuffle 積はない。 |
| 2.3（p.69） | 正規化と一般複シャッフル関係式 | 未実装 | 多重 L 値用の正規化と一般複シャッフル関係式はない。 |
| 2.4（p.70） | 導分関係式 | 未実装 | 通常 MZV の `dell` はあるが、多重 L 値の指標・色付き導分作用はない。 |
| 2.5（p.71） | 多重 L 関数の極での主要部 | 未実装 | 多重 L 関数の解析接続・極・主要部を扱う機能はない。 |
| 2.6（p.72） | ガウスーヤコビ和 | 未実装 | Gauss sum・Jacobi sum・指標和の型・演算・恒等式はない。 |

> `MPL`、`ShuffleForm`、`HarmonicForm`、`MPLCombination` という型名は存在するが、現状の `ShuffleForm`/`HarmonicForm` は空の型定義であり、多重 L 値の実装とは数えない。

### 第3章 付録：ダイガンマ関数（p.80）

| 範囲 | 内容 | 状況 | 現在の実装・不足 |
|---|---|---|---|
| 第3章 | ダイガンマ関数 | 未実装 | digamma/polygamma、特殊値、漸近展開、MZV との関係を計算する関数はない。第1章 1.4.5 のガンマ関数による母関数の一部を `rho` が扱うこととは別である。 |

### 第4章 おまけ：等号付き多重ゼータ値（p.83）

| 節 | 講義録の内容 | 状況 | 現在の実装・不足 |
|---|---|---|---|
| 4.1（p.83） | 級数による定義と具体的な値 | 一部実装 | `star_stuffle_product` と `starword_to_word` により MZSV の形式的な積・通常語への展開ができる。等号付き級数の数値評価器・具体値の網羅はない。 |
| 4.2（p.84） | いろいろな関係式 | 一部実装 | dual/Hoffman dual/Landen など通常 MZV の変換と star-word 展開の部品がある。MZSV の関係式を本文の範囲で網羅的に生成・検証する仕組みはない。 |
| 4.3（p.86） | MZV と MZSV のある和の母関数 | 未実装 | 対象となる和の母関数を記号的・数値的に生成する機能はない。 |

### 第5章 演習問題略解（p.88）

| 範囲 | 内容 | 状況 | 現在の実装・不足 |
|---|---|---|---|
| 第5章 | 演習問題の略解 | 対象外（解説資料） | 解答全体を再現するコードはない。個々の公式・小例の一部は既存テストに現れるが、演習問題を番号単位で追跡するテスト集はない。 |

## 既存コードの対応先

| ファイル | 主な内容 | 棚卸し上の役割 |
|---|---|---|
| `src/types.jl` | Hoffman/Index/Poly、MPL 系の型 | 第1章の形式代数。MPL 系は未完成の枠組み。 |
| `src/converting.jl`、`src/basefunctions.jl` | Hoffman 語と index の変換、許容性、単位元 | 1.1、1.2、1.4.2 の基盤。 |
| `src/monomials.jl`、`src/products.jl` | shuffle/stuffle/star-stuffle と power/square | 1.2、1.4.2、1.4.7、4.1 の基盤。 |
| `src/regularization.jl` | shuffle/stuffle 正規化、`rho_t`、`rho` | 1.4.1–1.4.7 と 1.4.9 の中心。 |
| `src/duals.jl` | dual、Hoffman dual、Landen dual、star-word 展開 | 1.3、4.2、4.1 の一部。 |
| `src/derivations.jl` | `Hoffman_derivation`、`dell` | 1.5.1、1.5.3 の基盤。 |
| `src/calc.jl` | `hoffman_relation`、`ohno_relation`、関係式生成、行列化、Bareiss 消去 | 1.3、1.5.3 の一部。ファイル内で開発中と明記され、公開 API・テストとも未整備。 |
| `src/relations.jl` | 古典的関係式、導分関係式、一般複シャッフルと和公式 | 1.3–1.5 の形式的関係式を生成。 |
| `src/mzv_poles.jl` | 一変数多重ゼータ関数の主要部 | 1.4.9 の主要部係数を `Index` 形式で厳密計算。 |
| `src/mathcore.jl` | 組合せ論、分割、`zagier_dim` | 関係式・基底計算の補助。 |
| `src/interporation.jl` | `shift`、`sharp_shift` | 講義録の章立て外にある拡張機能。 |
| `src/operators.jl` | index への演算子作用 | 関係式生成の補助的な記法。 |

## テストの現状と不足

既存の `test/runtests.jl`、`test/test_datas.jl`、`test/test_lecture_notes.jl` に加え、`test/test_chapter1_extensions.jl` で一般複シャッフルの基本例、重さ・深さ別の和公式、極の主要部係数（Euler 定数を含む）を厳密テストする。基本的な変換、左右の許容性、shuffle/stuffle、正規化、`rho`、双対、導分、演算子のテストもある。

一方、棚卸し時点で弱かった点は次の通り。

1. `hoffman_relation` と `ohno_relation` の小さい厳密例は追加済み。`solve_mzv_basis` など `calc.jl` の行列化・基底計算は依然として直接検証するテストが不足している。
2. 正規化の大きな固定データは主に `:left` に偏っている。左右変換を通した同値性のテストが必要。
3. `star_stuffle_product` と `starword_to_word` の積構造の整合性を独立に検証するデータが少ない。
4. 第2章・第3章・第4章 4.3 に対応する機能そのものがないため、これらはテスト追加だけでは埋まらない。

この PR では、双対・Hoffman/Ohno 関係式・`rho` と二つの正規化・star-stuffle と star-word 展開・導分の Leibniz 則・Zagier 次元漸化式の参照テストを追加した。また重さ4以下の全正整数 composition の組を対象に、左右両 convention の shuffle/stuffle/star-stuffle の Hoffman 経由差分テスト、可換性、重さ保存を追加した。

## 推奨ロードマップ

### P0 — 既存 MZV コアの信頼性
- 左右両 convention の round-trip / duality / product / regularization を差分テストする。
- `calc.jl` の公開・内部関数に小さい厳密例を追加し、入出力の前提（許容 index、weight、depth）を明示する。
- テスト用乱数には seed を与え、失敗時に再現可能にする。
- `IndexWord` と `HoffmanWord` の成分制約（正整数 index、0/1 Hoffman alphabet）を仕様化し、破壊的変更を避けて検証を追加する。

### P1 — 第1章の形式代数コア
- 双対性・Hoffman・Ohno・Le–Murakami・和公式・導分・一般複シャッフルの形式関係式生成器を実装し、主要な低重さの恒等式を厳密テストする。
- 正規化の基本定理を左右両 convention で重さ5以下の全インデックスに対して検証する。
- 多重ゼータ関数の極は正規化多項式から主要部係数を形式計算する。解析接続・数値評価・級数評価器・数値積分器は本パッケージの今回の実装範囲外とする。

残る発展課題は、関係式の重さ別重複除去・線形独立化・基底計算と `calc.jl` の消去アルゴリズムの整理である。

### P2 — 第4章 MZSV の拡張
- 4.2 の関係式群を列挙し、各公式を個別テストに落とす。
- 4.3 の母関数を形式冪級数として実装する。

### P3 — 第2章・第3章
- 指標・剰余類・根付き単位を持つ colored index/word の型設計から開始し、多重 L 値・Gauss/Jacobi sum・その正規化を実装する。
- digamma/polygamma は MZV 代数から独立した特殊関数モジュールにする。

## 更新ルール

新しい機能を追加したら、その場で該当行の状態・関連ソース・テスト名を更新する。単に型名や README の説明を追加した段階では「実装済み」に変更しない。
