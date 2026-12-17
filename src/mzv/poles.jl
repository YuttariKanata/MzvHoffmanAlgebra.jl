#[ mzv_poles.jl ]#

# This file computes principal-part coefficients of one-variable multiple zeta functions.

"""
###################################################################################################
                                      MZV Pole Expansions
###################################################################################################
"""

# Principal parts of one-variable multiple zeta functions.

"""
    MZVPoleExpansion

一変数多重ゼータ関数の s=0 近傍における Laurent 展開係数を、Index の厳密な形式係数として保持します。
数値的な Euler 定数は代入せず、形式変数として扱います。

主なフィールド:
- index, orientation: 入力添字と規約。
- gamma_weighted[j]: Γ(1+s)ζ(k;s) の s^{-j} の係数 c_j。
- zeta_laurent[j][r]: ζ(k;s) の s^{-j} の係数 b_j に現れる Euler 定数 γ の r 乗の係数。
  すなわち b_j = Σ_r γ^r zeta_laurent[j][r] です。

辞書にキーがない次数の係数は 0 です。係数 Index は入力 index と同じ orientation で表現されます。
:right では通常の順序で ζ(k;s)=ζ(k₁+s,k₂,…,kᵣ)、:left では反転規約で ζ(k;s)=ζ(kᵣ+s,kᵣ₋₁,…,k₁) を表します。
"""
struct MZVPoleExpansion
    index::IndexWord
    orientation::Symbol
    gamma_weighted::Dict{Int,Index}
    zeta_laurent::Dict{Int,Dict{Int,Index}}
end

function _pole_index_word(index::IndexWord)
    _validate_positive_indices(Index(index); allow_empty=false, name="index")
    return index
end

function _pole_index_word(index::Index)
    length(index.terms) == 1 ||
        throw(ArgumentError("pole expansion requires a single index, not a linear combination"))
    word, coefficient = first(index.terms)
    isone(coefficient) ||
        throw(ArgumentError("pole expansion requires an index with coefficient one"))
    return _pole_index_word(word)
end

"""
    mzv_pole_expansion(index; orientation=:right) -> MZVPoleExpansion

入力 index に対応する一変数多重ゼータ関数の s=0 における Laurent 係数を、
極の項から定数項まで厳密に計算します。入力は Index、IndexWord、または整数ベクトルです。

shuffle 正規化多項式 Z_shuffle(T)=Σ c_j T^j/j! の係数 c_j は gamma_weighted に格納します。
stuffle 正規化多項式を T=γ のまわりで展開した係数は zeta_laurent に格納します。
返り値は MZVPoleExpansion です。

この計算は形式的な Index 代数上で厳密に行われ、解析接続や数値評価を実行するものではありません。
既定値 :right は講義録の zₖ=x^{k-1}y の順序で、先頭成分をシフトします。
:left では反転された添字規約を用い、最後の成分をシフトします。
"""
function mzv_pole_expansion(index::Union{Index,IndexWord}; orientation::Symbol=:right)
    _check_index_orientation(orientation)
    word = _pole_index_word(index)

    h = Hoffman(word; orientation=orientation)
    shuffle_poly_h = shuffle_regularization_polynomial(h; orientation=orientation)
    stuffle_poly_h = stuffle_regularization_polynomial(h; orientation=orientation)
    shuffle_poly = Poly{Index}(shuffle_poly_h; orientation=orientation)
    stuffle_poly = Poly{Index}(stuffle_poly_h; orientation=orientation)

    max_degree = max(
        maximum(keys(shuffle_poly.terms); init=0),
        maximum(keys(stuffle_poly.terms); init=0)
    )

    gamma_weighted = Dict{Int,Index}()
    for j in 0:max_degree
        coefficient = shuffle_poly[j] * factorial(BigInt(j))
        iszero(coefficient) || (gamma_weighted[j] = coefficient)
    end

    zeta_laurent = Dict{Int,Dict{Int,Index}}()
    for j in 0:max_degree
        gamma_coefficients = Dict{Int,Index}()
        for n in j:max_degree
            coefficient = stuffle_poly[n] *
                div(factorial(BigInt(n)), factorial(BigInt(n - j)))
            _add!(gamma_coefficients, n - j, coefficient)
        end
        isempty(gamma_coefficients) || (zeta_laurent[j] = gamma_coefficients)
    end

    return MZVPoleExpansion(word, orientation, gamma_weighted, zeta_laurent)
end

mzv_pole_expansion(index::AbstractVector{<:Integer}; kw...) =
    mzv_pole_expansion(IndexWord(Int.(index)); kw...)
