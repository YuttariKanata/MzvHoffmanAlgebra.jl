#[ relations.jl ]#

# This file defines classical MZV relations, derivation relations, and sum formulas.

"""
###################################################################################################
                                      MZV Relations
###################################################################################################
"""


@inline function _check_index_orientation(orientation::Symbol)
    (orientation === :left || orientation === :right) ||
        throw(ArgumentError("orientation must be :left or :right"))
    return orientation
end

function _validate_positive_indices(idx::Index; allow_empty::Bool=false, name::AbstractString="index")
    isempty(idx) && allow_empty && return idx
    isempty(idx) && throw(ArgumentError("$name must contain at least one index word"))

    for w in keys(idx)
        if isempty(w) && !allow_empty
            throw(ArgumentError("$name must not contain the empty word"))
        end
        all(k -> k > 0, w) ||
            throw(DomainError(w, "$name must contain only positive indices"))
    end
    return idx
end

_as_index(x::Index) = x
_as_index(x::IndexWord) = Index(x)

"""
    regularized_double_shuffle_relation(w1, w0; orientation=:right)

正規化複シャッフル関係式を、入力 w1 と w0 から計算します。w1 は正整数成分からなる任意の Index / IndexWord
（空語可）、w0 は同じく正整数成分からなり、指定 orientation で admissible な Index / IndexWord（空語可）です。

戻り値は名前付きタプル (shuffle, stuffle) です。各フィールドは Poly{Index} で、T の各次数の係数が
それぞれ shuffle 正規化・stuffle 正規化から得られる Index 関係式を表します。これらは関係式なので、
形式的な Index の線形結合としては一般に 0 ではありません。

orientation の既定値は :right（zₖ=x^{k-1}y）です。:left も指定できます。空でない入力の成分は正でなければならず、
w0 は指定規約で admissible でなければなりません。
"""
function regularized_double_shuffle_relation(
    w1::Union{Index,IndexWord},
    w0::Union{Index,IndexWord};
    orientation::Symbol=:right
)
    _check_index_orientation(orientation)
    i1 = _validate_positive_indices(_as_index(w1); allow_empty=true, name="w1")
    i0 = _validate_positive_indices(_as_index(w0); allow_empty=true, name="w0")

    is_admissible(i0; orientation=orientation) ||
        throw(ArgumentError("w0 must be admissible for orientation=$orientation"))

    h1 = Hoffman(i1; orientation=orientation)
    h0 = Hoffman(i0; orientation=orientation)
    difference = shuffle_product(h1, h0) -
                 stuffle_product(h1, h0; orientation=orientation)

    shuffle_poly = shuffle_regularization_polynomial(difference; orientation=orientation)
    stuffle_poly = stuffle_regularization_polynomial(difference; orientation=orientation)

    return (
        shuffle=Poly{Index}(shuffle_poly; orientation=orientation),
        stuffle=Poly{Index}(stuffle_poly; orientation=orientation)
    )
end

const _DoubleShuffleRecord = NamedTuple{
    (:w1, :w0, :shuffle, :stuffle),
    Tuple{IndexWord,IndexWord,Poly{Index},Poly{Index}}
}

"""
    regularized_double_shuffle_relations(weight; orientation=:right)

総重さ weight の正規化複シャッフル関係式を生成する族を返します。各要素は
(w1, w0, shuffle, stuffle) の名前付きタプルで、shuffle と stuffle は Poly{Index} です。

これは生成族であって、線形独立な基底ではありません。異なる入力対から重複・従属する関係式が得られることがあります。
weight は正整数で、重さ 1 と 2 では空のベクトルを返します。orientation の既定値は :right です。
"""
function regularized_double_shuffle_relations(weight::Int; orientation::Symbol=:right)
    weight >= 1 || throw(DomainError(weight, "weight must be positive"))
    _check_index_orientation(orientation)

    result = _DoubleShuffleRecord[]
    weight < 3 && return result

    for w1_weight in 1:(weight - 2)
        w0_weight = weight - w1_weight
        admissible_w0 = admissible_indices(w0_weight; orientation=orientation)

        for v1 in compositions(w1_weight), v0 in admissible_w0
            relation = regularized_double_shuffle_relation(
                IndexWord(v1), IndexWord(v0); orientation=orientation
            )
            if !iszero(relation.shuffle) || !iszero(relation.stuffle)
                push!(result, (
                    w1=IndexWord(v1),
                    w0=IndexWord(v0),
                    shuffle=relation.shuffle,
                    stuffle=relation.stuffle
                ))
            end
        end
    end
    return result
end

"""
    sum_formula_relation(weight, depth; orientation=:right)

重さ weight、深さ depth の和公式
Σ ζ(k₁,…,k_depth) = ζ(weight)
を Index の線形結合として返します。和は、各成分が正で、指定 orientation に関して admissible な
重さ・深さを持つ全インデックスにわたります。

depth は 1 以上、weight は depth+1 以上でなければなりません。条件に反する場合は DomainError または
ArgumentError を投げます。orientation の既定値 :right は先頭成分が 2 以上の規約です。:left では添字を反転した規約を使います。
"""
function sum_formula_relation(weight::Int, depth::Int; orientation::Symbol=:right)
    _check_index_orientation(orientation)
    depth >= 1 || throw(DomainError(depth, "depth must be positive"))
    weight >= depth + 1 ||
        throw(ArgumentError("a depth-$depth admissible index requires weight >= $(depth + 1)"))

    relation = Index()
    for v in compositions(weight - 1, depth)
        position = orientation === :right ? firstindex(v) : lastindex(v)
        v[position] += 1
        relation += Index(v)
    end
    return relation - Index(weight)
end

"""
    sum_formula_relations(weight; orientation=:right)

重さ weight に対して、深さ 1 から weight-1 までの和公式を Index のベクトルとして返します。
weight は正整数でなければなりません。weight=1 では空のベクトルを返します。
orientation の既定値は :right です。
"""
function sum_formula_relations(weight::Int; orientation::Symbol=:right)
    weight >= 1 || throw(DomainError(weight, "weight must be positive"))
    _check_index_orientation(orientation)
    return Index[
        sum_formula_relation(weight, depth; orientation=orientation)
        for depth in 1:(weight - 1)
    ]
end


"""
    sum_formula_derivation(weight, depth; orientation=:right)

講義録の命題 1.4.25 に現れる和公式の導出を形式計算で再現します。
重さ weight、深さ depth に対して、1 の depth 乗と残りの単一添字との stuffle 積を作り、
shuffle 正規化した式と隣接する深さの和公式の差を比較します。

戻り値は harmonic_product、regularized、depth_difference、identity を持つ名前付きタプルです。
identity は両辺の差であり、正しければ零 Index になります。depth は 1 以上、
weight は depth+2 以上が必要です。orientation の既定値は :right です。
"""
function sum_formula_derivation(weight::Int, depth::Int; orientation::Symbol=:right)
    _check_index_orientation(orientation)
    depth >= 1 || throw(DomainError(depth, "depth must be positive"))
    weight >= depth + 2 ||
        throw(ArgumentError("Proposition 1.4.25 requires weight >= depth + 2"))

    y_power = Hoffman(Index(ones(Int, depth)); orientation=orientation)
    zeta_factor = Hoffman(Index(weight - depth); orientation=orientation)
    harmonic_product = stuffle_product(y_power, zeta_factor; orientation=orientation)
    regularized = Index(
        shuffle_regularization(harmonic_product; orientation=orientation);
        orientation=orientation
    )

    depth_difference =
        sum_formula_relation(weight, depth + 1; orientation=orientation) -
        sum_formula_relation(weight, depth; orientation=orientation)
    identity = (-1)^depth * regularized - depth_difference

    return (
        harmonic_product=harmonic_product,
        regularized=regularized,
        depth_difference=depth_difference,
        identity=identity
    )
end


"""
    duality_relation(index; orientation=:left)

admissible な単一インデックス k に対する双対関係式
Index(k) - dual(Index(k))
を返します。index は正整数成分からなるベクトルまたは IndexWord です。空添字、非正成分、
指定 orientation で非 admissible な添字は受け付けません。

orientation は :left（末尾成分が 2 以上）または :right（先頭成分が 2 以上）です。
"""
function duality_relation(k::AbstractVector{<:Integer}; orientation::Symbol=:left)
    v = _validated_admissible_vector(k, orientation)
    idx = Index(v)
    return idx - dual(idx; orientation=orientation)
end

duality_relation(k::IndexWord; kw...) = duality_relation(collect(k.t); kw...)

"""
    duality_relations(weight; orientation=:left)

指定した重さの admissible な全インデックスについて、双対関係式を生成して Index のベクトルとして返します。
恒等式になる零関係式は結果から除外します。weight は 2 以上です。orientation は :left / :right を指定できます。
"""
function duality_relations(weight::Int; orientation::Symbol=:left)
    weight >= 2 || throw(DomainError(weight, "weight must be at least 2"))
    _check_index_orientation(orientation)
    result = Index[]
    for k in admissible_indices(weight; orientation=orientation)
        relation = duality_relation(k; orientation=orientation)
        iszero(relation) || push!(result, relation)
    end
    return result
end

function _reverse_index(idx::Index)::Index
    return Index(Dict(IndexWord(reverse(w.t)) => c for (w, c) in idx.terms))
end

function _validated_admissible_vector(k, orientation::Symbol)
    _check_index_orientation(orientation)
    v = Int.(collect(k))
    isempty(v) && throw(ArgumentError("index must be nonempty"))
    all(x -> x > 0, v) || throw(DomainError(v, "index components must be positive"))
    is_admissible(Index(v); orientation=orientation) ||
        throw(ArgumentError("index must be admissible for orientation=$orientation"))
    return v
end

function _canonical_left_vector(k, orientation::Symbol)
    v = _validated_admissible_vector(k, orientation)
    orientation === :right && reverse!(v)
    return v
end

function _restore_orientation(idx::Index, orientation::Symbol)
    return orientation === :left ? idx : _reverse_index(idx)
end

function _hoffman_relation_left(k::Vector{Int})
    r = length(k)
    relation = Index()

    for i in 1:r
        raised = copy(k)
        raised[i] += 1
        relation += Index(raised)
    end

    for i in 1:r
        for j in 1:(k[i] - 1)
            split = Vector{Int}(undef, r + 1)
            if i > 1
                copyto!(split, 1, k, 1, i - 1)
            end
            split[i] = j
            split[i + 1] = k[i] - j + 1
            if i < r
                copyto!(split, i + 2, k, i + 1, r - i)
            end
            relation -= Index(split)
        end
    end
    return relation
end

"""
    hoffman_relation(index; orientation=:left)

1つの admissible index に対する Hoffman の関係式を Index として返します。
index は正整数成分のベクトルまたは IndexWord です。:right は講義録の語順（先頭成分が 2 以上）、
:left はその反転規約です。
"""
function hoffman_relation(k::AbstractVector{<:Integer}; orientation::Symbol=:left)
    v = _canonical_left_vector(k, orientation)
    return _restore_orientation(_hoffman_relation_left(v), orientation)
end

hoffman_relation(k::IndexWord; kw...) = hoffman_relation(collect(k.t); kw...)

"""
    hoffman_relations(weight; orientation=:left)

指定した重さの admissible な全インデックスに対する Hoffman 関係式を Index のベクトルとして返します。
weight は 2 以上です。返り値は生成族であり、独立な基底であることを保証しません。
"""
function hoffman_relations(weight::Int; orientation::Symbol=:left)
    weight >= 2 || throw(DomainError(weight, "weight must be at least 2"))
    _check_index_orientation(orientation)
    return Index[
        hoffman_relation(k; orientation=orientation)
        for k in admissible_indices(weight; orientation=orientation)
    ]
end

function _weak_compositions(n::Int, depth::Int)
    n >= 0 || throw(DomainError(n, "increment must be nonnegative"))
    depth >= 1 || throw(DomainError(depth, "depth must be positive"))
    result = Vector{Vector{Int}}()
    current = zeros(Int, depth)

    function visit(remaining::Int, position::Int)
        if position == depth
            current[position] = remaining
            push!(result, copy(current))
            return
        end
        for value in 0:remaining
            current[position] = value
            visit(remaining - value, position + 1)
        end
    end

    visit(n, 1)
    return result
end

function _ohno_relation_left(k::Vector{Int}, increment::Int)
    dual_index = collect(dual(index(k)))
    relation = Index()

    for e in _weak_compositions(increment, length(k))
        relation += Index(k .+ e)
    end
    for e in _weak_compositions(increment, length(dual_index))
        relation -= Index(dual_index .+ e)
    end
    return relation
end

"""
    ohno_relation(index, increment; orientation=:left)

admissible な index と非負整数 increment に対する Ohno 関係式を返します。
index とその双対に対し、各成分へ総和 increment となる非負整数列を加えた項の総和を取り、
両者の差を Index で返します。index は正整数成分からなり、指定 orientation で admissible でなければなりません。
increment は 0 以上です。
"""
function ohno_relation(k::AbstractVector{<:Integer}, increment::Int; orientation::Symbol=:left)
    increment >= 0 || throw(DomainError(increment, "increment must be nonnegative"))
    v = _canonical_left_vector(k, orientation)
    return _restore_orientation(_ohno_relation_left(v, increment), orientation)
end

ohno_relation(k::IndexWord, increment::Int; kw...) =
    ohno_relation(collect(k.t), increment; kw...)

"""
    ohno_relations(weight, increment; orientation=:left)

重さ weight の admissible な全インデックスについて、increment 次の Ohno 関係式を生成します。
返り値の関係式の重さは weight+increment です。weight は 2 以上、increment は 0 以上です。
orientation は :left / :right を指定できます。
"""
function ohno_relations(weight::Int, increment::Int; orientation::Symbol=:left)
    weight >= 2 || throw(DomainError(weight, "weight must be at least 2"))
    increment >= 0 || throw(DomainError(increment, "increment must be nonnegative"))
    _check_index_orientation(orientation)
    result = Index[]
    for k in admissible_indices(weight; orientation=orientation)
        relation = ohno_relation(k, increment; orientation=orientation)
        iszero(relation) || push!(result, relation)
    end
    return result
end

"""
    derivation_relation(index, n; orientation=:left)

admissible な Index または IndexWord に次数 n の導分 ∂ₙ を作用させ、対応する Index 関係式を返します。
n は正整数で、入力の各添字は指定 orientation に関して admissible でなければなりません。
返り値の重さは入力の重さ+n です。
"""
function derivation_relation(index::Union{Index,IndexWord}, n::Int; orientation::Symbol=:left)
    _check_index_orientation(orientation)
    n >= 1 || throw(DomainError(n, "derivation degree must be positive"))
    idx = _validate_positive_indices(_as_index(index); name="index")
    for word in keys(idx.terms)
        is_admissible(Index(word); orientation=orientation) ||
            throw(ArgumentError("every index in the input must be admissible for orientation=$orientation"))
    end
    return dell(idx, n; orientation=orientation)
end

derivation_relation(k::AbstractVector{<:Integer}, n::Int; kw...) =
    derivation_relation(Index(k), n; kw...)

"""
    derivation_relations(weight, n; orientation=:left)

重さ weight の admissible な全インデックスに次数 n の導分 ∂ₙ を作用させ、
生成された Index 関係式をベクトルとして返します。weight は 2 以上、n は正整数です。
返り値の重さは weight+n です。
"""
function derivation_relations(weight::Int, n::Int; orientation::Symbol=:left)
    weight >= 2 || throw(DomainError(weight, "input weight must be at least 2"))
    n >= 1 || throw(DomainError(n, "derivation degree must be positive"))
    _check_index_orientation(orientation)
    result = Index[]
    for k in admissible_indices(weight; orientation=orientation)
        relation = derivation_relation(k, n; orientation=orientation)
        iszero(relation) || push!(result, relation)
    end
    return result
end

function _bernoulli_numbers(n::Int)
    numbers = Vector{Rational{BigInt}}(undef, n + 1)
    numbers[1] = BigInt(1) // BigInt(1)
    for m in 1:n
        total = zero(Rational{BigInt})
        for j in 0:(m - 1)
            total += binomial(BigInt(m + 1), j) * numbers[j + 1]
        end
        numbers[m + 1] = -total / BigInt(m + 1)
    end
    return numbers
end

"""
    le_murakami_relation(half_weight, height; orientation=:left)

重さ 2*half_weight、高さ height の Le–Murakami 関係式を返します。
右辺は Euler の偶数ゼータ値公式を用いて ζ(2*half_weight) の有理数倍に書き換えられます。
half_weight は 1 以上、height は 1 から half_weight までです。
"""
function le_murakami_relation(half_weight::Int, height::Int; orientation::Symbol=:left)
    half_weight >= 1 || throw(DomainError(half_weight, "half_weight must be positive"))
    1 <= height <= half_weight ||
        throw(ArgumentError("height must lie between 1 and half_weight"))
    _check_index_orientation(orientation)

    bernoulli = _bernoulli_numbers(2 * half_weight)
    sum_coefficient = zero(Rational{BigInt})
    for r in 0:(half_weight - height)
        sum_coefficient +=
            binomial(BigInt(2 * half_weight + 1), 2 * r) *
            (BigInt(2) - BigInt(2)^(2 * r)) *
            bernoulli[2 * r + 1]
    end
    zeta_coefficient =
        -2 * sum_coefficient /
        (BigInt(2 * half_weight + 1) * BigInt(2)^(2 * half_weight) *
         bernoulli[2 * half_weight + 1])

    lhs = Index()
    for k in admissible_indices(2 * half_weight; orientation=orientation)
        count(x -> x > 1, k) == height || continue
        lhs += (isodd(length(k)) ? -1 : 1) * Index(k)
    end
    return lhs - zeta_coefficient * Index(2 * half_weight)
end

"""
    le_murakami_relations(half_weight; orientation=:left)

重さ 2*half_weight における全ての高さの Le–Murakami 関係式を Index のベクトルとして返します。
half_weight は正整数です。
"""
function le_murakami_relations(half_weight::Int; orientation::Symbol=:left)
    half_weight >= 1 || throw(DomainError(half_weight, "half_weight must be positive"))
    _check_index_orientation(orientation)
    return Index[
        le_murakami_relation(half_weight, height; orientation=orientation)
        for height in 1:half_weight
    ]
end
