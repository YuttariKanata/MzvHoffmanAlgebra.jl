#[ relations.jl ]#

# This file defines generators for regularized double-shuffle relations and sum formulas.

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

Compute the two regularized double-shuffle relations attached to
w1 shuffle w0 - w1 stuffle w0.

The inputs are index words or finite linear combinations of index words.
Every component must be positive, and w0 must be admissible in the selected
convention (the analogue of H⁰). The empty word is allowed.

The returned named tuple has fields shuffle and stuffle. Each is a
Poly{Index}: its coefficient of T^j is the index relation obtained
from the corresponding shuffle or stuffle regularization. These coefficient
combinations evaluate to zero as MZV relations; they are not expected to be
the zero elements of the formal Index algebra.

The default :right convention is the one used in the lecture notes,
zₖ = x^(k-1)y. With :left, the index sequence is reversed relative
to that convention.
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

Generate the regularized double-shuffle relations of total weight weight
from pairs of monomial inputs w1 in H¹ and admissible w0 in H⁰.

The result is a generating family, not a linearly independent basis.
Different input pairs can yield dependent or duplicate relations. Each record
contains the input words (w1, w0) and the two regularization polynomials
(shuffle, stuffle).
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

Return the formal index relation for the sum formula

sum(ζ(k₁,...,kᵣ)) = ζ(weight),

where the sum runs over all positive indices of the requested weight and
depth that are admissible in the selected convention. The inputs must satisfy
weight >= depth + 1 and depth >= 1.

The lecture-note convention is :right, where admissibility means the
first index is at least two. The :left convention reverses each index.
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

Return the sum-formula relations for all depths 1:weight-1.
For weight < 2, the result is empty.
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

Reproduce the algebraic step in Proposition 1.4.25 of the lecture notes.

For k = weight and m = depth, construct the harmonic product
y^m * x^(k-m-1)y, apply shuffle regularization, and convert the result
to Index form. The proposition states

(-1)^m reg_shuffle(y^m * x^(k-m-1)y) = S(k,m+1) - S(k,m),

where S(k,r) is the sum of all admissible indices of weight k and depth r.

The returned named tuple contains the harmonic product, its regularization,
the depth difference, and their formal difference identity, which should
be zero. The condition k >= m+2 is required. Both index conventions are
supported; :left is obtained by reversing the Hoffman words.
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

Return the formal relation index - dual(index) for an admissible index.
"""
function duality_relation(k::AbstractVector{<:Integer}; orientation::Symbol=:left)
    v = _validated_admissible_vector(k, orientation)
    idx = Index(v)
    return idx - dual(idx; orientation=orientation)
end

duality_relation(k::IndexWord; kw...) = duality_relation(collect(k.t); kw...)

"""
    duality_relations(weight; orientation=:left)

Generate the duality relations for all admissible indices of the given weight.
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

Return Hoffman's relation for one admissible index. The :right convention
uses the lecture-note order (first component at least two); :left reverses it.
"""
function hoffman_relation(k::AbstractVector{<:Integer}; orientation::Symbol=:left)
    v = _canonical_left_vector(k, orientation)
    return _restore_orientation(_hoffman_relation_left(v), orientation)
end

hoffman_relation(k::IndexWord; kw...) = hoffman_relation(collect(k.t); kw...)

"""
    hoffman_relations(weight; orientation=:left)

Generate Hoffman's relations for all admissible indices of the given weight.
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

Return Ohno's relation of the specified nonnegative increment for an
admissible index. The output is the difference between the increment sums
over the index and its dual.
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

Generate Ohno relations for all admissible indices of the given weight.
The resulting relations have weight weight + increment.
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

Apply the derivation partial_n to an admissible index and return the resulting
formal MZV relation. The output has weight weight(index) + n.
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

Generate the derivation relations partial_n(w) for all admissible input
indices of weight weight. Every returned relation has weight weight + n.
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

Return the Le-Murakami relation at weight 2*half_weight and the specified
height. The right-hand side is rewritten as a rational multiple of
zeta(2*half_weight), using Euler's even-zeta formula.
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

Return all Le-Murakami relations at even weight 2*half_weight, one for each
possible height.
"""
function le_murakami_relations(half_weight::Int; orientation::Symbol=:left)
    half_weight >= 1 || throw(DomainError(half_weight, "half_weight must be positive"))
    _check_index_orientation(orientation)
    return Index[
        le_murakami_relation(half_weight, height; orientation=orientation)
        for height in 1:half_weight
    ]
end
