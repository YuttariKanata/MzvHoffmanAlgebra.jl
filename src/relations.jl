# Regularized double-shuffle relations and the sum formula.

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
