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

Exact algebraic data for the Laurent coefficients through the constant
term at s = 0 of a one-variable multiple zeta function. With orientation=:right the input tuple is in the
standard order and ζ(k; s) = ζ(k₁+s,k₂,...,kᵣ). With orientation=:left
the input tuple is reversed relative to standard MZV order, so
ζ(k; s) = ζ(kᵣ+s,kᵣ₋₁,...,k₁).

- index and orientation: the input index and its encoding convention.
- gamma_weighted[j]: the Index coefficient cⱼ in
  Γ(1+s)ζ(k;s) = sum cⱼ s⁻ʲ + O(s).
- zeta_laurent[j][r]: the Index coefficient of γʳ in bⱼ, where
  ζ(k;s) = sum bⱼ s⁻ʲ + O(s) and γ is Euler's constant.

Thus bⱼ = sumᵣ γʳ zeta_laurent[j][r]. Missing dictionary entries mean
zero. Coefficients use the same Index convention as the input.
Euler's constant is kept as a formal scalar, not numerically approximated.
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
    mzv_pole_expansion(index; orientation=:right)

Compute exact Laurent coefficients through the constant term at s = 0
for the one-variable multiple zeta function associated with index.

The shuffle regularization polynomial is expanded as
Z_shuffle(T) = sum cⱼ Tʲ/j!; these cⱼ are returned in
gamma_weighted. The stuffle polynomial is expanded around T = γ as
Z_stuffle(T) = sum bⱼ (T-γ)ʲ/j!; zeta_laurent stores the coefficients of
each power of Euler's constant in the bⱼ.

The calculation is exact in the formal Index algebra. It does not perform
analytic continuation or numerical evaluation of the multiple zeta function.
The default :right convention agrees with the lecture notes'
zₖ = x^(k-1)y and shifts the first index. With :left, the package uses
the reversed index convention and shifts the last index; reverse a
conventional index before passing it.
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
