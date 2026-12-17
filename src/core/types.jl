#[ types.jl ]#

# This file contains the type declarations for each

#=
export AbstractOp, OpUp, OpDown, OpLeft, OpRight, OpMinus, OpTau, OpEta, OpPhi, OpDeriv, Operator,
       ZetaExpr, NN, AbstractWord, HoffmanWord, Hoffman, IndexWord, Index,
       Poly, T,
       set_index_orientation!, get_index_orientation
=#


"""
###################################################################################################
                                        Operators
###################################################################################################
"""


#########################################################
########## Operator System ##############################
# 
# AbstractOp (abstract)
#  ├─ OpUp
#  ├─ OpDown
#  ├─ OpLeft
#  ├─ OpRight
#  ├─ OpMinus
#  ├─ OpTau
#  ├─ OpEta
#  ├─ OpPhi
#  └─ OpDeriv
# 
#########################################################

# 抽象シンボル
"""
    AbstractOp

Abstract supertype for the elementary operations used to construct an Operator.
"""
abstract type AbstractOp end

# cntは繰り返しの回数
"""
    OpUp(n=1)

Increase the index entry at the selected end when applied to an index.
"""
struct OpUp    <: AbstractOp
    cnt::Int
end   # ↑
"""
    OpDown(n=1)

Decrease the index entry at the selected end when applied to an index.
"""
struct OpDown  <: AbstractOp
    cnt::Int
end   # ↓
"""
    OpLeft(n=1)

Insert n entries equal to one at the left end of an index.
"""
struct OpLeft  <: AbstractOp
    cnt::Int
end   # ←
"""
    OpRight(n=1)

Insert n entries equal to one at the right end of an index.
"""
struct OpRight <: AbstractOp
    cnt::Int
end   # →
"""
    OpMinus(n=1)

Remove up to n entries from the selected end of an index.
"""
struct OpMinus <: AbstractOp
    cnt::Int
end   # -
"""
    OpTau(n=1)

Represent repeated application of the duality operation.
"""
struct OpTau   <: AbstractOp
    cnt::Int
end   # τ
"""
    OpEta(n=1)

Represent repeated application of Hoffman duality.
"""
struct OpEta   <: AbstractOp
    cnt::Int
end   # η
"""
    OpPhi(n=1)

Represent repeated application of Landen duality.
"""
struct OpPhi   <: AbstractOp
    cnt::Int
end   # φ

# ∂n はパラメータ付き
"""
    OpDeriv(n)
    OpDeriv(count, n)

Represent repeated application of the derivation indexed by n. The one-argument
constructor represents one application.
"""
struct OpDeriv <: AbstractOp
    cnt::Int
    n::Int
end
OpDeriv(n::Int) = OpDeriv(n,1)

(::Type{A})() where {A<:AbstractOp} = A(1)

# Operator
"""
    Operator(ops)

A normalized composition of elementary index operators. Operators are
composed with multiplication and applied with left_act or right_act.
"""
struct Operator
    ops::Vector{AbstractOp}
    function Operator(v::Vector{<:AbstractOp})
        new(clean(v))
    end
end

Operator() = Operator(AbstractOp[])




"""
###################################################################################################
                                        Hoffman MZV
###################################################################################################
"""


# Abstract base for the current zeta-valued expressions.
"""
    ZetaExpr

Abstract supertype for the package's formal zeta-valued expressions.
"""
abstract type ZetaExpr end

# 有理数と整数
"""
    NN

Union of integer and rational scalar types accepted by the formal algebra.
"""
const NN = Union{Integer,Rational}

# ワード = インデックス列。ハッシュ性と軽さ重視で Tuple に
# WordのTupleの中身はimmutableなものにしておいてください！！！
#const Word = Tuple{Vararg{Int}}  # 例: (2,3) など
# Wordの定義を上記から下記へ変更した このためにWordがTupleのようにふるまうインターフェースをbasefunctions.jlに書いた
"""
    AbstractWord

Abstract supertype for immutable word values used as monomial bases.
"""
abstract type AbstractWord <: ZetaExpr end

"""
    HoffmanWord(entries...)

A word in the Hoffman alphabet. The package uses 0 for x and 1 for y.
The empty word is represented by HoffmanWord().
"""
struct HoffmanWord <: AbstractWord
    t::Tuple{Vararg{Int}}
end
"""
    IndexWord(entries...)

A single index word, stored as an immutable tuple of integers. For ordinary
MZV indices, entries are positive integers; admissibility is checked by
the relevant MZV operations. The empty word represents the algebra unit.
"""
struct IndexWord <: AbstractWord
    t::Tuple{Vararg{Int}}
end

HoffmanWord() = HoffmanWord(())
IndexWord()   = IndexWord(())

# The orientation of indices (e.g. :left for z_k=y*x^{k-1} or :right for z_k=x^{k-1}*y)
# is now passed as an argument to conversion functions, instead of using a global state.

# Hoffman 代数の元：ワードの有限線形結合（係数は有理数）
# xy^3x^2 -> [1,2,2,2,1,1]
"""
    Hoffman()
    Hoffman(terms)

A finite rational linear combination of HoffmanWord values. Coefficients
are stored as Rational{BigInt}, and zero terms are discarded.
"""
struct Hoffman <: ZetaExpr
    terms::Dict{HoffmanWord,Rational{BigInt}}
    function Hoffman(d::Dict{HoffmanWord,Rational{BigInt}})
        new(filter(p->!iszero(p.second),d))
    end
end
Hoffman() = Hoffman(Dict{HoffmanWord,Rational{BigInt}}())

# yxyx^3y^2x^2 -> [2,4,1,3]
# もし _INDEX_ORIENTATION がfalseなら
# x^2y^2x^3yxy -> [3,1,4,2]
"""
    Index()
    Index(terms)

A finite rational linear combination of IndexWord values. Coefficients
are stored as Rational{BigInt}, and zero terms are discarded.
"""
struct Index <: ZetaExpr
    terms::Dict{IndexWord, Rational{BigInt}}
    function Index(d::Dict{IndexWord,Rational{BigInt}})
        new(filter(p->!iszero(p.second),d))
    end
end
Index() = Index(Dict{IndexWord,Rational{BigInt}}())

# 多項式一つで済ます
"""
    Poly{A}()

A finite formal polynomial with coefficient values of type A. The
coefficient dictionary is keyed by the exponent of the formal variable T.
"""
struct Poly{A}
    terms::Dict{Int,A}
    function Poly{A}(d::Dict{Int,A}) where A
        new{A}(filter(p->!iszero(p.second),d))
    end
end
Poly{A}() where A = Poly{A}( Dict{Int,A}() )

"""
    T

The formal indeterminate used by the regularization polynomials.
"""
const T::Poly{Rational{BigInt}} = Poly{Rational{BigInt}}( Dict{Int,Rational{BigInt}}( 1 => Rational{BigInt}(1) ) )