#[ derivations.jl ]#

# This file defines derivations on the algebras.

"""
###################################################################################################
                                        Derivations
###################################################################################################
"""

"""
    Hoffman_derivation(word::HoffmanWord, image::Vector{Hoffman}) -> Hoffman

Hoffman 語に導分を作用させます。image[1] と image[2] はそれぞれ生成元 x と y の像です。
各文字位置に1回ずつ作用させた項を加える Leibniz 則で計算し、Hoffman の線形結合を返します。
image には x, y の像をこの順で2要素格納してください。
"""
function Hoffman_derivation(w::HoffmanWord, image::Vector{Hoffman})::Hoffman
    s = zero(Hoffman)
    lw = length(w)
    for i in 1:lw
        # Leibniz rule: d(abc) = d(a)bc + ad(b)c + abd(c)
        # Here, we apply the derivation to the i-th letter.
        prefix = Hoffman(w[1:i-1])
        suffix = Hoffman(w[i+1:lw])
        # w[i] is 0 or 1, image is 1-based.
        d_letter = image[w[i]+1]
        
        s = s + prefix * d_letter * suffix
    end
    return s
end

"""
    dell(expr, n::Int; orientation=:left)

Hoffman 代数に導分 ∂ₙ を作用させます。n は導分の次数です。実装では
:left のとき A = y(x+y)^{n-1}x、:right のとき A = x(x+y)^{n-1}y とし、
∂ₙ(x)=A、∂ₙ(y)=-A と定めて Leibniz 則を適用します。

Hoffman / HoffmanWord 入力には Hoffman を、Index / IndexWord 入力には Index を返します。
Index 入力は指定した orientation で Hoffman 表記へ変換してから計算します。
orientation は :left または :right、n は正整数を指定してください。
"""
function dell(h::Hoffman, n::Int; orientation::Symbol=:left)::Hoffman
    s = zero(Hoffman)
    # The derivation ∂_n is defined by its action on the generators x and y.
    # This implementation follows the definition from oldhoffman.jl.
    local xyn1::Hoffman
    if orientation === :left
        # ∂_n(x) = y * (x+y)^(n-1) * x
        xyn1 = y * (x+y)^(n-1) * x
    elseif orientation === :right
        # ∂_n(x) = x * (x+y)^(n-1) * y
        xyn1 = x * (x+y)^(n-1) * y
    else
        throw(ArgumentError("orientation must be :left or :right"))
    end
    image = [xyn1, -xyn1]
    for (w, c) in h.terms
        s = s + Hoffman_derivation(w, image) * c
    end
    return s
end

dell(idx::Index, n::Int; orientation::Symbol=:left)::Index = Index(dell(Hoffman(idx; orientation=orientation), n; orientation=orientation); orientation=orientation)
dell(w::HoffmanWord, n::Int; kw...)::Hoffman = dell(Hoffman(w), n; kw...)
dell(w::IndexWord, n::Int; kw...)::Index = Index(dell(Hoffman(w), n; kw...))
