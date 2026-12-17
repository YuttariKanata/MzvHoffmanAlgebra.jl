#[ regularization.jl ]#

# This file defines functions for regularization and the rho map.

"""
###################################################################################################
                                        Regularization
###################################################################################################
"""

# Helper to split a word into (remainder, count) of consecutive values at the "divergent" end.
# If orientation is :left, divergence is at the end (suffix).
# If orientation is :right, divergence is at the start (prefix).
function _split_consecutive(w::W, val::Int, orientation::Symbol) where W <: AbstractWord
    t = w.t
    len = length(t)
    cnt = 0
    
    if orientation === :left
        # Count from end
        while cnt < len && t[end-cnt] == val
            cnt += 1
        end
        return (W(t[1:end-cnt]), cnt)
    elseif orientation === :right
        # Count from start
        while cnt < len && t[1+cnt] == val
            cnt += 1
        end
        return (W(t[cnt+1:end]), cnt)
    else
        throw(ArgumentError("orientation must be :left or :right"))
    end
end

# Generic regularization kernel
"""
    _regularize(input::P, product_op, pow_op, val::Int, orientation::Symbol) where P <: Union{Hoffman, Index} -> Poly{P}

 - product_op: 積の定義(`shuffle_product` または `stuffle_product`).
 - pow_op: `T^n` の生成ルール.
 - シャッフル正規化なら sh_y_pow (`y^{⧢ n} = n! y^n`).
 - 調和正規化なら st_index1_pow (`(1)^{*n}`).
 - val: 発散判定に使う値 (`Hoffman`なら `1`、`Index`なら `1`) .
 - orientation: 左右どちらを見るか.
"""
function _regularize(input::P, product_op, pow_op, val::Int, orientation::Symbol) where P <: Union{Hoffman, Index}
    
    z = copy(input)
    res = zero(Poly{P})
    
    while !iszero(z)
        # 1. Find max consecutive count
        max_cnt = -1
        for w in keys(z.terms)
            _, cnt = _split_consecutive(w, val, orientation)
            if cnt > max_cnt
                max_cnt = cnt
            end
        end
        
        # If max_cnt is 0, it means no divergence found (or we are done with divergent parts).
        # We still need to add these terms to T^0.
        
        # 2. Collect terms with max_cnt
        targets = Vector{Tuple{keytype(P), valtype(P)}}()
        for (w, c) in z.terms
            _, cnt = _split_consecutive(w, val, orientation)
            if cnt == max_cnt
                push!(targets, (w, c))
            end
        end
        
        # 3. Process targets
        pow_term = pow_op(max_cnt) # T^k equivalent in the algebra
        
        for (w, c) in targets
            rem, _ = _split_consecutive(w, val, orientation)
            
            # Construct the term: rem * val^k (or val^k * rem depending on orientation/product)
            # Since shuffle/stuffle are commutative, order doesn't strictly matter for the result,
            # but we must be consistent with how we split.
            # We split `w` into `rem` and `val^k`.
            # So `w` approx `rem * val^k`.
            correction = product_op(P(rem), pow_term)
            
            denom = correction[w]
            if iszero(denom)
                error("Algorithm failure: Leading term not found in product.")
            end
            
            diff = c // denom
            
            # Subtract from z
            z = z - correction * diff
            
            # Add to result polynomial
            current_poly_term = get(res.terms, max_cnt, zero(P))
            res.terms[max_cnt] = current_poly_term + P(rem) * diff
        end
    end
    
    return res
end

"""
    stuffle_regularization_polynomial(x; orientation::Symbol=:left)

Index 式を stuffle 積に関して正規化し、形式変数 T の多項式 Poly{Index} を返します。
発散端の Index(1) を T として扱い、T^j の係数は重さを保つ Index の線形結合です。
定数項（T^0）が stuffle 正規化値です。orientation は :left / :right を指定でき、既定値は :left です。
"""
function stuffle_regularization_polynomial(idx::Index; orientation::Symbol=:left)::Poly{Index}
    _regularize(idx, stuffle_product, st_index1_pow, 1, orientation)
end

"""
    stuffle_regularization_polynomial(h::Hoffman; orientation::Symbol=:left) -> Poly{Hoffman}

Hoffman 式を指定された orientation で Index 表記に変換して stuffle 正規化し、Poly{Hoffman} に戻します。
各次数の係数は Hoffman 表記です。
"""
function stuffle_regularization_polynomial(h::Hoffman; orientation::Symbol=:left)::Poly{Hoffman}
    idx = Index(h, orientation=orientation)
    poly_i = stuffle_regularization_polynomial(idx, orientation=orientation)
    return Poly{Hoffman}(poly_i, orientation=orientation)
end
stuffle_regularization_polynomial(w::IndexWord; orientation::Symbol=:left) = stuffle_regularization_polynomial(Index(w), orientation=orientation)
stuffle_regularization_polynomial(w::HoffmanWord; orientation::Symbol=:left) = stuffle_regularization_polynomial(Hoffman(w), orientation=orientation)

"""
    shuffle_regularization_polynomial(x; orientation::Symbol=:left)

Hoffman 式を shuffle 積に関して正規化し、形式変数 T の多項式 Poly{Hoffman} を返します。
発散端の Hoffman 生成元 y を T として扱い、T^j の係数は Hoffman の線形結合です。
定数項（T^0）が shuffle 正規化値です。orientation は :left / :right を指定でき、既定値は :left です。
"""
function shuffle_regularization_polynomial(h::Hoffman; orientation::Symbol=:left)::Poly{Hoffman}
    _regularize(h, shuffle_product, sh_y_pow, 1, orientation)
end

"""
    shuffle_regularization_polynomial(idx::Index; orientation::Symbol=:left) -> Poly{Index}

Index 式を指定された orientation で Hoffman 表記に変換して shuffle 正規化し、Poly{Index} に戻します。
各次数の係数は Index 表記です。
"""
function shuffle_regularization_polynomial(idx::Index; orientation::Symbol=:left)::Poly{Index}
    h = Hoffman(idx, orientation=orientation)
    poly_h = shuffle_regularization_polynomial(h, orientation=orientation)
    return Poly{Index}(poly_h, orientation=orientation)
end
shuffle_regularization_polynomial(w::HoffmanWord; orientation::Symbol=:left) = shuffle_regularization_polynomial(Hoffman(w), orientation=orientation)
shuffle_regularization_polynomial(w::IndexWord; orientation::Symbol=:left) = shuffle_regularization_polynomial(Index(w), orientation=orientation)

"""
    stuffle_regularization(x; orientation::Symbol=:left)

stuffle 正規化多項式の定数項（T^0）を返します。添字が既に admissible なら元の式を返し、
発散項を含む場合は stuffle 積と整合する有限部分を抽出します。Index / IndexWord と Hoffman / HoffmanWord に対応します。
"""
stuffle_regularization(x::Union{Index, IndexWord}; kw...) = get(stuffle_regularization_polynomial(x; kw...).terms, 0, zero(Index))
stuffle_regularization(h::Union{Hoffman, HoffmanWord}; kw...) = Hoffman(stuffle_regularization(Index(h;kw... )); kw... )

"""
    shuffle_regularization(x; orientation::Symbol=:left)

shuffle 正規化多項式の定数項（T^0）を返します。Hoffman / HoffmanWord と Index / IndexWord に対応し、
Index 入力は指定された orientation を通じて Hoffman 表記に変換されます。
"""
shuffle_regularization(x::Union{Hoffman, HoffmanWord}; kw...) = get(shuffle_regularization_polynomial(x; kw...).terms, 0, zero(Hoffman))
shuffle_regularization(x::Union{Index, IndexWord}; kw...) = Index(shuffle_regularization(Hoffman(x; kw...)); kw...)

"""
###################################################################################################
                                        Regularization Map (rho)
###################################################################################################
"""

struct CombSum
    a::Vector{Int}
    s::Int
end

function sum_combinations(n::Int, k::Int)::Vector{CombSum}
    if k == 0
        return [CombSum(Int[], 0)]
    end

    results = Vector{CombSum}()
    a = fill(2, k)
    S = 2 * k

    if S > n
        return results
    end

    while true
        push!(results, CombSum(copy(a), S))

        advanced = false
        suffix_sum = 0

        for i in k:-1:1
            suffix_sum += a[i]
            ai = a[i] + 1
            rest = k - i
            
            new_sum = (S - suffix_sum) + ai * (rest + 1)

            if new_sum <= n
                S = new_sum
                a[i] = ai
                for j in i+1:k
                    a[j] = ai
                end
                advanced = true
                break
            end
        end

        if !advanced
            break
        end
    end

    return results
end

# Number of distinct orderings of a nondecreasing multiset of zeta indices.
function _multiset_permutation_count(values::Vector{Int})::BigInt
    count = factorial(BigInt(length(values)))
    i = 1
    while i <= length(values)
        j = i + 1
        while j <= length(values) && values[j] == values[i]
            j += 1
        end
        count = div(count, factorial(BigInt(j - i)))
        i = j
    end
    return count
end

"""
    rho_t(m::Int)

母関数 ρ(e^{Tu})=A(u)e^{Tu}、A(u)=exp(Σ_{n≥2}(-1)^n ζ(n)u^n/n) に基づいて ρ(T^m) を展開します。
返り値は Dict{Tuple{Int,Vector{Int}},Rational{BigInt}} で、キー (T の次数, ζ の添字列) に対し有理数係数を対応させます。
次数 m が負の場合は DomainError になります。
"""
function rho_t(m::Int)::Dict{Tuple{Int, Vector{Int}}, Rational{BigInt}}
    m >= 0 || throw(DomainError(m, "polynomial degree must be nonnegative"))
    result = Dict{Tuple{Int, Vector{Int}}, Rational{BigInt}}()
    mfact = factorial(BigInt(m))

    for k in 0:(m >> 1)
        m_k = mfact // factorial(BigInt(k))
        for cs in sum_combinations(m, k)
            j = m - cs.s

            zetas = cs.a
            coeff = m_k // factorial(BigInt(j))
            coeff *= _multiset_permutation_count(zetas)

            for n in zetas
                coeff *= (-1)^n // n
            end

            key = (j, zetas)
            result[key] = get(result, key, 0//1) + coeff
        end
    end
    return result
end

"""
    rho(poly::Poly{Index}; orientation::Symbol=:left) -> Poly{Hoffman}

Index を係数とする Poly{Index} に ρ 写像を作用させ、Poly{Hoffman} を返します。
母関数 ρ(e^{Tu})=A(u)e^{Tu}（A(u)=exp(Σ_{n≥2}(-1)^n ζ(n)u^n/n)）で定義され、
stuffle 正規化パラメータ T と shuffle 正規化パラメータ T を結び付けます。
Index 係数は orientation に従って Hoffman 表記へ変換されます。
"""
function rho(ri::Poly{Index}; orientation::Symbol=:left)::Poly{Hoffman}
    rh = zero(Poly{Hoffman})
    for (deg, coeff) in ri.terms
        coeff_h = Hoffman(coeff, orientation=orientation)
        rT = rho_t(deg)
        for ((rhodeg, zetas), ratcoeff) in rT
            term_val = coeff_h
            for n in zetas
                z_n = Hoffman(IndexWord(n), orientation=orientation)
                term_val = shuffle_product(term_val, z_n)
            end
            _add!(rh.terms, rhodeg, term_val * ratcoeff)
        end
    end
    return rh
end