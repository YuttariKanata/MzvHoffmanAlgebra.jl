#[ calc.jl ]#

# This file implements fixed-weight algorithms for MZV relation calculations.

"""
###################################################################################################
                                      Relation Calculations
###################################################################################################
"""

#=
export 
=#

"""
       ┏━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━┓
       ┃ This file is under development. ┃
       ┗━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━━┛
"""


"""
    dell_h_1(w::Word) -> Index

```julia
    dell_h_1(w) ≡ Index(dell(Hoffman(w),1))
```

"""
@inline function dell_h_1(hw::HoffmanWord; orientation=:left)::Index
    #=
    s = Hoffman()
    lw = lastindex(w)
    for i in 1:lw
        add!(s,w[1:i-1]* image[w[i]] * w[i+1:lw])
    end
    return s
    =#
    s = Hoffman()
    lw = lastindex(hw)
    if orientation == :left
        dx = Hoffman([[1,0]])
    elseif orientation == :right
        dx = Hoffman([[0,1]])
    else
        throw(ArgumentError("orientation must be :left or :right"))
    end
    for i in 1:lw
        if hw[i] == 1
            #@show hw[1:i-1], dx, hw[i+1:lw]
            s += hw[1:i-1] * dx * hw[i+1:lw]
        else
            #@show hw[1:i-1], -dx, hw[i+1:lw]
            s -= hw[1:i-1] * dx * hw[i+1:lw]
        end
    end
    return Index(s)
end

"""
    admissible_indices(n::Int)::Vector{Vector{Int}}

weight = n の許容インデックス（最後 ≥ 2）をすべて返す
"""
function admissible_indices(n::Int; orientation::Symbol=:left)::Vector{Vector{Int}}
    orientation in (:left, :right) ||
        throw(ArgumentError("orientation must be :left or :right"))

    # n ≤ 1 の場合は許容インデックスが存在しない
    n > 1 || return Vector{Vector{Int}}()

    # 重さ n-1 の全組成の個数は 2^(n-2)
    num_indices = 1 << (n - 2)
    result = Vector{Vector{Int}}(undef, num_indices)
    if orientation == :left
        for i in 0:(num_indices - 1)
            idx = Int[]
            sizehint!(idx, n)
            
            current_sum = 1  # 先頭は 1 から開始
            
            # 重さ n-1 の組成を作るための (n-2) 回のビット走査
            for j in 0:(n - 3)
                if (i >> j) & 1 == 1
                    push!(idx, current_sum)
                    current_sum = 1
                else
                    current_sum += 1
                end
            end
            
            # 最後の成分に +1 して、全体の重さを n にし、かつ末尾 >= 2 を保証
            push!(idx, current_sum + 1)
            result[i + 1] = idx
        end
    elseif orientation == :right
        for i in 0:(num_indices - 1)
            # 内部的な push! 回数を減らすため sizehint!
            # 最大要素数は (n-1) なので n-1 を確保しておけば十分
            idx = Int[]
            sizehint!(idx, n-1)
            
            # 組成生成ロジック (重さ n-1)
            # current_sum の初期値を 1 ではなく 2 にすることで、
            # 先頭要素に +1 した状態を直接作る
            current_sum = 2
            
            # ビット走査範囲は (n-1) 個の 1 の間の隙間 (n-2) 箇所
            for j in 0:(n - 3)
                if (i >> j) & 1 == 1
                    push!(idx, current_sum)
                    current_sum = 1
                else
                    current_sum += 1
                end
            end
            push!(idx, current_sum)
            result[i + 1] = idx
        end
    else
        throw(ArgumentError("orientation must be :left or :right"))
    end

    return result
end

# 非アロケーション・イテレータ
function admissible_indices(n::Int, k::Int)::Vector{Vector{Int}}
    # 許容条件: 重さ n, 深さ k, 末尾 >= 2
    # これは重さ m = n-1, 深さ k, 末尾 >= 1 の組成に 1 を足すのと同値
    if k < 1 || n < k + 1
        return Vector{Vector{Int}}()
    end

    m = n - 1
    result = Vector{Vector{Int}}()
    
    # 辞書式順序の最初: [m-k+1, 1, 1, ..., 1]
    # (先頭に重さを寄せ、右側を最小の 1 で埋める)
    current = ones(Int, k)
    current[1] = m - k + 1
    
    # 常に末尾以外にある「1より大きい要素」の右端インデックスを追跡してもいいが、
    # シンプルな走査でも十分速い。ここでは完全な非再帰ループで記述。
    while true
        # 1. 現在の組成をコピーして保存 (末尾に +1 して重さ n に調整)
        res = copy(current)
        @inbounds res[k] += 1
        push!(result, res)
        
        # 2. 次の組成への遷移 (辞書式順序)
        # 右から見て「1より大きい」かつ「末尾ではない」要素を探す
        idx = k - 1
        @inbounds while idx > 0 && current[idx] == 1
            idx -= 1
        end
        
        # 全て 1 なら走査完了
        idx == 0 && break
        
        # 3. 遷移処理: idx の値を 1 減らし、その右隣 (idx+1) に残りの重さを全て集約する
        # そのさらに右側 (idx+2 .. k) は 1 に戻す
        @inbounds begin
            current[idx] -= 1
            # idx より右側に割り当てるべき合計重さを計算
            # 遷移前の段階で current[idx+1...k] は 1...1, (余り) だったので、
            # 新しい current[idx+1] は (現在の余り + 1) になる
            rem_weight = current[k] + 1
            current[idx+1] = rem_weight
            
            # idx+1 より右側がある場合は、そこを 1 にリセット
            if idx + 1 < k
                current[k] = 1
            end
        end
    end
    
    return result
end

function bm(u)
    res =BitVector(undef, sizeof(u)*8) 
    res.chunks[1] = u%UInt64
    res
end


f1(x) = shuffle_product(index(1),x) - stuffle_product(index(1),x)
f2(x) = shuffle_product(index(2),x) - stuffle_product(index(2),x)
f3(x) = shuffle_product(index(3),x) - stuffle_product(index(3),x)
f5(x) = shuffle_product(index(4),x) - stuffle_product(index(4),x)
f4(x) = shuffle_product(index(1,2),x) - stuffle_product(index(1,2),x)

function sb(A::AbstractMatrix, pad_width::Int)
    rows, cols = size(A)
    println("size:",size(A))
    print(" "^pad_width)
    for i in 1:size(A,2)
        print("$(lpad(i,pad_width)):")
    end
    println()
    println("_"^((pad_width+1)*(size(A,2)+1)+2))
    for i in 1:rows
        # 行の開始
        
        print("$(lpad(i,pad_width))[")
        
        for j in 1:cols
            val = A[i, j]
            
            # 1. Rational型なら可能ならIntに変換
            if val isa Rational
                if denominator(val) == 1
                    val = numerator(val)
                end
            end
            
            # 2. 0は表示しない、それ以外は文字列化
            str_val = (val == 0) ? "" : string(val)

            str_val *= ":"
            
            # 3. lpadで整列して出力（最後の列以外はスペースを少し空ける）
            print(lpad(str_val, pad_width))
            if j < cols
                print(" ") 
            end
        end
        
        # 行の終了
        println(" ]$i")
    end
end
function sb2(A::AbstractMatrix, b::AbstractVector, pad_width::Int)
    rows, cols = size(A)
    println("size:",size(A))
    for i in 1:rows
        # 行の開始
        print("$(lpad(i,pad_width))[")
        
        for j in 1:cols
            val = A[i, j]
            
            # 1. Rational型なら可能ならIntに変換
            if val isa Rational
                if denominator(val) == 1
                    val = numerator(val)
                end
            end
            
            # 2. 0は表示しない、それ以外は文字列化
            str_val = (val == 0) ? "" : string(val)
            
            # 3. lpadで整列して出力（最後の列以外はスペースを少し空ける）
            print(lpad(str_val, pad_width))
            if j < cols
                print(" ") 
            end
        end
        
        # 行の終了
        print(" ] ")
        println(b[i])
    end
end

function f(n,x::Union{Index,IndexWord})
    # if n==1
    #     index(1) ⨝ x - index(1) ∗ x
    #     # shuffle_product(index(1),x) - stuffle_product(index(1),x)
    # elseif n==2        
    #     index(2) ⨝ x - index(2) ∗ x
    #     # shuffle_product(index(2),x) - stuffle_product(index(2),x)
    # elseif n==3
    #     index(3) ⨝ x - index(3) ∗ x
    #     # shuffle_product(index(3),x) - stuffle_product(index(3),x)
    # elseif n==4
    #     index(4) ⨝ x - index(4) ∗ x
    #     # shuffle_product(index(4),x) - stuffle_product(index(4),x)
    # elseif n==5
    #     index(5) ⨝ x - index(5) ∗ x
    # end
    n ⨝ x - n ∗ x
end

function max_depth(i::Index)
    m = -1
    for (w,c) in i.terms
        m=max(m,length(w))
    end
    return m
end

#=

Index(1,1,1,7) + 1/6*Index(3,7) + 1/24*Index(10) - 1/2*Index(1,7,2) + 1/4*Index(2,2,6) + 1/24*Index(4,6) - 1/8*Index(6,4) + 1/2*Index(2,1,7) + 1/2*Index(1,1,8) + 1/6*Index(1,9) + 1/2*Index(1,2,1,6) - 1/2*Index(1,1,6,2) + 1/4*Index(6,2,2) - 1/3*Index(7,3) - 1/4*Index(2,6,2) + 1/4*Index(2,8) + 1/2*Index(1,1,2,6) + 1/6*Index(3,1,6) + 1/6*Index(1,3,6) + Index(1,1,1,1,6) - 1/3*Index(1,6,3) + 1/2*Index(2,1,1,6) + 1/2*Index(1,2,7) - 1/4*Index(8,2)

=#

function solve_mzv2(n::Int)
    rels = Vector{Index}()
    admis = admissible_indices(n)
    sort!(admis, by = x -> (length(x), x), rev = true)
    d=Dict{IndexWord,Int}()
    for i in eachindex(admis)
        d[index(admis[i])] = i
    end
    
    function dell_reduction(x::Index)
        r = copy(x)
        for (w,c) in x.terms
            if d[w] <= BigInt(2)^(n-3)
                r -= w*c
                r += dual(w)*c
            end
        end
        return r
    end
    
    cnt = 0
    for ad_is in reverse(admissible_indices(n-1))
        

        rel = dell_reduction(f(index(1),index(ad_is)))
        if rel != 0
            cnt += 1
            if cnt % 2 == 0
                continue
            end
            push!(rels,rel)
        end
        #push!(rels,(f(index(1),index(ad_is))))
    end

    #sort!(rels, by = x->(-max_depth(x),minimum([d[idx] for idx in keys(x.terms)])), rev = false)


    for i in 2:3
        for w1 in admissible_indices(i), w2 in admissible_indices(n-i)
            rel = dell_reduction(f(index(w1),index(w2)))
            if rel != 0
                push!(rels,rel)
            end
            #push!(rels,f(index(w1),index(w2)))
        end
    end
    # for i in 1:n
    #     for ad_is in reverse(admissible_indices(n-i))
    #         push!(rels,f(index(i),index(ad_is)))
    #     end
    # end
    for ad_is in admissible_indices(n)
        rel = Index(ad_is)-dual(Index(ad_is))
        if !isnothing(rel) && rel != 0
            push!(rels,Index(ad_is)-dual(Index(ad_is)))
        end
    end

    sort!(rels, by = x->(-max_depth(x),minimum([d[idx] for idx in keys(x.terms)])), rev = false)



    return rels
end


"""
    RelationQuotientBasis

Exact description of the quotient of a finite IndexWord vector space by a
selected span of Index relations.

Fields:
- columns: ordered ambient basis of the input vector space.
- pivot_columns, free_columns: 1-based column positions in columns.
- pivot_indices, basis_indices: the corresponding words.
- relation_basis: an exact RREF basis of the selected relation subspace.
- reductions: each pivot word expressed as a linear combination of free words.
- rank: dimension of the selected relation subspace over QQ.
- quotient_dimension: number of free columns.
- expected_dimension: optional target dimension supplied by the caller.
- dimension_status: not_checked, matches, under_reduced, or over_reduced.
- relation_count: number of input relations, including zero/dependent rows.
- weight, orientation: optional weight and index-convention metadata.

This is a basis of a formal quotient by the supplied relations. It does not
assert that the supplied relations span every relation among numerical MZVs.
"""
struct RelationQuotientBasis
    columns::Vector{IndexWord}
    pivot_columns::Vector{Int}
    free_columns::Vector{Int}
    pivot_indices::Vector{IndexWord}
    basis_indices::Vector{IndexWord}
    relation_basis::Vector{Index}
    reductions::Dict{IndexWord,Index}
    rank::Int
    quotient_dimension::Int
    expected_dimension::Union{Nothing,BigInt}
    dimension_status::Symbol
    relation_count::Int
    weight::Union{Nothing,Int}
    orientation::Symbol
end

"""
    basis_mod_relations(columns, relations; weight=nothing, orientation=:left,
                        expected_dimension=nothing)

Compute the exact quotient basis of the vector space with ordered basis
columns, modulo the row span of relations.

Every term in every relation must belong to columns; out-of-space terms are
an error and are never silently discarded. Rational coefficients are cleared
row-by-row and reduced with the exact fraction-free Bareiss elimination.

The result contains an independent RREF basis of the relation subspace and
exact reductions of every pivot word to the free-column words. When
expected_dimension is provided, dimension_status compares it with the
dimension of the quotient. under_reduced means the quotient is too large;
over_reduced means it is too small.
"""
function basis_mod_relations(
    columns::AbstractVector{IndexWord},
    relations::AbstractVector{<:Index};
    weight::Union{Nothing,Int}=nothing,
    orientation::Symbol=:left,
    expected_dimension::Union{Nothing,Integer}=nothing,
)::RelationQuotientBasis
    orientation in (:left, :right) ||
        throw(ArgumentError("orientation must be :left or :right"))
    !isnothing(weight) && weight < 0 &&
        throw(DomainError(weight, "weight must be nonnegative"))
    expected = isnothing(expected_dimension) ? nothing : BigInt(expected_dimension)
    !isnothing(expected) && expected < 0 &&
        throw(DomainError(expected_dimension, "expected_dimension must be nonnegative"))

    ordered_columns = collect(columns)
    length(unique(ordered_columns)) == length(ordered_columns) ||
        throw(ArgumentError("columns must not contain duplicate IndexWord values"))

    for word in ordered_columns
        if isempty(word)
            !isnothing(weight) && weight != 0 &&
                throw(ArgumentError("the empty index has weight 0, not $weight"))
            continue
        end
        all(>(0), word.t) ||
            throw(DomainError(word, "index entries must be positive"))
        if !isnothing(weight) && sum(BigInt, word.t) != weight
            throw(ArgumentError("column $word does not have the requested weight $weight"))
        end
        admissible = orientation === :left ? last(word) >= 2 : first(word) >= 2
        admissible ||
            throw(ArgumentError("column $word is not admissible for orientation=$orientation"))
    end

    column_map = Dict{IndexWord,Int}(word => i for (i, word) in enumerate(ordered_columns))
    nrows = length(relations)
    ncols = length(ordered_columns)
    matrix = zeros(BigInt, nrows, ncols)

    # Clearing denominators independently in each row preserves its Q-span.
    for (row, relation) in enumerate(relations)
        row_scale = BigInt(1)
        for coefficient in values(relation.terms)
            row_scale = lcm(row_scale, denominator(coefficient))
        end

        for (word, coefficient) in relation.terms
            column = get(column_map, word, 0)
            column == 0 &&
                throw(ArgumentError(
                    "relation $row contains index $word outside the supplied columns",
                ))
            matrix[row, column] += numerator(coefficient) *
                                  div(row_scale, denominator(coefficient))
        end
    end

    pivot_columns, common_scale = bareiss_algorithm(matrix, nrows, ncols)
    iszero(common_scale) &&
        error("internal error: Bareiss elimination returned a zero common scale")

    pivot_set = Set(pivot_columns)
    free_columns = Int[column for column in 1:ncols if !(column in pivot_set)]
    pivot_indices = ordered_columns[pivot_columns]
    basis_indices = ordered_columns[free_columns]
    rank = length(pivot_columns)
    quotient_dimension = length(free_columns)
    dimension_status = if isnothing(expected)
        :not_checked
    elseif BigInt(quotient_dimension) == expected
        :matches
    elseif BigInt(quotient_dimension) > expected
        :under_reduced
    else
        :over_reduced
    end

    relation_basis = Vector{Index}(undef, rank)
    reductions = Dict{IndexWord,Index}()
    for (row, pivot_column) in enumerate(pivot_columns)
        relation_terms = Dict{IndexWord,Rational{BigInt}}()
        for column in 1:ncols
            coefficient = matrix[row, column] // common_scale
            iszero(coefficient) ||
                (relation_terms[ordered_columns[column]] = coefficient)
        end
        relation_basis[row] = Index(relation_terms)

        reduction_terms = Dict{IndexWord,Rational{BigInt}}()
        for column in free_columns
            coefficient = -(matrix[row, column] // common_scale)
            iszero(coefficient) ||
                (reduction_terms[ordered_columns[column]] = coefficient)
        end
        reductions[ordered_columns[pivot_column]] = Index(reduction_terms)
    end

    return RelationQuotientBasis(
        ordered_columns,
        pivot_columns,
        free_columns,
        pivot_indices,
        basis_indices,
        relation_basis,
        reductions,
        rank,
        quotient_dimension,
        expected,
        dimension_status,
        nrows,
        weight,
        orientation,
    )
end

"""
    zagier_dimension(weight::Int) -> BigInt

Return the Zagier dimension number d_weight, defined by
d₀ = 1, d₁ = 0, d₂ = 1, and dₙ = dₙ₋₂ + dₙ₋₃ for n ≥ 3.
"""
function zagier_dimension(weight::Int)::BigInt
    weight >= 0 || throw(DomainError(weight, "weight must be nonnegative"))
    weight == 0 && return BigInt(1)
    weight == 1 && return BigInt(0)
    weight == 2 && return BigInt(1)

    d₀, d₁, d₂ = BigInt(1), BigInt(0), BigInt(1)
    for _ in 3:weight
        d₀, d₁, d₂ = d₁, d₂, d₀ + d₁
    end
    return d₂
end

function reverse_index_relation(relation::Index)::Index
    terms = Dict{IndexWord,Rational{BigInt}}()
    for (word, coefficient) in relation.terms
        reversed_word = IndexWord(reverse(word.t))
        terms[reversed_word] = get(terms, reversed_word, zero(Rational{BigInt})) +
                               coefficient
    end
    return Index(terms)
end

"""
    solve_mzv_basis(weight::Int; orientation=:left)

Compute the quotient of the weight-N admissible-index space by the
specific relations currently generated by solve_mzv2.

The return value is a RelationQuotientBasis, not a claim to have computed a
basis of numerical MZVs. Its basis_indices span the formal quotient by this
selected relation family; reductions express every pivot index in those
free indices. The result also records the Zagier target dimension and whether
the computed quotient dimension matches it, is larger (under-reduced), or is
smaller (over-reduced).

The relation family is experimental and is not known to span the full kernel
of the MZV evaluation map. For orientation=:right, all indices and relations
are reversed from the internally generated left-oriented presentation.
"""
function solve_mzv_basis(
    weight::Int;
    orientation::Symbol=:left,
)::RelationQuotientBasis
    weight >= 0 || throw(DomainError(weight, "weight must be nonnegative"))
    orientation in (:left, :right) ||
        throw(ArgumentError("orientation must be :left or :right"))

    if weight == 0
        return basis_mod_relations(
            IndexWord[IndexWord()],
            Index[];
            weight=0,
            orientation=orientation,
            expected_dimension=zagier_dimension(0),
        )
    elseif weight == 1
        return basis_mod_relations(
            IndexWord[],
            Index[];
            weight=1,
            orientation=orientation,
            expected_dimension=zagier_dimension(1),
        )
    end

    # Keep the historical priority: greater depth first, then reverse
    # lexicographic order. The right presentation mirrors each left word.
    admissible = admissible_indices(weight; orientation=:left)
    sort!(admissible, by=word -> (length(word), word), rev=true)
    columns = IndexWord.(admissible)
    relations = solve_mzv2(weight)

    if orientation === :right
        columns = IndexWord[reverse(word.t) for word in columns]
        relations = reverse_index_relation.(relations)
    end

    return basis_mod_relations(
        columns,
        relations;
        weight=weight,
        orientation=orientation,
        expected_dimension=zagier_dimension(weight),
    )
end

#=

    print(mzv(7) - mzv(2,5) - mzv(5,2) - mzv(1,6) - mzv(3,4) - mzv(4,3))
    print(mzv(2,5) - mzv(1,1,5) + mzv(1,6) - mzv(1,2,4) - mzv(1,3,3) - mzv(1,4,2))
    print(-mzv(2,3,2) - mzv(2,1,4) + mzv(2,5) + mzv(3,4) - mzv(1,2,4) - mzv(2,2,3))
    print(mzv(2,1,4) + mzv(1,1,5) - mzv(1,1,1,4) - mzv(1,1,2,3) + mzv(1,2,4) - mzv(1,1,3,2))
    print(-mzv(3,2,2) - mzv(3,1,3) + mzv(4,3) + mzv(3,4) - mzv(1,3,3) - mzv(2,2,3))
    print(-mzv(1,2,1,3) - mzv(1,1,2,3) - mzv(1,2,2,2) + mzv(1,2,4) + mzv(1,3,3) + mzv(2,2,3))
    print(-mzv(1,2,1,3) - mzv(2,1,2,2) + mzv(2,1,4) + mzv(3,1,3) - mzv(2,1,1,3) + mzv(2,2,3))
    print(mzv(1,2,1,3) - mzv(1,1,1,1,3) + mzv(1,1,1,4) + mzv(2,1,1,3) + mzv(1,1,2,3) - mzv(1,1,1,2,2))
    print(-mzv(2,3,2) + mzv(5,2) - mzv(3,2,2) + mzv(4,3) - mzv(4,1,2) - mzv(1,4,2))
    print(mzv(2,3,2) - mzv(1,3,1,2) - mzv(1,2,2,2) + mzv(1,3,3) - mzv(1,1,3,2) + mzv(1,4,2))
    print(mzv(2,3,2) - mzv(2,1,2,2) + mzv(3,2,2) - mzv(1,2,2,2) - mzv(2,2,1,2) + mzv(2,2,3))
    print(mzv(2,1,2,2) - mzv(1,1,2,1,2) + mzv(1,1,2,3) + mzv(1,2,2,2) - mzv(1,1,1,2,2) + mzv(1,1,3,2))
    print(mzv(3,2,2) - mzv(3,1,1,2) + mzv(3,1,3) - mzv(1,3,1,2) - mzv(2,2,1,2) + mzv(4,1,2))
    print(mzv(1,2,1,3) - mzv(1,1,2,1,2) + mzv(1,3,1,2) + mzv(2,2,1,2) + mzv(1,2,2,2) - mzv(1,2,1,1,2))
    print(mzv(2,1,2,2) - mzv(2,1,1,1,2) + mzv(3,1,1,2) + mzv(2,1,1,3) + mzv(2,2,1,2) - mzv(1,2,1,1,2))
    print(mzv(2,1,1,1,2) + mzv(1,1,2,1,2) + mzv(1,1,1,1,3) + mzv(1,2,1,1,2) + mzv(1,1,1,2,2) - mzv(1,1,1,1,1,2))
    print(3*mzv(2,4) - mzv(6) + 2*mzv(3,3) + 8*mzv(1,5))
    print(-mzv(3,3) + 3*mzv(1,2,3) + 9*mzv(1,1,4) - mzv(1,5))
    print(-mzv(2,4) - mzv(4,2) + 4*mzv(1,2,3) + 4*mzv(1,3,2) + 4*mzv(2,1,3))
    print(8*mzv(1,1,1,3) + mzv(1,2,1,2) - mzv(3,1,2) - mzv(1,3,2) + 2*mzv(1,1,2,2) - mzv(1,1,4))
    print(6*mzv(2,4) - mzv(6) + 12*mzv(1,5))
    print(-mzv(4,2) + 4*mzv(1,2,3) + mzv(1,3,2) + mzv(2,2,2) + 9*mzv(1,1,4) - mzv(1,5) + 2*mzv(2,1,3))
    print(-mzv(4,2) + 4*mzv(1,2,3) + mzv(1,3,2) + mzv(2,2,2) + 9*mzv(1,1,4) - mzv(1,5) + 2*mzv(2,1,3))
    print(-mzv(2,4) + 12*mzv(1,1,1,3) - 2*mzv(1,3,2) + 2*mzv(1,1,2,2) - 2*mzv(2,2,2) - 2*mzv(1,1,4))

    -1152*Index(1,7) + 1152*Index(1,1,6) + 9*Index(8)
    4032*Index(1,7) - 2304*Index(1,1,6) - 47*Index(8) + 864*Index(2,6)
    -2304*Index(1,7) - 1728*Index(1,1,6) + 61*Index(8) - 2160*Index(2,6)
    -1728*Index(1,7) + 10368*Index(1,1,6) - 87*Index(8) + 5184*Index(2,6)
    3*Index(8)
    3456*Index(1,7) + 576*Index(1,1,6) - 59*Index(8) + 1728*Index(2,6)
    -5184*Index(1,7) - 3456*Index(1,1,6) + 121*Index(8) - 3888*Index(2,6)
    10368*Index(1,7) + 6912*Index(1,1,6) - 227*Index(8) + 7776*Index(2,6)
    864*Index(1,7) - 5184*Index(1,1,6) + 51*Index(8) - 2592*Index(2,6)
    15*Index(8)
    2016*Index(1,7) + 2304*Index(1,1,6) - 41*Index(8) + 2160*Index(2,6)
    -7200*Index(1,7) - 1728*Index(1,1,6) + 171*Index(8) - 3888*Index(2,6)
    12096*Index(1,7) + 4608*Index(1,1,6) - 153*Index(8) + 7776*Index(2,6)
    -6912*Index(1,7) - 2304*Index(1,1,6) + 455*Index(8) - 4320*Index(2,6)

    [ 3456,576,1728],[-5184,3456,-3888],[ 10368,6912,7776],[ 864,- 5184,- 2592]
=#



@noinline function mzvbasis(n::Int)
    # 1. & 2. インデックスの準備 (変更なし)
    admissible_indexes = admissible_indices(n)
    non_reduction_indexes = Vector{Vector{Int}}()
    reduction_indexes = Vector{Vector{Int}}()

    for idx in admissible_indexes
        if idx ∉ reduction_indexes && collect(dual(IndexWord(idx))) ∉ reduction_indexes
            push!(reduction_indexes, idx)
        else
            push!(non_reduction_indexes, idx)
        end
    end

    sort!(reduction_indexes, by = x->(length(x), x), rev = true)
    admisdict = Dict{IndexWord, Int}(IndexWord(reduction_indexes[i]) => i for i in eachindex(reduction_indexes))
    ncols = length(reduction_indexes)
    
    # 3. & 4. 行列の構築
    raw_rels = relationships_generation(n, admisdict, reduction_indexes)
    nrows = length(raw_rels)
    
    # Bareiss のために BigInt で初期化
    A = zeros(BigInt, nrows, ncols) 
    
    for (r_idx, rel) in enumerate(raw_rels)
        for (word, coeff) in rel.terms
            c_idx = get(admisdict, word, nothing)
            if !isnothing(c_idx)
                # もし coeff が分数なら、ここで整数にスケーリングする必要がある
                # 現状は Integer と想定
                A[r_idx, c_idx] += BigInt(coeff)
            end
        end
    end

    # 5. Bareiss Algorithm (Gauss-Jordan variant)
    pivots = Vector{Int}() 
    curr_row = 1
    prev_pivot = BigInt(1)

    # cntA = 0
    # cntB = 0
    # cntC = 0
    # cntD = 0
    # cntE = 0
    # cntF = 0

    for j in 1:ncols
        # ピボット探索
        pivot_row = findfirst(i -> A[i, j] != 0, curr_row:nrows)
        if isnothing(pivot_row)
            continue 
        end
        pivot_row += (curr_row - 1)
        
        # 行入れ替え
        if curr_row != pivot_row
            A[curr_row, :], A[pivot_row, :] = A[pivot_row, :], A[curr_row, :]
        end
        
        pivot_val = A[curr_row, j]
        push!(pivots, j)
        
        # 他の行の掃き出し
        for i in 1:nrows
            if i == curr_row
                continue
            end

            # A[i, j] が 0 でも、Bareiss の「スケール更新」は必要
            factor = A[i, j] 
            
            for k in 1:ncols

                # cntA += 1
                # (pivot_val      == 0) && (cntB += 1)
                # (A[i,k]         == 0) && (cntC += 1)
                # (factor         == 0) && (cntD += 1)
                # (A[curr_row, k] == 0) && (cntE += 1)
                # (factor == 0) && (A[curr_row, k] == 0) && (cntF += 1)

                num = pivot_val * A[i, k] - factor * A[curr_row, k]
                # ここで必ず割り切れるようになる
                A[i, k] = div(num, prev_pivot) 
            end
            A[i, j] = 0
        end
        
        # 次のステップのために現在のピボットを保存
        prev_pivot = pivot_val
        curr_row += 1
        curr_row > nrows && break
    end

    # println(cntB/cntA,"  ",cntC/cntA,"  ",cntD/cntA,"  ",cntE/cntA,"  ",cntF/cntA,"\n")

    # 5. ループ終了時の prev_pivot が「全行共通の正しい分母」になる
    final_det = prev_pivot 

    # 6. 結果の整理
    basis_indices = setdiff(1:ncols, pivots)
    solutions = Dict{IndexWord, Index}()
    
    for (idx, p_col) in enumerate(pivots)
        # 各行の A[idx, p_col] ではなく、final_det を分母にする
        denom = final_det
        expr = Index()
        for j in (p_col + 1):ncols
            if A[idx, j] != 0
                # A[idx, j] は final_det のスケールまで進化しているので、これで正しい比率になる
                val = Rational{BigInt}(A[idx, j], denom)
                expr -= copy(IndexWord(reduction_indexes[j]) * val)
            end
        end
        # もし Bareiss の過程でピボットの符号が反転している場合、
        # A[idx, p_col] と final_det の符号を比較して調整が必要な場合があるが、
        # 通常はこのまま A[idx, j] / final_det で RREF と一致する。
        solutions[IndexWord(reduction_indexes[p_col])] = expr
    end

    return solutions, [reduction_indexes[b] for b in basis_indices]
end



function relationships_generation(n::Int,admisdict::Dict{IndexWord, Int}, reduction_indexes::Vector{Vector{Int}})
    rels = Vector{Index}()

    # dualでreductionされるものを全てreductionする関数
    function dual_reduction(x::Index)
        r = copy(x)
        for (w,c) in x.terms
            if collect(w) ∉ reduction_indexes
                r -= w*c
                r += dual(w)*c
            end
        end
        return r
    end

    for ad_is in admissible_indices(n-1)
    
        rel = dual_reduction(hoffman_relation(ad_is))
        if rel != 0
            push!(rels,-rel)
        end
    end


    sort!(rels, by = x->(sort([admisdict[idx] for idx in keys(x.terms)])), rev = false)

    deleteat!(rels,2:2:lastindex(rels))


    for w2 in admissible_indices(n-2)
        rel = dual_reduction(f(index(2),index(w2)))
        if rel != 0
            push!(rels,rel)
        end
    end

    for w2 in admissible_indices(n-3)
        rel = dual_reduction(f(index(3),index(w2)))
        if rel != 0
            push!(rels,rel)
        end
        rel = dual_reduction(f(index(1,2),index(w2)))
        if rel != 0
            push!(rels,rel)
        end
    end

    sort!(rels, by = x->(sort([admisdict[idx] for idx in keys(x.terms)])), rev = false)

    return rels
end



@noinline function mzvbasis2(n::Int)
    # 1. & 2. インデックスの準備 (変更なし)
    admissible_indexes = admissible_indices(n)
    non_reduction_indexes = Vector{Vector{Int}}()
    reduction_indexes = Vector{Vector{Int}}()

    for idx in admissible_indexes
        if idx ∉ reduction_indexes && collect(dual(IndexWord(idx))) ∉ reduction_indexes
            push!(reduction_indexes, idx)
        else
            push!(non_reduction_indexes, idx)
        end
    end

    sort!(reduction_indexes, by = x->(length(x), x), rev = true)
    admisdict = Dict{IndexWord, Int}(IndexWord(reduction_indexes[i]) => i for i in eachindex(reduction_indexes))
    ncols = length(reduction_indexes)
    
    # 3. & 4. 行列の構築
    raw_rels = relationships_generation2(n, admisdict, reduction_indexes)
    nrows = length(raw_rels)
    
    # Bareiss のために BigInt で初期化
    #A = zeros(BigInt, nrows, ncols) 
    A = [BigInt() for i in 1:nrows, j in 1:ncols]

    for (r_idx, rel) in enumerate(raw_rels)
        for (word, coeff) in rel.terms
            c_idx = get(admisdict, word, nothing)
            if !isnothing(c_idx)
                # もし coeff が分数なら、ここで整数にスケーリングする必要がある
                # 現状は Integer と想定
                A[r_idx, c_idx] += BigInt(coeff)
            end
        end
    end

    # 5. Bareiss Algorithm (Gauss-Jordan variant)
    pivots = Vector{Int}() 
    curr_row = 1
    prev_pivot = BigInt(1)

    for j in 1:ncols
        # ピボット探索
        pivot_row = findfirst(i -> A[i, j] != 0, curr_row:nrows)
        if isnothing(pivot_row)
            continue 
        end
        pivot_row += (curr_row - 1)
        
        # 行入れ替え
        if curr_row != pivot_row
            A[curr_row, :], A[pivot_row, :] = A[pivot_row, :], A[curr_row, :]
        end
        
        pivot_val = A[curr_row, j]
        push!(pivots, j)
        
        # 他の行の掃き出し
        for i in 1:nrows
            if i == curr_row
                continue
            end
            # factor = A[i, j]
            # if factor == 0
            #     # スケール更新だけは必須（Bareissの整数性を保つため）
            #     for k in (j + 1):ncols
            #         # A[i, k]が0なら計算不要（cntC/cntA 0.68 も効いてくる）
            #         if A[i, k] != 0
            #             A[i, k] = div(pivot_val * A[i, k], prev_pivot)
            #         end
            #     end
            # else
            #     # 通常のBareiss更新
            #     for k in (j + 1):ncols
            #         ak = A[i, k]
            #         ark = A[curr_row, k]
                    
            #         # 統計的に ark == 0 の確率が高いのでここで分岐
            #         if ark == 0
            #             if ak != 0
            #                 A[i, k] = div(pivot_val * ak, prev_pivot)
            #             end
            #         else
            #             # 両方非ゼロ、あるいは ak が 0 のケース
            #             # ここが一番重いパス
            #             A[i, k] = div(pivot_val * ak - factor * ark, prev_pivot)
            #         end
            #     end
            # end

            # A[i, j] が 0 でも、Bareiss の「スケール更新」は必要
            factor = A[i, j]
            if factor == 0
                
                for k in 1:ncols
                    Aik = A[i, k]
                    if iszero(Aik)
                        A[i, k] = BigInt(0)
                    else
                        A[i, k] = div(pivot_val * Aik, prev_pivot) 
                    end
                end
            else
                for k in 1:ncols
                    Aik = A[i,k]
                    Ack = A[curr_row, k]
                    if iszero(Aik)
                        if iszero(Ack)
                            A[i, k] = BigInt(0)
                        else
                            A[i, k] = div(- factor * Ack, prev_pivot)
                        end
                    else
                        if iszero(Ack)
                            A[i, k] = div(pivot_val * Aik, prev_pivot)
                        else
                            A[i, k] = div(pivot_val * Aik - factor * Ack, prev_pivot)
                        end
                    end
                end
            end
            
            A[i, j] = 0
        end
        
        # 次のステップのために現在のピボットを保存
        prev_pivot = pivot_val
        curr_row += 1
        curr_row > nrows && break
    end


    # 5. ループ終了時の prev_pivot が「全行共通の正しい分母」になる
    final_det = prev_pivot 

    # 6. 結果の整理
    basis_indices = setdiff(1:ncols, pivots)
    solutions = Dict{IndexWord, Index}()
    
    for (idx, p_col) in enumerate(pivots)
        # 各行の A[idx, p_col] ではなく、final_det を分母にする
        denom = final_det
        expr = Index()
        for j in (p_col + 1):ncols
            if A[idx, j] != 0
                # A[idx, j] は final_det のスケールまで進化しているので、これで正しい比率になる
                val = Rational{BigInt}(A[idx, j], denom)
                expr -= copy(IndexWord(reduction_indexes[j]) * val)
            end
        end
        # もし Bareiss の過程でピボットの符号が反転している場合、
        # A[idx, p_col] と final_det の符号を比較して調整が必要な場合があるが、
        # 通常はこのまま A[idx, j] / final_det で RREF と一致する。
        solutions[IndexWord(reduction_indexes[p_col])] = expr
    end

    return solutions, [reduction_indexes[b] for b in basis_indices]
end



function relationships_generation2(n::Int,admisdict::Dict{IndexWord, Int}, reduction_indexes::Vector{Vector{Int}})
    rels = Vector{Index}()

    # dualでreductionされるものを全てreductionする関数
    function dual_reduction(x::Index)
        r = copy(x)
        for (w,c) in x.terms
            if collect(w) ∉ reduction_indexes
                r -= w*c
                r += dual(w)*c
            end
        end
        return r
    end

    for ad_is in admissible_indices(n-1)
    
        rel = dual_reduction(hoffman_relation(ad_is))
        if rel != 0
            push!(rels,-rel)
        end
    end


    sort!(rels, by = x->(sort([admisdict[idx] for idx in keys(x.terms)])), rev = false)

    deleteat!(rels,2:2:lastindex(rels))


    for w2 in admissible_indices(n-2)
        rel = dual_reduction(f(index(2),index(w2)))
        if rel != 0
            push!(rels,rel)
        end
    end

    for w2 in admissible_indices(n-3)
        rel = dual_reduction(f(index(3),index(w2)))
        if rel != 0
            push!(rels,rel)
        end
        rel = dual_reduction(f(index(1,2),index(w2)))
        if rel != 0
            push!(rels,rel)
        end
    end

    #sort!(rels, by = x->(sort([admisdict[idx] for idx in keys(x.terms)])), rev = false)

    return rels
end







####################################################################################################################################################################################################









function index_reducing(admissible_indexes)
    
    non_reduction_indexes = Vector{Vector{Int}}()
    reduction_indexes = Vector{Vector{Int}}()

    for idx in admissible_indexes
        if idx ∉ reduction_indexes && collect(dual(IndexWord(idx))) ∉ reduction_indexes
            push!(reduction_indexes, idx)
        else
            push!(non_reduction_indexes, idx)
        end
    end
    
    sort!(reduction_indexes, by = x->(length(x), x), rev = true)

    return reduction_indexes, non_reduction_indexes
end


function relationships_generation3(n::Int,admisdict::Dict{IndexWord, Int}, reduction_indexes::Vector{Vector{Int}})
    rels = Vector{Index}()

    # dualでreductionされるものを全てreductionする関数
    function dual_reduction(x::Index)
        r = copy(x)
        for (w,c) in x.terms
            if collect(w) ∉ reduction_indexes
                r -= w*c
                r += dual(w)*c
            end
        end
        return r
    end

    for ad_is in admissible_indices(n-1)
    
        rel = dual_reduction(hoffman_relation(ad_is))
        if rel != 0
            push!(rels,-rel)
        end
    end


    sort!(rels, by = x->(sort([admisdict[idx] for idx in keys(x.terms)])), rev = false)

    deleteat!(rels,2:2:lastindex(rels))


    for w2 in admissible_indices(n-2)
        rel = dual_reduction(f(index(2),index(w2)))
        if rel != 0
            push!(rels,rel)
        end
    end

    for w2 in admissible_indices(n-3)
        rel = dual_reduction(f(index(3),index(w2)))
        if rel != 0
            push!(rels,rel)
        end
        rel = dual_reduction(f(index(1,2),index(w2)))
        if rel != 0
            push!(rels,rel)
        end
    end

    #sort!(rels, by = x->(sort([admisdict[idx] for idx in keys(x.terms)])), rev = false)

    return rels
end


function build_matrix(raw_rels::Vector{Index}, admisdict, nrows, ncols)
    # Bareiss のために BigInt で初期化 
    A = [BigInt() for i in 1:nrows, j in 1:ncols]

    #
    for (r_idx, rel) in enumerate(raw_rels)
        for (word, coeff) in rel.terms
            c_idx = get(admisdict, word, nothing)
            if !isnothing(c_idx)
                # coeffは整数
                A[r_idx, c_idx] += BigInt(coeff)
            end
        end
    end
    return A
end

function bareiss_algorithm(A, nrows, ncols)
    # 5. Bareiss Algorithm (Gauss-Jordan variant)
    pivots = Vector{Int}() 
    curr_row = 1
    prev_pivot = BigInt(1)

    for j in 1:ncols
        # ピボット探索
        pivot_row = findfirst(i -> A[i, j] != 0, curr_row:nrows)
        if isnothing(pivot_row)
            continue 
        end
        pivot_row += (curr_row - 1)
        
        # 行入れ替え
        if curr_row != pivot_row
            A[curr_row, :], A[pivot_row, :] = A[pivot_row, :], A[curr_row, :]
        end
        
        pivot_val = A[curr_row, j]
        push!(pivots, j)
        
        # 他の行の掃き出し
        for i in 1:nrows
            if i == curr_row
                continue
            end

            # A[i, j] が 0 でも、Bareiss の「スケール更新」は必要
            factor = A[i, j]
            if factor == 0
                
                for k in 1:ncols
                    Aik = A[i, k]
                    if iszero(Aik)
                        A[i, k] = BigInt(0)
                    else
                        A[i, k] = div(pivot_val * Aik, prev_pivot) 
                    end
                end
            else
                for k in 1:ncols
                    Aik = A[i,k]
                    Ack = A[curr_row, k]
                    if iszero(Aik)
                        if iszero(Ack)
                            A[i, k] = BigInt(0)
                        else
                            A[i, k] = div(- factor * Ack, prev_pivot)
                        end
                    else
                        if iszero(Ack)
                            A[i, k] = div(pivot_val * Aik, prev_pivot)
                        else
                            A[i, k] = div(pivot_val * Aik - factor * Ack, prev_pivot)
                        end
                    end
                end
            end
            
            A[i, j] = 0
        end
        
        # 次のステップのために現在のピボットを保存
        prev_pivot = pivot_val
        curr_row += 1
        curr_row > nrows && break
    end
    return pivots, prev_pivot
end

@noinline function mzvbasis3(n::Int)

    admissible_indexes = admissible_indices(n)


    reduction_indexes, non_reduction_indexes = index_reducing(admissible_indexes)


    # 列番号 => 具体的なインデックス の辞書
    admisdict = Dict{IndexWord, Int}(IndexWord(reduction_indexes[i]) => i for i in eachindex(reduction_indexes))
    # メイン行列の列数
    ncols = length(reduction_indexes)
    
    
    # raw_rels::Vector{Index} で、raw_rels[i] = 0 となるIndex関係式の集まり
    raw_rels = relationships_generation3(n, admisdict, reduction_indexes)
    # メイン行列の行数(関係式の数)
    nrows = length(raw_rels)
    
    
    A = build_matrix(raw_rels, admisdict, nrows, ncols)

    pivots, final_det = bareiss_algorithm(A, nrows, ncols)


    # 6. 結果の整理
    basis_indices = setdiff(1:ncols, pivots)
    solutions = Dict{IndexWord, Index}()
    
    for (idx, p_col) in enumerate(pivots)
        # 各行の A[idx, p_col] ではなく、final_det を分母にする
        denom = final_det
        expr = Index()
        for j in (p_col + 1):ncols
            if A[idx, j] != 0
                # A[idx, j] は final_det のスケールまで進化しているので、これで正しい比率になる
                val = Rational{BigInt}(A[idx, j], denom)
                expr -= copy(IndexWord(reduction_indexes[j]) * val)
            end
        end
        # もし Bareiss の過程でピボットの符号が反転している場合、
        # A[idx, p_col] と final_det の符号を比較して調整が必要な場合があるが、
        # 通常はこのまま A[idx, j] / final_det で RREF と一致する。
        solutions[IndexWord(reduction_indexes[p_col])] = expr
    end

    return solutions, [reduction_indexes[b] for b in basis_indices]
end