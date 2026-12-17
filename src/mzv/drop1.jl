"""
    drop1_reduce(word::IndexWord; orientation=:left, kwargs...)
    drop1_reduce(index::Index; orientation=:left, kwargs...)

Drop1 による添字還元を行います。入力は admissible な IndexWord、または IndexWord の有限線形結合 Index です。
出力は Index で、空語を除く各出力添字の全成分が 2 以上になります。係数は Rational{BigInt} で保持されます。

orientation=:left では最後の成分が 2 以上であること、:right では最初の成分が 2 以上であることを要求します。
:right の場合は内部で添字を反転して Drop1 を適用し、結果を再び反転します。

coefficient_backend、solver_backend、determinize_backend、minimize_trie は依存パッケージ Drop1.drop1 に転送されます。
既定値はそれぞれ :auto、:reverse_trie、:spa、true です。Index 入力の線形結合には各単項式へ作用させ、
元の係数を保ったまま結果を合算します。
"""
function drop1_reduce(
    word::IndexWord;
    orientation::Symbol=:left,
    coefficient_backend::Symbol=:auto,
    solver_backend::Symbol=:reverse_trie,
    determinize_backend::Symbol=:spa,
    minimize_trie::Bool=true,
)::Index
    orientation in (:left, :right) ||
        throw(ArgumentError("orientation must be :left or :right"))

    isempty(word) && return Index(word)
    all(>(0), word.t) ||
        throw(DomainError(word, "index entries must be positive"))

    weight = sum(BigInt, word.t)
    weight <= typemax(Int) ||
        throw(ArgumentError("index weight exceeds the Int range supported by IndexWord"))

    if orientation === :left
        last(word) >= 2 ||
            throw(DomainError(word, "left-oriented indices must end in an entry >= 2"))
        input = word.t
    else
        first(word) >= 2 ||
            throw(DomainError(word, "right-oriented indices must start with an entry >= 2"))
        input = reverse(word.t)
    end

    expansion = Drop1.drop1(
        input;
        coefficient_backend,
        solver_backend,
        determinize_backend,
        minimize_trie,
    )

    terms = Dict{IndexWord,Rational{BigInt}}()
    for (raw_word, coefficient) in expansion
        output_word = orientation === :left ? raw_word : reverse(raw_word)
        key = IndexWord(Tuple(Int(entry) for entry in output_word))
        terms[key] = get(terms, key, zero(Rational{BigInt})) +
                     Rational{BigInt}(coefficient)
    end
    return Index(terms)
end

function drop1_reduce(
    index::Index;
    orientation::Symbol=:left,
    coefficient_backend::Symbol=:auto,
    solver_backend::Symbol=:reverse_trie,
    determinize_backend::Symbol=:spa,
    minimize_trie::Bool=true,
)::Index
    orientation in (:left, :right) ||
        throw(ArgumentError("orientation must be :left or :right"))

    terms = Dict{IndexWord,Rational{BigInt}}()
    for (word, input_coefficient) in index.terms
        expansion = drop1_reduce(
            word;
            orientation,
            coefficient_backend,
            solver_backend,
            determinize_backend,
            minimize_trie,
        )
        for (output_word, output_coefficient) in expansion.terms
            terms[output_word] = get(
                terms, output_word, zero(Rational{BigInt}),
            ) + input_coefficient * output_coefficient
        end
    end
    return Index(terms)
end
