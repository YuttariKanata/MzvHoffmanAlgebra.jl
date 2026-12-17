"""
    drop1_reduce(word::IndexWord; orientation=:left, kwargs...)
    drop1_reduce(index::Index; orientation=:left, kwargs...)

Apply the Drop1 expansion to an admissible index or an Index-linear
combination. The result is an exact Index whose non-unit terms have all
entries at least 2.

orientation=:left uses z_k = y*x^(k-1) and requires the last entry to be
at least 2. orientation=:right uses z_k = x^(k-1)*y; the index is reversed
before and after calling Drop1.

The keyword options coefficient_backend, solver_backend,
determinize_backend, and minimize_trie are forwarded to Drop1.drop1.
The result remains an exact Index with Rational{BigInt} coefficients.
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
