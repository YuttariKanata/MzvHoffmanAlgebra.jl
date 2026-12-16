#[ test_regularization_independent.jl ]#

# Independent checks for the coefficients of the regularization polynomials.
# The reference products below use direct word recursions, not monomial_sh /
# monomial_st or the production power helpers.

function _independent_add_term!(terms, key, value)
    iszero(value) && return terms
    new_value = get(terms, key, zero(value)) + value
    if iszero(new_value)
        delete!(terms, key)
    else
        terms[key] = new_value
    end
    return terms
end

function _independent_shuffle_words(a::Tuple{Vararg{Int}}, b::Tuple{Vararg{Int}})
    result = Dict{Tuple{Vararg{Int}}, Rational{BigInt}}()
    if isempty(a)
        result[b] = one(Rational{BigInt})
        return result
    elseif isempty(b)
        result[a] = one(Rational{BigInt})
        return result
    end

    for (tail, coefficient) in _independent_shuffle_words(Base.tail(a), b)
        _independent_add_term!(result, (a[1], tail...), coefficient)
    end
    for (tail, coefficient) in _independent_shuffle_words(a, Base.tail(b))
        _independent_add_term!(result, (b[1], tail...), coefficient)
    end
    return result
end

function _independent_stuffle_words(a::Tuple{Vararg{Int}}, b::Tuple{Vararg{Int}})
    result = Dict{Tuple{Vararg{Int}}, Rational{BigInt}}()
    if isempty(a)
        result[b] = one(Rational{BigInt})
        return result
    elseif isempty(b)
        result[a] = one(Rational{BigInt})
        return result
    end

    for (tail, coefficient) in _independent_stuffle_words(Base.tail(a), b)
        _independent_add_term!(result, (a[1], tail...), coefficient)
    end
    for (tail, coefficient) in _independent_stuffle_words(a, Base.tail(b))
        _independent_add_term!(result, (b[1], tail...), coefficient)
    end
    for (tail, coefficient) in _independent_stuffle_words(Base.tail(a), Base.tail(b))
        _independent_add_term!(result, (a[1] + b[1], tail...), coefficient)
    end
    return result
end

function _independent_shuffle_product(a::Hoffman, b::Hoffman)
    result = Dict{HoffmanWord, Rational{BigInt}}()
    for (wa, ca) in a.terms, (wb, cb) in b.terms
        for (word, coefficient) in _independent_shuffle_words(wa.t, wb.t)
            _independent_add_term!(result, HoffmanWord(word), ca * cb * coefficient)
        end
    end
    return Hoffman(result)
end

function _independent_stuffle_product(a::Index, b::Index)
    result = Dict{IndexWord, Rational{BigInt}}()
    for (wa, ca) in a.terms, (wb, cb) in b.terms
        for (word, coefficient) in _independent_stuffle_words(wa.t, wb.t)
            _independent_add_term!(result, IndexWord(word), ca * cb * coefficient)
        end
    end
    return Index(result)
end

function _independent_shuffle_y_power(n::Int)
    n >= 0 || throw(DomainError(n, "power must be nonnegative"))
    result = one(Hoffman)
    generator = Hoffman(y)
    for _ in 1:n
        result = _independent_shuffle_product(result, generator)
    end
    return result
end

function _independent_stuffle_one_power(n::Int)
    n >= 0 || throw(DomainError(n, "power must be nonnegative"))
    result = one(Index)
    generator = Index(1)
    for _ in 1:n
        result = _independent_stuffle_product(result, generator)
    end
    return result
end

function _independent_reconstruct_shuffle(poly::Poly{Hoffman})
    result = zero(Hoffman)
    for (degree, coefficient) in poly.terms
        product = _independent_shuffle_product(
            coefficient,
            _independent_shuffle_y_power(degree)
        )
        result += product
    end
    return result
end

function _independent_reconstruct_stuffle(poly::Poly{Index})
    result = zero(Index)
    for (degree, coefficient) in poly.terms
        product = _independent_stuffle_product(
            coefficient,
            _independent_stuffle_one_power(degree)
        )
        result += product
    end
    return result
end

@testset "Independent regularization verification" begin
    @testset "Reconstruction by direct word products" begin
        # All compositions are checked through weight 7, in both conventions.
        for weight in 1:7
            compositions = lecture_note_compositions(weight)
            @test length(compositions) == 1 << (weight - 1)
            @test length(Set(Tuple.(compositions))) == length(compositions)

            for orientation in (:left, :right), parts in compositions
                input = Index(parts)
                input_h = Hoffman(input; orientation=orientation)

                p_stuffle = stuffle_regularization_polynomial(
                    input;
                    orientation=orientation
                )
                @test all(
                    is_admissible(c; orientation=orientation)
                    for c in values(p_stuffle.terms)
                )
                @test _independent_reconstruct_stuffle(p_stuffle) == input

                p_shuffle = shuffle_regularization_polynomial(
                    input_h;
                    orientation=orientation
                )
                @test all(
                    is_admissible(c; orientation=orientation)
                    for c in values(p_shuffle.terms)
                )
                @test _independent_reconstruct_shuffle(p_shuffle) == input_h
            end
        end

        # The algebra unit is also reconstructed as the degree-zero term.
        for orientation in (:left, :right)
            p_stuffle = stuffle_regularization_polynomial(
                one(Index);
                orientation=orientation
            )
            p_shuffle = shuffle_regularization_polynomial(
                one(Hoffman);
                orientation=orientation
            )
            @test p_stuffle == Poly{Index}(one(Index))
            @test p_shuffle == Poly{Hoffman}(one(Hoffman))
            @test _independent_reconstruct_stuffle(p_stuffle) == one(Index)
            @test _independent_reconstruct_shuffle(p_shuffle) == one(Hoffman)
        end
    end

    @testset "Published IKZ regularization examples" begin
        # Ihara–Kaneko–Zagier, Compositio Math. 142 (2006), Table 1.
        # Their convention z_k = x^(k-1)y is orientation=:right here.
        expected_stuffle = Poly{Index}(
            Index(2) * T - Index(2, 1) - Index(3)
        )
        expected_shuffle = Poly{Index}(
            Index(2) * T - 2 * Index(2, 1)
        )

        @test stuffle_regularization_polynomial(
            Index(1, 2);
            orientation=:right
        ) == expected_stuffle

        @test shuffle_regularization_polynomial(
            Index(1, 2);
            orientation=:right
        ) == expected_shuffle
    end
end

function _independent_rho_gamma(max_weight::Int)
    max_weight >= 0 || throw(DomainError(max_weight, "weight must be nonnegative"))

    # gamma[k+1] stores gamma_k as a dictionary of sorted zeta-index monomials.
    gamma = [
        Dict{Tuple{Vararg{Int}}, Rational{BigInt}}()
        for _ in 0:max_weight
    ]
    gamma[1][()] = one(Rational{BigInt})

    for k in 1:max_weight
        target = gamma[k + 1]
        for n in 2:k
            factor = BigInt(isodd(n) ? -1 : 1) // BigInt(k)
            source = gamma[k - n + 1]
            for (indices, coefficient) in source
                monomial = Tuple(sort!([indices..., n]))
                _independent_add_term!(
                    target,
                    monomial,
                    factor * coefficient
                )
            end
        end
    end
    return gamma
end

function _independent_rho_t(m::Int)
    m >= 0 || throw(DomainError(m, "degree must be nonnegative"))
    gamma = _independent_rho_gamma(m)
    result = Dict{Tuple{Vararg{Int}}, Rational{BigInt}}()
    mfactorial = factorial(BigInt(m))

    for k in 0:m
        degree = m - k
        scale = mfactorial // factorial(BigInt(degree))
        for (indices, coefficient) in gamma[k + 1]
            _independent_add_term!(
                result,
                (degree, indices...),
                scale * coefficient
            )
        end
    end
    return result
end

function _canonical_rho_t(poly)
    result = Dict{Tuple{Vararg{Int}}, Rational{BigInt}}()
    for ((degree, indices), coefficient) in poly
        _independent_add_term!(result, (degree, indices...), coefficient)
    end
    return result
end

@testset "Independent rho coefficients from the generating-function recurrence" begin
    q(n, d) = BigInt(n) // BigInt(d)
    gamma = _independent_rho_gamma(6)

    # Explicit low-weight coefficients of
    # A(u) = exp(sum((-1)^n * zeta(n) * u^n / n, n >= 2)).
    @test gamma[1] == Dict(() => q(1, 1))
    @test isempty(gamma[2])
    @test gamma[3] == Dict((2,) => q(1, 2))
    @test gamma[4] == Dict((3,) => -q(1, 3))
    @test gamma[5] == Dict(
        (4,) => q(1, 4),
        (2, 2) => q(1, 8)
    )
    @test gamma[6] == Dict(
        (5,) => -q(1, 5),
        (2, 3) => -q(1, 6)
    )
    @test gamma[7] == Dict(
        (6,) => q(1, 6),
        (2, 4) => q(1, 8),
        (3, 3) => q(1, 18),
        (2, 2, 2) => q(1, 48)
    )

    for m in 0:16
        @test _canonical_rho_t(rho_t(m)) == _independent_rho_t(m)
    end
end
