@testset "Drop1 integration" begin
    expected = Index(4) - Index(2, 2)

    @test drop1_reduce(IndexWord(1, 3)) == expected
    @test drop1_reduce(Index(1, 3)) == expected

    # The right convention is the reversed word convention.
    @test drop1_reduce(IndexWord(3, 1); orientation=:right) == expected
    @test drop1_reduce(Index(3, 1); orientation=:right) == expected

    # The linear extension preserves arbitrary rational coefficients.
    input = (3 // 2) * Index(1, 3) - (2 // 3) * Index(1, 4)
    expected_linear = (3 // 2) * drop1_reduce(IndexWord(1, 3)) -
                      (2 // 3) * drop1_reduce(IndexWord(1, 4))
    @test drop1_reduce(input) == expected_linear

    for (word, orientation) in (
        (IndexWord(1, 3), :left),
        (IndexWord(3, 1), :right),
    )
        reduced = drop1_reduce(word; orientation)
        @test is_admissible(reduced; orientation)
        @test all(
            all(>=(2), output_word.t) &&
            sum(output_word.t) == sum(word.t)
            for output_word in keys(reduced.terms)
        )
    end

    @test drop1_reduce(one(Index)) == one(Index)
    @test drop1_reduce(zero(Index)) == zero(Index)

    @test_throws ArgumentError drop1_reduce(IndexWord(1, 3); orientation=:invalid)
    @test_throws DomainError drop1_reduce(IndexWord(2, 1); orientation=:left)
    @test_throws DomainError drop1_reduce(IndexWord(1, 2); orientation=:right)
    @test_throws DomainError drop1_reduce(IndexWord(0, 3))
    @test_throws ArgumentError drop1_reduce(IndexWord(1, typemax(Int)))
end
