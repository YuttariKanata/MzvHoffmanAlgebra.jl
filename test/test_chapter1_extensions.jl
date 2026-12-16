@testset "Chapter 1: double shuffle, sum formula, and MZV poles" begin
    @testset "Regularized double-shuffle relations" begin
        # In the lecture-note convention z_k = x^(k-1)y:
        # z_1 shuffle z_2 - z_1 * z_2 = z_(2,1) - z_3.
        expected_right = Index(2, 1) - Index(3)
        right = regularized_double_shuffle_relation(
            Index(1), Index(2); orientation=:right
        )
        @test right.shuffle == Poly{Index}(expected_right)
        @test right.stuffle == Poly{Index}(expected_right)

        # The left convention reverses the index sequence.
        expected_left = Index(1, 2) - Index(3)
        left = regularized_double_shuffle_relation(
            Index(1), Index(2); orientation=:left
        )
        @test left.shuffle == Poly{Index}(expected_left)
        @test left.stuffle == Poly{Index}(expected_left)

        records = regularized_double_shuffle_relations(3; orientation=:right)
        @test length(records) == 1
        @test records[1].w1 == IndexWord(1)
        @test records[1].w0 == IndexWord(2)
        @test records[1].shuffle == Poly{Index}(expected_right)
        @test isempty(regularized_double_shuffle_relations(2))

        @test_throws ArgumentError regularized_double_shuffle_relation(
            Index(1), Index(1); orientation=:right
        )
        @test_throws DomainError regularized_double_shuffle_relation(
            Index(0), Index(2); orientation=:right
        )
    end

    @testset "Sum formula" begin
        @test sum_formula_relation(3, 2; orientation=:right) ==
              Index(2, 1) - Index(3)
        @test sum_formula_relation(4, 2; orientation=:right) ==
              Index(2, 2) + Index(3, 1) - Index(4)
        @test sum_formula_relation(3, 2; orientation=:left) ==
              Index(1, 2) - Index(3)
        @test sum_formula_relation(4, 2; orientation=:left) ==
              Index(1, 3) + Index(2, 2) - Index(4)

        # Proposition 1.4.25: the regularized stuffle product is the
        # difference between the two adjacent depth sums, up to sign.
        for orientation in (:left, :right), (weight, depth) in ((3, 1), (4, 1), (4, 2))
            derivation = sum_formula_derivation(weight, depth; orientation=orientation)
            @test iszero(derivation.identity)
            @test derivation.regularized ==
                  (-1)^depth * derivation.depth_difference
        end
        @test sum_formula_derivation(3, 1; orientation=:right).regularized ==
              Index(3) - Index(2, 1)
        @test_throws ArgumentError sum_formula_derivation(3, 2)

        relations = sum_formula_relations(4; orientation=:right)
        @test length(relations) == 3
        @test iszero(relations[1])
        @test relations[2] == Index(2, 2) + Index(3, 1) - Index(4)
        @test relations[3] == Index(2, 1, 1) - Index(4)
        @test isempty(sum_formula_relations(1))
        @test_throws ArgumentError sum_formula_relation(3, 3)
    end

    @testset "Principal parts at s = 0" begin
        # If the first index is > 1, the function is regular at s=0.
        pole2 = mzv_pole_expansion(Index(2); orientation=:right)
        @test pole2.gamma_weighted[0] == Index(2)
        @test pole2.zeta_laurent[0][0] == Index(2)

        # For zeta(1+s), both normalizations give T.
        pole1 = mzv_pole_expansion(Index(1); orientation=:right)
        @test pole1.gamma_weighted[1] == one(Index)
        @test pole1.zeta_laurent[1][0] == one(Index)
        @test pole1.zeta_laurent[0][1] == one(Index)

        # For zeta(1+s,1), Z_shuffle(T)=T^2/2 and
        # Z_stuffle(T)=T^2/2-zeta(2)/2.
        pole11 = mzv_pole_expansion(Index(1, 1); orientation=:right)
        @test pole11.gamma_weighted[2] == one(Index)
        @test pole11.zeta_laurent[2][0] == one(Index)
        @test pole11.zeta_laurent[1][1] == one(Index)
        @test pole11.zeta_laurent[0][2] == one(Index) // 2
        @test pole11.zeta_laurent[0][0] ==
              -(Index(2) // 2)

        # Reversing the index and changing convention represents the same word.
        pole_right = mzv_pole_expansion(Index(1, 2); orientation=:right)
        pole_left = mzv_pole_expansion(Index(2, 1); orientation=:left)
        reverse_index(i::Index) = Index(Dict(
            IndexWord(reverse(w.t)) => c for (w, c) in i.terms
        ))
        @test pole_right.orientation === :right
        @test pole_left.orientation === :left
        @test all(
            reverse_index(value) == pole_left.gamma_weighted[degree]
            for (degree, value) in pole_right.gamma_weighted
        )
        @test all(
            reverse_index(value) == pole_left.zeta_laurent[degree][gamma_degree]
            for (degree, coefficients) in pole_right.zeta_laurent
            for (gamma_degree, value) in coefficients
        )

        @test_throws DomainError mzv_pole_expansion([0, 1])
        @test_throws ArgumentError mzv_pole_expansion(Index(1) + Index(2))
    end
end
