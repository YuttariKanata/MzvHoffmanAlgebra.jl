
function chapter1_relation_matrix(relations::Vector{Index}, basis::Vector{IndexWord})
    columns = Dict(word => i for (i, word) in enumerate(basis))
    matrix = zeros(Rational{BigInt}, length(relations), length(basis))
    for (row, relation) in enumerate(relations)
        for (word, coefficient) in relation.terms
            column = get(columns, word, 0)
            column == 0 && error("relation contains a word outside the admissible basis")
            matrix[row, column] = coefficient
        end
    end
    return matrix
end

function chapter1_exact_rank(matrix::Matrix{Rational{BigInt}})
    A = copy(matrix)
    nrows, ncols = size(A)
    pivot_row = 1
    for column in 1:ncols
        pivot = findfirst(i -> !iszero(A[i, column]), pivot_row:nrows)
        isnothing(pivot) && continue
        pivot += pivot_row - 1

        if pivot != pivot_row
            temp = copy(A[pivot_row, :])
            A[pivot_row, :] = A[pivot, :]
            A[pivot, :] = temp
        end

        value = A[pivot_row, column]
        for j in column:ncols
            A[pivot_row, j] /= value
        end
        for i in 1:nrows
            i == pivot_row && continue
            factor = A[i, column]
            iszero(factor) && continue
            for j in column:ncols
                A[i, j] -= factor * A[pivot_row, j]
            end
        end

        pivot_row += 1
        pivot_row > nrows && break
    end
    return pivot_row - 1
end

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

    @testset "Chapter 1.3: classical relation families" begin
        @test duality_relation([1, 2]; orientation=:left) == Index(1, 2) - Index(3)
        @test duality_relation([2, 1]; orientation=:right) == Index(2, 1) - Index(3)

        @test hoffman_relation([2]; orientation=:left) == Index(3) - Index(1, 2)
        @test hoffman_relation([2]; orientation=:right) == Index(3) - Index(2, 1)
        @test length(duality_relations(3; orientation=:left)) == 2
        @test length(hoffman_relations(3; orientation=:left)) == 2

        @test ohno_relation([1, 2], 0; orientation=:left) ==
              Index(1, 2) - Index(3)
        @test ohno_relation([2, 1], 1; orientation=:right) ==
              Index(3, 1) + Index(2, 2) - Index(4)
        @test length(ohno_relations(3, 1; orientation=:left)) == 2
        @test_throws ArgumentError ohno_relation([1, 2], 1; orientation=:right)
        @test_throws DomainError ohno_relation([1, 2], -1; orientation=:left)

        @test le_murakami_relation(1, 1) == zero(Index)
        @test le_murakami_relation(2, 1; orientation=:left) ==
              Index(1, 3) - Index(1, 1, 2) + (3//4) * Index(4)
        @test le_murakami_relation(2, 2; orientation=:left) ==
              Index(2, 2) - (3//4) * Index(4)
        @test le_murakami_relation(2, 2; orientation=:right) ==
              Index(2, 2) - (3//4) * Index(4)
        # At weight 6 and height 3, the only index is (2,2,2).
        @test le_murakami_relation(3, 3; orientation=:right) ==
              -Index(2, 2, 2) + (3//16) * Index(6)
        @test length(le_murakami_relations(3)) == 3
        @test_throws ArgumentError le_murakami_relation(2, 3)
    end

    @testset "rho polynomial coefficients" begin
        rho5 = rho_t(5)
        coefficient(degree, zetas) = only(
            value for ((d, a), value) in rho5 if d == degree && a == zetas
        )
        @test coefficient(3, [2]) == 10
        @test coefficient(2, [3]) == -20
        @test coefficient(1, [4]) == 30
        @test coefficient(1, [2, 2]) == 15
        @test coefficient(0, [5]) == -24
        @test coefficient(0, [2, 3]) == -20

        rho6 = rho_t(6)
        coefficient6(degree, zetas) = only(
            value for ((d, a), value) in rho6 if d == degree && a == zetas
        )
        @test coefficient6(1, [2, 3]) == -120
        @test coefficient6(0, [2, 4]) == 90
        @test coefficient6(0, [3, 3]) == 40
        @test coefficient6(0, [2, 2, 2]) == 15
        @test_throws DomainError rho_t(-1)
    end

    @testset "Chapter 1.4.6: normalization theorem" begin
        # The difference is zero after applying the MZV evaluation map,
        # not as a literal element of the free Hoffman algebra.
        # A coefficient of T^j has weight weight-j, so compare each
        # coefficient with the corresponding double-shuffle relation space.
        relation_rows_by_weight = Dict{Tuple{Symbol,Int},Vector{Index}}()
        function double_shuffle_rows_of_weight(weight, orientation)
            get!(relation_rows_by_weight, (orientation, weight)) do
                rows = Index[]
                for record in regularized_double_shuffle_relations(
                    weight; orientation=orientation
                )
                    shuffle_constant = get(record.shuffle.terms, 0, zero(Index))
                    stuffle_constant = get(record.stuffle.terms, 0, zero(Index))
                    iszero(shuffle_constant) || push!(rows, shuffle_constant)
                    iszero(stuffle_constant) || push!(rows, stuffle_constant)
                end
                rows
            end
        end

        for orientation in (:left, :right), weight in 1:5
            for k in lecture_note_compositions(weight)
                idx = Index(k)
                p_stuffle = stuffle_regularization_polynomial(
                    idx; orientation=orientation
                )
                p_shuffle = shuffle_regularization_polynomial(
                    Hoffman(idx; orientation=orientation);
                    orientation=orientation
                )
                difference = Poly{Index}(
                    rho(p_stuffle; orientation=orientation) - p_shuffle;
                    orientation=orientation
                )

                for (degree, coefficient) in difference.terms
                    coefficient_weight = weight - degree
                    basis = IndexWord[
                        IndexWord(v) for v in MzvHoffmanAlgebra.admissible_indices(
                            coefficient_weight; orientation=orientation
                        )
                    ]
                    if isempty(basis)
                        @test iszero(coefficient)
                        continue
                    end

                    rows = double_shuffle_rows_of_weight(
                        coefficient_weight, orientation
                    )
                    relation_rank = chapter1_exact_rank(
                        chapter1_relation_matrix(rows, basis)
                    )
                    augmented = chapter1_relation_matrix(
                        vcat(rows, [coefficient]), basis
                    )
                    augmented_rank = chapter1_exact_rank(augmented)
                    @test augmented_rank == relation_rank
                end
            end
        end
    end

    @testset "Chapter 1.5: derivation and Ohno relations" begin
        # Examples 1.5.4 in the lecture notes.
        @test derivation_relation(Index(2), 2; orientation=:right) ==
              Index(2, 1, 1) - Index(4)
        @test derivation_relation(Index(2), 2; orientation=:left) ==
              Index(1, 1, 2) - Index(4)

        # The n=1 derivation is Hoffman's relation, up to the chosen sign.
        @test derivation_relation(Index(2), 1; orientation=:right) ==
              -hoffman_relation([2]; orientation=:right)
        @test derivation_relation(Index(2), 1; orientation=:left) ==
              -hoffman_relation([2]; orientation=:left)
        @test derivation_relation(Index(2), 2; orientation=:right) in
              derivation_relations(2, 2; orientation=:right)
        @test_throws ArgumentError derivation_relation(Index(1, 2), 1; orientation=:right)
        @test_throws DomainError derivation_relation(Index(2), 0)

        # The theorem in §1.5.3 identifies the two generated relation spaces.
        # Verify this equivalence over Q for all admissible indices through weight 6.
        for orientation in (:left, :right), total_weight in 3:6
            basis = IndexWord[
                IndexWord(k) for k in MzvHoffmanAlgebra.admissible_indices(
                    total_weight; orientation=orientation
                )
            ]
            derivation_family = Index[]
            ohno_family = Index[]
            for n in 1:(total_weight - 2)
                append!(
                    derivation_family,
                    derivation_relations(total_weight - n, n; orientation=orientation)
                )
            end
            for increment in 0:(total_weight - 2)
                append!(
                    ohno_family,
                    ohno_relations(total_weight - increment, increment; orientation=orientation)
                )
            end

            derivation_matrix = chapter1_relation_matrix(derivation_family, basis)
            ohno_matrix = chapter1_relation_matrix(ohno_family, basis)
            combined_matrix = chapter1_relation_matrix(
                vcat(derivation_family, ohno_family), basis
            )
            derivation_rank = chapter1_exact_rank(derivation_matrix)
            ohno_rank = chapter1_exact_rank(ohno_matrix)
            combined_rank = chapter1_exact_rank(combined_matrix)
            @test derivation_rank == ohno_rank == combined_rank
        end
    end

end
