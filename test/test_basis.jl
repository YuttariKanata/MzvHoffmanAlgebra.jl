@testset "Chapter 1 basis primitives" begin
    @testset "Admissible index enumeration" begin
        @test isempty(MzvHoffmanAlgebra.admissible_indices(0))
        @test isempty(MzvHoffmanAlgebra.admissible_indices(1))
        @test isempty(MzvHoffmanAlgebra.admissible_indices(1; orientation=:right))

        for weight in 2:10
            left = MzvHoffmanAlgebra.admissible_indices(weight; orientation=:left)
            right = MzvHoffmanAlgebra.admissible_indices(weight; orientation=:right)

            @test length(left) == 2^(weight - 2)
            @test length(right) == length(left)
            @test length(Set(Tuple.(left))) == length(left)
            @test length(Set(Tuple.(right))) == length(right)
            @test all(index -> sum(index) == weight && index[end] >= 2, left)
            @test all(index -> sum(index) == weight && index[1] >= 2, right)
            @test Set(Tuple.(right)) == Set(Tuple.(reverse.(left)))

            for depth in 1:(weight - 1)
                fixed_depth = MzvHoffmanAlgebra.admissible_indices(weight, depth)
                expected = filter(index -> length(index) == depth, left)
                @test Set(Tuple.(fixed_depth)) == Set(Tuple.(expected))
            end
        end

        @test isempty(MzvHoffmanAlgebra.admissible_indices(5, 0))
        @test isempty(MzvHoffmanAlgebra.admissible_indices(5, 5))
        @test_throws ArgumentError MzvHoffmanAlgebra.admissible_indices(1; orientation=:invalid)
        @test_throws ArgumentError MzvHoffmanAlgebra.admissible_indices(4; orientation=:invalid)
    end

    @testset "Relation matrix construction" begin
        w1 = IndexWord(2, 1)
        w2 = IndexWord(3)
        omitted = IndexWord(1, 1, 1)

        relations = Index[
            Index(w1, 2) - Index(w2, 3) + Index(omitted, 5),
            Index(w1, -1) + Index(w2, 4),
        ]
        columns = Dict(w1 => 1, w2 => 2)

        matrix = MzvHoffmanAlgebra.build_matrix(relations, columns, 2, 2)
        @test matrix == BigInt[2 -3; -1 4]
    end

    @testset "Bareiss elimination agrees with rational RREF" begin
        function reference_rref(input::Matrix{BigInt})
            nrows, ncols = size(input)
            matrix = Matrix{Rational{BigInt}}(undef, nrows, ncols)
            for i in eachindex(input)
                matrix[i] = input[i] // BigInt(1)
            end

            pivots = Int[]
            row = 1
            for col in 1:ncols
                row > nrows && break

                offset = findfirst(i -> !iszero(matrix[i, col]), row:nrows)
                isnothing(offset) && continue
                pivot_row = row + offset - 1

                for j in 1:ncols
                    matrix[row, j], matrix[pivot_row, j] =
                        matrix[pivot_row, j], matrix[row, j]
                end

                pivot = matrix[row, col]
                for j in 1:ncols
                    matrix[row, j] /= pivot
                end

                for i in 1:nrows
                    i == row && continue
                    factor = matrix[i, col]
                    iszero(factor) && continue
                    for j in 1:ncols
                        matrix[i, j] -= factor * matrix[row, j]
                    end
                end

                push!(pivots, col)
                row += 1
            end

            return matrix, pivots
        end

        matrices = Matrix{BigInt}[
            BigInt[1 2 3; 2 4 6],
            BigInt[0 1 2; 2 3 4],
            BigInt[0 2 4; 0 4 8],
            BigInt[0 0 2; 3 1 4; 6 2 8],
            BigInt[2 1 0; 0 3 4; 0 0 0],
            zeros(BigInt, 2, 3),
            Matrix{BigInt}(undef, 0, 3),
        ]

        for original in matrices
            expected, expected_pivots = reference_rref(original)
            work = copy(original)
            pivots, common_scale = MzvHoffmanAlgebra.bareiss_algorithm(
                work, size(work, 1), size(work, 2)
            )

            @test pivots == expected_pivots
            @test !iszero(common_scale)
            actual = map(value -> value // common_scale, work)
            @test actual == expected
        end
    end
end


@testset "Basis modulo selected MZV relations" begin
    columns = IndexWord[
        IndexWord(4),
        IndexWord(2, 2),
        IndexWord(1, 3),
    ]
    relations = Index[
        Index(columns[1]) + 2 * Index(columns[2]) + (1 // 2) * Index(columns[3]),
        2 * Index(columns[1]) + 4 * Index(columns[2]) + Index(columns[3]),
        Index(columns[2]) - Index(columns[3]),
    ]

    result = basis_mod_relations(columns, relations; weight=4)
    @test result.weight == 4
    @test result.orientation === :left
    @test result.columns == columns
    @test result.pivot_columns == [1, 2]
    @test result.free_columns == [3]
    @test result.pivot_indices == columns[[1, 2]]
    @test result.basis_indices == [columns[3]]
    @test result.rank == 2
    @test result.quotient_dimension == 1
    @test result.expected_dimension === nothing
    @test result.dimension_status === :not_checked
    @test result.relation_count == 3
    @test length(result.relation_basis) == 2
    @test result.relation_basis[1] == Index(columns[1]) + (5 // 2) * Index(columns[3])
    @test result.relation_basis[2] == Index(columns[2]) - Index(columns[3])
    @test result.reductions[columns[1]] == -(5 // 2) * Index(columns[3])
    @test result.reductions[columns[2]] == Index(columns[3])

    checked = basis_mod_relations(
        columns,
        relations;
        weight=4,
        expected_dimension=1,
    )
    @test checked.expected_dimension == 1
    @test checked.dimension_status === :matches

    under_reduced = basis_mod_relations(
        columns,
        Index[];
        weight=4,
        expected_dimension=1,
    )
    @test under_reduced.quotient_dimension == 3
    @test under_reduced.dimension_status === :under_reduced

    over_reduced = basis_mod_relations(
        columns,
        relations;
        weight=4,
        expected_dimension=2,
    )
    @test over_reduced.quotient_dimension == 1
    @test over_reduced.dimension_status === :over_reduced

    @test_throws DomainError basis_mod_relations(
        columns,
        relations;
        expected_dimension=-1,
    )

    for (pivot, reduction) in result.reductions
        @test !(pivot in keys(reduction.terms))
        @test all(word -> word in result.basis_indices, keys(reduction.terms))
    end

    # The quotient helper must never silently drop terms outside its column space.
    @test_throws ArgumentError basis_mod_relations(
        columns,
        [Index(columns[1]) + Index(1, 1, 2)];
        weight=4,
    )
    @test_throws ArgumentError basis_mod_relations(
        [columns[1], columns[1]],
        Index[],
    )
    @test_throws ArgumentError basis_mod_relations(
        columns,
        Index[];
        orientation=:invalid,
    )
end

@testset "Zagier dimension recurrence" begin
    expected = BigInt[1, 0, 1, 1, 1, 2, 2, 3, 4, 5, 7, 9, 12, 16, 21]
    @test [zagier_dimension(weight) for weight in 0:14] == expected
    @test_throws DomainError zagier_dimension(-1)
end

@testset "solve_mzv_basis returns a relation-quotient result" begin
    left = solve_mzv_basis(4)
    right = solve_mzv_basis(4; orientation=:right)

    @test left isa RelationQuotientBasis
    @test left.weight == right.weight == 4
    @test left.orientation === :left
    @test right.orientation === :right
    @test left.rank == right.rank
    @test left.quotient_dimension == right.quotient_dimension
    @test left.expected_dimension == right.expected_dimension == zagier_dimension(4)
    @test left.dimension_status === right.dimension_status === :matches
    @test left.relation_count == right.relation_count
    @test Set(Tuple.(right.columns)) == Set(reverse.(Tuple.(left.columns)))
    @test length(left.basis_indices) == length(left.columns) - left.rank
    @test length(right.basis_indices) == length(right.columns) - right.rank

    weight_zero = solve_mzv_basis(0)
    weight_one = solve_mzv_basis(1)
    @test weight_zero.rank == 0
    @test weight_zero.basis_indices == [IndexWord()]
    @test weight_zero.expected_dimension == 1
    @test weight_zero.dimension_status === :matches
    @test isempty(weight_one.basis_indices)
    @test weight_one.expected_dimension == 0
    @test weight_one.dimension_status === :matches

    # Every selected relation must be compatible with the now-established
    # Zagier dimension: a smaller quotient would contradict the theorem.
    small_weights = [solve_mzv_basis(weight) for weight in 2:7]
    @test all(result -> result.dimension_status === :matches, small_weights[1:3])
    @test all(result -> result.dimension_status !== :over_reduced, small_weights)
    @test all(result -> result.quotient_dimension >= result.expected_dimension, small_weights)
    @test_throws DomainError solve_mzv_basis(-1)
    @test_throws ArgumentError solve_mzv_basis(4; orientation=:invalid)
end
